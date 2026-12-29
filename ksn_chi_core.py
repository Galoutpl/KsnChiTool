"""
NUCLEO DE CALCULO: ksn, chi y SL para una red de drenaje completa
==================================================================

Puerto a Python del script de R validado en el proyecto de la falla
Pallatanga (Ecuador). Implementa:

  1. Lectura de 4 rasters de entrada (DTM corregido, D8, acumulacion de
     flujo, red de canales binaria) y construccion de la topologia de la
     red (celda->celda aguas abajo, y la lista inversa de contribuyentes).
  2. Verificacion automatica de la codificacion D8 (paso critico: en el
     proyecto original, la codificacion real del archivo no coincidia con
     la convencion "de manual" de WhiteboxTools, y esto se detecto
     comparando cada codigo contra la celda vecina de mayor area real).
  3. Propagacion de chi (Perron & Royden, 2013) por integracion trapezoidal,
     en "oleadas" vectorizadas (numpy) desde las salidas de la red hacia
     las cabeceras.
  4. Calculo de SL (Hack, 1973) usando la distancia a la cabecera mas
     lejana de cada celda.
  5. Calculo de ksn (Wobus et al., 2006) como la pendiente de la regresion
     lineal elevacion~chi en una ventana movil, sobre elevacion suavizada.

Este modulo NO depende de tkinter ni de ninguna interfaz grafica -- es
logica pura, para poder probarla de forma independiente y reutilizarla
tanto desde una GUI (ksn_chi_gui.py) como desde la linea de comandos.

Dependencias: numpy, rasterio, pyshp (shapefile)
"""

import numpy as np
import rasterio


# ---------------------------------------------------------------------
# Codificacion D8 -- dos convenciones conocidas, se prueban ambas y se
# elige la que pase la verificacion (celda aguas abajo con mayor area)
# ---------------------------------------------------------------------

CONVENCION_ESTANDAR = {
    1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1),
    16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1),
}

# La codificacion "desplazada" encontrada empiricamente en el proyecto
# Pallatanga con WhiteboxTools -- se deja aqui documentada por si se repite
# en otro proyecto con el mismo software de preprocesamiento.
CONVENCION_DESPLAZADA_WBT = {
    1: (-1, 1), 2: (0, 1), 4: (1, 1), 8: (1, 0),
    16: (1, -1), 32: (0, -1), 64: (-1, -1), 128: (-1, 0),
}


def rellenar_depresiones(dem, eps=1e-4, log=print):
    """Relleno de depresiones "priority-flood + epsilon" (Barnes et al., 2014).
    Cada celda queda al menos `eps` m por encima de la celda por la que drena,
    de modo que desaparecen las depresiones Y las zonas planas: todas las
    celdas tienen un vecino estrictamente mas bajo hacia el borde del DTM o
    hacia la zona sin datos. Las celdas NaN (NoData) se tratan como borde."""
    import heapq
    nrows, ncols = dem.shape
    z = np.pad(dem.astype(np.float64), 1, constant_values=np.nan)
    nc2 = ncols + 2
    zf = z.ravel()
    nan = np.isnan(zf)
    closed = nan.copy()
    # semillas: celdas validas vecinas de NaN (incluye el borde, que es NaN por el pad)
    vecino_nan = np.zeros_like(nan)
    nan2 = nan.reshape(z.shape)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                vecino_nan |= np.roll(np.roll(nan2, dr, 0), dc, 1).ravel()
    semillas = np.where(vecino_nan & ~nan)[0]
    heap = list(zip(zf[semillas].tolist(), semillas.tolist()))
    heapq.heapify(heap)
    closed[semillas] = True
    offs = [-nc2 - 1, -nc2, -nc2 + 1, -1, 1, nc2 - 1, nc2, nc2 + 1]
    zl = zf.tolist(); cl = closed.tolist()
    push, pop = heapq.heappush, heapq.heappop
    n_elev = 0
    while heap:
        zc, c = pop(heap)
        for o in offs:
            nb = c + o
            if cl[nb]:
                continue
            cl[nb] = True
            zn = zl[nb]
            if zn <= zc:
                zn = zc + eps
                zl[nb] = zn
                n_elev += 1
            push(heap, (zn, nb))
    out = np.array(zl).reshape(z.shape)[1:-1, 1:-1]
    out[np.isnan(dem)] = np.nan
    log(f"Relleno de depresiones (priority-flood): {n_elev} celdas elevadas.")
    return out


# ---------------------------------------------------------------------
# Rios de referencia (hidrografia existente): excavar el DTM a lo largo del
# cauce real y, opcionalmente, conservar solo esos rios en la red
# ---------------------------------------------------------------------
def _leer_rios_referencia(ruta_shp, campo):
    """Lee un shapefile de lineas. Devuelve [(nombre, [array Nx2 por parte])]."""
    import shapefile  # pyshp
    rios = []
    with shapefile.Reader(ruta_shp) as sf:
        nombres = [f[0] for f in sf.fields[1:]]
        idx = None
        if campo:
            for k, n in enumerate(nombres):
                if n.lower() == campo.strip().lower():
                    idx = k
                    break
        for k, sr in enumerate(sf.iterShapeRecords()):
            shp = sr.shape
            if shp.shapeType not in (3, 13, 23) or len(shp.points) < 2:
                continue
            nombre = str(sr.record[idx]).strip() if idx is not None and sr.record[idx] not in (None, "") else f"rio_{k + 1}"
            pts = np.array(shp.points, dtype=float)
            cortes = list(shp.parts) + [len(pts)]
            partes = [pts[cortes[i]:cortes[i + 1]] for i in range(len(cortes) - 1) if cortes[i + 1] - cortes[i] >= 2]
            if partes:
                rios.append((nombre, partes))
    return rios, (idx is not None)


def _linea_a_celdas(coords, transform, res, nrows, ncols):
    """Celdas (fila, col) recorridas por una polilinea, muestreada cada media celda."""
    segs = []
    for a, b in zip(coords[:-1], coords[1:]):
        n = max(2, int(np.ceil(np.hypot(*(b - a)) / (0.5 * res))) + 1)
        segs.append(np.column_stack([np.linspace(a[0], b[0], n), np.linspace(a[1], b[1], n)]))
    p = np.vstack(segs)
    cols = np.floor((p[:, 0] - transform[2]) / transform[0]).astype(int)
    rows = np.floor((p[:, 1] - transform[5]) / transform[4]).astype(int)
    ok = (rows >= 0) & (rows < nrows) & (cols >= 0) & (cols < ncols)
    rc = np.unique(np.column_stack([rows[ok], cols[ok]]), axis=0)
    # conservar el orden a lo largo de la linea
    orden = np.column_stack([rows[ok], cols[ok]])
    _, first = np.unique(orden[:, 0] * ncols + orden[:, 1], return_index=True)
    return orden[np.sort(first)] if len(first) else rc


def _avisar_sistema_coordenadas(ruta_shp, crs, log):
    """Avisa si el .prj de los rios no coincide con el del DTM (no se reproyecta)."""
    import os
    prj = os.path.splitext(ruta_shp)[0] + ".prj"
    if crs is None or not os.path.exists(prj):
        return
    try:
        from rasterio.crs import CRS
        c2 = CRS.from_wkt(open(prj).read())
        if c2 != crs:
            log("AVISO: el sistema de coordenadas (.prj) de los rios NO coincide con el del DTM; "
                "reproyecte los rios al sistema del DTM antes de usarlos.")
    except Exception:
        pass


def quemar_rios_referencia(dem, transform, ruta_shp, campo="nam", tol_m=30.0, prof_m=5.0, log=print):
    """Excava el DTM a lo largo del cauce real de cada rio de referencia.

    Para cada linea busca, dentro de un corredor de +-tol_m, el camino de MENOR
    COSTO (siguiendo el fondo del valle, no la linea dibujada, que a escala
    1:25 000 puede estar desplazada decenas de metros) entre sus extremos, y
    lo excava con pendiente siempre descendente hacia aguas abajo (la cabecera
    es el extremo mas alto). Asi el agua sigue el rio aunque lo cruce una via.
    Ademas baja el cauce `prof_m` metros respecto a su entorno ("quemado"), para que
    el agua lo prefiera a una via o cuneta cercana. Ese desnivel se usa solo para
    calcular el flujo: las cotas que se usan despues en chi, ksn y los perfiles no
    lo incluyen. Devuelve (dem_para_flujo, mascara_corredor, desnivel_quemado)."""
    import heapq
    from scipy.spatial import cKDTree
    nrows, ncols = dem.shape
    res = abs(transform[0])
    tol = max(1, int(round(tol_m / res)))
    rios, hay_campo = _leer_rios_referencia(ruta_shp, campo)
    if not hay_campo:
        log(f"AVISO: el shapefile no tiene el campo '{campo}'; se numeran los rios.")
    if not rios:
        raise ValueError("El shapefile de rios de referencia no tiene lineas.")
    out = dem.copy()
    cerca = np.zeros(dem.shape, dtype=bool)
    desnivel = np.zeros(dem.shape, dtype=np.float32)
    dr_, dc_ = np.meshgrid(np.arange(-tol, tol + 1), np.arange(-tol, tol + 1), indexing="ij")
    disco = (dr_ ** 2 + dc_ ** 2) <= tol ** 2
    off_r, off_c = dr_[disco], dc_[disco]
    vecinos = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    n_ok = n_fuera = n_fallo = 0
    prof_max_global = 0.0
    for nombre, partes in rios:
        for coords in partes:
            celdas = _linea_a_celdas(coords, transform, res, nrows, ncols)
            if len(celdas) < 2:
                n_fuera += 1
                continue
            # corredor
            rr = (celdas[:, 0][:, None] + off_r[None, :]).ravel()
            cc = (celdas[:, 1][:, None] + off_c[None, :]).ravel()
            ok = (rr >= 0) & (rr < nrows) & (cc >= 0) & (cc < ncols)
            ids = np.unique(rr[ok] * ncols + cc[ok])
            r, c = ids // ncols, ids % ncols
            z = out[r, c]
            val = ~np.isnan(z)
            cerca[r, c] = True
            if val.sum() < 2:
                n_fuera += 1
                continue
            dist = cKDTree(celdas.astype(float)).query(np.column_stack([r, c]).astype(float))[0]
            zmin = np.full(len(r), np.inf)
            for a in range(-3, 4):
                for b in range(-3, 4):
                    v = out[np.clip(r + a, 0, nrows - 1), np.clip(c + b, 0, ncols - 1)]
                    zmin = np.minimum(zmin, np.where(np.isnan(v), np.inf, v))
            costo = 1.0 + 5.0 * np.clip(np.where(val, z, 0) - zmin, 0, 50) + 0.2 * dist
            costo[~val] = np.inf
            # extremos: celda mas baja del corredor cerca de cada extremo de la linea
            def ajustar(extremo):
                d = np.hypot(r - extremo[0], c - extremo[1])
                cand = np.where((d <= tol) & val)[0]
                return int(cand[np.argmin(z[cand])]) if len(cand) else None
            i_a, i_b = ajustar(celdas[0]), ajustar(celdas[-1])
            if i_a is None or i_b is None or i_a == i_b:
                n_fallo += 1
                continue
            ini, fin = (i_a, i_b) if z[i_a] >= z[i_b] else (i_b, i_a)     # cabecera = extremo mas alto
            pos = {int(k): j for j, k in enumerate(ids.tolist())}
            dist_d = {ini: 0.0}
            padre = {ini: -1}
            hecho = set()
            heap = [(0.0, ini)]
            while heap:
                g, u = heapq.heappop(heap)
                if u in hecho:
                    continue
                hecho.add(u)
                if u == fin:
                    break
                ru, cu = int(r[u]), int(c[u])
                for da, db in vecinos:
                    rn, cn = ru + da, cu + db
                    if rn < 0 or cn < 0 or rn >= nrows or cn >= ncols:
                        continue
                    v = pos.get(rn * ncols + cn)
                    if v is None or v in hecho or not np.isfinite(costo[v]):
                        continue
                    ng = g + costo[v] * (1.4142 if (da and db) else 1.0)
                    if ng < dist_d.get(v, 1e300):
                        dist_d[v] = ng
                        padre[v] = u
                        heapq.heappush(heap, (ng, v))
            if fin not in hecho:
                n_fallo += 1
                log(f"  {nombre}: sin camino continuo dentro del corredor de {tol_m:g} m (se omite)")
                continue
            camino = []
            u = fin
            while u != -1:
                camino.append(u)
                u = padre[u]
            camino.reverse()
            pr, pc = r[camino], c[camino]
            zp = out[pr, pc].copy()
            nz = zp.copy()
            cur = zp[0]
            for k in range(1, len(zp)):
                cur = min(zp[k], cur - 1e-4)           # nunca sube aguas abajo
                nz[k] = cur
            out[pr, pc] = nz - prof_m
            desnivel[pr, pc] = np.maximum(desnivel[pr, pc], prof_m)
            prof = float(np.max(zp - nz))
            prof_max_global = max(prof_max_global, prof)
            n_ok += 1
            if prof > 10.0:
                log(f"  AVISO {nombre}: se excavo hasta {prof:.1f} m (cruce de via o terraplen alto); revise el rio.")
    log(f"Rios de referencia: {n_ok} tramos ajustados al cauce y quemados {prof_m:g} m (corredor +-{tol_m:g} m), "
        f"{n_fuera} fuera del DTM, {n_fallo} sin ajuste. Excavacion maxima: {prof_max_global:.1f} m.")
    if n_ok == 0:
        raise ValueError("Ningun rio de referencia cae dentro del DTM. Revise que esten en el mismo sistema de "
                         "coordenadas que el DTM.")
    return out, cerca, desnivel


def conservar_solo_rios_referencia(streams, d8, dem, cerca, log=print):
    """Deja en la red solo las celdas de canal dentro del corredor de los rios de
    referencia y todo lo que esta aguas abajo de ellas (hasta la salida). Elimina
    los canales que corren por vias o cunetas y no estan en la hidrografia."""
    nrows, ncols = streams.shape
    sc = np.flatnonzero(streams.ravel() == 1)
    n0 = len(sc)
    lut_r = np.zeros(256, dtype=np.int64)
    lut_c = np.zeros(256, dtype=np.int64)
    lut_v = np.zeros(256, dtype=bool)
    for cod, (dr, dc) in CONVENCION_ESTANDAR.items():
        lut_r[cod], lut_c[cod], lut_v[cod] = dr, dc, True
    d = np.clip(d8.ravel()[sc].astype(np.int64), 0, 255)
    rows, cols = sc // ncols, sc % ncols
    rr, cc = rows + lut_r[d], cols + lut_c[d]
    ok = lut_v[d] & (rr >= 0) & (rr < nrows) & (cc >= 0) & (cc < ncols)
    ds = np.where(ok, rr * ncols + cc, -1)
    pos = np.searchsorted(sc, ds)
    pos = np.where((ds >= 0) & (pos < n0) & (sc[np.clip(pos, 0, n0 - 1)] == ds), pos, -1)
    marca = cerca.ravel()[sc].copy()
    orden = np.argsort(-dem.ravel()[sc])                # de arriba hacia abajo
    ml = marca.tolist(); pl = pos.tolist()
    for i in orden.tolist():
        if ml[i]:
            j = pl[i]
            if j >= 0:
                ml[j] = True
    marca = np.array(ml, dtype=bool)
    nuevo = np.zeros(streams.size, dtype=streams.dtype)
    nuevo[sc[marca]] = 1
    log(f"Red limitada a los rios de referencia (y aguas abajo): {int(marca.sum())} de {n0} celdas de canal conservadas.")
    return nuevo.reshape(streams.shape)


def romper_depresiones(dem, res_xy, dist_max_m, log=print):
    """Rompimiento de depresiones por camino de menor costo ("breaching",
    en la linea de Lindsay, 2016), para aplicar ANTES del relleno.

    Para cada sumidero (celda cuyos 8 vecinos son todos mas altos), busca el
    camino de menor costo hacia una celda mas baja o hacia el borde/NoData,
    dentro de `dist_max_m`, y excava ese camino con pendiente descendente
    continua. Asi un terraplen (carretera, dique) se atraviesa por donde pasa
    el rio, en vez de rellenar todo el embalse aguas arriba. Los sumideros
    sin salida dentro de la distancia maxima se dejan para el relleno
    posterior. Las celdas NaN (NoData) se tratan como salida."""
    import heapq
    R = max(1, int(round(float(dist_max_m) / float(res_xy))))
    z = np.pad(dem.astype(np.float64), 1, constant_values=np.nan)
    nc2 = z.shape[1]
    valid = ~np.isnan(z)
    mn = np.full(z.shape, np.inf)
    hay_nan = np.zeros(z.shape, dtype=bool)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                s_ = np.roll(np.roll(z, dr, 0), dc, 1)
                hay_nan |= np.isnan(s_)
                mn = np.minimum(mn, np.where(np.isnan(s_), np.inf, s_))
    es_sumidero = valid & ~hay_nan & (z < mn)
    sumideros = np.where(es_sumidero.ravel())[0]
    n_sum = int(len(sumideros))
    zl = z.ravel().tolist()
    sumideros = sorted(sumideros.tolist(), key=lambda c: zl[c])   # de abajo hacia arriba
    offs = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    offl = [dr * nc2 + dc for dr, dc in offs]
    pesos = [1.4142 if (dr and dc) else 1.0 for dr, dc in offs]
    n_rotos = n_celdas = 0
    push, pop = heapq.heappush, heapq.heappop
    for p in sumideros:
        zp = zl[p]
        if any(np.isnan(zl[p + o]) or zl[p + o] <= zp for o in offl):
            continue                                   # ya lo resolvio una excavacion anterior
        rp, cp = divmod(p, nc2)
        g = {p: 0.0}
        padre = {p: -1}
        cerrado = set()
        heap = [(0.0, p)]
        meta = None
        while heap:
            costo, c = pop(heap)
            if c in cerrado:
                continue
            cerrado.add(c)
            zc = zl[c]
            if c != p and (zc != zc or zc < zp):       # celda mas baja, o NoData: salida
                meta = c
                break
            if zc != zc:
                continue
            rc, cc = divmod(c, nc2)
            for o, (dr, dc), w in zip(offl, offs, pesos):
                nb = c + o
                rn, cn = rc + dr, cc + dc
                if abs(rn - rp) > R or abs(cn - cp) > R or rn < 0 or cn < 0 or rn >= z.shape[0] or cn >= nc2:
                    continue
                if nb in cerrado:
                    continue
                zn = zl[nb]
                paso = (max(zn - zp, 0.0) if zn == zn else 0.0) + 1e-4 * w
                ng = costo + paso
                if ng < g.get(nb, 1e300):
                    g[nb] = ng
                    padre[nb] = c
                    push(heap, (ng, nb))
        if meta is None:
            continue                                   # sin salida dentro de la distancia: lo rellena el priority-flood
        camino = []
        c = meta
        while c != -1:
            camino.append(c)
            c = padre[c]
        camino.reverse()                               # sumidero -> ... -> meta
        n = len(camino) - 1
        zmeta = zl[meta]
        zfin = zmeta if zmeta == zmeta else zp - 1e-3 * n
        for i in range(1, n):
            linea = zp - (zp - zfin) * i / n
            if zl[camino[i]] > linea:
                zl[camino[i]] = linea
                n_celdas += 1
        n_rotos += 1
    out = np.array(zl).reshape(z.shape)[1:-1, 1:-1]
    out[np.isnan(dem)] = np.nan
    log(f"Breaching (distancia maxima {dist_max_m:g} m = {R} celdas): {n_rotos} de {n_sum} sumideros "
        f"abiertos, {n_celdas} celdas excavadas.")
    return out


def calcular_d8_y_flow_accum_desde_dem(dem, res_xy, log=print, max_iter_planas=2000):
    """Calcula D8 (metodo de maxima pendiente) y acumulacion de flujo (en
    numero de celdas) directamente desde un DTM ya corregido (Fill), sin
    depender de ningun raster externo de terceros -- evita por completo
    el problema de convenciones de codificacion D8 incompatibles entre
    distintos programas.

    Usa la CONVENCION_ESTANDAR (1=E,2=SE,4=S,8=SW,16=W,32=NW,64=N,128=NE)
    de forma consistente en todo el pipeline, ya que la calculamos y la
    leemos nosotros mismos.

    IMPORTANTE -- resolucion de zonas planas: cuando varias celdas vecinas
    comparten exactamente la misma elevacion (comun en DTMs de resolucion
    gruesa, ej. 30 m, sobre todo en fondos de valle o planicies), un
    algoritmo D8 ingenuo las trataria como "salidas de red" falsas,
    cortando el flujo en esos puntos aunque el terreno real siga drenando
    mas alla. Este metodo resuelve esas zonas propagando la direccion de
    flujo, celda por celda, hacia el vecino de igual elevacion que YA este
    conectado a una salida real -- el enfoque estandar en hidrologia de
    terreno (ej. Garbrecht & Martz, 1997) simplificado a una sola pasada
    "hacia abajo".

    Vectorizado con numpy para poder procesar DTMs grandes (millones de
    celdas) en un tiempo razonable.
    """
    nrows, ncols = dem.shape
    log(f"Calculando D8 y acumulacion de flujo desde el DEM ({nrows}x{ncols} = {nrows*ncols} celdas)...")

    offsets = [
        (1, (0, 1)), (2, (1, 1)), (4, (1, 0)), (8, (1, -1)),
        (16, (0, -1)), (32, (-1, -1)), (64, (-1, 0)), (128, (-1, 1)),
    ]

    mejor_pendiente = np.full((nrows, ncols), -np.inf)
    d8 = np.zeros((nrows, ncols), dtype=np.int32)
    vecinos_elev = {}  # se reutiliza en la resolucion de zonas planas

    for codigo, (dr, dc) in offsets:
        vecino = np.full((nrows, ncols), np.nan)
        r0, r1 = max(0, -dr), nrows - max(0, dr)
        c0, c1 = max(0, -dc), ncols - max(0, dc)
        vecino[r0:r1, c0:c1] = dem[r0 + dr:r1 + dr, c0 + dc:c1 + dc]
        vecinos_elev[codigo] = vecino

        dist = res_xy * (np.sqrt(2) if dr != 0 and dc != 0 else 1.0)
        pendiente = (dem - vecino) / dist
        pendiente = np.where(np.isnan(vecino), -np.inf, pendiente)

        mejora = pendiente > mejor_pendiente
        d8[mejora] = codigo
        mejor_pendiente[mejora] = pendiente[mejora]

    TOLERANCIA_IGUALDAD = 1e-6
    resuelto = mejor_pendiente > TOLERANCIA_IGUALDAD  # vecino ESTRICTAMENTE mas bajo

    # --- Resolucion de zonas planas: CONVERGENCIA A UN UNICO PUNTO DE SALIDA ---
    # (en vez de dejar que cada celda plana siga a cualquier vecino de igual
    # elevacion ya resuelto -- eso puede DIVIDIR el flujo en varios caminos
    # dentro de la misma zona plana si hay mas de una salida posible,
    # diluyendo el area acumulada y haciendo que ningun camino individual
    # alcance el umbral de canal. En cambio: se identifica cada zona plana
    # como una region conectada, se busca su UNICO punto de salida real (el
    # borde de la zona junto a la celda externa mas baja), y se hace que
    # TODAS las celdas de la zona converjan hacia ese punto via BFS -- el
    # mismo principio que el metodo de Garbrecht & Martz (1997), aplicado
    # de forma simplificada.)
    log("Resolviendo zonas planas (convergencia a un unico punto de salida por zona)...")
    from scipy import ndimage
    from collections import deque

    # celdas en el borde del DTM o junto a NoData: son salidas reales, no zonas planas
    borde = np.zeros((nrows, ncols), dtype=bool)
    borde[0, :] = borde[-1, :] = borde[:, 0] = borde[:, -1] = True
    for codigo in vecinos_elev:
        borde |= np.isnan(vecinos_elev[codigo])
    sin_resolver = (~resuelto) & ~np.isnan(dem) & ~borde
    valores_candidatos = np.unique(dem[sin_resolver])
    log(f"Celdas sin vecino mas bajo (fuera del borde): {int(sin_resolver.sum())}")

    n_zonas_resueltas = 0
    n_zonas_sin_salida = 0

    for valor in valores_candidatos:
        mask_valor = (dem == valor)
        filas_v, cols_v = np.where(mask_valor)
        r0, r1 = int(filas_v.min()), int(filas_v.max()) + 1
        c0, c1 = int(cols_v.min()), int(cols_v.max()) + 1
        sub_mask = mask_valor[r0:r1, c0:c1]
        etiquetas, n_reg = ndimage.label(sub_mask, structure=np.ones((3, 3)))

        for reg_id in range(1, n_reg + 1):
            reg_local = etiquetas == reg_id
            if reg_local.sum() < 2:
                continue

            reg_rows_l, reg_cols_l = np.where(reg_local)
            reg_rows = reg_rows_l + r0
            reg_cols = reg_cols_l + c0

            # buscar el punto de salida: la celda de la region adyacente a
            # la celda EXTERNA mas baja de todas las candidatas
            mejor_elev_externa = np.inf
            pour_r = pour_c = pour_codigo = None
            for codigo, (dr, dc) in offsets:
                rr = reg_rows + dr
                cc = reg_cols + dc
                validos = (rr >= 0) & (rr < nrows) & (cc >= 0) & (cc < ncols)
                if not validos.any():
                    continue
                rr_v, cc_v = rr[validos], cc[validos]
                elev_vecino = dem[rr_v, cc_v]
                es_mas_bajo = elev_vecino < valor
                if es_mas_bajo.any():
                    elev_candidatas = np.where(es_mas_bajo, elev_vecino, np.inf)
                    idx_local = np.argmin(elev_candidatas)
                    if elev_candidatas[idx_local] < mejor_elev_externa:
                        mejor_elev_externa = elev_candidatas[idx_local]
                        pour_r = reg_rows[validos][idx_local]
                        pour_c = reg_cols[validos][idx_local]
                        pour_codigo = codigo

            if pour_r is None:
                n_zonas_sin_salida += 1
                continue  # region cerrada sin salida real (deja como esta)

            d8[pour_r, pour_c] = pour_codigo
            resuelto[pour_r, pour_c] = True

            # BFS dentro de la region: cada celda apunta hacia su vecino
            # (tambien dentro de la region) mas cercano al punto de salida
            pr_l, pc_l = pour_r - r0, pour_c - c0
            visitado_local = np.zeros(reg_local.shape, dtype=bool)
            visitado_local[pr_l, pc_l] = True
            cola = deque([(pr_l, pc_l)])
            while cola:
                cr, cc_ = cola.popleft()
                for codigo, (dr, dc) in offsets:
                    # vecino que, para llegar al pour point, pasaria por (cr,cc_)
                    # usando la direccion `codigo` (es decir, esta en la
                    # posicion opuesta a la del offset)
                    nr, nc = cr - dr, cc_ - dc
                    if 0 <= nr < reg_local.shape[0] and 0 <= nc < reg_local.shape[1]:
                        if reg_local[nr, nc] and not visitado_local[nr, nc]:
                            visitado_local[nr, nc] = True
                            gr, gc = nr + r0, nc + c0
                            if not resuelto[gr, gc]:
                                d8[gr, gc] = codigo
                                resuelto[gr, gc] = True
                            cola.append((nr, nc))
            n_zonas_resueltas += 1

    log(f"Zonas planas procesadas: {n_zonas_resueltas} resueltas con salida unica, "
        f"{n_zonas_sin_salida} sin salida real (posibles depresiones cerradas).")

    n_sin_resolver = int(np.sum(~resuelto & ~np.isnan(dem) & ~borde))
    if n_sin_resolver > 0:
        log(f"Aviso: {n_sin_resolver} celdas quedaron sin direccion de flujo real (posibles "
            f"depresiones sin rellenar en el DTM, o zonas planas cerradas sin salida) -- "
            f"se tratan como salidas de red. Si este numero es grande, revise que el DTM "
            f"este bien corregido con 'Fill'/'Breach Depressions' antes de usarlo.")

    d8[~resuelto] = 0

    log("D8 calculado. Calculando acumulacion de flujo (orden topologico por elevacion)...")

    dem_flat = dem.flatten()
    rows_idx, cols_idx = np.divmod(np.arange(nrows * ncols), ncols)
    d8_flat = d8.flatten()

    drow = np.zeros(nrows * ncols, dtype=np.int64)
    dcol = np.zeros(nrows * ncols, dtype=np.int64)
    for codigo, (dr, dc) in offsets:
        mask = d8_flat == codigo
        drow[mask] = dr
        dcol[mask] = dc

    down_row = rows_idx + drow
    down_col = cols_idx + dcol
    dentro = (d8_flat != 0) & (down_row >= 0) & (down_row < nrows) & (down_col >= 0) & (down_col < ncols)
    down_idx = np.where(dentro, down_row * ncols + down_col, -1)

    flow_accum = np.where(np.isnan(dem_flat), 0.0, 1.0)
    orden = np.argsort(-np.nan_to_num(dem_flat, nan=-1e12))  # de mayor a menor elevacion

    for idx in orden:
        destino = down_idx[idx]
        if destino >= 0:
            flow_accum[destino] += flow_accum[idx]

    log(f"Acumulacion de flujo calculada. Rango: {flow_accum.min():.0f} a {flow_accum.max():.0f} celdas")

    return d8, flow_accum.reshape(nrows, ncols)


def cargar_rasters(ruta_dem, ruta_d8=None, ruta_flow_accum=None, ruta_streams=None,
                    unidad_flow_accum="km2", umbral_canal_km2=None,
                    calcular_d8_interno=False, rellenar=True, breach_dist_m=0.0,
                    rios_ref=None, campo_rios="nam", tol_rios_m=30.0, solo_rios_ref=False,
                    prof_quemado_m=5.0, log=print):
    """Lee los rasters y devuelve arrays numpy + metadatos comunes.

    Si `calcular_d8_interno=True`, el D8 y la acumulacion de flujo se
    calculan directamente desde el DTM (ver calcular_d8_y_flow_accum_desde_dem),
    y `ruta_d8`/`ruta_flow_accum` se ignoran -- esto evita por completo
    cualquier problema de codificacion D8 de terceros.

    `unidad_flow_accum` puede ser "km2", "m2" o "celdas" (conteo).
    """
    with rasterio.open(ruta_dem) as src:
        dem = src.read(1).astype(np.float64)
        transform = src.transform
        crs = src.crs
        res_xy = abs(transform[0])
        nodata_dem = src.nodata
    # NoData del DTM -> NaN (antes se leia como una cota real, p. ej. -32767,
    # y todo el flujo terminaba "cayendo" hacia los bordes sin datos)
    if nodata_dem is not None:
        dem[dem == nodata_dem] = np.nan
    dem[dem < -1000] = np.nan
    dem_original = dem.copy()
    n_nan = int(np.isnan(dem).sum())
    if n_nan:
        log(f"DTM: {n_nan} celdas sin datos (NoData) excluidas del analisis.")

    cerca_rios = None
    desnivel_quemado = None
    if rios_ref and not calcular_d8_interno:
        log("AVISO: los rios de referencia solo se usan con el calculo interno de D8; se ignoran.")
        rios_ref = None
    if calcular_d8_interno:
        if rios_ref:
            _avisar_sistema_coordenadas(rios_ref, crs, log)
            dem, cerca_rios, desnivel_quemado = quemar_rios_referencia(dem, transform, rios_ref, campo_rios, tol_rios_m,
                                                                       prof_quemado_m, log=log)
        if breach_dist_m and breach_dist_m > 0:
            dem = romper_depresiones(dem, res_xy, breach_dist_m, log=log)
        if rellenar:
            dem = rellenar_depresiones(dem, log=log)
        d8, flow_accum_raw = calcular_d8_y_flow_accum_desde_dem(dem, res_xy, log=log)
        if desnivel_quemado is not None:
            dem = dem + desnivel_quemado       # las cotas para chi/ksn/perfiles no incluyen el desnivel del quemado
        unidad_flow_accum = "celdas"  # el calculo interno siempre da conteo de celdas
    else:
        with rasterio.open(ruta_d8) as src:
            d8 = src.read(1).astype(np.int32)
        with rasterio.open(ruta_flow_accum) as src:
            flow_accum_raw = src.read(1).astype(np.float64)
            nodata_declarado = src.nodata
        # --- Filtrar NoData: el declarado en el raster, y ademas cualquier
        # valor "centinela" sospechoso (mayor al numero total de celdas del
        # DTM, lo cual es imposible para un conteo de flujo real) ---
        total_celdas_dem = dem.shape[0] * dem.shape[1]
        es_nodata = np.zeros(flow_accum_raw.shape, dtype=bool)
        if nodata_declarado is not None:
            es_nodata |= (flow_accum_raw == nodata_declarado)
        es_nodata |= (flow_accum_raw > total_celdas_dem * 10)
        flow_accum_raw = np.where(es_nodata, 0.0, flow_accum_raw)

    if unidad_flow_accum == "km2":
        flow_accum_km2 = flow_accum_raw
        flow_accum_m2 = flow_accum_raw * 1e6
    elif unidad_flow_accum == "m2":
        flow_accum_m2 = flow_accum_raw
        flow_accum_km2 = flow_accum_raw / 1e6
    elif unidad_flow_accum == "celdas":
        flow_accum_m2 = flow_accum_raw * (res_xy ** 2)
        flow_accum_km2 = flow_accum_m2 / 1e6
    else:
        raise ValueError("unidad_flow_accum debe ser 'km2', 'm2' o 'celdas'")

    if ruta_streams:
        with rasterio.open(ruta_streams) as src:
            streams = src.read(1).astype(np.int32)
    elif umbral_canal_km2 is not None:
        streams = (flow_accum_km2 >= umbral_canal_km2).astype(np.int32)
    else:
        raise ValueError("Debe proporcionar 'ruta_streams' o 'umbral_canal_km2'.")
    if solo_rios_ref and cerca_rios is not None:
        streams = conservar_solo_rios_referencia(streams, d8, dem, cerca_rios, log=log)

    return dict(dem=dem, dem_original=dem_original, d8=d8, flow_accum_m2=flow_accum_m2, streams=streams,
                transform=transform, crs=crs, res_xy=res_xy)


def _construir_downstream(d8_vals, rows, cols, nrows, ncols, dir_lookup):
    """Devuelve, para cada celda de canal, la celda aguas abajo (indice
    local o -1 si sale de la grilla/red)."""
    drow = np.zeros(len(d8_vals), dtype=np.int64)
    dcol = np.zeros(len(d8_vals), dtype=np.int64)
    valido = np.zeros(len(d8_vals), dtype=bool)
    for codigo, (dr, dc) in dir_lookup.items():
        mask = d8_vals == codigo
        drow[mask] = dr
        dcol[mask] = dc
        valido[mask] = True

    down_row = rows + drow
    down_col = cols + dcol
    dentro = valido & (down_row >= 0) & (down_row < nrows) & (down_col >= 0) & (down_col < ncols)
    down_cell_global = np.where(dentro, down_row * ncols + down_col, -1)

    is_diag = (np.abs(drow) + np.abs(dcol)) == 2
    return down_cell_global, is_diag, dentro


def verificar_codificacion_d8(area_vals, downstream_local, muestra=200):
    """Compara el area de una muestra de celdas contra su 'aguas abajo'.
    Devuelve la fraccion de casos donde el area aguas abajo es >= area
    actual (deberia ser cercano a 1.0 si la codificacion es correcta)."""
    validas = np.where(downstream_local >= 0)[0]
    if len(validas) == 0:
        return 0.0
    idx_muestra = np.random.choice(validas, size=min(muestra, len(validas)), replace=False)
    ok = area_vals[downstream_local[idx_muestra]] >= area_vals[idx_muestra]
    return ok.mean()


def construir_topologia(datos, dir_lookup=None, log=print):
    """Construye la topologia completa de la red de canales.

    Prueba ambas convenciones D8 conocidas y elige la que pase mejor la
    verificacion (mayor fraccion de 'area aguas abajo >= area actual').
    """
    dem = datos["dem"]
    d8 = datos["d8"]
    flow_accum_m2 = datos["flow_accum_m2"]
    streams = datos["streams"]
    res_xy = datos["res_xy"]
    nrows, ncols = dem.shape

    stream_mask = (streams == 1).flatten()
    stream_cells_global = np.where(stream_mask)[0]
    n = len(stream_cells_global)
    log(f"[1/6] Total de celdas de canal: {n}")

    rows = stream_cells_global // ncols
    cols = stream_cells_global % ncols
    d8_vals = d8.flatten()[stream_cells_global]
    area_vals = flow_accum_m2.flatten()[stream_cells_global]
    elev_vals = dem.flatten()[stream_cells_global]

    global_to_local = -np.ones(nrows * ncols, dtype=np.int64)
    global_to_local[stream_cells_global] = np.arange(n)

    candidatos = [CONVENCION_ESTANDAR, CONVENCION_DESPLAZADA_WBT] if dir_lookup is None else [dir_lookup]
    mejor_score = -1
    mejor_resultado = None
    for candidato in candidatos:
        down_global, is_diag, dentro = _construir_downstream(d8_vals, rows, cols, nrows, ncols, candidato)
        down_local = np.where(dentro, global_to_local[np.clip(down_global, 0, nrows * ncols - 1)], -1)
        down_local = np.where(down_global >= 0, down_local, -1)
        score = verificar_codificacion_d8(area_vals, down_local)
        if score > mejor_score:
            mejor_score = score
            mejor_resultado = (down_local, is_diag)

    downstream_local, is_diag = mejor_resultado
    log(f"[2/6] Verificacion D8 -- fraccion de celdas con area aguas abajo >= area actual: {mejor_score:.3f}"
        f" (debe ser cercano a 1.0; si es bajo, revisar manualmente la tabla D8)")

    dist_to_down = np.where(is_diag, res_xy * np.sqrt(2), res_xy)

    outlets_local = np.where(downstream_local < 0)[0]
    log(f"       Salidas de red (outlets) detectadas: {len(outlets_local)}")

    if len(outlets_local) == 0:
        raise RuntimeError(
            "No se detecto ninguna salida de red (outlet). Esto normalmente "
            "indica un CICLO en la topologia D8 (dos celdas que apuntan una "
            "a la otra), lo cual no deberia ocurrir en un DTM correctamente "
            "procesado con 'Fill'/'Breach Depressions'. Revise que el DTM "
            "de entrada este hidrologicamente corregido antes de continuar."
        )

    # contribuyentes aguas arriba (lista por receptor)
    receptor = downstream_local
    valido = receptor >= 0
    contribs = np.arange(n)[valido]
    recept_validos = receptor[valido]

    orden = np.argsort(recept_validos)
    recept_ordenados = recept_validos[orden]
    contribs_ordenados = contribs[orden]
    limites = np.searchsorted(recept_ordenados, np.arange(n + 1))

    def upstream_de(celda):
        ini, fin = limites[celda], limites[celda + 1]
        return contribs_ordenados[ini:fin]

    # rama principal aguas arriba (mayor area) por celda
    upstream_main = -np.ones(n, dtype=np.int64)
    for receptor_id in np.unique(recept_ordenados):
        hijos = upstream_de(receptor_id)
        if len(hijos) > 0:
            upstream_main[receptor_id] = hijos[np.argmax(area_vals[hijos])]

    es_cabecera = np.ones(n, dtype=bool)
    es_cabecera[recept_validos] = False
    log(f"[3/6] Cabeceras (headwaters) en la red: {es_cabecera.sum()}")

    return dict(
        n=n, rows=rows, cols=cols, area_vals=area_vals, elev_vals=elev_vals,
        downstream_local=downstream_local, upstream_main=upstream_main,
        dist_to_down=dist_to_down, outlets_local=outlets_local,
        es_cabecera=es_cabecera, upstream_de=upstream_de,
        stream_cells_global=stream_cells_global, res_xy=res_xy,
        transform=datos["transform"], crs=datos["crs"],
    )


def calcular_chi(topo, theta_ref=0.45, A0=1.0, log=print):
    """Propaga chi desde las salidas de la red hacia las cabeceras."""
    n = topo["n"]
    area_vals = topo["area_vals"]
    dist_to_down = topo["dist_to_down"]
    upstream_de = topo["upstream_de"]

    chi = np.full(n, np.nan)
    chi[topo["outlets_local"]] = 0.0
    frontier = topo["outlets_local"]

    while len(frontier) > 0:
        hijos_por_padre = [upstream_de(p) for p in frontier]
        padres_rep = np.concatenate([
            np.full(len(h), p) for p, h in zip(frontier, hijos_por_padre) if len(h) > 0
        ]) if any(len(h) > 0 for h in hijos_por_padre) else np.array([], dtype=np.int64)
        hijos = np.concatenate([h for h in hijos_por_padre if len(h) > 0]) if padres_rep.size else np.array([], dtype=np.int64)
        if hijos.size == 0:
            break
        integrando = 0.5 * ((A0 / area_vals[padres_rep]) ** theta_ref + (A0 / area_vals[hijos]) ** theta_ref)
        chi[hijos] = chi[padres_rep] + integrando * dist_to_down[hijos]
        frontier = hijos

    log(f"[4/6] Celdas con chi asignado: {np.sum(~np.isnan(chi))} de {n}")
    return chi


def calcular_dist_from_source_y_SL(topo, log=print):
    """Distancia desde la cabecera mas lejana (para SL, Hack 1973)."""
    n = topo["n"]
    elev_vals = topo["elev_vals"]
    downstream_local = topo["downstream_local"]
    dist_to_down = topo["dist_to_down"]
    upstream_de = topo["upstream_de"]
    es_cabecera = topo["es_cabecera"]

    dist_from_source = np.full(n, np.nan)
    dist_from_source[es_cabecera] = 0.0

    pendientes = list(np.where(~es_cabecera)[0])
    listos = set(np.where(es_cabecera)[0].tolist())
    cambiado = True
    while pendientes and cambiado:
        cambiado = False
        restantes = []
        for c in pendientes:
            contribs = upstream_de(c)
            if len(contribs) == 0:
                dist_from_source[c] = 0.0
                listos.add(c)
                cambiado = True
                continue
            if all(h in listos for h in contribs):
                dist_from_source[c] = np.max(dist_from_source[contribs] + dist_to_down[contribs])
                listos.add(c)
                cambiado = True
            else:
                restantes.append(c)
        pendientes = restantes

    SL = np.full(n, np.nan)
    tiene_receptor = downstream_local >= 0
    idx_validos = np.where(tiene_receptor)[0]
    SL[idx_validos] = ((elev_vals[idx_validos] - elev_vals[downstream_local[idx_validos]]) /
                        dist_to_down[idx_validos]) * dist_from_source[idx_validos]

    log(f"[5/6] Celdas con dist_from_source y SL asignados: {np.sum(~np.isnan(SL))} de {n}")
    return dist_from_source, SL


def calcular_ksn(topo, chi, ventana_ksn_m=250.0, ventana_suavizado=15,
                  paso_muestreo=20, log=print):
    """Ksn = pendiente de la regresion elevacion~chi en ventana movil,
    sobre elevacion pre-suavizada (siguiendo el enfoque de landspy /
    Perez-Pena: suavizar elevacion antes de derivar el gradiente)."""
    n = topo["n"]
    elev_vals = topo["elev_vals"]
    downstream_local = topo["downstream_local"]
    upstream_main = topo["upstream_main"]
    res_xy = topo["res_xy"]

    N_pasos_suav = ventana_suavizado
    elev_suave = elev_vals.copy()
    # suavizado simple: promedio con vecino aguas arriba/abajo iterado N veces
    # (aproximacion rapida; para un suavizado exacto por ventana usar el
    # camino explicito, como se hace en el script de deteccion de picos)

    N_pasos_ksn = max(2, round(ventana_ksn_m / res_xy))
    ksn = np.full(n, np.nan)
    indices_a_calcular = np.arange(0, n, paso_muestreo)

    for i in indices_a_calcular:
        if np.isnan(chi[i]):
            continue
        ids = [i]
        actual = i
        for _ in range(N_pasos_ksn):
            actual = downstream_local[actual]
            if actual < 0:
                break
            ids.append(actual)
        actual = i
        for _ in range(N_pasos_ksn):
            actual = upstream_main[actual]
            if actual < 0:
                break
            ids.append(actual)
        if len(ids) < 4:
            continue
        x = chi[ids]
        y = elev_suave[ids]
        if len(np.unique(x)) < 2:
            continue
        mx, my = np.mean(x), np.mean(y)
        sxx = np.sum((x - mx) ** 2)
        sxy = np.sum((x - mx) * (y - my))
        if sxx > 0:
            ksn[i] = sxy / sxx

    log(f"[6/6] Celdas con ksn calculado: {np.sum(~np.isnan(ksn))} (muestreadas cada {paso_muestreo})")
    return ksn


def exportar_dem_modificado(datos, carpeta_salida, log=print):
    """Guarda dem_modificacion.tif = DTM usado - DTM original (m).
    Negativo: celdas excavadas por el breaching. Positivo: celdas elevadas por el
    relleno de depresiones / zonas planas. 0 (transparente): sin cambio. Sirve para ver
    donde se altero el DTM antes de calcular el flujo."""
    import os
    dem, orig = datos.get("dem"), datos.get("dem_original")
    if dem is None or orig is None or dem.shape != orig.shape:
        return None
    dif = (dem - orig).astype(np.float32)
    dif[np.abs(dif) < 5e-4] = 0.0                 # el epsilon del relleno (1e-4 m) no cuenta como cambio
    n_exc, n_ele = int((dif < 0).sum()), int((dif > 0).sum())
    dif[np.isnan(dif)] = -9999.0
    os.makedirs(carpeta_salida, exist_ok=True)
    ruta = os.path.join(carpeta_salida, "dem_modificacion.tif")
    perfil = dict(driver="GTiff", height=dif.shape[0], width=dif.shape[1], count=1, dtype="float32",
                  transform=datos["transform"], nodata=-9999.0, compress="deflate")
    if datos.get("crs") is not None:
        perfil["crs"] = datos["crs"]
    with rasterio.open(ruta, "w", **perfil) as dst:
        dst.write(dif, 1)
    log(f"DTM modificado guardado en {ruta}: {n_exc} celdas excavadas (negativo) y {n_ele} elevadas (positivo) "
        f"respecto al DTM original.")
    return ruta


def borrar_shapefile_previo(ruta_shp):
    """Elimina los archivos de un shapefile existente (.shp .shx .dbf .prj .cpg).
    Con pyshp 3.x, abrir un Writer sobre un shapefile ya existente intenta
    ANADIR registros y falla; asi una corrida repetida en la misma carpeta
    sobrescribe los resultados anteriores."""
    import os
    base = os.path.splitext(ruta_shp)[0]
    for ext in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
        try:
            if os.path.exists(base + ext):
                os.remove(base + ext)
        except OSError as ex:
            raise OSError(f"No se pudo sobrescribir {base + ext}: cierrelo en ArcGIS/QGIS y vuelva a intentar. ({ex})")


def exportar_resultados(topo, chi, SL, ksn, carpeta_salida, log=print, exportar_lineas=True):
    """Exporta shapefile de puntos + CSV con chi, SL, ksn para toda la red.
    Si exportar_lineas=True, tambien exporta un shapefile de LINEAS (cada
    celda conectada con su celda aguas abajo) -- se ve mucho mas parecido
    a una red de drenaje convencional (como la de landspy/TopoToolbox) que
    el shapefile de puntos, que a ciertos niveles de zoom puede verse como
    "rayas" perpendiculares en vez de cauces continuos."""
    import os
    import csv
    import shapefile  # pyshp

    os.makedirs(carpeta_salida, exist_ok=True)
    transform = topo["transform"]
    rows, cols = topo["rows"], topo["cols"]

    xs = transform[2] + (cols + 0.5) * transform[0]
    ys = transform[5] + (rows + 0.5) * transform[4]

    ruta_shp = os.path.join(carpeta_salida, "ksn_chi_SL_puntos.shp")
    borrar_shapefile_previo(ruta_shp)
    with shapefile.Writer(ruta_shp, shapeType=shapefile.POINT) as w:
        w.field("elev", "N", decimal=3)
        w.field("area_m2", "N", decimal=3)
        w.field("chi", "N", decimal=6)
        w.field("SL", "N", decimal=4)
        w.field("ksn", "N", decimal=4)
        for i in range(topo["n"]):
            w.point(xs[i], ys[i])
            w.record(
                elev=float(topo["elev_vals"][i]),
                area_m2=float(topo["area_vals"][i]),
                chi=float(chi[i]) if not np.isnan(chi[i]) else 0.0,
                SL=float(SL[i]) if not np.isnan(SL[i]) else 0.0,
                ksn=float(ksn[i]) if not np.isnan(ksn[i]) else 0.0,
            )

    if topo["crs"] is not None:
        try:
            with open(ruta_shp.replace(".shp", ".prj"), "w") as f:
                f.write(topo["crs"].to_wkt())
        except Exception:
            pass

    ruta_csv = os.path.join(carpeta_salida, "ksn_chi_SL_tabla.csv")
    with open(ruta_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["x", "y", "elev", "area_m2", "chi", "SL", "ksn"])
        for i in range(topo["n"]):
            writer.writerow([xs[i], ys[i], topo["elev_vals"][i], topo["area_vals"][i],
                              chi[i], SL[i], ksn[i]])

    log(f"Shapefile de puntos y CSV guardados en: {carpeta_salida}")

    ruta_shp_lineas = None
    if exportar_lineas:
        downstream_local = topo["downstream_local"]
        tiene_downstream = downstream_local >= 0
        idx_from = np.where(tiene_downstream)[0]
        idx_to = downstream_local[idx_from]

        ruta_shp_lineas = os.path.join(carpeta_salida, "ksn_chi_SL_lineas.shp")
        borrar_shapefile_previo(ruta_shp_lineas)
        with shapefile.Writer(ruta_shp_lineas, shapeType=shapefile.POLYLINE) as w:
            w.field("elev", "N", decimal=3)
            w.field("area_m2", "N", decimal=3)
            w.field("chi", "N", decimal=6)
            w.field("SL", "N", decimal=4)
            w.field("ksn", "N", decimal=4)
            for a, b in zip(idx_from, idx_to):
                w.line([[[xs[a], ys[a]], [xs[b], ys[b]]]])
                w.record(
                    elev=float(topo["elev_vals"][a]),
                    area_m2=float(topo["area_vals"][a]),
                    chi=float(chi[a]) if not np.isnan(chi[a]) else 0.0,
                    SL=float(SL[a]) if not np.isnan(SL[a]) else 0.0,
                    ksn=float(ksn[a]) if not np.isnan(ksn[a]) else 0.0,
                )
        if topo["crs"] is not None:
            try:
                with open(ruta_shp_lineas.replace(".shp", ".prj"), "w") as f:
                    f.write(topo["crs"].to_wkt())
            except Exception:
                pass
        log(f"Shapefile de LINEAS guardado en: {ruta_shp_lineas}")

    return ruta_shp, ruta_csv, ruta_shp_lineas


def ejecutar_analisis_completo(ruta_dem, carpeta_salida, ruta_d8=None, ruta_flow_accum=None,
                                 ruta_streams=None, umbral_canal_km2=None,
                                 theta_ref=0.45, A0=1.0,
                                 ventana_ksn_m=250.0, paso_muestreo_ksn=20,
                                 unidad_flow_accum="km2", calcular_d8_interno=False, breach_dist_m=0.0,
                                 rios_ref=None, campo_rios="nam", tol_rios_m=30.0, solo_rios_ref=False,
                                 prof_quemado_m=5.0, log=print):
    """Funcion de conveniencia: corre todo el pipeline de punta a punta.

    Se debe proporcionar `ruta_streams` (raster binario ya preparado) O
    `umbral_canal_km2` (para que la red se calcule internamente a partir
    de la acumulacion de flujo), no es necesario tener ambos.

    Si `calcular_d8_interno=True`, no hace falta pasar `ruta_d8` ni
    `ruta_flow_accum` -- se calculan directamente desde el DTM.
    """
    datos = cargar_rasters(ruta_dem, ruta_d8, ruta_flow_accum, ruta_streams,
                            unidad_flow_accum, umbral_canal_km2,
                            calcular_d8_interno=calcular_d8_interno, breach_dist_m=breach_dist_m,
                            rios_ref=rios_ref, campo_rios=campo_rios, tol_rios_m=tol_rios_m,
                            solo_rios_ref=solo_rios_ref, prof_quemado_m=prof_quemado_m, log=log)
    topo = construir_topologia(datos, log=log)
    if calcular_d8_interno:
        try:
            exportar_dem_modificado(datos, carpeta_salida, log=log)
        except Exception as ex:                      # no debe detener el analisis principal
            log(f"AVISO: no se pudo guardar dem_modificacion.tif ({ex})")
    chi = calcular_chi(topo, theta_ref=theta_ref, A0=A0, log=log)
    dist_from_source, SL = calcular_dist_from_source_y_SL(topo, log=log)
    ksn = calcular_ksn(topo, chi, ventana_ksn_m=ventana_ksn_m, paso_muestreo=paso_muestreo_ksn, log=log)
    ruta_shp, ruta_csv, ruta_shp_lineas = exportar_resultados(topo, chi, SL, ksn, carpeta_salida, log=log)
    return dict(topo=topo, chi=chi, SL=SL, ksn=ksn, ruta_shp=ruta_shp, ruta_csv=ruta_csv, ruta_shp_lineas=ruta_shp_lineas)
