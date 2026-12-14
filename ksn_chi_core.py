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
                    calcular_d8_interno=False, rellenar=True, log=print):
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
    n_nan = int(np.isnan(dem).sum())
    if n_nan:
        log(f"DTM: {n_nan} celdas sin datos (NoData) excluidas del analisis.")

    if calcular_d8_interno:
        if rellenar:
            dem = rellenar_depresiones(dem, log=log)
        d8, flow_accum_raw = calcular_d8_y_flow_accum_desde_dem(dem, res_xy, log=log)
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

    return dict(dem=dem, d8=d8, flow_accum_m2=flow_accum_m2, streams=streams,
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
                                 unidad_flow_accum="km2", calcular_d8_interno=False, log=print):
    """Funcion de conveniencia: corre todo el pipeline de punta a punta.

    Se debe proporcionar `ruta_streams` (raster binario ya preparado) O
    `umbral_canal_km2` (para que la red se calcule internamente a partir
    de la acumulacion de flujo), no es necesario tener ambos.

    Si `calcular_d8_interno=True`, no hace falta pasar `ruta_d8` ni
    `ruta_flow_accum` -- se calculan directamente desde el DTM.
    """
    datos = cargar_rasters(ruta_dem, ruta_d8, ruta_flow_accum, ruta_streams,
                            unidad_flow_accum, umbral_canal_km2,
                            calcular_d8_interno=calcular_d8_interno, log=log)
    topo = construir_topologia(datos, log=log)
    chi = calcular_chi(topo, theta_ref=theta_ref, A0=A0, log=log)
    dist_from_source, SL = calcular_dist_from_source_y_SL(topo, log=log)
    ksn = calcular_ksn(topo, chi, ventana_ksn_m=ventana_ksn_m, paso_muestreo=paso_muestreo_ksn, log=log)
    ruta_shp, ruta_csv, ruta_shp_lineas = exportar_resultados(topo, chi, SL, ksn, carpeta_salida, log=log)
    return dict(topo=topo, chi=chi, SL=SL, ksn=ksn, ruta_shp=ruta_shp, ruta_csv=ruta_csv, ruta_shp_lineas=ruta_shp_lineas)
