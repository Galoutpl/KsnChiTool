"""
PERFIL DE UN RIO: extraccion, calculo y exportacion
====================================================
Carrera de Geologia - UTPL | Dr. Galo Guamán J.

Toma la red ya construida por ksn_chi_core (topologia + chi de la red) y:
  1. Ubica la cabecera del rio a partir de una coordenada X, Y (se "engancha"
     a la celda de canal mas cercana dentro de un radio de busqueda).
  2. Sigue el D8 aguas abajo hasta la salida de la red, o hasta un punto de
     salida opcional dado por el usuario.
  3. Calcula a lo largo del rio: distancia desde la cabecera (Li), elevacion
     (Zi), chi (medido desde la salida de la RED, igual que en el mapa),
     area drenada, pendiente suavizada y ksn (pendiente de la regresion
     z~chi en una ventana movil, Perron & Royden 2013; Wobus et al. 2006).
  4. Grafica el perfil en 4 paneles (longitudinal, chi-z, ksn-distancia,
     pendiente-area) y exporta la tabla a Excel con el formato que usa la
     aplicacion PALEOPERFILES: Li | Zi | Chi | Ksn | Slope | Area_m2 | X | Y.

No depende de tkinter.
"""
import os
import numpy as np


# ---------------------------------------------------------------------
# 1. Ubicar celdas y trazar el rio
# ---------------------------------------------------------------------
def coord_a_celda_canal(topo, x, y, radio_m=100.0):
    """Celda de canal (indice local) mas cercana a (x, y) dentro de radio_m."""
    t = topo["transform"]
    xs = t[2] + (topo["cols"] + 0.5) * t[0]
    ys = t[5] + (topo["rows"] + 0.5) * t[4]
    d2 = (xs - x) ** 2 + (ys - y) ** 2
    i = int(np.argmin(d2))
    dist = float(np.sqrt(d2[i]))
    if dist > radio_m:
        raise ValueError(
            f"No hay ninguna celda de la red de canales a menos de {radio_m:.0f} m del punto "
            f"({x:.1f}, {y:.1f}); la mas cercana esta a {dist:.0f} m. Revise la coordenada "
            f"(mismo sistema de referencia que el DTM) o baje el umbral de area de la red.")
    return i, dist


def trazar_rio(topo, idx_cabecera, idx_salida=None, parar_en_confluencia=False, log=print):
    """Lista de indices locales desde la cabecera hasta la salida.
    Si parar_en_confluencia=True, el trazado termina donde el rio se une a un
    cauce de mayor area (es decir, donde deja de ser la rama principal): asi
    un afluente termina en su confluencia, como en los perfiles del manuscrito."""
    down = topo["downstream_local"]
    up_main = topo["upstream_main"]
    camino = [idx_cabecera]
    visitados = {idx_cabecera}
    actual = idx_cabecera
    while True:
        if idx_salida is not None and actual == idx_salida:
            break
        sig = down[actual]
        if sig < 0:
            break
        if parar_en_confluencia and up_main[sig] != actual:
            camino.append(sig)          # se incluye la celda de la confluencia
            log("El trazado termino en la confluencia con un cauce mayor.")
            break
        if sig in visitados:  # ciclo: no deberia ocurrir con un DTM corregido
            log("Aviso: se detecto un ciclo en el D8; el trazado se detuvo ahi.")
            break
        camino.append(sig)
        visitados.add(sig)
        actual = sig
    if idx_salida is not None and camino[-1] != idx_salida:
        log("Aviso: el punto de salida indicado no esta aguas abajo de la cabecera; "
            "el rio se trazo hasta la salida de la red.")
    return np.array(camino, dtype=np.int64)


# ---------------------------------------------------------------------
# 2. Calculos a lo largo del rio
# ---------------------------------------------------------------------
def _media_movil_distancia(L, v, ventana_m):
    """Media movil de v en una ventana de ancho ventana_m (en distancia)."""
    if ventana_m <= 0:
        return v.copy()
    h = ventana_m / 2.0
    lo = np.searchsorted(L, L - h, side="left")
    hi = np.searchsorted(L, L + h, side="right")
    c = np.concatenate([[0.0], np.cumsum(v)])
    return (c[hi] - c[lo]) / (hi - lo)


def _pendiente_movil(x, y, ventana, xorden):
    """Pendiente de la regresion y~x en una ventana movil definida sobre xorden
    (distancia, en m). Vectorizado con sumas acumuladas."""
    h = ventana / 2.0
    lo = np.searchsorted(xorden, xorden - h, side="left")
    hi = np.searchsorted(xorden, xorden + h, side="right")
    cx = np.concatenate([[0], np.cumsum(x)])
    cy = np.concatenate([[0], np.cumsum(y)])
    cxx = np.concatenate([[0], np.cumsum(x * x)])
    cxy = np.concatenate([[0], np.cumsum(x * y)])
    m = (hi - lo).astype(float)
    sx, sy = cx[hi] - cx[lo], cy[hi] - cy[lo]
    sxx, sxy = cxx[hi] - cxx[lo], cxy[hi] - cxy[lo]
    den = m * sxx - sx * sx
    with np.errstate(invalid="ignore", divide="ignore"):
        b = (m * sxy - sx * sy) / den
    b[(m < 3) | (np.abs(den) < 1e-12)] = np.nan
    return b


def _media_movil_puntos(v, ventana_puntos):
    """Media movil centrada de `ventana_puntos` celdas; en los extremos usa las
    celdas disponibles (equivale a pandas rolling(center=True, min_periods=1))."""
    n = len(v)
    h = ventana_puntos // 2
    i = np.arange(n)
    lo, hi = np.maximum(0, i - h), np.minimum(n, i + h + 1)
    c = np.concatenate([[0.0], np.cumsum(v)])
    return (c[hi] - c[lo]) / (hi - lo)


def _regresion_puntos(x, y, npoints):
    """Pendiente de la regresion lineal y~x usando `npoints` celdas a cada lado
    (ventana de 2*npoints+1, recortada en los extremos). Vectorizado."""
    n = len(x)
    i = np.arange(n)
    lo, hi = np.maximum(0, i - npoints), np.minimum(n, i + npoints + 1)
    cs = lambda a: np.concatenate([[0.0], np.cumsum(a)])
    cx, cy, cxx, cxy = cs(x), cs(y), cs(x * x), cs(x * y)
    m = (hi - lo).astype(float)
    sx, sy = cx[hi] - cx[lo], cy[hi] - cy[lo]
    sxx, sxy = cxx[hi] - cxx[lo], cxy[hi] - cxy[lo]
    den = m * sxx - sx * sx
    with np.errstate(invalid="ignore", divide="ignore"):
        b = (m * sxy - sx * sy) / den
    b[(m < 3) | (np.abs(den) < 1e-12)] = np.nan
    return b


def calcular_ksn_slope(L, z, chi, npoints=20, ventana_suav=51):
    """ksn y pendiente a lo largo de un rio (orden cabecera -> salida):
    1) se suaviza la elevacion con una media movil de `ventana_suav` celdas;
    2) ksn = pendiente de la regresion z~chi y Slope = -pendiente de z~L, ambas
       con `npoints` celdas a cada lado (Perron & Royden 2013; Wobus et al. 2006).
    Reproduce las columnas Ksn y Slope de las tablas usadas en el manuscrito."""
    zs = _media_movil_puntos(np.asarray(z, float), ventana_suav)
    ksn = _regresion_puntos(np.asarray(chi, float), zs, npoints)
    slope = -_regresion_puntos(np.asarray(L, float), zs, npoints)
    return ksn, slope, zs


def perfil_rio(topo, chi_red, camino, npoints=20, ventana_suav=51):
    """Devuelve un dict con las columnas del perfil (orden: cabecera -> salida)."""
    t = topo["transform"]
    dist_down = topo["dist_to_down"][camino]
    L = np.concatenate([[0.0], np.cumsum(dist_down[:-1])])          # distancia desde cabecera
    z = topo["elev_vals"][camino].astype(float)
    A = topo["area_vals"][camino].astype(float)
    chi = chi_red[camino].astype(float)
    X = t[2] + (topo["cols"][camino] + 0.5) * t[0]
    Y = t[5] + (topo["rows"][camino] + 0.5) * t[4]

    ksn, slope, z_s = calcular_ksn_slope(L, z, chi, npoints, ventana_suav)
    return dict(Li=L, Zi=z, Chi=chi, Ksn=ksn, Slope=slope, Area_m2=A, X=X, Y=Y, Zsuave=z_s)


# ---------------------------------------------------------------------
# 3. Grafica y exportacion
# ---------------------------------------------------------------------
def graficar_perfil(p, nombre, theta, ruta_png=None, npoints=20):
    """4 paneles con el mismo formato de las figuras de referencia:
    perfil longitudinal, perfil chi, ksn-distancia y pendiente-distancia (log-log)."""
    from matplotlib.figure import Figure   # sin pyplot: seguro desde un hilo secundario
    fig = Figure(figsize=(14, 11.5))
    (a1, a2), (a3, a4) = fig.subplots(2, 2)
    a1.plot(p["Li"], p["Zi"], "k", lw=1.5)
    a1.set_title("Longitudinal profile"); a1.set_xlabel("Distance (m)"); a1.set_ylabel("Elevation (m)")
    a1.text(0.4, 0.92, nombre, transform=a1.transAxes, ha="center", fontsize=10)
    a2.plot(p["Chi"], p["Zi"], "k", lw=1.5)
    a2.set_title(f"χ–z profile (θ = {theta:.2f})"); a2.set_xlabel("χ (m)"); a2.set_ylabel("Elevación (m)")
    a3.plot(p["Li"], p["Ksn"], "k", lw=1.5)
    a3.set_title(f"ksn profile ({npoints} points)"); a3.set_xlabel("Distance (m)"); a3.set_ylabel("ksn")
    ok = np.isfinite(p["Slope"]) & (p["Slope"] > 0) & (p["Li"] > 0)
    a4.loglog(p["Li"][ok], p["Slope"][ok], ".", ms=4, color="k")
    a4.set_ylim(1e-2, 1)
    a4.set_title("Logarithmic Distance-Slope profile"); a4.set_xlabel("Log(Distance)"); a4.set_ylabel("Log(Slope)")
    fig.tight_layout()
    if ruta_png:
        fig.savefig(ruta_png, dpi=300)
    return fig


def exportar_perfil(p, carpeta, nombre, crs=None, log=print):
    import pandas as pd
    import shapefile
    os.makedirs(carpeta, exist_ok=True)
    base = os.path.join(carpeta, nombre)
    df = pd.DataFrame({k: p[k] for k in ["Li", "Zi", "Chi", "Ksn", "Slope", "Area_m2", "X", "Y"]})
    ruta_xlsx = base + "_data.xlsx"
    df.to_excel(ruta_xlsx, index=False, sheet_name=nombre[:31])
    df.to_csv(base + "_data.csv", index=False)
    # linea del rio (shapefile)
    from ksn_chi_core import borrar_shapefile_previo
    borrar_shapefile_previo(base + "_rio.shp")
    with shapefile.Writer(base + "_rio.shp", shapeType=shapefile.POLYLINE) as w:
        w.field("nombre", "C", size=60)
        w.field("long_m", "N", decimal=1)
        w.line([[[float(x), float(y)] for x, y in zip(p["X"], p["Y"])]])
        w.record(nombre, float(p["Li"][-1]))
    if crs is not None:
        try:
            with open(base + "_rio.prj", "w") as f:
                f.write(crs.to_wkt())
        except Exception:
            pass
    log(f"Tabla Excel: {ruta_xlsx}")
    log(f"Linea del rio: {base}_rio.shp")
    return ruta_xlsx


def analizar_rio(topo, chi_red, x_cab, y_cab, nombre, carpeta, theta=0.45,
                 x_sal=None, y_sal=None, radio_m=100.0, npoints=20, ventana_suav=51,
                 parar_en_confluencia=False, log=print):
    """Funcion de conveniencia: traza, calcula, grafica y exporta un rio."""
    i_cab, d = coord_a_celda_canal(topo, x_cab, y_cab, radio_m)
    log(f"Cabecera enganchada a la red a {d:.0f} m del punto indicado.")
    i_sal = None
    if x_sal is not None and y_sal is not None:
        i_sal, d2 = coord_a_celda_canal(topo, x_sal, y_sal, radio_m)
        log(f"Salida enganchada a la red a {d2:.0f} m del punto indicado.")
    camino = trazar_rio(topo, i_cab, i_sal, parar_en_confluencia, log=log)
    p = perfil_rio(topo, chi_red, camino, npoints, ventana_suav)
    log(f"Rio '{nombre}': {len(camino)} celdas, longitud {p['Li'][-1]:.0f} m, "
        f"cota {p['Zi'][0]:.0f} -> {p['Zi'][-1]:.0f} m, chi {p['Chi'][0]:.2f} -> {p['Chi'][-1]:.2f}")
    os.makedirs(carpeta, exist_ok=True)
    ruta_png = os.path.join(carpeta, f"{nombre}_perfil.png")
    fig = graficar_perfil(p, nombre, theta, ruta_png, npoints)
    ruta_xlsx = exportar_perfil(p, carpeta, nombre, topo.get("crs"), log=log)
    log(f"Grafica: {ruta_png}")
    return dict(perfil=p, fig=fig, ruta_png=ruta_png, ruta_xlsx=ruta_xlsx)


def leer_rios_shapefile(ruta_shp, ruta_dem, campo_nombre=None, unir_por_nombre=True):
    """Lee un shapefile de lineas de rios y devuelve [(nombre, (x_cab, y_cab), (x_sal, y_sal))].
    La cabecera es el extremo mas alto de cada linea segun el DTM. Con unir_por_nombre=True, los tramos que
    comparten el mismo nombre forman UN solo rio: cabecera = el extremo mas alto de todos sus tramos y salida =
    el mas bajo; el perfil sigue la red entre ambos, asi que cubre todos los tramos intermedios."""
    import shapefile
    import rasterio
    r = shapefile.Reader(ruta_shp)
    campos = [f[0] for f in r.fields[1:]]
    if campo_nombre is None or campo_nombre not in campos:
        texto = [f[0] for f in r.fields[1:] if f[1] == "C"]
        pref = [c for c in campos if c.lower() in ("nam", "nombre", "name", "nome")]
        campo_nombre = pref[0] if pref else (texto[0] if texto else None)
    import math
    sin_nombre = ("", "none", "nan", "null", "0", "-")
    rios = []
    grupos = {}          # nombre -> [(z, punto), ...] de los extremos de todos sus tramos
    orden = []
    with rasterio.open(ruta_dem) as src:
        nd = src.nodata
        for k, sr in enumerate(r.iterShapeRecords()):
            pts = sr.shape.points
            if len(pts) < 2:
                continue
            z0, z1 = [float(v[0]) for v in src.sample([pts[0], pts[-1]])]
            z0 = math.nan if (nd is not None and z0 == nd) else z0
            z1 = math.nan if (nd is not None and z1 == nd) else z1
            crudo = str(sr.record[campo_nombre]).strip() if campo_nombre else ""
            if unir_por_nombre and crudo.lower() not in sin_nombre:
                if crudo not in grupos:
                    grupos[crudo] = []
                    orden.append(crudo)
                grupos[crudo] += [(z0, pts[0]), (z1, pts[-1])]
                continue
            cab, sal = (pts[0], pts[-1]) if not (z0 < z1) else (pts[-1], pts[0])
            nombre = crudo if (campo_nombre and crudo) else f"Rio_{k + 1}"
            nombre = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in nombre) or f"Rio_{k + 1}"
            rios.append((nombre, cab, sal))
    for crudo in orden:
        ext = [(z, p) for z, p in grupos[crudo] if not math.isnan(z)] or grupos[crudo]
        cab = max(ext, key=lambda t: (t[0] if not math.isnan(t[0]) else -1e9))[1]
        sal = min(ext, key=lambda t: (t[0] if not math.isnan(t[0]) else 1e9))[1]
        nombre = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in crudo) or "Rio"
        rios.append((nombre, cab, sal))
    # nombres repetidos (varios tramos con el mismo nombre o campo sin nombres propios): se numeran para que
    # cada rio tenga sus propios archivos y no se sobrescriban
    from collections import Counter
    cuenta = Counter(n for n, _, _ in rios)
    visto = Counter()
    unicos = []
    for n, cab, sal in rios:
        if cuenta[n] > 1:
            visto[n] += 1
            n = f"{n}_{visto[n]:03d}"
        unicos.append((n, cab, sal))
    return unicos, campo_nombre
