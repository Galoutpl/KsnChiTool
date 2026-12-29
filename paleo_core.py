"""
PALEOPERFILES - motor de calculo
================================
Carrera de Geologia - UTPL | Dr. Galo Guamán J.
Metodologia: Clark et al. (2005); Gallen et al. (2013); Kirby & Whipple (2012);
Jaiswara et al. (2019); Li et al. (2021).

Entrada: tabla de un rio (Li, Zi, Chi y, si existen, Ksn, Slope, Area_m2), por
ejemplo la exportada por KsnChiTool, y las cotas de los knickpoints.

Para cada knickpoint (Kn):
  1. Ubica el labio del Kn y la base de su knickzone.
  2. Ajusta la recta del tramo relicto en chi-z (desde el Kn hasta la base del
     knickzone del Kn superior, o hasta la cabecera).
  3. Proyecta esa recta hasta la SALIDA del rio (chi_out) -> Zpaleo, dz, relieves.
  4. Revisa los criterios de seleccion y clasifica el Kn:
       - umbrales de Gallen et al. (2013): desnivel > 20 m y pendiente max >= 0.1
       - tramo relicto fluvial (la pendiente disminuye aguas abajo) y no coluvial
       - polaridad del ksn: cambio de pendiente / escalon vertical / inversa
       - R2 del ajuste relicto >= 0.90
       - dz mayor que la incertidumbre
     El usuario puede excluir Kn por litologia o forzar su uso.
No depende de tkinter.
"""
import numpy as np
import pandas as pd

GALLEN_DZ = 20.0
GALLEN_S = 0.10
R2_MIN = 0.90


# ---------------------------------------------------------------------
# Lectura y preparacion
# ---------------------------------------------------------------------
def leer_tabla(ruta, hoja=0):
    """Lee .xlsx/.xls/.csv/.txt. Devuelve DataFrame ordenado de cabecera a salida."""
    r = ruta.lower()
    if r.endswith((".xlsx", ".xls")):
        df = pd.read_excel(ruta, sheet_name=hoja)
    else:
        df = pd.read_csv(ruta, sep=None, engine="python")
    df.columns = [str(c).strip() for c in df.columns]
    mapa = {c.lower(): c for c in df.columns}
    falt = [c for c in ("li", "zi", "chi") if c not in mapa]
    if falt:
        raise ValueError("La tabla debe tener al menos las columnas Li, Zi y Chi "
                         f"(faltan: {', '.join(falt)}).")
    out = pd.DataFrame({"Li": pd.to_numeric(df[mapa["li"]], errors="coerce"),
                        "Zi": pd.to_numeric(df[mapa["zi"]], errors="coerce"),
                        "Chi": pd.to_numeric(df[mapa["chi"]], errors="coerce")})
    for c in ("ksn", "slope", "area_m2"):
        if c in mapa:
            out[{"ksn": "Ksn", "slope": "Slope", "area_m2": "Area_m2"}[c]] = pd.to_numeric(df[mapa[c]], errors="coerce")
    out = out.dropna(subset=["Li", "Zi", "Chi"]).sort_values("Li").reset_index(drop=True)
    return out


def _media_movil(v, n):
    h = n // 2
    i = np.arange(len(v))
    lo, hi = np.maximum(0, i - h), np.minimum(len(v), i + h + 1)
    c = np.concatenate([[0.0], np.cumsum(v)])
    return (c[hi] - c[lo]) / (hi - lo)


def _regresion(x, y, npts):
    n = len(x)
    i = np.arange(n)
    lo, hi = np.maximum(0, i - npts), np.minimum(n, i + npts + 1)
    cs = lambda a: np.concatenate([[0.0], np.cumsum(a)])
    cx, cy, cxx, cxy = cs(x), cs(y), cs(x * x), cs(x * y)
    m = (hi - lo).astype(float)
    sx, sy, sxx, sxy = cx[hi] - cx[lo], cy[hi] - cy[lo], cxx[hi] - cxx[lo], cxy[hi] - cxy[lo]
    den = m * sxx - sx * sx
    with np.errstate(invalid="ignore", divide="ignore"):
        b = (m * sxy - sx * sy) / den
    return b


def completar_columnas(df, npts=20, suav=51):
    """Calcula Ksn y Slope si faltan (mismo metodo que KsnChiTool) y un area
    relativa (proporcional al area real) si falta Area_m2: A^theta ~ dx/dchi."""
    L, z, c = df.Li.values, df.Zi.values.astype(float), df.Chi.values
    zs = _media_movil(z, suav)
    if "Ksn" not in df or df["Ksn"].isna().all():
        df["Ksn"] = _regresion(c, zs, npts)
    if "Slope" not in df or df["Slope"].isna().all():
        df["Slope"] = -_regresion(L, zs, npts)
    if "Area_m2" not in df or df["Area_m2"].isna().all():
        with np.errstate(divide="ignore", invalid="ignore"):
            q = np.abs(np.gradient(L, c))
        df["Area_rel"] = q  # = A^theta en las unidades de chi; solo se usa su tendencia
    else:
        df["Area_rel"] = df["Area_m2"]
    return df


# ---------------------------------------------------------------------
# Analisis de knickpoints
# ---------------------------------------------------------------------
def _ajuste(c, z):
    p = np.polyfit(c, z, 1)
    r2 = 1 - np.sum((z - np.polyval(p, c)) ** 2) / np.sum((z - z.mean()) ** 2)
    return p, float(r2)


def _idx_cota(z, zk):
    """Primer punto (desde la cabecera) con cota <= zk."""
    i = np.where(z <= zk)[0]
    if len(i) == 0:
        raise ValueError(f"La cota {zk} esta por debajo de todo el perfil.")
    return int(i[0])


def analizar_knickpoints(df, cotas_kn, z_div=None, edad_ka=None, excluir=(), forzar=(),
                         sens_frac=0.10):
    """Devuelve (lista de resultados por Kn, paleoperfiles por Kn)."""
    L, z, c = df.Li.values, df.Zi.values.astype(float), df.Chi.values
    ksn_loc, S, A = df.Ksn.values, df.Slope.values, df.Area_rel.values
    n = len(z)
    z_out, c_out = z[-1], c[-1]
    z_div = float(np.max(z)) if z_div is None else float(z_div)
    kns = sorted(set(float(k) for k in cotas_kn), reverse=True)          # de arriba hacia abajo
    for k in kns:
        if k > float(np.max(z)) + 50.0:
            raise ValueError(f"La cota Kn {k:g} m esta muy por encima del punto mas alto del perfil "
                             f"({np.max(z):.1f} m). Revise el numero (separe cotas con ; y use punto o coma decimal).")
    idx = [_idx_cota(z, k) for k in kns]
    bases = []
    for k, i in enumerate(idx):
        fin = idx[k + 1] if k + 1 < len(idx) else n - 1                 # siguiente Kn o salida
        seg = np.arange(i, fin + 1)
        kk = ksn_loc[seg]
        mediana = np.nanmedian(kk)
        mitad = seg[: max(2, len(seg) // 2)]
        p = mitad[np.nanargmax(ksn_loc[mitad])]
        base = fin
        for j in range(p, fin + 1):
            if ksn_loc[j] <= mediana:
                base = j
                break
        bases.append(int(base))

    res, paleo = [], {}
    for k, (zk, i) in enumerate(zip(kns, idx)):
        tope = 0 if k == 0 else bases[k - 1]                               # limite superior del relicto
        sel = np.arange(tope, i + 1)
        r = dict(Kn=f"Kn{k + 1}", Z_Kn=float(z[i]), Chi_Kn=float(c[i]), L_Kn=float(L[i]),
                 Z_base_knickzone=float(z[bases[k]]), Chi_out=float(c_out), Z_out=float(z_out),
                 Z_div=z_div, n_relicto=int(len(sel)))
        if len(sel) < 10:
            r.update(Tipo="Relicto insuficiente", Usar=False, Motivo="menos de 10 puntos en el tramo relicto")
            res.append(r); continue
        p, r2 = _ajuste(c[sel], z[sel])
        zp = float(np.polyval(p, c_out))
        # sensibilidad: recortar el tramo relicto un sens_frac por arriba o por abajo
        m = max(1, int(len(sel) * sens_frac))
        alt = [float(np.polyval(np.polyfit(c[s2], z[s2], 1), c_out)) for s2 in (sel[m:], sel[:-m]) if len(s2) >= 10]
        zp_min, zp_max = (min(alt + [zp]), max(alt + [zp]))
        # tramo aguas abajo del knickzone (hasta el siguiente Kn o la salida)
        fin = idx[k + 1] if k + 1 < len(idx) else n - 1
        abajo = np.arange(bases[k], fin + 1)
        ksn_abajo = _ajuste(c[abajo], z[abajo])[0][0] if len(abajo) >= 10 else np.nan
        ratio = ksn_abajo / p[0] if p[0] > 0 else np.nan
        # Gallen: desnivel y pendiente maxima en el knickzone
        kz = np.arange(i, bases[k] + 1)
        dz_kz = float(z[i] - z[bases[k]])
        s_max = float(np.nanmax(S[kz])) if len(kz) else np.nan
        gallen = dz_kz > GALLEN_DZ and s_max >= GALLEN_S
        # relicto fluvial: la pendiente no debe aumentar aguas abajo (se excluye el 15 % inferior, junto al labio)
        corte = sel[: max(5, int(len(sel) * 0.85))]
        ok = np.isfinite(S[corte]) & (S[corte] > 0) & np.isfinite(A[corte]) & (A[corte] > 0)
        rho = pd.Series(np.log(S[corte][ok])).corr(pd.Series(np.log(A[corte][ok])), method="spearman") if ok.sum() > 5 else np.nan
        fluvial = not (rho > 0.3)
        # clasificacion
        if ratio >= 1.25:
            tipo = "Slope-break"
        elif ratio >= 0.8:
            tipo = "Vertical-step"
        else:
            tipo = "Polaridad inversa"
        dz = zp - z_out
        incert = max(abs(zp_max - zp), abs(zp - zp_min), 5.0)
        motivos = []
        if not gallen:
            motivos.append(f"no cumple Gallen (dz={dz_kz:.0f} m, Smax={s_max:.2f})")
        if not fluvial:
            motivos.append(f"relicto coluvial (la pendiente aumenta aguas abajo, rho={rho:.2f})")
        if tipo == "Polaridad inversa":
            motivos.append(f"ksn disminuye aguas abajo ({p[0]:.1f} -> {ksn_abajo:.1f})")
        if r2 < R2_MIN:
            motivos.append(f"R2 del relicto {r2:.3f} < {R2_MIN}")
        if dz <= incert:
            motivos.append(f"dz ({dz:.0f} m) no supera la incertidumbre (+-{incert:.0f} m)")
        usar = not motivos
        if zk in excluir:
            usar = False; motivos.append("excluido por el usuario (litologia/represamiento)")
        if zk in forzar and not usar:
            usar = True; motivos.append("USO FORZADO por el usuario")
        r.update(Tipo=tipo, ksn_relicto=float(p[0]), b_relicto=float(p[1]), R2_relicto=r2,
                 ksn_abajo=float(ksn_abajo), ratio_ksn=float(ratio), dz_knickzone=dz_kz, S_max=s_max,
                 rho_S_A=float(rho) if np.isfinite(rho) else np.nan,
                 Z_paleo=zp, Z_paleo_min=zp_min, Z_paleo_max=zp_max, dz=dz,
                 Relieve_moderno=z_div - z_out, Paleorrelieve=z_div - zp,
                 Tasa_mm_a=(dz / edad_ka) if (edad_ka and edad_ka > 0) else np.nan,
                 Usar=usar, Motivo="; ".join(motivos) if motivos else "cumple todos los criterios")
        res.append(r)
        paleo[r["Kn"]] = (i, p)
    return res, paleo, bases


def tabla_resultados(res, rio, cuenca="", afluente_de=""):
    filas = []
    for r in res:
        filas.append({
            "River/Kn": f"{rio}/{r['Kn'][2:]}", "Basin": cuenca, "Tributary of": afluente_de,
            "Kn type": r.get("Tipo"), "Chi at Kn": r.get("Chi_Kn"), "Z at Kn (m)": r.get("Z_Kn"),
            "Chi out": r.get("Chi_out"), "Z out (m)": r.get("Z_out"),
            "Z paleo (m)": r.get("Z_paleo"), "Z paleo min": r.get("Z_paleo_min"), "Z paleo max": r.get("Z_paleo_max"),
            "Δz (m)": r.get("dz"), "Modern relief (m)": r.get("Relieve_moderno"),
            "Paleo-relief (m)": r.get("Paleorrelieve"), "Relict R2": r.get("R2_relicto"),
            "ksn relict": r.get("ksn_relicto"), "ksn below": r.get("ksn_abajo"),
            "Knickzone drop (m)": r.get("dz_knickzone"), "Max slope": r.get("S_max"),
            "Rate (mm/yr)": r.get("Tasa_mm_a"), "Use": "Yes" if r.get("Usar") else "No",
            "Criteria / reason": r.get("Motivo")})
    return pd.DataFrame(filas)


def resumen_cuencas(tabla):
    """Mediana y rango de dz y paleorrelieve por cuenca, solo Kn usados y no afluentes."""
    t = tabla[(tabla["Use"] == "Yes") & (tabla["Tributary of"].fillna("") == "")]
    filas = []
    for cu, g in t.groupby("Basin"):
        filas.append({"Basin": cu, "n": len(g),
                      "Median Δz (m)": g["Δz (m)"].median(), "Min Δz": g["Δz (m)"].min(), "Max Δz": g["Δz (m)"].max(),
                      "Median paleo-relief (m)": g["Paleo-relief (m)"].median(),
                      "Median rate (mm/yr)": g["Rate (mm/yr)"].median()})
    return pd.DataFrame(filas)
