"""PALEOPERFILES - figura en el estilo de las Figuras 11/S1 (Guaman et al.).
Perfil longitudinal + perfil chi; Kn usados (triangulo gris) y descartados (Kn*, vacio);
paleoperfil = recta del tramo relicto en chi (curva en distancia) proyectada hasta la salida."""
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

BLUE = "#3A8EE6"
GEO = {"Q": ("#FFFFC0", None, "Quaternary deposits"), "S": ("#F2F200", None, "Sedimentary basin fill"),
       "V": ("#FBCF97", None, "Volcanic rocks"), "K": ("#C6FF3F", None, "Cretaceous rocks"),
       "G": ("#A493FF", None, "Granitoids"), "M": ("#9A5B00", None, "Metamorphic basement"),
       "I": ("#FF0000", "x", "Intrusive rocks")}


def leer_litologia(ruta):
    """Tabla con columnas Desde_m, Hasta_m, Unidad (Q,S,V,K,G,M,I). Hasta_m vacio = hasta la salida."""
    if not ruta:
        return None
    d = pd.read_csv(ruta, sep=None, engine="python") if ruta.lower().endswith((".csv", ".txt")) else pd.read_excel(ruta)
    d.columns = [str(c).strip().lower() for c in d.columns]
    out = []
    for _, f in d.iterrows():
        u = str(f.get("unidad", "")).strip().upper()[:1]
        if u not in GEO:
            continue
        h = f.get("hasta_m")
        out.append((float(f["desde_m"]), None if pd.isna(h) else float(h), u))
    return out or None


def _barra(ax, segs, L, c, chi):
    for a, b, k in segs:
        b = L.max() if b is None else b
        if chi:
            a, b = np.interp(a, L, c), np.interp(b, L, c)
        ax.add_patch(Rectangle((min(a, b), 0), abs(b - a), 1, fc=GEO[k][0], ec="k", lw=1.0, hatch=GEO[k][1]))
    ax.set_ylim(0, 1)
    ax.axis("off")


def figura_paleo(df, res, paleo, nombre="River", z_div=None, geo=None, theta=0.45):
    L, z, c = df.Li.values, df.Zi.values.astype(float), df.Chi.values
    zo = z[-1]
    zdiv = float(np.max(z)) if z_div is None else float(z_div)
    rel = zdiv - zo
    usados = [r for r in res if r.get("Usar") and r["Kn"] in paleo]
    zps = [r["Z_paleo"] for r in usados]
    fig = Figure(figsize=(16, 7.4 if geo else 6.8))
    hr = [1, 0.13, 0.075] if geo else [1]
    gs = fig.add_gridspec(len(hr), 2, height_ratios=hr, hspace=0.05, wspace=0.24)
    lp = dict(arrowstyle="-|>", lw=1.0, mutation_scale=17, shrinkA=0, shrinkB=0)
    for col, chi in enumerate([False, True]):
        ax = fig.add_subplot(gs[0, col])
        X = c if chi else L
        span = X.max() - X.min()
        sgn = -1 if chi else 1
        ax.plot(X, z, "k", lw=2.2, zorder=4)
        lineas = []
        for r in usados:
            i, p = paleo[r["Kn"]]
            xs, ys = X[i:], np.polyval(p, c[i:])
            ext = sgn * 0.045 * span
            ax.plot(np.r_[xs, xs[-1] + ext], np.r_[ys, ys[-1]], ls=(0, (1.4, 1.4)), color="k", lw=0.9, zorder=3)
            lineas.append((xs, ys))
        for r in res:
            i = int(np.argmin(np.abs(c - r["Chi_Kn"])))
            ok = r.get("Usar")
            ax.plot(X[i], z[i] + 0.05 * rel, "v", ms=13, mfc="0.5" if ok else "white", mec="k", mew=0.8, zorder=5)
            ax.text(X[i], z[i] + 0.085 * rel, "Kn" if ok else "Kn*", ha="center", va="bottom", fontsize=16)
        ax.axhline(zdiv, ls=":", color="k", lw=0.9)
        ax.text(0.5, 0.975, "drainage divide", transform=ax.transAxes, ha="center", va="top", fontsize=16)
        xa, xm = X[-1], X[0]
        ax.annotate("", xy=(xm, zdiv), xytext=(xm, zo), arrowprops={**lp, "color": BLUE})
        ax.text(xm + sgn * 0.03 * span, zo + 0.55 * rel, "Modern Relief", rotation=90, ha="center",
                va="center", fontsize=14)
        if zps:
            zp = max(zps)
            ax.annotate("", xy=(xa, zdiv), xytext=(xa, zp), arrowprops={**lp, "color": BLUE})
            ax.annotate("", xy=(xa, zp), xytext=(xa, zo), arrowprops={**lp, "color": "k"})
            ax.text(xa - sgn * 0.03 * span, zp + 0.55 * (zdiv - zp), "Paleo Relief", rotation=90, ha="center",
                    va="center", fontsize=14, color=BLUE)
            ax.text(xa + sgn * 0.07 * span, zo + max(0.5 * (zp - zo), 0.12 * rel), "Cumulative\nincision",
                    rotation=90, ha="center", va="center", fontsize=14)
        if not chi:
            if lineas:
                xs, ys = lineas[-1]
                j = int(len(xs) * 0.55)
                lab = "Reconstructed profiles" if len(lineas) > 1 else "Reconstructed profile"
                ax.annotate(lab, xy=(xs[j], ys[j]), xytext=(X.min() + 0.62 * span, zdiv - 0.2 * rel),
                            ha="center", fontsize=14, arrowprops=dict(arrowstyle="-|>", lw=0.9, color="k"))
                k = int(len(xs) * 0.6)
                zz = np.interp(xs[k], X, z)
                ax.text(xs[k], (ys[k] + zz) / 2, "Intermediate\nlandscape", ha="center", va="center", fontsize=14)
            ax.set_title("Longitudinal profile", fontsize=12)
            ax.set_xlabel("Distance (m)", fontsize=22, labelpad=1)
        else:
            ax.text(0.915, 0.035, nombre, transform=ax.transAxes, ha="right", fontsize=14)
            ax.set_title(f"χ–z profile (θ={theta})", fontsize=12)
            ax.set_xlabel("χ (m)", fontsize=22, labelpad=1)
        ax.set_ylabel("Elevation (m)", fontsize=19)
        ax.tick_params(labelsize=14)
        for s in ax.spines.values():
            s.set_linewidth(1.3)
        if chi:                                # el lado exterior (salida) lleva la etiqueta 'Cumulative incision'
            ax.set_xlim(X.min() - 0.13 * span, X.max() + 0.06 * span)
        else:
            ax.set_xlim(X.min() - 0.045 * span, X.max() + 0.13 * span)
        ax.set_ylim(zo - 0.045 * rel, zdiv + 0.035 * rel)
        ax.text(-0.04, 1.03, "(" + "ab"[col] + ")", transform=ax.transAxes, fontsize=26, weight="bold")
        if geo:
            bx = fig.add_subplot(gs[2, col], sharex=ax)
            _barra(bx, geo, L, c, chi)
    return fig


def tabla_paleoperfil(df, paleo, res):
    """Cotas punto a punto de cada paleoperfil (para el Excel)."""
    out = pd.DataFrame({"Li": df.Li.values, "Zi": df.Zi.values, "Chi": df.Chi.values})
    for r in res:
        if r["Kn"] in paleo:
            i, p = paleo[r["Kn"]]
            v = np.full(len(out), np.nan)
            v[i:] = np.polyval(p, out.Chi.values[i:])
            out["Zpaleo_" + r["Kn"]] = v
    return out
