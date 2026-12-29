"""PALEOPERFILES v1 - Carrera de Geología, UTPL. Autor: Dr. Galo Guamán J.
Lee la tabla de un rio (exportada por KsnChiTool: Li, Zi, Chi, Ksn, Slope, Area_m2),
recibe las cotas de los knickpoints y calcula paleoperfiles, dz, paleorrelieve y tasas."""
import os
import re
import threading
import traceback
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import pandas as pd
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

from paleo_core import leer_tabla, completar_columnas, analizar_knickpoints, tabla_resultados, resumen_cuencas
from escudo import encabezado, geom, factor
from paleo_plot import figura_paleo, leer_litologia, tabla_paleoperfil


def _num_lista(s):
    """Lista de cotas. Separe con punto y coma, espacio o salto de linea.
    Cada numero acepta punto o coma decimal (2290,84 = 2290.84).
    Compatibilidad: si un numero ya trae punto decimal, la coma se toma como separador (2289.2,2459)."""
    out = []
    for tok in re.split(r"[;\s]+", s.strip()):
        tok = tok.strip(",")
        if not tok:
            continue
        if "." in tok:
            out += [float(x) for x in tok.split(",") if x.strip()]
        else:
            out.append(float(tok.replace(",", ".")))
    return out


def _num(s):
    s = s.strip().replace(",", ".")
    return float(s) if s else None


class PaleoPanel(ttk.Frame):
    """Panel completo de PALEOPERFILES (se usa solo o como pestana 3 de KsnChiTool)."""

    def __init__(self, master, log_alto=14, tabla_alto=6, columnas=1):
        super().__init__(master)
        f = ttk.Frame(self, padding=10)
        f.pack(fill="x")
        self.v = {}
        campos = [
            ("tabla", "Tabla del rio (xlsx/csv de KsnChiTool)", "archivo"),
            ("hoja", "Hoja de Excel (vacio = primera)", None),
            ("rio", "Nombre / codigo del rio", None),
            ("cuenca", "Cuenca", None),
            ("afluente", "Afluente de (vacio si es rio principal)", None),
            ("kn", "Cotas de knickpoints (m), separadas por punto y coma o espacio", None),
            ("zdiv", "Cota de la divisoria (m) (vacio = maxima del perfil)", None),
            ("edad", "Edad del paleopaisaje (ka) (opcional, para la tasa)", None),
            ("excluir", "Kn a EXCLUIR (cotas; litologia/represamiento)", None),
            ("forzar", "Kn a FORZAR su uso (cotas)", None),
            ("lito", "Litologia (opcional: Desde_m, Hasta_m, Unidad)", "archivo"),
            ("salida", "Carpeta de salida", "carpeta"),
        ]
        if columnas == 2:                      # version compacta (pestana de KsnChiTool)
            cortos = {"tabla": "Tabla del rio (xlsx/csv)", "hoja": "Hoja de Excel", "rio": "Rio",
                      "cuenca": "Cuenca", "afluente": "Afluente de", "kn": "Cotas Kn (m), separe con ;",
                      "zdiv": "Cota divisoria (m)", "edad": "Edad (ka, opcional)", "excluir": "Kn a EXCLUIR",
                      "forzar": "Kn a FORZAR", "lito": "Litologia (opcional)", "salida": "Carpeta de salida"}
            orden = ["tabla", "kn", "rio", "zdiv", "cuenca", "edad", "afluente", "excluir", "hoja", "forzar",
                     "lito", "salida"]
            campos = [next(c for c in campos if c[0] == k) for k in orden]
            campos = [(k, cortos[k], t) for k, _, t in campos]
        for r, (k, txt, tipo) in enumerate(campos):
            fila, c0 = (r // 2, 3 * (r % 2)) if columnas == 2 else (r, 0)
            ttk.Label(f, text=txt).grid(row=fila, column=c0, sticky="w", pady=2, padx=(8 if c0 else 0, 0))
            self.v[k] = tk.StringVar()
            ttk.Entry(f, textvariable=self.v[k], width=26 if columnas == 2 else 58).grid(row=fila, column=c0 + 1,
                                                                                       sticky="we", padx=4)
            if tipo:
                ttk.Button(f, text="...", width=3, command=lambda k=k, t=tipo: self._buscar(k, t)).grid(row=fila, column=c0 + 2)
        self.v["salida"].set(os.path.join(os.path.expanduser("~"), "Documents", "PALEOPERFILES"))
        self.v["edad"].set("")
        f.columnconfigure(1, weight=1)
        if columnas == 2:
            f.columnconfigure(4, weight=1)
        b = ttk.Frame(self, padding=(10, 0))
        b.pack(fill="x")
        ttk.Button(b, text="Calcular paleoperfiles", command=self.calcular).pack(side="left")
        ttk.Button(b, text="Ver figura", command=self.ver_figura).pack(side="left", padx=6)
        ttk.Button(b, text="Abrir carpeta de salida", command=self.abrir).pack(side="left")
        cols = ("Kn", "Tipo", "Z Kn", "Z paleo", "dz", "Paleorrelieve", "R2", "Tasa", "Usar")
        self.tv = ttk.Treeview(self, columns=cols, show="headings", height=tabla_alto)
        for cname, w in zip(cols, (50, 120, 70, 70, 60, 90, 50, 70, 50)):
            self.tv.heading(cname, text=cname)
            self.tv.column(cname, width=int(w * factor(self)), anchor="center")
        self.tv.pack(fill="x", padx=10, pady=8)
        self.log = tk.Text(self, height=log_alto, font=("Consolas", 9))
        self.log.pack(fill="both", expand=True, padx=10, pady=(0, 10))
        self.fig = None

    def cargar_tabla(self, ruta, rio, carpeta=None):
        """Lo llama KsnChiTool al terminar de extraer un rio."""
        self.v["tabla"].set(ruta)
        self.v["hoja"].set("")
        self.v["rio"].set(rio)
        if carpeta:
            self.v["salida"].set(os.path.join(carpeta, "PALEOPERFILES"))

    def _buscar(self, k, tipo):
        if tipo == "carpeta":
            p = filedialog.askdirectory()
        else:
            p = filedialog.askopenfilename(filetypes=[("Tablas", "*.xlsx *.xls *.csv *.txt"), ("Todos", "*.*")])
        if p:
            self.v[k].set(p)
            if k == "tabla" and not self.v["rio"].get():
                self.v["rio"].set(os.path.splitext(os.path.basename(p))[0].split("_")[0])

    def _escribir(self, s):
        self.log.insert("end", s + "\n")
        self.log.see("end")

    def abrir(self):
        d = self.v["salida"].get()
        if os.path.isdir(d) and hasattr(os, "startfile"):
            os.startfile(d)

    def calcular(self):
        try:
            g = {k: v.get().strip() for k, v in self.v.items()}
            if not g["tabla"] or not g["kn"]:
                messagebox.showwarning("Faltan datos", "Indique la tabla del rio y al menos una cota de knickpoint.")
                return
            p = dict(kn=_num_lista(g["kn"]), zdiv=_num(g["zdiv"]), edad=_num(g["edad"]),
                     exc=_num_lista(g["excluir"]), frz=_num_lista(g["forzar"]))
        except ValueError:
            messagebox.showerror("Error", "Revise los numeros (separe las cotas con punto y coma o espacio; punto o coma decimal).")
            return
        self.log.delete("1.0", "end")
        self._escribir("Calculando...")
        threading.Thread(target=self._trabajo, args=(g, p), daemon=True).start()

    def _trabajo(self, g, p):
        try:
            hoja = g["hoja"] if g["hoja"] else 0
            df = completar_columnas(leer_tabla(g["tabla"], hoja))
            res, paleo, _ = analizar_knickpoints(df, p["kn"], p["zdiv"], p["edad"], p["exc"], p["frz"])
            rio = g["rio"] or "rio"
            tabla = tabla_resultados(res, rio, g["cuenca"], g["afluente"])
            geo = leer_litologia(g["lito"]) if g["lito"] else None
            fig = figura_paleo(df, res, paleo, f"River {rio}" + (f", {g['cuenca']}" if g["cuenca"] else ""),
                               p["zdiv"], geo)
            os.makedirs(g["salida"], exist_ok=True)
            base = os.path.join(g["salida"], f"Paleoperfil_{rio}")
            fig.savefig(base + ".png", dpi=300, bbox_inches="tight")
            fig.savefig(base + ".pdf", bbox_inches="tight")
            acum = self._guardar_excel(g["salida"], rio, tabla, tabla_paleoperfil(df, paleo, res))
            self.after(0, self._mostrar, res, tabla, fig, base, acum)
        except Exception as e:
            self.after(0, self._escribir, "ERROR: " + str(e) + "\n" + traceback.format_exc())

    def _guardar_excel(self, carpeta, rio, tabla, perfil):
        ruta = os.path.join(carpeta, "PALEOPERFILES_resultados.xlsx")
        hojas = {}
        if os.path.exists(ruta):
            hojas = pd.read_excel(ruta, sheet_name=None)
        t3 = hojas.get("Tabla3", pd.DataFrame())
        if len(t3):
            t3 = t3[~t3["River/Kn"].astype(str).str.split("/").str[0].eq(str(rio))]   # reemplaza el rio si ya existia
        t3 = pd.concat([t3, tabla], ignore_index=True)
        hojas["Tabla3"] = t3
        hojas["Resumen_cuencas"] = resumen_cuencas(t3)
        hojas[f"Perfil_{rio}"[:31]] = perfil
        with pd.ExcelWriter(ruta, engine="openpyxl") as w:
            orden = ["Tabla3", "Resumen_cuencas"] + [h for h in hojas if h not in ("Tabla3", "Resumen_cuencas")]
            for h in orden:
                hojas[h].to_excel(w, sheet_name=h, index=False)
        return ruta

    def _mostrar(self, res, tabla, fig, base, acum):
        self.tv.delete(*self.tv.get_children())
        f = lambda x, d=1: "" if x is None or pd.isna(x) else f"{x:.{d}f}"
        for r in res:
            self.tv.insert("", "end", values=(r["Kn"], r.get("Tipo", ""), f(r.get("Z_Kn"), 0), f(r.get("Z_paleo")),
                                              f(r.get("dz")), f(r.get("Paleorrelieve")), f(r.get("R2_relicto"), 3),
                                              f(r.get("Tasa_mm_a"), 3), "Si" if r.get("Usar") else "No"))
        self.log.delete("1.0", "end")
        for r in res:
            self._escribir(f"{r['Kn']} (Z={r['Z_Kn']:.0f} m): {r.get('Motivo', '')}")
        self._escribir(f"\nFigura: {base}.png / .pdf\nTabla acumulada: {acum}")
        self._escribir("Nota: los afluentes sirven para verificar consistencia, no como muestras independientes.")
        self.fig = fig
        self.ver_figura()

    def ver_figura(self):
        if self.fig is None:
            return
        w = tk.Toplevel(self.winfo_toplevel())
        w.title("Paleoperfil")
        w.geometry(geom(w, "1300x620"))
        cv = FigureCanvasTkAgg(self.fig, master=w)
        NavigationToolbar2Tk(cv, w)
        cv.get_tk_widget().pack(fill="both", expand=True)
        cv.draw()


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("PALEOPERFILES v1 - Paleorrelieve con knickpoints (UTPL)")
        self.geometry(geom(self, "900x820"))
        encabezado(self, "Carrera de Geología - UTPL",
                   "PALEOPERFILES · Paleoperfiles fluviales (Li et al., 2021)  |  Dr. Galo Guamán J.", "#1a3c5e")
        PaleoPanel(self).pack(fill="both", expand=True)


if __name__ == "__main__":
    App().mainloop()
