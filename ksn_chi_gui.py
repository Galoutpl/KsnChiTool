"""
KSN-CHI TOOL - Interfaz grafica
================================
Carrera de Geologia - UTPL
Autor: Dr. Galo Guamán J.
Metodologia: Perron & Royden (2013), Wobus et al. (2006), Hack (1973)

Dos pestanas que comparten los mismos datos de entrada:
  1. Mapa de la red: ksn, chi y SL para toda la red (shapefiles + CSV).
  2. Perfil de un rio: a partir de la coordenada de la cabecera, traza el
     rio aguas abajo, grafica su perfil (longitudinal, chi-z, ksn y
     pendiente-area) y exporta la tabla Excel (Li, Zi, Chi, Ksn, Slope,
     Area_m2, X, Y) que se usa despues en PALEOPERFILES.

La topologia de la red y chi se calculan una sola vez y se reutilizan
para todos los rios mientras no cambien los datos de entrada.

Empaquetable con PyInstaller (--onedir).
"""

import os
import threading
import queue
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from ksn_chi_core import (ejecutar_analisis_completo, cargar_rasters, construir_topologia,
                          calcular_chi)
from perfil_rio import analizar_rio, leer_rios_shapefile
from escudo import encabezado, geom, factor
from paleo_gui import PaleoPanel


def _num(valor):
    """Numero con punto o coma decimal (9561988,6819 o 9561988.6819)."""
    return float(str(valor).strip().replace(",", "."))


class KsnChiApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Ksn - Chi - SL Tool + Paleorrelieve | Carrera de Geología - UTPL")
        self.geometry(geom(self, "900x1120"))
        self.resizable(True, True)

        self.log_queue = queue.Queue()
        self.hilo_proceso = None
        self._cache_red = None        # (clave, topo, chi)
        self._rios = []               # rios ya extraidos en esta sesion

        self._construir_interfaz()
        self.after(200, self._revisar_cola_log)

    # ------------------------------------------------------------------
    def _construir_interfaz(self):
        pad = {"padx": 8, "pady": 4}

        encabezado(self, "Carrera de Geología - UTPL",
                   "Herramienta Ksn - Chi - SL  |  Dr. Galo Guamán J.", "#1a3c5e")

        # --- Datos de entrada comunes ---
        frame_inputs = ttk.LabelFrame(self, text="Datos de entrada (comunes a las dos pestanas)")
        frame_inputs.pack(fill="x", **pad)
        self.var_dem = tk.StringVar()
        self._fila_archivo(frame_inputs, "DTM corregido (Fill):", self.var_dem, 0)

        self.var_modo_d8 = tk.StringVar(value="interno")
        ttk.Radiobutton(frame_inputs, text="Calcular D8 y acumulacion desde el DTM (recomendado)",
                        variable=self.var_modo_d8, value="interno").grid(row=1, column=0, columnspan=3, sticky="w", padx=8)
        ttk.Radiobutton(frame_inputs, text="Usar D8 y acumulacion de otro software:",
                        variable=self.var_modo_d8, value="externo").grid(row=2, column=0, columnspan=3, sticky="w", padx=8)
        self.var_d8 = tk.StringVar()
        self.var_flow_accum = tk.StringVar()
        self._fila_archivo(frame_inputs, "   Direccion de flujo (D8):", self.var_d8, 3)
        self._fila_archivo(frame_inputs, "   Acumulacion de flujo:", self.var_flow_accum, 4)
        self.var_unidad_flow = tk.StringVar(value="km2")
        ttk.Label(frame_inputs, text="   Unidad de la acumulacion:").grid(row=5, column=0, sticky="w", padx=8)
        cb = ttk.Combobox(frame_inputs, textvariable=self.var_unidad_flow, state="readonly", width=18,
                          values=["km2", "m2", "celdas (conteo)"])
        cb.grid(row=5, column=1, sticky="w", padx=4); cb.current(0)

        self.var_modo_red = tk.StringVar(value="umbral")
        ttk.Radiobutton(frame_inputs, text="Red de canales por umbral de area (km2):",
                        variable=self.var_modo_red, value="umbral").grid(row=6, column=0, sticky="w", padx=8, pady=(6, 0))
        self.var_umbral_km2 = tk.StringVar(value="0.1")
        ttk.Entry(frame_inputs, textvariable=self.var_umbral_km2, width=10).grid(row=6, column=1, sticky="w", pady=(6, 0))
        ttk.Radiobutton(frame_inputs, text="Red de canales desde un raster:",
                        variable=self.var_modo_red, value="raster").grid(row=7, column=0, sticky="w", padx=8)
        self.var_streams = tk.StringVar()
        ttk.Entry(frame_inputs, textvariable=self.var_streams, width=45).grid(row=7, column=1, padx=4)
        ttk.Button(frame_inputs, text="Examinar...",
                   command=lambda: self._elegir_archivo(self.var_streams)).grid(row=7, column=2, padx=4)

        self.var_theta = tk.StringVar(value="0.45")
        self.var_a0 = tk.StringVar(value="1.0")
        self.var_ventana_ksn = tk.StringVar(value="250")
        self._fila_parametro(frame_inputs, "Theta de referencia:", self.var_theta, 8)
        self._fila_parametro(frame_inputs, "Area de referencia A0 (m2):", self.var_a0, 9)
        self._fila_parametro(frame_inputs, "Ventana ksn (m):", self.var_ventana_ksn, 10)
        self.var_breach = tk.StringVar(value="50")
        self._fila_parametro(frame_inputs, "Breaching: distancia maxima (m, 0 = solo rellenar):", self.var_breach, 11)
        ttk.Label(frame_inputs, text="Abre paso a traves de carreteras y diques donde pasa el rio (solo con D8 interno).",
                  foreground="grey").grid(row=11, column=2, columnspan=2, sticky="w")
        # --- Rios de referencia (hidrografia existente, opcional) ---
        self.var_rios_ref = tk.StringVar()
        ttk.Label(frame_inputs, text="Rios de referencia (shapefile, opcional):").grid(row=12, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(frame_inputs, textvariable=self.var_rios_ref, width=45).grid(row=12, column=1, padx=4)
        self.var_campo_ref = tk.StringVar()
        self.combo_campo_ref = ttk.Combobox(frame_inputs, textvariable=self.var_campo_ref, width=16, values=[], postcommand=lambda: self._campos_shapefile(
            self.var_rios_ref.get().strip(), self.combo_campo_ref, self.var_campo_ref))
        ttk.Button(frame_inputs, text="Examinar...", command=lambda: self._examinar_shp(
            self.var_rios_ref, self.combo_campo_ref, self.var_campo_ref)).grid(row=12, column=2, padx=4)
        self.var_tol_ref = tk.StringVar(value="30")
        self.var_solo_ref = tk.BooleanVar(value=False)
        ttk.Label(frame_inputs, text="   Campo con el nombre del rio (lo elige de la lista):").grid(row=13, column=0, sticky="w", padx=8)
        self.combo_campo_ref.grid(row=13, column=1, sticky="w", padx=4)
        # al escribir, pegar o elegir la ruta del shapefile, la lista de campos se llena sola
        self.var_rios_ref.trace_add("write", lambda *_: self.after(300, lambda: self._campos_shapefile(
            self.var_rios_ref.get().strip(), self.combo_campo_ref, self.var_campo_ref)
            if self.var_rios_ref.get().strip().lower().endswith(".shp") and os.path.exists(self.var_rios_ref.get().strip()) else None))
        self._fila_parametro(frame_inputs, "   Tolerancia de ajuste al cauce (m):", self.var_tol_ref, 14)
        self.var_prof_ref = tk.StringVar(value="5")
        self._fila_parametro(frame_inputs, "   Profundidad de quemado del cauce (m):", self.var_prof_ref, 15)
        ttk.Label(frame_inputs, text="Baja el cauce para que el agua lo prefiera a vias y cunetas (solo para el flujo).",
                  foreground="grey").grid(row=15, column=2, columnspan=2, sticky="w")
        ttk.Checkbutton(frame_inputs, text="Mantener solo los canales de esos rios y lo que esta aguas abajo "
                        "(descarta canales por vias)", variable=self.var_solo_ref
                        ).grid(row=16, column=0, columnspan=3, sticky="w", padx=8, pady=(0, 4))

        # --- Pestanas ---
        nb = ttk.Notebook(self)
        nb.pack(fill="x", **pad)
        tab_mapa = ttk.Frame(nb); tab_perfil = ttk.Frame(nb)
        nb.add(tab_mapa, text="  1. Mapa de la red  ")
        nb.add(tab_perfil, text="  2. Perfil de un rio  ")
        self.paleo = PaleoPanel(nb, log_alto=4, tabla_alto=3, columnas=2)
        nb.add(self.paleo, text="  3. Paleorrelieve  ")
        self.nb = nb

        # Pestana 1
        self.var_muestreo = tk.StringVar(value="20")
        self._fila_parametro(tab_mapa, "Muestreo ksn (cada N celdas):", self.var_muestreo, 0)
        self.var_salida = tk.StringVar()
        self._fila_carpeta(tab_mapa, "Guardar resultados en:", self.var_salida, 1)
        self.btn_mapa = ttk.Button(tab_mapa, text="Ejecutar analisis de la red", command=self._on_ejecutar_mapa)
        self.btn_mapa.grid(row=2, column=0, columnspan=3, pady=8)

        # Pestana 2
        self.var_modo_rio = tk.StringVar(value="coord")
        ttk.Radiobutton(tab_perfil, text="Un rio por coordenadas (mismo sistema que el DTM):",
                        variable=self.var_modo_rio, value="coord").grid(row=0, column=0, columnspan=2, sticky="w", padx=8, pady=(6, 2))
        self.var_nombre = tk.StringVar(value="Rio_1")
        self.var_xcab = tk.StringVar(); self.var_ycab = tk.StringVar()
        self.var_xsal = tk.StringVar(); self.var_ysal = tk.StringVar()
        self.var_radio = tk.StringVar(value="100")
        self.var_suav = tk.StringVar(value="51")
        self.var_npoints = tk.StringVar(value="20")
        ttk.Label(tab_perfil, text="Nombre del rio:").grid(row=1, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(tab_perfil, textvariable=self.var_nombre, width=25).grid(row=1, column=1, columnspan=2, sticky="w")
        ttk.Label(tab_perfil, text="Cabecera  X / Y:").grid(row=2, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(tab_perfil, textvariable=self.var_xcab, width=16).grid(row=2, column=1, sticky="w")
        ttk.Entry(tab_perfil, textvariable=self.var_ycab, width=16).grid(row=2, column=2, sticky="w")
        ttk.Label(tab_perfil, text="Salida (opcional)  X / Y:").grid(row=3, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(tab_perfil, textvariable=self.var_xsal, width=16).grid(row=3, column=1, sticky="w")
        ttk.Entry(tab_perfil, textvariable=self.var_ysal, width=16).grid(row=3, column=2, sticky="w")
        self._fila_parametro(tab_perfil, "Radio de busqueda de la red (m):", self.var_radio, 4)
        self._fila_parametro(tab_perfil, "Suavizado de elevacion (celdas):", self.var_suav, 5)
        self._fila_parametro(tab_perfil, "Puntos de regresion ksn/pendiente (a cada lado):", self.var_npoints, 6)
        self.var_salida_perfil = tk.StringVar()
        self._fila_carpeta(tab_perfil, "Guardar en:", self.var_salida_perfil, 7)
        ttk.Radiobutton(tab_perfil, text="Todos los rios de un shapefile de lineas (cabecera = extremo mas alto):",
                        variable=self.var_modo_rio, value="shp").grid(row=9, column=0, columnspan=3, sticky="w", padx=8)
        self.var_shp_rios = tk.StringVar()
        ttk.Entry(tab_perfil, textvariable=self.var_shp_rios, width=45).grid(row=10, column=1, columnspan=2, sticky="w", padx=4)
        ttk.Label(tab_perfil, text="   Shapefile de rios:").grid(row=10, column=0, sticky="w", padx=8)
        ttk.Button(tab_perfil, text="Examinar...", command=lambda: self.var_shp_rios.set(
            filedialog.askopenfilename(filetypes=[("Shapefile de lineas", "*.shp")]) or self.var_shp_rios.get())
            ).grid(row=10, column=3, padx=4)
        self.var_unir = tk.BooleanVar(value=True)
        ttk.Checkbutton(tab_perfil, text="Unir en un solo rio los tramos que tienen el mismo nombre (recomendado)",
                        variable=self.var_unir).grid(row=11, column=0, columnspan=4, sticky="w", padx=22)
        ttk.Label(tab_perfil, text="   (Si lo deja vacio usa los 'Rios de referencia' de arriba, con el mismo campo de nombre.)",
                  foreground="grey").grid(row=12, column=0, columnspan=4, sticky="w", padx=8)
        ttk.Label(tab_perfil, text="Sin punto de salida, el rio se traza hasta la salida de la red; con shapefile, hasta el "
                  "extremo bajo de cada linea. Chi se mide siempre desde la salida de la red. "
                  "Para reproducir chi en 'celdas' (como landspy), use A0 = area de una celda (p. ej. 9 m2 con DTM de 3 m).",
                  foreground="grey", wraplength=720).grid(row=13, column=0, columnspan=4, sticky="w", padx=8, pady=(4, 6))
        self.btn_perfil = ttk.Button(tab_perfil, text="EXTRAER PERFIL(ES)  (segun la opcion marcada arriba)", command=self._on_extraer_perfil)
        self.btn_perfil.grid(row=14, column=0, columnspan=4, pady=10)

        self.barra_progreso = ttk.Progressbar(self, mode="indeterminate")
        self.barra_progreso.pack(fill="x", padx=8)

        frame_log = ttk.LabelFrame(self, text="Registro del proceso")
        frame_log.pack(fill="both", expand=True, **pad)
        self.texto_log = tk.Text(frame_log, height=10, state="disabled", bg="#f5f5f5")
        self.texto_log.pack(fill="both", expand=True)

        tk.Label(self, text="Metodologia: Perron & Royden (2013), Wobus et al. (2006), Hack (1973)",
                 font=("Segoe UI", 8), fg="grey").pack(pady=(0, 6))

    # ------------------------------------------------------------------
    def _fila_archivo(self, parent, etiqueta, variable, fila):
        ttk.Label(parent, text=etiqueta).grid(row=fila, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(parent, textvariable=variable, width=45).grid(row=fila, column=1, padx=4)
        ttk.Button(parent, text="Examinar...",
                   command=lambda: self._elegir_archivo(variable)).grid(row=fila, column=2, padx=4)

    def _fila_carpeta(self, parent, etiqueta, variable, fila):
        ttk.Label(parent, text=etiqueta).grid(row=fila, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(parent, textvariable=variable, width=45).grid(row=fila, column=1, columnspan=2, padx=4, sticky="w")
        ttk.Button(parent, text="Examinar...",
                   command=lambda: self._elegir_carpeta(variable)).grid(row=fila, column=3, padx=4)

    def _fila_parametro(self, parent, etiqueta, variable, fila):
        ttk.Label(parent, text=etiqueta).grid(row=fila, column=0, sticky="w", padx=8, pady=3)
        ttk.Entry(parent, textvariable=variable, width=15).grid(row=fila, column=1, sticky="w", padx=4)

    def _campos_shapefile(self, ruta_shp, combo, variable):
        """Lee los campos del shapefile y los ofrece en la lista desplegable (prefiere el primero de texto)."""
        try:
            import shapefile
            r = shapefile.Reader(ruta_shp)
            campos = [f[0] for f in r.fields[1:]]
            texto = [f[0] for f in r.fields[1:] if f[1] == "C"]
        except Exception:
            return
        combo["values"] = campos
        if variable.get() not in campos:
            pref = [c for c in campos if c.lower() in ("nam", "nombre", "name", "nome")]
            variable.set(pref[0] if pref else (texto[0] if texto else (campos[0] if campos else "")))

    def _examinar_shp(self, var_ruta, combo, var_campo):
        ruta = filedialog.askopenfilename(filetypes=[("Shapefile de lineas", "*.shp")])
        if ruta:
            var_ruta.set(ruta)
            self._campos_shapefile(ruta, combo, var_campo)

    def _elegir_archivo(self, variable):
        ruta = filedialog.askopenfilename(filetypes=[("Raster GeoTIFF", "*.tif *.tiff"), ("Todos", "*.*")])
        if ruta:
            variable.set(ruta)

    def _elegir_carpeta(self, variable):
        ruta = filedialog.askdirectory()
        if ruta:
            variable.set(ruta)

    def _log(self, mensaje):
        self.log_queue.put(str(mensaje))

    def _revisar_cola_log(self):
        try:
            while True:
                mensaje = self.log_queue.get_nowait()
                self.texto_log.config(state="normal")
                self.texto_log.insert("end", mensaje + "\n")
                self.texto_log.see("end")
                self.texto_log.config(state="disabled")
        except queue.Empty:
            pass
        self.after(200, self._revisar_cola_log)

    # ------------------------------------------------------------------
    def _leer_entradas(self):
        """Valida y devuelve un dict con los datos comunes, o None si falta algo."""
        if not self.var_dem.get():
            messagebox.showwarning("Faltan datos", "Selecciona el DTM.")
            return None
        interno = self.var_modo_d8.get() == "interno"
        if not interno and (not self.var_d8.get() or not self.var_flow_accum.get()):
            messagebox.showwarning("Faltan datos", "Selecciona el D8 y la acumulacion, o usa el calculo interno.")
            return None
        ruta_streams, umbral = None, None
        if self.var_modo_red.get() == "raster":
            if not self.var_streams.get():
                messagebox.showwarning("Falta la red", "Selecciona el raster de red de canales.")
                return None
            ruta_streams = self.var_streams.get()
        else:
            try:
                umbral = _num(self.var_umbral_km2.get())
            except ValueError:
                messagebox.showerror("Umbral invalido", "El umbral de area debe ser un numero.")
                return None
        try:
            theta, a0, vent = _num(self.var_theta.get()), _num(self.var_a0.get()), _num(self.var_ventana_ksn.get())
            breach = _num(self.var_breach.get() or 0)
            tol_ref = _num(self.var_tol_ref.get() or 30)
            prof_ref = _num(self.var_prof_ref.get() or 0)
            if breach < 0 or tol_ref <= 0 or prof_ref < 0:
                raise ValueError
        except ValueError:
            messagebox.showerror("Parametro invalido", "Revisa theta, A0, la ventana de ksn, el breaching (>= 0) y la tolerancia (> 0) y la profundidad de quemado (>= 0).")
            return None
        unidad = self.var_unidad_flow.get()
        unidad = "celdas" if unidad.startswith("celdas") else unidad
        return dict(dem=self.var_dem.get(), d8=None if interno else self.var_d8.get(),
                    fa=None if interno else self.var_flow_accum.get(), streams=ruta_streams,
                    umbral=umbral, theta=theta, a0=a0, ventana=vent, unidad=unidad, interno=interno, breach=breach,
                    rios=self.var_rios_ref.get().strip() or None, campo_rios=self.var_campo_ref.get().strip() or None,
                    tol_rios=tol_ref, solo_rios=bool(self.var_solo_ref.get()), prof_rios=prof_ref)

    def _iniciar(self, objetivo, args):
        self.btn_mapa.config(state="disabled"); self.btn_perfil.config(state="disabled")
        self.barra_progreso.start(10)
        self.hilo_proceso = threading.Thread(target=objetivo, args=args, daemon=True)
        self.hilo_proceso.start()

    def _finalizar_proceso(self):
        self.barra_progreso.stop()
        self.btn_mapa.config(state="normal"); self.btn_perfil.config(state="normal")

    # --- Pestana 1 -----------------------------------------------------
    def _on_ejecutar_mapa(self):
        e = self._leer_entradas()
        if e is None:
            return
        if not self.var_salida.get():
            messagebox.showwarning("Falta la carpeta", "Indica la carpeta de salida.")
            return
        try:
            muestreo = int(self.var_muestreo.get())
        except ValueError:
            messagebox.showerror("Parametro invalido", "El muestreo debe ser un entero.")
            return
        self._iniciar(self._correr_mapa, (e, muestreo, self.var_salida.get()))

    def _correr_mapa(self, e, muestreo, salida):
        try:
            ejecutar_analisis_completo(
                ruta_dem=e["dem"], ruta_d8=e["d8"], ruta_flow_accum=e["fa"], carpeta_salida=salida,
                ruta_streams=e["streams"], umbral_canal_km2=e["umbral"], theta_ref=e["theta"], A0=e["a0"],
                ventana_ksn_m=e["ventana"], paso_muestreo_ksn=muestreo, unidad_flow_accum=e["unidad"],
                calcular_d8_interno=e["interno"], breach_dist_m=e["breach"],
                rios_ref=e["rios"], campo_rios=e["campo_rios"], tol_rios_m=e["tol_rios"],
                solo_rios_ref=e["solo_rios"], prof_quemado_m=e["prof_rios"], log=self._log)
            self._log("=== MAPA DE LA RED COMPLETO ===")
            self.after(0, lambda: messagebox.showinfo("Listo", "El analisis de la red termino correctamente."))
        except Exception as ex:
            self._log(f"ERROR: {ex}")
            self.after(0, lambda: messagebox.showerror("Error", str(ex)))
        finally:
            self.after(0, self._finalizar_proceso)

    # --- Pestana 2 -----------------------------------------------------
    def _on_extraer_perfil(self):
        e = self._leer_entradas()
        if e is None:
            return
        if self.var_modo_rio.get() == "shp":
            ruta_shp = self.var_shp_rios.get().strip() or self.var_rios_ref.get().strip()
            if not ruta_shp or not self.var_salida_perfil.get():
                messagebox.showwarning("Faltan datos", "Selecciona el shapefile de rios (aqui o en 'Rios de referencia') y la carpeta de salida.")
                return
            try:
                suav, npts = int(self.var_suav.get()), int(self.var_npoints.get())
                radio = _num(self.var_radio.get())
            except ValueError:
                messagebox.showerror("Datos invalidos", "Revisa el radio, el suavizado y los puntos (enteros).")
                return
            self._iniciar(self._correr_shp, (e, ruta_shp, self.var_campo_ref.get().strip() or None,
                                             radio, suav, npts, self.var_salida_perfil.get(),
                                             bool(self.var_unir.get())))
            return
        try:
            xc, yc = _num(self.var_xcab.get()), _num(self.var_ycab.get())
            xs = _num(self.var_xsal.get()) if self.var_xsal.get().strip() else None
            ys = _num(self.var_ysal.get()) if self.var_ysal.get().strip() else None
            radio = _num(self.var_radio.get())
            suav, npts = int(self.var_suav.get()), int(self.var_npoints.get())
        except ValueError:
            messagebox.showerror("Datos invalidos", "Revisa las coordenadas X/Y, el radio, el suavizado y los puntos (enteros).")
            return
        nombre = (self.var_nombre.get().strip() or "Rio").replace(" ", "_")
        if not self.var_salida_perfil.get():
            messagebox.showwarning("Falta la carpeta", "Indica la carpeta donde guardar el perfil.")
            return
        self._iniciar(self._correr_perfil, (e, xc, yc, xs, ys, radio, suav, npts, nombre, self.var_salida_perfil.get()))

    def _red_cacheada(self, e):
        clave = (e["dem"], e["d8"], e["fa"], e["streams"], e["umbral"], e["theta"], e["a0"], e["unidad"], e["interno"], e["breach"],
                 e["rios"], e["campo_rios"], e["tol_rios"], e["solo_rios"], e["prof_rios"])
        if self._cache_red is not None and self._cache_red[0] == clave:
            self._log("Usando la red ya calculada en esta sesion.")
            return self._cache_red[1], self._cache_red[2]
        datos = cargar_rasters(e["dem"], e["d8"], e["fa"], e["streams"], e["unidad"], e["umbral"],
                               calcular_d8_interno=e["interno"], breach_dist_m=e["breach"],
                               rios_ref=e["rios"], campo_rios=e["campo_rios"], tol_rios_m=e["tol_rios"],
                               solo_rios_ref=e["solo_rios"], prof_quemado_m=e["prof_rios"], log=self._log)
        topo = construir_topologia(datos, log=self._log)
        chi = calcular_chi(topo, theta_ref=e["theta"], A0=e["a0"], log=self._log)
        self._cache_red = (clave, topo, chi)
        return topo, chi

    def _correr_perfil(self, e, xc, yc, xs, ys, radio, suav, npts, nombre, carpeta):
        try:
            topo, chi = self._red_cacheada(e)
            r = analizar_rio(topo, chi, xc, yc, nombre, carpeta, theta=e["theta"], x_sal=xs, y_sal=ys,
                             radio_m=radio, npoints=npts, ventana_suav=suav, log=self._log)
            self._rios.append(nombre)
            self._log(f"=== PERFIL '{nombre}' LISTO (rios extraidos en la sesion: {len(self._rios)}) ===")
            self.after(0, lambda: self._mostrar_figura(r["fig"], nombre))
            self.after(0, lambda: self.paleo.cargar_tabla(r["ruta_xlsx"], nombre, carpeta))
        except Exception as ex:
            self._log(f"ERROR: {ex}")
            self.after(0, lambda: messagebox.showerror("Error", str(ex)))
        finally:
            self.after(0, self._finalizar_proceso)

    def _correr_shp(self, e, ruta_shp, campo, radio, suav, npts, carpeta, unir=True):
        try:
            rios, campo_usado = leer_rios_shapefile(ruta_shp, e["dem"], campo, unir)
            self._log(f"Shapefile: {len(rios)} rios{' (tramos del mismo nombre unidos)' if unir else ''} (campo de nombre: {campo_usado}).")
            topo, chi = self._red_cacheada(e)
            ultimo = None
            self._rios_ok = []
            for nombre, cab, sal in rios:
                try:
                    r = analizar_rio(topo, chi, cab[0], cab[1], nombre, carpeta, theta=e["theta"],
                                     x_sal=sal[0], y_sal=sal[1], radio_m=radio, npoints=npts,
                                     ventana_suav=suav, log=self._log)
                    self._rios.append(nombre); self._rios_ok.append(nombre); ultimo = (r["fig"], nombre)
                    self.after(0, lambda r=r, n=nombre: self.paleo.cargar_tabla(r["ruta_xlsx"], n, carpeta))
                except Exception as ex:
                    self._log(f"  {nombre}: ERROR - {ex}")
            self._log(f"=== {len(rios)} TRAMOS REVISADOS: {len(self._rios_ok)} perfiles guardados, "
                      f"{len(rios) - len(self._rios_ok)} omitidos (ver ERROR arriba). Resultados en: {carpeta} ===")
            if ultimo:
                self.after(0, lambda: self._mostrar_figura(*ultimo))
        except Exception as ex:
            self._log(f"ERROR: {ex}")
            self.after(0, lambda: messagebox.showerror("Error", str(ex)))
        finally:
            self.after(0, self._finalizar_proceso)

    def _mostrar_figura(self, fig, nombre):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        win = tk.Toplevel(self)
        win.title(f"Perfil - {nombre}")
        win.geometry(geom(win, "1100x850"))
        canvas = FigureCanvasTkAgg(fig, master=win)
        canvas.draw()
        NavigationToolbar2Tk(canvas, win).update()
        canvas.get_tk_widget().pack(fill="both", expand=True)


if __name__ == "__main__":
    app = KsnChiApp()
    app.mainloop()
