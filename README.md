# KsnChiTool v2

**Herramienta Ksn – Chi – SL y paleoperfiles fluviales**

Carrera de Geología – Universidad Técnica Particular de Loja (UTPL)  
Autor: Dr. Galo Guamán J.

Aplicación de escritorio (Python + tkinter) que calcula el índice de pendiente normalizada del canal (*k*<sub>sn</sub>), la transformación χ y el índice de longitud–gradiente (SL) sobre toda una red de drenaje a partir de un DTM. También extrae perfiles de ríos individuales y reconstruye paleoperfiles fluviales.

![Interfaz](docs/KsnChiTool_v2_interfaz.png?v=2)

## Funciones

| Pestaña | Qué hace |
|---|---|
| **1 – Mapa de la red** | Calcula D8, acumulación de flujo, red de canales (umbral de área o raster), χ, *k*<sub>sn</sub> y SL. Exporta shapefiles de puntos y líneas y un CSV. |
| **2 – Perfil de un río** | Extrae el perfil a partir de las coordenadas de la cabecera (o de un shapefile de líneas). Exporta una tabla Excel/CSV (Li, Zi, Chi, Ksn, Slope, Area_m2, X, Y), una figura (perfil longitudinal, χ–z, *k*<sub>sn</sub>–distancia, pendiente–área) y la línea del río en shapefile. |
| **3 – Paleorrelieve** | Reconstruye paleoperfiles por regresión lineal de los segmentos relictos en el espacio χ–z y calcula Zpaleo y Δz (antes PALEOPERFILES). |

Figura de la pestaña 2 (ejemplo con la quebrada Pailón, Qb_Pailon2): perfil longitudinal, perfil χ–z, *k*<sub>sn</sub> a lo largo del río y pendiente–distancia.

![Perfil de un río (Qb_Pailon2)](docs/ejemplo_perfil_rio.png)

## Ejemplo: paleoperfil de la quebrada Pailón (Qb_Pailon2)

![Paleoperfil de Qb_Pailon2](docs/ejemplo_paleoperfil.png)

Datos: tabla del río generada en la pestaña 2 (1942 puntos, cota de 2459 a 1986 m, χ de 9.41 a 0, θ = 0.45) y un knickpoint a 2289.2 m.

| Resultado | Valor |
|---|---|
| Z paleo (cota del perfil reconstruido en la salida) | 2131.3 m (rango 2128.3 a 2135.7 m) |
| Δz = Z paleo − Z salida (incisión acumulada) | 145.5 m |
| Relieve moderno / paleorrelieve | 473.2 m / 327.7 m |
| Ajuste del tramo relicto (R², 507 puntos) | 0.994 |
| *k*<sub>sn</sub> relicto / aguas abajo | 34.8 / 46.1 |

El rango de Z paleo se obtiene recortando el tramo relicto por arriba o por abajo y mide la sensibilidad del ajuste. No debe escribirse como knickpoint la cota de la cabecera o de la divisoria: además de salir como «Relicto insuficiente», recorta el tramo relicto del siguiente knickpoint y cambia el resultado (en este ejemplo, de 2131 a 2164 m).

## Características del motor

- D8 y acumulación de flujo calculados internamente desde el DTM, sin depender de rasters externos.
- Relleno de depresiones *priority-flood* (Barnes et al., 2014) y manejo de zonas planas.
- **Breaching** opcional (distancia máxima en m, por defecto 50): antes del relleno abre un paso de menor costo a través de carreteras, terraplenes y diques donde cruza el río, en lugar de rellenar el embalse aguas arriba. Con 0 solo rellena.
- **Ríos de referencia** opcionales (shapefile de líneas, p. ej. hidrografía 1:25 000): se excavan en el DTM ajustados al cauce real (camino de menor costo dentro de una tolerancia) para que el agua los siga aunque los cruce una vía, y se puede limitar la red a esos ríos y lo que está aguas abajo. Un **quemado** de profundidad configurable (5 m por defecto) baja el cauce solo para calcular el flujo, de modo que el agua prefiera el río a una vía o cuneta cercana; las cotas de χ, *k*<sub>sn</sub> y los perfiles no lo incluyen. El campo con el nombre del río se elige de una lista que se llena al indicar el shapefile.
- En la pestaña 2, con un shapefile de ríos se puede **unir en un solo río los tramos con el mismo nombre** (un perfil continuo por río, de la cabecera más alta a la salida más baja). Las coordenadas aceptan punto o coma decimal.
- Figura de paleoperfil con la nomenclatura *Modern Relief*, *Paleo Relief*, *Cumulative incision*, *Reconstructed profile* e *Intermediate landscape*.
- Exclusión del NoData del DTM.
- *k*<sub>sn</sub> y pendiente calculadas por regresión lineal en ventana móvil (z–χ y z–distancia).

## Instalación y uso (con Python)

```bash
pip install -r requirements.txt
python KsnChiTool.pyw
```

## Generar el ejecutable (.exe) en Windows

1. Instalar Python 3.
2. (Opcional) Copiar el escudo de la UTPL como `escudo.png` en esta carpeta.
3. Doble clic en `build.bat`.
4. El ejecutable queda en `dist\KsnChiTool\KsnChiTool.exe`.

Más detalles en [LEEME.txt](LEEME.txt).

## Parámetros por defecto

- θ<sub>ref</sub> = 0.45
- A<sub>0</sub> = 1 m²
- Umbral de canal = 0.1 km²

Con A<sub>0</sub> = 1 m², χ y *k*<sub>sn</sub> salen en m y m<sup>0.9</sup>. Para reproducir las tablas de landspy, usa A<sub>0</sub> = el área de una celda.

## Metodología

- Barnes, R., Lehman, C., & Mulla, D. (2014). Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. *Computers & Geosciences*, 62, 117–127.
- Hack, J. T. (1973). Stream-profile analysis and stream-gradient index. *Journal of Research of the U.S. Geological Survey*, 1(4), 421–429.
- Li et al. (2021): método de reconstrucción de paleoperfiles fluviales en el espacio χ–z (pestaña 3).
- Perron, J. T., & Royden, L. (2013). An integral approach to bedrock river profile analysis. *Earth Surface Processes and Landforms*, 38(6), 570–576.
- Wobus, C., et al. (2006). Tectonics from topography: Procedures, promise, and pitfalls. *GSA Special Paper*, 398, 55–74.


## Instalación para estudiantes (sin ejecutable)

Los antivirus corporativos suelen eliminar los `.exe` creados con PyInstaller (falso positivo). Mientras no exista un ejecutable firmado, use:

1. Instale Python 3.12 (marque *Add python.exe to PATH*).
2. Descargue el repositorio (*Code → Download ZIP*) y descomprímalo.
3. Doble clic en `INSTALAR_Y_EJECUTAR.bat`. La primera vez crea un entorno `.venv` e instala las librerías; después abre el programa directamente.


## Licencia y cómo citar

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25734586.svg)](https://doi.org/10.5281/zenodo.25734586)

Licencia MIT (ver `LICENSE`). Si usa KsnChiTool en una publicación o tesis, cite:

> Guamán Jaramillo, G. (2026). *KsnChiTool: Ksn–Chi–SL and fluvial paleoprofile tool* (versión 2.1.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25734586

GitHub también ofrece la cita en APA y BibTeX con el botón **Cite this repository** (archivo `CITATION.cff`). Autor: Galo Guamán Jaramillo, ORCID [0000-0001-7854-8365](https://orcid.org/0000-0001-7854-8365).
