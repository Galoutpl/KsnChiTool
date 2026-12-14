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

![Perfil de prueba](docs/KsnChiTool_v2_perfil_prueba.png)

## Características del motor

- D8 y acumulación de flujo calculados internamente desde el DTM, sin depender de rasters externos.
- Relleno de depresiones *priority-flood* (Barnes et al., 2014) y manejo de zonas planas.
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
