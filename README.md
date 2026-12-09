# Saturación de la retrodispersión en bandas L y C frente a la altura del dosel en Barro Colorado

Trabajo final del curso de LiDAR y Radar, Maestría en Geomática.
Autor: Raúl Andrés Posada Maldonado.

Se compara la saturación de la banda C de Sentinel-1 (VV, VH) y de la banda L de NISAR (HH, HV) frente a la altura del dosel en la isla de Barro Colorado (Panamá), usando como referencia un CHM armado con el DSM 2023 (dron) y el DEM lidar 2009 del Smithsonian.

## Contenido

| Archivo | Contenido |
|---|---|
| `trabajo_final_radar_BCI.docx` / `.md` | Documento del trabajo |
| `bci_sat.py` | Funciones comunes (CHM, compuestos de Sentinel-1, lectura de GCOV, modelos, criterios, bootstrap) |
| `01_adquisicion.ipynb` | Descarga del DSM y DEM, compuestos de Sentinel-1 y descarga de NISAR GCOV |
| `02_rejilla_y_variables.ipynb` | CHM, métricas por celda de 50 m, máscaras y tabla por celda |
| `03_saturacion.ipynb` | Ajustes, pendiente en el rango alto, bootstrap y sensibilidad |
| `nisar_firmar_urls.py`, `nisar_recortar.py` | Descarga solo del recorte de BCI de cada GCOV |
| `datos/` | Compuestos de Sentinel-1 a 50 m, recortes NISAR, tablas de resultados |
| `figuras/` | Figuras del documento |

## Cómo correrlo

```bash
pip install -r requirements.txt
jupyter notebook
```

Ejecutar los notebooks en orden (01, 02, 03). El notebook 01 descarga el DSM y el DEM de Figshare (unos 390 MB, no se incluyen en el repositorio) y pide el usuario de NASA Earthdata para NISAR. Los recortes NISAR y los compuestos de Sentinel-1 ya vienen en `datos/`, así que si solo se quiere repetir el análisis se pueden saltar esas descargas.

## Datos

- Sentinel-1 RTC, Microsoft Planetary Computer (`sentinel-1-rtc`).
- NISAR L2 GCOV, colección beta `NISAR_L2_GCOV_BETA_V1` (ASF / NASA Earthdata).
- Smithsonian, Digital Surface Models Whole Island 2018–2023 (CC BY 4.0): https://smithsonian.figshare.com/articles/dataset/Digital_Surface_Models_Whole_Island_2018-2023/24021381/2

## Uso de inteligencia artificial

Se usaron asistentes de IA como apoyo en la programación y en la revisión de la redacción. El diseño del análisis, la interpretación de los resultados y las conclusiones son del autor.
