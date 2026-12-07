---
title: "Saturación de la retrodispersión en bandas L y C frente a la altura del dosel en Barro Colorado: NISAR y Sentinel-1 con un modelo de altura del dosel de 2023"
subtitle: "Trabajo final · Curso de LiDAR y Radar · Maestría en Geomática"
author: "Raúl Andrés Posada Maldonado"
date: "Diciembre de 2026"
lang: es
---

# Resumen

Se sabe que la retrodispersión del radar sube con la cantidad de vegetación hasta un punto en el que deja de responder, lo que se conoce como saturación, y que ese punto depende de la longitud de onda. En este trabajo comparé la saturación de la banda C de Sentinel-1 (VV y VH) y de la banda L de NISAR (HH y HV) frente a la altura del dosel en la isla de Barro Colorado (BCI), Panamá. La altura de referencia salió de restar el modelo de terreno del lidar de 2009 al modelo de superficie de 2023 hecho con dron, los dos publicados por el Smithsonian. Los datos se llevaron a una rejilla de 50 m y, después de quitar agua, orilla, pendientes fuertes y celdas con poco lidar, quedaron 4019 celdas. Para cada variable ajusté un modelo exponencial y uno lineal con meseta, y calculé la altura de saturación con tres criterios (H95, Hb y H_ruido). En el interior de la isla casi no hay dosel bajo (ninguna celda con P95 menor a 15 m), así que también calculé la pendiente de la señal para alturas de 20 m o más, con intervalos de un bootstrap por bloques espaciales. La banda C resultó saturada en todo el rango: entre 20 y 50 m la pendiente va de −0,23 a +0,10 dB por cada 10 m, con un ruido residual de 0,77 a 0,94 dB, y a 100 m de resolución prácticamente desaparece. La banda L todavía responde un poco. En la órbita descendente HH y HV suben hasta unos 33 m (0,13 a 0,14 dB por cada 10 m), y a 100 m las cuatro variables de banda L tienen pendiente positiva. La ventaja de la banda L sobre la C solo se ve en una de las dos órbitas, y en banda L la polarización cruzada no se comportó distinto de la copolarizada. También encontré que varios H95 que parecían razonables salían de muy pocas celdas o de celdas de orilla mezcladas con agua, por lo que en un bosque maduro no conviene reportar una altura de saturación sin revisar primero el rango de los datos.

Palabras clave: SAR, saturación, banda C, banda L, Sentinel-1, NISAR, lidar, altura del dosel, bosque tropical.

# 1. Introducción

Los bosques tropicales almacenan una parte importante del carbono terrestre, y conocer su estructura (altura, cobertura, biomasa) es necesario tanto para estudiar el ciclo del carbono como para programas de monitoreo tipo REDD+. Las parcelas de campo dan la información más confiable, pero cubren muy poca área, y por eso se recurre a sensores remotos.

En el trópico los sensores ópticos tienen dos limitaciones. La primera es la nubosidad, que en lugares como Panamá está presente buena parte del año. La segunda es que solo registran la parte de arriba del dosel. El radar no depende de la iluminación solar y las microondas atraviesan las nubes, por lo que se puede adquirir en cualquier momento. El lidar, en cambio, mide la altura del dosel con mucha precisión, pero los vuelos aerotransportados son costosos y se repiten pocas veces.

Por eso desde hace tiempo se plantea usar el lidar como referencia en algunos sitios y el radar para extender esa información o hacer seguimiento en el tiempo. La dificultad está en que la relación entre la señal de radar y la estructura del bosque no es lineal. En bosques bajos o jóvenes la señal sube rápido, pero en bosques altos se aplana (Le Toan et al., 1992; Imhoff, 1995). Si la señal ya está saturada el radar no distingue un bosque de 25 m de uno de 35 m, y eso es un problema justamente en los bosques maduros, que son los que más carbono tienen.

La saturación depende de la longitud de onda, y en general se acepta que la banda C satura antes que la L y la L antes que la P (Mitchard et al., 2009; Yu y Saatchi, 2016). Sin embargo, al revisar la literatura los valores reportados varían bastante de un estudio a otro. Joshi et al. (2017) mostraron que parte de esa variación no es física, sino que depende de cómo se define la saturación y de cuánto ruido tienen los datos: con datos más ruidosos la saturación aparece antes.

Hasta hace poco tampoco era fácil comparar bandas, porque no había datos de banda L abiertos y con revisita frecuente. ALOS-2 tiene banda L, pero sus datos en general no son libres. Con NISAR, la misión de NASA e ISRO lanzada el 30 de julio de 2025, esto cambió: tiene un radar de banda L de 24 cm, revisita de 12 días y política de datos abierta ([NASA](https://science.nasa.gov/mission/nisar/mission-overview/)). Como Sentinel-1 ya lleva más de diez años con datos abiertos de banda C, ahora se pueden comparar las dos bandas en el mismo bosque y en la misma época.

Para esta comparación escogí la isla de Barro Colorado (BCI), en Panamá. Es de los bosques tropicales más estudiados, tiene bosque maduro y secundario viejo y cuenta con lidar aerotransportado desde hace años (Mascaro et al., 2011). Como altura de referencia usé productos abiertos del Smithsonian: un modelo de superficie de 2023 hecho con dron y el modelo de terreno del lidar de 2009. La banda C se trabajó con Sentinel-1 de 2023 y 2026, y la banda L con seis escenas NISAR de diciembre de 2025 y enero de 2026.

# 2. Marco teórico

## 2.1 Retrodispersión del radar

Un radar de apertura sintética (SAR) emite pulsos de microondas hacia un costado de su trayectoria y registra la energía que regresa. La energía que regresa por unidad de área es el coeficiente de retrodispersión, que se puede normalizar de varias maneras. σ⁰ se normaliza por el área en el terreno y γ⁰ por el área perpendicular a la línea de vista. Aquí se usa γ⁰ con corrección radiométrica de terreno (RTC), que además corrige el efecto de la pendiente con un modelo de elevación (Small, 2011). En BCI esto es importante porque el relieve es ondulado, y sin esa corrección las laderas que miran hacia el radar aparecerían más brillantes solo por geometría.

La retrodispersión normalmente se expresa en decibeles, \( \gamma^0_{dB} = 10 \log_{10}(\gamma^0) \). Un detalle que hay que cuidar es que los promedios se calculan en potencia lineal y solo al final se pasa a dB, porque promediar directamente en dB sesga el resultado hacia abajo.

Las imágenes SAR tienen speckle, un ruido que se produce por la interferencia entre muchos dispersores dentro de cada píxel. Se reduce promediando píxeles vecinos (multilook) o varias fechas. Entre más looks se promedien la varianza baja, pero también se pierde resolución (Lee y Pottier, 2009).

## 2.2 Mecanismos de dispersión en un bosque

Según Woodhouse (2006), en un bosque la señal puede regresar por tres caminos principales:

- Dispersión superficial, cuando rebota en el suelo. Es la dominante en suelo desnudo o pasto.
- Dispersión de volumen, cuando la señal rebota varias veces entre hojas, ramas y troncos. En bosques es la más importante.
- Doble rebote, cuando la señal pega en el suelo y luego en un tronco, o al revés. Se presenta sobre todo en bosques inundados y zonas urbanas.

La penetración en el dosel depende de la longitud de onda, ya que los elementos mucho más pequeños que la onda casi no la afectan. La banda C (unos 5,6 cm) interactúa principalmente con hojas y ramas pequeñas de las capas superiores. La banda L (unos 24 cm) pasa a través de las hojas y responde más a ramas gruesas y troncos, por lo que penetra más y debería seguir respondiendo en bosques más altos (Mitchard et al., 2009).

## 2.3 Polarización

El radar emite y recibe en polarización horizontal (H) o vertical (V). Las combinaciones copolarizadas (HH, VV) responden más a la dispersión superficial y al doble rebote. Las cruzadas (HV, VH) se generan sobre todo cuando la señal rebota varias veces y cambia de orientación, es decir, en la dispersión de volumen, y por eso se consideran las más relacionadas con la vegetación.

Sentinel-1 en modo IW adquiere en VV y VH, y NISAR en la mayoría de las zonas terrestres adquiere en HH y HV. Si se tienen las dos polarizaciones con fase se puede calcular la matriz de covarianza 2×2 y sacar descriptores como la entropía y el ángulo α, que vienen de la descomposición de Cloude y Pottier (1997). Esa descomposición se pensó para datos quad-pol, así que con dos polarizaciones es una adaptación. Hay también índices más simples, como la razón cruzada/copolarizada, el RVI dual-pol o el DpRVI de Mandal et al. (2020), que usa el grado de polarización.

## 2.4 Saturación

El modelo de nube de agua (Attema y Ulaby, 1978) ayuda a entender por qué ocurre la saturación. El dosel se representa como una nube de partículas (hojas y ramas) que dispersa y atenúa la señal, y la retrodispersión total es la suma de lo que aporta la vegetación más lo que llega al suelo y vuelve atenuado:

\[ \sigma^0 = A \cos\theta \,(1 - \tau^2) + \sigma^0_{suelo}\, \tau^2, \qquad \tau^2 = \exp\!\left(-\frac{2BV}{\cos\theta}\right) \]

donde \( V \) es una variable de la vegetación (aquí la altura), \( \theta \) el ángulo de incidencia y \( B \) un coeficiente de atenuación. A medida que la vegetación aumenta, \( \tau^2 \) tiende a cero, la contribución del suelo desaparece y el término de vegetación llega a su máximo \( A\cos\theta \). De ahí en adelante la señal deja de cambiar. La curva resultante es una exponencial con asíntota, que es el modelo que usé.

El problema es decidir en qué punto la curva "satura", porque una exponencial nunca deja de subir del todo. Por eso hay autores que usan el 90 o el 95 % de la asíntota, otros el punto donde la pendiente baja de cierto valor y otros el quiebre de una regresión segmentada. Joshi et al. (2017) proponen relacionarlo con el ruido: si la señal sigue subiendo, pero menos que el ruido de la medición, en la práctica ya no sirve para separar alturas. Para no depender de una sola definición trabajé con tres criterios.

## 2.5 Lidar y modelo de altura del dosel

El lidar aerotransportado emite pulsos láser y mide su tiempo de regreso. Parte de los pulsos pasa por los huecos del dosel y llega al suelo. Con los primeros retornos se construye el modelo digital de superficie (DSM) y con los retornos de suelo el modelo digital de terreno (DTM). La diferencia \( CHM = DSM - DTM \) es el modelo de altura del dosel (Lefsky et al., 2002), que a 1 m de resolución es la mejor referencia de altura que se puede tener a escala de paisaje.

Del CHM se pueden calcular varias métricas por celda, como la altura media, percentiles altos como el P95 (que es menos sensible a árboles aislados que el máximo), la desviación estándar o la cobertura. La métrica que se elija influye en el resultado, ya que la altura media siempre es menor que el P95.

# 3. Planteamiento del problema y preguntas

No está claro a qué altura de dosel saturan las bandas C y L en un bosque tropical como el de BCI, ni si la diferencia entre ellas se mantiene cuando se considera la incertidumbre y la autocorrelación espacial. La mayoría de estudios trabajan con biomasa y no con altura, y muchos usan un solo criterio de saturación. A esto se suma que en un bosque maduro casi todas las celdas tienen dosel alto, por lo que puede faltar la parte de subida de la curva. Con NISAR y Sentinel-1 ahora es posible hacer la comparación con datos abiertos en un mismo sitio.

Las preguntas que guiaron el trabajo fueron:

1. ¿A partir de qué altura de dosel la retrodispersión de banda C (VV, VH) y de banda L (HH, HV) deja de responder de forma útil a la altura en BCI?
2. Si el rango de alturas de la isla no permite ajustar la curva completa, ¿la señal todavía responde a la altura por encima de 20 m?
3. ¿La polarización cruzada conserva más sensibilidad que la copolarizada?
4. ¿La banda L tiene un rango sensible más amplio que la banda C?

# 4. Hipótesis

- H1. La banda L en HV satura a una altura mayor que la banda C en VH, y la diferencia de H95 (HV menos VH), estimada con bootstrap por bloques espaciales, tiene un intervalo de confianza del 95 % que no incluye el cero.
- H2. En las dos bandas la polarización cruzada (HV, VH) satura a una altura mayor que la copolarizada (HH, VV), por su mayor relación con la dispersión de volumen.
- H3. En el bosque maduro de BCI (P95 de 20 m o más) la banda C ya está saturada, es decir, la pendiente de γ⁰ contra la altura es casi cero y su efecto en 10 m es menor que el ruido residual.

# 5. Objetivos

Objetivo general: evaluar la saturación de la retrodispersión en banda C (Sentinel-1) y banda L (NISAR) frente a la altura del dosel en la isla de Barro Colorado, con un modelo de altura del dosel de 2023 como referencia.

Objetivos específicos:

1. Construir una rejilla común de 50 m con métricas de altura del dosel y la retrodispersión γ⁰ de Sentinel-1 y NISAR.
2. Ajustar curvas de saturación para cada variable de radar y calcular la altura de saturación con tres criterios (H95, Hb y H_ruido).
3. Medir la sensibilidad en el rango alto (H ≥ 20 m), estimar la incertidumbre con bootstrap por bloques espaciales y comparar polarizaciones mediante diferencias pareadas.
4. Evaluar cómo cambian los resultados según la métrica de altura, la resolución, la fecha del radar y la inclusión de la orilla.

# 6. Área de estudio

La isla de Barro Colorado se encuentra en el lago Gatún, en la zona del Canal de Panamá (9,15° N y 79,85° O). Se formó en 1914, cuando se represó el río Chagres para crear el lago. Tiene alrededor de 1500 ha, se eleva 137 m sobre el nivel del lago y su bosque ha permanecido relativamente sin perturbación durante al menos 100 años ([STRI](https://striresearch.si.edu/physical-monitoring/barro-colorado/)). La precipitación anual ronda los 2600 mm, con una estación seca marcada: entre enero y abril llueven en promedio de 30 a 95 mm por mes, mientras que de mayo a diciembre se superan los 250 mm mensuales ([STRI, resumen meteorológico 2014](https://biogeodb.stri.si.edu/physical_monitoring/pdf/BCI%20Met&Hyd%20Report%202014.pdf)).

El bosque es tropical semideciduo. Más o menos la mitad de la isla es bosque maduro y la otra mitad bosque secundario de más de 100 años. Allí está la parcela de 50 ha de ForestGEO, donde se censan todos los árboles periódicamente. La isla la administra el Instituto Smithsonian de Investigaciones Tropicales (STRI) y ha tenido varios vuelos lidar (Mascaro et al., 2011).

Para este trabajo BCI tiene una ventaja clara, que es la cantidad de información y la buena resolución de los datos de altura. Pero también tiene una desventaja, que al final terminó siendo lo que más pesó en los resultados: casi toda la isla tiene dosel alto, y por lo tanto hay muy pocas celdas bajas para definir la parte de subida de la curva.

El sistema de referencia es UTM zona 17 Norte (EPSG:32617). La rejilla de análisis va de 624 000 a 629 850 m en x y de 1 009 700 a 1 014 950 m en y, con 117 × 105 celdas de 50 m (12 285 en total, incluyendo el lago).

# 7. Datos

## 7.1 Sentinel-1 (banda C)

Sentinel-1 es la misión de radar del programa Copernicus de la Agencia Espacial Europea, con un SAR de banda C a 5,405 GHz (Torres et al., 2012). Sobre tierra adquiere en modo Interferometric Wide swath (IW) con polarización dual VV+VH. Usé el producto RTC de Microsoft Planetary Computer (colección `sentinel-1-rtc`), que entrega γ⁰ con corrección de terreno a 10 m en UTM 17N. Como solo trae intensidades y no fase, en banda C no fue posible calcular descriptores polarimétricos.

Trabajé con tres periodos, separando en cada uno las órbitas ascendente y descendente:

| Periodo | Fechas | Escenas ascendentes | Escenas descendentes | Uso |
|---|---|---|---|---|
| Seca 2026 | 7 de enero a 25 de abril de 2026 | 8 | 8 | Análisis principal |
| Ventana NISAR | 26 de diciembre de 2025 a 31 de enero de 2026 | 2 | 3 | Misma época que las escenas NISAR |
| Seca 2023 | 11 de enero a 29 de abril de 2023 | 10 | 10 | Mismo año del modelo de superficie |

Tabla. Escenas de Sentinel-1 usadas. Todas son de Sentinel-1A.

## 7.2 NISAR (banda L)

NISAR es una misión conjunta de NASA e ISRO lanzada el 30 de julio de 2025. Lleva un radar de banda L (24 cm) y uno de banda S, orbita a 747 km de altura con ciclo de repetición de 12 días y un barrido de unos 240 km, y sus datos son libres ([NASA](https://science.nasa.gov/mission/nisar/mission-overview/)).

El producto que usé es el L2 GCOV (Geocoded Polarimetric Covariance), que contiene los términos de la matriz de covarianza en γ⁰, con corrección radiométrica de terreno y ya geocodificados, a 10 o 20 m ([ASF](https://nisar-docs.asf.alaska.edu/gcov/)). Los términos de la diagonal (HHHH y HVHV) corresponden a las intensidades. De acuerdo con ASF, los términos fuera de la diagonal, como HHHV, solo vienen en adquisiciones quad-pol, y para escenas dual-pol habría que calcularlos desde el GSLC ([ASF](https://nisar-docs.asf.alaska.edu/gcov/)).

Al buscar en el catálogo CMR de NASA encontré seis escenas dual-pol (DHDH) de la colección beta `NISAR_L2_GCOV_BETA_V1` sobre BCI: tres de la órbita descendente 040 (18 y 30 de diciembre de 2025 y 11 de enero de 2026) y tres de la ascendente 076 (21 de diciembre de 2025, 2 y 14 de enero de 2026). La colección provisional empieza el 16 de junio de 2026. Para descargarlas se necesita cuenta de NASA Earthdata. Las seis se usaron en el análisis (sección 10).

## 7.3 Modelo de altura del dosel

El CHM del vuelo lidar de 2023 no es público, así que construí uno a partir de dos productos abiertos del Smithsonian, ambos a 1 m en UTM 17N y con licencia CC BY 4.0 ([Smithsonian Figshare](https://smithsonian.figshare.com/articles/dataset/Digital_Surface_Models_Whole_Island_2018-2023/24021381/2)):

- `DSM_2023.tif`: modelo digital de superficie de toda la isla, obtenido por fotogrametría con dron en 2023.
- `LidarDEM_BCI.tif`: modelo digital de terreno del lidar aerotransportado de 2009.

El CHM se calculó como \( CHM = DSM_{2023} - DEM_{2009} \). Esta forma de calcularlo tiene dos limitaciones. Por un lado, la fotogrametría reconstruye bien el techo del dosel pero no ve el fondo de los claros, por lo que en zonas con huecos la altura puede quedar sobreestimada. Por otro, el terreno es de 2009, aunque en 14 años el terreno cambia muy poco salvo por derrumbes. Para el agua usé una regla simple: los píxeles con DEM por debajo del valor mínimo del modelo (36,14 m) más 1,5 m se marcaron como lago. Los valores negativos del CHM solo aparecieron en la orilla, que de todas formas se excluyó. Quedaron 15,9 millones de píxeles válidos, con percentiles 5, 50 y 95 de 5,0, 22,0 y 36,4 m.

En caso de conseguir el CHM lidar de 2023 con el STRI, el notebook 01 tiene una variable (`RUTA_CHM_STRI`) para usarlo en vez de la resta.

## 7.4 Datos auxiliares

- Pendiente calculada a partir del DEM lidar 2009, remuestreado a 10 m para reducir el ruido.
- Máscara de agua derivada del mismo DEM.

# 8. Metodología

La figura 1 resume el flujo de trabajo. Todo el procesamiento se hizo en Python, con un módulo de funciones (`bci_sat.py`) y tres notebooks.

![Figura 1. Flujo de trabajo.](figuras/flujo_trabajo.png)

## 8.1 Preprocesamiento del radar

Los dos productos ya vienen con RTC en γ⁰ (Small, 2011), por lo que no hubo que hacer la corrección de terreno. Los pasos fueron:

1. Buscar en el catálogo STAC las escenas de cada periodo que cubren BCI.
2. Separar por órbita. La ascendente y la descendente ven el terreno desde direcciones y ángulos de incidencia distintos, y mezclarlas introduce variación que no tiene que ver con el bosque.
3. Recortar cada escena, llevarla a la grilla de la primera y promediar en el tiempo en potencia lineal, para reducir el speckle y el efecto de fechas con lluvia.
4. Agregar a la rejilla de 50 m promediando en lineal (5 × 5 píxeles de 10 m por fecha) y convertir a dB al final.

## 8.2 Variables de radar

- Banda C: γ⁰ VV, γ⁰ VH y la razón VH/VV (en dB, VH − VV), para cada órbita. Las variables se nombran con el sufijo de la órbita, por ejemplo `VH_A` (ascendente) o `VV_D` (descendente).
- Banda L: γ⁰ HH, γ⁰ HV y la razón HV/HH. El código también deja preparada la entropía, el ángulo α y el DpRVI (Mandal et al., 2020) a partir de la matriz de covarianza 2×2, para cuando el producto traiga el término cruzado:

\[ C_2 = \begin{bmatrix} \langle |S_{HH}|^2 \rangle & \langle S_{HH} S_{HV}^* \rangle \\ \langle S_{HV} S_{HH}^* \rangle & \langle |S_{HV}|^2 \rangle \end{bmatrix} \]

## 8.3 Métricas de altura

A partir del CHM de 1 m calculé por celda de 50 m la altura media, el P95 (métrica principal), la altura máxima, la cobertura (fracción de píxeles por encima de 5 m) y la fracción de píxeles válidos. La agregación se hizo con bloques exactos de 50 × 50 píxeles alineados con la rejilla del radar.

## 8.4 Máscaras

Se excluyeron las celdas que cumplían alguna de estas condiciones:

- Menos del 90 % de píxeles válidos del CHM, lo que elimina el lago y las celdas mixtas.
- Pendiente media mayor a 20°. Aunque el RTC corrige la radiometría, en pendientes fuertes quedan errores y puede haber sombra o layover.
- Algún píxel de agua a 50 m o menos de la celda. En la orilla, parte del píxel de radar puede caer sobre el agua, que es muy oscura, y eso baja la señal sin relación con la altura de los árboles.

De las 12 285 celdas, 5990 tenían al menos 90 % de CHM válido. Por pendiente se eliminaron 645 y por orilla 1326, quedando 4019 celdas para el análisis principal. Como prueba de sensibilidad repetí el análisis con la orilla incluida (5345 celdas).

## 8.5 Control de calidad de la alineación

Antes de ajustar los modelos revisé que el radar y el lidar estuvieran bien alineados. Para eso comparé la máscara de tierra del radar (γ⁰ VV > −12 dB) con la del CHM, desplazando una sobre otra entre −20 y +20 celdas. El mejor acuerdo (93,7 %) se dio con desplazamiento cero. Esta revisión me sirvió para detectar un error en la primera versión del código: las imágenes de radar se pasaban a la tabla en orden (y, x) y las alturas en orden (x, y), con lo que cada valor de radar terminaba en la celda equivocada. Mientras estuvo el error aparecía un grupo de celdas de bosque alto con valores típicos de agua (−18 dB en VV) y el ruido residual era de unos 5 dB. Al corregirlo, el ruido residual bajó a menos de 1 dB. En ese mismo paso amplié el recorte de Sentinel-1, que inicialmente dejaba por fuera el extremo este de la isla.

## 8.6 Modelos de saturación

Para cada variable de radar \( y \) (en dB) frente a la altura \( H \) (P95) ajusté dos modelos por mínimos cuadrados no lineales.

Modelo exponencial con asíntota:

\[ y = a + b\,(1 - e^{-H/c}) \]

donde \( a \) es el valor a altura cero, \( b \) el rango dinámico y \( c \) una escala de altura. Es la forma que predice el modelo de nube de agua.

Modelo lineal con meseta (regresión segmentada, Muggeo, 2003):

\[ y = y_0 + m \cdot \min(H, H_b) \]

## 8.7 Criterios de saturación

1. H95: altura a la que la curva exponencial alcanza el 95 % de su rango dinámico, \( H_{95} = c \ln 20 \approx 3c \).
2. Hb: punto de quiebre de la regresión segmentada.
3. H_ruido: altura desde la cual lo que le falta por subir a la curva, \( b\,e^{-H/c} \), es menor que la desviación estándar de los residuos \( s \) (Joshi et al., 2017):

\[ H_{ruido} = c \ln\!\left(\frac{b}{s}\right) \]

Consideré interpretable un ajuste exponencial solo si cumplía tres condiciones: H95 menor o igual a la altura máxima observada, \( c \) mayor a 0,6 m (si \( c \) queda en el límite inferior, el modelo es un escalón y no una curva) y al menos 30 celdas por debajo de H95. Esta última condición la agregué pensando en BCI, porque si casi no hay celdas por debajo de H95 la parte de subida de la curva no está respaldada por datos.

## 8.8 Pendiente en el rango alto

Como era de esperarse que en BCI faltara la parte baja de la curva, agregué una prueba que no depende de ajustarla completa. Para las celdas con \( H \geq 20 \) m calculé la pendiente de la regresión lineal de γ⁰ contra H (en dB por cada 10 m) y la correlación de Spearman \( \rho \). Si la señal está saturada, la pendiente debería ser cercana a cero y, sobre todo, el cambio en 10 m debería ser mucho menor que el ruido residual \( s \).

## 8.9 Incertidumbre: bootstrap por bloques espaciales

Las celdas vecinas se parecen entre sí, y un bootstrap convencional daría intervalos demasiado estrechos. Por eso usé un bootstrap por bloques: dividí el área en bloques de 300 × 300 m (hasta 36 celdas cada uno), y en cada réplica remuestreé bloques con reemplazo y volví a ajustar los dos modelos y la pendiente del rango alto para todas las variables. Hice 200 réplicas y tomé como intervalo del 95 % los percentiles 2,5 y 97,5. Para comparar dos variables calculé la diferencia dentro de cada réplica, con los mismos bloques (comparación pareada), y la consideré significativa si el intervalo no incluía el cero.

## 8.10 Análisis de sensibilidad

- Métrica de altura: altura media en lugar del P95.
- Resolución: celdas de 100 m (2 × 2 celdas, con el radar promediado en lineal).
- Fecha del radar: Sentinel-1 de la estación seca de 2023 (año del DSM) y de la ventana de NISAR, comparados con la estación seca de 2026. También calculé la diferencia de VH entre 2026 y 2023 por celda para buscar claros nuevos.
- Orilla: análisis repetido con las celdas a 50 m o menos del lago.

## 8.11 Herramientas y archivos

Usé Python con xarray, rioxarray, pystac-client, planetary-computer, earthaccess, h5py, scipy, pandas y matplotlib.

| Archivo | Contenido |
|---|---|
| `bci_sat.py` | Funciones comunes: conversión dB/lineal, CHM, pendiente, compuestos de Sentinel-1, lectura de GCOV, modelos, criterios y bootstrap |
| `01_adquisicion.ipynb` | Descarga del DSM y DEM (Figshare), compuestos de Sentinel-1 por periodo y órbita, búsqueda y descarga de NISAR GCOV |
| `02_rejilla_y_variables.ipynb` | CHM, métricas por celda, pendiente, agua y orilla, radar a 50 m, máscaras y tabla por celda |
| `03_saturacion.ipynb` | Ajustes, criterios, pendiente del rango alto, bootstrap, diferencias pareadas y sensibilidad |
| `nisar_firmar_urls.py`, `nisar_recortar.py` | Alternativa para bajar solo el recorte de BCI de cada GCOV sin descargar el archivo completo |

Todo el código, los datos intermedios y las figuras están en el repositorio del trabajo (sección 14).

# 9. Resultados

## 9.1 Altura del dosel

![Figura 2. CHM 2023 (izquierda), P95 por celda de 50 m (centro) y pendiente con el contorno de las celdas usadas (derecha).](figuras/mapa_chm_mascaras.png)

En la figura 2 se ve un dosel alto y bastante continuo en toda la isla. Las celdas más bajas están en la orilla y en algunos claros del interior, y las pendientes mayores a 20° se concentran en el centro y el norte, en las laderas de las quebradas.

![Figura 3. Distribución de la altura P95 por celda.](figuras/histograma_alturas.png)

En las 4019 celdas del análisis principal el P95 tiene una media de 33,4 m (desviación estándar de 5,2 m), con mínimo de 15,6 m y máximo de 52,9 m. No hay ninguna celda con P95 menor a 15 m, solo 26 tienen menos de 20 m y 222 menos de 25 m (figura 3). La cobertura media es de 0,98, es decir, el interior es prácticamente todo dosel cerrado. Al incluir la orilla aparecen 38 celdas con menos de 10 m y 136 con menos de 20 m. Con esto se confirma lo que se temía desde el planteamiento: en el interior de BCI no hay suficiente dosel bajo para ver la subida de la curva.

## 9.2 Retrodispersión de banda C y banda L

| Variable | Órbita A, mediana (dB) | Órbita D, mediana (dB) | Desv. est. entre celdas (dB) |
|---|---|---|---|
| VV (C) | −6,3 | −6,3 | 0,85–0,94 |
| VH (C) | −12,2 | −12,5 | 0,77–0,89 |
| HH (L) | −6,4 | −6,4 | 0,82–0,83 |
| HV (L) | −11,7 | −11,7 | 0,80 |

Tabla. γ⁰ en las 4019 celdas del análisis principal.

Son valores típicos de bosque tropical denso. En las dos bandas la variación entre celdas es menor a 1 dB, muy poco si se compara con el contraste entre bosque y agua (el lago queda por debajo de −17 dB). En NISAR cada celda de 50 m promedia 25 píxeles de 10 m en cada una de las 3 fechas por órbita, y el número de looks por píxel del GCOV tiene una mediana de 4,4 a 4,5.

## 9.3 Curvas de saturación

![Figura 4. γ⁰ contra altura P95 en el análisis principal (sin orilla), con los dos modelos y la mediana por clases de 2 m. Arriba banda C (VV, VH) y abajo banda L (HH, HV); A es órbita ascendente y D descendente.](figuras/curvas_saturacion.png)

En casi todas las variables la nube de puntos es prácticamente horizontal (figura 4). La excepción es la banda L en órbita descendente, donde las medianas por clase suben de forma suave hasta unos 33 m.

| Var. | b | c | H95 | Hb | Hruido | s | n < H95 | Válido |
|---|---|---|---|---|---|---|---|---|
| VV_A | 7,28 | 6,07 | 18,2 | 31,4 | 13,1 | 0,85 | 8 | No |
| VH_A | 8,91 | 6,65 | 19,9 | 32,6 | 16,3 | 0,77 | 25 | No |
| VV_D | 2,84 | 0,50 | 1,5 | 14,3 | 0,6 | 0,94 | 0 | No |
| VH_D | 1,69 | 0,56 | 1,7 | 13,2 | 0,4 | 0,89 | 0 | No |
| HH_A | 1,29 | 5,61 | 16,8 | 25,3 | 2,5 | 0,83 | 6 | No |
| HV_A | 1,47 | 5,29 | 15,8 | 27,0 | 3,2 | 0,80 | 1 | No |
| HH_D | 3,78 | 9,97 | 29,9 | 33,1 | 15,3 | 0,82 | 1011 | Sí |
| HV_D | 2,82 | 10,75 | 32,2 | 33,1 | 13,6 | 0,80 | 1643 | Sí |
| VH/VV_A | 1,15 | 10,70 | 32,0 | 25,4 | 8,9 | 0,50 | 1600 | Sí* |
| VH/VV_D | 1,00 | 23,64 | 70,8 | 36,1 | 16,5 | 0,50 | 4019 | No |
| HV/HH_A | 8,13 | 0,52 | 1,6 | 17,6 | 1,4 | 0,54 | 0 | No |
| HV/HH_D | 1,72 | 0,54 | 1,6 | 23,9 | 0,6 | 0,55 | 0 | No |

Tabla. Ajustes con las 4019 celdas del análisis principal. b y s en dB; c, H95, Hb y Hruido en m; n < H95 es el número de celdas por debajo de H95. *Cumple las condiciones solo formalmente.

En banda C ninguno de los ajustes resultó interpretable. En la órbita ascendente el modelo exponencial da un H95 de 18 a 20 m, pero solo hay 8 y 25 celdas por debajo de esa altura, de modo que la subida de la curva es una extrapolación del modelo. En la descendente el parámetro \( c \) quedó en el límite inferior (0,5 m) y el modelo se reduce a una línea horizontal con un escalón en cero, que en la práctica significa que no encontró ninguna subida.

En banda L la órbita ascendente se comporta como la banda C: el rango dinámico es de apenas 1,3 a 1,5 dB y casi no hay celdas por debajo de H95. En la descendente, en cambio, HH y HV sí tienen ajustes interpretables, con H95 de 29,9 y 32,2 m y quiebre en 33,1 m. Aquí hay más de 1000 celdas por debajo de H95, así que la curva sí se apoya en datos entre 20 y 30 m. Con el bootstrap el H95 queda en 30,1 m [19,9–54,9] para HH_D y 32,4 m [19,2–66,2] para HV_D. Los intervalos son amplios porque la curva es muy suave, y el Hb resulta más estable: 33,1 m [31,2–36,2] y 33,0 m [30,2–39,1].

Las razones de polarización (VH/VV y HV/HH) tienen rangos dinámicos de 1 a 2 dB o ajustes en el límite, y no sirven para estimar alturas en este bosque.

## 9.4 Pendiente en el rango alto

![Figura 5. Pendiente de γ⁰ contra el P95 para H ≥ 20 m, con intervalo de 95 % del bootstrap por bloques. Azul: banda C; rojo: banda L.](figuras/pendiente_rango_alto.png)

| Variable | Pendiente (dB/10 m) [IC 95 %] | ρ [IC 95 %] | Pendiente / s |
|---|---|---|---|
| VV_A | 0,05 [−0,00 – 0,11] | 0,04 [0,01 – 0,08] | 6 % |
| VH_A | 0,10 [0,06 – 0,15] | 0,08 [0,05 – 0,12] | 13 % |
| VV_D | −0,23 [−0,29 – −0,15] | −0,12 [−0,14 – −0,08] | 24 % |
| VH_D | −0,11 [−0,18 – −0,04] | −0,06 [−0,09 – −0,02] | 12 % |
| HH_A | −0,01 [−0,05 – 0,04] | 0,01 [−0,02 – 0,04] | 1 % |
| HV_A | −0,00 [−0,05 – 0,04] | 0,01 [−0,02 – 0,04] | 0 % |
| HH_D | 0,14 [0,07 – 0,21] | 0,10 [0,06 – 0,14] | 17 % |
| HV_D | 0,13 [0,07 – 0,19] | 0,09 [0,06 – 0,13] | 16 % |
| VH/VV_A | 0,05 [0,02 – 0,09] | 0,06 [0,03 – 0,09] | 10 % |
| VH/VV_D | 0,11 [0,08 – 0,15] | 0,11 [0,08 – 0,15] | 22 % |
| HV/HH_A | −0,00 [−0,03 – 0,03] | −0,01 [−0,04 – 0,02] | 0 % |
| HV/HH_D | −0,02 [−0,06 – 0,02] | −0,02 [−0,05 – 0,02] | 4 % |

Tabla. Pendiente y correlación para H ≥ 20 m (mediana e intervalo de 200 réplicas del bootstrap por bloques). La última columna es |pendiente| / s.

Los efectos son pequeños en las dos bandas. La pendiente positiva más alta es la de HH_D, de 0,14 dB por cada 10 m, que equivale a una sexta parte del ruido de una celda, y ninguna correlación de Spearman pasa de 0,12 en valor absoluto. En banda C se cumple H3: una celda de 25 m y una de 45 m tienen prácticamente la misma retrodispersión.

En banda L el comportamiento depende de la órbita. En la descendente HH y HV tienen pendientes positivas con intervalos que no incluyen el cero, mientras que en la ascendente las pendientes son nulas. En banda C, por su parte, la órbita descendente da pendientes negativas, o sea que los doseles más altos se ven ligeramente más oscuros. Una posible explicación es que los árboles más altos tienden a estar en valles o en laderas con cierta orientación, y la corrección de terreno no elimina por completo el efecto de la geometría. El hecho de que el signo y la magnitud cambien con la órbita en ambas bandas sugiere que, cuando la señal está cerca de saturarse, la geometría de observación pesa casi lo mismo que la altura.

## 9.5 Comparaciones pareadas (H1 y H2)

| Comparación | Pendiente rango alto (dB/10 m) [IC 95 %] | ¿Excluye el cero? | H95 (m) [IC 95 %] |
|---|---|---|---|
| HV_D − VH_D (H1) | 0,24 [0,15 – 0,33] | Sí | No comparable* |
| HV_A − VH_A (H1) | −0,11 [−0,17 – −0,05] | Sí (signo contrario) | No comparable* |
| HH_D − VV_D | 0,37 [0,28 – 0,45] | Sí | No comparable* |
| HH_A − VV_A | −0,05 [−0,12 – 0,01] | No | No comparable* |
| VH_D − VV_D (H2, C) | 0,11 [0,08 – 0,15] | Sí | 0,1 [−0,4 – 0,6] |
| VH_A − VV_A (H2, C) | 0,05 [0,02 – 0,09] | Sí | 1,8 [−4,9 – 8,8] |
| HV_D − HH_D (H2, L) | −0,02 [−0,06 – 0,02] | No | 4,4 [−8,7 – 27,1] |
| HV_A − HH_A (H2, L) | −0,00 [−0,03 – 0,03] | No | −1,8 [−36,0 – 35,7] |

Tabla. Diferencias pareadas del bootstrap por bloques. *El bootstrap entrega un valor, pero al menos una de las dos curvas no es interpretable y la diferencia de H95 no tiene sentido físico.

H1 estaba planteada en términos del H95, y de esa forma no se pudo probar porque la curva de VH no es interpretable en ninguna órbita. El bootstrap da para HV_D − VH_D una diferencia de 34 m [17,5–64,7], pero ese valor resulta de restar a un H95 que sí está respaldado (32 m) otro que en realidad no existe (1,6 m). Usando la pendiente del rango alto, en la órbita descendente la banda L conserva 0,24 dB por cada 10 m más que la banda C en polarización cruzada y 0,37 en copolarizada, las dos significativas. En la ascendente ocurre lo contrario, ya que VH tiene algo más de pendiente que HV. Por lo tanto, H1 solo se apoya parcialmente, en una de las dos órbitas.

H2 se cumple en la dirección esperada en banda C, pues VH tiene un poco más de pendiente que VV en ambas órbitas, aunque la diferencia es tan pequeña que no tiene utilidad práctica. En banda L no se cumple: HV y HH se comportan casi igual y la razón HV/HH es plana.

## 9.6 Sensibilidad

| Variable | P95, 50 m | Altura media, 50 m | P95, 100 m | ρ con P95 a 100 m |
|---|---|---|---|---|
| VV_A | 0,05 | 0,05 | −0,00 | 0,02 |
| VH_A | 0,10 | 0,13 | 0,06 | 0,07 |
| VV_D | −0,22 | −0,30 | −0,11 | −0,05 |
| VH_D | −0,11 | −0,10 | −0,00 | 0,02 |
| HH_A | −0,01 | 0,18 | 0,09 | 0,12 |
| HV_A | −0,01 | 0,17 | 0,11 | 0,13 |
| HH_D | 0,14 | 0,16 | 0,15 | 0,15 |
| HV_D | 0,13 | 0,20 | 0,16 | 0,17 |

Tabla. Pendiente para H ≥ 20 m (dB/10 m) con distintas métricas y resoluciones, con todas las celdas.

Esta es la comparación donde más se separan las dos bandas. Al pasar de 50 a 100 m las pendientes de banda C se acercan aún más a cero (ρ entre −0,05 y 0,07). Si detrás hubiera una relación real tapada por el ruido, al promediar más celdas debería verse con más claridad, así que las pequeñas pendientes de banda C a 50 m parecen deberse a efectos locales como la topografía o los bordes de claros, más que a la altura. En banda L sucede lo opuesto: a 100 m las cuatro variables tienen pendientes positivas de 0,09 a 0,16 dB por cada 10 m y la correlación sube a 0,12–0,17, incluso en la órbita ascendente, que a 50 m era plana. Con la altura media en lugar del P95 la banda L también da positiva en las dos órbitas. Mi interpretación es que la banda L sí conserva una sensibilidad débil a la estructura del dosel por encima de 20 m, que a 50 m queda en parte oculta por el ruido, mientras que la banda C no la tiene.

| Variable | Seca 2026 | Seca 2023 | Ventana NISAR |
|---|---|---|---|
| VV_A | 0,05 (s = 0,85) | 0,05 (s = 0,80) | 0,06 (s = 1,02) |
| VH_A | 0,10 (s = 0,77) | 0,09 (s = 0,74) | 0,08 (s = 0,96) |
| VV_D | −0,22 (s = 0,94) | −0,18 (s = 0,90) | −0,24 (s = 1,05) |
| VH_D | −0,11 (s = 0,89) | −0,12 (s = 0,85) | −0,15 (s = 0,98) |

Tabla. Pendiente para H ≥ 20 m (dB/10 m) y ruido residual s (dB) de Sentinel-1 según el periodo.

Con Sentinel-1 los resultados casi no cambian entre 2023, 2026 y la ventana de diciembre–enero de NISAR. Esto es importante para la comparación, porque descarta que la diferencia con NISAR se deba a que las escenas son de otra época del año. La diferencia de VH entre 2026 y 2023 tiene una mediana de ±0,05 dB y solo 16 y 6 celdas de 4019 cambiaron más de 1,5 dB, así que los tres años entre el DSM y el radar no afectan el resultado.

## 9.7 Incluyendo la orilla

![Figura 6. γ⁰ contra P95 incluyendo las celdas a 50 m o menos del lago.](figuras/curvas_saturacion_con_orilla.png)

Cuando se incluye la franja de orilla (5345 celdas) aparece una parte de subida y todos los ajustes se vuelven interpretables (figura 6):

| Variable | H95 (m) | Hb (m) | Hruido (m) | s (dB) | n < H95 |
|---|---|---|---|---|---|
| VV_A | 25,0 | 21,0 | 20,2 | 1,08 | 487 |
| VH_A | 26,0 | 21,7 | 20,2 | 0,95 | 642 |
| VV_D | 23,5 | 22,3 | 17,4 | 1,44 | 324 |
| VH_D | 24,5 | 22,7 | 17,4 | 1,32 | 422 |
| HH_A | 20,7 | 18,6 | 16,6 | 1,14 | 149 |
| HV_A | 23,6 | 21,6 | 19,7 | 1,12 | 330 |
| HH_D | 20,4 | 15,1 | 15,9 | 1,04 | 142 |
| HV_D | 23,6 | 19,6 | 19,7 | 1,01 | 329 |

Tabla. Ajustes con la orilla incluida.

Con la orilla, las dos bandas se aplanan a alturas parecidas (H95 entre 20 y 26 m) y la banda L incluso un poco antes que la C. Si la subida se debiera a la altura de los árboles esto no tendría sentido, porque la banda L penetra más. En cambio, sí tiene sentido si la subida viene de la mezcla con agua: las celdas bajas de la orilla son las mismas que tienen agua dentro del píxel de radar, y el agua es muy oscura en ambas bandas. Lo que se está viendo es más una curva de cantidad de agua que de altura del bosque. Por eso no tomé estos valores como alturas de saturación, y el resultado refuerza la decisión de excluir la orilla del análisis principal.

# 10. Banda L (NISAR): datos usados y cuidados

Se usaron las seis escenas GCOV dual-pol de la colección beta: tres de la órbita ascendente 076 (21 de diciembre de 2025, 2 y 14 de enero de 2026) y tres de la descendente 040 (18 y 30 de diciembre de 2025, 11 de enero de 2026). Vienen en UTM 17N a 10 m, con las capas HHHH, HVHV, `numberOfLooks`, `mask` y el factor de conversión γ⁰ → σ⁰. Como indica la documentación de ASF para escenas dual-pol, no traen el término cruzado HHHV ([ASF](https://nisar-docs.asf.alaska.edu/gcov/)), por lo que no fue posible calcular la entropía, el ángulo α ni el DpRVI.

Cada archivo completo tiene más de 33 000 × 33 000 píxeles, así que en lugar de descargarlos leí por rangos HTTP solo la ventana de BCI (625 × 685 píxeles) y la guardé con la misma estructura interna en `datos/nisar/`. El notebook 01 también permite bajar los archivos completos con `earthaccess`, con el mismo resultado.

Antes de usarlos revisé la alineación con el CHM con la misma prueba de la sección 8.5. Para HV el mejor acuerdo en las dos órbitas fue con desplazamiento cero (85 %, igual que Sentinel-1 con el mismo umbral).

Hay que tener presente que son productos beta y que su calibración todavía puede cambiar. Un ajuste de calibración constante no movería la altura de saturación, pero uno que dependa del ángulo de incidencia sí podría hacerlo, y podría estar relacionado con la diferencia entre órbitas. Además, con 3 fechas por órbita el promedio temporal es menor que el de Sentinel-1 en la estación seca (8 fechas). Aun así, el ruido residual de NISAR (0,80 a 0,83 dB) quedó en el mismo orden que el de Sentinel-1 (0,77 a 0,94 dB).

# 11. Discusión

El resultado principal es que, en el bosque maduro de BCI, la banda C de Sentinel-1 ya está saturada en todo el rango de alturas observado, desde unos 20 m hasta más de 50 m. Esto es coherente con la física del problema. Con 5,6 cm de longitud de onda la señal interactúa con hojas y ramas pequeñas de la parte superior del dosel, y en un dosel cerrado con cobertura de 0,98 prácticamente no alcanza capas más bajas. Lo que registra el sensor es el techo del bosque, y la densidad de hojas en el techo no es muy distinta entre un bosque de 25 m y uno de 45 m.

La banda L de NISAR también está cerca de la saturación, aunque no por completo. En la órbita descendente sigue subiendo suavemente hasta unos 33 m, y a 100 m de resolución mantiene una correlación débil con la altura en ambas órbitas, cosa que la banda C pierde. Esto concuerda con la idea de que a 24 cm la señal atraviesa las hojas y responde a ramas gruesas y troncos (Mitchard et al., 2009; Yu y Saatchi, 2016). De todas formas la diferencia es pequeña. En el mejor de los casos, 10 m más de altura cambian la señal en 0,14 a 0,16 dB, mucho menos que el ruido de una celda. Con estos resultados, ni la banda C ni la banda L en intensidad dual-pol permitirían estimar la altura celda por celda en un bosque maduro como el de BCI. La banda L podría servir, como mucho, para diferenciar promedios de zonas grandes.

No esperaba que la órbita tuviera tanto efecto, y creo que es lo que más falta por explicar. En banda L la órbita descendente responde a la altura y la ascendente no, y en banda C la descendente da pendientes negativas. Las dos órbitas miran el relieve desde lados opuestos y con ángulos de incidencia distintos, y en BCI los árboles más altos no están distribuidos al azar sobre el relieve. Cuando la señal casi no cambia con la altura, estos efectos secundarios terminan pesando tanto como lo que se quiere medir. Un siguiente paso sería incluir el ángulo de incidencia local y la orientación de la ladera como covariables del modelo.

Otro punto que me parece importante es el metodológico. Si hubiera reportado el H95 del modelo exponencial sin revisar la distribución de los datos, la conclusión habría sido que VV satura a 18 m, VH a 20 m y que HV supera a VH por 34 m con un intervalo que no incluye el cero. Esos valores salen de curvas sin datos en la parte de subida. Joshi et al. (2017) ya señalaban que la saturación depende de cómo se define y del ruido, y en este caso se suma la dependencia del rango de alturas disponible. El análisis con la orilla lo muestra también: al incluir celdas mezcladas con agua aparecen curvas que se ven bien en las dos bandas, pero que se aplanan a la misma altura, y eso no es consistente con la física.

En cuanto a la diferencia de fechas, la comparación entre 2023 y 2026 indica que el dosel de BCI fue muy estable en banda C (mediana de cambio de ±0,05 dB) y que los resultados con Sentinel-1 no cambian entre periodos. Esto da confianza para usar un DSM de 2023 con radar de 2025 y 2026.

Por último, hay que recordar que el CHM se construyó con un DSM de dron y un DEM lidar, y no con un lidar completo de 2023. En claros profundos la fotogrametría puede sobreestimar la altura, lo que desplazaría algunos puntos hacia la derecha en las gráficas. Esto podría debilitar un poco la relación con la banda L, pero no cambia la conclusión de que la banda C está saturada.

# 12. Conclusiones

1. Se construyó un flujo de procesamiento reproducible con datos abiertos (Sentinel-1 RTC, NISAR GCOV y el DSM 2023 y DEM lidar 2009 del Smithsonian) para estudiar la saturación de la retrodispersión frente a la altura del dosel en una rejilla de 50 m.
2. En el interior de BCI (4019 celdas, P95 de 15,6 a 52,9 m, media de 33,4 m) la banda C está saturada. Entre 20 y 50 m la pendiente va de −0,23 a +0,10 dB por cada 10 m y a 100 m desaparece, con lo que se cumple H3.
3. La banda L conserva una sensibilidad débil por encima de 20 m. En la órbita descendente HH y HV tienen curvas interpretables con quiebre en 33 m y pendientes de 0,13 a 0,14 dB por cada 10 m, y a 100 m las cuatro variables de banda L tienen pendiente positiva (0,09 a 0,16 dB/10 m).
4. H1 se apoya solo en parte. Con la pendiente del rango alto, HV supera a VH en la órbita descendente (0,24 dB/10 m [0,15–0,33]) pero no en la ascendente. Con el H95 no se pudo probar porque la curva de VH no es interpretable.
5. H2 se cumple débilmente en banda C (VH ligeramente por encima de VV) y no se cumple en banda L, donde HV y HH se comportan igual.
6. Las curvas exponenciales y el H95 no deberían reportarse sin revisar cuántas celdas hay por debajo de H95. En BCI varios valores que parecían razonables se apoyaban en menos de 30 celdas, y la orilla genera curvas engañosas por la mezcla con agua.
7. En banda C los resultados se mantienen entre 2023, 2026 y la ventana de NISAR, así que la diferencia entre bandas no se explica por la fecha.

# 13. Limitaciones y trabajo futuro

- Las escenas NISAR son de la colección beta y solo hay 3 por órbita. Sería necesario repetir el análisis con la colección provisional o validada y con una estación seca completa.
- El GCOV dual-pol no trae el término cruzado HHHV, por lo que no se calcularon descriptores polarimétricos. Se podrían obtener a partir del GSLC.
- El CHM combina un DSM fotogramétrico de 2023 con un DEM lidar de 2009 y no es un lidar completo de 2023. Si el STRI facilita el CHM lidar de 2023, se puede reemplazar con la variable `RUTA_CHM_STRI`.
- En BCI casi no hay dosel bajo. Para estimar la altura de saturación propiamente dicha haría falta un sitio con un gradiente de alturas, o ampliar el área a los alrededores del canal con otro lidar.
- La diferencia entre órbitas apunta a efectos de geometría, y convendría incluir el ángulo de incidencia local y la orientación de la ladera en el modelo.
- La máscara de agua por umbral del DEM y la franja de 50 m son decisiones sencillas. Un buffer mayor o una máscara de agua derivada del propio radar podrían cambiar los resultados con orilla.

# 14. Repositorio del trabajo y reproducibilidad

Todo el material del trabajo está en el repositorio [github.com/pazman2000/final_radar](https://github.com/pazman2000/final_radar), para que cualquier persona pueda revisar el procesamiento y repetir los resultados. Allí se encuentran:

- El documento en Word y en Markdown.
- El módulo `bci_sat.py` y los notebooks 01, 02 y 03, ya ejecutados y con sus salidas.
- Los scripts para bajar solo el recorte de BCI de cada escena NISAR (`nisar_firmar_urls.py` y `nisar_recortar.py`) y la lista de las seis escenas usadas (`datos/nisar_granulos.txt`).
- Los datos intermedios: los compuestos de Sentinel-1 a 50 m por periodo y órbita, los recortes NISAR de BCI, las alturas por celda y la tabla por celda de 50 m.
- Las tablas de resultados (ajustes, bootstrap y diferencias pareadas) y todas las figuras.
- Un archivo `requirements.txt` con los paquetes de Python y un `README.md` con las instrucciones.

El DSM 2023 y el DEM lidar 2009 no se subieron porque pesan cerca de 390 MB, pero el notebook 01 los descarga directamente de Figshare. Para NISAR se necesita una cuenta gratuita de NASA Earthdata; el notebook 01 pide el usuario y la contraseña al momento de ejecutarlo y no se guardan en el repositorio.

Para reproducir el trabajo:

1. Clonar el repositorio: `git clone https://github.com/pazman2000/final_radar.git`.
2. Instalar los paquetes: `pip install -r requirements.txt`.
3. Ejecutar los notebooks en orden. El 01 descarga los datos, el 02 arma la rejilla y las variables por celda y el 03 hace los ajustes, el bootstrap y las figuras.

Si solo se quiere repetir el análisis estadístico se puede ir directo al notebook 03, porque la tabla por celda ya viene en `datos/`. El bootstrap usa una semilla fija, así que los intervalos deberían salir iguales a los del documento.

# Referencias

Attema, E. P. W., y Ulaby, F. T. (1978). Vegetation modeled as a water cloud. Radio Science, 13(2), 357–364. https://doi.org/10.1029/RS013i002p00357

Cloude, S. R., y Pottier, E. (1997). An entropy based classification scheme for land applications of polarimetric SAR. IEEE Transactions on Geoscience and Remote Sensing, 35(1), 68–78. https://doi.org/10.1109/36.551935

Imhoff, M. L. (1995). Radar backscatter and biomass saturation: ramifications for global biomass inventory. IEEE Transactions on Geoscience and Remote Sensing, 33(2), 511–518. https://doi.org/10.1109/TGRS.1995.8746034

Joshi, N., et al. (2017). Understanding 'saturation' of radar signals over forests. Scientific Reports, 7, 3505. https://doi.org/10.1038/s41598-017-03469-3

Le Toan, T., Beaudoin, A., Riom, J., y Guyon, D. (1992). Relating forest biomass to SAR data. IEEE Transactions on Geoscience and Remote Sensing, 30(2), 403–411. https://doi.org/10.1109/36.134089

Lee, J.-S., y Pottier, E. (2009). Polarimetric Radar Imaging: From Basics to Applications. CRC Press.

Lefsky, M. A., Cohen, W. B., Parker, G. G., y Harding, D. J. (2002). Lidar remote sensing for ecosystem studies. BioScience, 52(1), 19–30. https://doi.org/10.1641/0006-3568(2002)052[0019:LRSFES]2.0.CO;2

Mandal, D., et al. (2020). Dual polarimetric radar vegetation index for crop growth monitoring using Sentinel-1 SAR data. Remote Sensing of Environment, 247, 111954. https://doi.org/10.1016/j.rse.2020.111954

Mascaro, J., Detto, M., Asner, G. P., y Muller-Landau, H. C. (2011). Evaluating uncertainty in mapping forest carbon with airborne LiDAR. Remote Sensing of Environment, 115(12), 3770–3774. https://doi.org/10.1016/j.rse.2011.07.019

Mitchard, E. T. A., et al. (2009). Using satellite radar backscatter to predict above-ground woody biomass: A consistent relationship across four different African landscapes. Geophysical Research Letters, 36, L23401. https://doi.org/10.1029/2009GL040692

Muggeo, V. M. R. (2003). Estimating regression models with unknown break-points. Statistics in Medicine, 22(19), 3055–3071. https://doi.org/10.1002/sim.1545

Small, D. (2011). Flattening gamma: Radiometric terrain correction for SAR imagery. IEEE Transactions on Geoscience and Remote Sensing, 49(8), 3081–3093. https://doi.org/10.1109/TGRS.2011.2120616

Torres, R., et al. (2012). GMES Sentinel-1 mission. Remote Sensing of Environment, 120, 9–24. https://doi.org/10.1016/j.rse.2011.05.028

Woodhouse, I. H. (2006). Introduction to Microwave Remote Sensing. CRC Press.

Yu, Y., y Saatchi, S. (2016). Sensitivity of L-band SAR backscatter to aboveground biomass of global forests. Remote Sensing, 8(6), 522. https://doi.org/10.3390/rs8060522

Datos y documentación:

- ASF. NISAR Geocoded Polarimetric Covariance (GCOV). https://nisar-docs.asf.alaska.edu/gcov/
- NASA. NISAR Mission Overview. https://science.nasa.gov/mission/nisar/mission-overview/
- STRI. Barro Colorado, Physical Monitoring. https://striresearch.si.edu/physical-monitoring/barro-colorado/
- STRI. 2014 Meteorological and Hydrological Summary for Barro Colorado. https://biogeodb.stri.si.edu/physical_monitoring/pdf/BCI%20Met&Hyd%20Report%202014.pdf
- Smithsonian. Digital Surface Models, Whole Island 2018–2023 (BCI). https://smithsonian.figshare.com/articles/dataset/Digital_Surface_Models_Whole_Island_2018-2023/24021381/2
- Smithsonian Figshare, archivo dsms.zip (DSM_2023.tif y LidarDEM_BCI.tif). https://ndownloader.figshare.com/files/42138438
- NASA CMR, colección NISAR_L2_GCOV_BETA_V1 (C3622214170-ASF). https://cmr.earthdata.nasa.gov/search/concepts/C3622214170-ASF
- Microsoft Planetary Computer: sentinel-1-rtc. https://planetarycomputer.microsoft.com/
