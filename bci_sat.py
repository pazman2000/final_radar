"""Funciones del trabajo final: saturación de la retrodispersión L y C vs altura del dosel en BCI.

Todo lo que se repite entre notebooks está aquí para no copiar y pegar código.
"""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

# ----------------------------------------------------------------------------
# Área de estudio
# ----------------------------------------------------------------------------
# Recuadro aproximado de la isla de Barro Colorado (lon/lat, WGS84)
BBOX_BCI = (-79.880, 9.130, -79.815, 9.185)   # lon/lat; cubre toda la rejilla UTM con margen
EPSG_UTM = 32617  # UTM 17N


# ----------------------------------------------------------------------------
# Conversiones
# ----------------------------------------------------------------------------
def db(x):
    """Potencia lineal -> dB."""
    return 10 * np.log10(x)


def lin(x_db):
    """dB -> potencia lineal."""
    return 10 ** (x_db / 10)


# ----------------------------------------------------------------------------
# Agregación a la rejilla
# ----------------------------------------------------------------------------
def agregar_chm(chm, factor):
    """Agrega un CHM (xarray 1 m) a celdas de `factor` m con métricas de altura."""
    c = chm.coarsen(x=factor, y=factor, boundary="trim")
    out = c.mean().to_dataset(name="h_media")
    out["h_p95"] = c.reduce(lambda a, axis: np.nanpercentile(a, 95, axis=axis))
    out["h_max"] = c.max()
    out["cobertura"] = (chm > 5).coarsen(x=factor, y=factor, boundary="trim").mean()
    out["frac_valida"] = chm.notnull().coarsen(x=factor, y=factor, boundary="trim").mean()
    return out


def agregar_sar(sar_lin, factor):
    """Promedio en potencia LINEAL (multilook) y luego paso a dB. Nunca promediar en dB."""
    return db(sar_lin.coarsen(x=factor, y=factor, boundary="trim").mean())


def descriptores_dualpol(c11, c22, c12=None):
    """Descriptores dual-pol a partir de la covarianza 2x2 promediada en la celda.

    c11 = <|HH|^2>, c22 = <|HV|^2>, c12 = <HH HV*> (complejo, opcional).
    Devuelve razón cruzada/copolar, RVI dual-pol y, si hay c12, entropía H,
    alfa medio (grados), grado de polarización m y DpRVI.
    Ojo: con 2 autovalores esto es una ADAPTACIÓN de Cloude-Pottier, no la original.
    """
    out = {"razon": c22 / c11, "rvi": 4 * c22 / (c11 + c22)}
    if c12 is None:
        return out
    c12 = np.asarray(c12, dtype=complex)
    traza = c11 + c22
    det = c11 * c22 - np.abs(c12) ** 2
    disc = np.sqrt(np.maximum(traza ** 2 / 4 - det, 0))
    l1, l2 = traza / 2 + disc, np.maximum(traza / 2 - disc, 0)
    p1, p2 = l1 / (l1 + l2), l2 / (l1 + l2)
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -(np.where(p1 > 0, p1 * np.log2(p1), 0) + np.where(p2 > 0, p2 * np.log2(p2), 0))
        # alfa de cada autovector: ángulo de la componente HH del autovector
        a1 = np.arccos(np.clip(np.abs(c12) / np.sqrt(np.abs(c12) ** 2 + (l1 - c11) ** 2), 0, 1))
        a2 = np.pi / 2 - a1
    alfa = np.degrees(p1 * a1 + p2 * a2)
    m = np.sqrt(np.maximum(1 - 4 * det / traza ** 2, 0))
    beta = np.maximum(c11, c22) / traza
    out.update({"entropia": H, "alfa": alfa, "m": m, "dprvi": 1 - m * beta})
    return out


# ----------------------------------------------------------------------------
# Modelos de saturación
# ----------------------------------------------------------------------------
def modelo_exp(H, a, b, c):
    """y = a + b (1 - exp(-H/c))"""
    return a + b * (1 - np.exp(-H / c))


def modelo_seg(H, y0, m, Hb):
    """Lineal con meseta: y = y0 + m * min(H, Hb)"""
    return y0 + m * np.minimum(H, Hb)


def ajustar(H, y):
    """Ajusta los dos modelos y calcula H95, Hb y H_ruido. Devuelve un dict."""
    H, y = np.asarray(H, float), np.asarray(y, float)
    ok = np.isfinite(H) & np.isfinite(y)
    H, y = H[ok], y[ok]
    res = {"n": len(H)}
    try:
        p0 = [np.percentile(y, 5), np.ptp(np.percentile(y, [5, 95])), 10]
        (a, b, c), _ = curve_fit(modelo_exp, H, y, p0=p0, maxfev=20000,
                                 bounds=([-60, 0, 0.5], [20, 30, 200]))
        sd = np.std(y - modelo_exp(H, a, b, c))
        res.update(a=a, b=b, c=c, H95=c * np.log(20), sd_res=sd,
                   # altura donde lo que le falta subir a la curva < ruido de una celda
                   H_ruido=c * np.log(b / sd) if b > sd else 0.0)
    except Exception:
        res.update(a=np.nan, b=np.nan, c=np.nan, H95=np.nan, sd_res=np.nan, H_ruido=np.nan)
    try:
        p0 = [y.min(), 0.2, np.median(H)]
        (y0, m, Hb), _ = curve_fit(modelo_seg, H, y, p0=p0, maxfev=20000,
                                   bounds=([-60, 0, 1], [20, 5, H.max()]))
        res.update(y0=y0, m=m, Hb=Hb)
    except Exception:
        res.update(y0=np.nan, m=np.nan, Hb=np.nan)
    res["Hmax_obs"] = H.max() if len(H) else np.nan
    # La curva solo se puede interpretar si: H95 queda dentro de lo observado, c no está pegado
    # al límite inferior del ajuste y hay al menos 30 celdas por debajo de H95 (parte de subida).
    ok_h95 = np.isfinite(res["H95"]) and res["H95"] <= res["Hmax_obs"]
    ok_c = np.isfinite(res["c"]) and res["c"] > 0.6
    n_bajo = int(np.sum(H < res["H95"])) if np.isfinite(res["H95"]) else 0
    res["n_bajo_H95"] = n_bajo
    res["interpretable"] = bool(ok_h95 and ok_c and n_bajo >= 30)
    # Prueba que no depende del modelo: pendiente lineal (dB/m) y rho de Spearman en H >= h_alto
    res.update(pendiente_rango(H, y))
    return res


H_ALTO = 20.0  # m: inicio del "rango alto" donde se prueba si todavía hay respuesta


def pendiente_rango(H, y, h_alto=H_ALTO):
    """Pendiente MCO (dB/m) y rho de Spearman de y contra H solo para H >= h_alto."""
    from scipy.stats import spearmanr
    m = H >= h_alto
    if m.sum() < 30:
        return {"pend_alto": np.nan, "rho_alto": np.nan, "n_alto": int(m.sum())}
    pend = np.polyfit(H[m], y[m], 1)[0]
    rho = spearmanr(H[m], y[m]).statistic
    return {"pend_alto": pend, "rho_alto": rho, "n_alto": int(m.sum())}


# ----------------------------------------------------------------------------
# Bootstrap por bloques espaciales
# ----------------------------------------------------------------------------
def bootstrap_bloques(df, variables, col_h="h_p95", tam_bloque=300, n_rep=200, semilla=0):
    """Remuestrea bloques de `tam_bloque` m y reajusta todas las variables en cada réplica.

    df necesita columnas x, y (UTM, m), col_h y las variables SAR en dB.
    Devuelve un DataFrame largo: replica, variable, H95, Hb, H_ruido.
    """
    rng = np.random.default_rng(semilla)
    bloque = (np.floor(df.x / tam_bloque).astype(int).astype(str) + "_" +
              np.floor(df.y / tam_bloque).astype(int).astype(str))
    grupos = {k: v.index.values for k, v in df.groupby(bloque)}
    claves = list(grupos)
    filas = []
    for r in range(n_rep):
        elegidos = rng.choice(claves, size=len(claves), replace=True)
        idx = np.concatenate([grupos[k] for k in elegidos])
        sub = df.loc[idx]
        for v in variables:
            f = ajustar(sub[col_h], sub[v])
            filas.append({"replica": r, "variable": v, "H95": f["H95"], "Hb": f["Hb"],
                          "H_ruido": f["H_ruido"], "pend_alto": f["pend_alto"], "rho_alto": f["rho_alto"]})
    return pd.DataFrame(filas)


def intervalo(x, nivel=95):
    x = np.asarray(x)[np.isfinite(x)]
    a = (100 - nivel) / 2
    return np.percentile(x, a), np.percentile(x, 100 - a)


def diferencia_pareada(boot, v1, v2, criterio="H95"):
    """Diferencia v1 - v2 dentro de la MISMA réplica. Devuelve media e IC 95 %."""
    t = boot.pivot(index="replica", columns="variable", values=criterio)
    d = (t[v1] - t[v2]).dropna()
    lo, hi = intervalo(d)
    return {"comparacion": f"{v1} - {v2}", "criterio": criterio, "media": d.mean(),
            "ic_inf": lo, "ic_sup": hi, "excluye_cero": bool(lo > 0 or hi < 0)}


# ============================================================================
# DATOS REALES
# ============================================================================
from pathlib import Path

# Rejilla de 50 m alineada con el DSM 2023 del Smithsonian (UTM 17N)
REJILLA_BOUNDS = (624000.0, 1009700.0, 629850.0, 1014950.0)  # xmin, ymin, xmax, ymax


def rejilla_objetivo(celda=50, bounds=REJILLA_BOUNDS):
    """Devuelve un DataArray vacío con la rejilla de `celda` m (para reproject_match)."""
    import xarray as xr
    import rioxarray  # noqa: F401
    xmin, ymin, xmax, ymax = bounds
    x = np.arange(xmin + celda / 2, xmax, celda)
    y = np.arange(ymax - celda / 2, ymin, -celda)
    da = xr.DataArray(np.zeros((len(y), len(x)), dtype="float32"), coords={"y": y, "x": x}, dims=("y", "x"))
    return da.rio.write_crs(EPSG_UTM).rio.write_transform(
        __import__("affine").Affine(celda, 0, xmin, 0, -celda, ymax))


def calcular_chm(ruta_dsm, ruta_dtm, margen_agua=1.5):
    """CHM = DSM fotogramétrico 2023 - DTM lidar 2009, con máscara de agua y de valores raros.

    El agua se detecta en el DTM: el lago aparece como una superficie plana en el valor mínimo.
    """
    import rioxarray
    dsm = rioxarray.open_rasterio(ruta_dsm, masked=True).squeeze(drop=True)
    dtm = rioxarray.open_rasterio(ruta_dtm, masked=True).squeeze(drop=True).rio.reproject_match(dsm)
    nivel_lago = float(dtm.min())
    chm = dsm - dtm
    agua = dtm <= nivel_lago + margen_agua
    chm = chm.where(~agua)
    chm = chm.where((chm > -3) & (chm < 65))       # quitar errores de la fotogrametría
    chm = chm.clip(min=0)
    return chm, dtm, agua


def pendiente_grados(dtm):
    """Pendiente en grados a partir de un DTM (xarray en metros)."""
    res = abs(float(dtm.x[1] - dtm.x[0]))
    gy, gx = np.gradient(dtm.values, res)
    return dtm.copy(data=np.degrees(np.arctan(np.hypot(gx, gy))))


def s1_compuesto(fechas, orbita, bbox=BBOX_BCI, resolucion=10):
    """Compuesto temporal de Sentinel-1 RTC (media en potencia lineal) para una órbita.

    Devuelve (Dataset con vv y vh en lineal, lista de fechas usadas).
    """
    import pystac_client, planetary_computer
    cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",
                                    modifier=planetary_computer.sign_inplace)
    items = [i for i in cat.search(collections=["sentinel-1-rtc"], bbox=bbox, datetime=fechas).item_collection()
             if i.properties["sat:orbit_state"] == orbita and {"vv", "vh"} <= set(i.assets)]
    if not items:
        return None, []
    # Leo cada escena por separado (ventana del AOI) para no depender de los metadatos de odc-stac
    import rioxarray, xarray as xr
    from pyproj import Transformer
    t = Transformer.from_crs(4326, EPSG_UTM, always_xy=True)
    xmin, ymin = t.transform(bbox[0], bbox[1]); xmax, ymax = t.transform(bbox[2], bbox[3])
    suma, n, fechas_usadas = None, None, []
    for it in sorted(items, key=lambda i: i.datetime):
        capas = []
        for b in ["vv", "vh"]:
            da = rioxarray.open_rasterio(it.assets[b].href, masked=True).squeeze(drop=True)
            if da.rio.crs.to_epsg() != EPSG_UTM:
                da = da.rio.reproject(EPSG_UTM)
            da = da.rio.clip_box(xmin - 200, ymin - 200, xmax + 200, ymax + 200)
            capas.append(da.where(da > 0).rename(b))
        ds = xr.merge(capas)
        if suma is None:
            ref = ds
            suma = ds.fillna(0); n = ds.notnull().astype(int)
        else:
            ds = ds.rio.reproject_match(ref)
            suma = suma + ds.fillna(0); n = n + ds.notnull().astype(int)
        fechas_usadas.append(str(it.datetime.date()))
    media = (suma / n.where(n > 0)).rio.write_crs(EPSG_UTM)   # media en potencia lineal
    return media, fechas_usadas


def a_rejilla_lineal(da_lin, objetivo):
    """Lleva una imagen en potencia LINEAL a la rejilla objetivo promediando (multilook) y pasa a dB."""
    from rasterio.enums import Resampling
    da_lin = da_lin.rio.write_nodata(np.nan, encoded=False)
    return db(da_lin.rio.reproject_match(objetivo, resampling=Resampling.average))


def nisar_leer_gcov(ruta_h5, bounds=REJILLA_BOUNDS, frecuencia="A"):
    """Lee HHHH, HVHV (y HHHV si existe), numberOfLooks y mask de un GCOV de NISAR y recorta al AOI.

    Devuelve un xarray.Dataset en potencia lineal con CRS asignado.
    """
    import h5py, xarray as xr, rioxarray  # noqa: F401
    with h5py.File(ruta_h5, "r") as f:
        g = f[f"/science/LSAR/GCOV/grids/frequency{frecuencia}"]
        x = g["xCoordinates"][()]
        y = g["yCoordinates"][()]
        proj = g["projection"]
        epsg = int(proj.attrs.get("epsg_code", proj[()]))
        # el AOI está en UTM 17N; si el granulo viene en otra zona se reproyecta después
        if epsg == EPSG_UTM:
            xmin, ymin, xmax, ymax = bounds
            ix = np.where((x >= xmin - 500) & (x <= xmax + 500))[0]
            iy = np.where((y >= ymin - 500) & (y <= ymax + 500))[0]
        else:
            ix, iy = np.arange(len(x)), np.arange(len(y))
        sx, sy = slice(ix.min(), ix.max() + 1), slice(iy.min(), iy.max() + 1)
        capas = {}
        for k in ["HHHH", "HVHV", "HHHV", "numberOfLooks", "mask"]:
            if k in g:
                capas[k] = (("y", "x"), g[k][sy, sx])
        ds = xr.Dataset(capas, coords={"x": x[sx], "y": y[sy]})
    ds = ds.rio.write_crs(epsg)
    if epsg != EPSG_UTM:
        ds = ds.rio.reproject(EPSG_UTM)
    for k in ["HHHH", "HVHV"]:
        ds[k] = ds[k].where(ds[k] > 0)
    return ds
