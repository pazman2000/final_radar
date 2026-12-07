"""Paso 2 (sin credenciales): lee por rangos HTTP solo la ventana de BCI de cada GCOV
y la guarda en datos/nisar/<granulo>.h5 con la misma estructura interna que el producto original,
para que nisar_leer_gcov() del notebook 02 funcione igual que con el archivo completo.
"""
import json
import numpy as np, h5py, fsspec
import bci_sat as bs

urls = json.load(open("datos/nisar_urls_firmadas.json"))
xmin, ymin, xmax, ymax = bs.REJILLA_BOUNDS
for g, u in urls.items():
    with fsspec.open(u, "rb", block_size=4 * 2**20, cache_type="blockcache") as fh, h5py.File(fh, "r") as f:
        base = "/science/LSAR/GCOV/grids/frequencyA"
        gr = f[base]
        x = gr["xCoordinates"][()]; y = gr["yCoordinates"][()]
        epsg = int(gr["projection"].attrs.get("epsg_code", gr["projection"][()]))
        print(g[:60], "EPSG", epsg, "forma", gr["HHHH"].shape if "HHHH" in gr else None,
              "capas", [k for k in gr.keys()])
        if epsg != bs.EPSG_UTM:
            from pyproj import Transformer
            t = Transformer.from_crs(bs.EPSG_UTM, epsg, always_xy=True)
            xs, ys = t.transform([xmin, xmax, xmin, xmax], [ymin, ymin, ymax, ymax])
            bx = (min(xs), min(ys), max(xs), max(ys))
        else:
            bx = (xmin, ymin, xmax, ymax)
        ix = np.where((x >= bx[0] - 500) & (x <= bx[2] + 500))[0]
        iy = np.where((y >= bx[1] - 500) & (y <= bx[3] + 500))[0]
        if len(ix) == 0 or len(iy) == 0:
            print("  sin traslape con BCI"); continue
        sx, sy = slice(ix.min(), ix.max() + 1), slice(iy.min(), iy.max() + 1)
        with h5py.File(f"datos/nisar/{g}.h5", "w") as out:
            o = out.require_group(base)
            o["xCoordinates"] = x[sx]; o["yCoordinates"] = y[sy]
            p = o.create_dataset("projection", data=gr["projection"][()])
            for k, v in gr["projection"].attrs.items():
                p.attrs[k] = v
            for k in ["HHHH", "HVHV", "HHHV", "numberOfLooks", "mask", "rtcGammaToSigmaFactor"]:
                if k in gr and gr[k].ndim == 2:
                    o.create_dataset(k, data=gr[k][sy, sx], compression="gzip")
            # metadatos útiles para el informe
            for ruta in ["/science/LSAR/identification/zeroDopplerStartTime",
                         "/science/LSAR/identification/orbitPassDirection",
                         "/science/LSAR/identification/trackNumber"]:
                if ruta in f:
                    out[ruta] = f[ruta][()]
        print("  guardado", len(iy), "x", len(ix), "píxeles")
