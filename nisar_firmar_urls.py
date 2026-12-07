"""Paso 1 (con credenciales): sigue la cadena ASF -> Earthdata Login -> ASF y guarda la URL firmada final.
Uso: python nisar_firmar_urls.py  (lee datos/nisar_granulos.txt, escribe datos/nisar_urls_firmadas.json)
"""
import json, sys
from urllib.parse import urlparse
import requests

COLE = "NISAR_L2_GCOV_BETA_V1"
HOSTS_AUTH = {"nisar.asf.earthdatacloud.nasa.gov", "urs.earthdata.nasa.gov"}

gran = [g.strip() for g in open("datos/nisar_granulos.txt") if g.strip()]
s = requests.Session()
salida = {}
for g in gran:
    url = f"https://nisar.asf.earthdatacloud.nasa.gov/NISAR/{COLE}/{g}/{g}.h5"
    for _ in range(10):
        r = s.get(url, allow_redirects=False, stream=True)
        r.close()
        loc = r.headers.get("location")
        if r.status_code in (301, 302, 303, 307) and loc:
            if loc.startswith("/"):
                loc = f"https://{urlparse(url).netloc}{loc}"
            if urlparse(loc).netloc not in HOSTS_AUTH:
                salida[g] = loc
                break
            url = loc
        else:
            print(g, "estado", r.status_code, r.text[:200] if r.status_code != 200 else "", file=sys.stderr)
            break
    print(g, "OK" if g in salida else "FALLÓ")
json.dump(salida, open("datos/nisar_urls_firmadas.json", "w"), indent=1)
