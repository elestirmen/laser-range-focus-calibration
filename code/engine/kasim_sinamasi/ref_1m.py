"""Kasım sınaması: Terra nadir+eğik SYM'sini 1 m'ye ortalar (damsa_d1_d3_d4/ref_1m_gun.py ile aynı yöntem: 40 şerit,
alan ortalaması). Çıktı: <çalışma klasörü>/ref_dsm_NO_1m.tif
Kullanım: python ref_1m.py <gorev>
"""
import rasterio, numpy as np, sys, os, time
from rasterio.windows import from_bounds
from rasterio.enums import Resampling
from rasterio.transform import from_origin
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import GOREV, UCUSLAR, is_klasoru

g = sys.argv[1]; W = is_klasoru(g); os.makedirs(W, exist_ok=True)
SRC = os.path.join(UCUSLAR, GOREV[g]['terra'], 'map', 'dsm.tif')
r = rasterio.open(SRC); b = r.bounds
left, top = np.ceil(b.left), np.floor(b.top); Wd = int(np.floor(b.right) - left); H = int(top - np.ceil(b.bottom))
NS = 40; rows = np.linspace(0, H, NS + 1).astype(int)
A = np.full((H, Wd), -9999, np.float32); t0 = time.time()
for k in range(NS):
    y1, y0 = top - rows[k], top - rows[k + 1]
    a = r.read(1, window=from_bounds(left, y0, left + Wd, y1, r.transform), out_shape=(rows[k + 1] - rows[k], Wd), resampling=Resampling.average, masked=True)
    a = a.astype(np.float32).filled(-9999); a[a < -9000] = -9999
    A[rows[k]:rows[k + 1]] = a
prof = dict(driver='GTiff', width=Wd, height=H, count=1, dtype='float32', crs=r.crs, transform=from_origin(left, top, 1, 1), nodata=-9999, compress='deflate', tiled=True)
with rasterio.open(W + 'ref_dsm_NO_1m.tif', 'w', **prof) as d: d.write(A, 1)
print('BITTI', g, 'kaynak', SRC, 'piksel', r.res, '->', Wd, 'x', H, 'gecerli', (A > -9000).mean().round(3), round(time.time() - t0), 's')
