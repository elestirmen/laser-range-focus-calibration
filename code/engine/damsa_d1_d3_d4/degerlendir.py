import os
"""ENU noktalarını referans DSM (Terra N+O, 1 m) ile karşılaştırma yardımcıları."""
import numpy as np, rasterio
from pyproj import Transformer
from scipy.ndimage import uniform_filter

W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # alanın çalışma klasörü
o = np.load(W + 'enu_origin.npy'); X0 = o[:3]
Renu = np.load(W + 'Renu.npy')
ecef2lla = Transformer.from_crs('EPSG:4978', 'EPSG:4979', always_xy=True)
utm = Transformer.from_crs('EPSG:4326', 'EPSG:32636', always_xy=True)
_r = rasterio.open(os.environ.get('LRF_REF_DSM', W + 'ref_dsm_NO_1m.tif'))  # referans SYM (nadir+eğik, 1 m)
DSM = _r.read(1).astype(float); DSM[DSM <= -9000] = np.nan
_m = np.isfinite(DSM); _D0 = np.where(_m, DSM, 0)
_mu = uniform_filter(_D0, 5) / np.maximum(uniform_filter(_m.astype(float), 5), 1e-9)
_mu2 = uniform_filter(_D0 ** 2, 5) / np.maximum(uniform_filter(_m.astype(float), 5), 1e-9)
ROUGH = np.sqrt(np.maximum(_mu2 - _mu ** 2, 0))   # 5x5 m pencerede std
T = _r.transform


def enu2utmh(P):
    Xe = P @ Renu + X0
    lon, lat, h = ecef2lla.transform(Xe[:, 0], Xe[:, 1], Xe[:, 2])
    E, N = utm.transform(lon, lat)
    return np.asarray(E), np.asarray(N), np.asarray(h)


def sample(E, N, A=None):
    A = DSM if A is None else A
    col = (E - T.c) / T.a - 0.5; row = (N - T.f) / T.e - 0.5
    c0 = np.floor(col).astype(int); r0 = np.floor(row).astype(int)
    ok = (c0 >= 0) & (r0 >= 0) & (c0 < A.shape[1] - 1) & (r0 < A.shape[0] - 1)
    out = np.full(len(E), np.nan)
    c0, r0, dc, dr = c0[ok], r0[ok], col[ok] - c0[ok], row[ok] - r0[ok]
    out[ok] = (A[r0, c0] * (1 - dc) * (1 - dr) + A[r0, c0 + 1] * dc * (1 - dr) +
               A[r0 + 1, c0] * (1 - dc) * dr + A[r0 + 1, c0 + 1] * dc * dr)
    return out


def dz_points(P):
    E, N, h = enu2utmh(P)
    ref = sample(E, N); rough = sample(E, N, ROUGH)
    return E, N, h - ref, rough


def stats(d):
    d = d[np.isfinite(d)]
    med = np.median(d)
    return dict(n=int(len(d)), ort=round(float(d.mean()), 3), medyan=round(float(med), 3),
                std=round(float(d.std()), 3), NMAD=round(float(1.4826 * np.median(np.abs(d - med))), 3))
