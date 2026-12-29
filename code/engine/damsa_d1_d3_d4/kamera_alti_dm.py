"""Damsa kamera alti kontrolu: (h_PPP - referans SYM) - LRF, dengelemeden bagimsiz."""
import numpy as np, pandas as pd, json, sys, os
W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # alanın çalışma klasörü
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]; import degerlendir as D
from pyproj import Transformer
M = pd.read_csv(W + 'meta.csv')
tr = Transformer.from_crs('EPSG:4326', 'EPSG:32636', always_xy=True)
rE, rN = tr.transform(M.GpsLongitude.values, M.GpsLatitude.values)
tE, tN = tr.transform(M.LRFTargetLon.values, M.LRFTargetLat.values)
ofs = np.hypot(tE - rE, tN - rN)
E, N = M.E.values + (tE - rE), M.N.values + (tN - rN)       # hedef, PPP'ye kaydirilmis
ref = D.sample(E, N); ro = D.sample(E, N, D.ROUGH)
rt = np.sqrt((M.E - E) ** 2 + (M.N - N) ** 2 + (M.h - ref) ** 2).values
r = M.LRFTargetDistance.values; fark = rt - r
ok = (M.LRFStatus == 'Normal').values & np.isfinite(ref) & (ro < 0.3) & (ofs < 10)
u = M.ucus.str[17:20].values
out = {}
for k in sorted(set(u)) + ['tum']:
    s = ok & ((u == k) if k != 'tum' else True)
    f = fark[s]; out[k] = dict(n=int(s.sum()), lrf_medyan_m=round(float(np.median(r[s])), 1), fark_medyan_m=round(float(np.median(f)), 3),
                             fark_nmad_m=round(float(1.4826 * np.median(np.abs(f - np.median(f)))), 3), beta_pct_alfa0=round(float(-100 * np.median(f) / np.median(r[s])), 3))
    print(k, out[k])
# kaba yontem (bildirideki gibi): kamera altinda SYM, puruzluluk filtresi yok
ref2 = D.sample(M.E.values, M.N.values); f2 = (M.h.values - ref2) - r; s2 = (M.LRFStatus == 'Normal').values & np.isfinite(ref2)
out['kaba_kamera_alti'] = dict(n=int(s2.sum()), fark_medyan_m=round(float(np.median(f2[s2])), 3))
print('kaba', out['kaba_kamera_alti'])
json.dump(out, open(W + 'kamera_alti.json', 'w'), indent=1)
