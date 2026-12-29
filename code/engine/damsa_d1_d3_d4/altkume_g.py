"""Damsa gunleri: ucus ve odak konumu secimiyle alt blok.
Kullanim: python altkume_g.py <gun_klasoru> <hedef_klasor> 002 003 004:17-19 ...
  '004:17-19' = 004 ucusunun LensPosition 17-19 arasi kareleri."""
import numpy as np, pandas as pd, sys, os
W = sys.argv[1].rstrip('/') + '/'; H = sys.argv[2].rstrip('/') + '/'; os.makedirs(H, exist_ok=True)
M = pd.read_csv(W + 'meta.csv'); R0 = np.load(W + 'R0_iyilestirilmis.npy'); X0 = np.load(W + 'X0.npy')
ob = np.load(W + 'obs.npz'); cam, pt, u, v = ob['cam'], ob['pt'], ob['u'], ob['v']
uc = M.ucus.str[17:20].values; lp = pd.to_numeric(M.LensPosition, errors='coerce').values
keep_cam = np.zeros(len(M), bool)
for s in sys.argv[3:]:
    if ':' in s:
        f, r = s.split(':'); a, b = map(float, r.split('-')); keep_cam |= (uc == f) & (lp >= a) & (lp <= b)
    else:
        keep_cam |= uc == s
newc = -np.ones(len(M), int); newc[keep_cam] = np.arange(keep_cam.sum())
m = keep_cam[cam]
cam2 = newc[cam[m]]; pt2 = pt[m]; u2 = u[m]; v2 = v[m]
cnt = np.bincount(pt2, minlength=len(X0)); okp = cnt[pt2] >= 2
cam2, pt2, u2, v2 = cam2[okp], pt2[okp], u2[okp], v2[okp]
pids, new = np.unique(pt2, return_inverse=True)
np.savez(H + 'obs.npz', cam=cam2.astype(np.int32), pt=new.astype(np.int32), u=u2, v=v2)
np.save(H + 'X0.npy', X0[pids]); np.save(H + 'R0_iyilestirilmis.npy', R0[keep_cam])
for f in ('enu_origin.npy', 'Renu.npy'): np.save(H + f, np.load(W + f))
M[keep_cam].reset_index(drop=True).to_csv(H + 'meta.csv', index=False)
nc = np.bincount(cam2, minlength=keep_cam.sum())
print(sys.argv[3:], 'kare', keep_cam.sum(), 'nokta', len(pids), 'gozlem', len(cam2), 'kare basina medyan', int(np.median(nc)), 'en az', nc.min(),
      'LensPosition', dict(pd.Series(lp[keep_cam]).value_counts().sort_index()))
