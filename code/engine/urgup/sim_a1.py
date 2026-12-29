"""A1: Monte Carlo benzetimi. Gerçek: NL çözümünün kamera/nokta geometrisi.
Kullanım: python sim_a1.py <kosul> <tekrar_sayisi>
kosul:
  dogru   : gerçek lens = polinom model (model doğru), yalnız gürültü
  rasyonel: gerçek lens = DJI K6 rasyonel model, dengeleme polinom modelle (model hatası)
  rasyonel_lrfbias: rasyonel + LRF +0.30 m sistematik hata (dengelemede bilinmiyor)
"""
import numpy as np, pandas as pd, sys, json, time
import os
KOD = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [KOD, os.path.dirname(KOD)]  # ba.py bir üst klasörde
from ba import BA, project

kosul, nrep = sys.argv[1], int(sys.argv[2])
W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # Ürgüp çalışma klasörü (sonuc_NL.npz gerekir)
M = pd.read_csv(W + 'meta.csv')
T = np.load(W + 'sonuc_NL.npz')
Rt, Ct, Xt = T['R'], T['C'], T['X']
ob = np.load(W + 'obs.npz'); act = T['wobs'] > 0
cam_all, pt_all = ob['cam'][act], ob['pt'][act]
rng0 = np.random.default_rng(0)
f_p = 3708.388788970031 / 2; cx_p = (2640 + 15.215511565928 - 0.5) / 2; cy_p = (1978 - 35.080416378034 - 0.5) / 2
intr_poly = np.array([f_p, cx_p, cy_p, -0.108028666868, -0.002843353971, -0.013022509189, -0.000081876674, -0.000283695116])
k6 = [3699.733283802283, 15.952344201703, -34.674209777632, -6.266476535272, 15.974114457590, -0.000067355851,
      -0.000304471748, -5.034737005456, -6.183848559490, 15.487481935304, -3.827782454923]

def project_rational(Xc):
    f = k6[0] / 2; cx = (2640 + k6[1] - 0.5) / 2; cy = (1978 + k6[2] - 0.5) / 2
    k1, k2, p1, p2, k3, k4, k5, k6_ = k6[3], k6[4], k6[5], k6[6], k6[7], k6[8], k6[9], k6[10]
    x = Xc[:, 0] / Xc[:, 2]; y = Xc[:, 1] / Xc[:, 2]; r2 = x * x + y * y
    rad = (1 + k1 * r2 + k2 * r2 ** 2 + k3 * r2 ** 3) / (1 + k4 * r2 + k5 * r2 ** 2 + k6_ * r2 ** 3)
    xd = x * rad + 2 * p1 * x * y + p2 * (r2 + 2 * x * x); yd = y * rad + p1 * (r2 + 2 * y * y) + 2 * p2 * x * y
    return f * xd + cx, f * yd + cy

# nokta alt kümesi: 25k rastgele + LRF merkez noktaları
nobs = np.bincount(pt_all, minlength=len(Xt))
cand = np.where(nobs >= 3)[0]
lrf_cams = np.array(json.load(open(W + 'lrf_kareler.json'))['lrf_kareler'])
Xc_all = np.einsum('nij,nj->ni', Rt[cam_all], Xt[pt_all] - Ct[cam_all])
uu, vv, _ = project(intr_poly, Xc_all)
near = (np.hypot(uu - cx_p, vv - cy_p) < 60) & np.isin(cam_all, lrf_cams)
cen_pts = np.unique(pt_all[near])
sub = np.union1d(rng0.choice(cand, 25000, replace=False), np.intersect1d(cen_pts, cand))
keep = np.isin(pt_all, sub)
cam, ptg = cam_all[keep], pt_all[keep]
pid, pt = np.unique(ptg, return_inverse=True)
X_true = Xt[pid]
Xc = np.einsum('nij,nj->ni', Rt[cam], X_true[pt] - Ct[cam])
if kosul == 'dogru':
    u0, v0, _ = project(intr_poly, Xc)
else:
    u0, v0 = project_rational(Xc)
# LRF gözlemleri (merkez noktalarının gerçek derinlikleri; gürültü her tekrarda)
nl = near[keep]
Lc, Lp = cam[nl], pt[nl]
dtrue = Xc[nl, 2]
df = pd.DataFrame(dict(c=Lc, p=Lp, d=dtrue))
g = df.groupby('c').d.agg(['count', 'std']); good = g[(g['count'] >= 3) & (g['std'] < 0.75)].index
df = df[df.c.isin(good)]
r_true = df.groupby('c').d.mean()            # LRF: ışın boyunca yüzeyin derinliği ~ merkez noktalarının ortalaması
K = df.groupby('c').size()
print(kosul, 'nokta', len(pid), 'gözlem', len(cam), 'LRF kare', len(good), flush=True)
sg = np.tile([0.05, 0.05, 0.10], (len(Ct), 1))
sonuc = []
for rep in range(nrep):
    rng = np.random.default_rng(100 + rep)
    u = u0 + rng.normal(0, 0.5, len(u0)); v = v0 + rng.normal(0, 0.5, len(v0))
    Cg = Ct + rng.normal(0, 1, Ct.shape) * sg
    rmeas = r_true + rng.normal(0, 0.15, len(r_true)) + (0.30 if kosul == 'rasyonel_lrfbias' else 0.0)
    X0 = X_true + rng.normal(0, 0.3, X_true.shape)
    for var in ['N', 'NL']:
        lrf = None
        if var == 'NL':
            lrf = dict(cam=df.c.values, pt=df.p.values, r=rmeas.loc[df.c].values, sig=0.15 * np.sqrt(K.loc[df.c].values))
        t = time.time()
        ba = BA(Rt, Cg.copy(), X0, intr_poly, cam, pt, u, v, Cg, sg, sig_px=0.5, lrf=lrf)
        ba.run(iters=25, verbose=False)
        dz = ba.X[:, 2] - X_true[:, 2]
        dep = Xc.mean() if False else None
        # derinliğe bağlılık: nokta derinliği ~ ortalama kamera yüksekliği - nokta yüksekliği
        H = np.bincount(pt, weights=Ct[cam, 2], minlength=len(pid)) / np.bincount(pt, minlength=len(pid)) - X_true[:, 2]
        k = np.polyfit(H, dz, 1)
        sonuc.append(dict(kosul=kosul, tekrar=rep, varyant=var, f_hata_px=float(ba.intr[0] - (k6[0] / 2 if kosul != 'dogru' else f_p)),
                          dz_medyan=float(np.median(dz)), dz_rmse=float(np.sqrt(np.mean(dz ** 2))),
                          egim_cm_per_m=float(k[0] * 100), sure=round(time.time() - t)))
        print(sonuc[-1], flush=True)
json.dump(sonuc, open(W + f'sim_{kosul}.json', 'w'), indent=1)
