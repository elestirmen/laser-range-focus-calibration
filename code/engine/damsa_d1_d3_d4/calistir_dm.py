"""A2: yalnız nadir blok, LRF'siz ve LRF'li dengeleme. Kullanım: python calistir_a2.py <senaryo>
senaryolar: N (LRF yok), NL (LRF, a=b=0 sabit), NLa (LRF, a serbest), NLab (LRF, a ve b serbest; b ile odak ayrışmaz, yalnız tanı için)
"""
import numpy as np, pandas as pd, sys, time, json, os
from pyproj import Transformer
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]
from ba import BA
import degerlendir as D

sen = sys.argv[1]
opt = dict(a.split('=') for a in sys.argv[2:])
sigL = float(opt.get('sig', 0.15)); nsub = int(opt.get('nsub', 0)); afix = float(opt.get('a', 0.0)); bfix = float(opt.get('b', 0.0)); etiket = opt.get('etiket', sen); seed = int(opt.get('seed', 1))
W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # alanın çalışma klasörü
M = pd.read_csv(W + 'meta.csv')
ob = np.load(W + 'obs.npz'); cam, pt, u, v = ob['cam'], ob['pt'], ob['u'], ob['v']
R0 = np.load(W + 'R0_iyilestirilmis.npy'); C0 = M[['cx', 'cy', 'cz']].values; X0 = np.load(W + 'X0.npy')
f0 = 3708.388788970031 / 2; cx0 = (2640 + 15.215511565928 - 0.5) / 2; cy0 = (1978 - 35.080416378034 - 0.5) / 2
intr0 = [f0, cx0, cy0, -0.108028666868, -0.002843353971, -0.013022509189, -0.000081876674, -0.000283695116]
sg = np.tile([0.05, 0.05, 0.10], (len(M), 1))

lrf = None
if sen.startswith('NL'):
    # geçerli LRF: Normal, DJI hedef ofseti < 10 m (bayat okuma filtresi)
    tr = Transformer.from_crs('EPSG:4326', 'EPSG:32636', always_xy=True)
    e1, n1 = tr.transform(M.GpsLongitude.values, M.GpsLatitude.values)
    e2, n2 = tr.transform(M.LRFTargetLon.values, M.LRFTargetLat.values)
    ofs = np.hypot(e2 - e1, n2 - n1)
    ok = (M.LRFStatus == 'Normal').values & (ofs < 10) & np.isfinite(M.LRFTargetDistance.values)
    rho = 60.0
    dpx = np.hypot(u - cx0, v - cy0)
    near = (dpx < rho) & ok[cam]
    Lc, Lp = cam[near], pt[near]
    # başlangıç derinlikleri ve pürüzlülük filtresi (kendi başlangıç çözümümüzden; referans kullanılmaz)
    dep = np.einsum('nj,nj->n', R0[Lc, 2, :], X0[Lp] - C0[Lc])
    df = pd.DataFrame(dict(c=Lc, p=Lp, d=dep))
    g = df.groupby('c').d.agg(['count', 'std'])
    good = g[(g['count'] >= 3) & (g['std'] < 0.75)].index
    if nsub:
        good = np.random.default_rng(seed).choice(np.array(good), nsub, replace=False)
    df = df[df.c.isin(good)]
    K = df.groupby('c').size()
    sig = sigL * np.sqrt(K.loc[df.c].values)
    lrf = dict(cam=df.c.values, pt=df.p.values, r=M.LRFTargetDistance.values[df.c.values], sig=sig)
    print('LRF kullanılan kare', len(good), '/', ok.sum(), 'geçerli; nokta-derinlik gözlemi', len(df))
    json.dump(dict(lrf_kareler=[int(x) for x in good]), open(W + 'lrf_kareler.json', 'w'))

free_lrf = {'N': (False, False), 'NL': (False, False), 'NLa': (True, False), 'NLab': (True, True)}[sen]
t = time.time()
ba = BA(R0, C0, X0, intr0, cam, pt, u, v, C0.copy(), sg, sig_px=0.7, lrf=lrf, free_lrf=free_lrf)
ba.lrf_ab[0] = afix
ba.lrf_ab[1] = bfix
ba.run(iters=40, outlier_px=4.0)
print('süre', round(time.time() - t), 's')
Cg, s02, _ = ba.covariance_R(lam=1e-9)  # Damsa bloklari kovaryansta 1e-9 sonumlemeyle cozuldu (bkz. ba.py)
gnames = [n for n, fr in zip(['f', 'cx', 'cy', 'k1', 'k2', 'k3', 'p1', 'p2'], ba.free_intr) if fr] + \
         [n for n, fr in zip(['a', 'b'], ba.free_lrf) if fr]
sd = np.sqrt(np.diag(Cg)); corr = Cg / np.outer(sd, sd)
E, N, dz, ro = D.dz_points(ba.X)
nobs = np.bincount(ba.pt[ba.wobs > 0], minlength=ba.Np)
sel = (ro < 0.3) & (nobs >= 3)
out = dict(senaryo=etiket, opt=opt, intr=ba.intr.tolist(), ab=ba.lrf_ab.tolist(), s0=float(np.sqrt(s02)),
           sd={n: float(s) for n, s in zip(gnames, sd)},
           corr_f={n: float(c) for n, c in zip(gnames, corr[0])},
           dz_tum=D.stats(dz[nobs >= 3]), dz_puruzsuz=D.stats(dz[sel]),
           kamera_kayma_m=np.abs(ba.C - C0).mean(0).round(4).tolist())
print(json.dumps(out, ensure_ascii=False, indent=1))
np.savez(W + f'sonuc_{etiket}.npz', R=ba.R, C=ba.C, X=ba.X, intr=ba.intr, ab=ba.lrf_ab, wobs=ba.wobs, E=E, N=N, dz=dz, rough=ro, nobs=nobs)
json.dump(out, open(W + f'sonuc_{etiket}.json', 'w'), ensure_ascii=False, indent=1)
