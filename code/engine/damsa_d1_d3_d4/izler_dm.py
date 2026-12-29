"""Eşleşmelerden iz (track) oluşturma ve başlangıç yöneltmeleriyle üçgenleme.
Çıktı: obs.npz (kamera, nokta, u, v), X0.npy (ENU başlangıç noktaları)
"""
import numpy as np, pandas as pd, glob, os

W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # alanın çalışma klasörü
M = pd.read_csv(W + 'meta.csv')
names = [d[:-4] for d in M.dosya]
Nc = len(M)
xy = [np.load(W + 'feat/' + n + '.npz')['xy'] for n in names]
off = np.cumsum([0] + [len(a) for a in xy])
mt = [np.load(f) for f in sorted(glob.glob(W + 'match_*.npz'))]
I = np.concatenate([m['i'] for m in mt]); J = np.concatenate([m['j'] for m in mt])
FI = np.concatenate([m['fi'] for m in mt]); FJ = np.concatenate([m['fj'] for m in mt])
print('eşleşme sayısı', len(I), 'çift', len(set(zip(I.tolist(), J.tolist()))))

# union-find (vektörel değil ama yeterince hızlı)
parent = np.arange(off[-1], dtype=np.int64)
def find(a):
    r = a
    while parent[r] != r:
        r = parent[r]
    while parent[a] != r:
        parent[a], a = r, parent[a]
    return r
ga = off[I] + FI; gb = off[J] + FJ
for a, b in zip(ga.tolist(), gb.tolist()):
    ra, rb = find(a), find(b)
    if ra != rb:
        parent[max(ra, rb)] = min(ra, rb)
used = np.unique(np.r_[ga, gb])
roots = np.array([find(u) for u in used.tolist()])
cam = np.searchsorted(off, used, side='right') - 1
feat = used - off[cam]
df = pd.DataFrame(dict(root=roots, cam=cam, feat=feat))
# aynı kareden iki özellik içeren izleri at
dup = df.groupby(['root', 'cam']).size()
bad = set(dup[dup > 1].index.get_level_values(0))
df = df[~df.root.isin(bad)]
ln = df.groupby('root').size()
df = df[df.root.isin(ln[ln >= 3].index)]
print('iz (>=3 görüntü):', df.root.nunique(), 'gözlem', len(df), 'çakışmalı atılan', len(bad))

# başlangıç yöneltmeleri
R = np.load(W + 'R0.npy'); C = M[['cx', 'cy', 'cz']].values
f0 = 3708.388788970031 / 2; cx0 = (2640 + 15.215511565928 - 0.5) / 2; cy0 = (1978 - 35.080416378034 - 0.5) / 2
k = dict(k1=-0.108028666868, k2=-0.002843353971, p1=-0.000081876674, p2=-0.000283695116, k3=-0.013022509189)
def undist(u, v, it=10):
    x = (u - cx0) / f0; y = (v - cy0) / f0; x0, y0 = x.copy(), y.copy()
    for _ in range(it):
        r2 = x * x + y * y; rad = 1 + k['k1'] * r2 + k['k2'] * r2 ** 2 + k['k3'] * r2 ** 3
        dx = 2 * k['p1'] * x * y + k['p2'] * (r2 + 2 * x * x); dy = k['p1'] * (r2 + 2 * y * y) + 2 * k['p2'] * x * y
        x = (x0 - dx) / rad; y = (y0 - dy) / rad
    return x, y
uv = np.concatenate([xy[c][f][None] for c, f in zip(df.cam.values, df.feat.values)])
df['u'] = uv[:, 0]; df['v'] = uv[:, 1]
xn, yn = undist(df.u.values, df.v.values)
# çok-görüntülü doğrusal üçgenleme: yön vektörleriyle en küçük kareler (orta nokta)
d_cam = np.stack([xn, yn, np.ones_like(xn)], 1)
d_w = np.einsum('nji,nj->ni', R[df.cam.values], d_cam)  # R^T d
d_w /= np.linalg.norm(d_w, axis=1, keepdims=True)
Cc = C[df.cam.values]
P = np.eye(3)[None] - d_w[:, :, None] * d_w[:, None, :]
codes, ridx = np.unique(df.root.values, return_inverse=True)
A = np.zeros((len(codes), 3, 3)); b = np.zeros((len(codes), 3))
np.add.at(A, ridx, P); np.add.at(b, ridx, np.einsum('nij,nj->ni', P, Cc))
X = np.linalg.solve(A, b[..., None])[..., 0]
# yeniden izdüşüm hatası (başlangıç)
Xc = np.einsum('nij,nj->ni', R[df.cam.values], X[ridx] - Cc)
ok_front = Xc[:, 2] > 50
x = Xc[:, 0] / Xc[:, 2]; y = Xc[:, 1] / Xc[:, 2]
r2 = x * x + y * y; rad = 1 + k['k1'] * r2 + k['k2'] * r2 ** 2 + k['k3'] * r2 ** 3
xd = x * rad + 2 * k['p1'] * x * y + k['p2'] * (r2 + 2 * x * x); yd = y * rad + k['p1'] * (r2 + 2 * y * y) + 2 * k['p2'] * x * y
e = np.hypot(f0 * xd + cx0 - df.u.values, f0 * yd + cy0 - df.v.values)
print('başlangıç yeniden izdüşüm hatası px: medyan %.2f, %%90 %.2f' % (np.median(e), np.percentile(e, 90)))
df['pid'] = ridx; df['e0'] = e
print('Terra AT başlangıcı: yeniden izdüşüm medyan %.1f px' % np.median(e))
# --- poz iyileştirme: uzun izlerden alt küme, iç parametreler sabit, dayanıklı dengeleme ---
import sys; sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]; from ba import BA
ln0 = df.groupby('pid').size()
emax0 = df.groupby('pid').e0.max()
cand = ln0[(ln0 >= 4)].index.intersection(emax0[emax0 < 150].index)
sub = df[df.pid.isin(cand)]
sub = sub[sub.pid.isin(sub.drop_duplicates('pid').groupby('cam').head(45).pid)]
sp, sidx = np.unique(sub.pid.values, return_inverse=True)
intr0 = np.array([f0, cx0, cy0, k['k1'], k['k2'], k['k3'], k['p1'], k['p2']])
sg = np.tile([0.05, 0.05, 0.10], (len(C), 1))
ba = BA(R, C, X[sp], intr0, sub.cam.values, sidx, sub.u.values, sub.v.values, C.copy(), sg, sig_px=1.0,
        free_intr=[False] * 8, huber=5.0)
ba.run(iters=15, outlier_px=20.0)
R = ba.R; C = ba.C
np.save(W + 'R0_iyilestirilmis.npy', R)
# tüm izleri iyileştirilmiş pozlarla yeniden üçgenle
d_w = np.einsum('nji,nj->ni', R[df.cam.values], d_cam); d_w /= np.linalg.norm(d_w, axis=1, keepdims=True)
Cc = C[df.cam.values]; P = np.eye(3)[None] - d_w[:, :, None] * d_w[:, None, :]
A = np.zeros((len(codes), 3, 3)); b = np.zeros((len(codes), 3))
np.add.at(A, ridx, P); np.add.at(b, ridx, np.einsum('nij,nj->ni', P, Cc))
X = np.linalg.solve(A, b[..., None])[..., 0]
Xc = np.einsum('nij,nj->ni', R[df.cam.values], X[ridx] - Cc)
x = Xc[:, 0] / Xc[:, 2]; y = Xc[:, 1] / Xc[:, 2]
r2 = x * x + y * y; rad = 1 + k['k1'] * r2 + k['k2'] * r2 ** 2 + k['k3'] * r2 ** 3
xd = x * rad + 2 * k['p1'] * x * y + k['p2'] * (r2 + 2 * x * x); yd = y * rad + k['p1'] * (r2 + 2 * y * y) + 2 * k['p2'] * x * y
df['e0'] = np.hypot(f0 * xd + cx0 - df.u.values, f0 * yd + cy0 - df.v.values)
print('iyileştirme sonrası yeniden izdüşüm medyan %.2f px, %%90 %.2f' % (np.median(df.e0), np.percentile(df.e0, 90)))
emax = df.groupby('pid').e0.max()
keep = emax[emax < 8].index
df = df[df.pid.isin(keep)]
# seyreltme: her kareden en fazla ~300 nokta (uzun izler öncelikli, ızgara dağılımı)
ln = df.groupby('pid').size().rename('len')
df = df.join(ln, on='pid')
df['cell'] = (df.u // 330).astype(int) * 10 + (df.v // 330).astype(int)
sel = set()
for c, g in df.sort_values('len', ascending=False).groupby('cam'):
    s = g.groupby('cell').head(6).pid.values[:300]
    sel.update(s.tolist())
# LRF için: görüntü merkezine (ana noktaya) 60 px'ten yakın gözlemi olan izleri de ekle (kare başına en fazla 20)
cen = df[np.hypot(df.u - cx0, df.v - cy0) < 60].sort_values('len', ascending=False).groupby('cam').head(20)
print('merkez izleri eklenen', len(set(cen.pid) - sel), 'merkezde izi olan kare', cen.cam.nunique())
sel.update(cen.pid.tolist())
df = df[df.pid.isin(sel)]
pids, new = np.unique(df.pid.values, return_inverse=True)
np.savez(W + 'obs.npz', cam=df.cam.values.astype(np.int32), pt=new.astype(np.int32), u=df.u.values, v=df.v.values)
np.save(W + 'X0.npy', X[pids])
print('seçilen nokta', len(pids), 'gözlem', len(df), 'kare başına gözlem medyan', int(df.groupby('cam').size().median()))
