"""Komşu nadir kareler arasında RootSIFT eşleme + RANSAC (temel matris) doğrulaması.
Kullanım: python esle.py <parca> <parca_sayisi>
"""
import cv2, numpy as np, pandas as pd, sys, os, time
from scipy.spatial import cKDTree
cv2.setNumThreads(1)
part, npart = int(sys.argv[1]), int(sys.argv[2])
W = os.path.join(os.environ.get('LRF_IS', '.'), '')  # alanın çalışma klasörü
M = pd.read_csv(W + 'meta.csv')
names = [d[:-4] for d in M.dosya]
C = M[['cx', 'cy']].values
pairs = sorted(cKDTree(C).query_pairs(r=300.0))
pairs = pairs[part::npart]
cache = {}
def load(k):
    if k not in cache:
        if len(cache) > 60:
            cache.pop(next(iter(cache)))
        z = np.load(W + 'feat/' + names[k] + '.npz')
        cache[k] = (z['xy'], z['de'].astype(np.float32))
    return cache[k]
flann = cv2.FlannBasedMatcher(dict(algorithm=1, trees=4), dict(checks=64))
out_i, out_j, out_fi, out_fj = [], [], [], []
t = time.time()
for n, (i, j) in enumerate(pairs):
    xi, di = load(i); xj, dj = load(j)
    m = flann.knnMatch(di, dj, k=2)
    good = [(a.queryIdx, a.trainIdx) for a, b in m if a.distance < 0.8 * b.distance]
    if len(good) < 30:
        continue
    g = np.array(good)
    # karşılıklı tekillik: aynı j özelliğine giden birden fazla eşleşmeyi at
    _, idx, cnt = np.unique(g[:, 1], return_index=True, return_counts=True)
    g = g[idx[cnt == 1]]
    if len(g) < 30:
        continue
    F, inl = cv2.findFundamentalMat(xi[g[:, 0]], xj[g[:, 1]], cv2.USAC_MAGSAC, 1.5, 0.9999, 10000)
    if F is None or inl is None:
        continue
    g = g[inl.ravel() > 0]
    if len(g) < 25:
        continue
    out_i.append(np.full(len(g), i, np.int32)); out_j.append(np.full(len(g), j, np.int32))
    out_fi.append(g[:, 0].astype(np.int32)); out_fj.append(g[:, 1].astype(np.int32))
    if n % 200 == 0:
        print(part, n, len(pairs), len(g), round(time.time() - t), flush=True)
np.savez(W + 'match_%d.npz' % part, i=np.concatenate(out_i), j=np.concatenate(out_j),
         fi=np.concatenate(out_fi), fj=np.concatenate(out_fj))
print('BITTI', part, round(time.time() - t), flush=True)
