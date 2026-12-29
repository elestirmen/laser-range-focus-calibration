"""Kasım sınaması: yerel ENU çerçevesi, PPP kamera merkezleri ve Terra AT'den başlangıç dönmeleri.
Hesap damsa_d1_d3_d4/hazirlik.py ile aynıdır; yalnızca girdi ve çıktı yolları görev tablosundan gelir.
Çıktı (çalışma klasörü): meta.csv, R0.npy, enu_origin.npy, Renu.npy
Kullanım: python hazirlik.py <gorev>
"""
import pandas as pd, numpy as np, glob, os, sys, xml.etree.ElementTree as ET
from pyproj import Transformer
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import GOREV, UCUSLAR, is_klasoru

g = sys.argv[1]; W = is_klasoru(g)
M = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(W + 'nadir_meta_*.csv'))]).drop_duplicates('dosya').sort_values('dosya').reset_index(drop=True)
P = pd.read_csv(os.path.join(UCUSLAR, GOREV[g]['pos']), header=None, names=['dosya', 'lat', 'lon', 'h', 'pyaw', 'ppitch', 'proll', 'sh', 'sv'])
M = M.merge(P, on='dosya', how='left'); assert M.lat.notna().all() and len(M) == GOREV[g]['nadir'], (M.lat.isna().sum(), len(M))
# ENU çerçevesi
lla2ecef = Transformer.from_crs('EPSG:4979', 'EPSG:4978', always_xy=True)
utm = Transformer.from_crs('EPSG:4326', 'EPSG:32636', always_xy=True)
lat0, lon0, h0 = M.lat.mean(), M.lon.mean(), 1300.0
X0 = np.array(lla2ecef.transform(lon0, lat0, h0))
la, lo = np.radians(lat0), np.radians(lon0)
Renu = np.array([[-np.sin(lo), np.cos(lo), 0], [-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)],
                 [np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]])


def lla2enu(lon, lat, h):
    X = np.array(lla2ecef.transform(lon, lat, h)).T
    return (X - X0) @ Renu.T


C = lla2enu(M.lon.values, M.lat.values, M.h.values); M['cx'], M['cy'], M['cz'] = C.T
M['E'], M['N'] = utm.transform(M.lon.values, M.lat.values)
# Terra AT (UTM ızgara çerçevesi), nadir eşleşme
t = ET.parse(os.path.join(UCUSLAR, GOREV[g]['terra'], 'AT', 'BlocksExchangeUndistortAT_WithoutTiePoints.xml'))
A = []
for p in t.iter('Photo'):
    r = p.find('Pose/Rotation'); c = p.find('Pose/Center')
    A.append([float(c.find(k).text) for k in 'xyz'] + [float(r.find(k).text) for k in ('Omega', 'Phi', 'Kappa')])
A = np.array(A); nad = A[(np.abs(np.abs(A[:, 3]) - 180) < 15) & (np.abs(A[:, 4]) < 15)]
d, i = cKDTree(nad[:, :3]).query(np.c_[M.E, M.N, M.h]); M['at_d'] = d
M[['at_E', 'at_N', 'at_h', 'om', 'ph', 'ka']] = nad[i]
print('AT eslesme', np.percentile(d, [50, 99, 100]).round(3), 'tekil', len(set(i)), 'kare', len(M))


def opk(om, ph, ka):
    o, p, k = np.radians([om, ph, ka])
    return np.array([[np.cos(p) * np.cos(k), np.cos(o) * np.sin(k) + np.sin(o) * np.sin(p) * np.cos(k), np.sin(o) * np.sin(k) - np.cos(o) * np.sin(p) * np.cos(k)],
                     [-np.cos(p) * np.sin(k), np.cos(o) * np.cos(k) - np.sin(o) * np.sin(p) * np.sin(k), np.sin(o) * np.cos(k) + np.cos(o) * np.sin(p) * np.sin(k)],
                     [np.sin(p), -np.sin(o) * np.cos(p), np.cos(o) * np.cos(p)]])


# ızgara->ENU yerel dönüşüm (sayısal)
inv = Transformer.from_crs('EPSG:32636', 'EPSG:4326', always_xy=True)
Rs = []
for _, r in M.iterrows():
    base = lla2enu(r.lon, r.lat, r.h)
    cols = []
    for dE, dN, dH in [(10, 0, 0), (0, 10, 0), (0, 0, 10)]:
        lo_, la_ = inv.transform(r.E + dE, r.N + dN); cols.append((lla2enu(lo_, la_, r.h + dH) - base) / 10)
    Gm = np.array(cols).T
    U_, _, Vt = np.linalg.svd(Gm); Gm = U_ @ Vt
    Rg = opk(r.om, r.ph, r.ka)
    Rs.append(Rg @ Gm.T)
R = np.array(Rs)
np.save(W + 'R0.npy', R)
M['opt_ekseni_z'] = [-(Ri[2] @ np.array([0, 0, 1])) for Ri in R]
np.save(W + 'enu_origin.npy', np.r_[X0, lat0, lon0])
np.save(W + 'Renu.npy', Renu)
M.to_csv(W + 'meta.csv', index=False)
print(M[['dosya', 'cx', 'cy', 'cz', 'om', 'ph', 'ka', 'opt_ekseni_z']].head())
print('BITTI', g, len(M))
