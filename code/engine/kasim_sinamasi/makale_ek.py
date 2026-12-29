"""Kasım sınaması: makalenin Tablo 1 ve 3'ü için yeni blokların ek değerleri (sonuçlardan sonra, betimleyici).

Hat yönü, hat aralığı, kare aralığı ve bindirme: birlesik/bindirme.py ile aynı algoritma (PPP kamera konumları, yer izinin
uzun kenarı hatta dik, bindirmeler derinliğin 5. ve 95. yüzdeliğine göre); ayrıca bütün ardışık adımların medyanı
(rotada baskın yön yoksa). Ek olarak: arazi takibi göstergesi, bayat LRF okumaları, kamera düşey kayması, NMAD değişimi,
dF·h/f denetimi.
Çıktı: <kok>/makale_ek.json
"""
import json, os, sys
import numpy as np, pandas as pd
from pyproj import Transformer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import KOK, is_klasoru

W0, H0 = 5280, 3956
acilar = lambda a: np.degrees(np.arctan2(np.sin(np.radians(a)), np.cos(np.radians(a))))
tr = Transformer.from_crs('EPSG:4326', 'EPSG:32636', always_xy=True)


def bindirme(M, f):
    M = M.sort_values('dosya').reset_index(drop=True)
    x, y = M.cx.values, M.cy.values
    r = pd.to_numeric(M.LRFTargetDistance, errors='coerce').values; ok = (M.LRFStatus == 'Normal').values
    dep = np.nanmedian(r[ok]); dep5, dep95 = np.nanpercentile(r[ok], [5, 95])
    ucus = M.ucus.str[17:20].values
    dx, dy = np.diff(x), np.diff(y); L = np.hypot(dx, dy); brg = np.degrees(np.arctan2(dy, dx)) % 180
    ayni = ucus[1:] == ucus[:-1]; medL = np.median(L[ayni])
    k = ayni & (L < 3 * medL) & (L > 0.3 * medL)
    h, e = np.histogram(brg[k], bins=36, range=(0, 180), weights=L[k]); th = e[np.argmax(h)] + 2.5
    dd = acilar(2 * (brg[k] - th)) / 2; sel = np.abs(dd) < 10; th = (th + np.mean(dd[sel])) % 180
    c, s = np.cos(np.radians(th)), np.sin(np.radians(th)); u = c * x + s * y; v = -s * x + c * y
    dev = np.abs(acilar(2 * (brg - th)) / 2); kes = ~(ayni & (dev < 20) & (L < 3 * medL)); seg = np.r_[0, np.cumsum(kes)]
    S = pd.DataFrame(dict(seg=seg, u=u, v=v)).groupby('seg').agg(n=('u', 'size'), u0=('u', 'min'), u1=('u', 'max'), v=('v', 'median'))
    S = S[S.n >= 5]; along = np.median(L[~kes])
    ara = []
    for i, a in S.iterrows():
        up, dn = [], []
        for j, b in S.iterrows():
            if i == j: continue
            ort = min(a.u1, b.u1) - max(a.u0, b.u0)
            if ort > 0.3 * min(a.u1 - a.u0, b.u1 - b.u0) and abs(a.v - b.v) > 0.3 * medL: (up if b.v > a.v else dn).append(abs(a.v - b.v))
        if up: ara.append(min(up))
        if dn: ara.append(min(dn))
    ara = np.array(ara); fa, fl = dep * W0 / f, dep * H0 / f
    hat_kuzey = (90 - th) % 180
    yan = [round(float(1 - q / fa) * 100) for q in (ara.max(), np.median(ara), ara.min())] if len(ara) else None
    return dict(hat_azimut=round(float(hat_kuzey), 1), hat_sayisi=int(len(S)), kare_araligi_m=round(float(along), 1),
                tum_adim_medyan_m=round(float(medL), 1),
                hat_araligi_m_min_med_max=[round(float(q)) for q in (ara.min(), np.median(ara), ara.max())] if len(ara) else None,
                ileri_bindirme_P5_P95=[round(float(1 - along / (dep95 * H0 / f)) * 100), round(float(1 - along / (dep5 * H0 / f)) * 100)],
                yan_bindirme_min_med_max=yan)


T = pd.read_csv(os.path.join(KOK, 'sinama_tablo.csv')); out = {}
for _, b in T.iterrows():
    H = os.path.join(is_klasoru(b.gorev), 'bloklar', b.blok, '')
    M = pd.read_csv(H + 'meta.csv'); J = {s: json.load(open(H + f'sonuc_{s}.json', encoding='utf-8')) for s in ('N', 'NL_b-0.1pct')}
    r = bindirme(M, b.NLb_f)
    absalt = pd.to_numeric(M.AbsoluteAltitude); lrf = pd.to_numeric(M.LRFTargetDistance)
    ok = M.LRFStatus == 'Normal'
    e1, n1 = tr.transform(M.GpsLongitude.values, M.GpsLatitude.values); e2, n2 = tr.transform(M.LRFTargetLon.values, M.LRFTargetLat.values)
    ofs = np.hypot(e2 - e1, n2 - n1)
    vz = pd.to_numeric(M.FlightZSpeed)
    r.update(ucus_yuksekligi_P5_P95_m=[round(float(q)) for q in np.percentile(absalt, [5, 95])], lrf_P5_P95_m=[round(float(q)) for q in np.percentile(lrf[ok], [5, 95])],
             lrf_normal=int(ok.sum()), bayat_lrf=int((ok & (ofs >= 10)).sum()), vz_abs_medyan=round(float(vz.abs().median()), 2), vz_ort=round(float(vz.mean()), 3),
             kamera_dusey_kayma_m=[J['N']['kamera_kayma_m'][2], J['NL_b-0.1pct']['kamera_kayma_m'][2]],
             nmad_degisim_m=round(b.NLb_nmad - b.N_nmad, 3),
             dFh_f_m=round(float((b.N_f - b.NLb_f) * b.derinlik_m / b.NLb_f), 3), gozlenen_N_eksi_NLb_m=round(float(b.N_dz - b.NLb_dz), 3))
    out[f'{b.gorev}/{b.blok}'] = r
    print(b.gorev, b.blok, r)
json.dump(out, open(os.path.join(KOK, 'makale_ek.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
