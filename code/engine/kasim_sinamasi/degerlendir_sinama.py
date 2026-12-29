"""Kasım sınaması: sonuçları PROTOKOL.md'deki önceden yazılmış tahminlerle karşılaştırır (bu dosya sonuçlardan önce yazıldı).
Kullanım: python degerlendir_sinama.py [gorev ...]   -> <kok>/sinama_sonuc.json ve sinama_tablo.csv
"""
import os, sys, json, glob
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import KOK, is_klasoru

DEPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ODAK = json.load(open(os.path.join(DEPO, 'sonuclar', 'birlesik', 'odak_iliskisi.json')))   # 16 blok doğrusu
GOREVLER = sys.argv[1:] or ['g6', 'kt', 'g7', 'g5']
SEN = ['N', 'NL', 'NL_b-0.1pct']


def blok_oku(H):
    J = {s: json.load(open(H + f'sonuc_{s}.json', encoding='utf-8')) for s in SEN if os.path.exists(H + f'sonuc_{s}.json')}
    if len(J) < 3: return None
    M = pd.read_csv(H + 'meta.csv'); ob = np.load(H + 'obs.npz')
    z = np.load(H + 'sonuc_NL_b-0.1pct.npz'); w = z['wobs'] > 0; cam, pt = ob['cam'][w], ob['pt'][w]
    dep = np.einsum('nj,nj->n', z['R'][cam, 2, :], z['X'][pt] - z['C'][cam]); Np = len(z['X'])
    pdep = np.bincount(pt, weights=dep, minlength=Np) / np.maximum(np.bincount(pt, minlength=Np), 1)
    m = (z['rough'] < 0.3) & (z['nobs'] >= 3) & np.isfinite(z['dz'])
    der = float(np.median(pdep[m])); f = 2 * J['NL_b-0.1pct']['intr'][0]
    r = dict(kare=len(M), derinlik_m=round(der, 1), yoa_cm=round(der / f * 100, 2), lp_medyan=float(pd.to_numeric(M.LensPosition).median()))
    for s, k in zip(SEN, ['N', 'NL', 'NLb']):
        r[k + '_dz'] = J[s]['dz_puruzsuz']['medyan']; r[k + '_f'] = round(2 * J[s]['intr'][0], 1)
        r[k + '_sdf'] = round(2 * J[s]['sd']['f'], 3); r[k + '_nmad'] = J[s]['dz_puruzsuz']['NMAD']; r[k + '_n'] = J[s]['dz_puruzsuz']['n']
    if os.path.exists(H + 'lrf_kareler.json'): r['lrf_kare'] = len(json.load(open(H + 'lrf_kareler.json'))['lrf_kareler'])
    if os.path.exists(H + 'kamera_alti.json'):
        ka = json.load(open(H + 'kamera_alti.json'))['tum']; r['kamera_alti_fark_m'] = ka['fark_medyan_m']; r['kamera_alti_beta_pct'] = ka['beta_pct_alfa0']
        r['kamera_alti_lrf_m'] = ka['lrf_medyan_m']; r['kamera_alti_n'] = ka['n']
    return r, z, M, ob


satir, karma = [], []
for g in GOREVLER:
    W = is_klasoru(g)
    if not os.path.exists(W + 'bloklar.json'): continue
    B = json.load(open(W + 'bloklar.json', encoding='utf-8'))
    for b in B['bloklar']:
        o = blok_oku(os.path.join(W, 'bloklar', b['ad'], ''))
        if o is None: satir.append(dict(gorev=g, blok=b['ad'], durum='sonuc yok')); continue
        r = o[0]; r.update(gorev=g, blok=b['ad'], gun=b['gun'], durum='tamam'); satir.append(r)
    for b in B['karma']:
        H = os.path.join(W, 'bloklar', b['ad'], ''); o = blok_oku(H)
        if o is None: karma.append(dict(gorev=g, blok=b['ad'], durum='sonuc yok')); continue
        r, z, M, ob = o
        lp = pd.to_numeric(M.LensPosition).values; seg = np.full(len(M), -1)
        for k, s in enumerate(b['segmentler']): seg[(lp >= s['a']) & (lp <= s['b'])] = k
        w = z['wobs'] > 0; cam, pt = ob['cam'][w], ob['pt'][w]
        d = pd.DataFrame(dict(p=pt, s=seg[cam])); d = d[d.s >= 0]
        cnt = d.groupby(['p', 's']).size().reset_index(name='n').sort_values('n').drop_duplicates('p', keep='last').set_index('p').s
        m = (z['rough'] < 0.3) & (z['nobs'] >= 3) & np.isfinite(z['dz'])
        ps = cnt.reindex(np.arange(len(z['X']))).values
        med = {k: float(np.median(z['dz'][m & (ps == k)])) for k in range(len(b['segmentler'])) if (m & (ps == k)).sum() > 100}
        sg = sorted(range(len(b['segmentler'])), key=lambda k: b['segmentler'][k]['lp_medyan'])
        lo, hi = sg[0], sg[-1]
        dlp = b['segmentler'][hi]['lp_medyan'] - b['segmentler'][lo]['lp_medyan']
        tahmin = ODAK['egim'] * dlp * r['derinlik_m'] / r['NLb_f']
        basamak = med.get(hi, np.nan) - med.get(lo, np.nan)
        karma.append(dict(gorev=g, blok=b['ad'], durum='tamam', segmentler=[(b['segmentler'][k]['ad'], b['segmentler'][k]['n'], b['segmentler'][k]['lp_medyan'], round(med.get(k, np.nan), 3)) for k in sg],
                          dLP=dlp, basamak_m=round(basamak, 3), tahmin_m=round(tahmin, 3), oran=round(basamak / tahmin, 2),
                          P6=bool(np.isfinite(basamak) and basamak > 0 and 0.5 <= basamak / tahmin <= 1.5), NLb_nmad=r['NLb_nmad']))
T = pd.DataFrame([s for s in satir if s.get('durum') == 'tamam'])
sonuc = dict(blok_sayisi=len(T), sonucsuz=[s['blok'] for s in satir if s.get('durum') != 'tamam'])
if len(T):
    T['NLb_yoa'] = T.NLb_dz / (T.yoa_cm / 100)
    T['f_tahmin'] = ODAK['kesisim'] + ODAK['egim'] * T.lp_medyan; T['f_artik'] = T.NLb_f - T.f_tahmin
    T['sdf_orani'] = T.N_sdf / T.NLb_sdf; T['NLb_eksi_NL'] = T.NLb_dz - T.NL_dz
    rms = lambda v: float(np.sqrt(np.mean(np.square(v))))
    sonuc['P1'] = dict(her_blok_025m=bool((T.NLb_dz.abs() <= 0.25).all()), her_blok_35yoa=bool((T.NLb_yoa.abs() <= 3.5).all()),
                       rms_m=round(rms(T.NLb_dz), 3), rms_013=bool(rms(T.NLb_dz) <= 0.13), rms_N_m=round(rms(T.N_dz), 3),
                       rms_NL_m=round(rms(T.NL_dz), 3), NLb_kucuk_N=bool(rms(T.NLb_dz) < rms(T.N_dz)), aralik=[float(T.NLb_dz.min()), float(T.NLb_dz.max())])
    sonuc['P2'] = dict(NL_negatif_oran=round(float((T.NL_dz < 0).mean()), 3), NL_negatif_090=bool((T.NL_dz < 0).mean() >= 0.9),
                       NLb_eksi_NL_aralik=[float(T.NLb_eksi_NL.min()), float(T.NLb_eksi_NL.max())],
                       NLb_eksi_NL_020_040=bool(T.NLb_eksi_NL.between(0.20, 0.40).all()))
    sonuc['P3'] = dict(artik_rms_px=round(rms(T.f_artik), 2), rms_2px=bool(rms(T.f_artik) <= 2.0), en_buyuk_px=round(float(T.f_artik.abs().max()), 2),
                       hepsi_4px=bool((T.f_artik.abs() <= 4.0).all()))
    sonuc['P4'] = dict(en_kucuk_oran=round(float(T.sdf_orani.min()), 2), hepsi_2=bool((T.sdf_orani >= 2).all()))
    if 'kamera_alti_beta_pct' in T:
        k = T.dropna(subset=['kamera_alti_beta_pct'])
        sonuc['P5'] = dict(beta_medyan_pct=round(float(k.kamera_alti_beta_pct.median()), 3), medyan_006_013=bool(0.06 <= k.kamera_alti_beta_pct.median() <= 0.13),
                           hepsi_003_016=bool(k.kamera_alti_beta_pct.between(0.03, 0.16).all()), aralik=[float(k.kamera_alti_beta_pct.min()), float(k.kamera_alti_beta_pct.max())])
sonuc['P6'] = karma
T.to_csv(os.path.join(KOK, 'sinama_tablo.csv'), index=False)
json.dump(sonuc, open(os.path.join(KOK, 'sinama_sonuc.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1, default=str)
pd.set_option('display.width', 250)
if len(T): print(T[['gorev', 'blok', 'kare', 'lp_medyan', 'derinlik_m', 'yoa_cm', 'N_dz', 'NL_dz', 'NLb_dz', 'NLb_yoa', 'N_f', 'NLb_f', 'f_artik', 'N_sdf', 'NLb_sdf', 'NLb_nmad', 'lrf_kare']].to_string(index=False))
print(json.dumps({k: v for k, v in sonuc.items() if k != 'P6'}, ensure_ascii=False, indent=1))
for k in karma: print('KARMA', k)
