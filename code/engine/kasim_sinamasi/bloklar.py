"""Kasım sınaması: blokların önceden belirlenmiş kuralla kurulması (yalnız üst veriden; sonuç görülmeden).

Kural (PROTOKOL.md, bölüm 3):
1. Nadir kare = POS gimbal eğimi < -85 (hazirla.py).
2. Her uçuşta LensPosition değerleri sıralanır; ardışık iki değer arasında 3 adımdan büyük boşluk yeni küme başlatır.
   20 kareden az küme odak geçişi sayılır ve atılır. Kalan her küme bir "birim"dir.
3. Aynı gün uçulan birimler medyan LensPosition'a göre sıralanır; bir grubun en küçük medyanından en çok 2 adım
   uzaktaki birimler aynı gruba girer.
4. 150 ve daha çok nadir kare içeren grup bir bloktur; daha küçük gruplar dışarıda kalır (raporlanır).
5. İçinde en az 8 adımlık odak değişimi olan ve iki birimi de en az 40 kare olan uçuşlar, ayrıca bütün olarak
   (tek iç yöneltme) çözülür: karma odak denemesi.
Çıktı: <çalışma klasörü>/bloklar.json
Kullanım: python bloklar.py <gorev>
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import is_klasoru

BOSLUK, EN_AZ_BIRIM, GRUP_ARALIK, EN_AZ_BLOK = 3, 20, 2, 150
KARMA_ADIM, KARMA_EN_AZ = 8, 40

g = sys.argv[1]; W = is_klasoru(g)
M = pd.read_csv(W + 'meta.csv')
M['uc'] = M.ucus.str[17:20]; M['gun'] = M.dosya.str[4:12]; M['lp'] = pd.to_numeric(M.LensPosition, errors='coerce')
assert M.lp.notna().all()
birimler, atilan, karma = [], [], []
for (gun, uc), F in M.groupby(['gun', 'uc']):
    v = np.sort(F.lp.unique()); kes = np.r_[0, np.cumsum(np.diff(v) > BOSLUK)]
    kumeler = []
    for k in np.unique(kes):
        a, b = v[kes == k].min(), v[kes == k].max(); n = int(((F.lp >= a) & (F.lp <= b)).sum())
        kumeler.append(dict(gun=gun, uc=uc, a=int(a), b=int(b), n=n, lp_medyan=float(F.lp[(F.lp >= a) & (F.lp <= b)].median())))
    tutulan = [c for c in kumeler if c['n'] >= EN_AZ_BIRIM]
    atilan += [dict(c, neden='odak gecisi (< %d kare)' % EN_AZ_BIRIM) for c in kumeler if c['n'] < EN_AZ_BIRIM]
    tek = len(tutulan) == 1 and len(kumeler) == 1
    for c in tutulan:
        c['spec'] = uc if tek else '%s:%d-%d' % (uc, c['a'], c['b'])
        c['ad'] = uc if tek else '%slp%d-%d' % (uc, c['a'], c['b'])
        birimler.append(c)
    if len(tutulan) >= 2:
        med = [c['lp_medyan'] for c in tutulan]
        if max(med) - min(med) >= KARMA_ADIM and min(c['n'] for c in tutulan) >= KARMA_EN_AZ:
            karma.append(dict(ad='b_%s_karma' % uc, gun=gun, spec=[uc], n=int(len(F)), segmentler=tutulan))
bloklar, disarida = [], []
for gun in sorted(set(c['gun'] for c in birimler)):
    B = sorted([c for c in birimler if c['gun'] == gun], key=lambda c: c['lp_medyan'])
    gruplar = []
    for c in B:
        if gruplar and c['lp_medyan'] - gruplar[-1][0]['lp_medyan'] <= GRUP_ARALIK: gruplar[-1].append(c)
        else: gruplar.append([c])
    for gr in gruplar:
        gr = sorted(gr, key=lambda c: c['uc'])
        n = sum(c['n'] for c in gr)
        lp = M.lp[np.logical_or.reduce([(M.gun == c['gun']) & (M.uc == c['uc']) & (M.lp >= c['a']) & (M.lp <= c['b']) for c in gr])]
        d = dict(ad='b_' + '_'.join(c['ad'] for c in gr), gun=gun, spec=[c['spec'] for c in gr], n=int(n),
                 lp_medyan=float(lp.median()), lp_aralik=[int(lp.quantile(.02)), int(lp.quantile(.98))])
        (bloklar if n >= EN_AZ_BLOK else disarida).append(d)
out = dict(gorev=g, kural=dict(bosluk=BOSLUK, en_az_birim=EN_AZ_BIRIM, grup_aralik=GRUP_ARALIK, en_az_blok=EN_AZ_BLOK,
                               karma_adim=KARMA_ADIM, karma_en_az=KARMA_EN_AZ),
           bloklar=bloklar, disarida_kalan_gruplar=disarida, atilan_kumeler=atilan, karma=karma)
json.dump(out, open(W + 'bloklar.json', 'w'), ensure_ascii=False, indent=1)
for b in bloklar: print('BLOK  ', b['ad'], b['gun'], b['spec'], b['n'], 'LP', b['lp_medyan'], b['lp_aralik'])
for b in disarida: print('DISARI', b['ad'], b['gun'], b['spec'], b['n'], 'LP', b['lp_medyan'])
for b in karma: print('KARMA ', b['ad'], b['gun'], [(s['ad'], s['n'], s['lp_medyan']) for s in b['segmentler']])
for c in atilan: print('ATILAN', c['gun'], c['uc'], c['a'], c['b'], c['n'])
print('BITTI', g, len(bloklar), 'blok')
