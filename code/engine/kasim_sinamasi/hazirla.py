"""Kasım sınaması: nadir kareleri ham uçuş klasörlerinden okur, XMP üst verisini CSV'ye yazar ve görüntüleri yarım
çözünürlükte img/ altına koyar. Kod çözme ve kayıt damsa_d1_d3_d4/hazirla_gun.py ile aynıdır (JPEG taslak kod çözme,
RGB, kalite 92); tek fark zip yerine doğrudan dosyaya yazılmasıdır.
Kullanım: python hazirla.py <gorev> <parca> <parca_sayisi>
"""
import os, re, io, sys, time, glob
import pandas as pd
from PIL import Image
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import GOREV, UCUSLAR, is_klasoru, pos_oku

g = sys.argv[1]; part, npart = int(sys.argv[2]), int(sys.argv[3])
W = is_klasoru(g); os.makedirs(W + 'img', exist_ok=True)
cikti = W + 'nadir_meta_%02d.csv' % part
if os.path.exists(cikti):
    print('zaten var', cikti); sys.exit()
P = pos_oku(g)
nad = sorted(P[P.pitch < -85].dosya)
assert len(nad) == GOREV[g]['nadir'], (len(nad), GOREV[g]['nadir'])
yol = {}
for s in GOREV[g]['ham']:
    for d in sorted(glob.glob(os.path.join(UCUSLAR, s, '01_ham', 'DJI_*'))):
        for f in os.listdir(d):
            if f.endswith('_V.JPG'): yol.setdefault(f, d)
eksik = [f for f in nad if f not in yol]
assert not eksik, ('ham dosyası bulunamayan nadir kare', len(eksik), eksik[:5])
keys = ['GpsLatitude', 'GpsLongitude', 'AbsoluteAltitude', 'RelativeAltitude', 'GimbalRollDegree', 'GimbalYawDegree', 'GimbalPitchDegree',
        'FlightRollDegree', 'FlightYawDegree', 'FlightPitchDegree', 'FlightXSpeed', 'FlightYSpeed', 'FlightZSpeed', 'UTCAtExposure', 'LRFStatus',
        'LRFTargetDistance', 'LRFTargetLon', 'LRFTargetLat', 'LRFTargetAlt', 'LRFTargetAbsAlt', 'DewarpFlag', 'DewarpData', 'CalibratedFocalLength',
        'RtkFlag', 'SensorTemperature', 'LensTemperature', 'LensPosition']


def xmp(raw):
    x = raw[:200000]; s = x.find(b'<x:xmpmeta'); e = x.find(b'</x:xmpmeta>'); xm = x[s:e].decode('utf8', 'ignore')
    r = {}
    for kk in keys:
        m = re.search(r'drone-dji:%s="([^"]*)"' % kk, xm); r[kk] = m.group(1) if m else ''
    return r


t0 = time.time(); rows = []
benim = nad[part::npart]
for n, f in enumerate(benim):
    raw = open(os.path.join(yol[f], f), 'rb').read()
    r = {'dosya': f, 'ucus': os.path.basename(yol[f])[:24]}; r.update(xmp(raw))
    im = Image.open(io.BytesIO(raw)); r['W0'], r['H0'] = im.size
    im.draft('RGB', (im.size[0] // 2, im.size[1] // 2)); im = im.convert('RGB'); r['W'], r['H'] = im.size
    im.save(W + 'img/' + f, 'JPEG', quality=92)
    rows.append(r)
    if n % 100 == 0: print(g, part, n, len(benim), round(time.time() - t0), 's', flush=True)
pd.DataFrame(rows).to_csv(cikti, index=False)
print('BITTI', g, part, len(rows), round(time.time() - t0), 's', flush=True)
