"""Kasım sınaması: bütün işleri bağımlılık sırasıyla, en çok 3 eşzamanlı süreçle çalıştırır (yeniden başlatılabilir:
çıktısı olan iş atlanır). Uzun iş: ayrı konsol penceresinde başlatılır (kos.bat).
Kullanım: python kos.py [gorev ...]     (varsayılan: g6 kt g7 g5)
Bitince çalışma kökünde KOS_BITTI.txt yazar.
"""
import os, sys, json, time, subprocess, datetime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gorevler import KOK, is_klasoru

PY = sys.executable
BURASI = os.path.dirname(os.path.abspath(__file__))
DEPO = os.path.dirname(BURASI)
DM = os.path.join(DEPO, 'damsa_d1_d3_d4')       # makaledeki Damsa D1/D3/D4 betikleri, değişmeden
EN_COK = 3
GOREVLER = sys.argv[1:] or ['g6', 'kt', 'g7', 'g5']
os.makedirs(KOK, exist_ok=True)
GUNLUK = open(os.path.join(KOK, 'kos_gunluk.txt'), 'a', encoding='utf-8')


def yaz(*a):
    s = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S') + '  ' + ' '.join(str(x) for x in a)
    print(s, flush=True); GUNLUK.write(s + '\n'); GUNLUK.flush()


class Is:
    def __init__(self, ad, cmd, bitti, bag=(), env=None, cwd=None, sonra=None):
        self.ad, self.cmd, self.bitti, self.bag, self.env, self.cwd, self.sonra = ad, cmd, bitti, list(bag), env or {}, cwd, sonra
        self.durum = 'bekliyor'; self.p = None; self.t0 = None


isler = {}


def ekle(i):
    isler[i.ad] = i


def blok_isleri(g):
    """bloklar.json okununca her blok ve karma deneme için alt küme, üç senaryo ve kamera altı işleri."""
    W = is_klasoru(g); B = json.load(open(W + 'bloklar.json', encoding='utf-8'))
    for b in B['bloklar'] + B['karma']:
        H = os.path.join(W, 'bloklar', b['ad'], '')
        env = dict(LRF_IS=H, LRF_REF_DSM=W + 'ref_dsm_NO_1m.tif')
        a = f'{g}/{b["ad"]}/altkume'
        ekle(Is(a, [PY, os.path.join(DM, 'altkume_g.py'), W, H] + b['spec'], H + 'meta.csv', bag=[f'{g}/izler', f'{g}/bloklar']))
        for sen, arg in [('N', ['N']), ('NL', ['NL']), ('NL_b-0.1pct', ['NL', 'b=-0.001', 'etiket=NL_b-0.1pct'])]:
            ekle(Is(f'{g}/{b["ad"]}/{sen}', [PY, os.path.join(DM, 'calistir_dm.py')] + arg, H + f'sonuc_{sen}.json',
                    bag=[a, f'{g}/ref'], env=env, cwd=H))
        ekle(Is(f'{g}/{b["ad"]}/kamera_alti', [PY, os.path.join(DM, 'kamera_alti_dm.py')], H + 'kamera_alti.json', bag=[a, f'{g}/ref'], env=env, cwd=H))


for g in GOREVLER:
    W = is_klasoru(g); os.makedirs(W, exist_ok=True); envW = dict(LRF_IS=W)
    for p in range(3):
        ekle(Is(f'{g}/hazirla{p}', [PY, os.path.join(BURASI, 'hazirla.py'), g, str(p), '3'], W + 'nadir_meta_%02d.csv' % p))
    ekle(Is(f'{g}/ref', [PY, os.path.join(BURASI, 'ref_1m.py'), g], W + 'ref_dsm_NO_1m.tif'))
    ekle(Is(f'{g}/hazirlik', [PY, os.path.join(BURASI, 'hazirlik.py'), g], W + 'meta.csv', bag=[f'{g}/hazirla{p}' for p in range(3)]))
    ekle(Is(f'{g}/bloklar', [PY, os.path.join(BURASI, 'bloklar.py'), g], W + 'bloklar.json', bag=[f'{g}/hazirlik'],
            sonra=(lambda g=g: blok_isleri(g))))
    for p in range(3):
        ekle(Is(f'{g}/ozellik{p}', [PY, os.path.join(DM, 'ozellik.py'), str(p), '3'], W + 'ozellik_%d.bitti' % p,
                bag=[f'{g}/hazirla{q}' for q in range(3)], env=envW, cwd=W))
    for p in range(3):
        ekle(Is(f'{g}/esle{p}', [PY, os.path.join(DM, 'esle.py'), str(p), '3'], W + 'match_%d.npz' % p,
                bag=[f'{g}/hazirlik'] + [f'{g}/ozellik{q}' for q in range(3)], env=envW, cwd=W))
    ekle(Is(f'{g}/izler', [PY, os.path.join(DM, 'izler_dm.py')], W + 'obs.npz', bag=[f'{g}/esle{p}' for p in range(3)], env=envW, cwd=W))
    os.makedirs(W + 'feat', exist_ok=True)   # ozellik.py klasörü kendisi açmıyor

yaz('BASLADI', GOREVLER, 'is sayisi', len(isler))
calisan = []
while True:
    for i in list(calisan):
        rc = i.p.poll()
        if rc is None: continue
        calisan.remove(i); i.log.close(); sure = round(time.time() - i.t0)
        if rc == 0 and i.ad.endswith(tuple('ozellik%d' % p for p in range(3))):
            open(i.bitti, 'w').write('tamam\n')
        if rc == 0 and os.path.exists(i.bitti):
            i.durum = 'tamam'; yaz('TAMAM', i.ad, sure, 's')
            if i.sonra: i.sonra()
        else:
            i.durum = 'hata'; yaz('HATA', i.ad, 'rc', rc, sure, 's')
    for i in list(isler.values()):
        if i.durum != 'bekliyor': continue
        if os.path.exists(i.bitti):
            i.durum = 'tamam'; yaz('ATLANDI (cikti var)', i.ad)
            if i.sonra: i.sonra()
            continue
        if any(isler[b].durum == 'hata' or isler[b].durum == 'iptal' for b in i.bag if b in isler):
            i.durum = 'iptal'; yaz('IPTAL (bagimlilik hatali)', i.ad); continue
        if len(calisan) >= EN_COK or not all(b in isler and isler[b].durum == 'tamam' for b in i.bag): continue
        lg = os.path.join(KOK, 'log', i.ad.replace('/', '__') + '.txt'); os.makedirs(os.path.dirname(lg), exist_ok=True)
        if i.cwd: os.makedirs(i.cwd, exist_ok=True)
        env = dict(os.environ, PYTHONIOENCODING='utf-8', PYTHONUTF8='1', **i.env)
        i.log = open(lg, 'w', encoding='utf-8'); i.t0 = time.time()
        i.p = subprocess.Popen(i.cmd, stdout=i.log, stderr=subprocess.STDOUT, env=env, cwd=i.cwd)
        i.durum = 'calisiyor'; calisan.append(i); yaz('BASLADI', i.ad)
    if not calisan and not any(i.durum == 'bekliyor' and all(b in isler for b in i.bag) and
                               not any(isler[b].durum in ('hata', 'iptal') for b in i.bag) for i in isler.values()):
        break
    time.sleep(5)
ozet = {d: sorted(i.ad for i in isler.values() if i.durum == d) for d in ('tamam', 'hata', 'iptal', 'bekliyor')}
yaz('BITTI', {d: len(v) for d, v in ozet.items()})
open(os.path.join(KOK, 'KOS_BITTI.txt'), 'w', encoding='utf-8').write(json.dumps(ozet, ensure_ascii=False, indent=1))
