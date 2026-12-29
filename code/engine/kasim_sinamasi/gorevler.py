"""Kasım 2026 sınaması: görevler ve yollar (ortak tanımlar).

Dört yeni akıllı eğik görev, makaleden (16 blok) sonra uçuldu ve hiçbiri makalede kullanılmadı.
Ortam: LRF_UCUSLAR = oturum klasörlerinin kökü (2026-Matrice-4E/ucuslar), LRF_KASIM = çalışma kökü.
"""
import os
import pandas as pd

UCUSLAR = os.environ.get('LRF_UCUSLAR', r'E:\photogrametry\2026-Matrice-4E\ucuslar')
KOK = os.environ.get('LRF_KASIM', r'E:\photogrametry\2026-Matrice-4E\lrf-dem\kasim_sinamasi')

# ham: 01_ham klasörü okunacak oturumlar; pos: Terra POS (PPP, kamera tetikleme anları); terra: Terra projesi (AT ve SYM);
# nadir: POS'ta gimbal eğimi < -85 olan kare sayısı (denetim için)
GOREV = {
    'g5': dict(ad='Damsa D5 (18 ve 20 Kasım)', ham=['2026-11-18_damsa-gun5', '2026-11-20_damsa-gun5'],
               pos=r'2026-11-20_damsa-gun5\02_ppp\terra_pos\DAMSAGUN5_20261118-20_TERRA_POS_rapid_4175.txt',
               terra=r'2026-11-20_damsa-gun5\03_terra\damsa-gun-5', nadir=1459),
    'g6': dict(ad='Damsa D6 (20 Kasım)', ham=['2026-11-20_damsa-gun6'],
               pos=r'2026-11-20_damsa-gun6\02_ppp\terra_pos\DAMSAGUN6_20261120_TERRA_POS_rapid_2411.txt',
               terra=r'2026-11-20_damsa-gun6\03_terra\damsa-gun-6', nadir=830),
    'g7': dict(ad='Damsa D7 (25 Kasım)', ham=['2026-11-25_damsa-gun7'],
               pos=r'2026-11-25_damsa-gun7\02_ppp\terra_pos\DAMSAGUN7_20261125_TERRA_POS_rapid_3222.txt',
               terra=r'2026-11-25_damsa-gun7\03_terra\damsa-gun-7', nadir=1104),
    'kt': dict(ad='Karlık-Tağar (22 Kasım)', ham=['2026-11-22_karlik-tagar'],
               pos=r'2026-11-22_karlik-tagar\02_ppp\terra_pos\KARLIKTAGAR_20261122_TERRA_POS_rapid_2738.txt',
               terra=r'2026-11-22_karlik-tagar\03_terra\karlik-tagar', nadir=947),
}


def is_klasoru(g):
    """Görevin çalışma klasörü (sonu ayraçlı)."""
    return os.path.join(KOK, g, '')


def pos_oku(g):
    return pd.read_csv(os.path.join(UCUSLAR, GOREV[g]['pos']), header=None,
                       names=['dosya', 'lat', 'lon', 'h', 'yaw', 'pitch', 'roll', 'sh', 'sv'])
