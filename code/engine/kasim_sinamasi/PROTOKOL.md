# Kasım 2026 kapalı sınaması: protokol ve önceden yazılmış tahminler

Yazıldığı an: 18 Aralık 2026, dört görevin hiçbirinde dengeleme çalıştırılmadan önce. Bu dosyanın OneDrive kopyası
(`Arastirma\LRF_DEM\04_Veri_ve_Sonuclar\kasim_sinamasi\PROTOKOL.md`) sürüm geçmişiyle zaman damgası taşır. Sonuçlar
görüldükten sonra bu dosyanın 1-6. bölümleri değiştirilmez; her sapma 7. bölüme tarihiyle eklenir.

## 1. Amaç

Makaledeki yöntem ve sayısal kararlar (16 blok, 14 Kasım 2026 sürümü) hiç değiştirilmeden, makaleden sonra uçulan dört
görevde sınanır: ölçek düzeltmeli LRF kısıtı (b = −0,001) yeni bloklarda da düşey sapmayı küçük tutuyor mu, odak uzaklığı
LensPosition doğrusunca önceden kestirilebiliyor mu, LRF ölçek hatası bir ay sonra aynı mı, uçuş içi odak değişimi
öngörülen basamağı üretiyor mu.

## 2. Veri

Dört görevin hiçbiri makalede ve makalenin kalibrasyonlarında kullanılmadı. Hepsi akıllı eğik görev (karelerin %34-35'i
nadir), hepsinin Terra nadir+eğik çözümü (AT ve SYM) ve PPP kamera konumları var.

| Görev | Oturum | Nadir kare | PPP (CSRS rapid + Galileo) |
| --- | --- | --- | --- |
| g5 Damsa D5 | 18 Kasım (4 uçuş) ve 20 Kasım (4 uçuş), tek Terra projesi | 420 + 1039 | 18 Kasım float (IAR %0); 20 Kasım IAR %27 |
| g6 Damsa D6 | 20 Kasım, 3 uçuş | 830 | IAR %85 |
| g7 Damsa D7 | 25 Kasım, 5 uçuş | 1104 | IAR %14 |
| kt Karlık-Tağar (yeni alan) | 22 Kasım, 4 uçuş | 947 | CSRS float; PRIDE ile sabitlenen çözümle 3,6-7,4 cm uyumlu |

Referans her görevin kendi Terra nadir+eğik SYM'si, 1 m'ye ortalanmış (`ref_1m.py`). Bağımsız yer kontrol noktası yok.

## 3. Blok kuralı (yalnız üst veriden, sonuçtan önce)

1. Nadir kare: POS gimbal eğimi < −85°.
2. Her uçuşta LensPosition değerleri sıralanır; ardışık iki değer arasında 3 adımdan büyük boşluk yeni küme başlatır.
   20 kareden az küme odak geçişi sayılır ve atılır. Kalan her küme bir birimdir.
3. Aynı gün uçulan birimler medyan LensPosition'a göre sıralanır; grubun en küçük medyanından en çok 2 adım uzaktaki
   birimler aynı gruba girer.
4. En az 150 nadir karelik grup bir bloktur; küçükler dışarıda kalır ve raporlanır.
5. İçinde en az 8 adımlık odak değişimi olan ve iki birimi de en az 40 kare olan uçuşlar ayrıca bütün olarak (tek iç
   yöneltme) çözülür: karma odak denemesi.

Kural, makaledeki D1, D3, D4 verisinde denendi (bu sınamanın sonuçlarına bakılmadan): D1 ve D3 blokları makaledekiyle
aynı çıktı, iki uçuş içi odak değişimi (D3 007, D4 004) bulundu; D4'te uçuşlar farklı gruplandı (002 + 004 LP30 + 005,
ayrıca 001), bu da aynı 2 adım ölçütüne uyuyor.

## 4. Sabit işlem

- Kod: depo `elestirmen/lrf_bundle_adjustment`, commit `2ef69a8` (`ba.py`, `damsa_d1_d3_d4/ozellik.py`, `esle.py`,
  `izler_dm.py`, `altkume_g.py`, `calistir_dm.py`, `degerlendir.py`, `kamera_alti_dm.py` değişmeden) ve bu klasördeki yeni
  betikler (SHA-256 ilk 16 hane): `gorevler.py` 7b7087e21876f67d, `hazirla.py` 8b9aee38d50c24c3, `hazirlik.py`
  af0ac77b7c54833d, `ref_1m.py` a2dfd23219dc7ce4, `bloklar.py` b4f342f656585094, `kos.py` ab98e2fb384a0e5d,
  `degerlendir_sinama.py` ff7a879f250abf7f.
- Ayarlar makaledeki gibi: yarım çözünürlük, RootSIFT 6000, 300 m eşleme yarıçapı, MAGSAC++, Terra AT başlangıcı ve iç
  yöneltmesi sabit poz iyileştirme; yeniden izdüşüm σ 0,7 px, GNSS σ 5/5/10 cm, LRF σ 0,15 m × √K, 60 px merkez yarıçapı,
  geçerli LRF = Normal ve hedef ofseti < 10 m, merkez derinlik std < 0,75 m; senaryolar N, NL (a = b = 0), NLb
  (b = −0,001, a = 0); kovaryans sönümlemesi 1e-9 (Damsa betikleriyle aynı). Değerlendirme: pürüzsüz yüzey (5 × 5 m std
  < 0,3 m), en az 3 gözlem, nokta − referans SYM medyanı.
- Fark: işlem bulutta değil bu bilgisayarda, yerel kütüphanelerle (opencv 4.13, numpy 2.3, scipy 1.16). Bağlama noktaları
  bu yüzden bulut işlemesinden birebir aynı olmaz; yöntem aynıdır.

## 5. Tahminler (P1-P6)

Bütün bloklar üzerinden, hiçbir blok sonuca bakılarak çıkarılmadan:

- **P1, ana tahmin.** Ölçek düzeltmeli LRF (NLb) ile her bloğun medyan düşey farkı |dz| ≤ 0,25 m ve ≤ 3,5 YÖA; yeni
  blokların NLb medyanlarının KOK'u ≤ 0,13 m; NLb KOK'u LRF'siz (N) KOK'tan küçük. (Makalede 16 blok: KOK 0,091 m, en büyük
  |dz| 0,16 m, 2,8 YÖA.)
- **P2.** Ham LRF (NL) medyanlarının en az %90'ı negatif; her blokta NLb − NL farkı +0,20 ile +0,40 m arasında.
- **P3, odak ilişkisi.** NLb odak uzaklığı, 16 bloğun doğrusuyla (f = 3697,08 + 0,7001 × LensPosition medyanı, piksel)
  önceden kestirilir: artıkların KOK'u ≤ 2,0 px ve hiçbir artık 4,0 px'i aşmaz.
- **P4.** Her blokta σ_f(N) / σ_f(NLb) ≥ 2.
- **P5, LRF ölçeğinin kararlılığı.** Kamera altı karşılaştırmasında (α = 0 varsayımıyla) blok β değerlerinin medyanı
  %0,06-0,13 arasında, her blok %0,03-0,16 arasında.
- **P6, uçuş içi odak değişimi.** Karma denemelerde (bölüm 3, madde 5) yüksek LensPosition'lı kesim, düşük olandan
  yukarıda çıkar ve aradaki basamak 0,7001 × ΔLP × derinlik / f tahmininin 0,5-1,5 katıdır.

Değerlendirme `degerlendir_sinama.py` ile yapılır; her tahmin tuttu ya da tutmadı diye raporlanır.

## 6. Raporlama

Bütün bloklar, dışarıda kalan gruplar ve atılan kümeler raporlanır. Bir görevde işlem başarısız olursa nedeni yazılır,
görev çıkarılmaz. Tutmayan tahmin makalede tutmadığı biçimde yazılır.

## 7. Sapmalar (sonuçlardan sonra, tarihli)

- 18 Aralık 2026, işlem sırası: zamanlayıcı D6 bloğunun dengelemesini öbür görevlerin hazırlığından sonraya koyduğu için
  D6'nın alt bloğu, üç senaryosu ve kamera altı karşılaştırması aynı betiklerle, aynı ayarlarla elle çalıştırıldı;
  zamanlayıcı bunları "çıktı var" diye atladı. Kod ve ayar farkı yok.
- 18 Aralık 2026, P6: blok kuralı (bölüm 3, madde 5) hiçbir uçuşu karma denemeye almadı. Uçuş içi odak değişimleri ya
  tek kare (Karlık-Tağar 001, D7 004) ya da 40 kareden kısa (Karlık-Tağar 004, LensPosition 34, 33 kare) kaldı.
  P6 bu veride sınanamadı.

## 8. Sonuçlar (18 Aralık 2026, `degerlendir_sinama.py`)

92 işin hepsi hatasız bitti; kural 8 blok kurdu (D5: 3, D6: 1, D7: 2, Karlık-Tağar: 2), iki küçük grup dışarıda kaldı
(D5 18 Kasım 003, 99 kare; 005, 134 kare).

| Blok | Kare | LP | YÖA (cm) | N (m) | NL (m) | NLb (m) | f NLb (px) | f artığı (px) | σ_f N / NLb | β kamera altı (%) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| D6 016+017+018 | 830 | 23 | 7,8 | −0,131 | −0,233 | +0,002 | 3712,9 | −0,3 | 2,2 | 0,071 |
| Karlık-Tağar 001+004 (LP 20-21) | 501 | 21 | 7,1 | −0,115 | −0,282 | −0,043 | 3710,9 | −0,9 | 3,0 | 0,083 |
| Karlık-Tağar 003+006 (LP 28) | 410 | 28 | 8,2 | −0,093 | −0,291 | −0,032 | 3716,5 | −0,2 | 2,8 | 0,092 |
| D7 001+002+004+008 | 855 | 32 | 8,3 | +0,080 | −0,292 | −0,023 | 3718,3 | −1,2 | 4,2 | 0,105 |
| D7 006 | 248 | 35 | 7,1 | −0,221 | −0,319 | −0,075 | 3721,1 | −0,5 | 3,1 | 0,119 |
| D5 18 Kasım 001+004 | 187 | 27 | 7,0 | +0,056 | −0,048 | +0,206 | 3716,8 | +0,8 | 6,0 | 0,003 |
| D5 20 Kasım 009+011 | 653 | 25 | 8,0 | −2,093 | −0,362 | −0,088 | 3716,1 | +1,5 | 3,7 | 0,087 |
| D5 20 Kasım 013+014 | 386 | 28 | 7,8 | −1,489 | −0,351 | −0,097 | 3719,3 | +2,6 | 3,2 | 0,079 |

- **P1 tuttu.** Her blokta |NLb| ≤ 0,25 m ve ≤ 3,5 YÖA (en büyük +0,206 m, 2,9 YÖA); NLb KOK 0,093 m (1,3 YÖA), N KOK
  0,915 m (11,5 YÖA). LRF'siz hata yine öngörülemez: D5 20 Kasım bloklarında −2,09 ve −1,49 m.
- **P2 tuttu.** Sekiz NL medyanının sekizi negatif; NLb − NL +0,235 ile +0,274 m.
- **P3 tuttu.** Artık KOK 1,24 px, en büyük 2,61 px. LensPosition 35'teki blok (16 bloğun aralığının dışında) −0,5 px.
- **P4 tuttu.** En küçük σ_f oranı 2,2.
- **P5 kısmen tuttu.** β medyanı %0,085 (tahmin %0,06-0,13); ama bir blok (D5 18 Kasım) %0,003 ile %0,03-0,16 aralığının
  dışında. Sonradan yapılan açıklama (tahminde yoktu): Terra iki günü tek projede dengelerken 18 Kasım kameralarını PPP
  yüksekliklerine göre medyan −0,16 m (uçuş 001 −0,18, 004 −0,15 m) kaydırmış; 20 Kasım'da ve öbür görevlerde bu fark
  ±2 cm. 18 Kasım PPP'si float (IAR %0). Referans SYM bu yüzden 18 Kasım kameralarından yaklaşık 0,2 m farklı bir yükseklik
  çerçevesinde; aynı blokta NLb farkı (+0,21 m) ve kamera altı farkı (−0,01 m, öbür bloklarda −0,21 ile −0,31) aynı yönde
  yaklaşık 0,2 m kaymış. LRF ortak GNSS yükseklik hatasını gideremez (makale, sınırlılıklar); bu blok bunun örneği.
- **P6 sınanamadı** (bölüm 7).

16 + 8 = 24 blok birlikte: N KOK 0,804 m (10,5 YÖA), NL 0,281 m, NLb 0,091 m (1,4 YÖA), NLb −0,16 ile +0,21 m; odak
doğrusu 0,698 ± 0,061 px/adım, r = 0,926 (LRF'siz r = 0,29).
