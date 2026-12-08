# H4_RAPOR: konum-öncelikli iki turlu stratejinin keşif simülasyonu

Tarih: 2026-12-08. Bileşen: H4. Ön kayıt: `KRITERLER_H4_2026-12-08.md` (SHA-256 66250e2f33af4207d8a93cd701680e2d58bc37b0b62d829ce7eb2ab2eb1ec965, `KRITERLER_H4_2026-12-08.sha256`, sonuçlardan önce yazıldı ve düzenlenmedi). Sapmalar ve eklemeler: `SAPMA_H4.md`. Kod: `D:\ISEF2\mcrc_v10\sim_h4.py`, `h4_tablolar.py`, `h4_konsantrasyon.py`, `test_h4.py`. Tüm çıktılar: `D:\ISEF2\Plan\Plan_v10\H4\`. Bu belge ekip içi mühendislik raporudur; yarışma raporu metni, araştırma planı, özgünlük ya da sonuç cümlesi değildir. Her şey keşif düzeyindedir; etiketleri açık keşif manzaralarında yapılmış bir simülasyondur, doğrulama değildir ve MCR-C hakkında bir şey kanıtlamaz.

## 1. Hüküm

Ön kayıtlı kuralları aynen uygulayınca sonuç şudur.

- S1 (c = 1): ÖLÜ. AmiE birleşikte üç bütçeden ikisinde nokta fark negatif (12-14 için -0,67, 8-18 için -1,29; 16-10 için +0,02).
- S1 (c = 2): ÖLÜ. AmiE birleşikte aynı biçimde iki bütçede negatif (-0,24 ve -1,17; 16-10 için +0,41).
- S2 (konum-öncelikli): BELİRSİZ. Nokta farklar iki yoğun enzimde de çoğunlukla pozitif (AmiE birleşik +0,85, +1,23, -0,25; GOase +0,76, +1,34, +0,60; sıra 12-14, 16-10, 8-18), ama konum-bootstrap alt %95 sınırı her hücrede sıfırın altında (AmiE birleşik -0,76, -0,56, -1,57; GOase -1,11, -0,92, -1,08). "Yardım eder" kuralı (en az iki bütçede nokta > 0 ve alt sınır > 0) sağlanmadı; kill kuralı da (iki bütçede nokta <= 0) sağlanmadı.
- Genel: hiçbir strateji KANDİDAT değil; üç strateji de ÖLÜ değil. Kurala göre genel hüküm "belirsiz". H4 bu iki yoğun manzarada ve bu menüde, 26 yuvalık pakette kanıtlanmış bir kazanç göstermedi; S1 biçimleri AmiE'de nokta olarak kaybettirdi, S2 çözülemeyen küçük bir olumlu eğilim gösterdi.

Bunun ne olduğu ve ne olmadığı. Yalnız iki yoğun enzim vardır (AmiE tek enzim, üç okuması bağımlıdır; GOase ikinci), bu yüzden hangi hüküm çıkarsa çıksın yalnız keşif kanıtıdır. "Öldü" hükmü yalnız bu iki manzara ve bu menü içindir. Seçim kuralının kendi varyansı bootstrap'e girmediğinden aralıklar gerçekte olduğundan dar olabilir; yani S2'nin alt sınırlarının negatif çıkması, kuralın sınırın içinde bile belirsiz kaldığı anlamına gelir, daha az değil.

## 2. Ne yapıldı

Her tekrarda (R = 200) aday evreninin konumlarının rastgele yüzde 50'si alınır (D bileşenindeki alt havuz mantığı), eşitlikler rastgele bozulur ve beş strateji (S0, S1c1, S1c2, S2, S3) aynı alt havuz ve aynı eşitlik vektörü üzerinde çalışır; AmiE'nin üç okuması ve DR duyarlılığı aynı konum alt havuzunu paylaşır. Bütçeler (12,14), (16,10), (8,18) ve duyarlılık (24,16). Birincil metrik: tur 2 sonunda bulunan iyileştirici sayısı; fark S0'a göre eşleşmiş. Belirsizlik: konum bloğu bootstrap (2000 çekim, konumlar yerine koyarak, tohum crc32), konum başına ortalanmış eşleşmiş fark katkıları üzerinden. Bu bootstrap seçim kuralını yeniden çalıştırmaz (bkz. sınırlar). Kurallar, iyileştirici tanımları ve sayısal eşikler ön kayıt belgesindedir ve burada tekrar edilmez. Ek olarak ön kayıtta olmayan, açıkça POST HOC etiketli bir tanılama yapıldı (etiket kullanmayan eşdeğer stratejiler S1n1, S1n2, S2n; SAPMA_H4 madde 1).

Manzaralar ve iyileştirici sayıları: AmiE ACT 88, PR 120, IB 483 iyileştirici (zeta > 0,15; taban oranları 0,014, 0,019, 0,078; konum başına 18,3-18,4 ölçülmüş varyant; 341 konum); GOase 264 iyileştirici (ratio >= 1,0; taban oranı 0,039; konum başına 19,0; 352 konum); ratio >= 1,5 yalnız 4 (betimsel). Seyrek karşıt paneller (ratio >= 1,5): PafA 96, SrIRED 81, PcIRED 83, BglB 53 iyileştirici; konum başına 1,9, 4,2, 2,6, 2,8 varyant.

## 3. Yoğun manzaralarda sonuçlar (kurala giren)

**Tablo A. Ortalama bulunan iyileştirici (tur 2 sonu, R=200) ve tur 1'de en az bir isabet olasılığı, yoğun manzaralar, toplam 26**

| manzara | strateji | 12-14 | 16-10 | 8-18 |
|---|---|---|---|---|
| AmiE birleşik | S0 | 4.82 (P1>=1: 0.97) | 4.82 (P1>=1: 0.98) | 4.82 (P1>=1: 0.96) |
| AmiE birleşik | S1c1 | 4.16 (P1>=1: 0.96) | 4.84 (P1>=1: 0.98) | 3.53 (P1>=1: 0.94) |
| AmiE birleşik | S1c2 | 4.58 (P1>=1: 0.98) | 5.24 (P1>=1: 1.00) | 3.65 (P1>=1: 0.97) |
| AmiE birleşik | S2 | 5.67 (P1>=1: 0.99) | 6.05 (P1>=1: 0.99) | 4.58 (P1>=1: 0.99) |
| AmiE birleşik | S3 | 2.62 (P1>=1: 0.46) | 2.64 (P1>=1: 0.56) | 2.47 (P1>=1: 0.35) |
| AmiE ACT | S0 | 6.25 (P1>=1: 1.00) | 6.25 (P1>=1: 1.00) | 6.25 (P1>=1: 1.00) |
| AmiE ACT | S1c1 | 4.83 (P1>=1: 0.98) | 5.13 (P1>=1: 0.99) | 4.35 (P1>=1: 0.97) |
| AmiE ACT | S1c2 | 5.87 (P1>=1: 1.00) | 6.66 (P1>=1: 1.00) | 4.67 (P1>=1: 1.00) |
| AmiE ACT | S2 | 6.51 (P1>=1: 0.99) | 6.84 (P1>=1: 1.00) | 5.80 (P1>=1: 0.99) |
| AmiE ACT | S3 | 1.36 (P1>=1: 0.35) | 1.59 (P1>=1: 0.46) | 1.36 (P1>=1: 0.26) |
| AmiE PR | S0 | 4.92 (P1>=1: 0.98) | 4.92 (P1>=1: 0.99) | 4.92 (P1>=1: 0.98) |
| AmiE PR | S1c1 | 4.30 (P1>=1: 0.95) | 5.12 (P1>=1: 0.97) | 3.67 (P1>=1: 0.94) |
| AmiE PR | S1c2 | 5.15 (P1>=1: 0.98) | 5.96 (P1>=1: 0.99) | 4.09 (P1>=1: 0.98) |
| AmiE PR | S2 | 6.32 (P1>=1: 0.98) | 6.57 (P1>=1: 0.98) | 5.05 (P1>=1: 0.98) |
| AmiE PR | S3 | 1.31 (P1>=1: 0.39) | 1.46 (P1>=1: 0.50) | 1.29 (P1>=1: 0.28) |
| AmiE IB | S0 | 3.29 (P1>=1: 0.94) | 3.29 (P1>=1: 0.96) | 3.29 (P1>=1: 0.92) |
| AmiE IB | S1c1 | 3.34 (P1>=1: 0.94) | 4.26 (P1>=1: 0.97) | 2.56 (P1>=1: 0.91) |
| AmiE IB | S1c2 | 2.73 (P1>=1: 0.97) | 3.08 (P1>=1: 1.00) | 2.21 (P1>=1: 0.94) |
| AmiE IB | S2 | 4.18 (P1>=1: 1.00) | 4.75 (P1>=1: 1.00) | 2.88 (P1>=1: 0.99) |
| AmiE IB | S3 | 5.18 (P1>=1: 0.63) | 4.87 (P1>=1: 0.73) | 4.76 (P1>=1: 0.51) |
| GOase (>=1,0) | S0 | 3.30 (P1>=1: 0.80) | 3.30 (P1>=1: 0.88) | 3.30 (P1>=1: 0.68) |
| GOase (>=1,0) | S1c1 | 3.63 (P1>=1: 0.91) | 5.04 (P1>=1: 0.98) | 2.87 (P1>=1: 0.77) |
| GOase (>=1,0) | S1c2 | 3.48 (P1>=1: 0.90) | 4.27 (P1>=1: 0.94) | 3.54 (P1>=1: 0.80) |
| GOase (>=1,0) | S2 | 4.06 (P1>=1: 0.88) | 4.64 (P1>=1: 0.95) | 3.90 (P1>=1: 0.82) |
| GOase (>=1,0) | S3 | 3.35 (P1>=1: 0.59) | 3.42 (P1>=1: 0.69) | 3.25 (P1>=1: 0.47) |

S0 (açgözlü) ortalama bulunan sayısı AmiE birleşikte 4,82 (ACT 6,25; PR 4,92; IB 3,29), GOase'de 3,30'dur (26 yuvadan). Tur 1'de en az bir isabet olasılığı AmiE'de 0,94-1,00, GOase'de 0,68-0,98'dir; bu yüzden koşullu fark koşulsuza çok yakındır (D bileşeninde de aynı durumdu).

**Tablo B. Koşulsuz eşleşmiş fark (strateji eksi S0), nokta [konum-bootstrap %95 aralığı], yoğun manzaralar, toplam 26**

| manzara | strateji | (k1-k2) 12-14 | (k1-k2) 16-10 | (k1-k2) 8-18 |
|---|---|---|---|---|
| AmiE birleşik | S1c1 | -0.67 [-2.61; 1.09] | 0.02 [-2.45; 2.82] | -1.29 [-2.98; -0.01] |
| AmiE birleşik | S1c2 | -0.24 [-0.58; 0.07] | 0.41 [-0.09; 1.21] | -1.17 [-2.42; -0.31] |
| AmiE birleşik | S2 | 0.85 [-0.76; 2.68] | 1.23 [-0.56; 3.29] | -0.25 [-1.57; 1.19] |
| AmiE birleşik | S3 | -2.20 [-5.94; 0.83] | -2.18 [-5.95; 0.78] | -2.35 [-6.07; 0.63] |
| AmiE ACT | S1c1 | -1.43 [-3.81; 0.39] | -1.12 [-3.60; 0.96] | -1.91 [-4.23; -0.10] |
| AmiE ACT | S1c2 | -0.39 [-0.83; -0.05] | 0.41 [-0.28; 1.50] | -1.59 [-3.26; -0.31] |
| AmiE ACT | S2 | 0.25 [-2.09; 2.65] | 0.58 [-1.88; 3.01] | -0.45 [-2.75; 1.94] |
| AmiE ACT | S3 | -4.90 [-9.81; -0.87] | -4.66 [-9.59; -0.57] | -4.89 [-9.79; -0.90] |
| AmiE PR | S1c1 | -0.62 [-3.19; 1.66] | 0.19 [-2.97; 3.75] | -1.26 [-3.63; 0.57] |
| AmiE PR | S1c2 | 0.23 [-0.25; 0.90] | 1.04 [-0.01; 2.69] | -0.83 [-2.48; 0.29] |
| AmiE PR | S2 | 1.39 [-0.86; 4.36] | 1.65 [-0.63; 4.14] | 0.12 [-1.90; 2.51] |
| AmiE PR | S3 | -3.62 [-8.06; -0.08] | -3.47 [-7.87; 0.06] | -3.63 [-8.08; -0.10] |
| AmiE IB | S1c1 | 0.05 [-2.15; 2.39] | 0.97 [-1.89; 4.60] | -0.72 [-2.53; 0.86] |
| AmiE IB | S1c2 | -0.56 [-1.35; 0.16] | -0.21 [-0.73; 0.26] | -1.08 [-2.14; -0.23] |
| AmiE IB | S2 | 0.90 [-0.54; 2.95] | 1.47 [-0.39; 4.38] | -0.41 [-1.44; 0.79] |
| AmiE IB | S3 | 1.90 [-1.05; 4.67] | 1.59 [-1.22; 4.13] | 1.48 [-1.41; 4.19] |
| GOase (>=1,0) | S1c1 | 0.33 [-3.45; 3.54] | 1.74 [-2.75; 6.88] | -0.43 [-4.05; 2.47] |
| GOase (>=1,0) | S1c2 | 0.18 [-0.60; 1.38] | 0.97 [0.04; 2.36] | 0.25 [-0.82; 1.85] |
| GOase (>=1,0) | S2 | 0.76 [-1.11; 2.85] | 1.34 [-0.92; 4.28] | 0.60 [-1.08; 2.30] |
| GOase (>=1,0) | S3 | 0.04 [-3.83; 2.97] | 0.12 [-3.70; 3.08] | -0.06 [-4.01; 2.87] |

**Tablo C. Tur-1-isabet-koşullu eşleşmiş fark [aralık], yoğun manzaralar, toplam 26**

| manzara | strateji | (k1-k2) 12-14 | (k1-k2) 16-10 | (k1-k2) 8-18 |
|---|---|---|---|---|
| AmiE birleşik | S1c1 | -0.68 [-2.66; 1.10] | 0.04 [-2.45; 2.92] | -1.36 [-3.03; -0.08] |
| AmiE birleşik | S1c2 | -0.25 [-0.60; 0.07] | 0.42 [-0.09; 1.22] | -1.21 [-2.48; -0.33] |
| AmiE birleşik | S2 | 0.85 [-0.77; 2.69] | 1.24 [-0.56; 3.31] | -0.26 [-1.60; 1.21] |
| AmiE birleşik | S3 | -0.73 [-4.62; 2.60] | -0.97 [-4.77; 2.22] | -0.33 [-4.24; 3.23] |
| AmiE ACT | S1c1 | -1.47 [-3.87; 0.35] | -1.13 [-3.59; 0.93] | -1.95 [-4.27; -0.15] |
| AmiE ACT | S1c2 | -0.39 [-0.83; -0.05] | 0.41 [-0.28; 1.50] | -1.59 [-3.26; -0.31] |
| AmiE ACT | S2 | 0.25 [-2.09; 2.66] | 0.58 [-1.88; 3.01] | -0.46 [-2.76; 1.96] |
| AmiE ACT | S3 | -3.47 [-8.36; 0.69] | -3.36 [-8.31; 0.89] | -2.98 [-8.08; 1.54] |
| AmiE PR | S1c1 | -0.65 [-3.21; 1.69] | 0.21 [-2.97; 3.84] | -1.34 [-3.72; 0.56] |
| AmiE PR | S1c2 | 0.23 [-0.25; 0.92] | 1.05 [-0.01; 2.72] | -0.86 [-2.54; 0.29] |
| AmiE PR | S2 | 1.41 [-0.91; 4.43] | 1.67 [-0.63; 4.20] | 0.12 [-1.94; 2.58] |
| AmiE PR | S3 | -2.72 [-7.41; 1.14] | -2.48 [-6.94; 1.21] | -2.30 [-7.09; 1.90] |
| AmiE IB | S1c1 | 0.06 [-2.17; 2.54] | 1.04 [-1.87; 4.75] | -0.77 [-2.65; 0.90] |
| AmiE IB | S1c2 | -0.58 [-1.41; 0.15] | -0.21 [-0.73; 0.26] | -1.18 [-2.32; -0.27] |
| AmiE IB | S2 | 0.90 [-0.54; 2.95] | 1.47 [-0.39; 4.38] | -0.43 [-1.48; 0.80] |
| AmiE IB | S3 | 3.99 [0.56; 7.43] | 2.93 [-0.24; 5.89] | 4.30 [0.59; 7.94] |
| GOase (>=1,0) | S1c1 | 0.25 [-3.69; 3.53] | 1.77 [-2.76; 7.00] | -0.81 [-4.55; 2.69] |
| GOase (>=1,0) | S1c2 | 0.02 [-0.91; 1.44] | 0.94 [-0.01; 2.35] | -0.11 [-1.58; 2.04] |
| GOase (>=1,0) | S2 | 0.57 [-1.38; 2.74] | 1.32 [-0.99; 4.32] | 0.27 [-1.52; 2.27] |
| GOase (>=1,0) | S3 | 1.73 [-2.25; 5.02] | 1.47 [-2.39; 4.65] | 2.14 [-1.94; 5.65] |

**Tablo I. Karar kuralı (üç bütçe sırası 12-14 / 16-10 / 8-18)**

| strateji | manzara | nokta farklar | alt %95 sınır | yardım eder | nokta<=0 bütçe sayısı | kill | tutarlılık (AmiE: >=2 okuma pozitif) |
|---|---|---|---|---|---|---|---|
| S1c1 | AmiE birleşik | -0.67 / 0.02 / -1.29 | -2.61 / -2.45 / -2.98 | False | 2 | True | [False, True, False] |
| S1c1 | GOase | 0.33 / 1.74 / -0.43 | -3.45 / -2.75 / -4.05 | False | 1 | False | - |
| S1c1 | **hüküm** |  |  |  |  |  | OLU |
| S1c2 | AmiE birleşik | -0.24 / 0.41 / -1.17 | -0.58 / -0.09 / -2.42 | False | 2 | True | [False, True, False] |
| S1c2 | GOase | 0.18 / 0.97 / 0.25 | -0.60 / 0.04 / -0.82 | False | 0 | False | - |
| S1c2 | **hüküm** |  |  |  |  |  | OLU |
| S2 | AmiE birleşik | 0.85 / 1.23 / -0.25 | -0.76 / -0.56 / -1.57 | False | 1 | False | [True, True, False] |
| S2 | GOase | 0.76 / 1.34 / 0.60 | -1.11 / -0.92 / -1.08 | False | 0 | False | - |
| S2 | **hüküm** |  |  |  |  |  | BELIRSIZ |

Genel hüküm: **belirsiz**

Bonferroni duyarlılığı (üç strateji için yüzde 1,67 yüzdeliği, `h4_hucreler.csv` içinde `lo_bonf`) alt sınırları daha da aşağı çeker; hiçbir hücreyi kurtarmaz. Yalnız toplam 40 duyarlılığında (aşağıda) tek bir hücrenin alt sınırı sıfırın üstündedir.

### 3.1 Duyarlılıklar (kurala girmez)

**Tablo D. Duyarlılık: toplam 40 (24,16), birincil iyileştirici**

| manzara | strateji | (k1-k2) 24-16 |
|---|---|---|
| AmiE birleşik | S1c1 | 0.70 [-3.15; 4.84] |
| AmiE birleşik | S1c2 | 0.81 [-0.63; 3.03] |
| AmiE birleşik | S2 | 1.65 [-0.77; 4.49] |
| AmiE birleşik | S3 | -2.73 [-7.12; 1.09] |
| AmiE ACT | S1c1 | 0.97 [-4.13; 6.91] |
| AmiE ACT | S1c2 | 0.57 [-0.15; 1.59] |
| AmiE ACT | S2 | 1.46 [-1.56; 5.73] |
| AmiE ACT | S3 | -5.35 [-10.72; -0.87] |
| AmiE PR | S1c1 | 0.26 [-4.02; 4.58] |
| AmiE PR | S1c2 | 1.09 [-0.59; 3.42] |
| AmiE PR | S2 | 1.14 [-1.31; 3.74] |
| AmiE PR | S3 | -4.86 [-10.45; -0.32] |
| AmiE IB | S1c1 | 0.89 [-3.06; 5.63] |
| AmiE IB | S1c2 | 0.76 [-2.37; 4.82] |
| AmiE IB | S2 | 2.35 [-1.47; 7.23] |
| AmiE IB | S3 | 2.02 [-2.19; 6.11] |
| GOase (>=1,0) | S1c1 | 2.33 [-2.74; 8.50] |
| GOase (>=1,0) | S1c2 | 2.31 [0.03; 6.70] |
| GOase (>=1,0) | S2 | 2.57 [-0.76; 7.54] |
| GOase (>=1,0) | S3 | 0.05 [-4.15; 3.80] |

Toplam 40 (24,16) bütçesinde nokta farklar çoğunlukla pozitiftir (AmiE birleşik S2 +1,65; GOase S1c2 +2,31, S2 +2,57); tek alt sınırı sıfırın üstünde olan hücre GOase S1c2'dir ([0,03; 6,70]); AmiE birleşikte hiçbir strateji için alt sınır sıfırın üstünde değildir. Daha büyük bütçe ve daha çok tur-2 yuvası fark büyüklüğünü artırır ama belirsizliği de artırır.

**Tablo E. Duyarlılık: DR iyileştirici (AmiE) ve GOase >=1,5 (betimsel), toplam 26**

| manzara | strateji | (k1-k2) 12-14 | (k1-k2) 16-10 | (k1-k2) 8-18 |
|---|---|---|---|---|
| AmiE birleşik DR | S1c1 | -0.32 [-2.04; 1.35] | 0.33 [-1.91; 3.04] | -0.69 [-2.21; 0.57] |
| AmiE birleşik DR | S1c2 | 0.27 [-0.05; 0.69] | 0.92 [0.18; 1.98] | -0.39 [-1.44; 0.40] |
| AmiE birleşik DR | S2 | 1.39 [-0.42; 3.51] | 1.66 [-0.30; 3.97] | 0.74 [-0.68; 2.41] |
| AmiE birleşik DR | S3 | -1.78 [-4.92; 0.87] | -1.74 [-4.86; 0.85] | -1.92 [-5.08; 0.71] |
| AmiE ACT DR | S1c1 | -1.60 [-3.98; 0.18] | -1.33 [-3.70; 0.54] | -1.93 [-4.25; -0.13] |
| AmiE ACT DR | S1c2 | -0.42 [-0.92; -0.05] | 0.38 [-0.38; 1.50] | -1.59 [-3.25; -0.30] |
| AmiE ACT DR | S2 | 0.08 [-2.15; 2.57] | 0.45 [-1.92; 2.81] | -0.48 [-2.79; 1.94] |
| AmiE ACT DR | S3 | -5.04 [-9.90; -1.05] | -4.83 [-9.75; -0.76] | -5.01 [-9.89; -1.01] |
| AmiE PR DR | S1c1 | -1.00 [-3.44; 0.95] | -0.51 [-3.13; 1.95] | -1.34 [-3.68; 0.54] |
| AmiE PR DR | S1c2 | 0.18 [-0.37; 0.90] | 0.97 [-0.07; 2.64] | -0.82 [-2.45; 0.30] |
| AmiE PR DR | S2 | 1.13 [-0.99; 4.02] | 1.29 [-0.76; 3.63] | 0.08 [-1.95; 2.43] |
| AmiE PR DR | S3 | -3.70 [-8.15; -0.18] | -3.59 [-8.02; -0.10] | -3.69 [-8.13; -0.17] |
| AmiE IB DR | S1c1 | 1.65 [-0.56; 4.64] | 2.83 [-0.45; 7.81] | 1.22 [-0.47; 3.46] |
| AmiE IB DR | S1c2 | 1.06 [0.11; 2.34] | 1.41 [0.21; 3.07] | 1.22 [0.24; 2.49] |
| AmiE IB DR | S2 | 2.95 [0.33; 6.74] | 3.22 [0.32; 7.65] | 2.61 [0.67; 5.34] |
| AmiE IB DR | S3 | 3.41 [1.24; 5.48] | 3.19 [1.11; 5.18] | 2.96 [0.88; 4.97] |
| GOase (>=1,5; K=4) | S1c1 | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| GOase (>=1,5; K=4) | S1c2 | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| GOase (>=1,5; K=4) | S2 | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| GOase (>=1,5; K=4) | S3 | 0.08 [0.00; 0.22] | 0.08 [0.00; 0.22] | 0.08 [0.00; 0.22] |

DR iyileştirici (iki tekrarın ikisinde de) tanımıyla AmiE birleşikte S2 farkları üç bütçede de pozitiftir (+1,39, +1,66, +0,74) ama alt sınırlar yine sıfırın altındadır; IB okumasında DR ile S2 aralıkları sıfırın üstüne çıkar (örneğin 12-14 için +2,95, [0,33; 6,74]), ACT ve PR okumalarında çıkmaz. GOase >= 1,5 (K = 4) için yalnız betimsel: S1 ve S2 stratejileri için fark 0,00 (yuvarlama), S3 için 0,08; bu kadar az pozitifle yorum yapılamaz.

### 3.2 Fark nereden geliyor: tur 1 maliyeti ve tur 2 kazancı

**Tablo L. Fark ayrışımı (strateji eksi S0, eşleşmiş ortalama): tur 1 isabet farkı, tur 2 isabet farkı, toplam**

| manzara | bütçe | strateji | tur 1 farkı | tur 2 farkı | toplam |
|---|---|---|---|---|---|
| ACT | 8-18 | S1c1 | -1.15 | -0.76 | -1.91 |
| ACT | 8-18 | S1c2 | 0.17 | -1.76 | -1.59 |
| ACT | 8-18 | S2 | 0.07 | -0.52 | -0.46 |
| ACT | 8-18 | S3 | -3.44 | -1.45 | -4.89 |
| ACT | 12-14 | S1c1 | -2.21 | 0.78 | -1.43 |
| ACT | 12-14 | S1c2 | -0.17 | -0.21 | -0.39 |
| ACT | 12-14 | S2 | -0.63 | 0.89 | 0.26 |
| ACT | 12-14 | S3 | -4.54 | -0.35 | -4.89 |
| ACT | 16-10 | S1c1 | -2.33 | 1.22 | -1.12 |
| ACT | 16-10 | S1c2 | -0.26 | 0.66 | 0.41 |
| ACT | 16-10 | S2 | -0.57 | 1.16 | 0.58 |
| ACT | 16-10 | S3 | -4.82 | 0.15 | -4.66 |
| PR | 8-18 | S1c1 | -0.68 | -0.58 | -1.26 |
| PR | 8-18 | S1c2 | 0.05 | -0.89 | -0.83 |
| PR | 8-18 | S2 | -0.17 | 0.30 | 0.12 |
| PR | 8-18 | S3 | -1.99 | -1.65 | -3.63 |
| PR | 12-14 | S1c1 | -1.24 | 0.61 | -0.62 |
| PR | 12-14 | S1c2 | -0.25 | 0.47 | 0.23 |
| PR | 12-14 | S2 | -0.26 | 1.65 | 1.40 |
| PR | 12-14 | S3 | -2.58 | -1.04 | -3.62 |
| PR | 16-10 | S1c1 | -1.27 | 1.46 | 0.19 |
| PR | 16-10 | S1c2 | -0.36 | 1.41 | 1.04 |
| PR | 16-10 | S2 | -0.18 | 1.82 | 1.65 |
| PR | 16-10 | S3 | -2.87 | -0.60 | -3.47 |
| IB | 8-18 | S1c1 | -0.14 | -0.58 | -0.72 |
| IB | 8-18 | S1c2 | 0.06 | -1.14 | -1.08 |
| IB | 8-18 | S2 | 0.19 | -0.60 | -0.41 |
| IB | 8-18 | S3 | -0.73 | 2.21 | 1.48 |
| IB | 12-14 | S1c1 | -0.03 | 0.08 | 0.06 |
| IB | 12-14 | S1c2 | 0.21 | -0.77 | -0.56 |
| IB | 12-14 | S2 | 0.99 | -0.10 | 0.90 |
| IB | 12-14 | S3 | -0.56 | 2.46 | 1.90 |
| IB | 16-10 | S1c1 | 0.49 | 0.48 | 0.97 |
| IB | 16-10 | S1c2 | 0.38 | -0.58 | -0.20 |
| IB | 16-10 | S2 | 1.66 | -0.18 | 1.47 |
| IB | 16-10 | S3 | -0.41 | 2.00 | 1.58 |
| GOase | 8-18 | S1c1 | 0.02 | -0.45 | -0.43 |
| GOase | 8-18 | S1c2 | 0.14 | 0.10 | 0.24 |
| GOase | 8-18 | S2 | 0.23 | 0.37 | 0.60 |
| GOase | 8-18 | S3 | -0.24 | 0.19 | -0.06 |
| GOase | 12-14 | S1c1 | 0.16 | 0.17 | 0.33 |
| GOase | 12-14 | S1c2 | 0.01 | 0.18 | 0.18 |
| GOase | 12-14 | S2 | 0.01 | 0.76 | 0.76 |
| GOase | 12-14 | S3 | -0.49 | 0.54 | 0.04 |
| GOase | 16-10 | S1c1 | 0.56 | 1.19 | 1.75 |
| GOase | 16-10 | S1c2 | 0.06 | 0.92 | 0.97 |
| GOase | 16-10 | S2 | 0.14 | 1.21 | 1.34 |
| GOase | 16-10 | S3 | -0.81 | 0.94 | 0.12 |
| PafA | 8-18 | S1c1 | 0.33 | -0.29 | 0.04 |
| PafA | 8-18 | S1c2 | 0.00 | -0.30 | -0.30 |
| PafA | 8-18 | S2 | -1.39 | -0.54 | -1.93 |
| PafA | 8-18 | S3 | -1.65 | -1.60 | -3.25 |
| PafA | 12-14 | S1c1 | 0.26 | -0.33 | -0.07 |
| PafA | 12-14 | S1c2 | 0.00 | -0.41 | -0.41 |
| PafA | 12-14 | S2 | -1.77 | -0.15 | -1.93 |
| PafA | 12-14 | S3 | -2.12 | -1.12 | -3.25 |
| PafA | 16-10 | S1c1 | 0.41 | -0.67 | -0.26 |
| PafA | 16-10 | S1c2 | 0.00 | -0.56 | -0.56 |
| PafA | 16-10 | S2 | -1.88 | -0.05 | -1.93 |
| PafA | 16-10 | S3 | -2.46 | -0.79 | -3.25 |
| SrIRED | 8-18 | S1c1 | -0.01 | 0.82 | 0.82 |
| SrIRED | 8-18 | S1c2 | 0.00 | 1.15 | 1.15 |
| SrIRED | 8-18 | S2 | 0.28 | -0.20 | 0.09 |
| SrIRED | 8-18 | S3 | -0.10 | -1.32 | -1.42 |
| SrIRED | 12-14 | S1c1 | -0.03 | 0.94 | 0.92 |
| SrIRED | 12-14 | S1c2 | 0.00 | 1.15 | 1.15 |
| SrIRED | 12-14 | S2 | -0.09 | 0.23 | 0.14 |
| SrIRED | 12-14 | S3 | -0.53 | -0.91 | -1.43 |
| SrIRED | 16-10 | S1c1 | -0.23 | 0.85 | 0.61 |
| SrIRED | 16-10 | S1c2 | 0.00 | 0.73 | 0.73 |
| SrIRED | 16-10 | S2 | -0.34 | 0.60 | 0.26 |
| SrIRED | 16-10 | S3 | -1.25 | -0.15 | -1.40 |
| PcIRED | 8-18 | S1c1 | 0.02 | 0.33 | 0.35 |
| PcIRED | 8-18 | S1c2 | 0.00 | 0.19 | 0.19 |
| PcIRED | 8-18 | S2 | 0.52 | 2.38 | 2.90 |
| PcIRED | 8-18 | S3 | -0.98 | -0.48 | -1.47 |
| PcIRED | 12-14 | S1c1 | 0.18 | 0.68 | 0.86 |
| PcIRED | 12-14 | S1c2 | 0.00 | 0.55 | 0.55 |
| PcIRED | 12-14 | S2 | 1.50 | 1.31 | 2.81 |
| PcIRED | 12-14 | S3 | -0.89 | -0.56 | -1.45 |
| PcIRED | 16-10 | S1c1 | 0.25 | 0.47 | 0.71 |
| PcIRED | 16-10 | S1c2 | 0.00 | 0.66 | 0.66 |
| PcIRED | 16-10 | S2 | 1.95 | 0.62 | 2.56 |
| PcIRED | 16-10 | S3 | -1.10 | -0.35 | -1.46 |
| BglB | 8-18 | S1c1 | 0.53 | 1.20 | 1.73 |
| BglB | 8-18 | S1c2 | 0.15 | 0.98 | 1.14 |
| BglB | 8-18 | S2 | -1.42 | 1.49 | 0.07 |
| BglB | 8-18 | S3 | -1.05 | -0.73 | -1.78 |
| BglB | 12-14 | S1c1 | 0.70 | 0.96 | 1.67 |
| BglB | 12-14 | S1c2 | 0.49 | 0.43 | 0.93 |
| BglB | 12-14 | S2 | -1.08 | 0.87 | -0.21 |
| BglB | 12-14 | S3 | -1.11 | -0.70 | -1.81 |
| BglB | 16-10 | S1c1 | 1.01 | 0.72 | 1.74 |
| BglB | 16-10 | S1c2 | 0.58 | 0.31 | 0.90 |
| BglB | 16-10 | S2 | -0.49 | -0.01 | -0.50 |
| BglB | 16-10 | S3 | -1.17 | -0.68 | -1.84 |

Yoğun manzaralarda S1'in kaybı büyük ölçüde tur 1'de oluşur: zs_rank'in en yüksek ilk 12 varyantı ortalama yalnız 6,1-6,6 ayrık konumda yer alır (ilk 26 için 11,2-13,0; seyrek panellerde 22-23, BglB'de 15,9; `h4_konsantrasyon.json`), yani konum başına bir varyant sınırı en iyi sıralı varyantların yaklaşık yarısını daha düşük sıralılarla değiştirir. ACT 12-14'te S1c1 için tur 1 farkı -2,21, tur 2 farkı +0,78'dir; S2'de tur 1 maliyeti daha küçüktür (-0,63) ve tur 2 kazancı +0,89'dur, net +0,26. PR'de S2 12-14 için tur 1 -0,26, tur 2 +1,65, net +1,40. Kardeş yuvalarının isabet oranı, 12-14 ve 16-10 bütçelerinde S1c1 için S0'ın aynı sayıdaki tur-2 yuvalarının isabet oranından yüksektir (12-14: ACT 0,143 ve S0 0,088; PR 0,178 ve 0,132; GOase 0,139 ve 0,130; IB 0,106 ve 0,101; 16-10: ACT 0,197 ve 0,075; PR 0,289 ve 0,138; GOase 0,239 ve 0,119; IB 0,169 ve 0,118). c = 2, S2'nin IB ve ACT hücreleri ve 8-18 bütçesinde ise kardeş yuvası isabet oranı çoğunlukla S0'ın tur-2 oranının altında ya da yakınındadır (ör. ACT 8-18 S1c1 0,094 ve S0 0,137; IB 12-14 S1c2 0,043 ve 0,101). Bkz. Tablo J (`tablolar.md`) ve `h4_tur2_ayrinti.csv`. Kardeş üstünlüğü çoğu hücrede küçüktür ve tur 1 maliyetini her zaman karşılamaz. Bu bir betimlemedir; yuva isabet oranı farklarının kendi belirsizlik aralığı hesaplanmadı.

Sızdıran tavan (oracle, strateji olarak elde edilemez; yalnız büyüklük yorumu için): tur 1'den sonra isabet konumlarındaki bilinen iyileştirici kardeşleri seçebilen bir tur 2 ile ACT 12-14'te S1c1 en çok 5,00 bulabilir, oysa etiketsiz S0 ortalama 6,25 bulmuştur; yani bu hücrede konum-öncelikli genişleme kuralı kusursuz bilgiyle bile açgözlüyü geçemez, çünkü isabet konumlarında test edilmemiş iyileştirici sayısı azdır. S2'nin kardeş tavanı ACT 12-14 için 9,33'tür (S0'dan yüksek), PR için 8,12 (S0 4,92), IB için 7,08 (S0 3,29), GOase için 5,16 (S0 3,30); tavan, S2'nin gerçekleşen değerinin 1,3-1,7 katıdır. Genel tavan (tüm yuvalar iyileştirici) bu manzaralarda 26'dır ve bilgi taşımaz. Tüm tavanlar `h4_tur2_ayrinti.csv` ve `tablolar.md` Tablo J içindedir.

### 3.3 POST HOC tanılama: etiket geri bildirimi mi, çeşitlendirme mi

**Tablo M. POST HOC tanılama: etiket geri bildirimi etkisi (S1c - S1n, S2 - S2n) ve etiketsiz çeşitlendirmenin kendi etkisi (S1n - S0, S2n - S0); koşulsuz fark [aralık]**

| manzara | karşılaştırma | 12-14 | 16-10 | 8-18 |
|---|---|---|---|---|
| AmiE birleşik | S1c1-S1n1 | 0.37 [-1.30; 2.49] | 1.05 [-0.98; 3.61] | -0.25 [-1.93; 1.86] |
| AmiE birleşik | S1c2-S1n2 | -0.22 [-1.56; 1.32] | 0.43 [-1.05; 2.28] | -1.15 [-2.82; 0.51] |
| AmiE birleşik | S2-S2n | 0.45 [-1.63; 2.85] | 0.83 [-0.90; 2.90] | -0.65 [-2.99; 1.87] |
| AmiE birleşik | S1n1-S0 | -1.04 [-3.59; 1.13] | -1.04 [-3.59; 1.13] | -1.04 [-3.59; 1.13] |
| AmiE birleşik | S1n2-S0 | -0.02 [-1.42; 1.19] | -0.02 [-1.42; 1.19] | -0.02 [-1.42; 1.19] |
| AmiE birleşik | S2n-S0 | 0.40 [-1.45; 2.37] | 0.40 [-1.45; 2.37] | 0.40 [-1.45; 2.37] |
| AmiE ACT | S1c1-S1n1 | 0.55 [-1.61; 3.50] | 0.86 [-1.33; 3.85] | 0.07 [-2.33; 3.10] |
| AmiE ACT | S1c2-S1n2 | -0.21 [-1.53; 1.24] | 0.59 [-1.11; 2.72] | -1.41 [-3.24; 0.42] |
| AmiE ACT | S2-S2n | 0.48 [-1.80; 3.23] | 0.81 [-0.90; 3.03] | -0.23 [-3.10; 2.88] |
| AmiE ACT | S1n1-S0 | -1.98 [-5.62; 1.07] | -1.98 [-5.62; 1.07] | -1.98 [-5.62; 1.07] |
| AmiE ACT | S1n2-S0 | -0.18 [-1.66; 0.96] | -0.18 [-1.66; 0.96] | -0.18 [-1.66; 0.96] |
| AmiE ACT | S2n-S0 | -0.22 [-2.59; 2.33] | -0.22 [-2.59; 2.33] | -0.22 [-2.59; 2.33] |
| AmiE PR | S1c1-S1n1 | 0.75 [-1.83; 4.05] | 1.56 [-1.43; 5.42] | 0.11 [-2.53; 3.55] |
| AmiE PR | S1c2-S1n2 | 0.95 [-1.19; 3.87] | 1.77 [-0.85; 5.16] | -0.11 [-2.45; 2.87] |
| AmiE PR | S2-S2n | 2.10 [-1.34; 6.29] | 2.35 [-0.62; 5.99] | 0.83 [-2.46; 4.61] |
| AmiE PR | S1n1-S0 | -1.37 [-4.69; 1.66] | -1.37 [-4.69; 1.66] | -1.37 [-4.69; 1.66] |
| AmiE PR | S1n2-S0 | -0.72 [-3.20; 1.00] | -0.72 [-3.20; 1.00] | -0.72 [-3.20; 1.00] |
| AmiE PR | S2n-S0 | -0.70 [-3.59; 1.97] | -0.70 [-3.59; 1.97] | -0.70 [-3.59; 1.97] |
| AmiE IB | S1c1-S1n1 | -0.17 [-1.95; 1.64] | 0.74 [-1.17; 3.52] | -0.95 [-2.66; 0.53] |
| AmiE IB | S1c2-S1n2 | -1.41 [-3.18; -0.05] | -1.06 [-2.41; -0.04] | -1.94 [-4.09; -0.34] |
| AmiE IB | S2-S2n | -1.24 [-3.02; 0.43] | -0.66 [-2.35; 0.98] | -2.54 [-5.03; -0.31] |
| AmiE IB | S1n1-S0 | 0.23 [-1.78; 2.07] | 0.23 [-1.78; 2.07] | 0.23 [-1.78; 2.07] |
| AmiE IB | S1n2-S0 | 0.85 [-0.32; 2.27] | 0.85 [-0.32; 2.27] | 0.85 [-0.32; 2.27] |
| AmiE IB | S2n-S0 | 2.13 [0.25; 4.43] | 2.13 [0.25; 4.43] | 2.13 [0.25; 4.43] |
| GOase (>=1,0) | S1c1-S1n1 | -0.37 [-2.45; 2.17] | 1.04 [-1.63; 5.21] | -1.13 [-3.54; 1.89] |
| GOase (>=1,0) | S1c2-S1n2 | -0.68 [-3.24; 2.42] | 0.10 [-2.12; 2.94] | -0.62 [-3.25; 2.71] |
| GOase (>=1,0) | S2-S2n | -0.33 [-2.71; 2.73] | 0.25 [-2.03; 3.15] | -0.50 [-3.44; 3.08] |
| GOase (>=1,0) | S1n1-S0 | 0.70 [-2.94; 3.55] | 0.70 [-2.94; 3.55] | 0.70 [-2.94; 3.55] |
| GOase (>=1,0) | S1n2-S0 | 0.86 [-1.83; 3.04] | 0.86 [-1.83; 3.04] | 0.86 [-1.83; 3.04] |
| GOase (>=1,0) | S2n-S0 | 1.09 [-2.13; 4.18] | 1.09 [-2.13; 4.18] | 1.09 [-2.13; 4.18] |
| PafA | S1c1-S1n1 | -0.37 [-0.85; -0.01] | -0.56 [-1.29; -0.01] | -0.27 [-0.61; 0.00] |
| PafA | S1c2-S1n2 | -0.42 [-0.95; -0.03] | -0.55 [-1.25; -0.04] | -0.30 [-0.70; -0.01] |
| PafA | S2-S2n | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| PafA | S1n1-S0 | 0.30 [0.00; 0.73] | 0.30 [0.00; 0.73] | 0.30 [0.00; 0.73] |
| PafA | S1n2-S0 | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| PafA | S2n-S0 | -1.92 [-4.68; 0.62] | -1.92 [-4.68; 0.62] | -1.92 [-4.68; 0.62] |
| SrIRED | S1c1-S1n1 | 1.15 [-1.28; 4.56] | 0.84 [-1.14; 3.51] | 1.05 [-0.71; 3.70] |
| SrIRED | S1c2-S1n2 | 1.11 [-1.25; 4.46] | 0.69 [-1.19; 3.28] | 1.10 [-0.57; 3.68] |
| SrIRED | S2-S2n | 0.19 [-0.72; 1.46] | 0.32 [-0.87; 1.85] | 0.15 [-0.53; 1.20] |
| SrIRED | S1n1-S0 | -0.23 [-1.60; 0.89] | -0.23 [-1.60; 0.89] | -0.23 [-1.60; 0.89] |
| SrIRED | S1n2-S0 | 0.04 [0.00; 0.11] | 0.04 [0.00; 0.11] | 0.04 [0.00; 0.11] |
| SrIRED | S2n-S0 | -0.06 [-2.43; 2.15] | -0.06 [-2.43; 2.15] | -0.06 [-2.43; 2.15] |
| PcIRED | S1c1-S1n1 | 0.46 [-1.56; 3.15] | 0.31 [-1.89; 3.27] | -0.05 [-1.44; 1.97] |
| PcIRED | S1c2-S1n2 | 0.46 [-1.19; 2.70] | 0.57 [-1.53; 3.45] | 0.10 [-1.15; 2.02] |
| PcIRED | S2-S2n | -0.07 [-1.93; 2.61] | -0.31 [-2.36; 2.45] | 0.02 [-1.33; 2.03] |
| PcIRED | S1n1-S0 | 0.40 [0.04; 0.88] | 0.40 [0.04; 0.88] | 0.40 [0.04; 0.88] |
| PcIRED | S1n2-S0 | 0.09 [0.02; 0.19] | 0.09 [0.02; 0.19] | 0.09 [0.02; 0.19] |
| PcIRED | S2n-S0 | 2.88 [0.45; 5.84] | 2.88 [0.45; 5.84] | 2.88 [0.45; 5.84] |
| BglB | S1c1-S1n1 | -0.35 [-0.70; -0.08] | -0.28 [-0.77; 0.21] | -0.29 [-0.60; -0.06] |
| BglB | S1c2-S1n2 | -0.48 [-0.91; -0.15] | -0.52 [-0.97; -0.17] | -0.28 [-0.53; -0.08] |
| BglB | S2-S2n | -0.36 [-0.72; -0.09] | -0.65 [-1.31; -0.13] | -0.09 [-0.19; -0.01] |
| BglB | S1n1-S0 | 2.02 [0.55; 3.77] | 2.02 [0.55; 3.77] | 2.02 [0.55; 3.77] |
| BglB | S1n2-S0 | 1.41 [0.48; 2.56] | 1.41 [0.48; 2.56] | 1.41 [0.48; 2.56] |
| BglB | S2n-S0 | 0.15 [-2.88; 3.19] | 0.15 [-2.88; 3.19] | 0.15 [-2.88; 3.19] |

Bu tablo ön kayıtlı değildir; ilk sonuçlar görüldükten sonra eklenmiştir ve yalnız ayırma amaçlıdır. Etiket geri bildirimi etkisi (S1c eksi S1n, S2 eksi S2n) yoğun manzaralarda belirsizdir: AmiE birleşik S2 eksi S2n +0,45, +0,83, -0,65 (hepsinde aralık sıfırı kapsar); GOase -0,33, +0,25, -0,50 (hepsinde sıfırı kapsar). IB okumasında S1c2 eksi S1n2 üç bütçede de negatiftir (aralık sıfırın altında). Etiket kullanmayan konum-öncelikli seçimin (S2n) S0'a farkı AmiE birleşikte +0,40 [-1,45; 2,37], GOase'de +1,09 [-2,13; 4,18], IB'de +2,13 [0,25; 4,43], PcIRED'de +2,88 [0,45; 5,84]'dür. Bu, S2'nin nokta kazancının bir kısmının ikinci turdaki etiket geri bildiriminden değil, tur 1'deki konum-öncelikli seçimden ve konum başına en iyi iki ikameden geldiğini düşündürür; ancak hiçbir aralık yoğun manzarada sıfırdan açıkça ayrılmadığından bu bir eğilimdir, bulgu değildir.

## 4. Seyrek karşıt paneller (kurala girmez, havuzlanmaz)

**Tablo F. Seyrek karşıt paneller, ortalama bulunan (toplam 26)**

| manzara | strateji | 12-14 | 16-10 | 8-18 |
|---|---|---|---|---|
| PafA | S0 | 5.71 (P1>=1: 0.99) | 5.71 (P1>=1: 1.00) | 5.71 (P1>=1: 0.99) |
| PafA | S1c1 | 5.65 (P1>=1: 0.99) | 5.46 (P1>=1: 1.00) | 5.75 (P1>=1: 0.99) |
| PafA | S1c2 | 5.30 (P1>=1: 0.99) | 5.16 (P1>=1: 1.00) | 5.41 (P1>=1: 0.99) |
| PafA | S2 | 3.79 (P1>=1: 0.91) | 3.79 (P1>=1: 0.96) | 3.79 (P1>=1: 0.79) |
| PafA | S3 | 2.46 (P1>=1: 0.69) | 2.46 (P1>=1: 0.81) | 2.46 (P1>=1: 0.59) |
| SrIRED | S0 | 3.75 (P1>=1: 0.88) | 3.75 (P1>=1: 0.98) | 3.75 (P1>=1: 0.65) |
| SrIRED | S1c1 | 4.67 (P1>=1: 0.88) | 4.37 (P1>=1: 0.97) | 4.58 (P1>=1: 0.65) |
| SrIRED | S1c2 | 4.91 (P1>=1: 0.88) | 4.49 (P1>=1: 0.98) | 4.90 (P1>=1: 0.65) |
| SrIRED | S2 | 3.89 (P1>=1: 0.90) | 4.01 (P1>=1: 0.96) | 3.85 (P1>=1: 0.80) |
| SrIRED | S3 | 2.33 (P1>=1: 0.67) | 2.36 (P1>=1: 0.77) | 2.33 (P1>=1: 0.49) |
| PcIRED | S0 | 4.43 (P1>=1: 0.98) | 4.43 (P1>=1: 1.00) | 4.43 (P1>=1: 0.93) |
| PcIRED | S1c1 | 5.30 (P1>=1: 0.99) | 5.15 (P1>=1: 1.00) | 4.79 (P1>=1: 0.93) |
| PcIRED | S1c2 | 4.99 (P1>=1: 0.98) | 5.09 (P1>=1: 1.00) | 4.62 (P1>=1: 0.93) |
| PcIRED | S2 | 7.24 (P1>=1: 1.00) | 7.00 (P1>=1: 1.00) | 7.33 (P1>=1: 0.99) |
| PcIRED | S3 | 2.98 (P1>=1: 0.75) | 2.98 (P1>=1: 0.82) | 2.96 (P1>=1: 0.62) |
| BglB | S0 | 3.85 (P1>=1: 0.93) | 3.85 (P1>=1: 0.97) | 3.85 (P1>=1: 0.91) |
| BglB | S1c1 | 5.51 (P1>=1: 0.99) | 5.58 (P1>=1: 1.00) | 5.58 (P1>=1: 0.97) |
| BglB | S1c2 | 4.78 (P1>=1: 0.99) | 4.75 (P1>=1: 0.99) | 4.99 (P1>=1: 0.94) |
| BglB | S2 | 3.63 (P1>=1: 0.65) | 3.35 (P1>=1: 0.94) | 3.92 (P1>=1: 0.20) |
| BglB | S3 | 2.04 (P1>=1: 0.69) | 2.01 (P1>=1: 0.78) | 2.07 (P1>=1: 0.52) |

**Tablo G. Seyrek karşıt paneller, koşulsuz fark [aralık] (kurala girmez)**

| manzara | strateji | (k1-k2) 12-14 | (k1-k2) 16-10 | (k1-k2) 8-18 |
|---|---|---|---|---|
| PafA | S1c1 | -0.07 [-0.18; 0.01] | -0.26 [-0.60; -0.01] | 0.04 [-0.02; 0.14] |
| PafA | S1c2 | -0.42 [-0.95; -0.03] | -0.55 [-1.25; -0.04] | -0.30 [-0.70; -0.01] |
| PafA | S2 | -1.92 [-4.68; 0.62] | -1.92 [-4.68; 0.62] | -1.92 [-4.68; 0.62] |
| PafA | S3 | -3.25 [-6.70; -0.35] | -3.25 [-6.70; -0.35] | -3.25 [-6.70; -0.35] |
| SrIRED | S1c1 | 0.92 [-1.67; 4.48] | 0.61 [-1.53; 3.44] | 0.82 [-1.25; 3.45] |
| SrIRED | S1c2 | 1.15 [-1.18; 4.50] | 0.73 [-1.14; 3.31] | 1.15 [-0.50; 3.71] |
| SrIRED | S2 | 0.13 [-2.30; 2.65] | 0.26 [-2.35; 3.22] | 0.09 [-2.25; 2.41] |
| SrIRED | S3 | -1.43 [-3.79; 0.74] | -1.39 [-3.80; 0.77] | -1.42 [-3.81; 0.73] |
| PcIRED | S1c1 | 0.86 [-1.00; 3.41] | 0.71 [-1.27; 3.54] | 0.35 [-0.81; 2.26] |
| PcIRED | S1c2 | 0.55 [-1.06; 2.79] | 0.66 [-1.42; 3.49] | 0.19 [-1.02; 2.08] |
| PcIRED | S2 | 2.80 [0.15; 6.27] | 2.57 [-0.05; 6.07] | 2.89 [0.40; 6.00] |
| PcIRED | S3 | -1.45 [-4.24; 0.81] | -1.46 [-4.24; 0.80] | -1.47 [-4.27; 0.81] |
| BglB | S1c1 | 1.67 [0.37; 3.20] | 1.73 [0.33; 3.37] | 1.73 [0.38; 3.33] |
| BglB | S1c2 | 0.93 [0.30; 1.74] | 0.90 [0.28; 1.68] | 1.14 [0.38; 2.08] |
| BglB | S2 | -0.22 [-3.10; 2.70] | -0.50 [-3.26; 2.32] | 0.06 [-2.96; 3.04] |
| BglB | S3 | -1.81 [-4.40; 0.44] | -1.84 [-4.44; 0.42] | -1.78 [-4.35; 0.47] |

**Tablo H. Seyrek karşıt paneller, koşullu fark [aralık]**

| manzara | strateji | (k1-k2) 12-14 | (k1-k2) 16-10 | (k1-k2) 8-18 |
|---|---|---|---|---|
| PafA | S1c1 | -0.07 [-0.18; 0.01] | -0.26 [-0.60; -0.01] | 0.04 [-0.02; 0.14] |
| PafA | S1c2 | -0.42 [-0.95; -0.03] | -0.55 [-1.25; -0.04] | -0.31 [-0.70; -0.01] |
| PafA | S2 | -1.90 [-4.67; 0.70] | -1.91 [-4.67; 0.66] | -1.92 [-4.66; 0.69] |
| PafA | S3 | -2.78 [-6.20; 0.17] | -2.91 [-6.36; 0.05] | -2.54 [-5.89; 0.39] |
| SrIRED | S1c1 | 1.09 [-1.74; 5.09] | 0.65 [-1.53; 3.56] | 1.38 [-1.40; 5.35] |
| SrIRED | S1c2 | 1.31 [-1.35; 5.13] | 0.74 [-1.17; 3.36] | 1.75 [-0.80; 5.70] |
| SrIRED | S2 | 0.16 [-2.35; 2.81] | 0.30 [-2.35; 3.36] | 0.11 [-2.28; 2.51] |
| SrIRED | S3 | -0.93 [-3.38; 1.24] | -0.95 [-3.37; 1.22] | -0.79 [-3.22; 1.44] |
| PcIRED | S1c1 | 0.86 [-1.02; 3.42] | 0.71 [-1.27; 3.54] | 0.38 [-0.88; 2.42] |
| PcIRED | S1c2 | 0.56 [-1.08; 2.83] | 0.66 [-1.42; 3.49] | 0.20 [-1.11; 2.24] |
| PcIRED | S2 | 2.80 [0.15; 6.27] | 2.57 [-0.05; 6.07] | 2.89 [0.39; 6.01] |
| PcIRED | S3 | -1.15 [-4.01; 1.17] | -1.21 [-4.08; 1.10] | -1.08 [-3.98; 1.32] |
| BglB | S1c1 | 1.66 [0.37; 3.19] | 1.73 [0.33; 3.37] | 1.68 [0.37; 3.24] |
| BglB | S1c2 | 0.91 [0.29; 1.71] | 0.88 [0.28; 1.64] | 1.08 [0.36; 1.98] |
| BglB | S2 | -0.57 [-3.67; 2.48] | -0.53 [-3.32; 2.31] | -0.74 [-4.08; 2.59] |
| BglB | S3 | -1.51 [-4.20; 0.80] | -1.57 [-4.27; 0.74] | -1.41 [-4.09; 0.91] |

**Tablo K. Aynı konumda ek iyileştirici oranı (D kappa tanımı; birincil iyileştirici; kapı = manzara içi zs yüzdeliği >= 0,30)**

| manzara | tür | konum başına ölçülmüş varyant | taban oranı p0 | kapı | kappa | konum içi taban | oran | iyileştirici |
|---|---|---|---|---|---|---|---|---|
| ACT | dense | 18.4 | 0.014 | ungated | 0.196 | 0.014 | 13.99 | 88 |
| ACT | dense | 18.4 | 0.014 | gate0.30 | 0.205 | 0.020 | 10.51 | 86 |
| PR | dense | 18.4 | 0.019 | ungated | 0.136 | 0.019 | 7.13 | 120 |
| PR | dense | 18.4 | 0.019 | gate0.30 | 0.138 | 0.027 | 5.12 | 119 |
| IB | dense | 18.3 | 0.078 | ungated | 0.484 | 0.078 | 6.24 | 483 |
| IB | dense | 18.3 | 0.078 | gate0.30 | 0.505 | 0.108 | 4.68 | 470 |
| GOase | dense | 19.0 | 0.039 | ungated | 0.269 | 0.039 | 6.81 | 264 |
| GOase | dense | 19.0 | 0.039 | gate0.30 | 0.283 | 0.056 | 5.05 | 262 |
| PafA | sparse | 1.9 | 0.094 | ungated | 0.105 | 0.094 | 1.11 | 96 |
| PafA | sparse | 1.9 | 0.094 | gate0.30 | 0.145 | 0.125 | 1.16 | 89 |
| SrIRED | sparse | 4.2 | 0.067 | ungated | 0.114 | 0.067 | 1.69 | 81 |
| SrIRED | sparse | 4.2 | 0.067 | gate0.30 | 0.149 | 0.080 | 1.85 | 68 |
| PcIRED | sparse | 2.6 | 0.111 | ungated | 0.197 | 0.111 | 1.78 | 83 |
| PcIRED | sparse | 2.6 | 0.111 | gate0.30 | 0.244 | 0.120 | 2.03 | 63 |
| BglB | sparse | 2.8 | 0.095 | ungated | 0.050 | 0.095 | 0.53 | 53 |
| BglB | sparse | 2.8 | 0.095 | gate0.30 | 0.060 | 0.131 | 0.46 | 51 |

D bileşeninin kill koşulunun yeniden üretimi. D'nin dondurulmuş sonucunda (`Plan_v9\D\sim_expansion_sonuc.json`; kapı zs yüzdeliği >= 0,30) aynı konumda ek iyileştirici oranı BglB 0,46, PafA 1,16, IRED kümesi 1,94, küme-geometrik ortalama 1,01 idi. Burada aynı tanımla kapılı oranlar BglB 0,46, PafA 1,16, SrIRED 1,85, PcIRED 2,03 çıktı (IRED kümesi için 1,94'e uyumlu): D'nin kappa tabanlı kill koşulunun girdileri yeniden üretildi. Yoğun manzaralarda aynı oran 4,7-10,5 (kapılı) ve 6,2-14,0 (kapısız) çıktı (ACT 13,99; PR 7,13; IB 6,24; GOase 6,81 kapısız). Denetim raporundaki IB için 34x ve GOase için 22x değerleri bu tanım ve eşiklerle yeniden üretilemedi (SAPMA_H4 madde 7); ACT için 14x ve PR için 7x üretildi.

D'nin simülasyon kazancı (küme ortalaması -0,135) burada işaretiyle yeniden üretilmedi: bu menüde S1 seyrek panellerde SrIRED, PcIRED ve BglB'de nokta olarak S0'ı geçer (BglB S1c1 üç bütçede +1,67, +1,73, +1,73, alt sınırlar +0,33 ile +0,38 arası), PafA'da yaklaşık sıfır ya da negatiftir. İki simülasyon farklı kurallardır (D: tur 2'nin en çok yüzde 40'ı kardeşe, kardeşler konjugat sonsalla sıralı, kapı; burada: tur 2'nin tamamı, zs'ye göre sıralı kardeşler, kapı yok), bu yüzden bu fark bir çelişki değil kural farkıdır. Tanılama tablosu (Tablo M) seyrek panellerde etiket geri bildiriminin yararı olmadığını gösterir: PafA'da S1c1 eksi S1n1 -0,37 [-0,85; -0,01] ve BglB'de -0,35 [-0,70; -0,08]; SrIRED'de +1,15 [-1,28; 4,56] ve PcIRED'de +0,46 [-1,56; 3,15] (sıfırı kapsar). BglB'deki kazanç büyük ölçüde konum başına bir varyant sınırının çeşitlendirmesinden gelir (S1n1 eksi S0 +2,02 [0,55; 3,77]); bu da D'nin sonucuyla uyumlu bir okumadır: etiketlerle kardeş genişletmenin kendisi seyrek panellerde yarar sağlamıyor.

Konum başına ölçülmüş varyant sayısıyla ilişki. Seyrek panellerde tur 2'den önce isabet konumu başına hazır test edilmemiş kardeş sayısı 0,6-1,0 (PafA, BglB), 2,2-2,6 (PcIRED) ve 4,0-5,3 (SrIRED) iken yoğun manzaralarda 16,7-18,0'dir (Tablo J, `h4_tur2_ayrinti.csv`); seyrek panellerde kardeş yuvaları az olduğundan tur 2'nin büyük kısmı doldurma yuvalarına düşer ve S1 pratikte konum başına sınırlı açgözlüye dönüşür; PafA'da ve BglB'de seçilen kardeş yuvalarının isabet oranı sıfıra çok yakındır (PafA 0,000; BglB 0,000-0,062). Yoğun manzaralarda ise kappa oranı çok daha yüksektir (4,7-14,0 karşı 0,5-2,0), ancak bu, S0'a göre toplam kazanca dönüşmez; çünkü zs_rank'in ilk sıraları zaten az sayıda konuma (yaklaşık 2 varyant/konum) toplanmıştır. Ölçülmüş varyant sayısının kendisinin bu farkın nedeni olduğu iddia edilmez: panellerin enzimi, okuma türü ve iyileştirici tanımı da farklıdır, yalnız iki yoğun enzim ve dört seyrek panel vardır.

## 5. MCR-C rejimi için tanılama

**Tablo N. Ölçülen tur 1 isabet oranı ve zenginleşmeleri (taban oranı p0'a göre), kardeş yuvası isabet oranı, S0 tur-2 yuva isabet oranı**

| manzara | bütçe | strateji | p0 | tur 1 yuva isabet oranı | zenginleşme | kardeş yuva isabet oranı | zenginleşme | S0 tur 2 yuva oranı | zenginleşme | P(tur1>=1) | isabet konumu sayısı (isabetli tekrarda) | hazır kardeş / isabet konumu |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ACT | 12-14 | S1c1 | 0.014 | 0.235 | 16.8 | 0.143 | 10.2 | 0.088 | 6.3 | 0.98 | 2.87 | 17.7 |
| ACT | 12-14 | S1c2 | 0.014 | 0.404 | 28.9 | 0.072 | 5.2 | 0.088 | 6.3 | 1.00 | 3.82 | 17.0 |
| ACT | 12-14 | S2 | 0.014 | 0.366 | 26.2 | 0.151 | 10.8 | 0.088 | 6.3 | 0.99 | 3.34 | 16.7 |
| ACT | 16-10 | S1c1 | 0.014 | 0.198 | 14.2 | 0.197 | 14.1 | 0.075 | 5.4 | 0.99 | 3.20 | 17.7 |
| ACT | 16-10 | S1c2 | 0.014 | 0.328 | 23.4 | 0.141 | 10.1 | 0.075 | 5.4 | 1.00 | 4.22 | 17.1 |
| ACT | 16-10 | S2 | 0.014 | 0.308 | 22.0 | 0.191 | 13.6 | 0.075 | 5.4 | 1.00 | 3.71 | 16.7 |
| PR | 12-14 | S1c1 | 0.019 | 0.153 | 8.0 | 0.178 | 9.3 | 0.132 | 6.9 | 0.95 | 1.94 | 17.7 |
| PR | 12-14 | S1c2 | 0.019 | 0.235 | 12.3 | 0.168 | 8.8 | 0.132 | 6.9 | 0.98 | 2.87 | 17.0 |
| PR | 12-14 | S2 | 0.019 | 0.235 | 12.3 | 0.253 | 13.3 | 0.132 | 6.9 | 0.98 | 2.82 | 16.8 |
| PR | 16-10 | S1c1 | 0.019 | 0.142 | 7.5 | 0.289 | 15.2 | 0.138 | 7.2 | 0.97 | 2.35 | 17.8 |
| PR | 16-10 | S1c2 | 0.019 | 0.199 | 10.4 | 0.281 | 14.7 | 0.138 | 7.2 | 0.99 | 3.22 | 17.0 |
| PR | 16-10 | S2 | 0.019 | 0.211 | 11.0 | 0.323 | 17.0 | 0.138 | 7.2 | 0.98 | 3.22 | 16.8 |
| IB | 12-14 | S1c1 | 0.078 | 0.154 | 2.0 | 0.106 | 1.4 | 0.101 | 1.3 | 0.94 | 1.96 | 18.0 |
| IB | 12-14 | S1c2 | 0.078 | 0.173 | 2.2 | 0.043 | 0.6 | 0.101 | 1.3 | 0.97 | 2.14 | 16.9 |
| IB | 12-14 | S2 | 0.078 | 0.239 | 3.1 | 0.094 | 1.2 | 0.101 | 1.3 | 1.00 | 2.69 | 16.8 |
| IB | 16-10 | S1c1 | 0.078 | 0.162 | 2.1 | 0.169 | 2.2 | 0.118 | 1.5 | 0.97 | 2.66 | 17.8 |
| IB | 16-10 | S1c2 | 0.078 | 0.155 | 2.0 | 0.059 | 0.8 | 0.118 | 1.5 | 1.00 | 2.48 | 16.9 |
| IB | 16-10 | S2 | 0.078 | 0.235 | 3.0 | 0.100 | 1.3 | 0.118 | 1.5 | 1.00 | 3.35 | 16.7 |
| GOase | 12-14 | S1c1 | 0.039 | 0.137 | 3.5 | 0.139 | 3.5 | 0.130 | 3.3 | 0.91 | 1.82 | 18.0 |
| GOase | 12-14 | S1c2 | 0.039 | 0.124 | 3.1 | 0.139 | 3.5 | 0.130 | 3.3 | 0.90 | 1.66 | 17.3 |
| GOase | 12-14 | S2 | 0.039 | 0.124 | 3.1 | 0.179 | 4.5 | 0.130 | 3.3 | 0.88 | 1.61 | 17.0 |
| GOase | 16-10 | S1c1 | 0.039 | 0.166 | 4.2 | 0.239 | 6.1 | 0.119 | 3.0 | 0.98 | 2.71 | 18.0 |
| GOase | 16-10 | S1c2 | 0.039 | 0.135 | 3.4 | 0.213 | 5.4 | 0.119 | 3.0 | 0.94 | 2.29 | 17.4 |
| GOase | 16-10 | S2 | 0.039 | 0.140 | 3.5 | 0.241 | 6.1 | 0.119 | 3.0 | 0.95 | 2.08 | 17.0 |

Tablo N, ölçülmüş tur 1 yuva isabet oranını, bunun taban orana göre zenginleşmesini ve ölçülmüş kardeş yuvası isabet oranını verir (örnekler: ACT 12-14 S2 tur 1 yuva isabeti 0,366, taban 0,014; GOase 12-14 S2 0,124, taban 0,039; PR 12-14 S2 0,235, taban 0,019; IB 12-14 S2 0,239, taban 0,078).

Tur-2 yuvası kullanılabilirliği. Yoğun manzaralarda tur 2'den önce isabet konumu başına 16,7-18,0 test edilmemiş ölçülmüş kardeş vardır ve isabetli tekrarlarda ortalama 1,2-4,2 isabet konumu bulunur; yani k2 = 10-18 yuva için kardeş sayısı pratikte kısıtlayıcı değildir (S1 ve S2 için ortalama doldurma yuvası 0,0-0,6). MCR-C'de her konumda yaklaşık 19 ikame vardır; tur 1'de bir ya da iki tanesi test edilirse ve veto edilenler düşülürse, isabet konumu başına kalan sayı veto yok iken 17-18, yüzde 25 veto ile yaklaşık 12-13, yüzde 50 veto ile yaklaşık 7,5-8,5'tir (varsayımdır, ölçüm değildir; Tablo P). k2 = 14 için tek bir isabet konumu yüzde 25 ve yüzde 50 vetoda 14 yuvayı tek başına doldurmaz; iki ya da üç isabet konumu doldurur. Dolayısıyla kullanılabilir kardeş sayısı, isabet konumu sayısı küçük kalmadıkça dar boğaz olmaz. Dar boğaz, tur 1'de isabet bulma olasılığıdır.

Tur 1 isabet olasılığı. Ölçülen zenginleşmeler sabit tutulursa (açık bir ekstrapolasyon; sınanmamıştır, özellikle ACT için zenginleşme 17-29 kat olup bu zenginleşmenin p0 yüzde 5'e taşınması gerçekçi değildir), tur 1'de (k1 = 12) en az bir isabet olasılığı p0 yüzde 1, 2, 3, 5 için şöyledir: GOase S2 0,32, 0,54, 0,70, 0,87; IB S2 0,31, 0,53, 0,69, 0,87; PR S2 0,79, 0,97, 1,00, 1,00; ACT S2 0,97 ve üstü. Yani zenginleşmesi GOase ya da IB gibi 3 kat olan bir manzarada ve yüzde 1-2 taban oranında ilk turda hiç isabet bulunmama olasılığı yüzde 46-68'dir; bu durumda tur 2 genişleme kuralı çalışmaz ve varsayılan (S0) kalır. Zenginleşme PR gibi 10 kata yakınsa aynı p0'da ilk turda isabet olasılığı 0,79 ve üstüdür.

Beklenen tur 2 kazancı (Tablo O, bütçe 12-14, sınanmamış sabit zenginleşme varsayımı): S2 için koşullu kazanç (isabet bulunmuş olduğunda, 14 yuvada) GOase'de p0 yüzde 1-5 için +0,17 ile +0,87 isabet; IB'de -0,01 ile -0,06 (yani sıfır); PR'de +0,89 ile +4,45; ACT'de +0,63 ile +3,15. S1c1 için GOase'de +0,03 ile +0,16, IB'de +0,01 ile +0,05; S1c2 için ACT'de ve IB'de negatif. Aralık geniştir ve iki manzara (GOase, IB) için sıfıra yakındır; PR ve ACT için büyüktür ama bu iki okuma aynı enzimin okumalarıdır ve p0 çok düşük olduğundan zenginleşmelerinin çok yüksek olması bir tolerans etkisiyle uyumludur (denetim bulgusu), yani sabit zenginleşme varsayımı orada en zayıftır. Bu tablo kazanç tahmini değil, hangi varsayımlar altında kazancın ne büyüklükte olabileceğini gösteren duyarlılık dökümüdür.

**Tablo O. Ekstrapolasyon senaryosu (sınanmamıştır; zenginleşmeler sabit varsayılır), bütçe 12-14: MCR-C taban oranı p0 için beklenen tur 1 isabet olasılığı ve tur 2 kazancı**

| zenginleşme kaynağı | strateji | p0 (MCR-C varsayımı) | tur 1 yuva isabet oranı | P(tur1>=1) | beklenen tur 1 isabeti | kardeş yuva isabet oranı | S0 tur 2 yuva oranı | koşullu kazanç (isabet) | koşulsuz kazanç (isabet) |
|---|---|---|---|---|---|---|---|---|---|
| ACT | S1c1 | 0.01 | 0.168 | 0.89 | 2.01 | 0.102 | 0.063 | 0.55 | 0.49 |
| ACT | S1c1 | 0.02 | 0.335 | 0.99 | 4.02 | 0.205 | 0.126 | 1.11 | 1.10 |
| ACT | S1c1 | 0.03 | 0.503 | 1.00 | 6.04 | 0.307 | 0.188 | 1.66 | 1.66 |
| ACT | S1c1 | 0.05 | 0.838 | 1.00 | 10.06 | 0.512 | 0.314 | 2.77 | 2.77 |
| ACT | S1c2 | 0.01 | 0.289 | 0.98 | 3.47 | 0.052 | 0.063 | -0.15 | -0.15 |
| ACT | S1c2 | 0.02 | 0.578 | 1.00 | 6.93 | 0.104 | 0.126 | -0.31 | -0.31 |
| ACT | S1c2 | 0.03 | 0.867 | 1.00 | 10.40 | 0.155 | 0.188 | -0.46 | -0.46 |
| ACT | S1c2 | 0.05 | 1.000 | 1.00 | 12.00 | 0.259 | 0.314 | -0.77 | -0.77 |
| ACT | S2 | 0.01 | 0.262 | 0.97 | 3.14 | 0.108 | 0.063 | 0.63 | 0.61 |
| ACT | S2 | 0.02 | 0.523 | 1.00 | 6.28 | 0.216 | 0.126 | 1.26 | 1.26 |
| ACT | S2 | 0.03 | 0.785 | 1.00 | 9.42 | 0.323 | 0.188 | 1.89 | 1.89 |
| ACT | S2 | 0.05 | 1.000 | 1.00 | 12.00 | 0.539 | 0.314 | 3.15 | 3.15 |
| PR | S1c1 | 0.01 | 0.080 | 0.63 | 0.96 | 0.093 | 0.069 | 0.34 | 0.21 |
| PR | S1c1 | 0.02 | 0.161 | 0.88 | 1.93 | 0.187 | 0.139 | 0.68 | 0.59 |
| PR | S1c1 | 0.03 | 0.241 | 0.96 | 2.89 | 0.280 | 0.208 | 1.01 | 0.98 |
| PR | S1c1 | 0.05 | 0.402 | 1.00 | 4.82 | 0.467 | 0.346 | 1.69 | 1.69 |
| PR | S1c2 | 0.01 | 0.123 | 0.79 | 1.48 | 0.088 | 0.069 | 0.26 | 0.21 |
| PR | S1c2 | 0.02 | 0.247 | 0.97 | 2.96 | 0.176 | 0.139 | 0.53 | 0.51 |
| PR | S1c2 | 0.03 | 0.370 | 1.00 | 4.44 | 0.265 | 0.208 | 0.79 | 0.79 |
| PR | S1c2 | 0.05 | 0.617 | 1.00 | 7.41 | 0.441 | 0.346 | 1.32 | 1.32 |
| PR | S2 | 0.01 | 0.123 | 0.79 | 1.48 | 0.133 | 0.069 | 0.89 | 0.71 |
| PR | S2 | 0.02 | 0.246 | 0.97 | 2.96 | 0.266 | 0.139 | 1.78 | 1.72 |
| PR | S2 | 0.03 | 0.370 | 1.00 | 4.44 | 0.398 | 0.208 | 2.67 | 2.66 |
| PR | S2 | 0.05 | 0.616 | 1.00 | 7.39 | 0.664 | 0.346 | 4.45 | 4.45 |
| IB | S1c1 | 0.01 | 0.020 | 0.21 | 0.24 | 0.014 | 0.013 | 0.01 | 0.00 |
| IB | S1c1 | 0.02 | 0.040 | 0.38 | 0.48 | 0.027 | 0.026 | 0.02 | 0.01 |
| IB | S1c1 | 0.03 | 0.059 | 0.52 | 0.71 | 0.041 | 0.039 | 0.03 | 0.01 |
| IB | S1c1 | 0.05 | 0.099 | 0.71 | 1.19 | 0.069 | 0.065 | 0.05 | 0.03 |
| IB | S1c2 | 0.01 | 0.022 | 0.24 | 0.27 | 0.006 | 0.013 | -0.10 | -0.02 |
| IB | S1c2 | 0.02 | 0.045 | 0.42 | 0.54 | 0.011 | 0.026 | -0.21 | -0.09 |
| IB | S1c2 | 0.03 | 0.067 | 0.57 | 0.80 | 0.017 | 0.039 | -0.31 | -0.18 |
| IB | S1c2 | 0.05 | 0.112 | 0.76 | 1.34 | 0.028 | 0.065 | -0.52 | -0.40 |
| IB | S2 | 0.01 | 0.031 | 0.31 | 0.37 | 0.012 | 0.013 | -0.01 | -0.00 |
| IB | S2 | 0.02 | 0.062 | 0.53 | 0.74 | 0.024 | 0.026 | -0.03 | -0.01 |
| IB | S2 | 0.03 | 0.092 | 0.69 | 1.11 | 0.036 | 0.039 | -0.04 | -0.03 |
| IB | S2 | 0.05 | 0.154 | 0.87 | 1.85 | 0.061 | 0.065 | -0.06 | -0.06 |
| GOase | S1c1 | 0.01 | 0.035 | 0.35 | 0.42 | 0.035 | 0.033 | 0.03 | 0.01 |
| GOase | S1c1 | 0.02 | 0.069 | 0.58 | 0.83 | 0.070 | 0.066 | 0.06 | 0.04 |
| GOase | S1c1 | 0.03 | 0.104 | 0.73 | 1.25 | 0.105 | 0.098 | 0.09 | 0.07 |
| GOase | S1c1 | 0.05 | 0.174 | 0.90 | 2.08 | 0.175 | 0.164 | 0.16 | 0.14 |
| GOase | S1c2 | 0.01 | 0.031 | 0.32 | 0.38 | 0.035 | 0.033 | 0.03 | 0.01 |
| GOase | S1c2 | 0.02 | 0.063 | 0.54 | 0.75 | 0.070 | 0.066 | 0.07 | 0.04 |
| GOase | S1c2 | 0.03 | 0.094 | 0.70 | 1.13 | 0.105 | 0.098 | 0.10 | 0.07 |
| GOase | S1c2 | 0.05 | 0.157 | 0.87 | 1.89 | 0.176 | 0.164 | 0.16 | 0.14 |
| GOase | S2 | 0.01 | 0.031 | 0.32 | 0.38 | 0.045 | 0.033 | 0.17 | 0.06 |
| GOase | S2 | 0.02 | 0.063 | 0.54 | 0.75 | 0.091 | 0.066 | 0.35 | 0.19 |
| GOase | S2 | 0.03 | 0.094 | 0.70 | 1.13 | 0.136 | 0.098 | 0.52 | 0.36 |
| GOase | S2 | 0.05 | 0.157 | 0.87 | 1.89 | 0.227 | 0.164 | 0.87 | 0.76 |

**Tablo P. MCR-C kardeş yuvası kullanılabilirliği (yaklaşık 19 ikame; varsayım: veto ve tur 1'de test edilen düşülür; sayılar varsayımdır, ölçüm değildir)**

| veto oranı varsayımı | tur 1'de konumda test edilen | isabet konumu başına kullanılabilir kardeş | yorum (k2 = 14) |
|---|---|---|---|
| 0 % | 1 | 18.0 | >= 14 yuva için tek isabet konumu yeter |
| 0 % | 2 | 17.0 | >= 14 yuva için tek isabet konumu yeter |
| 25 % | 1 | 13.2 | tek isabet konumu 14 yuvayı tek başına dolduramaz |
| 25 % | 2 | 12.2 | tek isabet konumu 14 yuvayı tek başına dolduramaz |
| 50 % | 1 | 8.5 | tek isabet konumu 14 yuvayı tek başına dolduramaz |
| 50 % | 2 | 7.5 | tek isabet konumu 14 yuvayı tek başına dolduramaz |

## 6. Sınırlar

1. Yalnız iki yoğun enzim vardır; AmiE'nin üç okuması bağımlıdır (ACT ve PR korelasyonu yaklaşık 0,83-0,90), AmiE tek enzim sayılır. Bu yüzden sonuç keşif kanıtıdır; genelleme yapılmaz.
2. Konum bloğu bootstrap'i seçim kuralını yeniden çalıştırmaz; seçim kuralının ve manzaranın kendi varyansını yakalamaz, yalnız hangi konumların katkı verdiğine duyarlıdır. Aralıklar bu yüzden olduğundan dar olabilir. AmiE birleşik IB tarafından sayı olarak baskın olabilir (taban oranı 0,078); tutarlılık koşulu ve okuma başına tablolar bunu görünür kılar.
3. AmiE'de üst-26 isabetlerin çoğu marjinal iyileştiricidir (zeta 0,15-0,30); GOase'de birincil eşik 1,0x'tir (264 iyileştirici; 1,5x için yalnız 4). 1,0x eşiğinde ölçüm gürültüsünün payı bilinmemektedir.
4. Her iki manzara seçim türü tarama verisidir; MCR-C'nin okuması ve etiket yapısı ile bire bir aynı değildir. MCR-C etiketleri açılmadı ve kullanılmadı.
5. Simülasyonda her ölçülmüş varyant "test edilebilir"dir; gerçek laboratuvarda başarısız ölçüm, plaka etkisi, veto ve ölçüm gürültüsü vardır.
6. S3 (rastgele konum) ve S2n kontrolleri bu manzaralarda zs_rank'in konum seçimi değerini ayırmak içindir; AmiE'de S3, S0'dan daha kötü (birleşik -2,20, -2,18, -2,35), IB okumasında ise S0'dan iyidir (+1,90, +1,59, +1,48) ve GOase'de S0'dan ayırt edilemez (+0,04, +0,12, -0,06); IB okumasında S3'ün kazancı tur 2'den gelir (kardeş yuvası isabet oranı 0,35-0,40; S0'ın tur-2 oranı 0,09-0,12); bunun nedeni hakkında mekanizma iddiası kurulmaz.
7. BglB'de S1'in S0'ı geçmesi etiket geri bildiriminden değil konum başına sınırın çeşitlendirmesinden geliyor görünür; bu okuma post hoc'tur ve SrIRED ile PcIRED'de aynı ayrım aralıkların genişliği nedeniyle yapılamaz.
8. Taze enzimler (SHP2/PTPN11, TEV proteaz) bu bileşende kullanılmadı; etiketleri açılmadı. TEV verisi INTERNAL-ONLY olup dış belgelere girmez.

## 7. Ekip için karar noktaları (mühendislik düzeyi, sonuç cümlesi değil)

1. Varsayılan paket: bu simülasyon S1 biçimlerini (tur 1'de konum başına sınır ve etiketle kardeş genişletme) önermemektedir; S2 için bir yarar kanıtı yoktur, eğilim pozitiftir ve çözülmemiştir. Mevcut uygulama (tüm yuvalar zs_rank açgözlü) bu simülasyonun hiçbir ön kayıtlı kuralı tarafından aşılmamıştır.
2. İkinci tur kararı: ikinci turun gerçekten yapılıp yapılmayacağı ekibindir. Yapılacaksa tur 2 yuvalarının nasıl doldurulacağı (S0 ile devam, ya da S2) bu simülasyondan bağımsız olarak ön kayıtlı bir kuralla belirlenebilir; bu rapor S2 lehine bir varsayılan değişikliği önermez.
3. Kamu verisinde döngünün gösterilmesi: döngünün mekaniği (tur 1, etiket, tur 2, ölçüm) AmiE ve GOase üzerinde gösterilebilir; ancak yukarıdaki sonuçlara göre S2 nokta farkları 26 yuvada -0,25 ile +1,34 iyileştirici arasındadır ve aralıklar sıfırı kapsar. Gösterimin bir kazanç iddiası taşımaması gerekir.
4. İleriye dönük sınama: S2 eksi S0 farkını ayırt etmek için etiketleri açılmamış bağımsız bir enzim (taze enzimler bu amaçla saklıdır) üzerinde bu menünün ön kayıtla, aynı kurallarla sınanması gerekir; bu bileşendeki aralık yarı genişliği yaklaşık 1,7-2,0 iyileştiricidir, +1 büyüklüğünde bir farkı ayırt etmek için tek enzim yetmez.

## 8. Dosyalar

- Ön kayıt: `D:\ISEF2\Plan\Plan_v10\KRITERLER_H4_2026-12-08.md`, `.sha256`
- Sapmalar: `D:\ISEF2\Plan\Plan_v10\SAPMA_H4.md`
- Kod: `D:\ISEF2\mcrc_v10\sim_h4.py`, `h4_tablolar.py`, `h4_konsantrasyon.py`, `test_h4.py`
- Sonuçlar: `D:\ISEF2\Plan\Plan_v10\H4\h4_sonuc.json` (tüm hücreler, kararlar, kappa), `h4_hucreler.csv`, `h4_draws.csv.gz` (tekrar başına ham sonuçlar), `h4_tur2_ayrinti.csv`, `h4_tanilama_olculen.csv`, `h4_tanilama_senaryo.csv`, `h4_konsantrasyon.json`, `tablolar.md` (Tablo J dahil tüm tablolar), `test_log_h4.txt`
