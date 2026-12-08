# P6 RAPOR: gürültü tavanı ve AmiE IB farkı (keşif, betimsel)

Ekip içi belge. Her sonuç betimseldir ve hipotez üretir; hiçbiri doğrulama değildir. Önceden yazılmış plan `P6_PLAN.md` (değiştirilmedi). Kod: `D:\ISEF2\mcrc_v10\why\p6\` (common.py, a_noise.py, b_strength.py, c_ib.py, d_fair.py, e_summary.py). Tablolar: `D:\ISEF2\Plan\Plan_v10\why\P6\`. MCR-C etiketleri açılmadı; bu çalışmada hiçbir yöntem etiketlerle ayarlanmadı. Gözlem ile çıkarım ayrı işaretlenmiştir (G = gözlem, Ç = çıkarım).

## 0. Önce kısa cevap (neden)

1. G: Ölçüm gürültüsü zs_rank'in tavanı değildir. AmiE'de (üç substrat), GOase'de ve PafA'da gürültü tavanı yaklaşık 0,90 ile 0,99 arasındadır, zs_rank ise 0,49 / 0,51 / 0,66 / 0,64 / 0,47 değerindedir; yani tavanın kabaca yarısı ile üçte ikisi arasında. Gürültünün gerçekten sınırlayıcı olduğu tek yer SrIRED ve PcIRED'dir (tavan yaklaşık 0,59 ve 0,54; zs_rank 0,37 ve 0,21). Ç: AmiE ve GOase'deki boşluk ölçüm hatasından değil modelin gördüğü şeyden (evrimsel tolerans) etiketin ölçtüğü şeyden (iyileşme) farklı olmasından gelir.
2. G: AmiE ACT ve PR'de ilk-26'nın isabetleri gürültü eşiğinin hemen üstündedir: ACT'de 10 isabetin 9'u sınırda (ζ 0,15-0,30), 1'i güçlü (R89E, ζ 0,305); PR'de 6 isabetin 5'i sınırda, 1'i güçlü (R89E, 0,340); IB'de 4 isabetin 4'ü sınırda ve üçü eşiğin 0,004 içindedir (A28K 0,1526, R89E 0,1540, K93E 0,1543). ζ > 0,30 eşiğinde 1/15, 1/47, 0/142. Sinonim SD'si (0,09 / 0,11 / 0,07) ile ölçülürse ilk-26 isabetlerinin hiçbiri eşikten 2 SD uzakta değildir.
3. G: IB ile ACT/PR arasındaki fark tek bir nedenden gelmez. Dört birleşen etken ölçüldü: (a) IB'de ζ dağılımı yukarı kaymıştır (ζ medyanı -0,22 karşı -0,94 / -0,84; ζ > -0,1 olanlar %37 karşı %9-10), böylece "iyileştirici" tolere edilen varyantların üst kuyruğu olur (tolere edilenler içinde %11,2 karşı %4,5 / %5,7); (b) iyileştiricilerin %35'i (168/483) uç bölgededir; (c) iyileştiriciler konumlarda çok daha kümelidir (ICC 0,44 karşı 0,19 / 0,12; tasarım etkisi 8,6 karşı 4,2 / 3,1; etkin bağımsız iyileştirici sayısı 56, 21 ve 39); (d) zs_rank'in tolere edilenler içindeki ayırma gücü IB'de neredeyse yoktur (iç bölge, tolere: AUROC 0,55 karşı 0,73 / 0,69). Okuma derinliği IB'nin yüksek iyileştirici oranını açıklamaz.
4. G: IB'nin ilk-26 sonucu (4 isabet, rastgele beklenti 2,02) şansa uyumludur: hipergeometrik p = 0,138; konum-blok permütasyonu p = 0,17 (20.000 çekiliş). Ç: IB'de zs_rank'in başarısız olduğu ya da başarılı olduğu söylenemez; test bu etiket tanımıyla ayırt edici değildir.

## 1. Gürültü tavanı (plan bölüm A)

### 1.1 Yöntem

Gözlenen etiket Y = T + e. Her varyant için e'nin SD'si (se) ölçüm bilgisine göre tahmin edildi. Tavan: T'yi bilen mükemmel bir öngörücünün Y ile alabileceği en yüksek Spearman ve eşik etiketi için AUROC. İki yol: (i) çözümsel zayıflama (split-half Spearman'dan Spearman-Brown ile sqrt(R)); (ii) simülasyon: T için ampirik-Bayes sonsalı (normal öncül, heteroskedastik ML ile m ve tau^2; AmiE'de tolere edilen ve ölü varyantlar için ayrı öncül), T çekilir, Y' = T + e üretilir, Spearman(T, Y') ve AUROC(T, 1[Y' > eşik]) 100 tekrarda ortalanır. Çıktı: `A5_ceiling_summary.csv`, `A1_amie_ceiling.csv`, `A2_goase_ired_pafa.json`.

AmiE için üç gürültü modeli: (a) replikat farkının RMS'i okuma derinliği x rejim (tolere / ölü) kovalarında; se = RMS / 2 (iki replikat ortalaması), `A1_amie_se_strata.csv`; (b) aynı fark için sağlam (MAD) SD; (c) makalenin sinonim SD'si (ACT 0,09; PR 0,11; IB 0,07; ham dosyada sinonim satırı yoktur, değer `VERI_NOTU.md` bölüm 3'ten). Replikatlar aynı kütüphaneyi ve aynı seçilim-öncesi okumaları paylaşır; bu yüzden (a) ve (b) gürültünün alt sınırıdır, tavanları üst sınırdır. (c) ise büyük olasılıkla üst sınırdır (aşağıda gerekçe).

### 1.2 Sonuçlar

| Manzara | Gürültü kaynağı | zs_rank gözlenen Spearman | Tavan (Spearman) | Tavanın yüzdesi |
|---|---|---|---|---|
| AmiE ACT | replikat split-half + SB | 0,493 | 0,985 | %50 |
| AmiE ACT | EB simülasyonu, RMS / MAD / sinonim | 0,493 | 0,901 / 0,990 / 0,992 | %55 / %50 / %50 |
| AmiE PR | split-half + SB; RMS / MAD / sinonim | 0,510 | 0,982; 0,962 / 0,988 / 0,984 | %52-53 |
| AmiE IB | split-half + SB; RMS / MAD / sinonim | 0,663 | 0,986; 0,981 / 0,987 / 0,976 | %67-68 |
| AmiE, tolere varyantlar (mean_rep > -0,5) | RMS / MAD / sinonim | ACT 0,355; PR 0,348; IB 0,454 | ACT 0,966 / 0,989 / 0,867; PR 0,979 / 0,988 / 0,815; IB 0,975 / 0,984 / 0,938 | %36-41; %35-43; %46-48 |
| GOase (6.685 tekli, tek kuyu) | plaka-içi CV %6,7 + kontrol ortalaması hatası = ln-SD 0,072; en kötü: + plakalar-arası %10,2 = 0,125; toplamsal 0,012 | 0,637 | 0,983 / 0,974 | %65 |
| SrIRED (n 1207) | dosyadaki sigma (ln ölçeği), EB | 0,374 | 0,593 | %63 |
| PcIRED (n 750) | dosyadaki sigma (ln ölçeği), EB | 0,215 | 0,535 | %40 |
| PafA (n 1016) | p-değerinden ima edilen se_ln 0,15-0,31 (KABA) | 0,467 | 0,98-0,99 | %47-48 |
| BglB, PjxA, GDH | yerel dosyada hata yok (tek kcat değeri) | | hesaplanamadı | |

İyileştirici AUROC tavanı (eşik etiketi, T bilinen öngörücü): AmiE PR ve IB için 0,99 civarı (RMS ve MAD); ACT için RMS modelinde 0,83, MAD'de 0,999, sinonim modelinde 0,993; GOase için 0,9998 (en kötü durumda 0,995); SrIRED 0,77 ve PcIRED 0,72. Gözlenen zs_rank AUROC'ları: ACT 0,861, PR 0,828, IB 0,705, GOase 0,866, SrIRED 0,647, PcIRED 0,556.

Okuma ve yorum:

* G: ACT'de gözlenen AUROC (0,861) RMS-tabanlı tavanı (0,829) aşıyor. Ç: RMS-tabanlı gürültü modeli (replikat farkının ağır kuyruklu aykırı değerleriyle şişmiş) ACT'de gürültüyü fazla büyük gösteriyor; gerçek tavan RMS ile MAD arasında, büyük olasılıkla MAD'e yakın. Bu nedenle ACT için "tavan 0,83" ifadesi kullanılmamalı.
* G: Sinonim SD'si üst sınır niteliğindedir: ACT'de ζ > -0,3 olan 1.291 varyantın hepsi nötr olsaydı ve gürültü sinonim SD'sinde olsaydı ζ > 0,15'te 118 yanlış iyileştirici beklenirdi, oysa gözlenen toplam 88'dir (PR: 86 beklenen karşı 120 gözlenen; IB: 39 karşı 483, `B3_synonymous_false_positive.csv`). Ç: ACT'de sinonim SD'si amino asit düzeyindeki ζ'nın gürültüsünü aşar (muhtemelen kodon ortalaması alınmış değerlerde gürültü daha düşüktür; makaleden doğrulanmadı).
* G: Gözlenen iyileştiriciler içinde beklenen yanlış-pozitif payı (EB sonsalı ile P(T <= 0,15 | Y) toplamı): ACT 12 (MAD) / 23 (RMS) / 52 (sinonim) / 88; PR 13 / 19 / 68 / 120; IB 53 / 68 / 126 / 483. Yani %11-%26 (replikat modelleri) ile %26-%59 (sinonim SD'si) aralığı. Bu aralık gerçek değeri çerçeveler, nokta tahmin değildir.
* G: PafA'da 96 iyileştiricinin 94'ü (oran >= 1,5) WT dağılımına karşı kcat bootstrap p < 0,05, 81'i p < 0,01; hiçbirinde "limit" bayrağı yoktur (`Parameter_Summary.csv`). |ln oran| > 0,4 olan 627 varyantta ima edilen se_ln medyanı 0,31 (çeyrekler 0,23-0,42), iyileştiricilerde 0,15. Ç: PafA etiketi gürültü bakımından sağlamdır; tavan sayısı yalnız kaba bir ima ile verilmiştir ve karar kanıtı değildir.
* G: GOase iyileştiricileri (4 varyant, oran 2,133 / 1,840 / 1,664 / 1,514): P(gerçek oran >= 1,5) sırasıyla 1,00 / 1,00 / 0,92 / 0,55 (plaka-içi gürültü; en kötü durumda 1,00 / 0,95 / 0,80 / 0,53). 1,2-1,5 aralığındaki 27 varyantın gürültüyle eşiği aşması beklentisi 0,9 (en kötü durumda 3,1), yani gerçek iyileştirici sayısının beklentisi 4,4 (en kötü durumda 6,4) olur. zs_rank'in 4 pozitif üzerindeki AUROC'unun standart hatası 0,085 (pozitiflerin yüzdelikleri 0,974 / 0,943 / 0,932 / 0,613); etiket gürültüsü altında yeniden çekimde ortalama 0,90 (SD 0,04). Ç: GOase'de başarısızlığın nedeni etiket gürültüsü değil dört pozitifin sıralama yüzdeliklerinin yayılmasıdır; en kötü sıralı iyileştirici (oran 1,514, sıra 2584) aynı zamanda eşikte yarı yarıya belirsizdir.
* G: SrIRED/PcIRED'de tavan düşüktür ve tavan ile zs_rank arasındaki boşluk küçülür (SrIRED'de %63, PcIRED'de %40); normal-EB'ye göre 81/83 gözlenen iyileştiricinin yaklaşık 72/68'i yanlış-pozitif beklenir (normal öncül kuyruğu fazla büzer, bu yüzden bu kötümser bir tahmindir; sigma-güvenli sayılar (ln oran - 1,96 sigma > 0) 4 ve 7). Bu manzaralarda zs_rank'in düşük Spearman'ının önemli bir kısmı gürültüden gelir.

Sonuç (i): zs_rank tavandan AmiE ve GOase'de 0,3-0,5 Spearman birim uzaktadır; bu boşluk ölçüm gürültüsüyle açıklanamaz. IRED manzaralarında ise gürültü tavanı zaten 0,5-0,6'dadır.

## 2. AmiE iyileştiricileri güce göre (plan bölüm B)

Çıktı: `B1_top26_hits_detail.csv`, `B1_top26_strength_summary.csv`, `B2_auroc_by_threshold.csv`, `B3_synonymous_false_positive.csv`. AUROC aralıkları 341 konumdan konum-bootstrap (1000 tekrar) %95.

### 2.1 İlk-26 isabetlerinin gücü

| | ACT | PR | IB |
|---|---|---|---|
| ζ > 0,15 isabet (rastgele beklenti) | 10 (0,36) | 6 (0,50) | 4 (2,02) |
| sınırda (0,15-0,30) / güçlü (> 0,30) | 9 / 1 | 5 / 1 | 4 / 0 |
| replikat-onaylı (DR) isabet | 10 | 6 | 1 |
| ζ > 0 isabet (rastgele beklenti) | 20 (1,27) | 17 (1,36) | 20 (5,82) |
| (ζ - 0,15)/se > 2, MAD-se / RMS-se / sinonim SD | 7 / 3 / 0 | 3 / 1 / 0 | 0 / 0 / 0 |
| EB sonsalıyla beklenen yanlış-pozitif isabet (RMS) | 2,1 | 1,4 | 1,9 |
| isabet konum sayısı | 7 | 5 | 4 |
| en küçük / medyan isabet ζ | 0,166 / 0,224 | 0,164 / 0,204 | 0,153 / 0,154 |
| ζ > 0,30'da isabet / K | 1 / 15 | 1 / 47 | 0 / 142 |

G: İlk-26 listesi üç substratta tıpatıp aynı 26 varyanttır (`C4_top26_overlap_zeta.csv`; her ikili kesişim 26). Aynı liste üç ilişkili etiket kümesinde okunur (ACT-PR ζ korelasyonu 0,83). Hem ACT hem PR hem IB'de aynı varyantlar yinelenir: A28K (ζ 0,269 / 0,168 / 0,153), R89E (0,305 / 0,340 / 0,154), R89D (0,221 / 0,221 / 0,105), A312P (0,266 / 0,187 / -0,027), G148N (0,181 / 0,164 / 0,016). Üç substrattan en az ikisinde ζ > 0,15 olan yalnız 5 isabet vardır.

G: ζ > 0 için ilk-26'daki 20/26 isabet (IB, rastgele beklenti 5,8; p ~ 5e-9 hipergeometrik; konum-permütasyon p < 5e-5) zs_rank'in IB'de "hafif pozitif" varyantları bulduğunu, ama eşiği (0,15) aşanları bulmakta zorlandığını gösterir: zenginleşme eşik büyüdükçe düşer.

### 2.2 AUROC ve eşik

zs_rank AUROC (konum-bootstrap %95 aralığı):

| Etiket | ACT | PR | IB |
|---|---|---|---|
| ζ > 0 | 0,848 [0,811-0,880] (K 306) | 0,842 [0,810-0,869] (K 328) | 0,796 [0,767-0,824] (K 1394) |
| ζ > 0,15 | 0,861 [0,802-0,911] (K 88) | 0,828 [0,791-0,866] (K 120) | 0,705 [0,654-0,751] (K 483) |
| ζ > 0,30 | 0,827 [0,715-0,938] (K 15) | 0,792 [0,736-0,865] (K 47) | 0,642 [0,559-0,713] (K 142) |
| ζ > 0,50 | K = 0 | 0,723 [0,586-0,874] (K 9) | 0,665 [0,489-0,791] (K 43) |
| DR | 0,864 [0,798-0,919] (K 76) | 0,828 [0,786-0,870] (K 104) | 0,697 [0,646-0,745] (K 424) |
| ζ > 0,15, yalnız tolere (mean_rep > -0,5) | 0,742 [0,649-0,822] | 0,678 [0,617-0,733] | 0,599 [0,542-0,658] |
| ζ > 0,15, iç bölge ve tolere | 0,729 [0,624-0,829] | 0,693 [0,635-0,744] | 0,546 [0,491-0,604] |

G: ACT ve PR'de AUROC eşikle çok az düşer (0,86 -> 0,83; 0,83 -> 0,79) ve aralıklar geniştir; IB'de belirgin düşer (0,80 -> 0,71 -> 0,64). G: ζ > 0,30'da ESM-2 tek başına (ACT 0,849; PR 0,816) zs_rank'ten (0,827; 0,792) yüksektir (K 15 ve 47, aralıklar örtüşür); IB'de SaProt tek başına zs_rank'i geçer (ζ > 0,15, iç ve tolere: 0,630 karşı 0,546; ESM-1v 0,465). Dikkat: ACT'de K = 15 ve PR'de K = 9 olduğundan aralıklar çok geniştir.

### 2.3 Sinonim gürültüsünden beklenen yanlış-pozitif oranı

Gerçek ζ sinonim ortalamasında olan nötr bir varyantın ζ > 0,15 çıkma olasılığı (normal, makale SD'si): ACT %9,1; PR %6,1; IB %1,1 (ζ > 0,30 için %0,14 / %0,18 / %0,0005). Bu olasılıklar iyileştirici tabanından (%1,4 / %1,9 / %7,8) büyük ya da karşılaştırılabilirdir; yani ACT ve PR'de ζ > 0,15 eşiği sinonim gürültüsünün 1,3-1,5 SD'si içindedir ve eşiğin kendisi gürültü tabanından ayrı bir "iyileştirici" tanımı değildir. G (yukarıdaki üst sınır kontrolü): sinonim SD'si ile beklenen yanlış-pozitif sayısı ACT'de gözlenen K'yi aşar; bu SD'nin amino asit düzeyi ζ için fazla büyük olduğu anlamına gelir; ayrıca sınırın olduğu gerçek bir ayrım yapılamaz.

## 3. IB neden ACT ve PR'den farklı (plan bölüm C)

Çıktı: `C1_substrate_profile.csv`, `C2_structure_descriptive.csv`, `C3_top26_permutation.csv`, `C3_enrichment_curve_perm.csv`, `C3b_position_decomposition.csv`, `C3b_top26_position_density.csv`, `C4_top26_overlap_zeta.csv`, `A1_amie_se_strata.csv`.

### 3.1 Etiket dağılımı ve iyileştirici tabanı

| | ACT | PR | IB |
|---|---|---|---|
| n / K (ζ > 0,15) / pay | 6289 / 88 / %1,40 | 6291 / 120 / %1,91 | 6228 / 483 / %7,76 |
| ζ medyanı, SD, alt sınır | -0,94; 1,21; -10,5 | -0,84; 0,70; -10,0 | -0,22; 0,38; -2,28 |
| ζ > -0,1 olan pay | %8,7 | %9,6 | %37,3 |
| tolere (mean_rep > -0,5) n; iyileştirici payı içinde | 1961; %4,5 | 2103; %5,7 | 4327; %11,2 |
| uç bölge (1-15, 323-341) iyileştirici / iç bölge iyileştirici | 53 / 35 | 48 / 72 | 168 / 315 |
| uç bölge iyileştirici payı / iç bölge payı | %8,5 / %0,62 | %7,7 / %1,27 | %27,7 / %5,60 |
| okuma derinliği medyan [Q1; Q3]; <= 30 okuma payı | 108 [51, 208]; %14,8 | 99 [46, 187]; %16,6 | 58 [28, 112]; %27,8 |
| ζ ortalaması, uç / iç bölge | -0,63 / -1,23 | -0,44 / -0,96 | -0,02 / -0,33 |

G: IB'de ζ dağılımı dar ve yukarı kaymıştır; iyileştirici etiketi büyük ölçüde tolere edilenlerin üst kuyruğudur, ACT ve PR'de ölü varyantların büyük kütlesi iyileştiricileri seyrek bırakır. Ç (IB'de WT'nin bu substratta zayıf başlamasıyla açıklanabilir; makaleden doğrulanmadı): Aynı 0,15 eşiği üç substratta farklı şeyleri ölçüyor: ACT/PR'de nadir bir hafif iyileşme, IB'de geniş bir "WT'den biraz iyi" bölgesi.

### 3.2 Okuma derinliği

Tolere rejimde okuma derinliğine göre iyileştirici payı (`A1_amie_se_strata.csv`):

| okuma | 1-15 | 16-30 | 31-60 | 61-120 | 121-250 | > 250 |
|---|---|---|---|---|---|---|
| ACT | %13,5 | %7,5 | %7,1 | %2,7 | %3,6 | %4,2 |
| PR | %15,1 | %8,0 | %5,8 | %4,4 | %5,4 | %5,4 |
| IB | %14,9 | %11,8 | %10,3 | %11,2 | %10,0 | %11,3 |

G: ACT ve PR'de düşük okumalı varyantlar fazla iyileştirici verir (gürültü kaynaklı şişme belirtisi); IB'de 31 ve üstü okumada pay %10-11 ile sabittir. Ç: IB'nin yüksek iyileştirici tabanı düşük okuma derinliğinin ürünü değildir; tersine ACT/PR'nin düşük okumalı kovalarında gürültü iyileştirici sayısını şişirmiş görünür. Replikat farkından se, tolere rejimde okuma derinliği 15 altında 0,06-0,10, 120 üstünde 0,02-0,05 (`se_of_mean`; MAD sürümü daha küçüktür).

### 3.3 Konum kümelenmesi

| | ACT | PR | IB |
|---|---|---|---|
| iyileştirici konum (rastgele atamada beklenen ± SD) | 43 (78 ± 3) | 67 (102 ± 3) | 99 (262 ± 6) |
| >= 3 / >= 8 iyileştiricili konum | 10 / 3 | 13 / 1 | 56 / 25 |
| ilk 5 / ilk 10 konumun iyileştirici payı | %41 / %59 | %26 / %40 | %17 / %32 |
| konum-içi sınıf-içi korelasyon (ICC) | 0,186 | 0,120 | 0,441 |
| tasarım etkisi; etkin bağımsız iyileştirici | 4,2; 21 | 3,1; 39 | 8,6; 56 |

G: Üç substratta da iyileştiriciler konumlarda kümelidir (rastgele atamada beklenenin yarısı kadar konum). ACT'de iyileştiricilerin %59'u 10 konumdadır (ACT'de 3 konumda 8 ve üzeri iyileştirici). IB'de kümelenme en güçlüdür ama iyileştirici sayısı da en büyüktür, böylece konum sayısı (99) ve etkin sayı (56) yine en yüksektir. Ç: Varyant düzeyi p-değerleri üç substratta da bağımsızlık varsayımı yüzünden iyimser olabilir; IB'de en fazla.

### 3.4 Yapı betimi (AlphaFold P11436, iç bölge, yalnız betimsel)

G: İyileştirici konumlar katalitik kalıntılara (E59, K134, C166; en küçük atom uzaklığı) daha yakın değildir: iyileştirici konum medyanı 16,3 / 16,8 / 13,5 Å, iyileştirici olmayan 13,6 / 13,3 / 13,7 Å; yakınlıkla konum düzeyi AUROC 0,42 / 0,38 / 0,50. Konumun 10 Å içindeki CB komşu sayısı (gömülme vekili) iyileştirici konumlarda düşüktür (medyan 15,0 / 13,5 / 16,0 karşı 19; açıklık AUROC 0,60 / 0,70 / 0,59). İlk-26'nın 14 konumunun katalitik uzaklık medyanı 17,6 Å. Ç: Bu, bilinen malonil-CoA redüktaz iyileştiricilerinin ligandtan 22-28 Å uzakta olmasıyla yön olarak uyumludur; "aktif bölgeye yakınlık" iyileştirici önceliği olarak desteklenmemiştir. Tek enzim ve yalnız betimsel.

### 3.5 İlk-26 isabet örüntüsü şansa uygun mu (konum permütasyonu)

Null: konum başına iyileştirici sayısı konumlar arasında rastgele karıştırılır, konum içinde rastgele yerleştirilir; ilk-26 listesi sabit (20.000 çekiliş; kod: `perm_null` işlevi, `c_ib.py`). p_perm, hipergeometriğe ek olarak konum kümelenmesini hesaba katar.

| Substrat | Tanım | n | K | beklenen | gözlenen | p hipergeom. | p permütasyon | SD oranı |
|---|---|---|---|---|---|---|---|---|
| ACT | ζ > 0,15 | 6289 | 88 | 0,36 | 10 | 7,5e-13 | < 5e-5 | 1,13 |
| ACT | ζ > 0,30 | 6289 | 15 | 0,06 | 1 | 0,060 | 0,055 | 1,01 |
| ACT | DR | 6289 | 76 | 0,31 | 10 | 1,6e-13 | < 5e-5 | 1,10 |
| ACT | iç bölge ve okuma-güvenilir | 3934 | 19 | 0,13 | 4 | 5,4e-6 | < 5e-5 | 0,99 |
| PR | ζ > 0,15 | 6291 | 120 | 0,50 | 6 | 7,2e-6 | 2,5e-4 | 1,07 |
| PR | ζ > 0,30 | 6291 | 47 | 0,19 | 1 | 0,177 | 0,156 | 1,10 |
| PR | iç bölge ve okuma-güvenilir | 4204 | 55 | 0,34 | 5 | 1,7e-5 | 1,0e-4 | 1,00 |
| IB | ζ > 0,15 | 6228 | 483 | 2,02 | 4 | 0,138 | 0,174 | 1,25 |
| IB | ζ > 0,30 | 6228 | 142 | 0,59 | 0 | 1,0 | 1,0 | 1,19 |
| IB | DR | 6228 | 424 | 1,77 | 1 | 0,84 | 0,74 | 1,25 |
| IB | iç bölge, ζ > 0,15 | 5621 | 315 | 1,46 | 4 | 0,055 | 0,094 | 1,23 |
| IB | iç bölge ve okuma-güvenilir | 4037 | 249 | 1,60 | 2 | 0,48 | 0,37 | 1,16 |

G: ACT ve PR'nin ilk-26 zenginleşmesi konum-kümelenmesi, uç bölge, düşük okuma ve DR ayrımlarının hepsinde kalır; SD oranı yalnız 1,0-1,13 olduğundan konum kümelenmesi bu iki substratta p-değerini az değiştirir. IB'de SD oranı 1,16-1,27'dir ve ilk-26 isabeti her tanımda şansın içindedir (en düşük p 0,055-0,094, iç bölge tanımında). ζ > 0,30 tanımında hiçbir substratta ilk-26 testi kaydedilebilir güce sahip değildir (aşağıda bölüm 4).

Zenginleşme eğrisi (birincil tanım, `C3_enrichment_curve_perm.csv`): ACT EF 35,7 (k 10), 27,5 (26), 15,7 (50), 12,1 (100), 10,4 (200), 6,4 (500); PR 15,7, 12,1, 9,4, 9,4, 6,8, 4,4; IB 3,9, 2,0, 1,3, 1,7, 1,9, 2,1 (k 500'de p < 1e-4). Ç: IB'de zs_rank'in üst 500'ü iyileştiricilerde ~2 kat zenginleşir; ilk-26 bunun gürültülü bir kesitidir.

### 3.6 Konum düzeyi ve konum-içi ayrışma

`C3b_position_decomposition.csv`:

| | ACT | PR | IB |
|---|---|---|---|
| konum-düzeyi AUROC (konum ortalama zs_rank; konumda >= 1 iyileştirici) | 0,794 | 0,809 | 0,707 |
| konum-içi AUROC (iyileştirici ve olmayan varyantı olan konumlarda, ağırlıklı) | 0,742 | 0,673 | 0,586 |
| ilk-26 isabet; yalnız konum yoğunluğuna dayalı beklenti; rastgele beklenti | 10; 1,71; 0,36 | 6; 2,22; 0,50 | 4; 1,69; 2,02 |
| zs_rank yüzdeliği, iç bölge iyileştiriciler (ortalama) | 0,82 | 0,81 | 0,63 |

G: IB'de zs_rank'in seçtiği 14 konum iyileştirici yoğunluğu bakımından ortalamanın altındadır (beklenti 1,69 < 2,02); ACT ve PR'de hem konum seçimi hem konum-içi sıralama katkı verir (10 karşı 1,71; 6 karşı 2,22). IB iç-bölge iyileştiricileri zs_rank dizisinde ortalama yüzdelik 0,63'tedir (ACT/PR'de 0,81-0,82), yani zs_rank bu iyileştiricileri neredeyse rastgele sıralar.

### 3.7 IB ve ACT/PR farkının ölçülü cevabı

Gözlem: (1) iyileştirici etiketi IB'de tolere edilenlerin geniş bir üst kuyruğu (%11,2), ACT/PR'de seyrek (%4,5-5,7); (2) iyileştiricilerin %35'i uçlarda; (3) kümelenme en güçlüsü; (4) zs_rank'in iç-tolere AUROC'u 0,55 (ACT 0,73, PR 0,69); (5) üç substratın ζ korelasyonları ACT-PR 0,83, ACT-IB 0,32, PR-IB 0,37; ACT iyileştiricisinin PR'de de iyileştirici olma olasılığı %57 (taban %2,0), IB'de %34 (taban %7,7); IB iyileştiricisinin ACT'de olma olasılığı %6,4 (taban %1,4) (`D3_cross_substrate_improver_agreement.csv`). Çıkarım: ACT ve PR'de zs_rank bir "genel olarak tolere ve hafif iyi" varyant listesi çıkarır ve ACT/PR iyileştiricilerinin çoğu bu türdendir; IB iyileştiricilerinin büyük kısmı bu listeyle örtüşmeyen, substrata özgü ya da uç bölge kaynaklı iyileşmelerdir ve PLM tolerans skoru bunları ayırt etmez. Bu çıkarımın doğrudan bir mekanizma testi yoktur.

## 4. Adil bir "iyileştirici bulma" benchmark'ı neyi gerektirir (plan bölüm D)

Çıktı: `D1_definitions_top26.csv`, `D2_power_k26.csv`, `D3_cross_substrate_improver_agreement.csv`.

* Tanım duyarlılığı (ilk-26, rastgele beklentiye karşı; p_perm): ζ > sinonim ort. + 2 SD (ACT 0,21; PR 0,20; IB 0,13): ACT 7/49 (beklenen 0,20; p < 5e-5), PR 3/78 (0,32; p 0,011), IB 5/548 (2,29; p 0,12). ζ > sinonim ort. + 3 SD: ACT 1/15 (p 0,057), PR 1/44 (p 0,15), IB 0/320 (p 1,0). Üç substratın en az ikisinde ζ > 0,15 (6090 ortak varyant; 69 varyant, 34 konum): ilk-26'da 5 isabet, beklenen 0,29, p_perm 1e-4 (ACT, PR) ve 5e-4 (IB; aynı liste aynı etiket kümesi, bu nedenle üç ayrı kanıt değildir). Üçünün hepsinde ζ > 0,15: 2/26, beklenen 0,11, p_perm 0,013-0,015. G: gürültü tabanına ve çoklu-substrat tutarlılığına bağlanan tanımlarla IB sonucu da ACT/PR ile aynı yöndedir; ama dayandığı isabetler aynı beş varyanttır (A28K, R89E, R89D, A312P, G148N) ve etiket IB'nin kendi oyunu dışında kalan ACT/PR oylarına bağlıdır.
* Güç (ilk-26, p < 0,05 için gerekli en az isabet; EF 3, 5, 8'de güç, ikili terimli yaklaşım): ζ > 0,15, ACT 3 isabet (0,09 / 0,27 / 0,57); PR 3 (0,18 / 0,46 / 0,78); IB 5 (0,76 / 0,99 / 1,0). ζ > 0,30: ACT 2 isabet (0,01 / 0,04 / 0,09), PR 2 (0,11 / 0,25 / 0,47), IB 3 (0,26 / 0,58 / 0,88). Ç: ζ > 0,30 ile ACT ve PR'de ilk-26 testi EF 5'te bile %25'in altında güçtedir; "güçlü iyileştirici bulamadı" sonucu bilgi taşımaz.
* Bağımsız birimler: izin verilen birim konum ve enzimdir. Etkin bağımsız iyileştirici sayısı 21 / 39 / 56 (88 / 120 / 483 yerine); konum sayısı 43 / 67 / 99; ACT ve PR aynı enzimin ilişkili iki okumasıdır; ilk-26 listesi üç substratta aynıdır.

Benchmark gereksinimleri (çıkarım, sayısal dayanaklı):

1. İyileştirici tanımı deneyin kendi gürültü tabanına bağlı olmalı (WT ya da sinonim replikat SD'si; tercihen WT + 2-3 SD), ve ayrıca ham eşik ile replikat/çoklu-koşul onayı birlikte bildirilmeli; sınırda (ham eşik ile 2 SD arası) ve güçlü iyileştiriciler ayrı sayılmalı. AmiE'de ham eşiğin hemen üstündeki isabetler (9/10, 5/6, 4/4) kanıtın büyük kısmıdır.
2. Test birimi varyant değil konum olmalı; p-değeri konum-blok permütasyonuyla verilmeli (SD oranı 1,0-1,27).
3. Taban oranı (K/n) bildirilmeli ve zenginleşme tavanı (1/taban: ACT 71, PR 52, IB 13) ile karşılaştırılmalı; tolere edilenler içindeki AUROC (iyileştirici, WT-benzeri varyanta karşı) ayrıca verilmeli, çünkü zararlı/tolere ayrımı ilk-26'yı gölgede bırakıyor (ACT tüm AUROC 0,86, tolere içi 0,74; IB 0,71 ve 0,60).
4. Uç bölge (1-15, 323-341) ve düşük okumalı varyantlar ayrı katmanlarda bildirilmeli ya da dışlanmalı; IB'de iyileştiricilerin %35'i uçta.
5. Aynı liste birden fazla ilişkili etiket kümesinde okunuyorsa tek kanıt birimi sayılmalı.
6. Güç tablosu önceden yazılmalı: 26 yuvada p < 0,05 için ACT/PR'de >= 3 isabet gerekir; ζ > 0,30 gibi seyrek etiketlerde sıfır sonucu EF 5'i bile dışlamaz.
7. Yeni enzimlerde varyant başına replikat SE ya da sinonim kontrolü ve >= 30 bağımsız iyileştirici konum hedeflenmeli; AmiE'de 43-99 konum bile ilk-26 için ancak büyük EF'yi ayırt eder.

## 5. Daha iyi yöntem için hipotezler (bu bulgulardan çıkanlar)

Bunlar önceden yazılmış, test edilmemiş hipotezlerdir. Yeni enzim testlerinde etiketler yöntem kesinleştikten sonra açılmalıdır.

H1. Hedef işlev tolerans değil "tolere edilenlerin üst kuyruğu"dur; ikinci aşama gerekir.
 Kanıt: zs_rank'in AUROC'u tüm varyantlarda 0,86 / 0,83 / 0,71 iken yalnız tolere edilenlerde 0,74 / 0,68 / 0,60 ve iç bölge-tolere edilenlerde 0,73 / 0,69 / 0,55 (`B2_auroc_by_threshold.csv`); IB'de iyileştirici yüzdeliği 0,63.
 Sınama: yeni enzimlerde (hedef: >= 10 yeni küme) iki aşamalı kural (aşama 1: zs_rank'ten kapı; aşama 2: kapı içinde etiketten bağımsız özelliklerle yeniden sıralama) ile zs_rank'i tolere-içi AUROC ve konum-permütasyon p'siyle karşılaştır; üç aday aşama-2 özelliği önceden ilan edilir (H2, H3, H5).

H2. Konum-önce, varyant-sonra karar ve konum başına üst sınır.
 Kanıt: ilk-26 yalnız 14 konumda; G148'de 4 ve Q288'de 4 varyant, isabetler 7 / 5 / 4 konumda; konum-düzeyi AUROC 0,71-0,81, konum-içi AUROC 0,59-0,74; ICC 0,12-0,44 (`C3b_*`, `C1_*`).
 Sınama: ilk-26'yı konum başına en çok 2 varyantla sınırlayan kural, ilgisiz bir konum-önceliklendirme (konum puanı = konum ortalama zs_rank ya da yüzde yüzü) ile karşılaştırılır; ölçü: bağımsız konum sayısı ve H/k; yeni enzimlerde ve v9 yoğun panellerin aynı yönde (+0,03 H/k, 3 küme) verisiyle çelişip çelişmediği raporlanır.

H3. Yüzeysel/az gömülü konumlar için önsel; aktif bölgeye yakınlık için değil.
 Kanıt: iyileştirici konumlarda CB komşu sayısı daha düşük (medyan 13,5-16,0 karşı 19; açıklık AUROC 0,59-0,70), katalitik kalıntıya uzaklık AUROC'u 0,38-0,50 (`C2_structure_descriptive.csv`); bilinen malonil-CoA redüktaz iyileştiricileri ligandtan 22-28 Å uzakta.
 Sınama: ekibin store dosyalarındaki RSA/komşu sayısı özelliklerini 76 kümede etiketlerden bağımsız önsel olarak zs_rank'e ekle (örn. rank toplamına açıklık sıra puanı); ölçü: kümeler arası ortalama iyileştirici-AUROC farkı ve konum-bootstrap; yalnız bir AmiE manzarasından çıktığı için küme sayısı küçükse betimsel kal.

H4. İyileşme substrata özgü ise (IB) PLM tolerans skoru yeterli olmaz; substrat/cep bilgisi ya da çoklu-koşul tutarlılığı gerekir.
 Kanıt: ζ korelasyonları ACT-PR 0,83, ACT-IB 0,32; ACT iyileştiricisinin IB'de de iyileştirici olma olasılığı %34 (taban %7,7), tersi %6,4 (taban %1,4); zs_rank'in isabetleri üç substratta aynı beş varyanttır (A28K, R89E, R89D, A312P, G148N); IB iç-tolere AUROC 0,55.
 Sınama: iki substratlı ya da iki koşullu yeni enzim manzaralarında (örneğin ProteinGym çok-koşullu, EnzyArena panelleri) iyileştirici etiketini "iki koşulda da" ve "yalnız bir koşulda" olarak ayır; zs_rank'in her ikisindeki AUROC'unu karşılaştır; yalnız tek koşullu iyileştiricilerde AUROC düşüyorsa bu hipotez desteklenir.

H5. Üye ağırlığı etiket türüne bağlı: iyileştirici uç noktasında tek model bazen topluluktan iyi.
 Kanıt: IB iç-tolere AUROC'ta SaProt 0,630, ESM-1v 0,465, zs_rank 0,546; ζ > 0,30'da ESM-2 tek başına ACT 0,849 / PR 0,816 karşı zs_rank 0,827 / 0,792; 76 kümede SaProt tek başına 0,590 karşı zs_rank 0,566 (görev notu).
 Sınama: yeni enzimlerde "eşit ağırlıklı sıra toplamı" ile "SaProt-ağırlıklı" ve "etiket kullanmayan uyum-ağırlıklı" (modeller arası sıra uyumuna göre) sürümlerini önceden ilan edip karşılaştır; küme bootstrap güven aralığıyla; AmiE'den ağırlık ayarlanmaz.

H6. Karar çıktısı belirsizlik taşımalı ve eşik yerine bant vermeli.
 Kanıt: ilk-26 isabetlerinin 9/10, 5/6 ve 4/4'ü sınırda; IB'nin üç isabeti eşiğin 0,004 içinde; sinonim SD'si ile hiçbir isabet 2 SD uzakta değil; DR isabetleri ACT 10/10, PR 6/6, IB 1/4; sinonim SD'sine göre gözlenen iyileştiricilerde yanlış-pozitif payı ACT %59, PR %56, IB %26 (replikat modellerinde %11-26).
 Sınama: pipeline'a "iyileşme olasılığı" (ensemble sıra + konum önseli) ile sınır/güçlü ayrımı eklenir; yeni enzimde replikat SE'si olan etiketlerde (ör. IRED serileri) ölçü: güçlü iyileştirici yakalama oranı ve kalibrasyon (öngörülen olasılığa karşı gerçekleşen oran).

Önemli: H1-H6'nın hiçbiri bu raporda sınanmadı ya da etiketlerle ayarlanmadı; hepsi AmiE, GOase ve IRED/PafA keşif verisinden gelen ve yalnız yeni enzimlerde etiketler açılmadan önce kesinleştirilecek hipotezlerdir.

## 6. Sapmalar (plana göre)

1. İlk simülasyonda ölü varyantlar için düz sonsal kullanılınca ACT'de gizli iyileştirici sayısı yapay olarak şişti (eşik 0,5'te 44). Bu nedenle tolere (mean_rep > -0,5) ve ölü varyantlar için ayrı ampirik-Bayes öncülleri kullanıldı; sonuçlar bu sürümdür. Sınıf sınırı Y'ye bağlı olduğundan hafif seçim yanlılığı vardır.
2. İlk koşuda replikat-RMS gürültü modeliyle ACT iyileştirici AUROC tavanı (0,83) gözlenenin (0,861) altında çıktı; bu nedenle planlanan (c) maddesine ek olarak sağlam (MAD) SD sürümü eklendi ve üç model birlikte bildirildi.
3. Plan C2 "RSA vekili" demişti; yalnız CB komşu sayısı (10 Å) ve katalitik kalıntı atomlarına en küçük atom uzaklığı kullanıldı (RSA hesaplanmadı).
4. Plan D1 kapsamında tanım duyarlılığı ve çoklu-substrat tutarlılık etiketi ile güç tablosu (D2) ve substratlar arası iyileştirici uyumu (D3) eklendi; bunlar planda sayılan ilkelerden türetilmiş ek hesaplardır, sonuç gördükten sonra yeni test seçilmemiştir.
5. Konum permütasyonu null'unun ayrıntıları (konum başına iyileştirici sayısı karıştırılır ve konum içinde rastgele yerleştirilir) planda "konum blokları" olarak yazılmıştı; konum blokları n_p eşit olmadığından sayı-düzeyi karıştırma kullanıldı (n_p ile sınırlı).
6. PafA'da planlandığı gibi tavan sayısı yalnız kaba p-değeri çıkarımıyla verildi.

## 7. Sınırlar

Bağımsız enzim sayısı küçüktür (AmiE bir enzim; ACT ve PR ilişkili iki okuma; GOase, PafA, SrIRED, PcIRED birer küme), her enzim tek küme ve konumlar kümelenmiştir; bu yüzden hiçbir sonuç enzimler arası genelleme kanıtı değildir. Gürültü modelleri normal/lognormal varsayar; replikat-temelli gürültü gerçek gürültünün alt sınırıdır (aynı kütüphane ve ortak okuma); sinonim SD'si makale özetinden alınmıştır ve ham dosyadan doğrulanamamıştır; IRED sigma'sının bir standart hata olduğu varsayımı dosya sürümüne ve v8 belgesindeki kullanıma dayanır (bu belge sigma-güvenli iyileştirici sayısını farklı dosyada 9 verir, burada benchmark dosyasında 4 ve 7 çıktı). PafA'da varyant başına standart hata yoktur ve tavan p-değerinden kaba çıkarılmıştır. BglB, PjxA, GDH'de yerel dosyada hata bilgisi yoktur (makale değeri uydurulmadı). AmiE zs_rank ilk-26 listesi üç substratta aynı olduğundan üç sonuç bağımsız değildir. İyileştirici eşiği (0,15) makalenin tanımıdır; gürültü tabanıyla birlikte düşünüldüğünde ACT ve PR'deki isabet sayıları eşiğe yakındır. Etiketler keşif verisidir; bu rapordaki hiçbir sayı bir doğrulama sonucu değildir.
