# AmiE dış doğrulaması: kilitli analiz sonuçları (KEŞİF etiketli)

Ölçüt dosyası: `KRITERLER_AmiE_2026-12-08.md`, sha256 `8fccb8b3f5c6fc1450bb4580feb1dd761f21ef4c8936250de7ae91f1d84a37ef` (doğrulandı, değiştirilmedi). Betik: `work/evaluate_amie_locked.py`. Eşik ζ > 0,15, k = 26 ve ⌈0,01 n⌉, varyant kümesi, beraberlik kuralı, Holm ailesi ve karar sözlüğü değiştirilmemiştir. Sonuç hangi yönde çıktıysa aynen yazılmıştır. Ekip içi belgedir, yarışma raporu metni değildir.

## 0. Karar (sabit sözlük, bölüm 7)

**uyumlu, iki yeni etiketli okumada**

ACT ve PR aynı enzimin birbiriyle ilişkili iki okumasıdır (ζ korelasyonu r = 0,83); bağımsız kanıt birimi iki'den fazla sayılmaz.

Tek enzim, tek küme (bağımsız enzim sayısı = 1); enzim ve IB etiketleri ekibin görülmüş setlerinde vardır; sonuç enzimler arası genelleme kanıtı değildir.

IB etiketi: önceden skorlanmış olası (kilit bölüm 4); IB sonucu görülmemiş-veri iddiasının dayanağı sayılmaz.

| Substrat | n | K | beklenen (rastgele, ilk 26) | bulunan | EF26 | ham p | Holm p | geçer (EF26 ≥ 1,5 ve Holm p < 0,05) |
|---|---|---|---|---|---|---|---|---|
| ACT (asetamid) | 6289 | 88 | 0,364 | 10,00 | 27,49 | 7,55e-13 | 2,26e-12 | EVET |
| PR (propiyonamid) | 6291 | 120 | 0,496 | 6,00 | 12,10 | 7,16e-06 | 1,43e-05 | EVET |
| IB (izobutiramid) | 6228 | 483 | 2,016 | 4,00 | 1,98 | 0,1380 | 0,1380 | HAYIR |

Beraberlik: zs_rank için ilk-26 sınırında beraberlik yoktur (ACT: yok, PR: yok, IB: yok); ilk-%1 sınırında: ACT: yok, PR: yok, IB: yok.

### Güç ifadesi (bölüm 6, sonuçla birlikte tekrarlanır)

Rastgele seçimde ilk 26'da beklenen iyileştirici: ACT 0,364; PR 0,496; IB 2,016. Tek yönlü hipergeometrik p < 0,0167 için gereken en az isabet ve EF26 karşılığı: ACT 3 (8,25), PR 3 (6,05), IB 6 (2,98). Güç, gerçek EF = 3 için ACT 0,09, PR 0,18, IB 0,59; EF = 5 için 0,27, 0,46, 0,97; EF = 8 için 0,57, 0,78, 1,00. Bu nedenle ACT veya PR'de bir sıfır sonucu orta düzey bir zenginleşmeyi (EF yaklaşık 3-5) DIŞLAMAZ; yalnız büyük zenginleşmeyi (EF yaklaşık 8 ve üstü) dışlamaya yaklaşır. IB'de sıfır sonucu EF yaklaşık 5 ve üstünü dışlar, EF yaklaşık 3'ü ise yalnız yaklaşık %59 güçle yakalar; ayrıca IB önceden skorlanmış olabilir. Konum kümelenmesi yok sayıldığı için gerçek güç biraz daha düşüktür. Birincil karar ilk-26'ya bağlıdır; ilk %1 ve AUROC daha güçlüdür ama kararı değiştirmez.

Bu çalıştırmada yeniden hesaplanan güç tablosu (ikili terimli yaklaşık, kilit tablosunun doğrulaması):

| | ACT | PR | IB |
|---|---|---|---|
| p < 0,0167 için en az isabet (EF) | 3 (8,25) | 3 (6,05) | 6 (2,98) |
| p < 0,05 için en az isabet (EF) | 3 (8,25) | 3 (6,05) | 5 (2,48) |
| Güç, gerçek EF = 3 | 0,09 | 0,18 | 0,58 |
| Güç, gerçek EF = 5 | 0,27 | 0,46 | 0,97 |
| Güç, gerçek EF = 8 | 0,57 | 0,78 | 1,00 |
| Güç, gerçek EF = 10 | 0,73 | 0,90 | 1,00 |

Güç notu: ACT ve PR'de ilk-26 sınaması yalnız büyük zenginleşmeyi (EF yaklaşık 6-8 ve üstü) güvenle yakalar; EF 3 civarında güç %10-20'dir. Bu nedenle bu sonuç gücün altındadır ve orta düzey zenginleşmeyi dışlamaz.

## 1. Birincil sonuç ve ikincil ölçüler, tüm yöntemler (iyileştirici ζ > 0,15)

### ACT (asetamid): n = 6289, K = 88 (1,40%); ilk %1 = 63 varyant

Yüksek skor = iyi. Beklenen = rastgele seçimde beklenen sayı. Beraberlikte bulunan değer beklenen isabettir. İlk %1 betimseldir ve Holm ailesine girmez. AUROC ve Spearman için konum-bootstrap %95 GA (2000 tekrar, 341 konum).

| Yöntem | İlk 26 bulunan | beklenen | EF26 | p (tek yönlü) | İlk %1 bulunan | beklenen | EF1% | p | AUROC [GA] | S_8 | Spearman tüm [GA] | Spearman ζ>alt sınır [GA] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zs_rank (hazır skor) | 10,00 | 0,364 | 27,49 | 7,55e-13 | 13,00 | 0,88 | 14,75 | 1,88e-12 | 0,861 [0,803; 0,911] | 1,0000 | 0,493 [0,448; 0,537] | 0,434 [0,389; 0,479] |
| BLOSUM62 | 0,37 | 0,364 | 1,02 | 0,7427 | 0,90 | 0,88 | 1,02 | 0,6312 | 0,639 [0,556; 0,714] | 0,1143 | 0,330 [0,303; 0,359] | 0,248 [0,212; 0,283] |
| SaProt LLR | 4,00 | 0,364 | 10,99 | 4,23e-04 | 10,00 | 0,88 | 11,34 | 1,19e-08 | 0,820 [0,751; 0,877] | 1,0000 | 0,412 [0,365; 0,457] | 0,347 [0,300; 0,393] |
| ESM-2 LLR | 4,00 | 0,364 | 10,99 | 4,23e-04 | 5,00 | 0,88 | 5,67 | 0,0018 | 0,837 [0,791; 0,875] | 1,0000 | 0,350 [0,296; 0,403] | 0,311 [0,262; 0,362] |
| ESM-1v LLR | 7,00 | 0,364 | 19,24 | 4,37e-08 | 15,00 | 0,88 | 17,02 | 3,19e-15 | 0,806 [0,724; 0,884] | 1,0000 | 0,548 [0,504; 0,589] | 0,468 [0,417; 0,516] |
| rastgele (analitik) | 0,364 | 0,364 | 1,00 | 1 | 0,88 | 0,88 | 1,00 | 1 | 0,500 | 0,1067 | 0 | 0 |

ζ alt sınırı -1,3: alt sınırın üstünde 3887 varyant. Not: ilk-26 sınırındaki beraberlik grubu boyutu (zs_rank) = 1, BLOSUM62 = 70; hits aralığı zs_rank [10; 10], BLOSUM62 [0; 1].

zs_rank ilk 26 içindeki farklı konum sayısı: 14 (listelenen 26 varyant); uç bölgede (1-15, 323-341) olan: 4; iyileştirici: 10 (bunların farklı konum sayısı 7: [28, 89, 93, 148, 279, 312, 331]). Hipergeometrik p varyantları bağımsız sayar; isabetler az sayıda konumda kümelendiği için p iyimser olabilir (kilit bölüm 9).

zs_rank ilk 26 varyant (betimsel):

| sıra | varyant | zs_rank | ζ | iyileştirici | uç bölge |
|---|---|---|---|---|---|
| 1 | A28R | 18856,0 | 0,273 | evet | hayır |
| 2 | A28K | 18848,0 | 0,269 | evet | hayır |
| 3 | G148D | 18838,0 | 0,089 | hayır | hayır |
| 4 | R89E | 18790,5 | 0,305 | evet | hayır |
| 5 | K93E | 18782,0 | 0,138 | hayır | hayır |
| 6 | G148N | 18776,0 | 0,181 | evet | hayır |
| 7 | G148E | 18681,0 | 0,039 | hayır | hayır |
| 8 | Q288V | 18659,5 | -0,914 | hayır | hayır |
| 9 | Q288L | 18634,0 | -0,197 | hayır | hayır |
| 10 | R89A | 18601,0 | 0,170 | evet | hayır |
| 11 | Q331E | 18599,5 | 0,222 | evet | evet |
| 12 | I136M | 18597,0 | 0,033 | hayır | hayır |
| 13 | Q331D | 18592,0 | 0,108 | hayır | evet |
| 14 | K93D | 18585,5 | 0,166 | evet | hayır |
| 15 | A312P | 18578,0 | 0,266 | evet | hayır |
| 16 | Q288A | 18578,0 | 0,061 | hayır | hayır |
| 17 | N95G | 18570,5 | 0,024 | hayır | hayır |
| 18 | I279L | 18565,0 | 0,227 | evet | hayır |
| 19 | R89D | 18562,0 | 0,221 | evet | hayır |
| 20 | G148S | 18537,5 | 0,083 | hayır | hayır |
| 21 | Y339V | 18531,0 | 0,100 | hayır | evet |
| 22 | A78T | 18523,5 | 0,015 | hayır | hayır |
| 23 | L32R | 18460,5 | -0,032 | hayır | hayır |
| 24 | Q288I | 18456,5 | -0,623 | hayır | hayır |
| 25 | Q149E | 18443,5 | -0,072 | hayır | hayır |
| 26 | Q331G | 18399,5 | -0,071 | hayır | evet |

### PR (propiyonamid): n = 6291, K = 120 (1,91%); ilk %1 = 63 varyant

Yüksek skor = iyi. Beklenen = rastgele seçimde beklenen sayı. Beraberlikte bulunan değer beklenen isabettir. İlk %1 betimseldir ve Holm ailesine girmez. AUROC ve Spearman için konum-bootstrap %95 GA (2000 tekrar, 341 konum).

| Yöntem | İlk 26 bulunan | beklenen | EF26 | p (tek yönlü) | İlk %1 bulunan | beklenen | EF1% | p | AUROC [GA] | S_8 | Spearman tüm [GA] | Spearman ζ>alt sınır [GA] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zs_rank (hazır skor) | 6,00 | 0,496 | 12,10 | 7,16e-06 | 11,00 | 1,20 | 9,15 | 2,05e-08 | 0,828 [0,791; 0,865] | 1,0000 | 0,510 [0,464; 0,553] | 0,402 [0,352; 0,449] |
| BLOSUM62 | 0,74 | 0,496 | 1,50 | 0,5903 | 1,80 | 1,20 | 1,50 | 0,4115 | 0,621 [0,556; 0,682] | 0,2170 | 0,320 [0,292; 0,348] | 0,158 [0,119; 0,197] |
| SaProt LLR | 3,00 | 0,496 | 6,05 | 0,0128 | 7,00 | 1,20 | 5,83 | 1,76e-04 | 0,783 [0,733; 0,828] | 0,0000 | 0,441 [0,394; 0,484] | 0,325 [0,277; 0,372] |
| ESM-2 LLR | 2,00 | 0,496 | 4,03 | 0,0872 | 4,00 | 1,20 | 3,33 | 0,0316 | 0,794 [0,756; 0,829] | 1,0000 | 0,364 [0,311; 0,419] | 0,304 [0,253; 0,351] |
| ESM-1v LLR | 4,00 | 0,496 | 8,07 | 0,0014 | 10,00 | 1,20 | 8,32 | 2,38e-07 | 0,789 [0,736; 0,843] | 1,0000 | 0,547 [0,504; 0,587] | 0,414 [0,360; 0,465] |
| rastgele (analitik) | 0,496 | 0,496 | 1,00 | 1 | 1,20 | 1,20 | 1,00 | 1 | 0,500 | 0,1429 | 0 | 0 |

ζ alt sınırı -0,8: alt sınırın üstünde 3031 varyant. Not: ilk-26 sınırındaki beraberlik grubu boyutu (zs_rank) = 1, BLOSUM62 = 70; hits aralığı zs_rank [6; 6], BLOSUM62 [0; 2].

zs_rank ilk 26 içindeki farklı konum sayısı: 14 (listelenen 26 varyant); uç bölgede (1-15, 323-341) olan: 4; iyileştirici: 6 (bunların farklı konum sayısı 5: [28, 89, 136, 148, 312]). Hipergeometrik p varyantları bağımsız sayar; isabetler az sayıda konumda kümelendiği için p iyimser olabilir (kilit bölüm 9).

zs_rank ilk 26 varyant (betimsel):

| sıra | varyant | zs_rank | ζ | iyileştirici | uç bölge |
|---|---|---|---|---|---|
| 1 | A28R | 18862,0 | 0,096 | hayır | hayır |
| 2 | A28K | 18854,0 | 0,168 | evet | hayır |
| 3 | G148D | 18844,0 | 0,055 | hayır | hayır |
| 4 | R89E | 18796,5 | 0,340 | evet | hayır |
| 5 | K93E | 18788,0 | 0,127 | hayır | hayır |
| 6 | G148N | 18782,0 | 0,164 | evet | hayır |
| 7 | G148E | 18687,0 | -0,108 | hayır | hayır |
| 8 | Q288V | 18665,5 | -0,868 | hayır | hayır |
| 9 | Q288L | 18640,0 | -0,179 | hayır | hayır |
| 10 | R89A | 18607,0 | 0,122 | hayır | hayır |
| 11 | Q331E | 18605,5 | 0,140 | hayır | evet |
| 12 | I136M | 18603,0 | 0,295 | evet | hayır |
| 13 | Q331D | 18598,0 | 0,055 | hayır | evet |
| 14 | K93D | 18591,5 | 0,123 | hayır | hayır |
| 15 | A312P | 18584,0 | 0,187 | evet | hayır |
| 16 | Q288A | 18584,0 | 0,015 | hayır | hayır |
| 17 | N95G | 18576,5 | 0,014 | hayır | hayır |
| 18 | I279L | 18571,0 | 0,122 | hayır | hayır |
| 19 | R89D | 18568,0 | 0,221 | evet | hayır |
| 20 | G148S | 18543,5 | 0,085 | hayır | hayır |
| 21 | Y339V | 18537,0 | -0,013 | hayır | evet |
| 22 | A78T | 18528,5 | -0,018 | hayır | hayır |
| 23 | L32R | 18465,5 | -0,092 | hayır | hayır |
| 24 | Q288I | 18461,5 | -0,499 | hayır | hayır |
| 25 | Q149E | 18448,5 | -0,286 | hayır | hayır |
| 26 | Q331G | 18404,5 | -0,045 | hayır | evet |

### IB (izobutiramid): n = 6228, K = 483 (7,76%); ilk %1 = 63 varyant

Yüksek skor = iyi. Beklenen = rastgele seçimde beklenen sayı. Beraberlikte bulunan değer beklenen isabettir. İlk %1 betimseldir ve Holm ailesine girmez. AUROC ve Spearman için konum-bootstrap %95 GA (2000 tekrar, 341 konum).

| Yöntem | İlk 26 bulunan | beklenen | EF26 | p (tek yönlü) | İlk %1 bulunan | beklenen | EF1% | p | AUROC [GA] | S_8 | Spearman tüm [GA] | Spearman ζ>alt sınır [GA] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zs_rank (hazır skor) | 4,00 | 2,016 | 1,98 | 0,1380 | 10,00 | 4,89 | 2,05 | 0,0220 | 0,705 [0,658; 0,749] | 1,0000 | 0,663 [0,627; 0,696] | 0,512 [0,462; 0,561] |
| BLOSUM62 | 2,23 | 2,016 | 1,11 | 0,5502 | 5,40 | 4,89 | 1,11 | 0,4727 | 0,545 [0,517; 0,575] | 0,5311 | 0,276 [0,239; 0,316] | 0,165 [0,125; 0,207] |
| SaProt LLR | 5,00 | 2,016 | 2,48 | 0,0464 | 12,00 | 4,89 | 2,46 | 0,0029 | 0,729 [0,683; 0,771] | 0,0000 | 0,604 [0,560; 0,646] | 0,475 [0,419; 0,524] |
| ESM-2 LLR | 3,00 | 2,016 | 1,49 | 0,3278 | 11,00 | 4,89 | 2,25 | 0,0083 | 0,696 [0,650; 0,743] | 1,0000 | 0,557 [0,505; 0,606] | 0,387 [0,322; 0,450] |
| ESM-1v LLR | 2,00 | 2,016 | 0,99 | 0,6100 | 5,00 | 4,89 | 1,02 | 0,5465 | 0,624 [0,571; 0,679] | 1,0000 | 0,613 [0,569; 0,650] | 0,455 [0,397; 0,508] |
| rastgele (analitik) | 2,016 | 2,016 | 1,00 | 1 | 4,89 | 4,89 | 1,00 | 1 | 0,500 | 0,4760 | 0 | 0 |

ζ alt sınırı -0,6: alt sınırın üstünde 4769 varyant. Not: ilk-26 sınırındaki beraberlik grubu boyutu (zs_rank) = 1, BLOSUM62 = 70; hits aralığı zs_rank [4; 4], BLOSUM62 [0; 6].

zs_rank ilk 26 içindeki farklı konum sayısı: 14 (listelenen 26 varyant); uç bölgede (1-15, 323-341) olan: 4; iyileştirici: 4 (bunların farklı konum sayısı 4: [28, 78, 89, 93]). Hipergeometrik p varyantları bağımsız sayar; isabetler az sayıda konumda kümelendiği için p iyimser olabilir (kilit bölüm 9).

zs_rank ilk 26 varyant (betimsel):

| sıra | varyant | zs_rank | ζ | iyileştirici | uç bölge |
|---|---|---|---|---|---|
| 1 | A28R | 18673,0 | 0,114 | hayır | hayır |
| 2 | A28K | 18665,0 | 0,153 | evet | hayır |
| 3 | G148D | 18655,0 | 0,057 | hayır | hayır |
| 4 | R89E | 18607,5 | 0,154 | evet | hayır |
| 5 | K93E | 18599,0 | 0,154 | evet | hayır |
| 6 | G148N | 18594,0 | 0,016 | hayır | hayır |
| 7 | G148E | 18499,0 | 0,092 | hayır | hayır |
| 8 | Q288V | 18476,5 | 0,014 | hayır | hayır |
| 9 | Q288L | 18451,0 | -0,100 | hayır | hayır |
| 10 | R89A | 18417,5 | 0,007 | hayır | hayır |
| 11 | Q331E | 18416,5 | -0,055 | hayır | evet |
| 12 | I136M | 18414,0 | 0,030 | hayır | hayır |
| 13 | Q331D | 18409,0 | 0,078 | hayır | evet |
| 14 | K93D | 18402,5 | 0,103 | hayır | hayır |
| 15 | A312P | 18395,0 | -0,027 | hayır | hayır |
| 16 | Q288A | 18395,0 | 0,065 | hayır | hayır |
| 17 | N95G | 18386,5 | 0,027 | hayır | hayır |
| 18 | I279L | 18381,0 | -0,095 | hayır | hayır |
| 19 | R89D | 18379,0 | 0,105 | hayır | hayır |
| 20 | G148S | 18353,5 | 0,043 | hayır | hayır |
| 21 | Y339V | 18348,0 | -0,012 | hayır | evet |
| 22 | A78T | 18338,5 | 0,186 | evet | hayır |
| 23 | L32R | 18276,5 | 0,028 | hayır | hayır |
| 24 | Q288I | 18270,5 | -0,027 | hayır | hayır |
| 25 | Q149E | 18259,5 | 0,052 | hayır | hayır |
| 26 | Q331G | 18213,5 | 0,132 | hayır | evet |

## 2. Çoklu karşılaştırma (Holm, m = 3, α = 0,05)

| Substrat | ham p | Holm düzeltilmiş p |
|---|---|---|
| ACT | 7,55e-13 | 2,26e-12 |
| PR | 7,16e-06 | 1,43e-05 |
| IB | 0,1380 | 0,1380 |

## 3. BETİMSEL: ilk 26'nın uç bölgelerde (1-15, 323-341) yoğunlaşması ve uç-dışı AUROC (duyarlılık U)

Bu bölüm betimseldir ve karar etiketini değiştirmez. Kilit bölüm 9: bir skorun yalnız 'uçlar toleranslıdır' bilgisiyle isabet alması mümkündür; makale uç iyileştiricilerin bir kısmının ifade/çeviri etkisi olduğunu bildirir.

| Substrat | uç bölge n (pay) | iyileştirici uçta / toplam | ilk 26 uçta (zs_rank, beklenen sayı) | rastgele beklenti | uç zenginleşme p | AUROC tüm | AUROC uç-dışı (U) [GA] | EF26 U | bulunan U / beklenen U | p U |
|---|---|---|---|---|---|---|---|---|---|---|
| ACT | 623 (9,9%) | 53 / 88 | 4,0 | 2,58 | 0,2533 | 0,861 | 0,845 [0,763; 0,906] | 56,04 | 9,00 / 0,161 | 1,25e-14 |
| PR | 621 (9,9%) | 48 / 120 | 4,0 | 2,57 | 0,2513 | 0,828 | 0,839 [0,805; 0,869] | 18,17 | 6,00 / 0,330 | 6,39e-07 |
| IB | 607 (9,7%) | 168 / 483 | 4,0 | 2,53 | 0,2440 | 0,705 | 0,668 [0,621; 0,719] | 2,75 | 4,00 / 1,457 | 0,0546 |

Tek-model ve BLOSUM62 sıralarının ilk 26'sındaki uç bölge sayısı (beklenen; beraberlikte tam): ACT: zs_rank (hazır skor) 4,0, BLOSUM62 2,2, SaProt LLR 4,0, ESM-2 LLR 0,0, ESM-1v LLR 6,0; PR: zs_rank (hazır skor) 4,0, BLOSUM62 2,2, SaProt LLR 4,0, ESM-2 LLR 0,0, ESM-1v LLR 6,0; IB: zs_rank (hazır skor) 4,0, BLOSUM62 2,2, SaProt LLR 4,0, ESM-2 LLR 0,0, ESM-1v LLR 6,0.

zs_rank ilk 26'daki uç bölge konumları: ACT: [331, 339]; PR: [331, 339]; IB: [331, 339].

## 4. Duyarlılık analizleri (bölüm 8; hepsi betimsel, karar etiketini değiştirmez, Holm yok)

Her alt kümede zs_rank ve tek-model sıraları kümenin içinde yeniden sıralanmıştır. D0, D2 ve DR aynı varyant kümesinde farklı iyileştirici eşiğidir; U uç bölgeler dışlanmış, E EnzyArena 100'lük örneği dışlanmış, O seçilim öncesi okuması makalenin yarı-medyanına eşit veya üstü olan güvenilir alt kümedir. Hücre: bulunan (beklenen), EF26, p. AUROC ayrı sütunda.

### ACT (asetamid)

| Küme | n | K | zs_rank (hazır skor): ilk-26 bulunan (beklenen) / EF26 / p / AUROC | BLOSUM62: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | SaProt LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | ESM-2 LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | ESM-1v LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC |
|---|---|---|---|---|---|---|---|
| birincil (ζ > 0,15) | 6289 | 88 | 10,00 (0,36) / 27,49 / 7,55e-13 / 0,861 | 0,37 (0,36) / 1,02 / 0,7427 / 0,639 | 4,00 (0,36) / 10,99 / 4,23e-04 / 0,820 | 4,00 (0,36) / 10,99 / 4,23e-04 / 0,837 | 7,00 (0,36) / 19,24 / 4,37e-08 / 0,806 |
| D0 (ζ > 0) | 6289 | 306 | 20,00 (1,27) / 15,81 / 5,33e-22 / 0,848 | 4,83 (1,27) / 3,82 / 0,0562 / 0,680 | 8,00 (1,27) / 6,32 / 2,08e-05 / 0,803 | 7,00 (1,27) / 5,53 / 1,78e-04 / 0,777 | 18,00 (1,27) / 14,23 / 1,57e-18 / 0,845 |
| D2 (ζ > 0,30) | 6289 | 15 | 1,00 (0,06) / 16,13 / 0,0603 / 0,827 | 0,00 (0,06) / 0,00 / 1,0000 / 0,592 | 1,00 (0,06) / 16,13 / 0,0603 / 0,783 | 1,00 (0,06) / 16,13 / 0,0603 / 0,849 | 1,00 (0,06) / 16,13 / 0,0603 / 0,735 |
| DR (iki replikatta > 0,15) | 6289 | 76 | 10,00 (0,31) / 31,83 / 1,64e-13 / 0,864 | 0,37 (0,31) / 1,18 / 0,7294 / 0,634 | 4,00 (0,31) / 12,73 / 2,41e-04 / 0,821 | 4,00 (0,31) / 12,73 / 2,41e-04 / 0,845 | 7,00 (0,31) / 22,28 / 1,56e-08 / 0,806 |
| U (uç bölgeler dışlanmış) | 5666 | 35 | 9,00 (0,16) / 56,04 / 1,25e-14 / 0,845 | 0,41 (0,16) / 2,53 / 0,6543 / 0,710 | 4,00 (0,16) / 24,91 / 1,66e-05 / 0,839 | 4,00 (0,16) / 24,91 / 1,66e-05 / 0,814 | 4,00 (0,16) / 24,91 / 1,66e-05 / 0,788 |
| E (EnzyArena örneği dışlanmış) | 6189 | 88 | 10,00 (0,37) / 27,05 / 8,84e-13 / 0,861 | 0,38 (0,37) / 1,02 / 0,7405 / 0,639 | 4,00 (0,37) / 10,82 / 4,49e-04 / 0,820 | 4,00 (0,37) / 10,82 / 4,49e-04 / 0,837 | 7,00 (0,37) / 18,93 / 4,88e-08 / 0,806 |
| O (okuma güvenilir) | 4350 | 50 | 5,00 (0,30) / 16,73 / 8,97e-06 / 0,875 | 0,43 (0,30) / 1,45 / 0,6794 / 0,625 | 1,00 (0,30) / 3,35 / 0,2603 / 0,828 | 1,00 (0,30) / 3,35 / 0,2603 / 0,827 | 3,00 (0,30) / 10,04 / 0,0031 / 0,835 |

İlk %1 ve Spearman (zs_rank):

| Küme | ilk %1 k | bulunan (beklenen) | EF | p | Spearman (ζ, küme içi) | S_8 |
|---|---|---|---|---|---|---|
| birincil (ζ > 0,15) | 63 | 13,00 (0,88) | 14,75 | 1,88e-12 | 0,493 | 1,0000 |
| D0 (ζ > 0) | 63 | 40,00 (3,07) | 13,05 | 8,52e-38 | 0,493 | 1,0000 |
| D2 (ζ > 0,30) | 63 | 1,00 (0,15) | 6,66 | 0,1403 | 0,493 | 1,0000 |
| DR (iki replikatta > 0,15) | 63 | 13,00 (0,76) | 17,08 | 2,62e-13 | 0,493 | 1,0000 |
| U (uç bölgeler dışlanmış) | 57 | 9,00 (0,35) | 25,56 | 3,16e-11 | 0,455 | 1,0000 |
| E (EnzyArena örneği dışlanmış) | 62 | 13,00 (0,88) | 14,75 | 1,84e-12 | 0,495 | 1,0000 |
| O (okuma güvenilir) | 44 | 7,00 (0,51) | 13,84 | 4,76e-07 | 0,511 | 1,0000 |

### PR (propiyonamid)

| Küme | n | K | zs_rank (hazır skor): ilk-26 bulunan (beklenen) / EF26 / p / AUROC | BLOSUM62: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | SaProt LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | ESM-2 LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | ESM-1v LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC |
|---|---|---|---|---|---|---|---|
| birincil (ζ > 0,15) | 6291 | 120 | 6,00 (0,50) / 12,10 / 7,16e-06 / 0,828 | 0,74 (0,50) / 1,50 / 0,5903 / 0,621 | 3,00 (0,50) / 6,05 / 0,0128 / 0,783 | 2,00 (0,50) / 4,03 / 0,0872 / 0,794 | 4,00 (0,50) / 8,07 / 0,0014 / 0,789 |
| D0 (ζ > 0) | 6291 | 328 | 17,00 (1,36) / 12,54 / 2,11e-16 / 0,842 | 2,23 (1,36) / 1,64 / 0,3938 / 0,637 | 8,00 (1,36) / 5,90 / 3,43e-05 / 0,792 | 6,00 (1,36) / 4,43 / 0,0018 / 0,782 | 14,00 (1,36) / 10,33 / 4,57e-12 / 0,828 |
| D2 (ζ > 0,30) | 6291 | 47 | 1,00 (0,19) / 5,15 / 0,1775 / 0,792 | 0,37 (0,19) / 1,91 / 0,6945 / 0,614 | 1,00 (0,19) / 5,15 / 0,1775 / 0,760 | 1,00 (0,19) / 5,15 / 0,1775 / 0,816 | 0,00 (0,19) / 0,00 / 1,0000 / 0,690 |
| DR (iki replikatta > 0,15) | 6291 | 104 | 6,00 (0,43) / 13,96 / 3,11e-06 / 0,828 | 0,74 (0,43) / 1,73 / 0,5677 / 0,625 | 3,00 (0,43) / 6,98 / 0,0087 / 0,775 | 2,00 (0,43) / 4,65 / 0,0680 / 0,800 | 4,00 (0,43) / 9,31 / 7,96e-04 / 0,791 |
| U (uç bölgeler dışlanmış) | 5670 | 72 | 6,00 (0,33) / 18,17 / 6,39e-07 / 0,839 | 0,81 (0,33) / 2,46 / 0,4944 / 0,679 | 3,00 (0,33) / 9,09 / 0,0041 / 0,801 | 2,00 (0,33) / 6,06 / 0,0425 / 0,770 | 4,00 (0,33) / 12,12 / 2,89e-04 / 0,821 |
| E (EnzyArena örneği dışlanmış) | 6191 | 120 | 6,00 (0,50) / 11,91 / 7,84e-06 / 0,828 | 0,78 (0,50) / 1,54 / 0,5766 / 0,621 | 3,00 (0,50) / 5,95 / 0,0133 / 0,783 | 2,00 (0,50) / 3,97 / 0,0896 / 0,794 | 4,00 (0,50) / 7,94 / 0,0014 / 0,789 |
| O (okuma güvenilir) | 4632 | 86 | 4,00 (0,48) / 8,29 / 0,0012 / 0,823 | 0,85 (0,48) / 1,77 / 0,5321 / 0,602 | 2,00 (0,48) / 4,14 / 0,0831 / 0,781 | 0,00 (0,48) / 0,00 / 1,0000 / 0,778 | 3,00 (0,48) / 6,21 / 0,0118 / 0,793 |

İlk %1 ve Spearman (zs_rank):

| Küme | ilk %1 k | bulunan (beklenen) | EF | p | Spearman (ζ, küme içi) | S_8 |
|---|---|---|---|---|---|---|
| birincil (ζ > 0,15) | 63 | 11,00 (1,20) | 9,15 | 2,05e-08 | 0,510 | 1,0000 |
| D0 (ζ > 0) | 63 | 31,00 (3,28) | 9,44 | 8,62e-24 | 0,510 | 1,0000 |
| D2 (ζ > 0,30) | 63 | 4,00 (0,47) | 8,50 | 0,0012 | 0,510 | 1,0000 |
| DR (iki replikatta > 0,15) | 63 | 11,00 (1,04) | 10,56 | 4,44e-09 | 0,510 | 1,0000 |
| U (uç bölgeler dışlanmış) | 57 | 8,00 (0,72) | 11,05 | 4,57e-07 | 0,469 | 1,0000 |
| E (EnzyArena örneği dışlanmış) | 62 | 11,00 (1,20) | 9,15 | 2,02e-08 | 0,510 | 1,0000 |
| O (okuma güvenilir) | 47 | 9,00 (0,87) | 10,31 | 1,31e-07 | 0,532 | 1,0000 |

### IB (izobutiramid)

| Küme | n | K | zs_rank (hazır skor): ilk-26 bulunan (beklenen) / EF26 / p / AUROC | BLOSUM62: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | SaProt LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | ESM-2 LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC | ESM-1v LLR: ilk-26 bulunan (beklenen) / EF26 / p / AUROC |
|---|---|---|---|---|---|---|---|
| birincil (ζ > 0,15) | 6228 | 483 | 4,00 (2,02) / 1,98 / 0,1380 / 0,705 | 2,23 (2,02) / 1,11 / 0,5502 / 0,545 | 5,00 (2,02) / 2,48 / 0,0464 / 0,729 | 3,00 (2,02) / 1,49 / 0,3278 / 0,696 | 2,00 (2,02) / 0,99 / 0,6100 / 0,624 |
| D0 (ζ > 0) | 6228 | 1394 | 20,00 (5,82) / 3,44 / 4,99e-09 / 0,796 | 11,51 (5,82) / 1,98 / 0,0402 / 0,595 | 13,00 (5,82) / 2,23 / 0,0018 / 0,787 | 11,00 (5,82) / 1,89 / 0,0182 / 0,745 | 15,00 (5,82) / 2,58 / 1,01e-04 / 0,750 |
| D2 (ζ > 0,30) | 6228 | 142 | 0,00 (0,59) / 0,00 / 1,0000 / 0,642 | 0,00 (0,59) / 0,00 / 1,0000 / 0,541 | 0,00 (0,59) / 0,00 / 1,0000 / 0,665 | 0,00 (0,59) / 0,00 / 1,0000 / 0,626 | 0,00 (0,59) / 0,00 / 1,0000 / 0,595 |
| DR (iki replikatta > 0,15) | 6228 | 424 | 1,00 (1,77) / 0,56 / 0,8407 / 0,697 | 2,23 (1,77) / 1,26 / 0,4946 / 0,544 | 1,00 (1,77) / 0,56 / 0,8407 / 0,723 | 0,00 (1,77) / 0,00 / 1,0000 / 0,688 | 1,00 (1,77) / 0,56 / 0,8407 / 0,616 |
| U (uç bölgeler dışlanmış) | 5621 | 315 | 4,00 (1,46) / 2,75 / 0,0546 / 0,668 | 2,03 (1,46) / 1,39 / 0,4634 / 0,558 | 3,00 (1,46) / 2,06 / 0,1761 / 0,717 | 3,00 (1,46) / 2,06 / 0,1761 / 0,644 | 2,00 (1,46) / 1,37 / 0,4325 / 0,595 |
| E (EnzyArena örneği dışlanmış) | 6128 | 479 | 3,00 (2,03) / 1,48 / 0,3323 / 0,705 | 2,23 (2,03) / 1,10 / 0,5536 / 0,545 | 4,00 (2,03) / 1,97 / 0,1409 / 0,730 | 2,00 (2,03) / 0,98 / 0,6144 / 0,696 | 2,00 (2,03) / 0,98 / 0,6144 / 0,622 |
| O (okuma güvenilir) | 4494 | 366 | 2,00 (2,12) / 0,94 / 0,6377 / 0,671 | 2,44 (2,12) / 1,15 / 0,5241 / 0,520 | 3,00 (2,12) / 1,42 / 0,3563 / 0,711 | 2,00 (2,12) / 0,94 / 0,6377 / 0,666 | 1,00 (2,12) / 0,47 / 0,8909 / 0,575 |

İlk %1 ve Spearman (zs_rank):

| Küme | ilk %1 k | bulunan (beklenen) | EF | p | Spearman (ζ, küme içi) | S_8 |
|---|---|---|---|---|---|---|
| birincil (ζ > 0,15) | 63 | 10,00 (4,89) | 2,05 | 0,0220 | 0,663 | 1,0000 |
| D0 (ζ > 0) | 63 | 41,00 (14,10) | 2,91 | 3,75e-13 | 0,663 | 1,0000 |
| D2 (ζ > 0,30) | 63 | 1,00 (1,44) | 0,70 | 0,7679 | 0,663 | 0,0000 |
| DR (iki replikatta > 0,15) | 63 | 4,00 (4,29) | 0,93 | 0,6302 | 0,663 | 0,0000 |
| U (uç bölgeler dışlanmış) | 57 | 8,00 (3,19) | 2,50 | 0,0133 | 0,650 | 1,0000 |
| E (EnzyArena örneği dışlanmış) | 62 | 9,00 (4,85) | 1,86 | 0,0501 | 0,662 | 1,0000 |
| O (okuma güvenilir) | 45 | 3,00 (3,66) | 0,82 | 0,7221 | 0,634 | 1,0000 |

## 5. Sınırlar (kilit bölüm 9, kısaltılmış)

Uygunluk seçilim bazlı büyümedir; ζ kcat değildir. Tek enzim, tek küme: ACT-PR korelasyonu 0,83, bağımsız kanıt birimi en çok iki. Enzim ve IB etiketleri görülmüş setlerdedir; dil modelleri diziyi veya homologlarını ön eğitimde görmüş olabilir. Varyantlar konumlar içinde kümelenir; hipergeometrik p bunu hesaba katmaz (iyimser olabilir), konum-bootstrap GA'sı betimsel karşılıktır. Spearman, ζ alt sınırının altındaki değerlerden etkilenir. İlk-26 ACT ve PR'de yalnız büyük zenginleşmeyi yakalar. Bu bir MCR-C kanıtı değildir.

