# P6 PLAN: gürültü tavanı ve AmiE IB farkı (hesaplamadan önce yazıldı, sonradan düzenlenmez)

Ekip içi keşif belgesi. Tüm analizler betimseldir, hipotez üretir, doğrulama değildir. Bu plan yazılmadan önce yalnız dosya sütunlarına, satır sayılarına ve etiket dosyalarının özet istatistiklerine (describe) bakıldı; hiçbir analiz sonucu hesaplanmadı. MCR-C etiketleri açılmaz. Hiçbir yöntem bu etiketlerle ayarlanmaz; çıktılar yalnızca "neden" sorusuna ve gelecekteki yeni-enzim testi hipotezlerine yöneliktir.

## A. Ölçüm gürültüsü tavanı (her manzara için)

Yöntem (hepsinde aynı): gözlenen etiket Y = T + e. Bilgi kaynağına göre e'nin standart sapması (se_i) tahmin edilir. Güvenilirlik R = 1 - ortalama(se^2) / Var(Y). Tavan = hatasız (T'yi bilen) mükemmel bir öngörücünün gözlenen Y ile alabileceği en yüksek korelasyon. İki yoldan hesaplanır: (1) çözümsel zayıflama sqrt(R) (Pearson); (2) simülasyon: T için ampirik-Bayes sonsal dağılımı (öncül = gözlenen Y dağılımından hata varyansı çıkarılmış normal), T çekilir, Y' = T + e üretilir, Spearman(T, Y') ve eşik etiketi için AUROC(T, 1[Y' > eşik]) ortalaması alınır (200 tekrar). zs_rank'in gözlenen Spearman'ı bu tavanın ve gürültüden arındırılmış (gözlenen / sqrt(R)) değerinin yanına konur.

A1. AmiE ACT, PR, IB: se_i için üç yol. (a) İki replikat: Var(rep1 - rep2) / 4 (iki replikatın ortalaması için), okuma derinliği katmanlarında (seçilim öncesi okuma sayısı: <=10, 11-30, 31-63, 64-150, >150 gibi katmanlar) ayrı ayrı; Spearman-Brown ile birleşik güvenilirlik. (b) Makalenin sinonim ζ ortalaması ve SD'si (ACT 0,03 ± 0,09; PR -0,02 ± 0,11; IB -0,01 ± 0,07), sabit toplamsal gürültü olarak. (c) Replikat farkından katman SD'si. Ham makale dosyalarında sinonim satırı yoktur (WT yer tutucu satırı sıfırdır), bu yüzden sinonim SD makale özetinden alınır.
A2. GOase: tek kuyu. Oran = kuyu / plaka pozitif kontrol ortalaması. Çarpımsal CV: kontrol kuyusu içi 6,7%; plaka kontrol ortalamasının (6 kuyu) hatası 6,7/sqrt(6); toplam sqrt(6,7^2 + 2,7^2) yaklaşık 7,2%. Plakalar arası CV 10,2% plaka normalizasyonuyla büyük ölçüde kalkar (kalan kısım duyarlılık olarak ayrıca denenir: 10,2% eklenirse). Negatif kontrol toplamsal SD 0,012 kat. Tavan simülasyonu ve 4 iyileştirici (oran >= 1,5) için eşik aşma olasılığı; eşiğin hemen altındaki varyantların gürültüyle üstüne çıkma beklentisi.
A3. SrIRED ve PcIRED: dosyadaki sigma (ln zenginleşme ölçeğinde, varyant başına). Sigma'yı se olarak al; R, tavan, iyileştirici (ln 1,5) için AUROC tavanı ve gözlenen iyileştiriciler içinde beklenen yanlış-pozitif payı (sonsal P(T < ln 1,5 | Y, sigma) toplamı).
A4. PafA: dosyalarda varyant başına standart hata yok. Parameter_Summary.csv'deki kcat bootstrap p-değeri (WT dağılımına karşı) kullanılır: iyileştiricilerin kaç tanesi p < 0,05; p-değerinden ima edilen se (|ln oran| / z). Bu yalnız kaba, yöntem sınırlıdır; tavan sayısı verilmez, yalnız bu iki betimsel ölçü verilir. BglB, PjxA, GDH: dosyada hata yok (tek kcat değeri), tavan hesaplanmaz, "veri yok" yazılır. Makalelerden hata değeri uydurulmaz.
A5. Karşılaştırma: her manzara için zs_rank'in gözlenen Spearman'ı (yerel dosyadan), tavan, "tavanın yüzdesi" ve tavandan boşluk.

## B. AmiE iyileştiricileri güçlerine göre

B1. Her substratta ve zs_rank'in ilk 26'sında: her isabetin ζ'sı, se'si (replikat farkı ve sinonim SD), z = (ζ - 0,15)/se; sınırda (0,15-0,30) ile güçlü (>0,30) sayısı; replikat-onaylı (DR: birleşikte ve iki replikatta da > 0,15) sayısı.
B2. zs_rank, SaProt, ESM-2, ESM-1v, BLOSUM62'nin AUROC'u: ζ > 0, > 0,15, > 0,30, > 0,5 ve DR için; konum-bootstrap (2000) %95 aralığıyla. Her eşik için K ve konum sayısı.
B3. Sinonim gürültüsünden beklenen yanlış-pozitif iyileştirici oranı: gerçek ζ = sinonim ortalaması olan bir varyantın ζ > 0,15 çıkma olasılığı (normal, makale SD'siyle) ve yakın-nötr varyant sayısıyla beklenen sayı; gözlenen K ile kıyas. Ek: replikat-temelli sonsal ile "gerçek iyileştirici" (T > 0,15) beklenen sayısı, ilk 26 içinde de.

## C. IB ile ACT/PR farkı

C1. İyileştirici payları, ζ dağılımı (SD, alt sınır, yüzdelikler), ζ-ζ korelasyonları, güvenilirlik R, okuma derinliği dağılımı (medyan, katmanlar), katman başına iyileştirici payı ve replikat uyumu, uç-bölge (1-15, 323-341) iyileştiricisi ve iç bölge payı, konum başına iyileştirici sayısı dağılımı, konumlar arası kümelenme (yoğunluk oranı: iyileştirici konum sayısı gözlenen / rastgele beklenen; konum-içi sınıf-içi korelasyon ve tasarım etkisi).
C2. Mekanizma betimi (AlphaFold P11436, önbellekten): iyileştirici konumların C166/E59/K134 yan-zincir atomlarına uzaklığı ve RSA vekili (yalnız uzaklık) substrat başına, iç bölge; zs_rank'in ilk 26'sındaki konumlarla birlikte.
C3. IB ilk-26 isabet örüntüsü şansa uygun mu: (i) varyant düzeyi hipergeometrik; (ii) konum düzeyi permütasyon: konum blokları (konumun etiket vektörü) konumlar arasında rastgele yeniden atanır, ilk-26 listesi sabit tutulur (ve tersi: zs_rank konum bloklarının karıştırılması), isabet dağılımı, p ve SD; (iii) aynısı yalnız iç bölge, yalnız okuma-güvenilir varyantlar, ζ > 0,30, DR eşiklerinde. Her substrat için aynı tablo. Ayrıca k = 10, 26, 50, 100, 200, 500 için zenginleşme eğrisi (EF) ve konum-permütasyon p.
C4. Üç substratta aynı 26 varyantın isabet çakışması (hangi varyant hangi etikette isabet).

## D. Adil benchmark çıkarımı

D1. A-C bulgularından: iyileştirici tanımı (eşik/gürültü tabanı), konum kümelenmesi, bağımsız birim, gerekli en az iyileştirici sayısı. Sayısal destek: konum-permütasyon altında isabet SD'sinin hipergeometrik SD'ye oranı (tasarım etkisi) ve bunun p-değerlerine etkisi.
D2. Daha iyi yöntem için hipotezler (kanıt + yeni enzimde sınama yolu).

## Sınırlar (baştan)

Birkaç bağımsız enzim; her enzim tek küme; konumlar kümelenmiş; AmiE ACT-PR aynı enzimin ilişkili iki okuması. Gürültü modelleri normal/lognormal varsayımına dayanır, replikatlar tam bağımsız değildir (aynı kütüphane, aynı seçilim öncesi okumalar), bu yüzden replikat-temelli gürültü bir alt sınırdır ve tavanlar üst sınırlardır. GOase gerçek gürültüsü kontrol CV'sinden büyük olabilir (varyant klonlarının ifade farkı).

Dosyalar: kod `D:\ISEF2\mcrc_v10\why\p6\`, tablolar `D:\ISEF2\Plan\Plan_v10\why\P6\`, rapor `D:\ISEF2\Plan\Plan_v10\why\P6_RAPOR.md`.
