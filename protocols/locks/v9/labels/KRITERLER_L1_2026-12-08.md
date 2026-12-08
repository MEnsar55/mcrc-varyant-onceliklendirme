# KRITERLER_L1: aynı enzimde az etiketle güncelleme eğrileri ve kampanya tekrar oynatma (hafif ön kayıt)

Yazıldığı tarih: 2026-12-08. Bu dosya, L1 bileşeninin hiçbir değerlendirme sonucu (yöntem-etiket ilişkisi, Spearman, kesinlik, AUROC, isabet sayısı) hesaplanmadan ÖNCE yazıldı. SHA-256 özeti `KRITERLER_L1_2026-12-08.sha256` dosyasındadır. Sonuçlar görüldükten sonra bu dosya düzenlenmez; sapma `SAPMA_L1.md` dosyasına yazılır. Tüm sonuçlar "keşif" etiketlidir, hiçbiri doğrulama değildir. Ekip içi mühendislik notudur, yarışma raporu metni değildir.

## 0. Soru, kapsam, yasaklar
* Soru: AYNI enzimin N etiketli varyantı (N = 8, 16, 24, 48, 96, 192) varken basit bir yöntem hazır skoru (zs_rank) geçiyor mu, ne kadar hızlı?
* `D:\ISEF2\mcrc_repo` (commit 85a0cd7) değiştirilmez, yalnız okunur. MCR-C etiketleri hiçbir yerde kullanılmaz. Hesap yalnız D: üzerindedir, GPU kullanılmaz, indirme yoktur.
* Taze panel kuralı: `D:\ISEF2\Plan\Dis_Dogrulama\scores\GOase_scores.csv` ve B hattı panelleri ayrı kilitli dış doğrulamaya aittir. Yöntem geliştirme sırasında etiketleri açılmaz. GOase, menü ve kriterler özetlenip dondurulduktan sonra TEK KEZ onay amaçlı çalıştırılır (bölüm 8). B hattı panellerine hiç dokunulmaz.
* Açıklama (dürüstlük): bu dosya yazılmadan önce GOase_scores.csv'nin yalnızca sütun başlığı ve ilk iki satırı bir dizin listelemesinde görüntülendi (ratio değerleri dahil, iki satır). Hiçbir tasarım kararı bunlara dayanmaz; yine de bu bilgi raporda belirtilecektir.

## 1. Paneller ve roller
* Keşif, WT referanslı (iyileştirici tanımlı), sürekli etiket: PafA (n = 1016, kcat/WT oranı), SrIRED (1207), PcIRED (750), BglB (556, kcat/WT, WT = 7,64773 s^-1). Kaynak tablolar: `mcrc_repo\results\benchmark\{PafA,SrIRED,PcIRED}.csv` (sütunlar variant, ratio, good15, sap_llr, esm2_llr, esm1v_llr, plddt, zs_rank) ve `mcrc_scale\v7\s8_rows_BglB.csv` (+ `v7\s8_work\llr_BglB_plddt.npy`).
* Keşif, betimsel: NucB tekliler (n = 2088, sıralı sınıf 0/1/2, kcat DEĞİL; iyileştirici = sınıf 2, WT referansı yok; birleşik havuz ve birincil kararlara girmez). ProteinGym "Activity" türü paneller (`mcrc_scale\out\store_pgfull.pkl`, pg_type = Activity, n >= 300; WT referansı yok, iyileştirici yok; yalnız Spearman ve bölüm 5 vekil ölçüleri; ikincil havuz P2).
* Yetersiz boyut nedeniyle dışarıda: PjxA (98), GDH (46) (n < 300).
* Embedding (ESM-2 PCA 16): yalnız PafA, SrIRED, PcIRED için var (`mcrc_scale\v8\scores\*_emb16.npy`); M4 diğer panellerde "uygulanamaz".
* RSA: yerel tabloda yok; M1'e RSA girmez ("varsa" koşulu sağlanmadı, bu bir sapma değil kapsam notudur).
* Birincil birim (enzim): PafA, SrIRED, PcIRED, BglB = 4 birim (P1). Duyarlılık: küme birimi, kümeler `Plan\Plan_v9\EV\clusters_ev.json`'dan (SrIRED ve PcIRED aynı küme 182; 3 birim). İkincil havuz P2 = P1 + ProteinGym Activity (birim = UniProt; aynı UniProt'un panelleri birim içinde ortalanır).
* zs_rank (M0): panel içi, üç LLR'nin sıra toplamı; hazır `zs_rank` sütunu kullanılır (PafA/SrIRED/PcIRED için yeniden hesapla ile Spearman >= 0,999 doğrulandı; BglB ve ProteinGym için yeniden hesaplanır, uyum raporlanır). Eşitlikli skorlar M0'da sıra ortalamasıyla ele alınır, seçimde eşitlik beklentisi (bölüm 5) veya sabit tohumlu 1e-9 gürültü (bölüm 6).

## 2. Ortak tanımlar
* Etiket: WT referanslı panellerde ratio = değer/WT; iyileştirici = ratio >= 1,5 (birincil), duyarlılık >= 1,0 ve >= 2,0. NucB için sınıf. ProteinGym için ham y.
* Etiketli alt küme L (N varyant): etiket normal skoru t_i = clip(Phi^-1((sıra_i - 0,5)/N), -2, 2); sıra yalnız L içinde (eşitlikte ortalama sıra). Panelin geri kalan etiketleri yöntemden saklıdır.
* z0 = Phi^-1(zs_rank'in panel içi yüzdeliği) (yüzdelik = (ortalama sıra - 0,5)/n_panel). Etiketsiz bilgi olduğu için tüm panelden hesaplanır.
* Özellikler (etiketsiz, panel içi z-skoru): sap_llr, esm2_llr, esm1v_llr, plddt, BLOSUM62, hidropati değişimi, hacim değişimi, yük değişimi. Son dört, `store_pgfull.pkl`'daki (wt, mt) tablosundan alınır. plddt yoksa (NucB) özellik çıkarılır.
* Tohum: `zlib.crc32(b"L1-2026-12-08:<anahtar>")`; A için anahtar `<enzim>:<N>:<tekrar>`, B için `B:<enzim>:<yapılandırma>:<tekrar>`.

## 3. Sabit yöntem menüsü (bu listenin dışında bir yöntem, ayar veya hiperparametre yoktur)
* M0: zs_rank skoru (z0).
* M1: sabit ofsetli ridge (augmented-ridge tarzı). Artık r_i = t_i - 0,3 z0_i (i in L). Özellik matrisi X (yukarıdaki 8 özellik, panel içi z-skoru, L üzerinde ortalaması çıkarılır), kesişim cezasız. Ceza lambda in {10, 30, 100, 300, 1000, 1e4, 1e6} ızgarasından YALNIZ N etiket üzerinde, kapalı biçim (şapka matrisiyle) leave-one-out artık MSE'sini en küçük yapanla seçilir (eşitlikte büyük lambda). Skor = 0,3 z0 + ridge tahmini. lambda -> sonsuz M0'a gider. N < 4 için M1 = M0.
* M2a, M2b: konum-kardeş önsel (koşullu sıcak nokta genişlemesi). Etiketli varyantlardan iyileştirici tanımı: WT referanslı panelde ratio >= 1,5; WT'siz panelde (NucB, ProteinGym) L içindeki en üst %20 (en az 1). Panel iyileştirici oranı önseli q0 = (s + 0,5)/(N + 1) (s = L içindeki iyileştirici sayısı). Konum j için beta önseli a = q0 (1-rho)/rho, b = (1-q0)(1-rho)/rho; sonsal ortalama q_j = (a + s_j)/(a + b + n_j) (s_j, n_j: j konumundaki etiketli iyileştirici ve etiketli sayısı). Etiketsiz varyant i (konum j) skoru: u_i + max(0, q_j - q0)/(1 - q0), u_i = zs_rank'in panel içi yüzdeliği (0-1). Yalnız yükselten; etiketli konum yoksa skor = u_i. rho = 0,08 (M2a) ve 0,20 (M2b).
* M3: PRIZM tarzı seçim. Aday skorlar {zs_rank, esm2_llr, esm1v_llr, sap_llr}. L üzerinde t ile Spearman en yüksek olan seçilir (eşitlikte bu sıralama önceliği). Uygulanabilirlik: L içinde en az 3 farklı etiket değeri ve std > 0; değilse "uygulanamaz" (sayısı raporlanır) ve M0 kullanılır.
* M4a, M4b: GP. Ortalama 0,3 z0; RBF, uzunluk ölçeği = panel içi ikili uzaklıkların medyanı (PCA16 gömme, `v8\scores\*_emb16.npy`), sinyal varyansı 1,0, gürültü varyansı 0,5 (v7.2/v7.3 protokolü aynen); etiketler t, artık t - 0,3 z0 üzerine koşullanır. M4a skoru = sonsal ortalama; M4b = sonsal ortalama + 1,0 x sonsal sd (v7.3'teki UCB). Yalnız PafA, SrIRED, PcIRED.
* RAND: yalnız bölüm 6'da (rastgele seçim taban çizgisi).
* Menüde başka ayar yoktur; sonradan eklenen her yöntem "keşif sonrası" etiketlenir ve başarı kuralına girmez.

## 4. Değerlendirme A (eğriler)
* Her enzim ve her N in {8, 16, 24, 48, 96, 192} için 50 tekrar: L rastgele (tohumlu), N etiketle yöntem uyarlanır, KALAN varyantlarda (panel - L) değerlendirilir. Tüm yöntemler aynı L'yi görür (eşleşik).
* Ölçüler: Spearman (ratio veya ProteinGym y ile, birincil); AUROC (iyileştirici, yalnız WT referanslı; eşitlik 0,5); kesinlik@%1 ve @%5 (kalan varyantların k = max(1, ceil(f n_kalan)) en üst skorlusu, eşitlikli sınır grubunda kesin beklenti). Sınıf nadirse (iyileştirici sayısı kalan içinde 0) AUROC tanımsız sayılır ve o tekrar atlanır.
* NucB: Spearman ve AUROC(sınıf 2) betimsel.

## 5. Birim testleri
* (i) kesinlik@k eşitlik beklentisi: küçük yapay durumlarda tüm eşitlik bozmalarının tam sayımı ile; (ii) AUROC: sklearn.metrics.roc_auc_score ile; (iii) ridge leave-one-out kapalı biçimi: açık LOO döngüsü ile; (iv) GP sonsal: doğrudan doğrusal cebirle ve sd >= 0 kontrolü; (v) M2 sonsal formülü: elle hesaplanmış küçük örnekle. Başarı: mutlak fark <= 1e-8. Kill: herhangi biri geçmezse hiçbir sonuç raporlanmaz.

## 6. Değerlendirme B (kampanya tekrar oynatma)
* Tur 1 yapılandırmaları: (T) zs_rank'ın ilk k'sı; (X) karışık: k - k/4 üst zs_rank + k/4 zs_rank alt yarısından rastgele (ıslak lab paketindeki 16 yöntem/6 alt yarı oranına yakın üçte-bir yerine dörtte-bir olarak sabitlendi); k in {8, 16}. Tur 2 ve 3: o ana kadar açılan tüm etiketlerle yöntem uyarlanır, etiketsizlerden ilk k seçilir, açılır. Toplam 3k seçim. 50 tekrar (T'de yalnız eşitlik bozma 1e-9 gürültüsü; X'te alt yarı örneklemesi de değişir).
* Yöntemler: M0 (zero-shot açgözlü), M1, M2a, M2b, M3, M4a, M4b, ve RAND (üç turda da düzgün rastgele).
* Ölçüler (tur sonu 1, 2, 3 kümülatif): iyileştirici isabeti (ratio >= 1,5; yalnız WT referanslı paneller); açılan varyantlar içinde en iyi etiketin panel içi yüzdeliği (en iyi-şimdiye-kadar, birincil değil ikincil; ProteinGym ve NucB için tek ölçü); ProteinGym ve NucB'de "isabet" betimsel vekil (panel y yüzdeliği >= 0,95, NucB'de sınıf 2).
* Birincil B ölçüsü: tur 3 sonunda kümülatif iyileştirici isabeti, yapılandırma (T, k = 16). Diğer yapılandırmalar ikincil.

## 7. Başarı ve kill kuralları (önceden sabit)
* Birleşik fark: her enzim için yöntem - M0 eşleşik farkının tekrar ortalaması; havuz = enzim birimlerinin ortalaması; %95 GA = enzim-küme bootstrap (10000 yeniden örnekleme, yüzdelik, tohumlu).
* "Yardım ediyor" = (a) P1 havuzunda eşleşik farkın %95 GA alt sınırı > 0 VE (b) 4 WT referanslı enzimin en az 3'ünde enzim ortalaması farkı >= 0. İkisi birden gerekir; aksi halde "gösterilemedi". GA üst sınırı < 0 ise ek olarak "zarar veriyor" etiketi (betimsel).
* Birincil karar: A için Spearman (her N ayrı), B için bölüm 6'daki birincil ölçü. AUROC, kesinlik@k, diğer B yapılandırmaları ve en iyi-şimdiye-kadar ikincildir ve "yardım ediyor" kararını tek başına vermez. Çoklu karşılaştırma düzeltmesi YOKTUR (yöntem sayısı 7, N sayısı 6); bu nedenle tek bir N'de görülen yardım zayıf kanıttır ve raporda böyle yazılır.
* "İlk yardım ettiği etiket sayısı" = birincil ölçüde kuralı sağlayan en küçük N (yoksa "yok").
* Duyarlılık (karar vermez): küme birimi (3 birim), P2 havuzu (ProteinGym Activity dahil), iyileştirici eşikleri 1,0 ve 2,0.
* Kill: tüm yöntemlerde, tüm N'de birincil kural sağlanmıyorsa sonuç "n = 192'ye kadar basit bir yöntemin zs_rank'i geçtiği gösterilemedi" olarak yazılır. Güç notu: P1'de 4 (kümeyle 3) birim olduğundan bootstrap GA'sı kaba ve kuralın gücü sınırlıdır; bu not sonuca eklenir.
* Eşleşik fark ayrıca "yöntem - RAND" olarak da B'de bildirilir (M0'ın rastgeleyi geçmesi bir kontrol, başarı koşulu değil).

## 8. GOase tek seferlik onay
* Menü ve kriterler yukarıdaki gibi donmuş durumdayken, tüm keşif sonuçları yazıldıktan sonra, GOase_scores.csv (sütunlar ratio, good15, sap_llr, esm2_llr, esm1v_llr, zs_rank, plddt, blosum62, variant, position, wt, mt) ile bölüm 4 ve bölüm 6 TEK KEZ, ayar OLMADAN çalıştırılır. Tek enzim olduğundan "yardım ediyor" kuralı uygulanamaz; bildirilen: her yöntem için M0'a göre eşleşik fark ortalaması ve 50 tekrarın 2,5-97,5 yüzdelik aralığı. Onay ölçütü: keşifte "yardım ediyor" bulunan bir yöntem için aynı N'de GOase eşleşik farkı > 0 ise "işaret onaylandı", değilse "onaylanmadı". Keşifte hiçbir yöntem yardım etmiyorsa GOase aynı menüyle betimsel raporlanır. Dosya eksik veya bozuksa bu söylenir ve adım atlanır. GOase'tan sonra yöntem değiştirilmez.

## 9. Dürüstlük sözleşmesi
* Sonuçlar keşiflidir, taze doğrulama değildir; keşif panelleri üzerinde menü seçimi yapılmamıştır (menü önceden sabit). Etiket sızıntısı yok: yöntemler panel etiketlerini yalnız L (veya açılmış) küme için görür; z0, özellikler ve embedding etiketsiz bilgidir.
* Rapor dili Türkçe, yarışma raporu metni değildir.
