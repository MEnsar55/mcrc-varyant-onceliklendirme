# KRITERLER_D: merged post-lab protokol (bileşen D) başarı ve kill kriterleri (hafif ön kayıt)

Yazıldığı tarih: 2026-12-08. Bu dosya, D bileşeninin hiçbir değerlendirme sonucu (kardeş-iyileştirici koşullu olasılığı kappa, tur-2 simülasyon kazancı, 2'ye 0 kuralının yanlış-kayma oranı, PRIZM-tarzı karşılaştırma ölçümleri, Fisher güç tablosu) hesaplanmadan ÖNCE yazıldı. SHA-256 özeti `KRITERLER_D_2026-12-08.sha256` dosyasındadır. Sonuçlar görüldükten sonra bu dosya düzenlenmez; sapmalar `SAPMA_D.md` dosyasına yazılır. Tüm sonuçlar "keşif" etiketlidir, hiçbiri doğrulama değildir. Ekip içi mühendislik notudur, yarışma raporu metni değildir.

Bu dosya yazılmadan önce yalnız yapısal sayımlar (panel başına konum sayısı ve konum başına varyant sayısı; etiketten bağımsız) ve mevcut EV bileşeninin raporu okundu. Hiçbir etiket-koşullu istatistik görülmedi.

## 0. Kapsam ve yasaklar

* D bileşeni bir donmuş protokol belgesi (`D_PROTOKOL.md`) ve küçük bir post-lab güncelleme betiğidir (`D:\ISEF2\mcrc_v9\postlab\`). Yeni bir puanlama bileşeni, model ağırlığı ya da öğrenilmiş katman YOKTUR (kaynak: tasarım notu; PRIMO ve PRIZM bulgusu: 8-26 etiketle denetimli güncelleme sıfır-atış modelin altında kalır).
* MCR-C etiketleri (5 iyileştirici, 7 kombinasyon, yaklaşık 8 ölü/nötr) hiçbir hesapta kullanılmaz: ne ayarda, ne önselde, ne seçimde, ne simülasyonda. Arm H'nin aday listesi yalnız literatürdeki hotspot KONUMLARINI (940, 1106, 1114) kullanır; bu bir "bilinen cevaptan kurulmuş" kol olarak etiketlenir ve hiçbir isabeti öngörü başarısı sayılmaz.
* Simülasyon yalnız WT referanslı KEŞİF panellerinde çalışır: PafA, SrIRED, PcIRED, BglB (yoğun, n >= 400) ve ikincil olarak EnzyArena ve EnzyExtractDB (C2) küçük panelleri (yalnız kappa için). ProteinGym WT referanslı değildir; karar hesabına girmez. SrIRED ile PcIRED kümede aynı birimdir (EV kümesi: PafA = 180, SrIRED = PcIRED = 182, BglB = 0), FLIP2 IRED SrIRED ile aynı sistem olduğu için ayrıca sayılmaz.
* Dış doğrulama koşusunun taze panelleri (GOase ve B hattı panelleri) AÇILMAZ, okunmaz, hiçbir şeyi ayarlamak için kullanılmaz.
* `D:\ISEF2\mcrc_repo` (commit 85a0cd7) değiştirilmez; yalnız `variants.csv` (etiketsiz sistem çıktısı) okunur. Hiçbir laboratuvar listesi mühürlenmez; sentetik tur-1 verisi yalnız betiği sınamak içindir, aday listesi DEĞİLDİR ve her dosyasında `SYNTHETIC` damgası bulunur.
* Hiçbir indirme yoktur; GPU kullanılmaz.

## 1. Sabit tanımlar

* İyileştirici çağrısı (laboratuvar verisi için, tasarım notu D): aynı plaka WT ortalamasına oranı >= 1,5 olan en az 2 tekrar VE tekrar ortalama oranı eksi 1, WT tekrar CV'sinden (laboratuvarın verdiği göreli CV; kesir olarak) büyük. CV verilmemişse çağrı yapılmaz, betik hata verir. Duyarlılık: eşik 1,0 ve 2,0. Eşik değerleri veri gelmeden önce sabittir.
* Simülasyon panellerinde iyileştirici: panel etiketi oranı >= 1,5 (EV ile aynı; `data.IMP_THR`).
* Kol ve kanal: kol = {selector (zs_rank), stability, random_lower_half, control, gbc, armH}; kanal = E2 kanalları {C_both, C_plm, C_msa, none}. Kol ve kanal atamaları dondurulmuş atama tablosundan gelir, lab verisinden değil.
* zs_rank paneldeki üç LLR'nin sıra toplamıdır (EV `data.zs_within`); sentetik testte `variants.csv` içindeki `skor_zs_rank`/`rank_zs_rank` kullanılır.
* Kapı vekili (YER TUTUCU): A bileşeninin (veto + konsensüs tabanı) dondurulmuş kapısı henüz yoktur. Simülasyonda kapı vekili = panel içi zs_rank yüzdeliği >= 0,30 (kendi tasarım seçimim, çıkarım; duyarlılık: kapısız ve >= 0,50). Betik arayüzü kapıyı bir boole sütunu (`gate_pass`) olarak alır; A dondurulunca simülasyon yeniden çalıştırılmalıdır.
* Rastgele tohum: `zlib.crc32(b"D-2026-12-08:<etiket>")`.
* Çıkarım birimi enzim kümesidir (küme kuralı v2.2, EV `clusters_ev.json`). Yoğun panellerde bağımsız küme sayısı m = 3 beklenir (EV bulgusu); m < 5 iken kesin işaret-çevirme p < 0,05 üretemez ve sonuçlar "betimsel" etiketlenir.

## 2. Betik ve protokol sınaması (T)

* Birim testler: iyileştirici çağrısı (tekrar sayısı, CV kapısı, CV eksik hatası, plaka-WT normalizasyonu), Clopper-Pearson (scipy beta ile karşılaştırma, fark <= 1e-9), Beta-Binomial sonsal ortalama/aralık (kapalı form), genişleme kuralı (sentetik: ekilmiş iyileştirici, kardeş seçimi, taban(0,4 k2) sınırı, test edilmiş ve kapı-dışı varyantların dışlanması, iyileştirici yoksa genişleme yok), "değişiklik yok / karar yok" varsayılanı, PRIZM kapısı (tasarım 20 etiketli ve yayılımlı koşulu: n_seçilmemiş >= 20, >= 5 ölü/düşük (oran < 0,5) ve >= 2 varyant oran >= 1,1; 6 rastgele varyantla çalışmamalı), Arm H (varsayılan 0; en çok 2; destek dosyası yoksa 0; >= 15/19 tarama varsa 0), kol-kaydırma kuralının tek yönlü tetiklenmesi.
* Uçtan uca sentetik tur-1: `variants.csv` evreninden rastgele çekilmiş 26 varyantlık YAPAY paket (kol yapısı 8 + 8 + 6 + 4), yapay lab ölçümleri (WT CV ve tekrarlarla), betik başarıyla rapor üretir ve sentetik damgası taşır.
* Başarı: tüm testler geçer. Kill: herhangi biri geçmezse betik "kırık" sayılır, hata giderilene dek hiçbir simülasyon sonucu raporlanmaz.

## 3. Hotspot genişleme kuralı (simülasyon, yalnız keşif)

Kural (post-lab, tur 2): tur 1'de en az bir iyileştirici varsa, tur-2 yuvalarının en çok floor(0,4 k2) tanesi, iyileştirici konumlarındaki TEST EDİLMEMİŞ kapı geçen kardeşlere verilir; kardeşler konjugat konum sonsalıyla sıralanır: p' = (a + h_j) / (a + b + n_j), a = q (1 - rho)/rho, b = (1 - q)(1 - rho)/rho, q = (H1 + 0,5)/(k1 + 1) (tur-1 toplam isabeti H1, Jeffreys; yalnız tur-1 verisi), h_j ve n_j konumdaki isabet ve test sayısı; eşitlikte zs_rank. Kalan yuvalar statik zs_rank sırasıyla (testliler hariç) dolar. Rho birincil 0,1; duyarlılık 0,08 ve 0,2. Kapasite 40 % yazıdan değil taban alınarak: k2 = 8 için 3 yuva (kendi seçimim: "en çok %40" ifadesini aşmamak için taban; tasarım notundaki tavan(0,4 k2) = 4 yuva = %50 olurdu).

3.1 Kappa (ölçek: konum yüzeyi, tüm panel, kümeler arası). Her yoğun panelde kapı vekilini geçen her iyileştirici i için: i'nin konumundaki diğer kapı-geçen varyantlarda iyileştirici oranı (leave-one-out), iyileştirici başına eşit ağırlıkla toplanır = kappa. Karşılaştırma tabanı = paneldeki kapı geçen tüm varyantlarda iyileştirici oranı (in-gate). Küme düzeyinde oran kappa/in-gate; kümede birden çok panel varsa (SrIRED ve PcIRED) panel oranlarının geometrik ortalaması. Havuzlama: küme düzeyi log-oranların ortalaması. Belirsizlik: iki aşamalı bootstrap (B = 2000): kümeler yerine koyarak, seçilen küme içinde konumlar yerine koyarak; karar LCB'si bu dağılımın %2,5 yüzdeliğidir. İkincil (betimsel, karara girmez): kapısız kappa, ve EnzyArena + EnzyExtractDB küçük panellerinden aynı hesap (en az 2 varyantlı konumları olanlar; küme sayısı bildirilir).

3.2 Tur-2 simülasyonu (yoğun paneller, yalnız küme düzeyinde birleştirme). Her panelde R = 200 alt havuz (konumların %50'si, EV `subpool_indices`), tur 1: kapı geçenler arasında zs_rank açgözlü (R0) ilk k1 = 16 (duyarlılık: k1 = 8 ve 26; konum başına en çok 1 kuralı R1 ile tur-1 duyarlılığı), rastgele eşitlik bozma; tur 2: k2 = 8, iki kol: (a) genişleme kuralı, (b) statik sıradaki sonraki 8. Her iki kol tur-1 seçilmişlerini dışlar. Alt havuz < 4 (k1 + k2) varyant ise çekim atılır ve sayısı bildirilir.
Ölçümler (her panel için, sonra küme ortalaması): P(tur-1 isabeti >= 1); koşullu (tur-1 isabeti >= 1 olan çekimler) ve koşulsuz (tüm çekimler; isabetsiz çekimde kural statiğe eşittir, fark 0) olarak: dH2 = H2(genişleme) - H2(statik) (tur-2 isabet sayısı, 8 yuvada), dS2 = P(tur-2 >= 1 isabet) farkı; kurala göre dolan ortalama genişleme yuvası sayısı; uygun kardeşi olan çekimlerin oranı. Taşınabilir ikincil ölçüm: genişleme yuvalarının isabet oranı ve yerine geçtikleri statik yuvaların isabet oranı (yalnız >= 1 genişleme yuvası dolan çekimlerde). Rho duyarlılığı: rho farklı iken seçilen kümelerin farklı olduğu çekim oranı. Havuzlama: küme ortalaması (SrIRED ve PcIRED önce kendi içinde ortalanır), küme-bootstrap (B = 2000, tohum sabit) ile %95 GA. Karar için koşullu dH2 kullanılır.
Yapısal not (etiketten bağımsız, kayıtlı): yoğun panellerde konum başına ortalama varyant 1,9 (PafA), 4,2 (SrIRED), 2,6 (PcIRED), 2,8 (BglB), yani tur-2'de ulaşılabilir kardeş sayısı gerçek MCR-C evreninden (konum başına yaklaşık 19) çok daha azdır; bu nedenle tur-2 kazancı seyreltilmiş çıkacaktır ve taşınabilir ikincil ölçüm de bildirilir (çıkarım).

3.3 Karar (genişleme kuralı için). Üç durum, öncelik sırasıyla:
* KILL: kappa/in-gate oranının LCB'si <= 1,0 VEYA koşullu dH2'nin (8 yuvada) kümeler arası LCB'si <= -0,2. Sonuç: genişleme kapatılır; yalnız Beta-Binomial defter tutma kalır.
* KEEP: kappa/in-gate LCB > 1,0 VE koşullu dH2 >= +0,3 (8 yuvada) ve LCB > 0 VE dH2 küme düzeyinde en az 2/3 kümede >= 0. Sonuç: genişleme varsayılan olarak floor(0,4 k2) yuvaya kadar açılır; m < 5 ise etiket "KEEP (betimsel)".
* INCONCLUSIVE: diğer her durum. Sonuç (kendi tasarım seçimim, çıkarım): betik genişleme kardeş listesini ve sonsalları BİLGİ olarak basar, varsayılan genişleme yuvası 0'dır; ekibin elle `--genisleme-yuva` ile açması "elle geçersiz kılma, keşif" olarak rapora yazılır.
* Not: "en az 2/3 küme" m = 3 iken en az 2 kümedir.

## 4. Kol kaydırma kuralı (2'ye 0)

Tasarım notu D'nin yargıç düzeltmesi: otomatik kol kaydırma silinmiş, tek varsayılan "en az 2 isabet ve diğer kolda 0 isabet olmadıkça yeniden dağıtım yok"tur. Hesap: iki kol, her biri 8 yuva, eşit gerçek oran r in {0,02; 0,05; 0,1; 0,2; 0,3; 0,5}; yanlış kayma = kol A'da 0 ve kol B'de >= 2 isabet (tek yönlü; iki yönlü de bildirilir), kesin iki terimli toplam. Ek: Fisher kesin tek yönlü p (2'ye 0, 8'e 8 için). Kriter (tasarım notundan): en kötü r için yanlış kayma oranı > %25 ise kural ÖLDÜRÜLÜR ve yalnız bilgi satırı olarak kalır; <= %25 ise "tavsiye" satırı olarak kalır; her iki durumda da hiçbir kayma otomatik DEĞİLDİR (karar ekibindir).

## 5. PRIZM-tarzı karşılaştırma

* Çalıştırma koşulu (D2 tasarımından): seçilmemiş etiketli varyant sayısı >= 20, bunların >= 5'i oran < 0,5 ve >= 2'si oran >= 1,1. Seçilmemiş = rastgele alt-yarı kolu ve (varsa) seçici skorla seçilmemiş kollar; kontroller ve skorla seçilmiş kollar hariç. Koşul sağlanmazsa betik "çalıştırılmadı, n_seçilmemiş = x" yazar. Mühürlenmiş 26 paketinde yalnız 6 rastgele varyant olduğundan (tasarım notu), bu koşulun karşılanmaması beklenen sonuçtur (çıkarım).
* İçerik (çalıştığında): bileşen başına (SaProt, ESM-2, ESM-1v, zs_rank, ve varsa LOR) Spearman ve ortalama kesinlik (AP) lab oranına karşı log2; konum-bootstrap (B = 2000) ile en iyiden fark ve d = fark/SE; hiçbir ağırlık uydurulmaz, hiçbir bileşen betikle silinmez; yalnız yazdırılır.
* Simülasyon (betimsel, yoğun paneller, tüm çekimler rastgele seçilmemiş sayılır): n_u in {20, 50}, R = 500; (i) kapının geçme oranı, (ii) geçenlerde örnek-en-iyi bileşenin tam panel-en-iyi ile aynı olma oranı, (iii) üç LLR bileşeni arasında d > 0,5 ile "en iyiden kötü" ilan edilme oranı ve (iv) boş durum: aynı temel skor artı bağımsız gürültü ile üretilmiş üç eş bileşende (tam-panel rho'ları eşit ölçekli) en iyiden d > 0,5 ile kötü ilan oranı (yanlış ayırt etme). Karar eşiği yoktur (betimsel); ama (iv) %10'u aşarsa protokol belgesine "bu karşılaştırma yalnız bir döküm"dür notu yazılır; sistemi hiçbir koşulda değiştirmez.

## 6. Güç bilgi tablosu (betimsel)

Kol çifti boyutları (8 e 8; 14 e 4; 10 a 4) ve gerçek oran çiftleri için Fisher kesin tek yönlü p < 0,05 verme olasılığı ve 2'ye 0 kuralı tetikleme olasılığı (kesin toplam). Amaç: 8-26 etiketle "karar yok" varsayılanının neden beklenen sonuç olduğunu sayıyla göstermek. Eşik yoktur.

## 7. Arm H

* Varsayılan 0 yuva. En çok 1-2 yuva, yalnızca Liu 2016 kütüphane tasarımı ya da ek dosyası ELDE EDİLMİŞSE ve her hotspot (940, 1106, 1114) için taranmış ikame sayısı < 15 (19 üzerinden) ise. Elde edilmemişse (kesme: 18 Aralık) ya da herhangi bir hotspot >= 15/19 taranmışsa 0 yuva (ekip yine de N940L için 1 yuvayı "etiketli mekanizma testi" olarak seçebilir; öneri 0). Bu sayıların tamamı tasarım notundan alınan kural parametreleridir, ben hesaplamam.
* Aday listesi (koşullu): `variants.csv` içinden üç hotspot konumundaki tüm ikameler, bilinen 5 yayımlanmış tekli HARİÇ, zs_rank sırasıyla, konum başına 1; tasarım notundaki beklenti N940L, K1106A, S1114T'dir; betik bunu `variants.csv`'den yeniden üretir ve uyum bildirir. F_A/F_G bayrakları A bileşeninde tanımlıdır; burada uygulanmaz, yuva verilmeden önce uygulanmalıdır (not).
* Etiket: "bilinen cevaptan kurulmuş, doğrulama değil". Arm H isabeti hiçbir ortamda öngörü başarısı olarak yazılmaz; baş liste (zs_rank) sonucundan ayrı raporlanır.

## 8. Sonuçların protokole etkisi (özet)

* Her kill, mevcut sisteme (zs_rank + güvenlik süzgeci, genişleme yok, Arm H = 0, kol kaydırma yok) döner.
* Varsayılan çıktı: tur-1 isabet sayısı ve kesin aralıklar + "değişiklik yok / karar yok". Genişleme yalnız yukarıdaki KEEP durumunda ve tur 1'de en az bir iyileştirici varken önerilir.
* Beklenen en olası sonuç (tasarım notu, çıkarım): 8-26 etiketle "karar yok"; genişleme kuralı için kappa oranı 1,06-1,38 aralığındadır (tasarım notunun kendi ölçümü), kazanç ölçülemeyecek kadar küçüktür ve m = 3 küme ile istatistiksel karar mümkün değildir. Bu sonuç çıkarsa aynen yazılır; hiçbir eşik, kapı vekili, k ya da panel kümesi sonuç görüldükten sonra değiştirilmez.

## 9. Dürüstlük sözleşmesi

* Hesaplanmayan ya da hesaplanamayan her şey "hesaplanmadı" diye yazılır; sayısal her değer bir dosya ya da çalıştırılmış hesaptan gelir. Çıkarım olan yerler "çıkarım" ile işaretlidir.
* Kapı vekili ve taban/tavan seçimi gibi kendi tasarım seçimlerim yukarıda işaretlidir; sonuca göre değiştirilmez.
