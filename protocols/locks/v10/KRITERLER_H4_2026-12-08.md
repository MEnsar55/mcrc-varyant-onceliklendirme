# KRITERLER_H4: konum-öncelikli iki turlu stratejinin keşif simülasyonu (ön kayıt)

Tarih: 2026-12-08. Bu belge hiçbir H4 simülasyonu çalıştırılmadan önce yazılır ve SHA-256 ile mühürlenir; sonradan düzenlenmez. Sapmalar `SAPMA_H4.md` dosyasına yazılır. Bu belge ekip içi mühendislik protokolüdür; yarışma raporu metni, araştırma planı, özgünlük ya da sonuç cümlesi değildir. Tüm sonuçlar keşif düzeyindedir, hiçbiri doğrulama değildir.

## 1. Soru ve sınırlar

Soru: laboratuvarın ilk turunda (k1 varyant) ölçülen etiketler, ikinci tur (k2 varyant) için aynı konumdaki kardeşleri seçmekte kullanılırsa, toplam bütçe (k1 + k2 = 26) içinde bulunan toplam iyileştirici sayısı, tüm bütçeyi zs_rank ile açgözlü harcamaya (S0) göre artar mı. Bu, H4 hipotezinin yoğun doygunlaştırılmış keşif manzaralarında, etiketleri zaten açılmış verilerde yapılan bir simülasyonudur. Yalnız zs_rank (dondurulmuş kod, commit 85a0cd7) kullanılır; hiçbir model yeniden eğitilmez, hiçbir skor değiştirilmez.

Kapsam dışı ve açılmayacak olanlar: MCR-C etiketleri (5 bilinen iyileştirici, 7 kombinasyon, yaklaşık 8 ölü varyant) açılmaz ve kullanılmaz; taze enzimlerin (SHP2/PTPN11, TEV proteaz) model-etiket istatistiği için etiketleri bu bileşende açılmaz ve bu bileşende hiçbir hesaba girmez; bu iki enzim ileride bu menünün ileriye dönük sınanması için saklıdır. MCR-1/colistin/EptA araması yapılmaz. Mevcut belgeler ve dondurulmuş kod değiştirilmez.

## 2. Manzaralar, iyileştirici tanımları, birimler

Yoğun keşif manzaraları (birincil değerlendirme):

1. AmiE, üç okuma ACT, PR, IB (`Plan\Dis_Dogrulama\AmiE\scores\AmiE_scores_{ACT,PR,IB}.csv`, zs_rank sütunu hazır). Birincil iyileştirici: zeta > 0,15 (sütun `good_primary`, doğrulanacak: zeta > 0,15 ile aynı küme olmalı). Duyarlılık: `good_DR` (iki tekrarın ikisinde de). ACT ve PR korelasyonlu (r yaklaşık 0,83-0,90); üç okuma TEK enzimdir. Her okuma ayrı raporlanır, ayrıca "AmiE birleşik" görünümü verilir ve AmiE tek enzim sayılır.
2. GOase (`Plan\Dis_Dogrulama\scores\GOase_scores.csv`, 6.685 tekli, 352 konum, zs_rank sütunu hazır). Birincil iyileştirici: ratio >= 1,0 (K = 264). Gerekçe: ratio >= 1,5 yalnız 4 iyileştirici içerir; 26 yuvalı bir simülasyonda 4 pozitifle karşılaştırma anlamlı değildir. ratio >= 1,5 yalnız betimsel olarak (bulunan sayısı, kaç tekrarda en az 1) raporlanır, kurala girmez.

Seyrek karşıt paneller (kurala girmez, havuzlanmaz, ayrı raporlanır): PafA, SrIRED, PcIRED (`mcrc_repo\results\benchmark\*.csv`) ve BglB (`mcrc_v9\evidence\data.py` yükleyicisinin kullandığı v7 satırları ve kcat WT değeri). İyileştirici tanımı D bileşeniyle aynı: ratio >= 1,5. Konum başına ölçülmüş varyant sayısı 1,9-4,2 aralığındadır; gerçek MCR-C evreni yaklaşık 19'dur.

Aday havuzu: ilgili manzarada ölçülmüş tüm varyantlar (laboratuvar yalnız ölçülmüş olanı "test edebilir"). zs: manzaranın zs_rank sütunu (yüksek = iyi, üç LLR'nin sıra toplamı); seyrek panellerde harness ile aynı panel-içi zs (üç LLR sütununun sıra toplamı). Eşitlikler rastgele bozulur.

## 3. Strateji menüsü (sabit)

Havuz, her tekrarda konumların rastgele yüzde 50'sinden oluşur (D bileşenindeki `subpool_indices` ile aynı mantık: seçilen konumların tüm ölçülmüş varyantları). Her tekrarda tüm stratejiler AYNI alt havuz ve AYNI eşitlik bozma vektörü üzerinde çalışır (eşleşmiş karşılaştırma). AmiE'nin üç okuması ve DR duyarlılığı aynı tekrarda aynı konum alt havuzunu ve varyant başına aynı eşitlik değerlerini paylaşır.

- S0: bütün bütçe (k1 + k2) için zs_rank'e göre açgözlü. Tur 1 = ilk k1, tur 2 = sonraki k2 (strateji turdan bağımsızdır, tur ayrımı yalnız raporlama içindir).
- S1(c), c in {1, 2}: Tur 1 = zs sırasıyla, konum başına en çok c varyant olacak biçimde ilk k1 varyant. Etiketler açılır. Tur 2 = tur 1'de en az bir iyileştirici bulunan konumlardaki TEST EDİLMEMİŞ kardeşlerden, tüm bu konumlar birleşik, zs'si en yüksek k2 tanesi. Doldurma kuralı: kardeş sayısı k2'den azsa ya da hiç isabet yoksa, kalan yuvalar zs sırasındaki sonraki test edilmemiş varyantlarla doldurulur; bu doldurmada konum başına toplam (iki tur boyunca) test edilmiş sayısı c'yi aşamaz (tur 1 kuralının devamı). Kardeş seçiminde konum başına sınır yoktur.
- S2 (konum-öncelikli): Konum tolerans skoru, o konumdaki varyantların alt havuz içi zs yüzdeliklerinin (yüzdelik = ortalama sıra / alt havuz boyutu, eşitlikte ortalama sıra) en yüksek üçünün ortalamasıdır (konumda 3'ten az varyant varsa mevcutların ortalaması; en az 2 varyantı olmayan konum aday değildir). Tur 1 = skora göre en iyi k1/2 konum, her birinde zs'si en yüksek 2 ikame. Tur 2 = S1'deki gibi (isabet konumlarının test edilmemiş kardeşleri, zs'ye göre k2). Doldurma kuralı: kalan yuvalar, tolerans sırasında sıradaki kullanılmamış konumlara, her birinde en iyi 2 ikame ile, kalan yuva sayısında kesilerek verilir.
- S3 (rastgele konum kontrolü): S2 ile aynı yapı; konumlar aday konumlar arasından rastgele (her tekrarda bağımsız) sıralanır, tolerans skoru kullanılmaz. Tur 2 ve doldurma S2 ile aynı, doldurma sırası rastgele konum sırasıdır.

Bütçeler (k1, k2): (12, 14), (16, 10), (8, 18) (toplam 26, laboratuvar paketi büyüklüğü; karar kuralı bu üçüne uygulanır) ve duyarlılık olarak toplam 40 için (24, 16) (kurala girmez).

Tekrar sayısı R = 200 (rastgele alt havuz ve eşitlik bozma). Rastgelelik tohumu: `crc32("H4-2026-12-08:" + etiket)` biçiminde sabit dizgelerden (etiket = manzara adı ve amaç).

## 4. Metrikler

Birincil metrik: tur 2 sonunda kümülatif bulunan iyileştirici sayısı (en çok k1 + k2). Eşleşmiş fark: strateji eksi S0 (aynı tekrarda). Raporlanacaklar, her hücre için (manzara x strateji x bütçe): ortalama bulunan sayı, tur 1 ve tur 2 isabeti, P(tur 1'de en az 1 isabet), koşulsuz fark (tüm tekrarlar), tur-1-isabet-koşullu fark (stratejinin kendi tur 1'inde en az 1 isabet olan tekrarlar; S0 aynı tekrarlarda karşılaştırılır), kardeş yuvalarının isabet oranı ve yerlerine geçen S0 yuvalarının isabet oranı (S0'ın aynı tur-2 yuva sayısı için tur 2 isabet oranı), tur 2'de hazır kardeş yuvası sayısı (isabet konumu başına test edilmemiş ölçülmüş kardeş sayısı), doldurmaya düşen yuva sayısı.

AmiE birleşik: üç okumanın (ACT, PR, IB) eşit ağırlıklı ortalaması (fark sayıları ortalanır; IB'nin taban oranı 0,078 ile ACT 0,014 ve PR 0,019'dan yüksek olduğundan sayı ortalaması IB tarafından baskın olabilir; bu nedenle tutarlılık koşulu aşağıda eklenmiştir). Duyarlılık: göreli birleşik (her okumanın farkı kendi S0 ortalamasına bölünüp ortalanır), kurala girmez.

Belirsizlik (birim: konum bloğu): her manzaranın konumları yerine koyarak yeniden örneklenir (2000 çekim; tohum = crc32 ile sabit dizgeler). Her konumun, R tekrar boyunca ortalanmış eşleşmiş fark katkısı (o konumda bulunan iyileştirici farkı) saklanır; bootstrap çekimi bu katkıların yeniden örneklenen konumlar üzerinden toplamıdır. Koşullu fark için katkılar yalnızca ilgili tekrarlardan toplanır ve o tekrarların sayısına bölünür (payda sabit). %95 aralık: yüzde 2,5 ve 97,5 yüzdelikleri; "alt 95% sınır" yüzde 2,5 yüzdeliğidir. Sınır: bu bootstrap seçimin kendisini yeniden çalıştırmaz (seçim kuralı sabit tutulur; konum düzeyinde örnekleme ve R tekrar ortalaması dikkate alınır); yani seçim kuralının kendi varyansını ve tek enzim olmasının getirdiği belirsizliği yakalamaz. AmiE birleşik için bootstrap, ortak konum indeksi üzerinde üç okumanın katkıları aynı çekimde ortalanarak yapılır; koşullu birleşik fark, okuma başına koşullu farkların ortalamasıdır. Üç strateji (S1c1, S1c2, S2) denendiği için çoklu karşılaştırma duyarlılığı olarak yüzde 1,67 yüzdeliği (Bonferroni 0,05/3) da basılır; kurala girmez.

Seyrek paneller için aynı hesaplar, aynı bootstrap ile yapılır ve her panel ayrı raporlanır.

## 5. Karar kuralları (sayısal)

Strateji X in {S1c1, S1c2, S2} ve manzara M için:

- X, M'de YARDIM EDER, eğer üç bütçeden (12,14), (16,10), (8,18) en az ikisinde birincil eşleşmiş fark (koşulsuz, X eksi S0) > 0 ve bootstrap alt 95% sınırı > 0 ise. AmiE birleşik için ek tutarlılık koşulu: o bütçelerde ACT, PR, IB okumalarından en az ikisinde nokta tahmini fark > 0 olmalıdır.
- X, M'de ÖLÜDÜR (kill), eğer üç bütçeden en az ikisinde nokta tahmini fark <= 0 ise (M = AmiE birleşik ya da GOase).
- X, AmiE birleşik VE GOase'de yardım ediyorsa, strateji KANDİDAT'tır.
- X, AmiE birleşik veya GOase'den en az birinde ölü ise ÖLÜ; aksi halde BELİRSİZ.
- H4 genel: en az bir strateji KANDİDAT ise "H4 kandidat (yalnız keşif)"; üç strateji de ÖLÜ ise "H4 öldü"; diğer durumlarda "belirsiz". Yalnız iki yoğun enzim bulunduğundan ve bunlardan AmiE tek enzim, GOase bir başka enzim olduğundan, "kandidat" sonucu bile yalnız keşif kanıtıdır; ileriye dönük sınama (taze enzim ya da laboratuvar) gerekir; "öldü" sonucu ise yalnız bu iki manzara ve bu menü için geçerlidir.

Seyrek paneller bu kurala girmez; yalnız karşıt olarak ve D bileşeninin kill koşulunun yeniden üretimi olarak raporlanır. Yeniden üretim: manzara başına aynı konumda ek iyileştirici oranı (D'deki kappa tanımı: kappa = toplam_j i_j (i_j - 1) / (n_j - 1) bölü toplam_j i_j; konum içi taban oranı = toplam i_j / toplam n_j; oran = kappa / taban), kapısız ve zs yüzdeliği >= 0,30 kapılı olarak, dört seyrek panelde ve yoğun manzaralarda aynı tanımla hesaplanır; D'nin dondurulmuş sonucu (`Plan_v9\D\sim_expansion_sonuc.json`, küme-geometrik ortalaması 1,01) yalnız karşılaştırma için alıntılanır. Bu simülasyonun yuva türü isabet oranları konum başına ölçülmüş varyant sayısıyla ilişkilendirilerek yorumlanır; nedensel iddia kurulmaz (panellerin başka farkları da vardır).

## 6. Oracle tavanları

Yalnız "sızdıran tavan" etiketiyle: (a) kardeş-oracle: tur 1 gerçekleştikten sonra isabet konumlarında bilinen iyileştirici kardeşleri seçebilen tur 2 (bulunan = tur 1 isabeti + min(k2, o konumlardaki test edilmemiş iyileştirici sayısı)); (b) genel oracle: min(k1 + k2, havuzdaki iyileştirici sayısı). Bunlar bir stratejinin elde edebileceği şey değildir; strateji farkının büyüklüğünü yorumlamak içindir ve hiçbir karar kuralına girmez.

## 7. Tanılama (MCR-C rejimi)

Yoğun manzaralarda tur 2'de isabet konumu başına hazır kardeş sayısı ölçülür ve MCR-C'nin yaklaşık 19 ikamesiyle (eksi tur 1'de test edilen, eksi veto edilenler; veto oranı 0, yüzde 25, yüzde 50 senaryoları) karşılaştırılır. Ölçülen tur 1 isabet oranı (yuva başına) ve zs_rank zenginleşmesi (tur 1 isabet oranı / manzara taban oranı) ile, taban oranı p0 in {1, 2, 3, 5} yüzde için (a) tur 1'de en az bir isabet olasılığı 1 - (1 - min(1, zenginleşme x p0))^k1 (bağımsızlık varsayımıyla), (b) ölçülen kardeş isabet oranının taban orana göreli zenginleşmesi sabit tutularak (açık biçimde bir ekstrapolasyon; sınanmamıştır) beklenen tur 2 kazancı ve (c) bunların S0'a göre koşulsuz beklenen farkı hesaplanır. Bu bölüm betimseldir.

## 8. Raporlama ve sınırlar

H4_RAPOR.md (Türkçe düz yazı, ünlem işareti yok) bütün hücreleri, kuralların uygulanışını, oracle tavanlarını (sızdıran), seyrek karşıt sonuçları ve tanılamayı verir. Sınırlar baştan şunlardır: iki yoğun enzim (AmiE tek enzim; üç okuma bağımlı), GOase'de iyileştirici eşiği 1,0x (gürültü payı yüksek olabilir), AmiE'de üst-26 isabetlerin çoğu marjinal iyileştiricilerdir (zeta 0,15-0,30), seçim türü ve konum bloğu bootstrap'ının seçim varyansını içermemesi, etiketlerin keşif amaçlı açılmış olması, mekanizma iddiası kurulmaması. Hiçbir yarışma raporu metni üretilmez.
