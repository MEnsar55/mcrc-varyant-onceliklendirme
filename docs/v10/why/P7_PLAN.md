# P7 PLAN: ek dil modelleri (hesaplamadan önce yazıldı, sonradan değiştirilmez)

Durum: keşifsel ve betimsel. Bu çalışma hipotez üretir, hiçbir şeyi doğrulamaz. Etiketli manzaraların hepsi artık keşif verisidir; bu çalışmada hiçbir son yöntem ayarlanmaz. Aşağıdaki liste, sonuç görülmeden önce, "bulgu aranmadığının" denetlenebilmesi için yazılmıştır. Planda olmayan her analiz raporda "plan dışı" etiketiyle ayrı verilir. MCR-C etiketlerine ve malonil-CoA redüktaz verisine hiç dokunulmaz.

## 1. Sorulan soru

Eğitimsiz (training-free) ek modellerden bir ya da ikisi, mevcut zs_rank (SaProt, ESM-2 650M, ESM-1v sıra toplamı) üstüne eklenince ya da onun bir üyesinin yerine konunca, bağımsız enzimlerde ölçülebilir kazanç veriyor mu (AUROC_imp, Spearman, precision@k)? Kazanç yoksa bunu da açıkça yazarız.

## 2. İndirme sınırı ve aday modeller (kararlar önceden)

Görev kuralı: toplam yeni indirme 1 GB altında, D: boş alan 3 GB altına düşmeyecek (başlangıçta yaklaşık 7,7 GB boş). Hugging Face dosya boyutları hesaplamadan önce sorgulandı:

| Aday | Boyut | Karar |
|---|---|---|
| ESM-C 600M (esmc-600m-2024-12, tek .pth dosyası) | 2.300 MB | Yerelde ÇALIŞTIRILMAZ (1 GB sınırını aşar). Bunun yerine ProteinGym v1.3 AMIE üyesindeki hazır ESMC-600M ve ESMC-300M sütunları kullanılır (yalnız AmiE) |
| ESM-C 300M | 1.332 MB | Yerelde çalıştırılmaz (aynı neden); hazır sütun |
| ESM2-3B | yaklaşık 11.000 MB (fp32 .bin) | Yerelde çalıştırılmaz; hazır ESM2_3B ve ESM2_15B sütunları (yalnız AmiE) |
| VespaG | ESM2-3B gömmesi ister | Yerelde çalıştırılmaz; hazır VespaG sütunu (yalnız AmiE) |
| ProSST-2048 | 469 MB ağırlık + resmi kod deposu (shallow clone) | Yerelde çalıştırılır. Lisans: depo CC BY-NC-ND 4.0 (ticari olmayan, türev yok); ağırlık sayfasında lisans alanı yok, kayıt altına alınır |
| ESM-2 150M | zaten yerelde (önbellekte) | Yerelde çalıştırılır; indirme yok |

Yeni indirme toplamı (ProSST ağırlığı, depo, ProteinGym AMIE üyesinin 4,7 MB sıkıştırılmış baytı, AlphaFold yapı dosyaları) raporda ölçülerek verilir.

## 3. Manzaralar, dizi ve yapı

Beş bağımsız enzim birimi (toplulaştırmada her birim eşit ağırlıkta): AmiE (ACT, PR, IB tek birim sayılır; birim değeri üç substratın ortalaması, ACT ayrıca birincil raporlanır), GOase, PafA, SrIRED, BglB (556). PcIRED SrIRED ile aynı birim olduğundan ve zaman sınırı nedeniyle puanlanmaz. PjxA, GDH çok küçük olduğundan kapsam dışı.

İyileştirici tanımları (sabit): AmiE zeta > 0,15 (duyarlılık: zeta > 0,30); PafA, SrIRED, BglB, GOase oran >= 1,5 (GOase'de 4 varyant; ikincil: oranı en yüksek %1). Bağımlı sürekli ölçü: AmiE zeta, diğerleri oran.

Diziler ve yapılar: AlphaFold DB modelinin kendi dizisi ile yapısı birlikte kullanılır (ProSST için dizi ile yapı simgeleri aynı uzunlukta olmak zorunda). AmiE P11436 (346), PafA Q9KJX5 (546), SrIRED D2B7Z8 (291), BglB P22073 (448), GOase P0CS93 (bölge 24-662, tam yapıdan simgeler kesilir). Varyant WT harfleri diziyle konum kaydırması taranarak (yalnız WT harf eşleşmesi; etiket kullanılmaz) doğrulanır; eşleşme oranı >= %95 değilse o enzim kapsam dışı bırakılır ve nedeni yazılır. WT harfi uyuşmayan varyantlar yeni modellerde tanımsızdır ve tüm karşılaştırmalarda (zs_rank dahil) değerlendirme kümesinden çıkarılır; zs_rank bu küme içinde yeniden sıralanır.

## 4. Skor tanımları

Maskeli marjinal LLR (donmuş tanım): konum maskelenir, log p(mut) - log p(wt). ESM-2 150M ve ProSST-2048 için tüm 19 ikame, varyant tablosundaki tüm konumlar için yerelde hesaplanır. ProSST için birincil sürüm maskeli marjinaldir (yapı simgesi korunur, amino asit maskelenir); ikincil sürüm resmi kodun maskesiz WT-marjinalidir (tek ileri geçiş). Mevcut üç bileşen (sap_llr, esm2_llr, esm1v_llr) tablolardaki değerleriyle kullanılır, yeniden hesaplanmaz. GPU yalnız kilit dizini altında kullanılır.

Hazır skorlar (ProteinGym v1.3, AMIE_PSEAE_Wrenbeck_2017 üyesi): arşivdeki tüm model sütunları aynı etiketsiz tabloya eklenir; yön, etiket kullanılmadan, esm2_llr (650M) ile Spearman işaretinden doğrulanır. Skor etikete bağlı olmadığından aynı skorlar ACT, PR ve IB için kullanılır. Kapsam (6.227 varyant, bizim birleşim 6.416) bildirilir ve karşılaştırma kesişimde yapılır.

Yerel doğrulama: yerel ESM-2 150M (AmiE) ile ProteinGym ESM2_150M arasındaki Spearman bildirilir; yerel ProSST maskesiz WT-marjinal (AmiE) ile ProteinGym ProSST-2048 arasındaki Spearman bildirilir (v7.4'te AFDB tam boy yapı ile 0,88-0,96 görülmüştü; bir eşik uygulanmaz, yalnız bildirilir).

## 5. Analizler (hepsi her manzarada; çok-model seçimi yok, çünkü aday kümesi yukarıda sabit)

B1. Tek model başarımı: her manzarada ve her modelde AUROC_imp, Spearman (zeta ya da oran ile), precision@k (AmiE için k = 26 ve k = 63; diğerleri için k = max(16, tavan(0,02 n)) ve ayrıca %1). Karşılaştırma modelleri: SaProt, ESM-2 650M, ESM-1v, zs_rank, BLOSUM62 (AmiE'de), yeni modeller.

B2. Bileşenlerle korelasyon: her manzarada yeni modelin ham LLR'sinin SaProt, ESM-2, ESM-1v ve zs_rank ile Spearman korelasyonu; konum ortalaması çıkarılmış (konum içi) korelasyon da.

B3. Birleşim kazancı (sıra toplamı): E0 = zs_rank; E1 = zs_rank + yeni model (dört üye, eşit ağırlık); E2 = ESM-2 650M yerine ESM-2 150M (yalnız o model için); E3 = SaProt yerine ProSST (yalnız ProSST için); E4 = zs_rank + ProSST + ESM-2 150M (iki yeni model birlikte). Her biri için zs_rank'a göre fark: AUROC_imp, Spearman, precision@k. Fark için konum-kümeli bootstrap (2.000 tekrar, konumlar yerine koyarak), %95 aralık. Aralık betimseldir, onay sayılmaz.

B4. Ağırlık: sıra yüzdelikleri düzeyinde skor = yüzdelik(zs_rank) + w x yüzdelik(yeni), w ızgarası {0; 0,25; 0,5; 1; 2; 4}. Bir enzim birimi dışarıda bırakılıp (bir-enzim-dışarıda), kalan birimlerde ortalama AUROC_imp'i (eşit birim ağırlığı) en çok yapan w seçilir (eşitlikte küçük w), dışarıdaki birimde uygulanır. Dışarıda tutulan AUROC_imp ve Spearman, zs_rank'a karşı bildirilir. Birim sayısı 5 olduğundan sonuç yalnız betimseldir.

B5. Hazır skorlar (yalnız AmiE): arşivdeki her modelin tek model AUROC_imp ve Spearman değeri (ACT, PR, IB), model ailesi ve parametre sayısı ile; model boyutu eğrisi (ESM-2 8M, 35M, 150M, 650M, 3B, 15B); birleşim kazancı yalnız önceden ilan edilen aday kümesinde: ESMC-600M, ESMC-300M, ESM2_3B, ESM2_15B, ESM1v_ensemble (beş ESM-1v), ProSST-2048 (resmi), VespaG, ESM3, PoET ve VenusREM (son ikisi MSA/aile tabanlıdır, ayrı etiketlenir); E1 biçiminde (zs_rank + aday).

B6. Çalışma süresi ve bellek: her modelin yükleme süresi, tarama süresi, en yüksek GPU belleği ve çalışma kümesi; dosya boyutu ve lisans.

## 6. Dürüstlük kuralları

Kazanç yoksa "yok" yazılır. En iyi görünen model ya da birleşim, önceden listelenmemişse, "plan dışı" denir. Eşik üstü varyant sayısı 4 (GOase) ya da konum sayısı küçük olan yerlerde AUROC değerleri gürültülüdür; bu yazılır. Beş birim, her enzim için tek küme, konum kümelenmesi ve AmiE'nin üç substratının tek enzim olması sınırlar olarak raporda tekrarlanır. Hiçbir sonuç "doğrulandı" diye anılmaz.

## 7. Temizlik

İndirilen ağırlık ve depo, test sonunda toplam model önbelleği 1 GB'ı aşarsa silinir; ne silindiği raporda söylenir. Yeni kod: D:\ISEF2\mcrc_v10\why\p7\; tablolar: D:\ISEF2\Plan\Plan_v10\why\P7\; rapor: D:\ISEF2\Plan\Plan_v10\why\P7_RAPOR.md.
