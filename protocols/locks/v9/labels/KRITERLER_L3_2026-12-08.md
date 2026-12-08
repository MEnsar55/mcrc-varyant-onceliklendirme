# KRITERLER_L3: aileye özgü aktarım (L3) başarı ve ölme kriterleri (hafif ön kayıt)

Yazıldığı tarih: 2026-12-08. Bu dosya, L3 bileşeninin hiçbir değerlendirme sonucu (skor-etiket ilişkisi, Spearman, AUROC, ilk-%10 isabeti, model farkı) hesaplanmadan ÖNCE yazıldı. SHA-256 özeti `KRITERLER_L3_2026-12-08.sha256` dosyasındadır. Sonuçlar görüldükten sonra bu dosya düzenlenmez; sapma `SAPMA_L3.md` dosyasına yazılır. Tüm sonuçlar "keşif" etiketlidir, hiçbiri doğrulama değildir. Ekip içi mühendislik notudur, yarışma raporu metni değildir.

## 0. Önceden bilinenler ve kapsam
* Soru: MCR-C'nin katalitik parçası SDR/NADPH-bağımlı oksidoredüktaz kıvrımındadır; yalnız akraba enzimlerin varyant-düzeyi verisiyle eğitilen bir katman, genel (tüm enzimler) katmanın başaramadığı aile-içi aktarımı yapabilir mi?
* Önceden bilinen ve tasarımı etkilemiş olabilecek bilgi: ekibin eski envanter raporunda (B_yerel_envanter.md) GDH, MCKcat-SDR ve SrIRED için toplu sayılar (iyileştirici oranları, tek bir zs_rank AUROC değeri) okundu. Bu raporda M0 için kümesel olmayan toplu sayılar vardı (Spearman: GDH 0,665 [3 iyileştirici], SrIRED 0,374, PafA kcat 0,467, BglB 0,541); Ssal-KRED için eski veri taramasında yalnız toplu iyileştirici oranı (>=1,0x: 43/119; >=1,5x: 10/119) görülmüştü. Bunun dışında L3 için kurulan yeni panel tablolarında etiket sütunları bu dosya yazılana kadar hesaba katılmadı, özetlenmedi, dağılımına bakılmadı; veri tablosuna yüklendi ancak hiçbir istatistik alınmadı. Menü ve eşikler bu toplu sayılardan ayarlanmadı.
* Taze panel kuralı: GOase puanları (`D:\ISEF2\Plan\Dis_Dogrulama\scores\GOase_scores.csv`) ve B hattı panellerinin etiketleri yöntem geliştirme sırasında AÇILMAZ. GOase yalnızca bölüm 8'deki koşulla, tek seferlik doğrulama olarak açılabilir.
* `D:\ISEF2\mcrc_repo` (commit 85a0cd7) değiştirilmez. Hesaplar yalnız CPU'dadır (Ssal-KRED puanlama adımı hariç; o adım GPU kilidiyle yapıldı ve etiket kullanmadı).
* Veri toplamı yeni indirme içermez; tek istisna Ssal-KRED için AlphaFold DB yapısıdır (Q9UUN9, yaklaşık yüz KB).

## 1. Aile üyeliği kuralı (etiketlere bakılmadan, dizi düzeyinde; kod `s01_family.py`)
* Motif A: `[TS]G.{3}G.G` (klasik TGxxxGxG) veya `[TS]G.{2}G.{2}[GA]` (genişletilmiş SDR, TGxxGxxG); başlangıç konumu ilk 60 kalıntıda.
* Motif B: `Y.{3}K` (katalitik YxxxK); A başlangıcından 70-220 kalıntı aşağıda.
* SW: MCR-C alanı (A9WIU3 550-1219) ile yerel Smith-Waterman (BLOSUM62, -11/-1) ham skoru >= 100 (ekibin önceki SDR listesindeki eşik).
* AILE1 (SDR-benzeri, birincil aile) = (A ve B) VEYA SW >= 100.
* AILE2 (gevşek aile) = AILE1 + imin redüktazlar (SrIRED, PcIRED; adla).
* AILE3 = AILE2 + EC numarası 1.1.1.* olan enzimler (CH-OH üzerine etkiyen NAD(P) oksidoredüktazlar: SDR, alkol dehidrojenaz, aldo-keto redüktaz, MDH/LDH vb.).
* AILE4 = AILE3 + EC numarası 1.* olan tüm enzimler (oksidoredüktaz sınıfı). EC bilgisi EnzyArena, MCKcat ve EnzyExtractDB tablolarından gelir; yoğun panellerde (PafA, BglB, PjxA) EC boş sayılır, çünkü oksidoredüktaz değildirler.
* Merdiven: AILE1 < AILE2 < AILE3 < AILE4 < TÜMÜ (F2'nin eğitim havuzu).
* Kural geliştirme notu (dürüstlük): kuralın ilk taslağında motif A tek biçimliydi ve konum sınırı yoktu. Dizi-düzeyi üyelik listesine (etiketsiz) bakıldığında taslak aspartokinaz, selülaz ve glutamat dehidrojenaz gibi alakasız enzimleri yakaladığı ve Ssal-KRED'i (genişletilmiş SDR, TGANGFVA) kaçırdığı görüldü; konum sınırı ve genişletilmiş motif bu nedenle eklendi. Etiketler bu karardan önce de sonra da açılmadı. Üyelik tabloları: `L3_enzim_aile_uyeligi.csv`, `L3_panel_envanteri.csv`.
* Aile üyelik sayıları (yalnız dizi-düzeyi, `s01_family.py` çıktısı): AILE1 15 enzim, 3 küme, 17 panel, 294 varyant; AILE2 17 enzim, 4 küme, 19 panel, 2251 varyant; AILE3 47 enzim, 19 küme, 73 panel, 2736 varyant; AILE4 131 enzim, 77 küme, 209 panel, 3896 varyant; tüm havuz 860 panel, 391 küme, 12002 varyant.
* Küme birimi: ekip kuralı v2.2 (SW kimlik >= 0,30 VE kapsama >= 0,50 VE E <= 1e-5, single linkage; kodu depodaki `vendor/scale/cluster.py` ile aynı, özeti doğrulandı). Aynı enzim farklı kaynaklarda (EnzyArena, MCKcat, EnzyExtract) görünebilir; küme kuralı bunları tek birime toplar.

## 2. Veri kuralları
* Havuz: WT referanslı, üç model (SaProt, ESM-2 650M, ESM-1v) skorlu, en az 5 tekli içeren paneller: yoğun altı panel (PafA, SrIRED, PcIRED, BglB, PjxA, GDH), EnzyArena (WT'li kcat ve kcat/Km), EnzyExtractDB C2, MCKcat-DB (WT satırı = aynı UniProt+substrat "wild" medyanı) ve Ssal-KRED (119 tekli satırdan 114 benzersiz varyant; yinelenenin medyanı; etiket FO_WT, NADPH 340 nm eğim oranı). Havuz tablosu: `L3_panel_envanteri.csv`. NucB sıralı sınıf etiketlidir (oran yok), ProteinGym WT referanssızdır; ikisi de havuz dışıdır.
* İyileştirici: varyant/WT oranı >= 1,5 (birincil). Duyarlılık için > 1,0 hesaplanmaz (menü dışı).
* Ölçütler (panel başına): Spearman (n >= 5), AUROC ve ilk-%10 isabeti (n >= 10 ve panelde hem iyileştirici hem iyileştirici-olmayan varsa). İlk-%10 isabeti k = ceil(0,10 n); sınırdaki eşit skorlu grup için kesin beklenti.
* Toplulaştırma: panel -> enzim (ortalama) -> küme (ortalama) -> aile (kümelerin eşit ağırlıklı ortalaması). Çıkarım birimi kümedir.

## 3. Sabit yöntem menüsü (hiçbir hiperparametre ayarlanmaz)
* M0: zs_rank = panel içinde SaProt, ESM-2, ESM-1v LLR sıralarının toplamı.
* F1: aileye (AILEk) özgü ridge. Özellikler (F4 tarzı): üç ham LLR, üç LLR'nin panel içi yüzdeliği, zs yüzdeliği; BLOSUM62, hidrofobiklik/hacim/yük farkı ve mutlak değerleri, Pro/Gly bayrakları, wt ve mt için 6 sınıf bire-bir (alifatik AVLIM, aromatik FWY, polar STNQ, asidik DE, bazik KRH, özel GPC); yapı bağlamı: göreli konum, pLDDT (yoksa 70 doldurulur ve "eksik" bayrağı eklenir). Hedef: paneldeki oranın panel içi yüzdeliği. Eğitim satırı ağırlığı 1/sqrt(panel n). Ridge alfa = 30 (sabit), eğitim ortalaması/SD'siyle standartlaştırma. Yalnızca aile panelleri ile eğitilir, test kümesi çıkarılır.
* F2: F1 ile aynı özellik, hedef ve ağırlık; fakat TÜM havuz (860 panel) ile eğitilir, test kümesi (LOEO'da test enzimi) çıkarılır. Başarısız genel katmanın yeniden üretimidir.
* F3: M0 + aileye özgü ikame matrisi. Matris: eğitim ailesi panellerinden (test kümesi hariç), (wt sınıfı, mt sınıfı) hücresinde iyileştirici log-oranı, ln(((g_hücre+1)/(n_hücre-g_hücre+1)) / ((G+1)/(N-G+1))) (Laplace +1). Puan = panel içi yüzdelik(zs) + 0,25 x panel içi yüzdelik(matris değeri); ağırlık 0,25 sabit.
* Doğrulama düzeni: (a) LOCO, birincil: aile içinde her küme sırayla test; F1 ve F3 eğitimi ve F2 eğitimi o kümenin tüm enzimlerini dışarıda bırakır (sızıntısız). (b) LOEO, ikincil: yalnız test enzimi dışarıda; aynı kümedeki akraba enzimler eğitimde kalır (sızıntılıdır, ayrı etiketlenir).
* Test kümeleri her aile için o ailenin üyelerinin panelleridir (AILE1..AILE4; ailelerin her biri ayrı raporlanır).

## 4. Başarı kuralı (F1 veya F3 için, aile başına)
Birincil son nokta: küme düzeyinde ΔSpearman = Spearman(yöntem) - Spearman(M0), LOCO. Birincil hipotez: AILE3 üzerinde F1 (aile merdiveninde en az 10 bağımsız kümeli en dar aile). Diğer (aile, yöntem) çiftleri ikincildir; ikincil Spearman testleri Holm ile düzeltilir (aile sayısı x 2 yöntem).
* S1 (çıkarıma yeterlilik): aile en az 10 bağımsız küme içermelidir. Daha azsa o aile için sonuç "betimsel, güç yetersiz"dir; hiçbir başarı/ölme kararı verilmez (en küçük işaret-çevirme p-değeri bildirilir).
* S2: ortalama ΔSpearman >= +0,03 VE kümeli bootstrap %95 GA alt sınırı > 0 VE tek yönlü kesin işaret-çevirme (m <= 20; m > 20 için 200 000 Monte Carlo) p < 0,05.
* S3: kümelerin en az %60'ında Δ > 0.
* S4 (aile-özgülük): F1 (veya F3) ile F2 arasındaki küme düzeyi Spearman farkının bootstrap GA alt sınırı > 0; yani dar aile genel havuzdan iyi olmalı. S4 sağlanmazsa "aileye özgü" sözü verilmez.
* Başarı: S1 ve S2 ve S3 sağlanır. "Aile-özgü başarı": başarı ve S4.
* Ölme: S1 sağlanıp ortalama Δ <= 0 ise VEYA bootstrap GA üst sınırı < +0,02 ise (+0,02'lik kazancı dışlayabiliyoruz): F1 ve F3 aile-özgü gözetimli katman olarak "işe yaramıyor" kabul edilir (bu veri bütçesinde).
* İkisi de değilse: "belirsiz".
* AUROC ve ilk-%10 isabeti yardımcı son noktalardır: aynı Δ tabloları bildirilir, karar vermez.

## 5. Güç ve saptanabilir etki (S1'den bağımsız her aile için bildirilir)
* Her ailede bağımsız küme sayısı m ve enzim sayısı, panel ve varyant sayısı yazılır.
* Saptanabilir en küçük etki (80 % güç, tek yönlü alfa = 0,05): MDE = (t_{0,95; m-1} + t_{0,80; m-1}) x SD_Δ / sqrt(m); SD_Δ gözlenen küme-düzeyi Δ'ların SD'sidir (bu bir tahmindir, küçük m'de kendisi gürültülüdür; yazılır).
* "Yeterli güç" için gereken küme sayısı: MDE = 0,03 ve 0,02 için m* = ((z_{0,95} + z_{0,80}) x SD_Δ / hedef)^2 (normal yaklaşım).
* Ön okuma kuralı: +0,03 ΔSpearman'ı saptayamayan aile için "güç yetersiz" açıkça yazılır.

## 6. Birim testleri
* `s02_tests.py`: precision@k (eşitli, kaba kuvvetle), AUROC (Mann-Whitney), işaret-çevirme, ikame matrisi (Laplace), F3 formülü, ridge doğrusal geri üretim, MDE formülü, özellik üretimi. Başarı: hepsi geçer (çıktı `L3_birim_testleri.json`, kayıtlı: hepsi True). Hata varsa sonuç raporlanmaz.

## 7. Dürüstlük sözleşmesi
* Sonuç ne olursa olsun: ailelerde bağımsız küme sayısı küçükse (özellikle AILE1: 3, AILE2: 4) hiçbir ek hesapla "güç" üretilmez; rapor açıkça "güç yetersiz" der.
* Gözlenen bir kazanç kümelerin biri tarafından sürülüyorsa (tek küme dışarıda bırakma) rapor bunu yazar; "bir küme baskınlığı" duyarlılığı (en çok panelli kümeyi çıkarıp tekrar ortalama) birincil karardan sonra bildirilir ve kararı değiştirmez.
* Sonuçlar keşiftir; doğrulama değildir; aday benimseme kararı entegratördedir.

## 8. GOase tek seferlik doğrulama koşulu
GOase etiketleri yalnız bölüm 4'te "başarı" (S1 ve S2 ve S3) koşulunu sağlayan bir (aile, yöntem) için ve yalnız bir kez açılır; yöntem, o ailenin tüm panelleri ile (GOase hariç) eğitilmiş hâliyle uygulanır, sonuç tek enzim olduğu için betimsel olarak yazılır ve hiçbir ayara dönmez. Başarı yoksa GOase etiketleri hiç açılmaz (kilitli dış doğrulama korunur) ve raporda bu yazılır.

## 9. Dondurulan dosyalar ve özetleri (bu dosya yazılırken)
* l3data.py 136aed843f9dc1b0b54ffab29c5d9729de1ee730858b0cdde154438b15153291
* l3lib.py a0ab4f76ec79c86657cbed416ca392704f460168a0d1358f362525846862e488
* s00_score_ssal.py fadcea8bac6bdc0f4320e49364978844224ba1858c749e0bfde14923431f5323
* s01_family.py be1dd63a564036328896b82ac30fb6bcfe6c74bd7a7273cc99249c87594c74ae
* s02_tests.py a874c2f15cb5f947b184538984b716c6bb80f82a88f68fbf574b172278fa7368
* s03_eval.py b86e930972af5e798565d177d627f8439f50036e73dcfa01580d6aa5afc07a8c
* L3_enzim_aile_uyeligi.csv d3a71c3c09ea5fa959ccdd582794fe2cad8cd7766d830070a8bcc62c8b507ce5
* L3_panel_envanteri.csv 8bbb13a7ec78a9b8e9471979192509258e90d09efdb066e3c69f6e638e4cc218
* L3_kume.json 08a830c791d66c4a93058c8e73f541ff0fbc01340d7fe2a3626376e1785166b1
* all_panels.pkl (D:\ISEF2\_scratch\l3) f2cf871f9268e5d7c9f5aa919e26e2c9284852df0be0215172bf980c35507918
