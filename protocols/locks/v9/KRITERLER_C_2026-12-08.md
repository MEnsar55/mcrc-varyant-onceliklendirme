# KRITERLER_C: assaya bağlı kararlılık politikası ve ThermoMPNN duman testi (hafif ön kayıt)

Yazıldığı tarih: 2026-12-08. Bu dosya, C bileşeninin hiçbir duman testi sonucu (ddG tahmini, kontrol kümesi medyanı, işaret, bellek, süre) hesaplanmadan ÖNCE yazıldı; SHA-256 özeti `KRITERLER_C_2026-12-08.sha256` dosyasındadır. Sonuçlar görüldükten sonra bu dosya düzenlenmez; sapma `SAPMA_C.md` dosyasına yazılır. Sonuçlar "keşif/ön inceleme" etiketlidir; hiçbiri doğrulama değildir. Bu dosya ekip içi mühendislik notudur, yarışma raporu metni değildir.

Bu dosya yazılmadan önce yapılan işler (sonuç değildir): ThermoMPNN deposunun (MIT lisanslı, Kuhlman-Lab, tek commit, derinlik 1) indirilmesi ve kodunun okunması; 8J2B yapı dosyasında zincir ve numara aralığının listelenmesi (zincir A, 562-1219, 653 çözülmüş kalıntı, NAP ve MLA ligandları). Hiçbir ddG değeri görülmedi.

## 0. Kapsam ve yasaklar
* Politika bir performans iddiası taşımaz. Kararlılık terimi ne skora ne sıra toplamına girer (EnzyArena ve literatür taramasının bulgusu: ddG terimini sıra toplamına ekleme). Yalnız veto, bir koşulda blok içi eşitlik bozma ve bir koşulda en çok 4 yuva.
* ThermoMPNN YALNIZ MCR-C yapısında (PDB 8J2B, zincir A) çalıştırılır. Başka protein, başka panel, taze/dış doğrulama paneli, GOase ve B hattı panelleri bu bileşende açılmaz ve kullanılmaz.
* MCR-C etiketleri (5 iyileştirici, 7 kombinasyon, ~8 ölü/nötr) hiçbir eşiği, işareti, kontrol kümesini, ağırlığı seçmek veya ayarlamak için kullanılmaz. Duman testi kontrol kümeleri yalnız yapıdan (gömülü/yüzey) ve ikame türünden tanımlanır. Bilinen iyileştirici ve ölü varyantların ddG değerleri bu bileşende hiçbir çıktıda tek tek bakılmaz ve raporlanmaz; tüm-matris dosyası bütün konumları içerir ama hiçbir toplam dışında okunmaz.
* `D:\ISEF2\mcrc_repo` (commit 85a0cd7) değiştirilmez; yalnız okunur (`variants.csv`: konum, wt, mt, rank_zs_rank).
* Liu 2016 düzeltmesi (DUZELTME_LIU2016_2026-12-08.md): iyileştiriciler β-alanin oksotrofisi genetik seçilimi ile 37 C'de bulundu, 3HP titresi ve 57 C ile değil; Fig. 3 ölçüm sıcaklığı belirtilmemiş; mutant optimum sıcaklıkları WT'den yüksek (57 karşı 62-72 C). Liu 2016 için "kararlılık-karışıklığı" iddiası doğrulanmamıştır; bu politika o iddiaya dayanmaz. Politikanın dayanağı yalnız şudur: kararlılık teriminin işareti tahlil koşuluna bağlıdır ve bu koşul henüz bilinmiyor.
* GPU yalnız `D:\ISEF2\_scratch\gpu_valid.lock` kilidi altında kullanılır; boş sanal bellek >= 9 GB koşulu aranır; "os error 1455", CUDA OOM (boş bellek varken) veya çıkış kodu 3221225477 durumunda en çok 4 kez bekleyip yeniden denenir; başka süreç öldürülmez.

## 1. Politika tanımları (eşikler şimdi sabitlenir, ayarlanmaz, yuvarlak sayılardır)
ddG~ = ThermoMPNN tahmini, kcal/mol, işaret kuralı: pozitif = kararsızlaştırıcı. İşaret, duman testinde (bölüm 3) kontrollerle sınanır; sınanmadan veto "danışmandır".

### 1.1 DURUM L (25-37 C özgül aktivite) ve DURUM V (hücre içi titre, 30-37 C)
* Kararlılık ağırlığı = 0. Kararlılık ödülü yok.
* ddG~ > +3,0 olan varyant vetolanır (Tokuriki 2008 dayanağı: > 3 kcal/mol kararsızlaştırıcılar tüm mutasyonların %15'i, yeni-işlev mutasyonlarının %8'i; ikincil kaynak, tarama dosyasından).
* Mühürlü paketteki 8 kararlılık yuvası aktivite kolu değildir: bu yuvalar A tasarımına (seçici kol) devredilir; bu yeniden boyutlandırma ekip ve mentor onayı ve yeni özet gerektirir, burada yalnız politika yazılır.
* DURUM V için ek koşul: laboratuvardan çözünür fraksiyon bildirimi istenir (titre ifade, çözünürlük ve kcat'ı karıştırır).

### 1.2 DURUM H (>= 50 C tahlil sıcaklığı, veya 50-57 C'de 10 dakika ısıtma sonrası artık aktivite, veya Tm'e bağlı okuma)
* zs_rank sırasında ardışık 10'luk bloklar (1-10, 11-20, ...) sabit kalır; blok üyeliği ddG~'ye bağlı değildir. Blok içinde ddG~ artan sırayla dizilir (daha kararlı tahmin önce). ddG~ olmayan varyant (NA) ddG~ = 0 sayılır.
* ddG~ > +1,5 olan varyant vetolanır (DURUM L/V'den daha sıkı).
* En çok 4 kararlılık yuvası, yalnız zs_rank üst %20 bandından (12.730 varyantın ilk %20'si; rank_zs_rank en iyi = 1), vetolanmamış, seçici kolda zaten seçilmemiş varyantlar arasından ddG~'si en düşük olanlar; konum kuralı A tasarımının seçtiği kuraldır. Üst %20 dışından kararlılık yuvası seçilmez.

### 1.3 Karar eşleme ve belirsizlik kuralları
* Politikayı belirleyen, laboratuvarın iyileştirici eşiğini (>= 1,5 kat WT) tanımlayan BİRİNCİL okumadır; ikincil okumalar (örneğin yalnız ek termal okuma) politika durumunu değiştirmez.
* 38-49 C arası veya sıcaklığı belirtilmemiş ya da çözünür/saflaştırılmış/hücre içi ayrımı yapılmamış yanıt = "çözülmemiş": varsayılan politika (bölüm 1.4) uygulanır ve soru yeniden sorulur.
* Laboratuvar yanıt vermediyse varsayılan politika 20 Aralık 2026'da (dondurma hedefi) uygulanır; geç yanıt 28 Aralık'a kadar kabul edilir ve yalnız ekip kararıyla uygulanır.

### 1.4 Varsayılan (yanıt yok)
* Kararlılık ağırlığı = 0. Blok içi eşitlik bozma yok. Kararlılık yuvası yok (8 yuva A tasarımına gider).
* ddG~ vetosu: duman testi GEÇTİYSE DURUM L/V eşiğiyle (+3,0) etkin; GEÇMEDİYSE danışman (varyant listede kalır, `ddg_flag` sütununa yazılır, seçimi etkilemez).
* Duman testi başarısızsa ve kararlılık kolu DURUM H nedeniyle yine de isteniyorsa kol zs_rank üst %20 bandının A kolu kuralıyla sıralanmış hali olur; ddG~ kullanılmaz.

### 1.5 Laboratuvar sonrası işaret sınaması
Bu bileşende uygulanmaz (D bileşeninin protokolüne aittir). Ön yazılı kural özeti: ölçülmüş varyantlarda ddG~ ile log(aktivite/WT) arasında Kendall tau ve %90 bootstrap GA; GA tümüyle > 0 ise 2. turda en çok %25 yuva "esnek" tip varyanta, tümüyle < 0 ise DURUM H eşitlik bozma; aksi halde politika değişmez. Yaklaşık 26 ölçülmüş varyantla yalnız |tau| >= 0,35 saptanabilir (çıkarım); "karar yok" en olası ve varsayılan sonuçtur. 5 bilinen iyileştirici işareti veya eşiği seçmek için ASLA kullanılmaz.

## 2. ThermoMPNN duman testi: düzen
* Kod: Kuhlman-Lab/ThermoMPNN (MIT lisansı; ProteinMPNN ağırlıkları dahil depoda), ağırlık `models/thermoMPNN_default.pt`; commit kaydedilir. İndirme toplamı bu bileşende < 500 MB. İndirilen betik kodu `D:\ISEF2\mcrc_v9\thermompnn\ext` içinde, kendi yazdığımız betikler `D:\ISEF2\mcrc_v9\thermompnn\` içinde tutulur; betikler dış klasörün içinden çalıştırılmaz.
* Girdi: 8J2B.cif zincir A, çözülmüş 653 kalıntı (562-1219), PDB biçimine dönüştürülür (yalnız protein atomları; ligand ve su dışarıda). A9WIU3 numaralandırması = PDB auth numarası (sapma 0; ekip doğruladı). Eşleme raporu: yapıdaki her kalıntının harfi `variants.csv` içindeki wt harfi ile konum konum karşılaştırılır; uyum oranı ve uyuşmayan konumlar listelenir. 550-561 ve yapıda eksik konumlar için ddG~ yoktur (NA, vetolanmaz).
* Çıktı: yapıdaki her konum için 19 ikame (site-saturasyon), `ddG_pred` (kcal/mol, model çıktısı olduğu gibi), eksiksiz tablo `D:\ISEF2\Plan\Plan_v9\C\thermompnn_8J2B_ssm.csv`.
* Yürütme: tek çalıştırma; ağırlıklar ve girdi sabit; rastgelelik kullanılmaz (çıkarım). Süre ve bellek ölçülür: duvar saati (yükleme dahil), süreç tepe çalışma kümesi (host RAM), torch tepe GPU belleği. Bellek ölçümü birincil çalıştırmada yapılır; yeniden denemeler ayrıca yazılır.

## 3. Duman testi: geçti/kaldı kuralı (hepsi birlikte sağlanmalı)
Kontrol kümeleri yalnız yapıdan ve ikameden tanımlanır. RSA: Bio.PDB ShrakeRupley (yarıçap 1,4 Å, 960 nokta), yalnız zincir A protein atomları, kalıntı SASA'sı / `Bio.Data.PDBData.residue_max_acc['Wilke']`; ek bilgi olarak `variants.csv` rsa sütunu ile Spearman bildirilir (bu bir sınama değildir).
* K1 (gömülü hidrofobik -> yüklü): RSA < 0,10, wt in {A,V,I,L,M,F,W}, mt in {D,E,K,R}.
* K2 (gömülü -> Pro): RSA < 0,10, wt <> {P}, mt = P.
* K3 (gömülü -> Gly): RSA < 0,10, wt <> {G}, mt = G.
* K4 (yüzey negatif kontrol): RSA >= 0,50, wt <> {G,P}, mt in {D,E,K,R,N,Q,S,T}.
Başarı ölçütleri:
* (a) Çalışma: kurulum ve çıkarım hatasız biter; tablo sonlu değerlerle yapıda çözülmüş kalıntıların 19 ikame matrisinin >= %95'ini kapsar.
* (b) Numara eşlemesi: yapı harfi ile A9WIU3 wt harfi uyumu >= %99 (sapma 0'da).
* (c) İşaret: K1 ve K2 medyan ddG~ >= +1,0 kcal/mol; K1 ve K2'de ddG~ > 0 olan varyant oranı >= %85; K3 medyanı > 0. Her kontrol kümesinde n >= 20 beklenir; n < 20 ise o küme "değerlendirilemez" yazılır ve ölçüt yalnız kalan kümelerle uygulanır (K1 değerlendirilemezse test GEÇMEZ).
* (d) Ayrım: medyan(K1) - medyan(K4) >= 1,0 kcal/mol ve Mann-Whitney tek yönlü p < 0,001 (K1 > K4).
* (e) Kaynak: tepe host RAM < 8 GB, tepe GPU belleği < 8 GB, toplam duvar süresi < 15 dakika (dakika mertebesi).
* (f) Belgelenmiş işaret kuralı: kodun eğitim hedefi işaret kuralı (MegaScale hedefi = -ddG_ML; Tsuboyama'da ddG_ML pozitif = kararlılaştırıcı olduğu okumasıyla çıkarım) "pozitif = kararsızlaştırıcı"dır. Gözlenen işaret bununla çelişirse (K1 medyanı < 0) sonuç "İŞARET TERS" olur, test GEÇMEZ; işaret sessizce çevrilmez (çevirme ayrı bir sapma ve ayrı bir sınama gerektirir).
Sonuç etiketleri: GEÇTİ (a-f hepsi); KALDI-ÇALIŞTI (çalıştı ama c, d, e veya f başarısız: veto danışman); KALDI-ÇALIŞMADI (kurulum veya çıkarım tamamlanamadı: neden yazılır, veto danışman). Kurulum için sınırlı çaba: Windows uyarlama denemelerinde en çok 5 farklı düzeltme denemesi, sonra durulur ve KALDI-ÇALIŞMADI yazılır.

## 4. Betimsel çıktılar (geçti/kaldı değil; sonuca göre eşik değiştirilmez)
* ddG~ dağılımı (medyan, %5/%95, kapsama); `variants.csv` içindeki 12.730 varyantın ddG~ > +3,0 ve ddG~ > +1,5 olanlarının sayısı ve oranı; zs_rank ilk-26, ilk-100 ve üst %20 bandı içinde bu oranlar; ddG~ ile rank_zs_rank arasında Spearman (etiketsiz).
* Kullanılabilirlik koruması (yuvarlak sayı, ayarlanmaz): +3,0 vetosu 12.730 varyantın > %40'ını eliyorsa veya +1,5 vetosu > %60'ını eliyorsa ölçek uyuşmazlığı kabul edilir; o veto danışman kalır ve eşik YENİDEN AYARLANMAZ.
* Mutant başına enerji ölçeği (ThermoMPNN'in Arg/Trp ve yüzey Cys yanlılığı bilinir); bu bileşen ThermoMPNN'in MCR-C'de doğrulandığını iddia etmez. Geçen bir duman testi yalnız "işaret ve yapı eşlemesi makul, çalışıyor" demektir.

## 5. Raporlama sözleşmesi
* C_RAPOR.md: politika karar tablosu (düzyazı), duman testi sonucu (geçti/kaldı, süre, bellek, eşleme), anket. Yarışma raporu metni yazılmaz.
* Sonuç ne olursa olsun varsayılan politika bölüm 1.4'tür. Her bozulma (kurulum, işaret, bellek) varsayılana dönüştür; mevcut sisteme (zs_rank + güvenlik filtresi) geri dönüş maliyetsizdir.
* Dürüstlük: "ThermoMPNN MCR-C aktivitesini öngörür" gibi bir iddia yoktur; ddG~ yalnız veto aracıdır.
