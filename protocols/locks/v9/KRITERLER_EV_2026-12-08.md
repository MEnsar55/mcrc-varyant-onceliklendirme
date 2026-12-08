# KRITERLER_EV: kanıt donanımı (EV) başarı ve ölç kriterleri (hafif ön kayıt)

Yazıldığı tarih: 2026-12-08. Bu dosya, EV bileşeninin hiçbir değerlendirme sonucu (skor-etiket ilişkisi, zenginleşme, AUROC, kalibrasyon, güç simülasyonu, yeniden örnekleme SD'si) hesaplanmadan ÖNCE yazıldı; SHA-256 özeti `KRITERLER_EV_2026-12-08.sha256` dosyasındadır. Sonuçlar görüldükten sonra bu dosya düzenlenmez; sapma `SAPMA_EV.md` dosyasına yazılır. Tüm sonuçlar "keşif" etiketlidir; hiçbiri doğrulama değildir. Ekip içi mühendislik notudur, yarışma raporu metni değildir.

## 0. Kapsam ve yasaklar
* EV araçtır: kayıt defteri, harness, senaryo tahmincisi, güç tablosu, tek seferlik MCR-C geriye dönük denetim betiği. Hiçbir aday kural bu bileşende "benimsenmez"; kural benimseme kapısı entegratördedir.
* MCR-C etiketleri (5 iyileştirici, 7 kombinasyon, ~8 ölü/nötr) hiçbir hesapta, p0 önselinde, ayarda, seçimde kullanılmaz. `retro_audit.py` yalnız yazılır ve sınanır (yapay veriyle); gerçek veriyle çalıştırılmaz.
* Dış doğrulama koşusunun taze panelleri (GOase ve B hattı paneller: DeltaCata-DB, VenusMutHub, yerel kinetik katalog) bu bileşende AÇILMAZ; etiketleri okunmaz; hiçbir şeyi ayarlamak için kullanılmaz. Kayıt defterine yalnızca rol olarak yazılır.
* `D:\ISEF2\mcrc_repo` (commit 85a0cd7) değiştirilmez. Yalnız okunur (hazır skor tabloları, `variants.csv` içindeki zs_rank, konum çokluğu için).
* Bileşen CPU'dur; GPU kullanılmaz; indirme yoktur.

## 1. Sabit tanımlar (tüm bölümler için)
* İyileştirici: aynı panelde varyant/WT oranı >= 1,5 (birincil). Duyarlılık: > 1,0 ve >= 2,0. EnzyArena ve EnzyExtractDB paneli için WT değeri kaynaktaki WT satırıdır; WT referansı olmayan panel (ProteinGym) iyileştirici endpoint'ine girmez, yalnız betimsel vekil etikettir (üst %5) ve "iyileştirici" diye adlandırılmaz.
* zs_rank (panel içi): üç LLR'nin (SaProt, ESM-2 650M, ESM-1v) panel içi artan ortalama-sıra toplamı; yüksek = iyi. Hazır `zs_rank` sütunu varsa yeniden hesapla ve uyumu kontrol et (Spearman >= 0,999 beklenir, değilse bildir).
* Eşitlik: seçimde eşit skorlu sınır grubundan rastgele seçim beklentisi (kesin beklenti, çekiliş değil). S_k, H_k, precision@k bu beklenti üzerinden hesaplanır.
* Üst-k kesirleri: f in {0,4 %, 1 %, 5 %}, k_f = max(2, ceil(f n)); EF(f) yalnız n >= 2/f olan panellerde bildirilir (aksi halde k_f eşitlik/tabana takılır).
* Çıkarım birimi enzim kümesidir. Küme kuralı v2.2: yerel Smith-Waterman (BLOSUM62, -11/-1), kimlik >= 0,30 ve kapsama >= 0,50 ve çift başına E <= 1e-5, single linkage (`D:\ISEF2\mcrc_repo\vendor\scale\cluster.py`, `max_e=1e-5`). Kodda üçü birlikte (VE) uygulanır; görev metnindeki "veya" yorumu buna göre okunur (SAPMA_EV'ye yazılır).
* Rastgele tohum: sabit, `zlib.crc32(b"EV-2026-12-08:<etiket>")`.
* S_k çıkarımda kullanılmaz: rastgele S_k > 0,7 olan (panel, k) hücrelerinde yalnız bildirilir.

## 2. Birim testler (T)
* precision@k, EF, AUROC_imp, hipergeometrik p/z, S_k (eşitlikli ve eşitliksiz), eşleşik sayımlar, kesin işaret-çevirme, kümeli bootstrap, yeniden örnekleme: küçük yapay durumlarda (i) scipy.stats.hypergeom ve scipy.stats.mannwhitneyu/binomtest ile, (ii) kaba kuvvet döngüsü ve eşitlik bozmalarının tam sayımı ile karşılaştırılır.
* Başarı: tüm testler geçer (mutlak fark <= 1e-9). Kill: herhangi biri geçmezse harness kırık sayılır, hata giderilene dek hiçbir panel sonucu raporlanmaz.

## 3. Kayıt defteri (R)
* `panels.yaml`: panel başına rol (DISCOVERY / FRESH / EXCLUDED), uç nokta, n, iyileştirici sayısı g, p0 = g/n, küme kimliği, etiket açılış kaydı. Küme sayıları küme kuralıyla hesaplanır (EnzyArena panel değil küme sayılır).
* PcIRED ile SrIRED: aynı kümede çıkarsa tek bağımsız birim sayılır (ve FLIP2 IRED zaten SrIRED ile aynı sistem, bir kez sayılır); çıkmazsa ayrı. Bu sonuç bir eşik değil, sayım kuralıdır.
* Yakın küme kuralı: taze panel keşif paneliyle aynı kümedeyse keşfe taşınır (taze paneller bu bileşende açılmadığı için yalnız dizi biliniyorsa denetlenir; bilinmiyorsa "denetlenmedi" yazılır).
* Küresel yanma günlüğü (`burn_log.csv`): etiketleri herkes tarafından açılmış her panel için panel, kim, ne zaman, ne için, kaynak. Bu bileşenin kendi açılışları dahil edilir.
* Özet kapı (D1'den): bağımsız Tier A küme sayısı (>= 10 iyileştirici, n >= 400) ve Tier B küçük panel sayısı bildirilir. Taze doğrulamada Tier A < 5 VE Tier B < 150 ise her onay karşılaştırması betimsel sayılır (entegratör kuralı olarak yazılır).

## 4. Harness uygulaması (H) ve yeniden örnekleme SD ölçümü
* Yoğun paneller: WT referanslı, n >= 400 tekli ve >= 1 iyileştirici (PafA, SrIRED, PcIRED, BglB beklenir; sayı küme kuralıyla belirlenir).
* Kurallar: R0 = kısıtsız zs_rank açgözlü, R1 = konum başına en çok 1 (zs_rank sırasıyla, k = 8, 16, 26; menüde R1 yalnız k >= 16 için tanımlıdır, k = 8 bilgi amaçlı), RAND = tekdüze rastgele (analitik hipergeometrik). Plug-in arayüzü (R2, V-a/b/c, bayraklar) kodda vardır, burada çalıştırılmaz.
* Tam havuz tahmincisi: enzim başına ikili S (eşitlik beklentisiyle). Yeniden örneklenmiş: enzim başına R = 200 alt havuz, konumların %50'si (konumlar yerine koymadan), her alt havuzda kural uygulanır; enzim değeri R alt havuzun ortalaması. Alt havuz boyutu 4k'dan küçükse (k = 26 için < 104 varyant) hücre uygun değil sayılır ve bildirilir.
* Birincil ölçü: eşleşik fark d_e = S(R1) - S(R0); enzim-kümeler arası SD'si (k = 8, 16, 26 için ayrı); başlık = üç k'nın ortalama göreli azalması 1 - SD_yeniden/SD_tam. İkincil: iki tahmincinin kurallar (R0, R1, RAND) için aynı sıralamayı verdiği enzim-k hücrelerinin oranı (tam havuzda eşitlik, uyumsuzluk sayılmaz).
* Başarı: SD azalması >= %40 VE sıralama uyumu >= %80. Kill: azalma < %25 ise yalnız tam havuz sayıları raporlanır ve "güç yetersiz" yazılır. %25-%40 arası: "kısmi", iki tahminci de raporlanır. SD_tam = 0 ise "değerlendirilemez".
* Bu ölçüm keşif panelleri üzerindedir (taze panelde değil) ve bağımsız yoğun enzim sayısı <= 4 ise SD tahmini kendisi güvensizdir; bu not sonuca eklenir. Tasarım notundaki ">= %40 taze panelde" koşulu entegratörde kalır.
* Ortalama etkiler (betimsel): enzim-küme bootstrap (5000) ile dS_k ve dH/k (R1 - R0) ve %95 GA; kesin işaret-çevirme yalnız m >= 5 küme varsa raporlanır (en küçük p = 2^-(m-1) tek yönlü, 2^-m). Benimseme iddiası yoktur.
* Zenginleşme meta-analizi (çeviri katmanı, betimsel): her küme için ve uygun f için log EF (süreklilik +0,5), rastgele etkili (DerSimonian-Laird; Hartung-Knapp bildirilir); yeni enzim için P(EF < 1) tahmini. Platform ifade kuralı: P(EF < 1) > 0,20 ise çıktı "yeni bir enzimde rastgeleye göre gösterilmiş üstünlük yok" der.

## 5. Senaryo tahmincisi (E3)
* Izgara (her koşulda üretilir, kalibrasyondan bağımsız): p0 in {0,5; 1; 2; 5; 10 %}, EF in {1; 1,5; 2; 3}, k in {8; 16; 26}; bağımsızlık: 1-(1-min(1, EF p0))^k. Konum korelasyonlu sürüm: aynı konumdaki n_j seçim için beta-iki terimli, grup içi korelasyon rho in {0,08; 0,2} (a = q(1-rho)/rho, b = (1-q)(1-rho)/rho, P(hiç yok) = Beta(a, b+n_j)/Beta(a, b), q = min(1, EF p0), konumlar bağımsız). Konum çokluğu iki yapıda: (i) hepsi ayrı konum, (ii) MCR-C hazır zs_rank ilk-k listesinin gerçek konum çokluğu (etiketsiz).
* Kontrol: tasarım dosyasındaki bağımsızlık değerleri (k = 26: p0 %1 için 0,23/0,33/0,41/0,55; %2 için 0,41/0,55/0,65/0,80; %5 için 0,74/0,87/0,94/0,99) yeniden üretilmelidir (iki ondalık); üretilemezse hata bildirilir.
* Kalibrasyon (enzim-kümesi dışarıda bırakma, LOEO): panel kümesi = WT referanslı, skorlu, n >= 10 olan EnzyArena (kcat, kcat/Km), EnzyExtractDB (C2) ve yoğun paneller. Her tutulan küme için, yalnız diğer kümelerden: (a) p0 önseli = panellerin küme-ağırlıklı (her kümeye eşit, küme içi panellere eşit pay) deneysel p0 dağılımı, sıfır iyileştirici paneller dahil; (b) yüzdelik-diliminden-isabet tablosu: üst kesir kutuları [0, 0,05), [0,05, 0,10), [0,10, 0,20), [0,20, 0,40), [0,40, 1] için EF_b = Sum(isabet) / Sum(n_b p0_panel) (küme-ağırlıklı, izotonik uyum YOK). Tutulan panelde k = ceil(0,2 n), alt sınır 2, üst sınır 26; seçilen i. varyantın yüzdeliği u_i = (i - 0,5)/n; q_i(p0) = min(1, EF_b(u_i) p0); H = üst-k içindeki iyileştirici sayısı, tahmin dağılımı = p0 önseli üzerinden Poisson-iki terimli karışım (bağımsızlık).
* Ölçütler: (1) %80 tahmin aralığı kapsama: kesikli H için rastgeleleştirilmiş PIT'in beklentisi (kapsama_i = [F(H-1), F(H)] aralığının [0,1; 0,9] ile kesişim uzunluğu / pmf(H)); kümelere göre ortalama, kümeler arası ortalama, küme bootstrap %95 GA. Tamsayı-aralık kapsama ikincil olarak bildirilir. (2) Brier(P(H >= 1)) ve naif taban P_naif = 1-(1-min(1, E_ort p0_ort))^k (E_ort = eğitim kümelerinde üst-%20 EF'si, p0_ort = küme-ağırlıklı ortalama p0); ayrıca iklimsel taban (eğitim isabet oranı) betimsel.
* Geçiş: >= 15 bağımsız küme (tutulan kümede >= 1 iyileştirici olan) VE %80 aralık kapsaması %65-%92 VE Brier(model) < Brier(naif) (nokta tahmin). %55-%65 ve < %55 başarısızdır. Geçmezse: yalnız ızgara; MCR-C için sayısal tahmin ÜRETİLMEZ. Geçerse: sayısal MCR-C tahmini ancak (i) p0 önseli yalnız WT referanslı panellerden (5 bilinen MCR-C iyileştirici önsele ASLA girmez), (ii) etiketsiz "EXTRAPOLE" damgası ile (kalibrasyon aralığı üst %0,2 değil üst %20 ölçeğidir), (iii) aralıkla birlikte yazılır; söz değildir. Yoğun panellerde (n >= 400) ek duyarlılık: k = 26 hücrelerinin sonucu ayrıca bildirilir (küme sayısı yetersizse betimsel).

## 6. Güç tablosu
* Bağımsız küme sayıları ölçülür (yoğun WT referanslı enzim kümeleri; EnzyArena WT referanslı kümeler; EnzyExtractDB; hepsi birleşik, kümeler arası birleştirme küme kuralıyla).
* ΔAUROC ve Δprecision@k için %80 güçle saptanabilir etki: tek yönlü, alfa = 0,05, küme düzeyinde paired fark; gürültü SD'si gerçek panellerden: zs_rank ile ona 0,9 ve 0,95 korelasyonlu bozulmuş bir aday arasındaki farkın panel içi konum-bootstrap SD'si (aday gerçek etki taşımaz, yalnız örnekleme gürültüsünü ölçer; korelasyon değerleri tasarım notlarından alınan varsayımdır = çıkarım); kümeler arası gerçek etki SD'si tau in {0; 0,02; 0,04}; test = küme ortalaması üzerinde tek örneklem t (merkezsiz t gücü) ve m <= 4 için kesin işaret-çevirme (güç 0). m in {3, 4, 5, 6, 8, 12, 20, 40} ve ölçülen gerçek m.
* Sonuç ölçütü yok; tablo gerçek küme sayısı için "saptanabilir en küçük etki"yi verir. Önceden yazılı okuma kuralı: tablo +0,02 AUROC'u (gerçekçi kazanç ölçeği) saptayamıyorsa bu açıkça "güç yetersiz" yazılır.

## 7. Geriye dönük denetim betiği (D3) `retro_audit.py`
* Yazılır, çalıştırılmaz. Girdi: aday sistemin dondurulmuş sıralama dosyası ve onun beyan edilen SHA-256'sı; çalışma öncesi özet doğrulanır, uyuşmazlıkta durur; bir kilit dosyası ikinci çalıştırmayı engeller; `--selftest` yalnız yapay veriyle çalışır ve gerçek etiket dosyasını açmaz.
* İçerik (çalıştırıldığında): 5 iyileştirici ve 7 ölü tekli (R734A, R734Q, R773A, R773Q, Y731A, E779W, G579R) için dondurulmuş liste ve zs_rank altında yüzdelik; konum-küme permütasyonu (etkin n = 3 konum; tekdüze nulla p ~ 4e-5 DEĞİL); BLOSUM62 ile eşleşik karşılaştırma; k = 26 / %1 / %5 geri çağırma; Y737G, K741G, G554R, G5R/G16R dışarıda (tek ölçülen çift mutant, nötr n = 1, MCR-N numaralaması). Birleşim kurucuları yalnız "hipotez kolu".
* Sabit ifade (sonuç ne olursa olsun, kodda sabit): bu denetim hiçbir kuralı seçmez; yalnız "uyumlu" (asla "doğruluyor") etiketi mümkündür; 5 iyileştirici 3 konumda, tek makale ve tek tahlilde, "screen kazananı" olduğundan etkin n = 3; Liu 2016 iyileştiricileri beta-alanin oksotrofisi genetik seçimi ile bulunmuştur (3HP titresiyle 57 C'de değil, bkz. DUZELTME_LIU2016); kararlılık-karışıklığı iddiası doğrulanmamıştır.
* Sınama ölçütü (yapay veri): betik yapay veride çalışır, ikinci çalıştırmayı reddeder, özet uyuşmazlığında reddeder, 5 iyileştirici/7 ölü ayrımını doğru kurar; hepsi sağlanmazsa betik "kırık" sayılır.

## 8. Dürüstlük sözleşmesi
* Beklenen en olası sonuç: tasarım notunun kaydettiği gibi, hiçbir aday mevcut zs_rank + güvenlik süzgecinden istatistiksel olarak ayırt edilemez; güç tablosu +0,01-0,03 ölçeğini saptayamaz. Bu sonuç çıkarsa aynen yazılır; hiçbir eşik, kapı veya panel kümesi sonuç görüldükten sonra değiştirilmez.
* Hesaplanmayan ya da hesaplanamayan her şey "hesaplanmadı" diye yazılır; sayısal her değer bir dosya ya da çalıştırılmış hesaptan gelir.
