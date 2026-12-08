# KRITERLER_B: GBC hipotez kolu, numpy LOR üyesi (bileşen B) başarı ve ölç kriterleri (hafif ön kayıt)

Yazıldığı tarih: 2026-12-08. Bu dosya, B bileşeninin hiçbir sonucu (LOR değeri, rho, Neff, kapı havuzu büyüklüğü, panel metriği) hesaplanmadan ÖNCE yazıldı. SHA-256 özeti `KRITERLER_B_2026-12-08.sha256` dosyasındadır. Sonuçlar görüldükten sonra bu dosya düzenlenmez; sapma `SAPMA_B.md` dosyasına yazılır. Tüm sonuçlar "keşif" etiketlidir; hiçbiri doğrulama değildir. Ekip içi mühendislik notudur, yarışma raporu metni değildir. Kaynak tasarım: `D:\ISEF2\_scratch\design_panel_result.json` içinde E1 ve GR-2'nin "kapı içi LOR" tanısı.

## 0. Kapsam ve yasaklar
* MCR-C etiketleri (5 iyileştirici, 7 kombinasyon, yaklaşık 8 ölü/nötr varyant) hiçbir hesapta, ayarda, seçimde kullanılmaz. Yalnız ayrı, tek seferlik geriye dönük denetimde (bu bileşenin dışında, EV betiği) kullanılabilir.
* `D:\ISEF2\mcrc_repo` (commit 85a0cd7) değiştirilmez, yalnız okunur. Dış doğrulama koşusunun taze panelleri (GOase, B hattı paneller) açılmaz, etiketleri okunmaz.
* MSA bu bileşende üretilmez. Girdi yalnızca bileşen M'nin `D:\ISEF2\Plan\Plan_v9\msa\` altına koyduğu `.a3m` dosyalarıdır. Dosya yoksa başka bir yol denenmez, MSA uydurulmaz; bu bir Aşama 0 başarısızlığıdır (bkz. bölüm 4).
* Bileşen CPU'dur; GPU kullanılmaz; indirme yoktur.

## 1. Sabit tanımlar
* MSA ayrıştırma: a3m, küçük harfli eklemeler atılır; sorgu (ilk dizi) hizalama sütunlarını belirler. Hizalamada olmayan karakterler ve `-` boşluktur.
* Dizi ağırlıkları: %80 kimlik eşiği, ağırlık = 1 / (sorguya değil, tüm dizilere göre kimliği >= 0,80 olan dizi sayısı); kimlik, iki dizinin ikisinde de boşluk olmayan sütunlar üzerinden hesaplanır. Neff80 = ağırlıkların toplamı. Neff80/L, L = sorgu uzunluğu (MCR-C parçası için 670).
* Sütun frekansları: boşluk olmayan ağırlıklı sayımlardan, 20 amino asit üzerinde normalize. Boşluk kesri > 0,5 olan sütunlarda LOR tanımsız sayılır (kapıda LOR>0 koşulunu sağlamaz, sıralamada en alt).
* Sözde sayım (pseudocount) lambda: SABİT, lam = 0,01 (frekansa doğrudan eklenir). Gerekçe: Neff'ten bağımsız, tek sabit, ayar yok; RSALOR tarzı sütun başına ölçekli sözde sayımın yerine geçen basit seçimdir ve sıfır frekanslı mutant için LOR'u sonlu tutar. Bu değer Aşama 0 ve keşif sonuçları görülmeden belirlendi ve değiştirilmez; yalnızca duyarlılık analizi olarak lam = 0,001 ve 0,05 raporlanır (seçim için kullanılmaz).
* LOR(i,a) = ln((f_a + lam) / (f_wt + lam)); f_wt sütundaki WT amino asidin frekansıdır.
* Kapı G(v): [üç PLM LLR'den (SaProt, ESM-2 650M, ESM-1v) >= 2 tanesi > 0] VE [LOR > 0] VE [d_site > 5 A] VE mevcut tüm filtreler değişmeden. MCR-C'de d_site, zs_rank, bayraklar `D:\ISEF2\mcrc_repo\results\mcrc_run\variants.csv` içinden okunur. Keşif panellerinde yapısal d_site yoksa kapı yalnız ilk iki koşuldan oluşur (SAPMA'ya yazılır).
* Skor: S = 0,5 * pct(zs_rank, G içinde) + 0,5 * pct(LOR, G içinde); pct, G içindeki yüzdelik sıradır (yüksek = iyi).
* zs_rank (panel içi): üç LLR'nin artan ortalama-sıra toplamı; MCR-C'de hazır `skor_zs_rank`/`rank_zs_rank` kullanılır.
* Eşitlik: eşit skorlu sınır grubundan kesin beklenti (rastgele seçim beklentisi), EV harness'iyle aynı.
* Menü (tam 3 varyant, sonradan eklenmez): V-a kapı + dengeli skor S; V-b kapısız dengeli sıra (tüm panelde 0,5 pct(zs_rank) + 0,5 pct(LOR)); V-c kapı, sıralama zs_rank ile.
* Keşif metrikleri: precision@k, k = max(16, ceil(0,02 n)); AUROC_imp (iyileştirici ayrımı); kapı içi AUROC (LOR ile PLM/zs_rank karşılaştırması, tanı sütunu). İyileştirici: panelde varyant/WT oranı >= 1,5 (birincil). Çıkarım birimi enzim kümesi (EV kümeleme kuralı, `Plan_v9\EV\clusters_ev.json`); küme-bootstrap %95 GA. Tohum: `zlib.crc32(b"B-2026-12-08:<etiket>")`.

## 2. Aşama 0 (MCR-C, etiketsiz; yalnız MSA, variants.csv ve skorlar)
Hesaplanacaklar: Neff80/L; Spearman rho(LOR, zs_rank) 12.730 varyant üzerinde; kapı havuzu büyüklüğü. Öldürme kuralları:
* K0a: Neff80/L < 1 ise kol KAPALI (LOR yalnız tanı sütunu, GBC PLM kapısı + zs_rank sırasına iner).
* K0b: |rho(LOR, zs_rank)| > 0,80 ise LOR gereksiz (Gauss aritmetiği: doğrulukta <= %1,5 kazanım), kol KAPALI.
* K0c: rho < 0,25 ise numaralandırma/MSA hatası şüphesi. İzin verilen TEK düzeltmeler: A9WIU3 ile Q6QQP7 arasındaki +1 öteleme ve parça ötelemesi 549. Başka hiçbir düzeltme yapılmaz; düzeltmeden sonra da rho < 0,25 ise kol KAPALI.
* K0d: kapı havuzu < 3k (k = 26 slot için 78) ise kol KAPALI olmaz ama gevşetme kuralı (>= 2 / 4 oy) uygulanır; bu yoksa havuz küçüklüğü raporlanır.
* Sert durma: kullanılabilir MSA veya Aşama 0 yoksa kol = 0 slot, LOR yalnız tanı sütunu.

## 3. Keşif (WT referanslı yerel paneller: PafA, SrIRED, PcIRED, BglB; yalnız MSA'sı olan paneller)
Ham LLR'ler `D:\ISEF2\mcrc_repo\results\benchmark\*.csv` ve `D:\ISEF2\mcrc_scale\v8\scores` içinden. Yerel paneller tasarım için daha önce kullanıldığından sonuçlar yalnız keşiftir. Hesaplanacak: V-a, V-b, V-c ile zs_rank için precision@k ve AUROC_imp, aralarındaki fark, küme-bootstrap GA. Bağımsız küme sayısı (PcIRED ve SrIRED aynı kümedeyse tek) bildirilir; <= 4 küme ile GA betimseldir, güç notu: yaklaşık 15 enzimle SE 0,02-0,03, 2-4 küme ile 0,10'dan küçük etki ayırt edilemez.
* Varyant seçimi: havuzlanmış (enzim-ortalama) precision@k farkı en yüksek olan menü varyantı; fark noktası < +0,01 ise HİÇBİRİ seçilmez (kol sıfır).
* Başarı (keşif, hipotez kolunu 4 slot tutmak için): seçilen varyantın fark noktası >= +0,01 VE kümeli bootstrap alt sınırı >= -0,02.
* Öldürme: fark noktası < +0,01 veya alt sınır < -0,02 ise kol = 0 slot, LOR yalnız tanı sütunu, zs_rank + güvenlik filtresi korunur.
* Aradaki durum: sonuçsuz; kol hipotez kolu olarak en çok 4/26 slot (ilk 8'de en çok 2), asla ana liste değil.
* Tanı: kapı içi AUROC(LOR) - AUROC(PLM) >= 0,03 ise "LOR kapı içinde ek bilgi taşıyor" yalnızca betimsel not olarak yazılır.

## 4. Girdi eksikliği kuralı (bu çalıştırma için önceden yazıldı)
`msa\A9WIU3_550-1219.a3m` bulunmazsa: Aşama 0 hesaplanamaz, kol KAPALI, durum = başarısız (girdi yok), bir hata notu yazılır, keşif çalıştırılmaz. Keşif panelleri için MSA'lar yoksa (yalnız o paneller için) o paneller keşiften çıkar; hiçbir panelde MSA yoksa keşif yapılmaz.

## 5. Aday üretimi
Aşama 0 geçer VE keşif "kapalı" değilse: MCR-C için en çok 4 aday (26 slotun en çok 4'ü), bayrak, konum ve skorlarıyla CSV. Başka durumda aday listesi yoktur.
