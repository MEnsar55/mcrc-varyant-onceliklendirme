# B_RAPOR: numpy LOR hipotez kolu (bileşen B), ikinci çalıştırma. Durum: Aşama 0 tamamlandı, KOL KAPALI (K0b), 0 slot

Tarih: 2026-12-08. Ekip içi mühendislik notudur, yarışma raporu metni değildir. Tüm sonuçlar keşif etiketlidir; hiçbiri doğrulama değildir. İlk (başarısız) rapor `B_RAPOR_ilk_basarisiz.md` olarak saklandı.

## 1. Özet
* MSA'lar üretildi (MCR-C, PafA, SrIRED, BglB); numpy LOR kodu yazıldı ve 6 birim testi geçti.
* Aşama 0 (MCR-C, etiketsiz): Neff80/L = 11,35 (K0a tetiklenmedi); rho(LOR, zs_rank) = 0,807 (tanımlı 3.496 varyant üzerinde); |rho| > 0,80 olduğundan K0b tetiklendi. Ön kayıt kuralı gereği kol KAPALI: hipotez kolu 0 slot, LOR yalnız tanı sütunu, sistem zs_rank + güvenlik filtresiyle aynen kalır.
* K0b eşiğine fark küçüktür (0,807 karşı 0,80); karar ön kayıtlı birincil tanıma göre verildi. Duyarlılık analizlerinde (yalnız rapor, karar için kullanılmadı) lam = 0,05 ile rho 0,756 çıkıyor. Bunu açıkça not ediyorum; kural değiştirilmedi.
* Ön kayıtlı keşif (V-a, V-b, V-c, başarı/öldürme kuralı) ÇALIŞTIRILMADI, çünkü Aşama 0 kolu kapattı. Aday dosyası (`arm_candidates_MCRC.csv`) yazılmadı.
* Ek betimsel tanı (kural dışı, bölüm 5): panellerde MSA üyesini eklemek etiketlerle korelasyonu anlamlı biçimde artırmıyor.

## 2. Doğrulamalar
* `KRITERLER_B_2026-12-08.md` SHA-256 = 0f063d3a686146f4a6c89268acc03bd2ceedadf5e5f41834771a4327b97ca65a; `.sha256` dosyasıyla eşleşti; dosya düzenlenmedi.
* `SAPMA_B.md` (17 madde; kriterle çelişen bir sapma yok, yalnızca açık bırakılan uygulama ayrıntıları) sonuç hesaplanmadan önce yazıldı; SHA-256 = 73e4e48e322b1b3ff2715a2a33b6e3f96f4f6f73ad5ff2fbf81e0b912df0750b (`SAPMA_B.sha256`).
* MCR-C MSA sorgusu `A9WIU3_550-1219.fasta` ile birebir aynı; 12.730 varyantın tamamında WT harfi MSA sorgusuyla uyuştu (ofset: sütun = pozisyon - 550). Tanı olarak ofset 549 ve 551 için yalnız 931/12.730 uyum çıktı; yani ofset 550 tek tutarlı eşleme.
* PLM LLR'leri `mcrc_scale\out\mcrc\store_mcrc.pkl` içindeki `sap_llr`, `esm2_llr`, `esm1v_llr` sütunlarından alındı; bunlardan hesaplanan sıra toplamı `variants.csv`'deki `skor_zs_rank` ile bire bir (en büyük mutlak fark 0) eşleşti. Dosyadaki `y` sütunu tamamen NaN'dir (kontrol edildi), kullanılmadı. MCR-C etiketleri açılmadı, `retro_audit.py` çalıştırılmadı.
* Birim testleri (`D:\ISEF2\mcrc_v9\lor_arm\tests\test_lor.py`, günlük `tests\test_log.txt`): 6/6 geçti. İçerik: elle çözülen küçük MSA (ağırlıklar 1/3, 1/3, 1, 1/3; Neff = 2; frekanslar; LOR değerleri), kaba kuvvet döngüsüyle ağırlık/frekans/boşluk kesri eşleşmesi (70 dizi x 25 sütun, blok sınırları dahil), tam %80 eşik sınırı, boşluk sütunu ve standart dışı harf, kapı ve skor, ofset ve WT denetimi.

## 3. MSA (ayrıntı: `msa\MANIFEST_MSA.md`)
| Dosya | Satır (sorgu dahil) | Bayt |
|---|---|---|
| A9WIU3_550-1219.a3m | 9.932 | 7.327.561 |
| Q9KJX5.a3m (PafA) | 10.740 | 6.640.655 |
| SrIRED_panelWT.a3m | 10.726 | 3.819.866 |
| BglB_panelWT.a3m | 18.733 | 9.875.351 |

Dört sorgu seri çalıştı (MCR-C önceki M çalıştırmasından), hata ve hız sınırı olmadı, yeniden deneme gerekmedi. PcIRED görev gereği atlandı. Silinenler: `cf_env2` ve `pip_cache_cf2` (doğrulandı). D: boş alan 8,24 GB (7,67 GiB) iken, silmeden sonra 8,51 GB (7,93 GiB).

## 4. Aşama 0 (MCR-C, etiketsiz). Kaynak: `B\stage0.json`, `B\stage0_verdict.json`
| Büyüklük | Değer |
|---|---|
| Dizi sayısı (tekilleştirilmiş, sorgu dahil) / L | 9.932 / 670 |
| Neff80 (%80 kimlik ağırlıkları toplamı) | 7.603,1 |
| Neff80/L | 11,35 (Hopf kutusu 1-100) |
| Sorguya medyan kapsama | 0,27 (dizilerin %98,3'ünün kapsaması < 0,5) |
| Sorguya medyan kimlik | 0,325 (uzak homologlar) |
| LOR tanımlı sütun (ağırlıklı boşluk kesri <= 0,5) | 184 / 670 (pozisyon 570-773, 3 ardışık blok) |
| LOR tanımlı varyant | 3.496 / 12.730 (9.234 tanımsız) |
| rho(LOR, zs_rank), Spearman, tanımlı varyantlar | 0,8073 |
| Kapı oyu >= 2/3 PLM LLR > 0 | 2.208 varyant |
| ... ve LOR > 0 | 237 |
| Kapı havuzu, birincil (d_site > 5 A, EXCLUDED yok) | 193 |
| Kapı havuzu, ikincil (entegratör A vetosu V1+V4 dahil) | 184 |

Öldürme kuralları (ön kayıt metnine göre):
* K0a (Neff80/L < 1): tetiklenmedi (11,35).
* K0b (|rho| > 0,80): TETİKLENDİ (0,8073). Sonuç: kol KAPALI.
* K0c (rho < 0,25): tetiklenmedi; ofset düzeltmesi (+1 ve 549) gerekmedi ve uygulanmadı.
* K0d (havuz < 78): tetiklenmedi (193 ve 184).

Kuralın sınırında ve tanımlı alt kümede olduğu için ayrıca belirtilenler (karar değişmez, yorum çıkarımdır):
* LOR, varyantların yalnız %27,5'inde tanımlı: MSA'daki dizilerin çoğu MCR-C parçasının yalnızca bir kısmını (pozisyon 570-773, SDR bölgesi) kapsıyor, parçanın geri kalanında ağırlıklı boşluk kesri > 0,5 olduğundan ön kayıt gereği LOR tanımsız. Bu, kriterin K0b'yi "12.730 varyant üzerinde" yazmasıyla birebir uyuşmuyor; SAPMA_B madde 6'da tanımsızların çiftli dışlanması önceden yazıldı. Tanımsız LOR'u en alta koyup 12.730'un tamamında hesaplanan rho = -0,277 çıkıyor, ama bu sayı, tanımsız bloğun yapay sıralanmasından geliyor ve anlamlı bir korelasyon ölçüsü değildir.
* Duyarlılık (karar için kullanılmadı): lam = 0,001: rho 0,849; lam = 0,01 (ön kayıt): 0,807; lam = 0,05: 0,756; sayısal boşluk tanımı: 0,808 (n = 3.439).
* LOR > 0 olan varyant payı tanımlılar arasında %10,9; kapıya giren 193 varyant kapı öncesi 2.208 oylu varyantın yaklaşık %9'u.
* Çıkarım: tanımlı bölgede LOR ile PLM sırası büyük ölçüde aynı bilgiyi taşıyor (ön kayıtlı K0b gerekçesi); tanımsız bölgede LOR hiç bilgi vermiyor. Her iki durumda da MCR-C için LOR üyesi PLM üçlüsüne çok az bağımsız bilgi ekleyecek görünüyor.

## 5. Keşif (ön kayıtlı) ve ek betimsel tanı
Ön kayıtlı keşif (V-a, V-b, V-c, pooled precision@k farkı, kümeli bootstrap, başarı/öldürme) çalıştırılmadı: Aşama 0 kolu K0b ile kapattı ve görev metni keşfi yalnız kolun kapanmadığı durumda istiyordu. Arm adayları: yok (`B\arm_candidates_MCRC.csv` yazılmadı; entegratörün listesine dokunulmadı). Not: ön kayıt kuralının "aradaki durum"u (sonuçsuz) başarı ve öldürme koşulları birbirini tümlediği için tanımsal olarak boş kalıyor; kural değiştirilmedi.

Kullanıcının sorusu (MSA üyesi etiketlerle korelasyonu artırıyor mu) için, kural DIŞI ve karara bağlanmayan betimsel bir ek tanı yapıldı (`B\discovery_diag_ek.json`, `.csv`; kod `lor_arm\discovery_diag.py`). Yalnız keşif panelleri (PafA, SrIRED, BglB; PcIRED MSA'sız), MCR-C etiketleri ve taze paneller açılmadı. Her panel MSA'sında WT harfleri doğrulandı (PafA 1016/1016, SrIRED 1207/1207, BglB 551/556; BglB'de 5 uyuşmazlığın LOR'u tanımsız bırakıldı). Panel içi Neff80/L: PafA 8,96; SrIRED 21,15; BglB 13,50. Üç bağımsız küme (180, 182, 0): sonuçlar betimseldir, çıkarım değildir.

İyileştirici = oran >= 1,5. k = max(16, ceil(0,02 n)) (PafA 21, SrIRED 25, BglB 16). LOR tek başına: tanımsızlar en altta. Bileşim: 0,5 pct(zs_rank) + 0,5 pct(LOR) (ön kayıttaki V-b sırası).

| Panel (küme) | Ölçü | zs_rank | LOR tek | zs_rank+LOR |
|---|---|---|---|---|
| PafA (180), n=1016, 96 iyileştirici | Spearman(oran) | 0,467 | 0,352 | 0,452 |
| | AUROC_imp | 0,633 | 0,591 | 0,624 |
| | precision@21 | 0,286 | 0,095 | 0,190 |
| SrIRED (182), n=1207, 81 | Spearman(oran) | 0,374 | 0,202 | 0,411 |
| | AUROC_imp | 0,647 | 0,547 | 0,641 |
| | precision@25 | 0,140 | 0,200 | 0,200 |
| BglB (0), n=556, 53 | Spearman(oran) | 0,541 | 0,522 | 0,544 |
| | AUROC_imp | 0,682 | 0,700 | 0,696 |
| | precision@16 | 0,188 | 0,312 | 0,188 |
| Küme ortalaması (3) | Spearman | 0,461 | 0,359 | 0,469 |
| | AUROC_imp | 0,654 | 0,612 | 0,653 |
| | precision@k | 0,204 | 0,203 | 0,193 |

* zs_rank+LOR - zs_rank (küme ortalaması): Spearman +0,008; AUROC -0,001; precision@k -0,012. Panel bazında Spearman farkları PafA -0,016, SrIRED +0,037, BglB +0,003; konum-kümeli bootstrap (B = 2000) %95 aralıkları sıfırı içeriyor (PafA [-0,040, +0,008]; SrIRED [-0,009, +0,082]; BglB [-0,016, +0,025]). Yani üç panelde LOR eklemek etiketlerle korelasyonu sistematik biçimde artırmıyor; aralıklar küçük bir artışı da küçük bir azalmayı da dışlamıyor.
* LOR tek başına, zs_rank'a göre Spearman'da ortalama -0,102, AUROC'ta -0,042 geride; yalnız BglB'de AUROC (+0,018) ve precision@16 (+0,125; tek panel, 16 seçim) önde.
* Panel içinde rho(LOR, zs_rank): PafA 0,848; SrIRED 0,852; BglB 0,922 (MCR-C'deki 0,807 ile aynı yönde: LOR ile PLM üçlüsü büyük ölçüde örtüşüyor).
* Kapı içi AUROC tanısı (kapı = >= 2/3 LLR > 0 ve LOR > 0; panelde d_site yok): AUROC(LOR) - AUROC(zs_rank) = PafA -0,136 (kapı 40 varyant, 9 iyileştirici), SrIRED -0,103 (31, 6), BglB +0,191 (78, 14); ortalama -0,016. Ön kayıt eşiği +0,03; sağlanmadı. Kapı içi iyileştirici sayıları çok küçük, panel farkları yön değiştiriyor, bu nedenle bu sayılardan sonuç çıkarılmaz.
* lam duyarlılığı (0,001 ve 0,05): bileşimin AUROC ve Spearman değerleri ön kayıt lam = 0,01 değerinden en çok 0,006 oynuyor (PafA, SrIRED, BglB); sonuç değişmiyor (`discovery_diag_ek.json`).
* Panel etiketleri yerel panellerdir, tasarım için daha önce kullanılmışlardı; sonuçlar yalnız keşif niteliğindedir.

## 6. Entegratör için
* `B\stage0_verdict.json` yazıldı (`verdict` = KAPALI). `system\run_candidate.py` içindeki `lor_arm` yalnız `verdict == "GECTI"` ise çalışır; dolayısıyla hipotez kolu 0 slot, mevcut sistem davranışı değişmez. LOR ve LLR tabloları (`B\lor_mcrc.csv`, `B\llr_mcrc.csv`) yalnız tanı içindir.
* 4 slotun kullanımı karar verilmek üzere ekip ve mentora bırakılır (A'nın seçici koluna dönmesi önceki entegratör notuyla uyumludur).

## 7. Dosyalar
* `D:\ISEF2\mcrc_v9\lor_arm\`: `lor.py`, `stage0.py`, `discovery_diag.py`, `tests\test_lor.py`, `tests\test_log.txt`, `stage0.log`.
* `D:\ISEF2\Plan\Plan_v9\B\`: `stage0.json`, `stage0_verdict.json`, `stage0_variant_table.csv`, `lor_mcrc.csv`, `llr_mcrc.csv`, `discovery_diag_ek.json`, `discovery_diag_ek.csv`.
* `D:\ISEF2\Plan\Plan_v9\msa\`: dört `.a3m`, `MANIFEST_MSA.md`, `run_msa_panels.py`, `combine_a3m.py`, günlükler.
* `D:\ISEF2\Plan\Plan_v9\`: `SAPMA_B.md`, `SAPMA_B.sha256`, `SAPMA_B_ilk_basarisiz.md`, `B_RAPOR_ilk_basarisiz.md`, bu rapor.
