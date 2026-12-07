# SAPMA_A: GOase (Track A) sapmalar ve notlar

Ölçüt dosyasına dokunulmadı (sha256 7e095771...f938 doğrulandı). Skor sonucuna bakılmadı; zenginleşme/AUROC hesaplanmadı. Aşağıdakiler veri hazırlığı ve skorlama sırasında verilen kararlardır; hiçbiri etiket görülerek seçilmedi.

## 1. Veri kaynağı ve lisans
* Kullanılan dosya: figshare 10.6084/m9.figshare.31120837 (v1), `20251010_galactose_oxidase_screening_dataset.xlsx`, md5 3f97ae73e964cbaa672c996c1d07287b (figshare ile eşleşti), sha256 0d303b0e31a6d12224c185ee6d845d4e49b261d2ebcdff5dedf83c303f8139be.
* Makale (PMC13785665) bu dosyanın "çok kipli model eğitimi için daha önce kullanılan işlenmiş/özetlenmiş sürüm" olduğunu söylüyor (ChemRxiv 2025, Miyajima ve ark.). Ham zaman serisi veri seti ayrı: figshare 10.6084/m9.figshare.31941141 (Tay ve ark.). Kilitli ölçüt 31120837'yi adlandırdığı için işlenmiş sürüm kullanıldı; ham seri indirilmedi.
* Lisans: figshare API yanıtında lisans alanı boş döndü (`license: {value: None}`); makalenin kendisi CC BY-NC-ND 4.0. Görevde "CC BY 4.0" yazıyordu; bu doğrulanamadı. Yalnız iç analiz için kullanılmalı, veri yeniden dağıtılmamalı.

## 2. Numaralama ve ebeveyn dizisi
* Ebeveyn GOh1052 = 665 aa (His-etiketi + trombin bölgesi 1-20, M21), Tablo 3'ten alındı (`data_A/GOh1052_protein.txt`). Mutasyonlar bu 665 aa numarasına göre. Tüm 6.686 satırda WT harfi ebeveyn dizisiyle eşleşti (uyuşmazlık 0).
* Veri setinde 6.686 benzersiz tekli, 352 konum (24-662). Makaledeki 3 yinelenen tekli ve 3 çift mutant bu işlenmiş sürümde yok (6.686 benzersiz varyant, tekrar yok).

## 3. Okuma değeri ve oran
* `ratio` = veri setinin "Fold (Max Abs)" sütunu: varyantın 405 nm maksimum absorbansı / aynı plakadaki 6 GOh1052 pozitif kontrolün (E01-E06) ortalaması. Plaka ortalaması lejant tablosundan yeniden hesaplanıp 80 plakanın tümünde doğrulandı (maks. fark 4e-16). Makale aktiviteyi "maksimum absorbans" olarak tanımlıyor; bu yüzden Max Abs oranı seçildi. "Fold (Initial Rate)" yan sütun olarak tabloda (`fold_initrate`), analizde kullanılmamalı (aksi karar olurdu).
* Replikat toplulaştırma yok: her varyant tek kuyu (plaka başına 84 varyant), tek ölçüm. Kontroller plaka içinde 6 kopya.
* Sayılar (skorsuz): n = 6.686 (skorlanan 6.685, bkz. 5), 352 konum, oran >= 1,5: 4 varyant (E218F 2,13; Y599M 1,84; L226Q 1,66; A24H 1,51), oran >= 1,0: 264, oran >= 2,0: 1 (E218F). Oran = 0: 369; negatif kontrol 3 sigma eşiğinin (0,036) altı: 1.718.

## 4. UniProt ve yapı: ebeveyn WT'den farklı
* UniProt P0CS93 (GAOA_GIBZA, F. graminearum / Gibberella zeae, 680 aa; zincir 42-680). Ebeveyn 24-662 = UniProt 42-680 (sabit kayma +18; sırayla doğrulandı, bölgede sapma yok).
* Ebeveynin UniProt'tan farkı 24-662 bölgesinde 12 konum (UniProt -> ebeveyn, ebeveyn numarasıyla): S33P, M93V, V152I, F217A, G218E, N268W, W313F, R353M, Q429T, V517A, N558D, S592T. Makale on tanesini listeler; V152I ve S592T ek farklardır. Kimlik: bölge 24-662'de %98,1; 665 aa'nın tamamı üzerinde %95,5 (aracın `map_positions` kuralı >= %95 geçti, His-etiketi dahil).
* Araç `features.build_variant_table` yapı dizisinin bölge dizisiyle birebir eşleşmesini ister ("Bölge yapısının dizisi, bölge dizisiyle eşleşmiyor" hatası verir); ebeveyn WT'den farklı olduğu için çağrı başarısız olurdu. Dondurulmuş depoya dokunmadan, yalnız betik içinde `features.load_struct` sarmalandı: SaProt'a verilen yapı jetonlarında 3Di ve pLDDT WT AlphaFold modelinden (AF-P0CS93, ortalama pLDDT 98,6 bölgede), kalıntı harfleri ebeveynden alındı (12 harf değiştirildi). ESM-2 ve ESM-1v zaten ebeveyn dizisini aldı. Bu, ölçütte yazan "WT AlphaFold yapısı ile ebeveyn dizisini skorla" yaklaşımının en yakın sadık uygulamasıdır. Yapı, bu 12 konumda ebeveynden farklı bir dizinin yapısıdır; 3Di bu konumlarda yaklaşıktır.
* Bölge [24, 662] = 639 aa (ESM sınırı 1022 altında); N-uç etiketi (1-23) ve C-uç 663-665 modele girmedi. Tüm 12.141 olası ikame skorlandı, sonra ölçülmüş varyant kümesine kısıtlandı.
* `site` alanı boş bırakıldı (aracın varsayılanı); G_mech/ProteinMPNN sütunları zs_rank'e girmez.

## 5. Dışlama
* `Y111O` (mt = O, pirolizin): standart olmayan harf; ESM/SaProt skorlanamaz. Tabloda oran 0,0023 (iyileştirici değil). Skorlanan tablodan çıkarıldı (n = 6.685); `scores/GOase_excluded_nonstandard.csv`. İyileştiriciler (4/264/1) etkilenmedi.

## 6. Skor kuralı
* zs_rank: `mcrc_tool.models.zs_rank_score` ile, 6.685 ölçülmüş varyant kümesi içinde (SaProt + ESM-2 + ESM-1v LLR sıra toplamı, yüksek = iyi). Beraberlikler `scipy.stats.rankdata` varsayılanı (ortalama sıra); zs_rank'te 6.175 farklı değer var, değerlendirici beraberlik kuralını (örn. ilk 26'da) ayrıca sabitlemeli.
* BLOSUM62: `Bio.Align.substitution_matrices` BLOSUM62[wt][mt].
* pLDDT < 70 maskesi aracın varsayılanı; 19 varyantın pLDDT'si < 70.
* Not (karar etkisi yok, sayımdan): K = 4 iyileştirici (>= 1,5) olduğundan P1 çok düşük güçlüdür; ayrıca iyileştiricilerin dördü de farklı konumlarda tek tek varyanttır. Eşikler değiştirilmedi.

## 7. Sınırlar (veriden)
* Lizat tahlili, tek substrat (1-fenilbütan-1-ol), ABTS/HRP bağlı kolorimetri, 16 saat maksimum absorbans; ham maksimum 3,5 a.u. (okuyucu doygunluğu olası). Konum seçimi: Alan II aktif bölge çevresi (V193-K393) + Shannon entropisi düşük konumlar; seçilim yanlılığı var. Ekspresyon/çözünürlük farkı aktiviteyle karışır (lizat, protein miktarı normalize edilmedi). Ebeveyn GO01'den türemiş mühendislik varyantı; dil modelleri GOase dizilerini ön eğitimde görmüş olabilir (etiketleri değil).
* Bu veri, aynı grubun bir ChemRxiv ön baskısında (çok kipli hesaplamalı strateji) model eğitimi için kullanılmış; bizim hattımızın dışında, ama hattımız bunu görmedi.
