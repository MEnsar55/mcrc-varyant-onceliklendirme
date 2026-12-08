# VERI_NOTU: AmiE (P11436) dış doğrulaması için veri notu ve skorlama adımının ihtiyaç listesi

Yazıldığı tarih: 2026-12-08, kilit dosyasıyla birlikte, hiçbir skor hesaplanmadan. Kilit: `KRITERLER_AmiE_2026-12-08.md`, SHA-256 `8fccb8b3f5c6fc1450bb4580feb1dd761f21ef4c8936250de7ae91f1d84a37ef` (`KRITERLER_AmiE_2026-12-08.sha256` dosyasında; `sha256sum -c` ile doğrulandı). Bu not kilidin parçası değildir; ölçütler yalnız kilit dosyasındadır, bu not uygulama ayrıntılarını verir. Çelişki olursa kilit dosyası geçerlidir.

## 1. Dosyalar

Ham etiket dosyaları (figshare doi:10.6084/m9.figshare.3505901.v2, önceki bileşen indirmiş; md5'leri figshare API'siyle eşleşti), klasör `D:\ISEF2\Plan\Plan_v9\labels\data\amie\`:

| Yerel ad | figshare adı | Boyut | md5 | sha256 |
|---|---|---|---|---|
| `amiE_Acetamide.txt` | amiESelectionFitnessData_Acetamide.txt | 558.284 | 87a681337430f6baf1797c3b867cd7be | 75315e55771ea98e301d898e914dd2e98009aef6ed264fcb2934e4611c75aece |
| `amiE_Propionamide.txt` | amiESelectionFitnessData_Propionamide.txt | 554.577 | e575577a487e167718893fc27ceaf5ee | 98e30a734eaec992978277ce729c402760f66191d91374459df935be62da7eee |
| `amiE_Isobutyramide.txt` | amiESelectionFitnessData_Isobutyramide.txt | 550.202 | 43e2745b630b84d781d51638ccffc76a | 06b9c16e9ef5db26cedfb6658c14065a5123746ea20eaa2b6b64ce1d132eabdd |

Bu klasörde hazırlanan dosyalar (`D:\ISEF2\Plan\Dis_Dogrulama\AmiE\`):

* `AmiE_labels_long.csv` (sha256 8464c93b42f26f2ba924468a41f7a7beebba422cc08c5bef0908f9eaec99b351; 18.808 satır = 6.289 + 6.291 + 6.228; 6.416 benzersiz varyant): üç ham dosyadan, yalnız kilitteki kurallarla (NS, WT yer tutucu ve durdurma satırları çıkarıldı) üretilmiş uzun biçimli etiket tablosu. Sütunlar: `substrate` (ACT, PR, IB), `variant` (WT harfi + konum + mutant harfi, ör. M1F; aracın değişken adı biçimiyle aynı), `position` (UniProt numarası), `wt`, `mt`, `zeta` (birleşik `normalized_fitness`), `zeta_rep1`, `zeta_rep2`, `unsel_reads`, `sel_reads`, `imp_primary` (ζ > 0,15), `imp_gt0` (ζ > 0), `imp_gt030` (ζ > 0,30), `imp_gt015_both_reps` (birleşikte ve iki replikatta da > 0,15), `reliable_reads` (seçilim öncesi okuma >= makalenin yarı-medyanı 63/49/31), `terminal` (konum 1-15 veya 323-341), `enzyarena_own` (EnzyArena'nın o substrat için 100'lük örneğinde olan varyant). Ham ζ dosyadan değiştirilmeden alınmıştır. Betik: `scripts\build_label_table.py`.
* `scorefree_counts.json`, `scorefree_subsets.json`, `power_and_extra.json`: skor-bağımsız sayımlar ve güç hesapları (betikler `scripts\`).
* `seen_overlap.json`, `seen_detail.json`: görülmüş set denetimi.
* `data_ref\P11436.fasta` (UniProt, sha256 d2b7a019a7cb1f317d181f336f827f48e02aa1e9b5a138f7cde2f8ecdfeb7701), `P11436.json` (UniProt kaydı, sha256 cd57c568...cae30), `af_P11436.json` (AlphaFold DB üst veri yanıtı, sha256 6ed6d89c...b9d5).

## 2. Ham dosya sütunları ve satır türleri

Sekme ayraçlı, satır sonu CR (yalnız `\r`; Python'da `splitlines()` veya `replace('\r','\n')` kullanılmalı; pandas `read_csv(sep='\t')` çoğu sürümde CR'yi tanır, ama kontrol edilmeli). 12 sütun: `location`, `mutation`, `normalized_fitness`, `normalized_fitness_rep1`, `normalized_fitness_rep2`, `unsel_reads`, `sel_reads`, `sel_reads_rep1`, `sel_reads_rep2`, `rawlog2`, `rawlog2_rep1`, `rawlog2_rep2`. Her dosya 7.161 satır = 341 konum x 21 harf. Her konumda: 19 missense satırı; 1 WT yer tutucu (mutation = WT harfi, `normalized_fitness` = 0, okuma sütunları `None`); 1 durdurma (`*`). Missense satırlarının bir kısmında `normalized_fitness` = `NS` ("skorlanamadı"; makale tanımlamaz): ACT 190, PR 188, IB 251; bunlar dışlanır. Dikkat: önceki bileşenin (L2) "6.630 / 6.632 / 6.569 missense skorlu" sayıları WT yer tutucularını da içeriyordu; doğru ölçüm sayıları ACT 6.289, PR 6.291, IB 6.228'dir.

## 3. Tanımlar (kilitteki ile aynı, özet)

* ζ = normalize uygunluk (Kowalsky ve ark. büyüme seçilimi normalizasyonu); WT = 0; birleşik iki replikat. Gürültü: sinonim ζ ortalamaları 0,03 ± 0,09 (ACT), -0,02 ± 0,11 (PR), -0,01 ± 0,07 (IB). Makalenin ζ alt sınırları ACT -1,3; PR -0,8; IB -0,6.
* Birincil iyileştirici: ζ > 0,15 (makalenin "faydalı mutasyon" kuralı: WT'ye göre en az %10 büyüme artışı). Duyarlılık: ζ > 0; ζ > 0,30; iki replikatta da > 0,15.
* Beraberlik kuralı, Holm, karar sözlüğü, ilk-26 ve ilk-%1 (k = 63) için kilit dosyasına bakılır.

## 4. Skor-bağımsız sayılar

| | ACT | PR | IB |
|---|---|---|---|
| Ölçüm kümesi n | 6.289 | 6.291 | 6.228 |
| Konum | 341 | 341 | 341 |
| K (ζ > 0,15) | 88 | 120 | 483 (484 ise ζ >= 0,15) |
| K (ζ > 0) | 306 | 328 | 1.394 |
| K (ζ > 0,30) | 15 | 47 | 142 |
| K (iki replikat) | 76 | 104 | 424 |
| İyileştirici konum (birincil) | 43 | 67 | 99 |
| Rastgele beklenti, ilk 26 | 0,364 | 0,496 | 2,016 |

Substratlar arası: üçünde ortak ölçülmüş varyant 6.090; birleşim 6.416; birincil iyileştirici kesişimleri ACT-PR 51, ACT-IB 30, PR-IB 41, üçü birden 26, birleşim 595; iyileştirici konumların birleşimi 143. Makalenin ζ korelasyonları: ACT-PR 0,827, ACT-IB 0,317, PR-IB 0,367.

## 5. Numaralama, WT dizisi, yapı

* Numaralama UniProt P11436 (AMIE_PSEAE; "Aliphatic amidase"; 346 aa; dizi sürümü 2; Pseudomonas aeruginosa PAO1) ile aynıdır, ofset 0. Konum 1 = başlangıç Met. Veri setindeki WT harfleri (WT yer tutucu satırlardan) UniProt dizisinin 1-341 harfleriyle 341/341 aynıdır (üç dosyada da). Makalenin anılan kalıntıları UniProt'ta aynı harflerdir (C166 katalitik nükleofil, S9, R89, L119, W138, M202, M203).
* Veri setinde mutasyon yok olan UniProt 342-346 (LEKEA) konumları; skorlama için TAM 346 aa UniProt dizisi girdi olarak kullanılır (kilit, bölüm 2), yalnız ölçülmüş 1-341 varyantlar puanlanır.
* WT dizisi kaynağı: UniProt REST `https://rest.uniprot.org/uniprotkb/P11436.fasta` (2026-12-08'de alındı); dizi:

```
MRHGDISSSNDTVGVAVVNYKMPRLHTAAEVLDNARKIAEMIVGMKQGLPGMDLVVFPEY
SLQGIMYDPAEMMETAVAIPGEETEIFSRACRKANVWGVFSLTGERHEEHPRKAPYNTLV
LIDNNGEIVQKYRKIIPWCPIEGWYPGGQTYVSEGPKGMKISLIICDDGNYPEIWRDCAM
KGAELIVRCQGYMYPAKDQQVMMAKAMAWANNCYVAVANAAGFDGVYSYFGHSAIIGFDG
RTLGECGEEEMGIQYAQLSLSQIRDARANDQSQNHLFKILHRGYSGLQASGDGDRGLAEC
PFEFYRTWVTDAEKARENVERLTRSTTGVAQCPVGRLPYEGLEKEA
```

* Aynı dizi ProteinGym `AMIE_PSEAE_Wrenbeck_2017` hedef dizisi, MCKcat-DB ve EnzyExtractDB dizileriyle harfi harfine aynıdır; EnzyArena'da ilk 341 harf.
* UniProt özellikleri: CN hidrolaz alanı 13-260; aktif bölge E59 (proton alıcı), K134 (proton verici), C166 (nükleofil); mutagenez: E59, K134, C166 işlev kaybı. PDB 2UXY.
* AlphaFold DB: erişim AF-P11436-F1, model sürümü 6 (oluşturma 2025-08-01), ortalama pLDDT 98,06; pLDDT < 70 kalıntı oranı yaklaşık %1,2; AlphaFold dizisi UniProt dizisiyle 346/346 aynıdır; veri seti WT'siyle 1-341'de kimlik %100 (>= %95 koşulu sağlanır; kapsam 341/346). Yapı dosyası (`https://alphafold.ebi.ac.uk/files/AF-P11436-F1-model_v6.pdb`) bu oturumda curl ile indirilirken 403 verdi; tarayıcı kimliği taklit edilerek tekrar denenmedi. Dosya kaydedilmedi; skorlama adımı yapıyı aracın kendi AlphaFold indirmesiyle alır (birinci kilitteki gibi); alamazsa durup bu durum SAPMA dosyasına yazılır, başka bir yapıya geçilmez.

## 6. Görülmüşlük özeti (ayrıntı kilit bölüm 4, `seen_overlap.json`)

Enzim (erişim kodu ve dizi) ProteinGym, MCKcat-DB (7 satır: WT, T103I, C91A), EnzyExtractDB (15 WT satırı) ve EnzyArena'da vardır; ACT ve PR manzaraları hiçbir görülmüş sette tam yoktur; EnzyArena `from_papers` dosyasında Wrenbeck 2017'den üç adet 100 varyantlık örnek vardır (Dataset 2 = ACT, Dataset 3 = IB, Dataset 4 = PR; değerler ζ ile birebir). IB manzarası ProteinGym'de (6.227 tekli) ve ekibin eski panel sonuç dosyalarında AMIE_PSEAE adıyla geçer; bu dosyalar açılmadı. "Etiketler bizim için yeni" yalnız ACT ve PR için ve 100'er varyant hariç doğrudur; enzim ailesi görülmüştür.

## 7. Skorlama adımı için ihtiyaç listesi

1. Girdi: `AmiE_labels_long.csv` içindeki `variant` sütunundan birleşim varyant listesi (6.416 benzersiz varyant); dizi = yukarıdaki 346 aa; UniProt `P11436`; bölge: tam dizi (1-346) veya aracın varsayılanı; konum numarası ofsetsiz. Aracın numaralandırma kapısı (WT harfi kontrolü) geçmelidir; veri 6.416/6.416 varyantta uyumludur.
2. Boru hattı: `D:\ISEF2\mcrc_repo` commit 85a0cd7, DEĞİŞTİRİLMEZ; `features.build_variant_table` ve `models.zs_rank_score` birinci kilitteki çalışma biçimiyle (bkz. `D:\ISEF2\Plan\Dis_Dogrulama\scripts\B9_score.py`: yerel SaProt, ESM-2, ESM-1v ağırlıkları, ortam `MCRC_ESM1V=D:/ISEF2/_scratch/feas_esm/esm1v_local`, GPU kilidi `D:\ISEF2\_scratch\gpu_valid.lock`). Üç LLR sütunu (`sap_llr`, `esm2_llr`, `esm1v_llr`) birleşim kümesi için BİR kez hesaplanır; zs_rank ve tek-model sıraları her substratın kendi ölçüm kümesi içinde YENİDEN sıralanarak üretilir (`rankdata` ortalama sıra); filtre ve konum dışlaması yok.
3. Python: kilit görevinde belirtilen `D:\ISEF2\_scratch\nb_env\Scripts\python.exe` ortamında pyarrow ve Bio yoktur (pandas, scipy, numpy var); bu nedenle bu kilit adımındaki salt-okuma analizlerinde `D:\ISEF2\_scratch\feas_data\venv\Scripts\python.exe` (pandas, pyarrow, Bio, joblib, scipy) kullanıldı; modeller için birinci kilitte kullanılan GPU ortamı (feas_esm) gerekir. TEMP ve TMP = `D:\ISEF2\_scratch\tmp`. Yalnız D: üzerinde çalışılır.
4. Taban çizgileri: BLOSUM62 (`substitution_matrices.load('BLOSUM62')[wt][mt]`), SaProt, ESM-2, ESM-1v LLR tek tek; rastgele analitik.
5. Değerlendirme betiği: `D:\ISEF2\Plan\Dis_Dogrulama\work\evaluate_locked.py` birinci kilitten kopyalanıp BU kilidin ölçütlerine uyarlanır (yeni dosya, eskisi değişmez): ilk-26 ve ilk-⌈0,01 n⌉ = 63; tek yönlü hipergeometrik p; beraberlik grubu için beklenen isabet ve beklenen p (tam karışım); Holm m = 3; AUROC Mann-Whitney (ortalama sıra); Spearman; konum-bootstrap (2000 tekrar, tohum crc32("ISEF2|AmiE|konum_bootstrap|2026-12-08")); S_8; ilk 26 içindeki farklı konum ve uç-bölge sayısı; duyarlılık kümeleri D0, D2, DR, U, E, O (kilit bölüm 8).
6. Karar etiketi kilit bölüm 7'deki sabit sözlükle verilir; sonuçlar `RESULTS_AmiE_evaluate.md` ve `.json` dosyalarına yazılır; sapmalar ve oturum içi kararlar `SAPMA_AmiE_evaluate.md` dosyasına, zaman damgasıyla.
7. Skorlama bitmeden AÇILMAYACAK dosyalar: ProteinGym `zs_scores\` klasörü, `zs_spearman_*.csv`, `sup_spearman_dms_level.csv`; ekibin eski panel/sonuç tabloları içindeki AmiE satırları (kilit bölüm 4'te adlar: `C_panel_PG.csv`, `pg_panel.csv`, `P_paneller.csv`, `b1_mask.csv`, `B_paneller.csv`, `validation_gpucb.json`, `pg_proxy_cells_A.csv`, `L1_A_rows.csv`, `L1_B_rows.csv`, `p0_yerel_c_pg_paneller.csv`); EnzyArena CSV'lerinin model skor sütunları. Bunlardan birine bakılırsa SAPMA dosyasına yazılır.
8. Sonuç bildirimi: hangi substratın "geçtiği", Holm düzeltmeli p'ler, EF26, bulunan/beklenen, ilk %1, AUROC, Spearman, taban çizgileri ve duyarlılık tabloları; bölüm 6'daki güç notu ve "tek enzim, tek küme; enzim ve IB etiketleri görülmüş setlerde" cümlesi her özetin içinde yer alır.

## 8. Lisans ve kullanım

Makale CC BY 4.0 (PMC). Figshare kaydı lisans alanını boş döndürüyor; veri makale ekinin (Ek Veri 1-3) aynısıdır. Yalnız iç analiz; ham veya türetilmiş etiket tablosu depo dışına verilmez; yayın öncesi yazar/figshare teyidi gerekir.

## 9. Bu oturumdaki karar ve belirsizlikler (özet)

* Önceki bileşenin "AmiE hiç skorlanmadı" varsayımı IB için doğrulanamadı: ProteinGym AMIE_PSEAE paneli (IB) ekibin zs_rank panel tablolarında ve GP-UCB doğrulama dosyasında adıyla geçer; dosyalar açılmadı, bu yüzden önceki sonucun ne olduğu bilinmiyor. Kilit bu belirsizliği IB'yi "önceden skorlanmış olası" sayarak ve karar sözlüğünü ACT ve PR'ye göre dallandırarak çözdü.
* Sayım düzeltmesi: WT yer tutucu satırları ölçüm sayılmadı (önceki rapor sayılardan 341 fazla göstermişti).
* İyileştirici eşiği: makalenin ζ > 0,15 kuralı (kesin büyüktür) birincil; ζ > 0 ("WT'den iyi") gürültü içerdiğinden duyarlılık.
* ACT ve PR'de ilk-26 sınamasının gücü düşüktür (EF 3'te %9-18); bu kilitte bir hata değil, hesaplanmış bir sınırdır.
