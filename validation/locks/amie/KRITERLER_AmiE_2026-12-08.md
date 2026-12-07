# Dış doğrulama ölçütleri (hafif kilit), ikinci tur: AmiE amidaz derin mutasyonel tarama verisinde dondurulmuş boru hattı

Yazıldığı tarih: 2026-12-08, AmiE verisi için hiçbir zs_rank, LLR ya da başka model skoru hesaplanmadan, açılmadan ve görülmeden ÖNCE. Bu dosyanın SHA-256 özeti `KRITERLER_AmiE_2026-12-08.sha256` dosyasındadır. Sonuçlar "keşif" etiketiyle raporlanır; ölçütler sonuç görüldükten sonra değiştirilmez, sapma olursa bu dosyaya değil ayrı bir `SAPMA_AmiE_*.md` dosyasına yazılır. Ekip içi belgedir, yarışma raporu metni değildir. Birinci kilit (`D:\ISEF2\Plan\Dis_Dogrulama\KRITERLER_2026-12-08.md`, galaktoz oksidaz, 4 iyileştirici, güçsüz) aynen geçerli kalır; bu dosya onun yerine geçmez, ona eklenir.

## 0. Bu kilidin yazıldığı anda bilinenler ve bilinmeyenler (dürüstlük kaydı)

* Yalnızca etiket dosyaları (üç ham figshare dosyası), UniProt P11436 kaydı, AlphaFold DB üst veri kaydı, makale tam metni ve ekibin "görülmüş set" dosyalarının dizi/erişim-kodu/ad sütunları açıldı. Hiçbir dil modeli, hiçbir LLR, hiçbir skor, hiçbir "etiket ile skor ilişkisi" hesabı çalıştırılmadı.
* Görülmüş set denetimi sırasında şu dosyalar özellikle AÇILMADI: `D:\ISEF2\_scratch\feas_data\proteingym\zs_scores\`, `zs_spearman_*.csv`, `sup_spearman_dms_level.csv` ve ekibin eski panel sonuç tabloları (bölüm 4'te adları var). EnzyArena CSV'lerinin model skor sütunları (ESM1V, SaProt vb.) okunmadı; yalnız dizi, mutasyon listesi ve etiket (value_list) sütunları okundu.
* Eski panel tablolarından beş tanesinin yalnız ilk satırı (sütun başlıkları ile ilk veri satırı) görüldü (`pg_panel.csv`, `P_paneller.csv`, `C_panel_PG.csv`, `B_paneller.csv`, `b1_mask.csv`); ilk veri satırı AmiE değil, Neisseria meningitidis paneliydi. AmiE satırı hiçbir dosyada görülmedi.
* Önceki bir bileşenin (etiket kıtlığı çalışması, L2) AmiE için verdiği "WT'den iyi: 306, 328, 1.394; ζ ≥ 0,15: 88, 120, 484" sayıları bu kilitte yeniden hesaplandı ve doğrulandı (bölüm 3.5); fakat o raporun "missense_skorlu 6.630 / 6.632 / 6.569" sayıları her substratta 341 adet WT yer tutucu satırını (bölüm 3.2) da içeriyordu. Bu kilitte geçerli sayılar 6.289 / 6.291 / 6.228'dir.

## 1. Soru

Dondurulmuş hazır skor (zs_rank), Pseudomonas aeruginosa alifatik amidazı AmiE'nin üç substratta (asetamid ACT, propiyonamid PR, izobutiramid IB) ölçülmüş tekli aminoasit değişikliklerinden oluşan büyük bir uygunluk manzarasında, WT'den belirgin biçimde iyi büyüyen varyantları rastgeleden daha iyi sıraladı mı? Bu, birinci kilitten farklı olarak gücü hesaplanmış bir sınamadır; fakat tek enzimde (tek küme) yapılır ve enzim ailesi ile IB etiketleri ekibin görülmüş setlerinde vardır (bölüm 4).

## 2. Dondurulan boru hattı (tek geçiş, ayar yok)

* Kod: `D:\ISEF2\mcrc_repo`, commit `85a0cd7` (mcrc_tool 0.2.1), DEĞİŞTİRİLMEZ. Skor: `zs_rank` = SaProt, ESM-2 650M (UR50D) ve ESM-1v (seed 1) maskeli marjinal LLR'lerinin, ölçülmüş varyant kümesi içindeki sıra toplamı (`models.zs_rank_score`: üç `rankdata` toplamı, büyük = iyi). Aynı yerel ağırlıklar. Yapı: UniProt P11436 için AlphaFold DB modeli (pLDDT < 70 maskesi, aracın varsayılanı).
* Girdi dizisi: UniProt P11436'nın tam 346 aa dizisi (veri setinin WT dizisi 1-341 konumlarında bununla harfi harfine aynıdır; bölüm 3.6). Konum numarası UniProt numarasıdır; ofset 0.
* Varyant kümesi: her substrat için o substratta sayısal ζ değeri olan tüm missense tekliler (bölüm 3.2). Üç substratta LLR değerleri aynı varyant için aynıdır; LLR'ler birleşim kümesinde (6.416 varyant) bir kez hesaplanabilir, ama `zs_rank` ve tek-model sıraları HER SUBSTRATIN KENDİ kümesi içinde yeniden sıralanarak hesaplanır ("zs_rank ölçülmüş varyant kümesi içinde").
* Filtre yok: yakınlık (NEAR_SITE), düşük pLDDT, konum başına varyant sınırı, kararlılık kolu, güvenlik süzgeci, ProteinMPNN, GP-UCB, aktivite kolu ve v8.0 çözümleri KULLANILMAZ. Başlangıç Met (konum 1) ve uç bölgeler (1-15, 323-341) dahil hiçbir konum dışlanmaz. Boru hattında hiçbir parametre, eşik veya kural bu testin sonucuna göre değiştirilmez.
* Karşılaştırma tabanları (aynı varyant kümesinde, aynı ölçülerle): (a) rastgele seçim (analitik hipergeometrik beklenti: EF = 1, AUROC = 0,5), (b) BLOSUM62 ikame skoru (WT harfinden mutant harfine, yüksek = iyi), (c) SaProt LLR, ESM-2 LLR ve ESM-1v LLR'nin tek tek sıraları (yüksek LLR = iyi). Taban çizgileriyle fark betimseldir; tabanlara karşı ayrı bir çıkarımsal test yapılmaz.

## 3. Veri, tanımlar ve skor-bağımsız sayımlar

### 3.1 Kaynak
Wrenbeck EE, Azouz LR, Whitehead TA. "Single-mutation fitness landscapes for an enzyme on multiple substrates reveal specificity is globally encoded." Nat Commun 2017;8:15695 (PMID 28585537, PMC5467163, doi:10.1038/ncomms15695). Veri: figshare "Normalized fitness values for amiE selections", doi:10.6084/m9.figshare.3505901.v2 (yazar: E. Wrenbeck; yayın 2017-01-09, değişiklik 2017-07-31). Üç dosya; md5 değerleri figshare API'si ile yerel dosyalarda birebir eşleşti:
* `amiE_Acetamide.txt` (figshare adı amiESelectionFitnessData_Acetamide.txt), 558.284 B, md5 87a681337430f6baf1797c3b867cd7be, sha256 75315e55771ea98e301d898e914dd2e98009aef6ed264fcb2934e4611c75aece
* `amiE_Propionamide.txt`, 554.577 B, md5 e575577a487e167718893fc27ceaf5ee, sha256 98e30a734eaec992978277ce729c402760f66191d91374459df935be62da7eee
* `amiE_Isobutyramide.txt`, 550.202 B, md5 43e2745b630b84d781d51638ccffc76a, sha256 06b9c16e9ef5db26cedfb6658c14065a5123746ea20eaa2b6b64ce1d132eabdd
Yerel konum: `D:\ISEF2\Plan\Plan_v9\labels\data\amie\`. Kullanılacak tek etiket kaynağı bu üç dosyadır.

### 3.2 Dosya yapısı ve hangi satırlar ölçüm sayılır
Her dosya 7.161 satır = 341 konum x 21 harf (20 aminoasit + durdurma `*`); sekme ayraçlı, satır sonu CR; 12 sütun: location, mutation, normalized_fitness, normalized_fitness_rep1, normalized_fitness_rep2, unsel_reads, sel_reads, sel_reads_rep1, sel_reads_rep2, rawlog2, rawlog2_rep1, rawlog2_rep2. Satır türleri (her konumda tam olarak bir tane WT ve bir tane durdurma vardır):
* Missense tekli: mutation harfi WT'den farklı bir aminoasit ve normalized_fitness sayısal. Ölçüm kümesi budur.
* "NS" satırları: normalized_fitness = NS (makale bu işareti tanımlamaz; satırlarda seçilim öncesi okuma yok veya seçilim sonrası okuma yok; "skorlanamadı" olarak okunur) HER SUBSTRATTA DIŞLANIR (ACT 190, PR 188, IB 251 missense satırı).
* WT yer tutucu satırlar: mutation harfi WT harfine eşit, normalized_fitness tam olarak 0, tüm okuma sütunları `None`. Bunlar ölçüm değil, ζ(WT) = 0 tanımının yer tutucusudur (eşanlamlı kodon varyantları); iyileştirici veya aday DEĞİLDİR, dışlanır. WT harfi buradan okunmuştur ve UniProt dizisiyle 341/341 konumda üç dosyada da aynıdır.
* Durdurma (`*`) satırları (nonsens): dışlanır. (Makale, son 19 kalıntıdaki nonsens varyantlarında ζ > 0,15 görüldüğünü ve bunun C-ucundaki His6 etiketi çevirisinin zararlı olmasıyla açıklandığını bildirir.)
* Sinonim kodon varyantları ayrı satır olarak dosyada yoktur (aminoasit düzeyinde WT satırında toplanmıştır).

### 3.3 Uygunluk (fitness) nasıl tanımlı (makaleden, doğrulandı)
* Substrat başına büyüme seçilimi: E. coli MG1655 rph+ içinde amiE; amid tek azot kaynağı; yaklaşık sekiz nesil; seçilim öncesi ve sonrası popülasyonlar derin dizileme ile sayılır (Illumina MiSeq, Enrich yazılımı, Kowalsky ve ark. normalizasyonu).
* Varyant i için zenginleşme oranı ε_i = f_final / f_initial; normalize uygunluk ζ_i, WT zenginleşmesi ε_WT ve nüfus katlanma sayısı g_p ile normalize edilir ("Normalization for Growth Rate Selections", Kowalsky ve ark.). Denklem görüntüleri tam metin çıktısında yoktur; formül burada doğrulanmış olarak verilmez. Doğrulanmış olan: WT için ζ = 0,00 (makale Tablo 2), ζ < 0 büyüme düşüşü, ζ > 0 WT'den daha iyi büyüme anlamındadır.
* Makalenin analizinde kullanılan ζ, iki replikatın okumaları BİRLEŞTİRİLEREK yeniden hesaplanmıştır ("fitness metrics used in subsequent analysis were computed by combining reads from the two replicates"). Dosyadaki `normalized_fitness` bu birleşik değerdir; `_rep1` ve `_rep2` tek tek replikat değerleridir. Bu kilitte birincil etiket `normalized_fitness`tir; replikat sütunları yalnız duyarlılık analizinde kullanılır.
* Gürültü kuralı (makale): hata baskın olarak sayım (Poisson) hatasıdır; eşanlamlı kodonların okuma ağırlıklı ζ ortalamaları 0,03 ± 0,09 (ACT), -0,02 ± 0,11 (PR) ve -0,01 ± 0,07 (IB); ζ = 0,15 eşiği her üç setin eşanlamlı dağılımında %90'ın üstündedir. Replikatlar arası Pearson r: 0,661 / 0,842 / 0,889 (tüm varyantlar), alt sınırın üstündekilerde 0,932 / 0,949 / 0,943.
* Güvenilirlik: makale her seçilim için dizileme derinliğinden bir alt sınır ζ_LB verir (ACT -1,3; PR -0,8; IB -0,6); bunun altındaki değerlerde "zararlı" kategorik olarak doğru, nicel değer güvenilir değildir. Seçilim öncesi okuma sayılarının yarı-medyanı 63 / 49 / 31 (ACT / PR / IB). Bu bir satır işareti olarak dosyada yoktur; yalnız duyarlılık analizinde kullanılır (bölüm 8). Seçilim öncesi okuma sayıları ile ζ arasındaki Pearson r: 0,047 / 0,033 / -0,064 (makale: okuma sayısından kaynaklı yanlılık yok).
* Doğrulama (makale): derin dizileme ζ'si 17 faydalı mutasyonun 16'sında izojenik büyüme hızı artışıyla uyumlu; ζ, kcat'a eşit değildir ve ekspresyon, kararlılık ve katalitik etkiyi birlikte taşır (bölüm 9).

### 3.4 İyileştirici tanımı (makalenin kendi kuralı, SABİT)
* **Birincil iyileştirici:** ζ > 0,15 (kesin büyüktür) birleşik `normalized_fitness`. Makalenin ifadesi: "A beneficial mutation was defined as having at least 10% increase in growth rate (ζ>0.15) relative to wild-type." Makale IB için 483 (%7,5) bildirir; kesin büyüktür kuralı bu sayıyı birebir yeniden üretir (ζ ≥ 0,15 yazılsaydı 484 olurdu; bu nedenle kural kesin büyüktür olarak yazıldı).
* **Duyarlılık eşikleri (SABİT, kararı değiştirmez, yalnız raporlanır):**
  * D0: ζ > 0 ("WT'den iyi", makalenin "above wild-type" sayıları: 306, 328, 1.394; WT eşanlamlı gürültüsü ± 0,07-0,11 olduğundan bu küme gürültü içerir).
  * D2: ζ > 0,30 (birincil eşiğin iki katı; daha güvenli ama az).
  * DR: ζ > 0,15 birleşikte VE `normalized_fitness_rep1` > 0,15 VE `normalized_fitness_rep2` > 0,15 (iki replikatta da yeniden üretilen iyileştirici).
* ≥ 1,5 kat kcat gibi bir kinetik iyileştirici tanımı bu veride YOKTUR (ζ büyüme bazlıdır); birinci kilitteki "≥ 1,5" kuralı buraya taşınmaz.

### 3.5 Skor-bağımsız sayımlar (yerelde yeniden hesaplandı; kaynak: `scorefree_counts.json`, `scorefree_subsets.json`, betikler `scripts\`)

| | ACT | PR | IB |
|---|---|---|---|
| Satır | 7.161 | 7.161 | 7.161 |
| Olası missense (341 x 19) | 6.479 | 6.479 | 6.479 |
| NS (dışlanan) | 190 | 188 | 251 |
| Ölçüm kümesi n (sayısal ζ, missense tekli) | 6.289 | 6.291 | 6.228 |
| Ölçülmüş konum sayısı | 341 | 341 | 341 |
| Birincil iyileştirici K (ζ > 0,15) | 88 | 120 | 483 |
| K/n | %1,40 | %1,91 | %7,76 |
| İyileştirici içeren konum sayısı | 43 | 67 | 99 |
| D0 (ζ > 0) K | 306 | 328 | 1.394 |
| D0 iyileştirici içeren konum | 121 | 129 | 226 |
| D2 (ζ > 0,30) K | 15 | 47 | 142 |
| DR (iki replikatta da) K | 76 | 104 | 424 |
| ζ min / medyan / maks | -10,52 / -0,94 / 0,41 | -10,00 / -0,84 / 0,64 | -2,28 / -0,22 / 0,84 |
| Uç bölgede (1-15, 323-341) ölçülen varyant | 623 | 621 | 607 |
| Uç bölgedeki birincil iyileştirici | 53 | 48 | 168 |
| Uç-dışı birincil iyileştirici / uç-dışı n | 35 / 5.666 | 72 / 5.670 | 315 / 5.621 |
| Okuma güvenilir alt kümesi n (seçilim öncesi okuma >= makalenin yarı-medyanı) | 4.350 | 4.632 | 4.494 |
| ... içindeki birincil iyileştirici | 50 | 86 | 366 |

Substratlar arası örtüşme (skor-bağımsız): üç substratta da ölçülmüş varyant 6.090; birleşim 6.416 varyant; ikili kesişimler ACT-PR 6.249, ACT-IB 6.115, PR-IB 6.118. Birincil iyileştirici varyant kesişimleri: ACT-PR 51, ACT-IB 30, PR-IB 41, üçü birden 26, birleşim 595; iyileştirici içeren konumlar: ACT 43, PR 67, IB 99; ACT-PR 30, ACT-IB 22, PR-IB 31, üçü birden 17, birleşim 143. Makale ACT ile PR arasında r = 0,827, IB ile ACT 0,317, IB ile PR 0,367 (ζ korelasyonu, alt sınırın üstündeki varyantlarda) bildirir. Birleşik iyileştirici konum yoğunlaşması: ACT'de en çok iyileştirici konum 9 (10 varyant), 336 (9), 339 (8); IB'de 248 (18), 249 (17), 332 (17), 201 (16), 202 (16).

Yüzdeler makalenin yüzdelerinden küçük sapar: makale IB'de 1.394 varyantı "%21,5" olarak olası 6.479 missense'e böler; bu kilitte payda ölçüm kümesidir (%22,4). Sayılar aynıdır.

### 3.6 Numaralama, WT dizisi ve yapı
* Numaralama = UniProt P11436 (AMIE_PSEAE, 346 aa, dizi sürümü 2) numarası, ofset 0: dosyada konum 1 = başlangıç Met; her konumdaki WT harfi (WT yer tutucu satırlarından okunan) UniProt harfine 341/341 eşittir; makalenin anılan kalıntıları da uyuşur (katalitik C166; S9, R89, L119, W138, M202, M203 UniProt'ta aynı harflerdir).
* Veri seti WT dizisi (341 aa) UniProt dizisinin ilk 341 harfidir; UniProt'un 342-346 konumları (LEKEA) mutasyona uğratılmamıştır (makale: kütüphaneler kalıntı 1-85, 86-170, 171-255 ve 256-341 olarak dört parçadır).
* UniProt aktif bölge: E59, K134, C166; PDB 2UXY; AlphaFold DB: AF-P11436-F1, model sürümü 6, ortalama pLDDT 98,06, pLDDT < 70 olan kalıntı oranı yaklaşık %1,2; AlphaFold dizisi UniProt dizisiyle tam aynıdır (346/346) ve veri seti WT'sine 1-341'de %100 özdeştir (kapsam 341/346 = %98,5).
* Yerel referans: `D:\ISEF2\Plan\Dis_Dogrulama\AmiE\data_ref\P11436.fasta` (sha256 dosya listesi `VERI_NOTU.md`).

## 4. Görülmüşlük (dürüst durum; bu bir "hiç görülmemiş enzim" doğrulaması DEĞİLDİR)

Birinci kilidin "görülmüş set" kuralına göre (EnzyArena, MCKcat-DB, ProteinGym, EnzyExtractDB, ekip içi paneller) taramanın sonucu (`seen_overlap.json`, `seen_detail.json`; hizalama: yerel Smith-Waterman, BLOSUM62, 11/1, 22.589 benzersiz dizi; küme kuralı: kimlik ≥ %30 ve AmiE kapsamı ≥ %50 veya E ≤ 1e-5):
* **Enzim (dizi ve erişim kodu) görülmüştür.** P11436 erişim kodu MCKcat-DB ve EnzyExtractDB'de; tam 346 aa dizi MCKcat, EnzyExtractDB ve ProteinGym'de harfi harfine bulunur; 341 aa'lık WT EnzyArena'da bulunur. MCKcat-DB'de P11436 için 7 satır (WT, T103I, C91A; asetamid, akrilamid, p-nitroasetanilid substratları; kcat); EnzyExtractDB'de 15 WT satırı (2 PMID, mutant yok). Hizalama taramasında kümeleme kuralını sağlayan 31 dizi var; en iyi dördü AmiE ile aynı veya %99,7 özdeş (C91A ve T103I mutant dizileri), beşincisi %82 özdeş (345 aa, Rhodococcus erythropolis PR4 kaynaklı, EnzyExtractDB'de "ReGL" adıyla, UniProt C0ZNE8; işlevi bu kilitte doğrulanmadı), kalanlar %25-37 özdeşlikte uzak homologlardır.
* **IB etiketleri görülmüştür.** ProteinGym `AMIE_PSEAE_Wrenbeck_2017` (346 aa, 6.227 tekli, "Enzyme function") IB manzarasıdır (bu kilitte 6.228 varyant; fark 1). Ayrıca ekibin eski panel sonuç tablolarında ve etiket kıtlığı çalışmasının (L1) satır dosyalarında `AMIE_PSEAE` adı geçmektedir (yalnız ad sayımı yapıldı, dosyalar AÇILMADI): `D:\ISEF2\mcrc_scale\v7\hata\C_panel_PG.csv` (sütunlarında rho/auroc/S2/Hk20 __zs_rank var), `D:\ISEF2\_scratch\denetim_v79\pg_panel.csv`, `...\P_paneller.csv`, `D:\ISEF2\_scratch\denetim_v76_v77\b1_mask.csv`, `D:\ISEF2\mcrc_scale\v7\hata\B_paneller.csv`, `D:\ISEF2\mcrc_repo\tools\validation_gpucb.json`, `D:\ISEF2\Plan\Plan_v9\A\pg_proxy_cells_A.csv`, `D:\ISEF2\Plan\Plan_v9\labels\L1_A_rows.csv` (1.500 satır), `L1_B_rows.csv` (4.000 satır), `D:\ISEF2\Plan\Aciklama\p0_onsel\p0_yerel_c_pg_paneller.csv`. Bu nedenle IB substratı için zs_rank'in ProteinGym AMIE_PSEAE panelinde DAHA ÖNCE hesaplanmış olması muhtemeldir. IB sonucu bu yüzden "önceden skorlanmış olası" etiketiyle raporlanır ve görülmemiş-veri iddiasının dayanağı sayılmaz (bölüm 7).
* **ACT ve PR manzaraları** hiçbir görülmüş sette tam olarak yoktur; yalnız EnzyArena'nın `from_papers` dosyasında Wrenbeck 2017'den üç adet 100 varyantlık örnek vardır ("Dataset 2" = ACT, "Dataset 3" = IB, "Dataset 4" = PR; değerler bu kilitteki ζ ile birebir eşit, 300 varyant, 296 benzersiz). ACT için bu 100 varyantın hiçbiri, PR için hiçbiri, IB için 4'ü birincil iyileştiricidir. Bu 100'lük alt kümeler bölüm 8'deki duyarlılık analizinde dışlanır. EnzyArena veri sütunlarındaki başkalarının model skorları bu kilitte kullanılmaz.
* **Dil modelleri** bu diziyi (ve homologlarını) ön eğitimde görmüş olabilir; etiketleri görmüş olmaları beklenmez ama kanıtlanamaz. Ekibin tasarım kararlarından (üç modelin seçimi, sıra toplamı) hangisinin ProteinGym AMIE_PSEAE'ye bakılarak verildiği bu oturumda bilinemez; bilinmeyen olarak kayıtlıdır.
* Sonuç: "bu deneyin ACT ve PR etiketleri ekip tarafından hiç kullanılmadı (100'er varyantlık EnzyArena örneği hariç)" doğru bir cümledir. "Enzim hiç görülmedi" ve "AmiE hiç skorlanmadı" cümleleri DOĞRU DEĞİLDİR ve rapora yazılamaz.
* Skorlama aşamasından önce yukarıda adı geçen eski panel/sonuç dosyalarında AmiE satırına BAKILMAZ. Bakılmışsa bu `SAPMA_AmiE_*.md` dosyasına yazılır ve etiketi "IB: sonuç önceden görülmüştü" olur.

## 5. Ölçütler

Birim: bir substrat bir "okuma"dır; üçü AYNI enzimin üç okumasıdır, yani TEK küme (bağımsız enzim sayısı = 1). Bağımsız kanıt birimi sayısı en çok iki'dir: ACT ile PR (ζ korelasyonu 0,83) ilişkili bir çifttir, IB ayrı bir okumadır (korelasyon 0,32-0,37). Enzimler arası genelleme ya da küme bootstrap'ı bu veriden çıkarılmaz ve yapılmaz.

* İyileştirici kümesi: birincil tanım (ζ > 0,15). n = substratın ölçüm kümesi (bölüm 3.5), K = o kümedeki iyileştirici sayısı.
* **Birincil sonuç, her substrat için (P_ACT, P_PR, P_IB):** ilk 26 varyantta (zs_rank'e göre) bulunan iyileştirici sayısı; rastgele beklenti 26·K/n; zenginleşme çarpanı EF26 = (bulunan/26)/(K/n); tek yönlü hipergeometrik p = P(X ≥ bulunan | n, K, 26). Ek olarak aynı ölçüler ilk %1 için: k1 = ⌈0,01·n⌉ = 63 (ACT), 63 (PR), 63 (IB); EF1% ve hipergeometrik p. İlk %1 sonucu birincil ölçünün ikinci bir yüzüdür; Holm ailesine girmez, betimseldir ve kararı değiştirmez.
* **İkincil (betimsel):** substrat başına AUROC (iyileştirici ile diğerleri; Mann-Whitney sıra formülü, beraberlikte ortalama sıra); ζ ile Spearman (tüm ölçüm kümesinde; ayrıca makalenin ζ alt sınırının üstündeki varyantlarda); ilk 26 içindeki farklı konum sayısı ve uç bölgede (1-15, 323-341) olanların sayısı; AUROC ve Spearman için konum-bootstrap %95 GA (341 konum yerine koymalı çekilir, 2000 tekrar, tohum crc32("ISEF2|AmiE|konum_bootstrap|2026-12-08")); S_k (ilk k = 8 içinde en az bir iyileştirici, birinci kilitle uyum için). Konum bootstrap'ı varyantların aynı konumda kümelenmesini hesaba katar; hipergeometrik p bunu hesaba katmaz (varyantlar değiştirilebilir sayılır) ve bu bir sınırdır (bölüm 9).
* **Beraberlik kuralı (önceden sabit, birinci kilitin uygulamasıyla aynı):** k. sıradaki beraberlik grubunda seçim eşit olasılıklı rastgele kabul edilir; "bulunan" değer bu rastgele seçim altındaki BEKLENEN iyileştirici sayısıdır; p-değeri, beraberlik dağılımı üzerinden beklenen (tam, hipergeometrik karışım) p'dir; Monte Carlo yok. Beraberlik grubunun sınırı kesmediği durumda kural etkisizdir. BLOSUM62 ve zs_rank (tamsayı/yarım-tamsayı sıra toplamı) için aynı kural geçerlidir. AUROC'ta beraberlik ortalama sıra ile işlenir. Beraberliği etiketle ya da başka bir skorla kırmak yasaktır.
* **Çoklu karşılaştırma:** birincil aile = üç ilk-26 hipergeometrik p-değeri (ACT, PR, IB); Holm düzeltmesi, m = 3, α = 0,05: p(1) ≤ p(2) ≤ p(3) için düzeltilmiş p(i) = max_{j ≤ i} min(1, (3 − j + 1)·p(j)). İkincil ölçüler ve duyarlılık analizleri betimseldir, düzeltilmez.

## 6. Güç ifadesi (etiketlere ve K/n'ye dayanır; modelin başarısı bilinmeden yazıldı; `power_and_extra.json`)

Rastgele seçimde ilk 26'da beklenen iyileştirici sayısı: ACT 0,364; PR 0,496; IB 2,016. Aşağıdaki tablo tek yönlü hipergeometrik p için gereken en az isabeti ve bunun EF26 karşılığını verir; güç, "gerçek isabet olasılığı = EF · K/n" varsayımıyla ilk 26 için iki terimli yaklaşıkla hesaplandı (konum kümelenmesi yok sayıldı, yani gerçek güç biraz daha düşüktür).

| | ACT | PR | IB |
|---|---|---|---|
| p < 0,0167 (Holm'da en küçük p için gereken) en az isabet (EF26) | 3 (8,25) | 3 (6,05) | 6 (2,98) |
| p < 0,05 en az isabet (EF26) | 3 (8,25) | 3 (6,05) | 5 (2,48) |
| Güç, gerçek EF = 3 | 0,09 | 0,18 | 0,59 |
| Güç, gerçek EF = 5 | 0,27 | 0,46 | 0,97 |
| Güç, gerçek EF = 8 | 0,57 | 0,78 | 1,00 |
| Güç, gerçek EF = 10 | 0,73 | 0,90 | 1,00 |
| İlk %1 (63) için p < 0,0167'ye gereken en az isabet (EF) | 4 (4,54) | 5 (4,16) | 11 (2,25) |
| İlk %1 gücü, gerçek EF = 3 / 5 | 0,27 / 0,65 | 0,29 / 0,73 | 0,90 / 1,00 |
| AUROC: p < 0,0167 için en küçük gözlenebilir (tüm varyantlar bağımsız varsayımıyla) | 0,566 | 0,557 | 0,529 |
| AUROC: %80 güç için gereken gerçek değer | 0,592 | 0,579 | 0,541 |

Yorum (önceden): ACT ve PR'de ilk-26 sınaması yalnız büyük zenginleşmeyi (EF yaklaşık 6-8 ve üstü) güvenle yakalar; EF 3 civarında güç %10-20'dir. Yani ACT veya PR'de "uyum gösterilemedi" sonucu, orta düzey bir zenginleşmeyi DIŞLAMAZ; bu sonuç "gücün altında" diye yazılır. IB'de ilk-26 EF yaklaşık 3'ü %59 güçle, 5'i %97 güçle yakalar; fakat IB önceden skorlanmış olabilir (bölüm 4). İlk %1 ve AUROC bu veride ilk-26'dan daha güçlüdür; ama birincil karar ilk-26'ya bağlıdır (birinci kilitle aynı yapı). Bu bir tasarım seçimidir ve sonuç görüldükten sonra değiştirilmez.

## 7. Karar kuralı ("uyumlu" etiketi)

Bir substrat "geçer" = EF26 ≥ 1,5 VE Holm düzeltmeli p < 0,05 (bölüm 5). Karar, üç substratın geçme durumuna göre aşağıdaki SABİT sözlükle verilir:

1. ACT ve PR ikisi de geçer (IB'nin durumu ne olursa olsun): **"uyumlu, iki yeni etiketli okumada"**. Bu iki okuma ilişkilidir (r = 0,83); cümle bunu içermek zorundadır ve bağımsız kanıt birimi iki'den fazla sayılmaz.
2. Üç substrattan en az ikisi geçer ama 1 sağlanmaz (yani IB ile ACT veya PR'den biri geçer): **"uyumlu (çoğunluk), ancak yeni etiketli kanıt tek substrattan gelir; IB önceden skorlanmış olabilir"**.
3. Yalnız bir substrat geçer: **"kısmi: yalnız <substrat>"**. Bu substrat IB ise ek cümle: "görülmemiş etiketlerde uyum gösterilemedi".
4. Hiçbiri geçmez: **"bu veride uyum gösterilemedi"**; bölüm 6'daki güç notu ile birlikte ("orta düzey zenginleşme dışlanmadı").

Gerekçe (sonuç görülmeden): çoğunluk kuralı (en az 2 / 3) üç okumanın tek enzim olmasına rağmen tek bir substrattaki şansa bağlı geçişi eler; "en az bir substratta VE çoğunlukta" kuralı çoğunluğa indirgenir (her çoğunluk en az bir substratı içerir). ACT-PR ilişkisi ve IB'nin önceden skorlanmış olma ihtimali yüzünden çoğunluk tek başına "hiç görülmemiş veri" cümlesine yetmez; bu yüzden cümle geçen substratlara göre dört sabit etikete ayrılmıştır. Sonuç hangi yönde çıkarsa çıksın aynen raporlanır; hiçbir etiket "kısmen" yumuşatılarak çoğaltılamaz. Başka bir ek sonuç (BLOSUM62 veya tek model zs_rank'i geçti mi, ilk %1, AUROC, Spearman, duyarlılık) kararı değiştirmez; yalnız aynı raporda yan yana verilir.

## 8. Duyarlılık analizleri (hepsi betimsel, sabit, karar etiketini değiştirmez)

Her biri aynı boru hattı, aynı beraberlik kuralı, aynı ölçüler; zs_rank her alt küme içinde yeniden sıralanır:
* Eşik: D0 (ζ > 0), D2 (ζ > 0,30), DR (iki replikatta da > 0,15). K değerleri bölüm 3.5.
* U: uç bölgeler (konum 1-15 ve 323-341) dışlanmış (ACT n = 5.666, K = 35; PR n = 5.670, K = 72; IB n = 5.621, K = 315). Gerekçe: uç bölge iyileştiricileri makaleye göre kısmen ifade/çeviri etkisidir (ACT'de iyileştiricilerin 53 / 88'i, PR'de 48 / 120'si, IB'de 168 / 483'ü uçtadır).
* E: her substratın kendi EnzyArena 100'lük örneği dışlanmış (n = 6.189 / 6.191 / 6.128; K = 88 / 120 / 479).
* O: seçilim öncesi okuma ≥ makalenin yarı-medyanı (63 / 49 / 31) olan güvenilir alt küme (n = 4.350 / 4.632 / 4.494; K = 50 / 86 / 366).
* Taban çizgileri (BLOSUM62, SaProt, ESM-2, ESM-1v tek tek) aynı kümelerde aynı ölçülerle.

## 9. Sınırlar (baştan yazılı)

* Uygunluk seçilim bazlı büyümedir (amid tek azot kaynağı; ζ). Ekspresyon, çözünürlük, kararlılık, toksisite ve katalitik etki birbirine karışır; ζ kcat ya da kcat/Km değildir (makalenin lizat ve saflaştırılmış enzim ölçümlerinde bazı iyileştiriciler izojenik büyümeyi tekrarlar, ama örneğin M203W lizatta düşer; V201M/T kcat/Km'de düşer). "İyileştirici" burada "bu seçilim koşulunda daha iyi büyüyen" demektir.
* Tek enzim, tek küme. Üç substrat aynı enzimin üç okumasıdır; ACT-PR korelasyonu 0,83'tür. Sonuç enzimler arası genelleme kanıtı DEĞİLDİR.
* Enzim ve IB etiketleri ekibin görülmüş setlerindedir (bölüm 4); IB için önceki zs_rank hesabı olması muhtemeldir. Dil modelleri bu diziyi veya homologlarını ön eğitimde görmüş olabilir.
* İyileştiriciler uç bölgelerde (N-ucu, C-ucu son 19 kalıntı) yoğunlaşır (bölüm 3.5); makale bunların bir kısmının ifade/çeviri etkisi olduğunu söyler. Bir skorun yalnız "uçlar toleranslıdır" bilgisiyle isabet alması mümkündür; bu yüzden uç-dışı duyarlılık analizi (U) sabittir.
* Varyantlar konumlar içinde kümelenir (iyileştirici içeren konum 43 / 67 / 99); hipergeometrik p bağımsız değiştirilebilir varyant varsayar ve bu nedenle iyimser olabilir; konum-bootstrap GA'sı betimsel karşılıktır. ζ alt sınırının altındaki değerler (ACT'de -1,3, PR'de -0,8, IB'de -0,6'nın altı) yalnız "zararlı" kategorisidir; Spearman bundan etkilenir (betimsel).
* Küçük örneklem gücü: ACT ve PR'de ilk-26 ancak büyük zenginleşmeyi yakalar (bölüm 6).
* Bu bir MCR-C (malonil-CoA redüktaz) kanıtı değildir; hidrolaz, NADPH ve SDR değildir. Bu doğrulama, yöntemin başka bir enzim manzarasında WT'den iyi varyantları rastgeleden iyi sıralayıp sıralamadığının sınanmasıdır.
* Lisans: makale CC BY 4.0 (PMC; açık erişim, "Copyright 2017, The Author(s)"). Figshare kaydı (doi:10.6084/m9.figshare.3505901.v2) lisans alanını BOŞ döndürüyor (license = null); veri makale ekinin (Ek Veri 1-3) aynısıdır. Kullanım yalnız iç analizdir; veri yeniden dağıtılmaz, ham dosyalar bu depodan dışarı verilmez; yayın yapılacaksa yazar/figshare kaydından açık lisans teyidi alınır.

## 10. Yasaklar

Sonuç görüldükten sonra: eşik (ζ > 0,15 dahil), iyileştirici tanımı, k (26 ve ⌈0,01 n⌉), varyant kümesi (NS, WT yer tutucu, durdurma kuralı), beraberlik kuralı, Holm ailesi, "geçer" ve "uyumlu" sözlüğü, boru hattı veya taban çizgileri değiştirilemez; yalnız olumlu çıkan substrat, eşik veya alt küme öne çıkarılamaz; yeni bir duyarlılık analizi eklenip birincil sonucun yerine geçirilemez. Sapma gerekirse bu dosyaya dokunulmadan `SAPMA_AmiE_*.md` dosyasına, gerekçe ve zamanla yazılır. Yeni bir çözüm denenecekse bu dosyaya dokunmadan yeni bir kilit dosyasıyla ve "keşif" etiketiyle denenir. Eski panel sonuç dosyalarındaki (bölüm 4) AmiE satırlarına, skorlama bitmeden bakılmaz.
