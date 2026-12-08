# Taze enzim doğrulama ölçütleri (hafif kilit): SHP2/PTPN11 (birincil) ve TEV proteaz (ikincil, YALNIZ İÇ KULLANIM) üzerinde dondurulmuş zs_rank sınaması ve konum-öncelikli iki turlu strateji

Yazıldığı tarih: 2026-12-08. Bu belge, SHP2 ve TEV için hiçbir zs_rank, LLR ya da başka model skoru hesaplanmadan, açılmadan ve görülmeden ÖNCE yazılır. SHA-256 özeti `KRITERLER_FRESH_2026-12-08.sha256` dosyasındadır. Belge sonradan düzenlenmez; sapma gerekirse ayrı bir `SAPMA_FRESH_*.md` dosyasına, gerekçe ve zamanla yazılır. Sonuçlar "keşif (taze enzim, ileriye dönük kilit)" etiketiyle raporlanır. Bu belge ekip içi mühendislik protokolüdür; yarışma raporu metni, araştırma planı, özgünlük ya da sonuç cümlesi değildir. Önceki kilitler (galaktoz oksidaz, AmiE, H4) aynen geçerli kalır; bu belge onların yerine geçmez.

## 0. Bu kilidin yazıldığı anda bilinenler ve bilinmeyenler (dürüstlük kaydı)

Görülenler (yalnız etiket tarafı ve yapı tarafı, hiçbiri model çıktısı değil):

* SHP2 ve TEV etiket tablolarının dağılımları: zenginleşme ya da log10 okuma değerleri, tekrar sayıları ve standart sapmaları, WT barcode değişkenliği, eşik alternatiflerine göre iyileştirici sayıları, konum başına dağılımlar, bölge sayımları (SH2-1, SH2-2, PTP), konum içi korelasyon (ICC), FL ile PTP arasındaki etiket-etiket korelasyonu, TEV'de üç okuma arasındaki etiket-etiket korelasyonları ve iyileştirici kesişimleri. N1 raporu (`N1_RAPOR.md`) ve iki `VERI_NOTU.md` dosyası aynı sayımların bir kısmını zaten vermişti.
* Bu kilidin hazırlığında yeniden sayılanlar: bölüm 3'teki tüm sayılar (`D:\ISEF2\mcrc_v10\fresh_etiket_sayimlari.py`, çıktı `fresh\hazirlik_sayimlar.json`). Eşik alternatifleri (SHP2: 0,10 / 0,15 / 0,20 / 0,30 ham ve alt-güven-sınırlı sürümler; TEV: üç okuma, 2 kat, WT standart sapmasının 3 katı, hata-dahil z) sayıları görülerek karşılaştırıldı ve bölüm 3'teki seçim bu sayılar görüldükten SONRA, ama hiçbir model skoru görülmeden yapıldı. Yani seçimler etiket dağılımına karşı serbestti; modele karşı değildi.
* Yapı tarafı: AF-Q06124-F1 dosyasının pLDDT dağılımı, UniProt Q06124 kaydındaki alan sınırları, AlphaFold modelinde D61 ile C459 arasındaki CA uzaklığı (8,4 Å) ve N-SH2 ile PTP arasındaki CA temas sayısı (8 Å altında 49 çift, C-SH2 ile PTP arasında 0); PDB 1LVM, 1LVB, 1Q31 dosyalarının zincir, numara ve dizi uyumu; dondurulmuş boru hattının model öncesi yapı adımlarının (`features.get_structure`, `load_af`, `map_positions`, `_slice_pdb`, `load_struct`) bu girdilerle çalışıp çalışmadığı (çalıştı; bölüm 5). Hiçbir dil modeli yüklenmedi.

Görülmeyenler ve yapılmayanlar:

* Hiçbir LLR, zs_rank, SaProt/ESM-2/ESM-1v çıktısı, hiçbir etiket-skor ilişkisi (AUROC, Spearman, zenginleşme, ilk-26) hesaplanmadı. Skorlama kodu bu enzimler için çalıştırılmadı.
* MCR-C etiketlerine (5 bilinen iyileştirici, 7 kombinasyon, yaklaşık 8 ölü varyant) dokunulmadı. MCR-1/colistin/EptA araması yapılmadı.
* Ekibin eski panel sonuç tablolarında SHP2 ya da TEV satırlarına bakılmadı (N1 yalnız dizi düzeyinde seen denetimi yaptı).
* H4 keşif sonucu ve sim_h4.py kodu okundu (bölüm 7'nin dayanağı); kod çalıştırılmadı.

## 1. Soru

(a) Dondurulmuş hazır skor zs_rank, ekibin keşif manzaralarında hiç kullanılmamış iki yeni enzimin (SHP2 ve TEV) yoğun tekli ikame manzaralarında, gürültüyü aşan iyileştiricileri rastgeleden daha iyi sıraladı mı?

(b) H4 keşif simülasyonunda "ölü değil" kalan tek strateji olan S2 (konum-öncelikli iki turlu strateji; S0'a göre farkın alt sınırı hiçbir hücrede sıfırın üstüne çıkmamıştı), taze bir enzimde, aynı bütçelerle ve aynı kuralla, tüm bütçeyi zs_rank ile açgözlü harcamaya (S0) göre daha fazla iyileştirici buldu mu? Bu bir ileriye dönük sınamadır; etiketler bir kez açılır.

Her iki soru tek bir enzimde (SHP2) ve tek bir kümede sorulur. TEV, aynı kurallarla, ikincil ve yalnız iç kullanımdır (bölüm 8). Seçilim türü okumalar kinetik ölçüm değildir (bölüm 12).

## 2. Dondurulan boru hattı (tek geçiş, ayar yok)

* Kod: `D:\ISEF2\mcrc_repo`, commit `85a0cd7` (mcrc_tool 0.2.1), DEĞİŞTİRİLMEZ (hazırlık sonunda `git status` temiz). Skor: `zs_rank` = SaProt (`westlake-repl/SaProt_650M_AF2`), ESM-2 650M (`facebook/esm2_t33_650M_UR50D`) ve ESM-1v (`facebook/esm1v_t33_650M_UR90S_1`) maskeli marjinal LLR'lerinin, ölçülmüş varyant kümesi içindeki sıra toplamı (`models.zs_rank_score`: üç `rankdata` toplamı, ortalama sıra, büyük = iyi). Aynı yerel ağırlıklar (`D:\AI\.cache\huggingface`).
* Filtre yok: yakınlık, düşük pLDDT süzgeci (SaProt'ta pLDDT < 70 için yapı jetonunun '#' ile maskelenmesi aracın varsayılanıdır ve korunur; varyant dışlamaz), konum başına sınır, kararlılık kolu, güvenlik süzgeci, ProteinMPNN, GP-UCB, aktivite kolu KULLANILMAZ. Boru hattında hiçbir parametre, eşik ya da kural bu sınamanın sonucuna göre değiştirilmez. H1, H2, H3, H6, H7, H8 ve benzeri yeni yöntem hipotezleri bu kilidin KAPSAMI DIŞINDADIR; bu kilit yalnız dondurulmuş zs_rank'in ve H4/S2 menüsünün sınanmasıdır.
* Skorlanan dizi ve bölge (bölüm 5'te ayrıntı): SHP2 için UniProt Q06124'ün tam 593 aa dizisi, bölge [1,593], ofset 0, yapı AF-Q06124-F1 (AlphaFold DB, model sürümü 6). TEV için veri WT dizisinin ilk 221 harfi, bölge [1,221], ofset 0, yapı PDB 1LVM zincir A (bölüm 5.2).
* LLR'ler her enzim için bir kez, olası tüm 19 ikame üzerinden hesaplanır; `zs_rank` ve tek-model sıraları HER OKUMANIN KENDİ ölçülmüş havuzu içinde yeniden sıralanarak hesaplanır ("zs_rank ölçülmüş varyant kümesi içinde"). Beraberlikler ortalama sırayla bırakılır (yarım tamsayılar).
* Karşılaştırma tabanları (aynı havuzda, aynı ölçülerle, betimsel; tabanlara karşı çıkarımsal test yapılmaz): rastgele (analitik), BLOSUM62, SaProt LLR, ESM-2 LLR, ESM-1v LLR (tek tek sıralar), konum-ortalama zs (her varyantın zs_rank'inin kendi konumundaki havuz ortalaması; H1'in en basit biçimi, ayarsız), aynı mutant amino asit bileşimini koruyan rastgele (mutant harfi etiketlerinin havuz içinde karıştırıldığı 1000 permütasyonun ortalama ölçüsü; seed crc32("FRESH-2026-12-08:<ad>:bilesim")).

## 3. Etiketler, havuzlar, iyileştirici tanımları, skor-bağımsız sayımlar

### 3.1 SHP2 (PTPN11, UniProt Q06124, PTN11_HUMAN, 593 aa)

Kaynak: Nature Communications 2025, doi:10.1038/s41467-025-60641-4; Kaynak Veri dosyası `41467_2025_60641_MOESM8_ESM.xlsx`; yerel temizlenmiş tablolar `D:\ISEF2\Plan\Plan_v10\newenz\SHP2_DMS\SHP2_FL_cSrcKD_enrichment_clean.csv` (sha256 099bea1b030a44ab06bc32316efb628c64b726b036c8265db517e27b4bdae504) ve `SHP2_PTP_vSrcFL_enrichment_clean.csv` (sha256 83420d7d50648aaac1932efe1f77288a89da71bbdccefe26d6e2f00a027adaf8). Veri notlarına göre ölçüm, SHP2 varyantının Src tirozin kinazıyla birlikte mayada ifade edildiği, büyümenin SHP2 fosfataz etkinliğine bağlandığı bir seçilimdir; skor WT'ye göre zenginleşmedir (0 = WT, negatif = kayıp, pozitif = kazanç). Yapı kümeleri (veri notlarındaki gibi, makaleden ayrıca doğrulanmadı): (FL) tam uzunluk SHP2 (konum 1-593, 15 karo) ile c-Src kinaz alanı birlikte, 2 ile 4 tekrar; (PTP) yalnız PTP alanı (konum 243-531, 7 karo) ile v-Src tam uzunluk birlikte, çoğunlukla 2 tekrar.

**Satır türleri.** Her tabloda konum başına bir WT yer tutucu (MUT = WT harfi, zenginleşme tam olarak 0, ölçüm DEĞİL), bir durdurma satırı (`stop`) ve missense satırları vardır. Havuz = WT harfinden farklı tek harfli standart amino asite sahip, zenginleşmesi sayısal olan missense satırları (WT yer tutucular ve durdurmalar dışlanır). `Mutation` etiketleri havuzda benzersizdir (tekrar yok). Başlangıç Met (konum 1) ve uç bölgeler dışlanmaz.

**FL ve PTP bir küme midir.** Karar: İKİ OKUMA, TEK KÜME, TEK BAĞIMSIZ KANIT BİRİMİ (bağımsız enzim sayısı = 1). Gerekçe (etiket-etiket, model yok): aynı protein ve aynı seçilim ilkesi; PTP konumları (243-531) FL konum aralığının alt kümesidir; ortak 5.240 varyantta etiketler orta düzeyde ilişkilidir (Spearman 0,44) ve ortak iyileştirici sayısı sınırlıdır (FL 172, PTP 277, ikisinde birden 23; iyileştirici konumlar FL için PTP aralığında 39, PTP için 66, kesişim 16); yani iki okuma ne özdeştir ne bağımsızdır. FL BİRİNCİL okumadır (593 konum, tam uzunluk, düzenleyici alanlar dahil). PTP aynı kümenin ikinci okumasıdır; karar kuralına GİRMEZ, betimsel raporlanır, FL ile havuzlanmaz.

**İyileştirici tanımları (SABİT).**

* KARAR tanımı (gürültüyü aşan, "sıkı"): `imp_strict` = tekrar sayısı n >= 2 VE (ortalama zenginleşme - 2 x stdev / karekök(n)) > 0,15. Gerekçe: veri notundaki ortanca tekrar standart sapması 0,018'dir; ham eşik 0,15 bunun yaklaşık 8 katıdır, yani gürültüyü zaten aşar; ancak tekrarları birbiriyle uyuşmayan (özellikle n = 2 ile) varyantlar ve n = 1 varyantlar (FL'de 90, PTP'de 265; bunların ham iyileştiricileri 3 ve 5) "gürültüyü aşan" sayılamaz. Ölçüm gürültüsü için bağımsız bir sinonim tabanı yoktur (WT yer tutucular ve sinonim satırlar tam 0 olarak yazılmıştır; durdurma satırları gürültü tabanı değildir). n = 1 varyantlar havuzda KALIR ve iyileştirici sayılmaz. Karar bu tanıma bağlanmasının nedeni: ham eşiğin hemen üstündeki, tekrarları tutarsız varyantların kanıtın büyük kısmını oluşturması riski (`NEDEN_ANALIZI.md` bölüm 3, madde 1), ve K = 492 olduğu için tanımın yeterince güçlü olması (N1 asgari ölçütü olan 15'in çok üstünde).
* HAM tanım (karar dışı, yan yana raporlanır): `imp_raw` = ortalama zenginleşme > 0,15 (N1 notundaki eşik; FL K = 656, PTP K = 334).
* GÜÇLÜ tanım (betimsel): `imp_strong` = ortalama zenginleşme > 0,30 (FL K = 148, PTP K = 154). "Sınırda" iyileştirici = ham olup sıkı olmayan varyantlar; "güçlü" ayrı sayılır.
* Eşik 0,15'in kendisi yazarların değil benim seçimimdir ve in vitro kcat/KM ile yalnız 17 yazar-seçimi varyantta (Spearman 0,94, etiket-etiket) desteklenir; bu destek eşiğin doğruluğu için yeterli değildir.
* Etiketli tolere (yalnız "tolere içi AUROC" için): `tol_lab` = zenginleşme >= -0,05 VE ham iyileştirici değil (FL 7.307, PTP 2.448 varyant). -0,05 değeri yaklaşık 3 ortanca standart sapmadır.

**Skor-bağımsız sayımlar (`fresh\hazirlik_sayimlar.json`).**

| | SHP2 FL (birincil) | SHP2 PTP (aynı küme, ikinci okuma) |
|---|---|---|
| Havuz n (ölçülmüş missense) | 10.899 | 5.282 |
| Konum sayısı; konum başına ölçülmüş ortanca / ortalama | 593; 19 / 18,4 | 289; 19 / 18,3 |
| KARAR K (sıkı) | 492 (taban oranı 0,0451) | 277 (0,0524) |
| Sıkı iyileştirici içeren konum; ters Simpson (etkin konum) | 107; 48,1 | 66; 30,5 |
| Bir konumdaki en çok sıkı iyileştirici | 18 (konum 72 ve 76) | 19 (konum 432) |
| Ham K / konum | 656 / 145 | 334 / 85 |
| Güçlü K / konum | 148 / 29 | 154 / 33 |
| ICC (sıkı etiket) ve tasarım etkisi | 0,49; 9,6 | 0,43; 8,3 |
| Rastgele ilk-26 beklentisi | 1,174 | 1,363 |
| En yüksek mümkün EF (1 / taban oranı) | 22,2 | 19,1 |

FL sıkı iyileştiricilerin bölgelere dağılımı (UniProt Q06124 alan sınırları: SH2-1 6-102, SH2-2 112-216, PTP alanı 247-517): konum 1-5: 4 / 95 ölçülmüş; SH2-1 (6-102): 286 / 1.783; bağlayıcı 103-111: 4 / 161; SH2-2 (112-216): 18 / 1.809; bağlayıcı 217-246: 3 / 559; PTP (247-517): 172 / 5.086; kuyruk 518-593: 5 / 1.406 (toplam 492). İlk 15 konumda 28 / 285, son 15 konumda (579-593) 0 / 278. PTP okumasında sıkı iyileştiricilerin 267'si PTP alanında (4.949 ölçülmüş), 10'u 518-531'dedir. Bu bölge sayıları betimseldir; mekanizma iddiası içermez.

### 3.2 TEV proteaz (NIa-Pro, UniProt P04517, GROQ-seq) YALNIZ İÇ KULLANIM

Kaynak: Zenodo doi:10.5281/zenodo.19713341 (v1.1.0), `TEV_Pilot_SSVL_EP_output_v1.1.csv` (sha256 5280aaf88ddf6d543e4c1ed22e16a42e6bc8d694b300840e767617eeae62a187), veri WT dizisi `WT_from_dataset.fasta` (236 aa, sha256 5929ea80b2f35496436264bf7876b5e032a8abd7694b8de8dd14be64a4a577ff; 219. konumda V; UniProt'ta S). Lisans durumu ve kullanım sınırı bölüm 8'dedir.

**Havuz.** Tek amino asit değişikliği olan (`goi_amino_mutations` = 1), indel olmayan, mutant harfi standart amino asit olan satırlar: 3.905 missense (SSVL 3.733, EP 172; 236 konum). N1 raporundaki 3.937 sayısı 32 durdurma (`*`) tekilini de içeriyordu; durdurmalar bu kilitte havuza girmez (belirsizlik giderme notu: tek farklı sayı budur). Skorlama bölgesi [1,221] olduğundan (bölüm 5.2) DEĞERLENDİRME HAVUZU = konum 1-221 missense'leri: n = 3.664 (222-236'daki 241 varyant, bunların 1'i iyileştirici, dışlanır; bu bir yapı kısıtıdır, etikete bakılarak yapılmış bir seçim değildir).

**Birincil okuma (tek, SABİT): `log_ec50_prot_Sal25`** (küçük değer = yüksek etkinlik). Gerekçe (yalnız etiket tarafı): üç okuma arasında WT barcode değişkenliğine göre en geniş dinamik aralığa sahip (standart sapma / WT standart sapması: Sal25 14,1; Sal10 8,0; S12 3,2) ve en çok iyileştiriciye (30; Sal10 24; S12 23) sahip olan; Sal10 ile iyileştirici kesişimi 18 (S12 ile kesişimler 2 ve 4); üç okumanın tüm varyantlardaki Spearman'ı 0,88 / 0,88 / 0,96. `log_ec50_prot_Sal10` ve `log_dhfr_S12` AYNI kümenin ek okumalarıdır: betimsel raporlanır, karar dışıdır, ayrı kanıt birimi değildir.

**WT başvurusu.** Varyantın kütüphanesine göre birleştirilmiş WT satırı: SSVL için `wt_aminos_SSVL` (Sal25 = 2,766), EP için `wt_aminos_EP` (2,703). WT barcode standart sapması (20 tekil WT barcode): Sal25 için 0,1034 log10 (Sal10 0,0979; S12 0,1043).

**İyileştirici tanımı (KARAR, SABİT).** `imp2x` = (WT başvurusu - varyantın Sal25 değeri) >= log10(2) = 0,3010, yani WT'den en az iki kat daha etkin. Bu fark WT barcode standart sapmasının 2,9 katıdır; yani `NEDEN_ANALIZI.md` bölüm 3 madde 1'in "WT replikat SD'sinin 2-3 katı" ölçütünü karşılar. Hata-dahil sıkı tanım `imp2x_z3` = `imp2x` VE z = fark / karekök(varyant `_err`^2 + WT SD^2) >= 3 yalnız 7 varyant bırakır (ortanca varyant hatası 0,59 olup 2 kat eşiğinden (0,30) büyüktür; yani çoğu varyantın bireysel hatası iki katlık bir farkı sertifikalamaya yetmez). K = 7 asgari 15 ölçütünün altında olduğundan karar bu tanıma bağlanamaz; yalnız betimsel raporlanır. (Bu, SHP2'den farklı bir karar tanımı değil, aynı ilkenin uygulanışıdır: karar, K >= 15 olan en sıkı gürültü-bilinçli tanıma bağlanır.)

**Skor-bağımsız sayımlar (bölge [1,221], Sal25, `imp2x`).** n = 3.664; K = 29; iyileştirici içeren konum 15 (konum 49: 8 iyileştirici, 177: 4, 176: 2, 203: 2, 210: 2, 211: 2, ...); ters Simpson 8,0; taban oranı 0,00791; rastgele ilk-26 beklentisi 0,206; en yüksek mümkün EF 126; ICC 0,15, tasarım etkisi 3,4. Tam 236 konumda (karar dışı) K = 30, 16 konum. Etiketli tolere (`tol_lab` = fark > -log10(2) ve iyileştirici değil): 1.051. İlk 15 konumda 0 / 260 iyileştirici, 207-221'de 4 / 237. Konum başına ölçülmüş ortanca 17. Sıkı hata-dahil sayı (z >= 3): K = 7.

## 4. Görülmüşlük (dürüst durum; bu bir "hiç görülmemiş enzim" doğrulaması DEĞİLDİR)

* Dizi düzeyinde: SHP2 Q06124 dizisi ekibin 22.544 dizilik görülmüş havuzunda aynen bulunur (EnzyExtractDB, EnzyArena, MCKcat kayıtları; kural isabeti 52); TEV veri WT dizisi havuzdaki dizilerle %99,2 özdeştir (EnzyExtractDB, MCKcat; kural isabeti 5). İkisi de ekibin 193 keşif-paneli enziminde, dokuz adlandırılmış keşif enziminde ve ProteinGym hedeflerinde kimlik >= 0,30, kapsama >= 0,50, E <= 1e-5 kuralıyla kümelenmez (N1, `newenz\_seen_check\`). Tek uyarı: SHP2 SH2 alanları ProteinGym ANCSZ_Hobbs_2022 (Syk/ZAP-70) ile yalnız E düzeyinde uzak ilişkilidir (E 1,6e-14, kapsama 0,30; kural dışı).
* Etiket düzeyinde: bu iki enzimin etiketleri ekip tarafından hiçbir model, ayar ya da karar için kullanılmadı. Etiket dağılımları bu kilidin hazırlığında görüldü (bölüm 0).
* Dil modelleri SHP2 ve TEV dizilerini ya da homologlarını ön eğitimde (UniRef, AlphaFold yapıları) büyük olasılıkla görmüştür; etiketleri görmüş olmaları beklenmez ama kanıtlanamaz. Makale metinlerinin (SHP2 özeti, TEV bioRxiv) model eğitiminde bulunup bulunmadığı bilinmez.
* Zs_rank eğitimsizdir; "seen" havuzu bu yüzden yalnız zayıf bir endişedir (N1). Ekibin tasarım kararlarından (üç modelin seçimi, sıra toplamı) hiçbiri bu iki enzimin etiketlerine bakılarak verilmedi.
* Sonuç: "bu iki enzimin etiketleri ekip tarafından hiç kullanılmadı" doğru cümledir. "Enzim hiç görülmedi", "dizi hiç görülmedi" cümleleri DOĞRU DEĞİLDİR ve rapora yazılamaz.

## 5. Yapı girdisi, numaralama ve skorlanabilirlik (dondurulmuş boru hattı DEĞİŞTİRİLMEDEN)

### 5.1 SHP2

* Numaralama: veri numaralaması UniProt Q06124 ile aynıdır (ofset 0); iki tablodaki 18.522 satırın WT harfi UniProt dizisiyle 18.522 / 18.522 uyumludur (N1). Skorlama dizisi UniProt'tan alınan tam 593 aa dizisidir (yerel kopya `newenz\_seen_check\Q06124.fasta`; `fresh\yapi\UNIPROT_Q06124\Q06124.json` ile aynı).
* Yapı: AF-Q06124-F1, AlphaFold DB model sürümü 6 (2025-08-01), `fresh\yapi\AF_Q06124\AF-Q06124-F1-model.pdb` (sha256 e9a415cf3a3c2c40c253e2b97d81f022d6c9f4d3ec31959a33fdb4131a32debc). Skorlama adımı bu dosyayı, aracın `fetch_af` işlevinin bulacağı yere (`<MCRC_WORK_ROOT>\data\af\Q06124.pdb`) AĞ KULLANMADAN yerleştirir; böylece indirilen sürüm kayabilemez. AlphaFold dizisi UniProt ile aynıdır (593 / 593), ortalama pLDDT 85,9, pLDDT < 70 olan 88 kalıntı (segmentler 1-2, 108, 155-164, 236-244, 314-323, 538-593); bunlarda SaProt yapı jetonu '#' olur (araç varsayılanı). Model, otoinhibe (kapalı) durumla uyumlu görünür (D61-C459 CA uzaklığı 8,4 Å; N-SH2 ile PTP arasında 8 Å altında 49 CA çifti; SH2-2 ile PTP arasında 0). Bu bir yapı gerçeğidir ve tek konformasyonlu modelin yalnız bu durumu temsil ettiği bilinir; başka bir konformasyon denenmez ve bu tek model ayar parametresi değildir.
* Model öncesi adımlar bu girdilerle denendi (kod değiştirilmeden; `fresh\yapi\yapi_hazirla.json`): `map_positions` kimlik 1,00, 593 konumun tamamı eşlendi, kesit dizisi bölge dizisiyle aynı (uyuşmazlık 0), `load_struct` ve 3Di dizisi 593 uzunlukta. ESM sınırı 1.022 aa; 593 aa uygundur.
* PTP-izole duyarlılık skorlaması (betimsel): bölge [243,531] (289 aa, AlphaFold modelinin kesiti, 12 kalıntıda pLDDT < 70, ortalama pLDDT 93,6; model öncesi adımlar denendi, uyuşmazlık 0). PTP okumasının inşa edilen yapıya (yalnız PTP alanı) daha uygun skoru budur. Birincil PTP skorlaması FL bağlamındaki LLR'lerdir (aynı tablodan 243-531 alt kümesi); izole skorlama yalnız duyarlılık satırıdır ve hiçbir kuralı etkilemez.
* Kinaz ortağı (c-Src kinaz alanı ya da v-Src) modellenmez; yalnız SHP2 dizisi ve yapısı skorlanır. Bu bir sınırdır (bölüm 12).

### 5.2 TEV (AlphaFold DB'de P04517 için kayıt yoktur; poliprotein 3.144 aa)

* Yapı: PDB 1LVM zincir A (1,80 Å; "katalitik olarak aktif TEV proteazı, ürün peptidiyle kompleks"; kalıntılar 1-221 ve etiket kalıntıları -8..0; `DBREF` 1LVM A 1-221 = UniProt P04517 2038-2258, yani kalıntı numarası = veri numarası; mühendislik mutasyonu S219D). 1LVB (C151A, 2,20 Å; 1-7 ve altı iç kalıntı eksik, SeMet kalıntıları nedeniyle `load_af` ham dosyada KeyError verir) ve 1Q31 (C151A, 2,70 Å; veri WT'siyle kapsam 221 / 236, 1-3 ve 223-234 eksik, yapı numaraları 4-242 arasında olup aynı numaralamayla uyumludur ama kalıntıların bir kısmı (223-234) eksik ve C ucunda veri dizisinde bulunmayan ek kalıntılar vardır, ham dosyada B-faktörü >= 70 oranı %45) ELENDİ. Seçim kuralı (yalnız yapı tarafı, skor görülmeden): veri WT'sini en az uyuşmazlıkla ve en tam kapsayan, numarası veri numarasıyla eşleşen, `load_af` ile ham dosyada çalışan en yüksek çözünürlüklü yapı: 1LVM A (kapsam 221 / 236, uyuşmazlık 1: konum 219'da yapıda D, veri WT'sinde V). Yedek yapı yoktur; 1LVM kullanılamazsa TEV skorlaması YAPILMAZ ve SAPMA_FRESH'e yazılır (başka yapıya geçilmez).
* Dönüşüm (A_score.py'deki GOase ebeveyni yaklaşımının aynısı): (i) 1LVM dosyasından yalnız zincir A, yalnız standart ATOM kalıntıları (CA'sı olan) yazılır (`fresh\yapi\TEV_1LVM_A_sahte_plddt.pdb`, sha256 e3a4e868211ee5e8851a78131ecd1c3a581a55027a6978231302328a077f3062); (ii) B-faktörü sütunu, çözünmüş her kalıntı için SAHTE pLDDT = 100,0 yapılır (kristal B-faktörleri 70'in altında kalır ve değiştirilmezse araç tüm yapı jetonlarını '#' ile maskeleyip SaProt'u yalnız dizi modeline çevirirdi; bu bir uygunluk bulgusudur, ayar değildir); (iii) `features.load_struct` sarmalayıcısı, yapıdan gelen kalıntı harflerini veri WT harfleriyle değiştirir (yalnız konum 219: D yerine V); 3Di jetonları 1LVM'den gelir, kalıntı harfleri veri WT'sinden. Bu bir sarmalayıcıdır; dondurulmuş kod dosyaları değişmez.
* Skorlama dizisi: veri WT dizisinin ilk 221 harfi (UniProt'a göre S219V farkı veri dizisinde korunur), bölge [1,221], ofset 0, `uniprot` = yok (UniProt numaralaması veri numaralamasından 2037 kayık olduğundan aktif bölge eşlemesi yanlış olurdu; G_mech skoru zs_rank'a girmez), yapı kaynağı = yükleme. Model öncesi adımlar bu girdilerle denendi: `map_positions` tam eşleme, 221 konumun tamamı yapıda, kesit dizisi bölge dizisiyle eşit (sarmalayıcı sonrası uyuşmazlık 0), 221 kalıntının hepsinde sahte pLDDT >= 70. Tam 236 aa dizisi ve [1,236] bölgesi `map_positions` kimlik eşiğine (0,95) takılır (kimlik 0,93); bu yüzden bölge [1,221]'dir.
* Sonuç ve bedeli: konum 222-236 (15 konum, 241 varyant) yapı eksikliği nedeniyle skorlanmaz ve TEV değerlendirme havuzundan çıkar; ESM-2 ve ESM-1v de yalnız 221 kalıntılık dizi bağlamını görür. Yapı, ürün peptidiyle kompleks ve S219D içeren bir kristaldir; veri WT'si S219V'dir.

### 5.3 Hesaplama aygıtı ve tutarlılık

Dondurulmuş kod `device="cuda"` varsayılanıyla yazılmıştır ve keşif manzaraları (AmiE, GOase) bu varsayılanla (GPU, float16) skorlanmıştır. Bu çalışma ortamında GPU kullanımı bildirilmediğinden skorlama adımı CPU yolunu da hazırlamalıdır: `features.load_model` ve `features.masked_logprobs` için `device="cpu"` ile `functools.partial`, `features._saprot` için aynı mantığın CPU (float32) sürümü (sarmalayıcı; dondurulmuş dosya değişmez). Aygıt seçimi sonucu değiştirmez ama LLR değerleri küçük sayısal fark gösterebilir. Kural: SHP2 ve TEV AYNI aygıt yoluyla skorlanır; kullanılan yol, sürümler, süre, bellek `SAPMA_FRESH_skor.md` içinde yazılır; GPU kullanılabilirse tercih edilen yol GPU / float16'dır (keşif skorlarıyla aynı).

## 6. Ölçütler: (a) dondurulmuş zs_rank sınaması

Birim: SHP2 FL, sıkı tanım (bölüm 3.1), n = 10.899, K = 492. Tek bağımsız kanıt birimi (tek enzim, tek küme). Enzimler arası genelleme ya da küme bootstrap'ı bu veriden çıkarılmaz.

### 6.1 Birincil ölçüler (karar bunlara bağlıdır)

* **T1, ilk-26.** zs_rank'e göre ilk 26 varyantta bulunan iyileştirici sayısı. Rastgele beklenti 26·K/n = 1,174; EF26 = (bulunan / 26) / (K / n); tek yönlü hipergeometrik p = P(X >= bulunan | n, K, 26). Ek olarak aynı ölçüler ilk %1 için (k = ceil(0,01 n) = 109); ilk %1 betimseldir ve Holm ailesine girmez.
* **T2, AUROC.** İyileştirici (sıkı) ile havuzdaki diğer tüm varyantlar arasında AUROC (Mann-Whitney sıra formülü, beraberlikte ortalama sıra), nokta tahmini ve KONUM-bootstrap %95 güven aralığı (593 konum yerine koymalı çekilir, 2000 tekrar, yüzdelik aralığı, seed crc32("FRESH-2026-12-08:aucboot:SHP2_FL"); zs_rank bootstrap içinde yeniden hesaplanmaz).
* **Konum-blok permütasyonu (kümelenme güvencesi).** Hipergeometrik p, varyantları bağımsız değiştirilebilir sayar ve konum kümelenmesi (ICC 0,49, tasarım etkisi 9,6) nedeniyle iyimserdir. Bu yüzden hem T1 hem T2 için konum-blok permütasyon p'si hesaplanır: B = 10.000 permütasyon, her birinde konum başına iyileştirici sayıları çoklu kümesi korunarak etiketler yeniden dağıtılır (sayılar büyükten küçüğe sırayla işlenir; her sayı için henüz kullanılmamış, ölçülmüş varyant sayısı o sayıdan az olmayan konumlar arasından rastgele bir konum seçilir; konum içinde o sayıda varyant rastgele iyileştirici yapılır); istatistik (T1 için bulunan sayı, T2 için AUROC) her permütasyonda aynı skorla yeniden hesaplanır; p_perm = (1 + #{null >= gözlenen}) / (B + 1); seed crc32("FRESH-2026-12-08:perm:SHP2_FL").
* **Beraberlik kuralı (önceden sabit, AmiE kilidiyle aynı).** k. sıradaki beraberlik grubunda seçim eşit olasılıklı rastgele kabul edilir; "bulunan" değer bu rastgele seçim altındaki BEKLENEN iyileştirici sayısıdır; hipergeometrik p, beraberlik dağılımı üzerinden beklenen (tam karışım) p'dir; permütasyon null'unda aynı beklenen-sayı işlevi kullanılır; Monte Carlo ile beraberlik kırılmaz. AUROC'ta beraberlik ortalama sıra ile işlenir. Beraberliği etiketle ya da başka bir skorla kırmak YASAKTIR.

### 6.2 Çoklu karşılaştırma (sabit)

Birincil aile m = 2: T1 ve T2. p-değerleri: T1 için hipergeometrik p, T2 için T2'nin konum-blok permütasyon p'si. Holm, alfa = 0,05: p(1) <= p(2) için düzeltilmiş p(1) = min(1, 2 p(1)), düzeltilmiş p(2) = max(düzeltilmiş p(1), min(1, p(2))). İkincil ölçüler, duyarlılık analizleri, PTP, ham ve güçlü tanımlar, taban çizgileri ve tahminler betimseldir, düzeltilmez ve kararı etkilemez. Aileler arası (bölüm 6, bölüm 7, TEV) düzeltme yapılmaz; her biri ayrı soruyu yanıtlar ve ayrı raporlanır.

### 6.3 Geçme koşulları

* T1 GEÇER = EF26 >= 1,5 VE Holm düzeltmeli p < 0,05 VE T1'in konum-blok permütasyon p'si < 0,05 (düzeltmesiz).
* T2 GEÇER = AUROC nokta tahmini >= 0,55 VE Holm düzeltmeli permütasyon p < 0,05.
* TERS YÖN = AUROC'un konum-bootstrap %95 aralığının ÜST sınırı < 0,5.

### 6.4 İkincil (betimsel) ölçüler

İyileştiricilerin ortalama zs yüzdeliği; ilk-%10 geri çağırma; ilk 26'daki farklı konum sayısı ve bunlardan iyileştirici içerenlerin sayısı (etkin konum sayısı raporlanır); uç bölgede (konum 1-15 ve 579-593) olanların sayısı ve uç dışı yeniden hesap (H9); bölge katmanları (1-5, SH2-1 6-102, bağlayıcı, SH2-2 112-216, PTP 247-517, kuyruk) için ayrı AUROC; tolere içi AUROC iki tanımla (etiketli tolere `tol_lab` ile iyileştiriciler; ve etiketsiz tolere = havuzdaki zs_rank üst yarısı) ve ikisi aynı yöndeyse rapora "aynı yönde", değilse "farklı yönde" yazılır (`NEDEN_ANALIZI.md` bölüm 3 madde 5); ham tanım (K = 656) ve güçlü tanım (K = 148) için T1 ve T2; tekrar sayısı >= 2 alt kümesi; PTP okuması (kendi havuzu n = 5.282, K = 277; hem FL-bağlam hem izole skorlama); taban çizgileri (bölüm 2) aynı ölçülerle; Spearman (ek, betimsel). Hiçbirine ayrı p yorumu yapılmaz.

### 6.5 Güç ifadesi (yalnız etiketlere ve K/n'ye dayanır; modelin başarısı bilinmeden yazıldı; `hazirlik_sayimlar.json`)

* T1: p < 0,05 için en az 4 isabet (EF26 yaklaşık 3,4); Holm'daki en küçük p için (p < 0,025) en az 5 isabet (EF26 yaklaşık 4,3). Konum-kümelenmeli rastgele null altında (26 varyant = 13 konum x 2, ya da 7 konum x 4) gerekli isabet 5 ile 6'dır (p < 0,05: 5 / 5; p < 0,025: 5 / 6), ve rastgele seçimde 3 ya da daha fazla isabet olasılığı 0,13 ile 0,18'dir. Güç (gerçek isabet olasılığı = EF x K/n, iki terimli yaklaşık, kümelenme yok sayıldı, yani gerçek güç daha düşüktür): p < 0,05 için EF 2: 0,20; EF 3: 0,48; EF 5: 0,87; EF 8: 0,99; p < 0,025 için EF 2: 0,08; EF 3: 0,27; EF 5: 0,73; EF 8: 0,98. Yani T1 yalnız yaklaşık 5 kat ve üstü zenginleşmeyi güvenle yakalar; EF 2-3 civarında güç %8-48'dir.
* T2: AUROC için ICC 0,49 ve konum başına ortalama 18,4 varyant nedeniyle tasarım etkisi 9,6'dır (etkin örneklem yaklaşık 1.140 varyant). Bağımsız varsayımla AUROC standart hatası 0,0133, kümelenmeyle 0,0412; %80 güçle (tek yönlü 0,025) tespit edilebilen en küçük gerçek AUROC bağımsız varsayımla yaklaşık 0,537, KÜMELENMEYLE yaklaşık 0,615'tir. Yani gerçek AUROC 0,55 ile 0,60 arasındaysa bu test "uyum gösterilemedi" sonucu verebilir ve bu orta düzey bir sinyali DIŞLAMAZ.
* Yorum (önceden): "bu veride uyum gösterilemedi" etiketi çıkarsa, rapora zorunlu olarak "orta düzey zenginleşme (EF yaklaşık 3'e kadar) ve AUROC yaklaşık 0,60'a kadar dışlanmadı" cümlesi eklenir. Aksi yönde, "uyumlu" etiketi çıkarsa bu, zs_rank'in iyileştiricileri rastgeleden iyi sıraladığını söyler; nedenini (örneğin konum toleransı) söylemez ve söylenemez.
* Karşılaştırma için bağlam: AmiE kilidinde ACT ve PR için en küçük gözlenebilir AUROC 0,56-0,57 (bağımsız varsayımla) idi; burada kümelenmeli tasarım etkisi daha büyüktür.

## 7. Ölçütler: (b) konum-öncelikli iki turlu strateji (S2), yalnız SHP2 FL, bir kez

### 7.1 Çalıştırma kuralı (sabit)

Bu bölüm YALNIZ H4 keşif sonucu "H4 kandidat" ya da "belirsiz" ise çalıştırılır; keşif sonucu "H4 öldü" ise çalıştırılmaz. Bu kilidin yazıldığı anda H4 keşif sonucu "belirsiz"dir (`H4_RAPOR.md`, kilit SHA-256 66250e2f33af4207d8a93cd701680e2d58bc37b0b62d829ce7eb2ab2eb1ec965): S1 (c = 1) ve S1 (c = 2) ÖLÜ, S2 BELİRSİZ (nokta farklar AmiE birleşik +0,85 / +1,23 / -0,25 ve GOase +0,76 / +1,34 / +0,60; bütçe sırası 12-14 / 16-10 / 8-18; her alt %95 sınır sıfırın altında). Bu nedenle bölüm 7 çalıştırılır ve YALNIZ S2 karar stratejisidir; ölü ilan edilmiş S1 biçimleri karara girmez. (Kod, `sim_h4.py`, tüm stratejileri birlikte hesaplar ve değiştirilmez; S1c1, S1c2, S3 ve S1n1, S1n2, S2n sütunları raporda "karar dışı, betimsel" etiketiyle yer alır.)

### 7.2 Menü (H4 kilidinden AYNEN kopyalandı; değiştirilemez)

* Kod: `D:\ISEF2\mcrc_v10\sim_h4.py` (sha256 63858377d469e982fb85301ffac0aa88842c12ca38de456de286adc07d7415b8), DEĞİŞTİRİLMEDEN içe aktarılır (`simulate_group`, `boot_matrix`, `analyse_cells`, `analyse_pairs`); yalnız yeni bir yükleyici ve karar işlevi yazılır (H4 `main()` içindeki `verdict_for` mantığının tek-enzim karşılığı). Yükleyicinin ürettiği grup: tek okuma "SHP2_FL", `pos` = konum, `zs` = bölüm 2'deki zs_rank (SHP2 FL havuzu içinde), `variant`, `imps` = {"primary": `imp_strict`, "raw": `imp_raw`, "strong": `imp_strong`}.
* Havuz: her tekrarda konumların rastgele yüzde 50'si (`SUBFRAC` = 0,5; seçilen konumların tüm ölçülmüş varyantları); tüm stratejiler AYNI alt havuz ve AYNI eşitlik bozma vektörü üzerinde çalışır (eşleşmiş). Alt havuz 104 (= 4 x 26) varyanttan azsa tekrar atılır (kodun tanımlı kenar durumu).
* S0: bütün bütçe (k1 + k2) için zs_rank'e göre açgözlü; tur 1 = ilk k1, tur 2 = sonraki k2.
* S2 (konum-öncelikli): Konum tolerans skoru = o konumdaki varyantların alt havuz içi zs yüzdeliklerinin (yüzdelik = ortalama sıra / alt havuz boyutu) en yüksek üçünün ortalaması (3'ten az varyant varsa mevcutların ortalaması; en az 2 varyantı olmayan konum aday değildir). Tur 1 = skora göre en iyi k1/2 konum, her birinde zs'si en yüksek 2 ikame. Tur 2 = tur 1'de en az bir iyileştirici bulunan konumlardaki TEST EDİLMEMİŞ kardeşlerden, birleşik, zs'si en yüksek k2 tanesi (kardeş seçiminde konum başına sınır yok). Doldurma: kardeş sayısı k2'den azsa ya da hiç isabet yoksa, kalan yuvalar tolerans sırasında sıradaki kullanılmamış konumlara, her birinde en iyi 2 ikame ile, kalan yuva sayısında kesilerek verilir.
* Bütçeler (k1, k2): (12, 14), (16, 10), (8, 18) (toplam 26; karar kuralı bu üçüne uygulanır) ve duyarlılık olarak toplam 40 için (24, 16) (kurala girmez).
* Tekrar sayısı R = 200; bootstrap çekimi B = 2000 (konum bloğu, yerine koymalı); seed'ler crc32("FRESH-2026-12-08:sim:SHP2_FL") (simülasyon) ve crc32("FRESH-2026-12-08:boot:SHP2_FL") (bootstrap).
* Metrik: tur 2 sonunda kümülatif bulunan iyileştirici sayısı; eşleşmiş fark = S2 eksi S0 (aynı tekrarda); konum-bloğu bootstrap'ı seçimi yeniden çalıştırmaz (H4 ile aynı sınır), alt 95% sınır = 2,5 yüzdeliği. Raporlanacaklar H4 kilidi bölüm 4'teki gibi: ortalama bulunan, tur 1 ve tur 2 isabeti, P(tur 1'de en az 1 isabet), koşulsuz ve koşullu fark, kardeş yuvası isabet oranı, hazır kardeş sayısı, ayrıca betimsel olarak S2 eksi S2n (etiket geri bildirimi etkisi) ve S2 eksi S3.

### 7.3 Karar kuralı (H4 kilidinden AYNEN kopyalandı)

* S2, SHP2'de YARDIM EDER: üç bütçeden (12,14), (16,10), (8,18) en az ikisinde birincil eşleşmiş fark (koşulsuz, S2 eksi S0, KARAR tanımıyla) > 0 VE bootstrap alt 95% sınırı > 0.
* S2, SHP2'de ÖLÜDÜR: üç bütçeden en az ikisinde nokta tahmini fark <= 0.
* Aksi halde BELİRSİZ.
* "H4 kandidat" etiketi bu kilitten ÇIKMAZ: H4'ün kandidat kuralı iki yoğun enzimde (AmiE ve GOase) yardım gerektiriyordu; burada yalnız tek bir ileriye dönük enzim vardır. Sonuç cümlesi bölüm 11'deki sabit sözlükle verilir.

### 7.4 Güç ifadesi

H4 keşifte konum-bloğu bootstrap aralık yarı genişliği 26 yuvada yaklaşık 1,7-2,0 iyileştiriciydi ve S2 nokta farkları -0,25 ile +1,34 arasındaydı. SHP2 FL taban oranı (sıkı: 0,045; ham: 0,060) keşif manzaralarının aralığındadır (AmiE 0,014-0,078; GOase 0,039) ve 593 konum 341-352 konumdan fazladır; aralık genişliği benzer büyüklükte beklenir (skorlar görülmeden kesin hesaplanamaz). Bu nedenle tek bir enzimde +1 büyüklüğünde bir farkın alt sınırının sıfırın üstüne çıkması ZOR beklenir; en olası sonuç "belirsiz"dir ve bu bir başarısızlık değil, bu tasarımın gücünün yansımasıdır. "Ölü" sonucu gerçek bir kaybı ancak nokta tahmin iki bütçede <= 0 ise gösterir; bu da bir güven aralığı kanıtı değildir. SHP2'de iyileştiricilerin bölgesel yoğunluğu (SH2-1 bölgesinde ölçülmüş varyantların %16'sı sıkı iyileştirici, PTP'de %3,4, SH2-2'de %1,0) konum-öncelikli stratejiyi etkileyebilir; yönü bilinmez ve bir tahmin olarak yazılmaz.

## 8. TEV: ikincil, YALNIZ İÇ KULLANIM çalıştırması

* Aynı kurallar (bölüm 6 ve 7), şu belirtilmiş farklarla: KARAR tanımı `imp2x` (bölüm 3.2), havuz = konum 1-221 (n = 3.664, K = 29, 15 konum), birincil okuma Sal25, ilk %1 için k = ceil(0,01 x 3.664) = 37, ilk-26 için rastgele beklenti 0,206, seed etiketleri "TEV_Sal25" (örneğin crc32("FRESH-2026-12-08:perm:TEV_Sal25")). Holm ailesi TEV için ayrıdır (m = 2: T1 ve T2) ve SHP2 ile birleştirilmez. Bölüm 7 TEV havuzunda da çalıştırılır (alt havuz 104 varyanttan azsa tekrar atılır; TEV'de alt havuz yaklaşık 1.830 varyanttır).
* TEV güç ifadesi: T1 için p < 0,05 ve p < 0,025'in ikisinde de en az 2 isabet (EF26 yaklaşık 9,7); konum-kümelenmeli null altında 2 (p < 0,05) ve 3 (p < 0,025) isabet gerekir; rastgele seçimde en az 1 isabet olasılığı yaklaşık 0,16-0,18'dir. Güç: EF 3: 0,13; EF 5: 0,28; EF 8: 0,50 (iki terimli yaklaşık). T2 için tasarım etkisi 3,4, bağımsız varsayımla %80 güçle tespit edilebilen en küçük AUROC 0,65, kümelenmeyle 0,78'dir. Yani TEV sınaması yalnız çok büyük bir zenginleşmeyi (EF 8-10 ve üstü; AUROC 0,78 ve üstü) güvenle yakalar; "uyum gösterilemedi" sonucu orta düzey bir zenginleşmeyi DIŞLAMAZ. TEV'de bölüm 7 (S2) için de iyileştirici sayısı 29, konum sayısı 15 ve 50% alt havuzda yaklaşık 7-8 iyileştirici konum olduğundan tur 1'de hiç isabet bulunmama olasılığı yüksektir; en olası sonuç "belirsiz"dir ve tek başına bilgi taşımaz.
* **İÇ KULLANIM KURALI.** TEV sonuçları, ekip ve danışman Nedim Kurt, Align Foundation Veri Kullanım Anlaşması ile Zenodo kaydındaki CC BY 4.0 işareti arasındaki uyumsuzluğu çözene kadar, DIŞA DÖNÜK HİÇBİR BELGEDE (yarışma raporu, poster, sunum, özet, makale, GitHub, herhangi bir paylaşım) kullanılamaz, alıntılanamaz, özetlenemez, tablo ya da şekil olarak gösterilemez. Anlaşma, veriye dayanan makale ya da özet göndermeden önce Align'a inceleme hakkı (tam makale 30 gün, özet 10 gün) ve dağıtım yasağı getirir; veri ve doğrudan türevleri (bu kilidin `fresh\etiket\TEV_*.csv` dosyaları dahil) dağıtılmaz ve depoya konmaz. TEV sonuç raporu "İÇ KULLANIM, DIŞA AÇILAMAZ" başlığını taşır. TEV sonuçları SHP2'nin sonuç cümlesini değiştirmez ve onunla havuzlanmaz; iki enzimin aynı cümlede birlikte raporlandığı bir metin dış belgeye girmez.

## 9. Önceden yazılmış tahminler (sonradan gerekçe değil)

* **TAHMİN-1 (SHP2, yönlü).** SHP2-FL'de zs_rank'in iyileştirici AUROC'u (sıkı tanım) 0,55'in ALTINDA kalacak (nokta tahmin < 0,55); olası biçimi "iyileştiricilerin zararlıya benzer görünmesi" (AUROC 0,5'in altı) olabilir. Gerekçe (yazarların beyanı, burada ölçülmedi ve doğrulanmadı): bu veride etkinlik artışı büyük ölçüde otoinhibisyon gevşemesidir; kapalı (otoinhibe) konformasyonun arayüzünü dengesizleştiren ikameler doğallık ve yapı modeline göre "zararlı" görünebilir. Bu bir TAHMİNDİR, mekanizma iddiası değildir. "Tahmin tutuyor" = AUROC nokta tahmini < 0,55; "tahmin tutmadı" = >= 0,55. Hangi sonuç çıkarsa, "otoinhibisyon" ya da başka bir mekanizma cümlesi rapora YAZILMAZ; yalnız etiket sayımı olarak bölge dağılımı (bölüm 3.1) betimsel verilir.
* **TAHMİN-2 (iç kullanım karşılaştırması).** SHP2-FL AUROC nokta tahmini, TEV Sal25 AUROC nokta tahmininden düşük olacak. Yalnız iç raporda, TEV'in aralığı çok geniş olduğundan betimsel olarak yazılır ("tutuyor" = SHP2 nokta tahmini < TEV nokta tahmini).
* **TAHMİN-3 (H5, `NEDEN_ANALIZI.md` bölüm 4).** Seçilim türü iki okumanın en az birinde (SHP2-FL ya da TEV) tolere içi AUROC (etiketli tolere tanımıyla) 0,55'in üstünde olacak. Çürütme (H5 kuralı): her ikisinde de <= 0,55. "Tutuyor" = en az birinde > 0,55; "çürütüldü" = ikisinde de <= 0,55. TEV bileşeni iç kullanımdır; SHP2 bileşeni tek başına sonuçlansa bile iki bileşen birlikte yalnız iç raporda cümleye girer; dış belgede yalnız SHP2 yarısı yazılır.
* Tahminlerin hiçbiri karar kuralına girmez, bölüm 6'nın etiketini değiştirmez.

## 10. Duyarlılık analizleri (betimsel, sabit, karar etiketini değiştirmez)

Her biri aynı boru hattı, aynı beraberlik kuralı, aynı ölçüler; zs_rank her alt küme içinde yeniden sıralanır: (i) ham tanım (K = 656) ve güçlü tanım (K = 148); (ii) uç bölgeler (konum 1-15 ve 579-593) dışlanmış; (iii) tekrar sayısı >= 2 alt kümesi; (iv) FL bölge katmanları (SH2-1, SH2-2, PTP; her biri yalnız o bölgenin varyantları arasında); (v) PTP okuması (FL-bağlam ve izole skorlama); (vi) TEV için diğer iki okuma (S12, Sal10) ve hata-dahil sıkı tanım (K = 7); (vii) bölüm 7'de toplam 40 bütçesi (24, 16) ve ham/güçlü tanımlar; (viii) taban çizgileri. Birincil sonuç yerine geçirilemez.

## 11. Sabit etiket sözlüğü (sonuç cümleleri yalnız bunlardan seçilir)

**Bölüm 6 (SHP2-FL, sıkı tanım):**

1. T1 ve T2 ikisi de geçer: **"zs_rank, SHP2'de iyileştiricileri rastgeleden iyi sıraladı (iki birincil ölçüde); tek enzim, tek küme, seçilim türü okuma"**. Cümle, bağımsız kanıt biriminin bir olduğunu içermek zorundadır.
2. Yalnız T2 geçer: **"kısmi: yalnız AUROC; ilk-26 ölçüsünde uyum gösterilemedi"**.
3. Yalnız T1 geçer: **"kısmi: yalnız ilk-26; AUROC ölçüsünde uyum gösterilemedi"**.
4. Hiçbiri geçmez ve ters yön yoksa: **"bu veride uyum gösterilemedi"**; bölüm 6.5'teki güç notu ile birlikte ("orta düzey zenginleşme dışlanmadı").
5. TERS YÖN (AUROC %95 aralığının üst sınırı < 0,5): **"zs_rank, SHP2'de iyileştiricileri rastgeleden KÖTÜ sıraladı"**; bu etiket 1-4'ün yerine geçer ve nedeni (mekanizma) cümleye girmez.

**Bölüm 7 (S2, SHP2-FL):** **"S2, SHP2'de yardım eder (ileriye dönük tek enzimde, keşif sonucu yönünde; genelleme yok)"**, **"S2, SHP2'de ölü (iki bütçede nokta fark <= 0)"**, **"S2, SHP2'de belirsiz (yardım eder değil, ölü değil)"**.

**Tahminler (bölüm 9):** her biri için yalnız **"tahmin tutuyor"** ya da **"tahmin çürütüldü"** (TAHMİN-2 için "tutuyor" ya da "tutmadı").

**TEV:** aynı etiketler, başına **"[İÇ KULLANIM, dışa açılamaz]"** ve sonuna **"(TEV: K = 29, 15 konum; güç düşük)"** eklenerek.

**Genel cümle şablonu:** "SHP2-FL (sıkı tanım): <bölüm 6 etiketi>; AUROC = <değer> [<aralık>]; ilk-26: <bulunan> isabet (rastgele beklenti 1,17); <bölüm 7 etiketi>; <tahmin etiketleri>. Tek enzim, seçilim türü okuma, keşif (taze enzim, ileriye dönük kilit)." Etiketler yumuşatılarak ("kısmen", "eğilim", "umut verici") çoğaltılamaz.

**Yasak cümleler:** "yöntem doğrulandı", "genelleşir", "H4 kandidat", "MCR-C için kanıt", "kinetik iyileştirme", "otoinhibisyon nedeniyle" ya da başka bir mekanizma cümlesi, "hiç görülmemiş enzim".

## 12. Sınırlar (baştan yazılı)

* Seçilim türü okumalar. SHP2: maya büyümesine bağlı dolaylı okuma; iyileştirme yazarlara göre büyük ölçüde öz-engelleme (otoinhibisyon) gevşemesidir; bu fizyolojik aktivasyondur, kimyasal dönüşüm hızının artması (kcat) olmayabilir. 17 varyantın in vitro kcat/KM değeri ile etiket arasındaki korelasyon (0,94) yazar-seçimi varyantlara ve etiket-etiket ilişkiye dayanır. TEV: E. coli'de bölünmüş DHFR kesim devresi; ifade ve kararlılık etkisi etkinlikten ayrılmamıştır; kcat ya da KM değildir. Kanıt düzeyi B (N1).
* Tek enzim, tek küme. SHP2'nin FL ve PTP okumaları aynı kümedir; TEV ayrı bir enzimdir ama iç kullanımdır ve çok az iyileştiriciye sahiptir. Hiçbir sonuç enzimler arası genelleme kanıtı değildir.
* SHP2 iyileştiricileri konumlarda yoğun kümelenir (sıkı K = 492, 107 konum, ters Simpson 48; ICC 0,49); %58'i SH2-1 bölgesindedir. Hipergeometrik p iyimserdir; konum-bloğu permütasyonu ve bootstrap betimsel güvencedir. Bootstrap seçim kuralını yeniden çalıştırmaz.
* AUROC testi kümelenme nedeniyle yalnız yaklaşık 0,62 ve üstü AUROC'u güvenle yakalar; ilk-26 yalnız yaklaşık 5 kat ve üstü zenginleşmeyi yakalar (bölüm 6.5).
* Sıkı tanım ve eşik 0,15 benim seçimimdir (yazarlarda yoktur); etiket dağılımları görüldükten sonra, model görülmeden yazılmıştır. TEV'de birincil okuma (Sal25) etiket sayıları görülerek seçilmiştir. Bu seçimler eşik duyarlılığını açık bırakır; bölüm 10 duyarlılık satırlarıyla görünür kılınır.
* Yapı: SHP2 için tek bir AlphaFold modeli (kapalı konformasyonla uyumlu; pLDDT < 70 olan 88 kalıntıda yapı jetonu maskeli). TEV için 1LVM (ürün peptidiyle kompleks, S219D, 221 / 236 kalıntı; 222-236 skorlanmaz); kristal B-faktörleri yerine sahte pLDDT = 100 kullanılır; kalıntı harfi 219'da V'dir ama 3Di jetonu D219 ortamındandır. Kinaz ortağı modellenmez. SHP2 PTP okuması izole alan değil FL bağlamıyla skorlanır (izole skorlama duyarlılık satırıdır).
* Aygıt: GPU / float16 (keşifle aynı) ya da CPU / float32 (sarmalayıcı); küçük sayısal fark mümkündür (bölüm 5.3).
* Bu bir MCR-C kanıtı değildir; hidrolaz, NADPH ve SDR değildir; malonil-CoA redüktaz etiketleri açılmadı ve kullanılmadı.
* Simülasyonda (bölüm 7) her ölçülmüş varyant "test edilebilir"dir; gerçek laboratuvarda başarısız ölçüm, plaka etkisi, veto ve ölçüm gürültüsü vardır.

## 13. Lisans, dağıtım ve kayıt

* SHP2: makale CC BY-NC-ND 4.0 (ticari olmayan değerlendirme; değiştirilmiş ya da türetilmiş tablonun yeniden dağıtımı yok). `fresh\etiket\SHP2_*.csv` ve sonuç tabloları iç kullanımdır; GitHub'a konmaz, dışarı verilmez. Ham okumalar Dryad'de (CC0) ama indirilmedi.
* TEV: bölüm 8'deki İÇ KULLANIM kuralı. Dosyalar `fresh\etiket\TEV_*.csv` dahil dışarı verilmez. Zenodo kaydındaki CC BY 4.0 işareti ile ekli Align Veri Kullanım Anlaşması çelişir; ekip ve danışman kararı beklenir (support@alignbio.org sorulabilir).
* GitHub'a yükleme yapılmaz, laboratuvar listesi mühürlenmez, mevcut belgeler düzenlenmez.

## 14. Yasaklar (sonuç görüldükten sonra)

Aşağıdakiler DEĞİŞTİRİLEMEZ: iyileştirici tanımları (SHP2 sıkı tanım, 0,15, 2 x stdev / karekök(n), n >= 2; TEV 2 kat, Sal25, WT başvurusu), havuzlar (SHP2 missense, n = 1 varyantların havuzda kalması; TEV konum 1-221), FL'nin birincil, PTP'nin ikincil olması, yapı ve bölge seçimleri (SHP2 AF-Q06124-F1 [1,593]; TEV 1LVM A [1,221]), k (26 ve ceil(0,01 n)), beraberlik kuralı, Holm ailesi (m = 2), geçme koşulları (EF26 >= 1,5; AUROC >= 0,55; p eşikleri), permütasyon ve bootstrap tanımı, H4 menüsü (S0, S2, bütçeler, R, B, kural), etiket sözlüğü, tahminler. Yalnız olumlu çıkan okuma, eşik, bölge ya da alt küme öne çıkarılamaz; yeni bir duyarlılık analizi eklenip birincil sonucun yerine geçirilemez; "yanık" kuralı: etiketler yöntem sabitlendikten sonra bir kez açılır; bir ikinci yineleme (örneğin başka bir eşik, başka bir yapı, başka bir strateji) gerekirse o enzim KEŞİF verisi sayılır ve rapora öyle yazılır. Tahmin tutmazsa gerekçe üretilmez, tahmin çürütüldü olarak yazılır. TEV sonuçları dış belgeye alınamaz (bölüm 8). Sapma gerekirse bu dosyaya dokunulmadan `SAPMA_FRESH_*.md` dosyasına, gerekçe ve zamanla yazılır; sapma sonucu etiketleri yumuşatamaz. Skorlama adımında etiket dosyaları (`fresh\etiket\*havuz*.csv`, `TEV_havuz_*`) AÇILMAZ; yalnız `*_varyant_listesi*.csv` (etiketsiz) kullanılır. Etiketli dosyalar yalnız değerlendirme adımında, skorlar dondurulduktan ve SHA-256'ları kaydedildikten sonra bir kez açılır.

## 15. Kilitlenen girdiler ve kodlar (SHA-256)

* Veri: `SHP2_FL_cSrcKD_enrichment_clean.csv` 099bea1b030a44ab06bc32316efb628c64b726b036c8265db517e27b4bdae504; `SHP2_PTP_vSrcFL_enrichment_clean.csv` 83420d7d50648aaac1932efe1f77288a89da71bbdccefe26d6e2f00a027adaf8; `TEV_Pilot_SSVL_EP_output_v1.1.csv` 5280aaf88ddf6d543e4c1ed22e16a42e6bc8d694b300840e767617eeae62a187; `WT_from_dataset.fasta` 5929ea80b2f35496436264bf7876b5e032a8abd7694b8de8dd14be64a4a577ff.
* Havuz tabloları (etiketli, iç kullanım): `fresh\etiket\SHP2_FL_havuz.csv` c936673b91d55cdd97dd82e170b0656f595840139e6aa0efb43eb6e4c8563bca; `SHP2_PTP_havuz.csv` f01e141d56624c96690606cfc23de1d61e9ae45c904576f6ed8167f4de90adb8; `TEV_havuz_1_221.csv` 53f6ff15eab8b2f29f7fb3411b0d808cb1bc1bca26eb85543b051ea131af2471; `TEV_havuz_tam.csv` 47f27a4353a3464f195d316d147e6980437c03dbcb4dbe302ad2cc87276b4807.
* Etiketsiz varyant listeleri: `SHP2_FL_varyant_listesi.csv` bb2d54ac877beb0aa67d22a22952348e7beab1fe98e08a4453abe9d76f053c1c (10.899 satır); `SHP2_PTP_varyant_listesi.csv` a1106746ec3d8a516fb044b42ddba52522eb4658f055949148b8409a8b0e15fa (5.282); `TEV_varyant_listesi_1_221.csv` 110f46b63f1f53381afbdf8775f1449ef3a47d6ea61cac9a083dd506f8464566 (3.664).
* Yapılar: `AF-Q06124-F1-model.pdb` e9a415cf3a3c2c40c253e2b97d81f022d6c9f4d3ec31959a33fdb4131a32debc; `1LVM.pdb` a11497fd324f11b6bc6c30dbe5f67c8393184fed97e448ddfb804388f5d34539; `TEV_1LVM_A_sahte_plddt.pdb` e3a4e868211ee5e8851a78131ecd1c3a581a55027a6978231302328a077f3062; UniProt kaydı `Q06124.json` edf4658b4f4a69df27c1f133844d5e72a55ba58285965f3db5b610e4772bd123.
* Sayım ve denetim çıktıları: `fresh\hazirlik_sayimlar.json` 403330292cc7174997dd72f0b34432b3a72e9b1229becb65a12b15a47d04da56; `fresh\yapi\yapi_kontrol.json` 2029e881750d510f009f987e53d05d2b26ea6e5874b9960bec0dec447b4c9831; `fresh\yapi\yapi_hazirla.json` e67b2fdc9d8f555da30a609ba51649786d1ce64e2a1f98ec77357a235f0355ff.
* Kod: `mcrc_v10\sim_h4.py` 63858377d469e982fb85301ffac0aa88842c12ca38de456de286adc07d7415b8; `fresh_etiket_sayimlari.py` 59fe11a908f3c9f5eb233e1675a96cdafd52b48a29e88311c9c3f13fbdeff6b3; `fresh_varyant_listeleri.py` 381cc06635f4f6fbfb68a158f1d704658fe627b9de78db3a714d02706956b874; `fresh_yapi_hazirla.py` 66571be8f31cd14fabce73af12270f7ee8096d926fc140d6b2206535216e48da; `fresh_yapi_kontrol.py` 9faa485144617429682bda064aba74cf92e27f0e9f1219f2a146f14319b7ae65; dondurulmuş `mcrc_repo` commit 85a0cd7.
* Skorlama ve değerlendirme kodu bu kilitten SONRA yazılır; kod ile bu belge çelişirse bu belge geçerlidir. Skorlama ve değerlendirme betiklerinin SHA-256 değerleri çalıştırmadan önce `SAPMA_FRESH_*.md` dosyalarında kayda geçer.

## 16. `NEDEN_ANALIZI.md` bölüm 3 "adil değerlendirme" listesine uyum

1 gürültüye bağlı tanım ve ham yan yana (3.1, 3.2); 2 konum-blok permütasyonu ve etkin konum sayısı (6.1, 6.4); 3 ilişkili okumalar tek birim (3.1 FL/PTP; TEV okumaları); 4 taban oran ve zenginleşme tavanı (3.1, 3.2); 5 tolere içi AUROC iki tanımla (6.4); 6 taban çizgileri (2); 7 uç ve düşük pLDDT bölgeleri ayrı (6.4, 10); 8 güç tablosu önceden (6.5, 8); 9 birden çok ölçü, birincil ölçü veri açılmadan seçildi (6.1, 6.4); 10 kümelenme: yalnız bir bağımsız kümedir, "genelleşir" denemez (12); 11 okuma türü etiketi: seçilim türü (12); 12 konum başına en az 4 varyant: SHP2 18,4, TEV 16,6 (3).
