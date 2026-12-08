# L1 RAPORU: aynı enzimde az etiketle güncelleme eğrileri ve kampanya tekrar oynatma

Tarih: 2026-12-08. Durum: tamam, tüm sonuçlar KEŞİF etiketlidir. Ekip içi mühendislik notudur, yarışma raporu metni değildir. Ön kayıt: `KRITERLER_L1_2026-12-08.md` (SHA-256 `5311e06e106165ac93adb84e3b1b626acc43e1132a82423689bb496efb845eb6`, değişmedi). Sapmalar ve netleştirmeler: `SAPMA_L1.md`. Kod: `D:\ISEF2\mcrc_v9\labelscarcity\` (l1_core.py, l1_run.py, l1_stats.py, l1_extra.py, l1_goase.py, l1_tests.py, l1_plot.py). Kod ve keşif çıktıları GOase'tan önce özetlendi: `L1_DONDURMA_oncesi_GOase.sha256`.

## 1. Soru ve kısa cevap

Soru: aynı enzimden N etiketli varyant (N = 8, 16, 24, 48, 96, 192) varken basit bir yöntem zs_rank'i (sıfır-atış, M0) geçiyor mu ve ne kadar hızlı?

Kısa cevap: N = 48'e kadar hiçbir menü yöntemi zs_rank'i güvenilir biçimde geçmiyor; N = 8 ile 24 arasında ridge (M1) ve GP (M4) ortalamada zs_rank'in ALTINA düşüyor. Önceden yazılmış "yardım ediyor" kuralını (birleşik %95 GA alt sınırı > 0 ve WT referanslı enzimlerin en az 3'ünde fark >= 0) birincil ölçülerde sağlayan tek hücre: GP ortalaması (M4a), N = 192, Spearman, +0,030 (alt sınır +0,0009; üç enzimin üçünde pozitif, ama PcIRED'de yalnız +0,001). Bu, tek yöntem, tek N, üç birim ve yapışık bir alt sınırdır; zayıf kanıt olarak okunmalıdır. Kampanya tekrar oynatmasında (B) birincil ölçüde (tur 3 sonunda kümülatif iyileştirici isabeti, tur 1 = zs_rank ilk 16) hiçbir yöntem kuralı sağlamadı. Etiket başına kazanç, literatürdeki "<= 128 etiketle denetimli öğrenme sıfır-atışın altında kalır" bulgusuyla (PRIMO Tablo 2) uyumludur. Bu nedenle 13 etiketli MCR-C için bu menüden "etiketle eğitip hazır skoru geçme" çıkarımı yoktur; etiketler değerlendirme ve kalibrasyon için daha değerlidir.

## 2. Veri ve yöntem özeti

Keşif panelleri (yerel, etiketli, skorlanmış): PafA (n = 1016; 96 iyileştirici, ratio >= 1,5), SrIRED (1207; 81), PcIRED (750; 83), BglB (556; 53, kcat/WT, WT = 7,64773). Betimsel: NucB tekliler (2088, sıralı sınıf, iyileştirici = sınıf 2, 40 adet), ProteinGym "Activity" türü 32 panel (n >= 300, toplam 68 985 varyant, depoda panel başına en çok 3000; WT referansı yok, vekil etiket). PjxA (98) ve GDH (46) n < 300 olduğu için dışarıda. Gömme (ESM-2 PCA16) yalnız PafA, SrIRED, PcIRED için var; M4 başka panelde uygulanamaz. RSA yerel tabloda yok, M1'e girmedi. zs_rank yeniden hesabı: PafA, SrIRED, PcIRED, BglB için Spearman >= 0,9999999 (`L1_zs_uyum.json`). SrIRED ve PcIRED aynı kümede (EV kümesi 182); küme duyarlılığında 3 birim olarak da hesaplandı.

Menü (donmuş): M0 zs_rank; M1 sabit ofsetli ridge (artık = rank-normal etiket - 0,3 z0; 8 özellik; ceza yalnız N etikette kapalı biçim leave-one-out ile seçilir); M2a/M2b konum-kardeş önsel (rho 0,08 / 0,20); M3 PRIZM tarzı kaynak seçimi; M4a/M4b GP (ortalama 0,3 z0, RBF, medyan uzunluk, gürültü 0,5; M4a sonsal ortalama, M4b ortalama + 1 sd). A: 50 tekrar x 6 N, aynı etiketli alt küme tüm yöntemlere (eşleşik), kalan varyantlarda değerlendirme. B: tur 1 (T = zs_rank ilk k; X = k - k/4 üst + k/4 alt yarıdan rastgele), k in {8, 16}, 3 tur, 50 tekrar. Birim testleri (kesinlik@k eşitlik beklentisi, AUROC, ridge LOO, GP sonsal, M2 sonsal) mutlak fark <= 1e-14 ile geçti (`L1_birim_testleri.json`).

## 3. Değerlendirme A: eğriler

Tüm sayılar M0'a göre eşleşik fark (yöntem - M0). Havuz = P1 (PafA, SrIRED, PcIRED, BglB; M4 için yalnız üç gömmeli enzim), enzim-birim bootstrap %95 GA (10 000). Yardım = alt sınır > 0 ve en az 3 enzimde fark >= 0.

M0 mutlak Spearman (N'den bağımsız, kalan varyantlarda): BglB 0,541; PafA 0,467; SrIRED 0,374; PcIRED 0,215; NucB 0,501 (betimsel); ProteinGym 32 panel ortalaması 0,461 (aralık 0,04 ile 0,70). M0 AUROC (iyileştirici): PafA 0,633, SrIRED 0,647, PcIRED 0,556, BglB 0,682. M0 kesinlik@%5: PafA 0,23, SrIRED 0,15, PcIRED 0,18, BglB 0,16 (rastgele taban iyileştirici oranı: 0,094; 0,067; 0,111; 0,095).

Havuz Spearman farkı, ortalama [alt sınır] (kaynak: `L1_A_havuz.csv`):

| N | M1 | M2a | M2b | M3 | M4a | M4b |
|---|---|---|---|---|---|---|
| 8 | -0,026 [-0,043] | 0,000 [-0,000] | -0,000 [-0,000] | -0,011 [-0,017] | -0,023 [-0,029] | -0,024 [-0,032] |
| 16 | -0,023 [-0,030] | 0,000 | 0,000 | -0,006 [-0,013] | -0,035 [-0,037] | -0,038 [-0,049] |
| 24 | -0,015 [-0,020] | 0,000 | -0,000 | -0,004 [-0,008] | -0,040 [-0,043] | -0,044 [-0,056] |
| 48 | -0,006 [-0,021] | 0,000 | 0,000 | 0,001 [-0,006] | -0,022 [-0,042] | -0,026 [-0,055] |
| 96 | 0,006 [-0,007] | 0,001 | 0,001 | 0,003 [-0,006] | -0,002 [-0,027] | -0,009 [-0,041] |
| 192 | 0,015 [-0,003] | 0,001 | 0,002 [-0,002] | 0,011 [-0,000] | 0,030 [0,001] | 0,021 [-0,016] |

Yardım ediyor (birincil, Spearman, P1): yalnız M4a N = 192. Küme birimi duyarlılığı (3 birim) aynı sonucu verir. "İlk yardım ettiği etiket sayısı": M4a için 192; diğer yöntemler için "yok" (en fazla 192'ye kadar). Gömme gerektirmeyen yöntemlerin hiçbiri 192'ye kadar kuralı sağlamadı.

Enzim bazında fark (N = 96 ve 192; `L1_A_birim.csv`):

| Enzim | M1 (96 / 192) | M3 (96 / 192) | M4a (96 / 192) | M4b (96 / 192) |
|---|---|---|---|---|
| PafA | +0,029 / +0,041 | +0,008 / +0,014 | +0,030 / +0,063 | +0,017 / +0,051 |
| SrIRED | +0,011 / +0,026 | +0,015 / +0,022 | -0,010 / +0,026 | -0,004 / +0,028 |
| PcIRED | -0,010 / -0,003 | +0,001 / +0,014 | -0,027 / +0,001 | -0,041 / -0,016 |
| BglB | -0,005 / -0,002 | -0,011 / -0,005 | uygulanamaz | uygulanamaz |

Okuma: kazanç PafA'da belirgin (192 etikette M4a Spearman 0,468'den yaklaşık 0,531'e), SrIRED'de orta, PcIRED ve BglB'de yok. Küçük N'de (8 ile 48) bütün enzimlerde M1 ve M4 negatif ya da sıfırdır: etiketlerden öğrenilen ek terim sıfır-atış sıralamasını önce bozuyor. M1 için LOO ile seçilen lambda küçük N'de çoğunlukla büyük değildir (lambda >= 1e4 oranı N = 8'de PafA 0,46, PcIRED 0,60; N = 192'de PafA 0,00): ceza seçimi küçük N'de gürültülü, bu M1'in küçük-N kaybının nedenlerinden biridir (`L1_M1_lambda.csv`). M2 (konum-kardeş) skoru yalnız birkaç yüzdelik kaydırdığı için Spearman'a etkisi 0,000 ile 0,003 arasındadır. M3 (kaynak seçimi) PafA'da kaynak olarak N = 192'de %82 oranında ESM-1v'yi seçer; kazancı küçüktür ve BglB'de negatiftir; "uygulanamaz" oranı WT referanslı panellerde 0'dır (etiketler sürekli); NucB'de sınıf etiketi nedeniyle N küçükken çoğunlukla uygulanamaz (en yüksek oran 0,94) (`L1_M3_secim.csv`).

İkincil ölçüler (P1; karar vermez): AUROC farkı M3 için N >= 24'te küçük ama alt sınırı > 0 (+0,002 ile +0,011; kural AUROC'ta uygulanmadığı için karar değil); M4a N = 192'de +0,022 [-0,040]; kesinlik@%1 hiçbir yöntemde pozitif değil (M4b N = 192'de +0,031 [-0,223]); kesinlik@%5 M4b N = 192'de +0,034 [-0,056]. İyileştirici eşiği duyarlılığı (>= 1,0 ve >= 2,0; `L1_duyarlilik_esikler.csv`) AUROC'ta M4b ve M3 için küçük pozitif bayraklar verir; çoklu karşılaştırma düzeltmesi olmadığından zayıf kanıttır.

ProteinGym "Activity" 32 panel (vekil, WT'siz; P2; yalnız duyarlılık): Spearman farkı panel ortalaması M1 için +0,027 (N = 48), +0,044 (96), +0,057 (192); M1 pozitif olan panel sayısı N = 96'da 22/32, N = 192'de 25/32. M3 +0,025 (96), +0,028 (192). M2a +0,001 ile +0,016, 30 ya da 31 panelde pozitif ama etkisi tek haneli binde. P2 havuzunda kural M2a (tüm N), M2b, M3 (N >= 96) ve M4a (192) için sağlanır; M1 sağlanmaz çünkü WT referanslı 4 enzimin yalnız ikisinde (PafA, SrIRED) N >= 96'da fark >= 0'dır. Bu, DMS tarzı fitness panellerinde (konum etkisi güçlü) basit ek özelliklerin hazır skora ek bilgi taşıdığını, kcat panellerinde ise taşımadığını gösterir; MCR-C kcat/aktivite benzeri hedef olduğu için P1 (WT referanslı) sonucu belirleyicidir.

Güç notu: P1'de 4 birim (kümeyle 3), M4 için 3 birim vardır; birimler arası SD (Spearman farkı) N = 192'de M1 0,022, M4a 0,031 (`L1_guc_notu.csv`). Bootstrap GA'sı bu birim sayısında kaba; +0,03 düzeyindeki bir etki ancak üç birimin hepsi pozitifken alt sınırı sıfırın üstüne çıkarır. "Gösterilemedi", "yok" anlamına gelmez.

## 4. Değerlendirme B: kampanya tekrar oynatma

Birincil ölçü: tur 3 sonunda (3k seçim) kümülatif iyileştirici isabeti, tur 1 = zs_rank ilk 16 (T16). Fark = yöntem - M0 (zero-shot açgözlü), P1 havuzu, ortalama [%95 GA] (`L1_B_havuz.csv`):

| Yapılandırma | M1 | M2a | M2b | M3 | M4a | M4b | RAND |
|---|---|---|---|---|---|---|---|
| T16 (birincil) | -0,25 [-1,50; 0,75] | +0,25 [-0,50; 1,00] | +0,25 [-0,50; 1,00] | +0,25 [-1,25; 1,50] | +0,33 [-2,00; 3,00] | +0,67 [-2,00; 5,00] | -3,47 [-5,26; -1,96] |
| T8 | -0,12 | 0,00 | 0,00 | -0,25 | +1,33 [0,00; 2,00] | +1,67 [0,00; 3,00] | -2,39 |
| X16 | -0,54 | +0,50 | +0,48 | -0,20 | +0,69 [-2,68; 3,68] | +0,92 [-3,28; 4,92] | -3,34 |
| X8 | -0,10 | 0,00 | +0,01 | +0,16 | +1,54 [-0,32; 2,96] | +1,45 [0,52; 2,76] | -1,93 |

Birincil kural (T16) hiçbir yöntemde sağlanmadı. İkincil hücrelerde kural yalnız M4b için X8 (tur 3) sağlandı: +1,45 isabet [0,52; 2,76], üç enzimin üçünde >= 0. Bu, 6 yöntem x 4 yapılandırma x 2 tur hücresinin yalnızca biri olduğu için zayıf kanıttır. Tur 3 en iyi-şimdiye-kadar ölçüsünde (yüzdelik) hiçbir yöntem M0'dan ayrışmadı (RAND hariç farklar -0,008 ile +0,008; etiket tavanına yakın doygunluk).

Zero-shot açgözlü, rastgeleyi geçiyor (kontrol): T16'da M0 - RAND = +3,47 isabet [1,97; 5,27] (48 seçimde; enzim bazında M0 isabetleri PafA 11, PcIRED 8, SrIRED 7, BglB 6; rastgele beklenti 4,9; 5,2; 3,5; 4,6).

Enzim bazında T16 isabetleri (M0 / M1 / M2a / M2b / M3 / M4a / M4b): PafA 11 / 9 / 10 / 10 / 9 / 14 / 16; PcIRED 8 / 8 / 9 / 9 / 10 / 8 / 6; SrIRED 7 / 8 / 8 / 8 / 8 / 5 / 6; BglB 6 / 6 / 6 / 6 / 6 / uyg. / uyg. Yani GP'nin kazancı PafA'da (+3 ile +5 isabet) tek enzimden gelir; SrIRED'de GP kaybeder (-2 ile -1), PcIRED'de karışıktır. Etki enzime bağımlı ve yön tutarlı değildir. M2 (konum-kardeş) T16'da enzimlerde +0 ile +1 isabet verir, ortalama +0,25: yön olumlu, büyüklük küçük, GA sıfırı kapsar. ProteinGym vekil isabetinde (üst %5; betimsel) T16'da M2a/M2b +0,54, M1 +0,28, M3 -0,37, M0 5,3 ve rastgele 2,3 vekil isabet.

Tur 2 sonunda (ikincil) yalnız M4b X8 kuralı sağlar (+0,68 [0,06]). Tur 3'te küme birimi duyarlılığında (3 birim, daha kaba) T8'de M4a ve M4b, X8'de M4b sağlar; P2 havuzunda T8'de M2a ve X8'de M4b sağlar. İyileştirici eşiği duyarlılığı (`L1_duyarlilik_esikler.csv`): eşik >= 2,0'da birincil hücre (T16, tur 3) hiçbir yöntemde kuralı sağlamaz; eşik >= 1,0'da (WT'den iyi) M2a T16 tur 3'te +0,75 isabet [0,25] ile kuralı sağlar (4 enzimde fark >= 0). Yani birincil hücrede M2a'nın küçük olumlu etkisi eşiğe duyarlıdır (1,5'te alt sınır -0,50), tek başına bir bulgu sayılmaz.

## 5. GOase tek seferlik onay (kriter bölüm 8)

Menü ve kod dondurulduktan sonra (özet `L1_DONDURMA_oncesi_GOase.sha256`, 2026-12-08 02:31) GOase_scores.csv TEK KEZ, ayarsız çalıştırıldı (kilit `L1_GOase_KILIT.txt`; durum `L1_GOase_durum.json`). Dosya eksiksiz: 6685 varyant, 352 konum, eksik değer 0, zs_rank yeniden hesap uyumu 1,0. Dürüstlük notları: (i) kriter dosyası yazılmadan önce GOase_scores.csv'nin başlığı ve ilk iki satırı bir dizin listelemesinde yanlışlıkla görüntülendi; hiçbir karara etkisi yok. (ii) Bu bileşen GOase etiketlerini (ratio) yalnız bu tek koşuda açtı; küresel yanma günlüğüne (EV burn_log) bu kayıt entegratör tarafından eklenmelidir. (iii) GOase'ta yalnız 4 iyileştirici (ratio >= 1,5) vardır; iyileştirici ölçüleri (AUROC, kesinlik, isabet) bilgi taşımaz (M0 isabeti 0, kesinlik@%5 0,003). (iv) Gömme olmadığı için M4a ve M4b uygulanamaz; keşifte "yardım ediyor" bulunan tek yöntem M4a olduğundan onay (işaret onaylandı ya da onaylanmadı) bu yöntem için sınanamadı.

GOase M0 Spearman 0,637 (N'den bağımsız). Yöntem - M0 Spearman farkı, 50 tekrarın ortalaması [2,5 ve 97,5 yüzdelik] (`L1_GOase_ozet.csv`): M1: N = 8 -0,032 [-0,237; 0,012]; 16 -0,008; 24 -0,020; 48 +0,004; 96 +0,015 [-0,007; 0,038]; 192 +0,024 [0,012; 0,041]. M3: -0,013 (8), -0,011 (16), -0,012 (24), -0,006 (48), +0,005 (96), +0,008 (192) (hepsinin aralığı sıfırı kapsar). M2a ve M2b: 0,000 (4 iyileştirici etiketli kümeye neredeyse hiç girmez). Kampanya B'de bütün yöntemler ve M0 için 0 isabet (iyileştirici yok). Yani GOase, keşifteki örüntüyü yön olarak destekler (M1 küçük N'de zarar, N >= 96 civarında küçük kazanç), ama onay kuralı için yeterli bilgi taşımaz.

## 6. Sınırlar ve açık işler

* Keşiftir; etiket bilgisi yalnız L ve açılmış varyantlardan gelir. Çoklu karşılaştırma düzeltmesi yoktur.
* P1'de 3 ile 4 bağımsız birim vardır; GA'lar kaba. M4 yalnız 3 enzimde sınanabildi (BglB, NucB, GOase, ProteinGym için gömme yok).
* N üst sınırı 192; M4a'nın eğrisi 96'dan 192'ye yükseliyor (-0,002'den +0,030'a) ve daha büyük N'de büyümesi muhtemel ama bu grid dışında ölçülmedi. 13 etiketli MCR-C bu rejimin çok altındadır.
* Menü dışı yöntemler (farklı çekirdek, çok görevli, önceden eğitilmiş enzimler arası gömme, aktif öğrenme ile tutarlı UCB ayarı) denenmedi; denenirse "keşif sonrası" etiketlenmeli ve bu kurala girmemelidir.
* ProteinGym panelleri alt örneklenmiş depo kopyasıdır ve bir kısmı enzim değildir; P2 yalnız duyarlılıktır.
* NucB (sıralı sınıf) betimsel: M1 N = 192'de +0,111, M3 +0,081 Spearman farkı; sınıf etiketi kcat değildir ve model-öncelikli seçilimden etkilenmiş olabilir.

## 7. Dosyalar (hepsi `D:\ISEF2\Plan\Plan_v9\labels\`)

`KRITERLER_L1_2026-12-08.md/.sha256`, `SAPMA_L1.md`, `L1_A_rows.csv`, `L1_B_rows.csv`, `L1_A_birim.csv`, `L1_A_havuz.csv`, `L1_A_havuz_emb3.csv`, `L1_A_mutlak.csv`, `L1_B_birim.csv`, `L1_B_havuz.csv`, `L1_duyarlilik_esikler.csv`, `L1_M1_lambda.csv`, `L1_M3_secim.csv`, `L1_guc_notu.csv`, `L1_zs_uyum.json`, `L1_birim_testleri.json`, `L1_egri_spearman_fark.png`, `L1_GOase_*` (A_rows, B_rows, ozet, mutlak_A, mutlak_B, durum.json, KILIT.txt), `L1_DONDURMA_oncesi_GOase.sha256`.
