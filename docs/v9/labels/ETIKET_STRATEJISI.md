# Etiket kıtlığı: ne ölçtük, ne bulduk, ne yapmalıyız

Tarih: 2026-12-08. Okuyucu: ekip ve danışman Nedim Kurt. Bu belge ekip içi mühendislik notudur; yarışma raporu metni değildir ve oradan alıntı yapılmak üzere yazılmadı. Dayanak: `L1_RAPOR.md`, `L2_RAPOR.md`, `L3_RAPOR.md` ve bunların CSV/JSON çıktıları (aynı klasör). Her sayının kaynağı o raporlardadır; burada yeni hesap yapılmadı, yalnız yerel dosyalardan birkaç sayı doğrulandı.

Bir uyarı baştan: bu belgedeki hiçbir bulgu doğrulanmış değildir. Üç bileşenin hepsi keşif etiketlidir. Tek bir doğrulama girişimi yapıldı (GOase, tek seferlik, L1 tarafından) ve yalnız 4 iyileştirici içerdiği için bilgi taşımadı (bölüm 1.6). Dolayısıyla aşağıda "gösterildi" denen şey, "bu keşif panellerinde bu menüyle gözlendi" anlamındadır.

## 0. Kısa cevap

1. Etiket kıtlığını çözen bir yöntem, kendi ölçümlerimize göre, bulunamadı. Aynı enzimden 8 ile 48 etiketle öğrenen hiçbir menü yöntemi (ridge, Gauss süreci, konum-kardeş önsel, kaynak seçimi) hazır skoru (zs_rank) güvenilir biçimde geçmedi; 8-24 etikette ridge ve GP ortalamada zs_rank'in altına düştü. Önceden yazılmış kuralı sağlayan tek hücre vardı (GP ortalaması, 192 etiket, Spearman farkı +0,030, alt sınır +0,0009, üç enzim) ve bu zayıf kanıt olarak okunmalı. 13 etiketli bir hedefte (MCR-C) etiketle eğitip zs_rank'i geçmek bu menüden çıkmıyor.
2. Aileye özgü aktarım (SDR/NADPH oksidoredüktaz) zs_rank'i geçmedi. Sıkı SDR ailesinde yalnız 3 bağımsız küme var; bu sayıyla soruya cevap verilemiyor (karar yok). Biraz daha geniş ailede (19 küme) aileye özgü ridge zs_rank'in altında kaldı.
3. Veri var ama MCR-C ailesi için tükeniyor: MCR-C'nin kendisinde 21 etiketli genotip (13 tekli, 8 çoklu; yalnız 12'sinin sayısal değeri var). Ortolog ve komşu SDR dahil en çok yaklaşık 57 genotip. Binlerce etiketli veri başka enzimlerde: PafA, SrIRED/PcIRED, AmiE, BglB (yerelde hazır olanlar), GOase (kilitli).
4. Döngünün tamamını (zero-shot, tur 1, güncelleme, tur 2) gerçek ıslak laboratuvar verisi üzerinde, ama başkalarının ölçtüğü veri üzerinde tekrar oynatmak için en uygun hedefler PafA, SrIRED/PcIRED ve AmiE. Bu geriye dönük bir gösterimdir; ekibin kendi ileriye dönük deneyi değildir. Hangisinin birincil hedef olacağı ekip ve danışman kararıdır (bölüm 4).
5. Bölüm 5'te 7 günlük bir plan var. Planın önemli bir özelliği: "güncelleme" adımında öğrenme kazancı iddia etmiyor; etiketler önce değerlendirme için kullanılıyor.

## 1. Etiket kıtlığını çözen bir yöntem var mı

### 1.1 Soru nasıl soruldu

Aynı enzimden N etiketli varyant (N = 8, 16, 24, 48, 96, 192) elimizdeyken, menüdeki basit yöntemlerden biri zs_rank'ten (üç modelin sıra toplamı) daha iyi sıralıyor mu? Menü önceden sabitlendi (SHA-256 `5311e06e...845eb6`): M1 ofsetli ridge, M2 konum-kardeş önsel, M3 kaynak seçimi (hangi modelin etiketlerle daha uyumlu olduğunu seçme), M4 GP (ortalama olarak zs_rank). Her N için 50 tekrar, aynı etiketli altküme tüm yöntemlere verildi, değerlendirme kalan varyantlarda yapıldı. İkinci ölçüm: kampanya tekrar oynatma (tur 1 = zs_rank'in ilk 16 ya da 8'i, sonra yöntemle güncelle, 3 tur, kümülatif iyileştirici isabeti).

Keşif panelleri: PafA (1016 varyant), SrIRED (1207), PcIRED (750), BglB (556); betimsel olarak NucB ve 32 ProteinGym "Activity" paneli. Kural: yöntem eksi zs_rank farkının enzim-birim bootstrap %95 güven aralığı alt sınırı sıfırdan büyük VE WT referanslı enzimlerin en az 3'ünde fark sıfır ya da pozitif.

### 1.2 Ne kadar etiketle, ne kadar kazanç (Spearman, yöntem eksi zs_rank, 4 enzimlik havuz, ortalama [alt sınır])

| Etiket sayısı N | M1 ridge | M3 kaynak seçimi | M4a GP* | M2a/M2b konum-kardeş |
|---|---|---|---|---|
| 8 | -0,026 [-0,043] | -0,011 [-0,017] | -0,023 [-0,029] | 0,000 |
| 24 | -0,015 [-0,020] | -0,004 [-0,008] | -0,040 [-0,043] | 0,000 |
| 48 | -0,006 [-0,021] | +0,001 [-0,006] | -0,022 [-0,042] | 0,000 |
| 96 | +0,006 [-0,007] | +0,003 [-0,006] | -0,002 [-0,027] | 0,001 |
| 192 | +0,015 [-0,003] | +0,011 [-0,000] | +0,030 [+0,0009] | 0,001-0,002 |

*GP için yalnız 3 enzim (PafA, SrIRED, PcIRED); BglB için gömme yok. Kaynak: `L1_A_havuz.csv`, `L1_RAPOR.md` bölüm 3.

Düz okuma: küçük N'de ek öğrenme sıfır-atış sıralamasını bozuyor, N = 96 civarında başa baş, N = 192'de küçük bir artı işareti beliriyor. Artı işaretinin büyüklüğü +0,01 ile +0,03 Spearman; bu, zs_rank'in kendi düzeyine (0,2-0,55) göre küçük bir kayma. Yarışmaya girecek tek bir cümle gerekirse doğru olan: "bu menüyle, aynı enzimde 192 etikete kadar anlamlı ve tutarlı bir kazanç gösterilemedi".

### 1.3 Hangi tür enzimde işe yarıyor

Enzim bazında (N = 192, Spearman farkı; `L1_A_birim.csv`):

| Enzim | M1 | M4a GP | Not |
|---|---|---|---|
| PafA (kcat, fosfataz) | +0,041 | +0,063 | 192 etikette Spearman yaklaşık 0,468'den 0,531'e |
| SrIRED (NADPH, imin reduktaz) | +0,026 | +0,026 | orta |
| PcIRED | -0,003 | +0,001 | yok |
| BglB (kcat/WT) | -0,002 | uygulanamaz | yok |

Kampanya tekrar oynatmada da aynı örüntü: GP'nin kazancı yalnız PafA'dan geliyor (tur 3 sonunda +3 ile +5 isabet), SrIRED'de GP kaybediyor (-2 ile -1). Yön enzime bağlı ve tutarlı değil.

Betimsel (karar vermeyen) ek gözlemler: ProteinGym "Activity" türü 32 panelde (vekil etiket, WT'siz, alt örneklenmiş) M1'in zs_rank'e göre farkı N = 96'da +0,044 (22/32 panel pozitif), N = 192'de +0,057; NucB (sıralı sınıf etiketi) için M1 N = 192'de +0,111. Yani konum etkisi güçlü fitness/DMS tipi panellerde basit eklemeli terimler hazır skora bilgi katıyor; kcat/aktivite panellerinde (bizim MCR-C'ye benzeyen türde) bu ölçülmedi. Bu iki kümenin hiçbiri kural kapsamında değil, yalnız duyarlılık analizi.

### 1.4 Belirsizlik ve boş sonuçlar

* Havuzda yalnız 4 enzim (kümeyle 3) var; M4 için 3. Bootstrap aralıkları kaba; "gösterilemedi", "yok" demek değildir. Birimler arası standart sapma N = 192'de M1 için 0,022, M4a için 0,031; +0,03'lük bir etki ancak üç birimin hepsi pozitif çıkınca alt sınırı sıfırın üstüne çıkarabiliyor.
* Küçük N'de M1 kaybının bir nedeni ceza seçiminin gürültülü olması (N = 8'de PafA'da lambda >= 1e4 oranı 0,46, PcIRED'de 0,60). Başka bir ceza seçimi (ör. önceden sabit güçlü ceza) farklı çıkabilirdi; menü dışı olduğu için denenmedi.
* M2 (konum-kardeş önsel) ve M3 (kaynak seçimi): Spearman'da pratikte sıfır etki (M2 +0,000 ile +0,003; M3 N = 192'de +0,011 [-0,000]). Kampanyada M2a T16'da +0,25 isabet [-0,50; 1,00]; iyileştirici eşiği 1,0'a indirilince +0,75 [0,25] oluyor, 1,5 ve 2,0'da değil; yani eşiğe duyarlı, bir bulgu sayılmaz.
* Kampanya birincil ölçüsünde (tur 3 sonu kümülatif isabet, tur 1 = zs_rank ilk 16) hiçbir yöntem kuralı sağlamadı: M1 -0,25 [-1,50; 0,75], M4a +0,33 [-2,00; 3,00], M4b +0,67 [-2,00; 5,00]. Altı yöntem, dört yapılandırma, iki tur arasında yalnız M4b (X8, tur 3, +1,45 [0,52; 2,76]) kuralı sağladı; çoklu karşılaştırma düzeltmesi olmadığı için zayıf kanıt.
* Menünün dışında kalanlar denenmedi: FSFP tarzı sıralama kayıplı LoRA ince ayarı, çok görevli öğrenme, enzimler arası önceden eğitilmiş gömme, aktif öğrenmeyle tutarlı UCB ayarı, N > 192. Bunlar için literatür farklı şeyler söylüyor (aşağıda). "Hiçbir öğrenici işe yaramaz" iddiası bu çalışmadan çıkmaz; "bu menüdeki yöntemler bu veri bütçesinde zs_rank'i güvenilir biçimde geçmedi" çıkar.

### 1.5 Literatürle uyum

Ekibin literatür taraması (`lit_sweep_result.json`) aynı yönde: PRIMO Tablo 2'de enzim aktivitesi satırlarında ridge, RF ve GP 128 etikette bile zero-shot'ın (0,52) altında; FolDE'de 3 turda 48 etiket üstünde öğrenmenin ek kazancı yaklaşık +%6 ilk-%10 isabeti. Karşı yönde iddialar da var (FSFP yaklaşık +0,1 Spearman'a kadar, 20-50 etikette; Hsu 2022 artırılmış ridge). Bunları kendimiz yeniden üretmedik. Bizim ölçtüğümüz yalnız ucuz sürümler (M1 Hsu tarzına yakın, M4 Kermut tarzına yakın).

### 1.6 Etiketsiz çizgi neyi sağlıyor, GOase onayı nedir

Etiketli öğrenmenin kazancı belirsizken, etiketsiz çizginin kendisi ölçülebilir değerde: kampanya tekrar oynatmada zero-shot açgözlü seçim, rastgele seçimi 48 seçimde ortalama +3,47 iyileştirici isabeti ile geçiyor (%95 GA [1,97; 5,27]; enzim bazında zs_rank isabetleri PafA 11, PcIRED 8, SrIRED 7, BglB 6; rastgele beklenti sırayla 4,9; 5,2; 3,5; 4,6). Bu, "zs_rank etiketsiz de bir şey yapıyor" demenin sayısal dayanağıdır; tavanı ise bilinen: bağımsız enzimlerde Spearman 0,35-0,55, MCR-C'ye benzeyen PcIRED'de 0,215.

GOase tek seferlik onayı L1 tarafından çalıştırıldı (menü ve kod dondurulduktan sonra, ayarsız). 6685 varyanttan yalnız 4'ü iyileştirici; iyileştirici ölçüleri (AUROC, isabet) bilgisiz. Keşifte yardım eden tek yöntem GP olduğundan ve GOase için gömme olmadığından GP onaylanamadı. M1 Spearman'da keşifle aynı yönü gösterdi (N = 8'de -0,032, N = 96'da +0,015, N = 192'de +0,024 [0,012; 0,041]). Yani GOase'ın tek seferlik hakkı harcandı ve sonuç "ne onay ne ret". Not: bu bileşen GOase etiketlerini açtı; yanma günlüğüne (EV burn_log) kaydın entegratörce eklenmesi gerekiyor (`SAPMA_L1.md`, madde 7). Ayrıca kriter dosyası yazılmadan önce GOase_scores.csv'nin başlığı ve ilk iki satırı bir dizin listelemesinde yanlışlıkla görüldü; karara etkisi yok ama kayıt altında.

### 1.7 Bu ölçümlerin ışığında önerilen etiket stratejisi

Ölçümle desteklenen kısım:

* MCR-C gibi 13-50 etiketli hedefte etiketle eğitip zs_rank'i geçmeye çalışmayın. Ölçülen kayıp küçük N'de gerçek (N = 8-24'te ortalama -0,015 ile -0,040).
* Etiketsiz çizgiyi (zs_rank) koruyun; seçimde zero-shot'ın rastgeleye üstünlüğü ölçülmüş tek kazanç.
* Etiketleri önce değerlendirme için kullanın: tur 1'de kaç iyileştirici bulundu, rastgeleye göre ne kadar. 16 varyantlık bir tur için bile bu, zs_rank'in o enzimde çalışıp çalışmadığını gösteren tek doğrudan ölçümdür.

Ölçümle desteklenmeyen ama aklınıza gelebilecek kısım (yazılmasın): "etiketlerle model kalibre edilir ve bu isabeti artırır". M3 (kaynak seçimi) ve M2 (konum-kardeş) tam bunu deneyen yöntemler ve etkileri sıfıra yakın çıktı. Kalibrasyonun faydası ölçülmedi; yalnız denenmiş iki türü işe yaramadı.

Aday ama sınanmamış kısım: N > 192'de GP eğrisi (96'dan 192'ye -0,002'den +0,030'a yükseliyor), ve FSFP tarzı yöntem. Plan bölüm 5 bunları kapı kontrollü olarak ekliyor.

## 2. Aileye özgü aktarım yardım ediyor mu

Hayır, ölçülebildiği yerde değil; ölçülemediği yerde karar yok.

| Aile | Tanım | Bağımsız küme | Panel | Varyant | Sonuç |
|---|---|---|---|---|---|
| AILE1 | sıkı SDR-benzeri | 3 | 17 | 294 | güç yetersiz, karar yok |
| AILE2 | AILE1 + SrIRED, PcIRED | 4 | 19 | 2251 | güç yetersiz, karar yok |
| AILE3 | + EC 1.1.1.* | 19 | 73 | 2736 | F1 ridge: -0,057 [-0,125; +0,008], p(Δ>0) = 0,937; ölme kuralı tetiklendi |
| AILE4 | + EC 1.* | 77 (etkin 76) | 209 | 3896 | F1 -0,011; F3 -0,004; ölme |

Ek: aileye özgü ikame matrisi (F3, hafif ağırlık 0,25) AILE3'te +0,007 [-0,016; +0,031], belirsiz; AILE4'te ölme. Genel havuz katmanı (F2) da zs_rank'i geçmedi, yani önceki bulgu bu havuzda yeniden üretildi. Dar aile ile genel havuz farkı hiçbir ailede pozitif değil (`L3_RAPOR.md` bölüm 4). Küme sayıları için bir not: sıkı SDR'de 3 küme ile kesin işaret-çevirme testinin en küçük p-değeri 0,125 (m = 4'te 0,0625); yani bu test matematiksel olarak 0,05'in altına inemez. Bu, "aile bilgisi yararsız" demek değil, "bu veriyle bilinemez" demektir.

Tek ilginç, karar dışı gözlem: AILE2'de F1 küme 230'da +0,181, küme 390'da -0,088 verdi; m = 4 olduğundan gürültüden ayırt edilemez. Hipotez olarak saklanabilir, bulgu değildir.

Gereken veri: sıkı SDR'de en az 20-25 bağımsız küme, kümede en az 30 tekli, WT referansı, panel başına en az 3 iyileştirici. F3 türü hafif önsel için yaklaşık 20 küme, F1 türü esnek öğrenici için yüzlerce küme gerekiyor; ikincisi SDR ailesinde ulaşılabilir değil (`L3_ozet_etkin_m.csv`).

## 3. Hangi veriler var

### 3.1 MCR-C ailesinde etiketli varyant sayısı (toplam)

| Küme | Tekli | Çoklu | Sayısal etiketli |
|---|---|---|---|
| MCR-C (A9WIU3, 550-1219): Liu 2016, Liu 2013, Kabasakal 2024 | 13 | 8 | 12 (yalnız Liu 2016) |
| + PdMCR ortolog alaninleri (Son 2020; BRENDA) | 20 (15'i C-alanı) | 0 | 0 (yaklaşık yüzde aralıkları) |
| + YdfG komşu SDR (UniProt mutagenezis) | 13 | 0 | kısmen |
| + MCR-N (kapsam dışı) | 2 | 1 | 0 |
| Üst sınır toplam (aile ve komşu) | yaklaşık 48 | 9 | 12 |

Cevap: MCR-C'nin kendisinde 21 genotip; aile ve komşu dahil en çok yaklaşık 57. Nicel ve MCR-C'ye ait olan 12'dir, hepsi tek makaleden ve tek tahlilden (Liu 2016, WT 1,51; birim doğrulanmadı), 5 tekli iyileştirici içeriyor. "Yaklaşık 13 etiket" bilgisi tekli sayısıdır. UniProt'ta MCR ailesinde (56 giriş) mutagenezis ek açıklaması sıfır. PdMCR eşlemesinde C-alanındaki 15 varyantın 13'ünde WT kalıntısı A9WIU3 ile aynı ve Kabasakal'ın ölü varyantlarıyla tutarlı (R741A = R734A, R780A = R773A, Y738A = Y731A); bu "eşleme" hizalamaya dayanıyor, ölçüm değil. BRENDA'daki yüzdeler ikincil kürasyondur.

### 3.2 Sıralı liste: etiket-zengin veriler (döngüyü göstermeye uygunluğa göre)

Sıralama ölçütü: kcat ya da aktiviteye yakın okuma, WT referansı, tekli sayısı, iyileştirici payı, bağımsızlık, ve ekibin elinde olması. Sıra, kural tabanlı bir öneridir, kanıt değil; hiçbir aday tüm ölçütleri birden sağlamıyor.

| Sıra | Veri | Tekli / iyileştirici | Okuma | Durum |
|---|---|---|---|---|
| 1 | PafA HT-MEK | 1016; ratio >= 1,5: 96 | kcat (WT 120 s-1), replikat | yerelde; zs_rank Spearman 0,467 |
| 2 | SrIRED + PcIRED lrDMS | 1207 / 81; 750 / 83 | NADPH 340 nm (MCR-C tahliliyle aynı türde okuma) | yerelde; CC BY 4.0; SrIRED 0,374, PcIRED 0,215; iyileştirici gürültülü |
| 3 | AmiE amidaz, 3 substrat (Wrenbeck 2017) | yaklaşık 6600 x 3; WT üstü %4,6 / %4,9 / %21,2 | büyüme-seçimi (kcat değil), WT=0 | indirildi (1,7 MB), `labels\data\amie`; ACT ve PR taze, IB ProteinGym'de var; üç substrat tek enzim, bağımsız sayılmamalı |
| 4 | BglB (kcat/WT) | 556 / 53 | kcat | yerelde; zs_rank 0,541 |
| 5 | GOase | 6686 / yalnız 4 (>= 1,5) | aktivite | kilitli dış doğrulama; açılmamalı; tek seferlik hak harcandı |
| yardımcı | Codexis "IRED" klasörü (Align pilotu) | 4035 satır; 553 benzersiz tekli | FIOP (pozitif kontrole göre) | SDR ailesi (MCR-C ile %31,5 özdeşlik) ama kimliği etiketiyle çelişiyor; WT yok; teyit gerekir |
| yardımcı | DAAO çok substrat | 5800 x 5 substrat; 432 sinonim WT | aktivite/ifade | WT var; iyileştirici neredeyse yok (>= 1,5x: 0); döngü için uygun değil |
| yardımcı | TrpB, TadA-Bench, FLIP2 | 228 bin / 410 bin satır | çeşitli | tekli etiket sorusuna doğrudan cevap değil; çok-tur "replay" testi için |
| küçük | PjxA (98), GDH (46), VenusMutHub activity (730 satır, 50 tahlil) | küçük | çeşitli | yerelde ya da hazır; birim sayısı yetmiyor |

Aile (SDR) için: UniProt SDR ailesinde 766 gözden geçirilmiş girişten 41'inde mutagenezis, toplam 213 ek açıklama (çoğu metin); MaveDB, ProteinGym, FLIP2 ve Europe PMC taramalarında SDR/KRED için derin mutasyonel tarama bulunamadı. ProteinGym'in 217 hedefinden hiçbiri SDR-benzeri değil.

### 3.3 Diskimizde zaten olanlar

PafA, SrIRED, PcIRED, BglB, PjxA, GDH, NucB, Ssal-KRED (L3'te ilk kez ekibin üç modeliyle puanlandı), EnzyArena/MCKcat/EnzyExtractDB mağazaları ve ProteinGym (alt örneklenmiş), EnzEngDB (462 092 varyant ama yalnız 1682 tekli), GOase skorları (kilitli), ayrıca L2'nin indirdikleri (27 MB: AmiE, FLIP2 küçük dosyalar, DAAO çok substrat, Align pilotu, VenusMutHub, UniProt çıktıları). MCR-C etiketleri için ekip tablosu (`mcrc_published_variants_verified.csv`) var. D: üzerinde boş alan bugün yaklaşık 7,8 GB; 3 GB'ın altına düşmemeli.

### 3.4 Elde edebileceklerimiz

* BRENDA toplu dosyası (CC BY 4.0, JSON yaklaşık 79 MB, sürüm 2026.1): indirme formu lisansı "aktif kabul" onayı istiyor; bu onay ekibin kararıdır, indirilmedi. EC 1.1.1.* ve 1.2.1.* mutant kayıtlarını saymak için kullanılabilir; sonuç belirsiz (mutant sayısı bilinmiyor).
* SABIO-RK: ticari olmayan lisans; REST uç noktası bu ağdan çalışmadı; sayı alınamadı.
* Yazarlarla veri paylaşımı (meşru istek; yazışma yazarı kimlikleri her makalede ayrıca doğrulanmalı): Liu 2013/2016 (QIBEBT, CAS; Zhao G.): Şekil 3 ham değerleri, birim, iyileştirici olmayan klonlar; Kabasakal 2024 (Imperial, Murray; Kabasakal'ın bağlı kurumlarından biri Ankara'daki TARLA): varyant başına ham hız ölçümleri, tezdeki ek varyantlar; Son 2020/Ahn 2023 (KNU, Kim KJ): 20 alanin varyantının ham yüzdeleri; Cavuzic 2024 (LSU, Waldrop). Bu yol en çok onlarca etiket ekler; gerçeklik kontrolü için değerli, öğrenme için yetmez.
* EnzyExtractDB tam sürümü (EC 1.1.1.* paneller için AlphaFold + üç modelle puanlama gerektirir; LLM çıkarımı kalitesi örnek denetimi ister), dehidrojenaz/redüktaz makalelerinin ek tabloları (her biri bir küme sayılır; elle iş).
* Bilinmeyenler: Muir 2025 ADK veri deposu bulunamadı; Align 2025 PETase sonuçları yayımlanmamış görünüyor; Hollfelder dETM verisi konumu bulunamadı.

## 4. Döngünün tamamını gerçek ıslak laboratuvar verisinde göstermek: hedef seçimi ve karar noktaları

Önce iki farklı "gerçek" ayırmak lazım.

* Geriye dönük döngü: başkalarının zaten ölçtüğü verilerde (PafA, SrIRED, PcIRED, AmiE...) zero-shot, tur 1, güncelleme, tur 2'yi yeniden oynatmak. Veri gerçek ıslak laboratuvar verisidir; ama seçim etiketleri zaten bilinen bir listeden yapıldığı için ileriye dönük kanıt değildir. L1-B bunu 4 panelde yaptı (3 tur, 50 tekrar).
* İleriye dönük döngü: ekibin kendi tezgahında tur 1'i ölçmesi, güncelleyip tur 2'yi seçmesi. Bunun için hedef enzimin geni, ifade sistemi ve tahlili gerekir; ıslak laboratuvar sonraya bırakıldı.

Hedef seçenekleri:

| Seçenek | Geriye dönük döngü | İleriye dönük döngü | Dürüstçe söylenebilecek | Söylenemeyecek |
|---|---|---|---|---|
| A. MCR-C birincil, yöntem başka enzimlerde gösterilir | PafA, SrIRED, PcIRED, BglB (+AmiE) üzerinde | MCR-C tezgahı: tur 1 zs_rank karışık, güncelleme adımı değerlendirme, tur 2 yine zs_rank (ölçülmüş olanlar hariç) | zs_rank etiketsiz seçimi rastgeleyi geçiyor (+3,47 / 48); MCR-C'de etiketler öğrenme için yetersiz, değerlendirme için kullanılıyor | MCR-C'de güncellemenin kazandırdığı; ailenin gözetimli aktarımı |
| B. Alternatif birincil (SrIRED/PcIRED ya da PafA) | tam döngü, N = yüzlerce etiketle, güncelleme etkisi ölçülür (PafA'da GP +3 ile +5 isabet; SrIRED'de kayıp) | ekibin elinde gen/tahlil varsa; yoksa yok | döngünün tüm adımları gerçek veride yeniden oynatıldı; etki enzime bağlı | genellenebilirlik; MCR-C'ye aktarım |
| C. Karma: MCR-C ileriye dönük, B'deki enzimler geriye dönük | A ve B'nin geriye dönük kısmı | MCR-C | A'nın ve B'nin dürüst cümleleri bir arada; MCR-C etiketleri (12 sayısal) yalnız retrodiksiyon/negatif kontrol | MCR-C'de ileriye dönük tur sonucu yok (henüz) |

Danışmana ve ekibe düşen kararlar:

1. Birincil hedef MCR-C mi kalacak, yoksa tam döngü gösterimi başka enzimde mi yapılacak. Benim kişisel (ölçümle değil, gerekçeyle) önerim C: MCR-C'nin gerçek ıslak laboratuvar hedefi olarak kalması, çünkü ekibin tahlil bilgisi orada (NADPH 340 nm, WT 1,5-1,85 µmol/dk/mg) ve 5 bilinen iyileştirici var; yöntem iddiası ise yalnız geriye dönük panellere dayansın. Karar sizin.
2. İleriye dönük tur için tezgahta ne yapılabildiği: hangi enzimin geni, ifadesi ve tahlili hazır ya da hazırlanabilir. Bu belge bunu bilmiyor.
3. "Güncelleme" adımının raporda nasıl tanımlanacağı: öğrenme olarak mı, değerlendirme/yeniden sıralama olarak mı. Ölçümler öğrenme iddiasını (13 etikette) desteklemiyor.
4. Veri kullanım kararları: BRENDA lisans onayı, yazarlara istek e-postaları (kimin adına, hangi kurumdan), Codexis/Align'a klasör kimliği sorusu.
5. AmiE gibi taze bir panelin doğrulama için kullanılıp kullanılmayacağı (bölüm 5, gün 3-4) ve GOase'a bundan sonra dokunulmaması.

Rapor dili için sınırlar (metin değil, ilke): keşifle doğrulamayı ayırın; "zs_rank tavanı yaklaşık 0,35-0,55, literatürdeki tavan yaklaşık 0,49" gerçeğini saklamayın; "etiketlerle öğrenip geçtik" ifadesi bu ölçümlerle desteklenmez; geriye dönük ile ileriye dönük arasındaki farkı her yerde yazın; AmiE'nin üç substratı ve SrIRED/PcIRED'in aynı kümede olması gibi bağımsızlık sınırlarını belirtin.

## 5. Beş-yedi günlük plan

Süre ve emek tahminleri benim tahminimdir, ölçüm değildir. Tüm hesap CPU'dur; gömme/puanlama gerekirse GPU kilidi (`D:\ISEF2\_scratch\gpu_valid.lock`) alınır. Her hesaptan önce KRITERLER dosyası yazılıp SHA-256'sı kaydedilir; sonuçlar keşif ya da doğrulama olarak etiketlenir.

| Gün | İş | Emek (tahmin) | Kaynak | Kapı ve durdurma |
|---|---|---|---|---|
| 1 | Karar toplantısı (bölüm 4'teki 5 karar); yazarlara veri isteği e-postaları; BRENDA lisans onayı kararı; Align/Codexis'e klasör kimliği sorusu | ekipten 3-4 saat, danışman 1 saat | e-posta; hiçbiri hesap gerektirmez | G1: hedef seçeneği (A/B/C) yazılı mı. Yazılmadıysa varsayılan C ile devam. |
| 2 | MCR-C retrodiksiyonu (yalnız betimsel): zs_rank, Liu 2016'nın 12 sayısal varyantını ve Kabasakal'ın 6 ölü varyantını sıralayabiliyor mu; PdMCR eşlemeli 13 ek varyantla yan kontrol. Önce kriter dosyası | 3-4 saat | yerel tablo, CPU | G2: 5 iyileştirici ve 6 ölü ile AUROC'un güven aralığı 0,5'i kapsıyorsa "ayırt gücü gösterilemedi" yazılır (güç düşük, 5 iyileştirici); bu proje durdurma nedeni değil. |
| 2-3 | BRENDA onaylandıysa: yalnız sayım (EC 1.1.1.* ve 1.2.1.* mutant kayıtları, yaklaşık 79 MB) | 2-3 saat | disk: bir kez indir, 1 GB altı | G3: SDR-benzeri en az 10 yeni bağımsız küme çıkmazsa aile-aktarım sorusu kapatılır ve L3'ün "güç yetersiz" kararı kalıcı kalır. Çıkarsa L3 testi yeniden planlanır (yeni gün gerekir). |
| 3-4 | AmiE ACT ve PR üzerinde doğrulama (taze panel): M0, M1, M2a, M3 (+ M4a, gömme üretilebilirse) aynı donmuş menü ve kuralla. Ön kayıt SHA-256 önce; tek seferlik. AmiE IB ProteinGym betimsel analizinde görüldü, bu yüzden "taze" yalnız ACT/PR için; üç substrat tek birim sayılır | 1 gün (puanlama süresi ölçülmedi) | GPU kilidi gerekebilir (3 modelle puanlama; 346 aa), CPU değerlendirme | G4: sonuç keşifteki işareti (küçük N'de zarar, N >= 96'da küçük kazanç) taşıyorsa yalnız "tutarlı" denir; taşımıyorsa M1 tablosu "tekrarlanamadı" olarak işaretlenir. Tek enzim olduğundan hiçbir sonuç "doğrulandı" diye yazılmaz. |
| 4-5 | N > 192 genişletmesi (N = 384 ve 768): PafA, SrIRED (PcIRED 750 varyantlı olduğundan N = 768 mümkün değil; N = 384 ile sınırlı) üzerinde M1 ve M4a. Menü dışı, "keşif sonrası" etiketli | 1 gün | CPU, mevcut gömmeler | G5: N = 384'te M4a alt sınırı > 0 ve 3 enzimde pozitifse "yüzlerce etiketle kazanç var" notu düşülür; yoksa N > 192 seçeneği kapatılır. Her iki durumda MCR-C (13 etiket) için sonuç değişmez. |
| 5-6 (isteğe bağlı) | FSFP tarzı sıralama kayıplı LoRA ince ayar, N = 24 ve 48, PafA/SrIRED/PcIRED/BglB üzerinde zs_rank ile eşleşik karşılaştırma. Önce kriter dosyası | 1,5-2 gün | GPU kilidi; 8 GB bellek sınırı; yapılabilirlik ilk saatte denenir | G6: 8 GB'a sığmazsa ya da N = 24-48'de havuz alt sınırı <= 0 ise bırakılır. Literatür iddiasının (+0,1) bizim panellerde yeniden üretilip üretilemediğini söylemek yeterli. |
| 6 | Döngü yeniden oynatma: seçilen hedef enzimde zero-shot, tur 1, güncelleme, tur 2 için tek bir tablo ve grafik. A/C seçildiyse yalnız geriye dönük panellerde; B seçildiyse hedef enzimde | 3-4 saat | mevcut L1 kodu | G7: tablo yalnız ölçülmüş farkları içeriyorsa kabul. |
| 7 | Tampon; ikinci karar toplantısı; ekip özeti; EV yanma günlüğü kaydı (GOase) | 3 saat | - | Kalan işlerin takvimi. |

Durdurma ölçütleri (herhangi biri gerçekleşirse ilgili kolda durulur):

1. Disk boş alanı 3 GB'ın altına inerse indirme durur; toplam yeni indirme 1 GB'ı geçmez.
2. GPU kilidi başka bir işe aitse bekle, hiçbir süreç öldürülmez; 30 saniye aralıkla kilit deneme, aşırı beklemede CPU yoluna geç.
3. GOase ve track-B panellerine dokunulmaz; bu kural bu plan boyunca geçerli.
4. Bir ön kayıt dosyası değişmek zorunda kalırsa dosya düzenlenmez; sapma `SAPMA_<bileşen>.md` içine yazılır.
5. Yeni veri yalnız açık/lisanslı kaynaktan; ödeme duvarı aşılmaz (Liu 2016, Son 2020 ve Kabasakal tezi bu yüzden okunmadı; yazardan istenir).
6. Planın bütün kollarında sonuç "etiketle öğrenip zs_rank'i geçtik" olarak çıkmıyorsa, bu başarısızlık sayılmaz; bölüm 1.7'deki strateji (etiketsiz çizgi, etiketler değerlendirme için) geçerli kalır.

## 6. Açık işler ve sınırlar

* Üç bileşen de keşif etiketlidir; ön kayıtlar yazıldı ve hash'lendi (L1: `5311e06e...845eb6`, L2: `8d0da1bd...ec44c8`, L3: `KRITERLER_L3_2026-12-08.sha256`), ama çoklu karşılaştırma düzeltmesi yok.
* L1'de gömme yalnız PafA, SrIRED, PcIRED için var; M4 yalnız 3 birimle sınandı. SrIRED ve PcIRED aynı kümede olduğundan gerçek bağımsız birim sayısı daha da küçük.
* L3'te ridge ve F3 dışında öğrenici denenmedi; aile tanımı dizi/EC vekili.
* L2'de Liu 2016 sayıları ikincil (ekip paneli); BRENDA yüzdeleri ikincil kürasyon; SABIO-RK sayılamadı; AmiE figshare lisans alanı boş (makale CC BY).
* NucB sınıf etiketi kcat değil; ProteinGym panelleri alt örnekli ve bir kısmı enzim değil; bunlar yalnız duyarlılık.
* Bu belge, MCR-C'nin ıslak laboratuvar sonuçlarını öngörmez. zs_rank bu enzim için bile bağımsız enzimlerdeki bandın (0,35-0,55) altında ya da içinde çıkabilir; PcIRED'de 0,215.
