# L3 RAPORU: aileye özgü aktarım (SDR/NADPH oksidoredüktaz ailesi)

Tarih: 2026-12-08. Etiket: KEŞİF (doğrulama değildir). Ekip içi mühendislik notudur; yarışma raporu metni değildir.
Not: tablolardaki aralıklar `s04_post.py` yeniden hesabındandır (etkin küme sayısıyla); dondurulmuş `s03_eval.py` çıktısı (`L3_ozet_tablo.csv`) ile en çok ±0,003 farklıdır (bootstrap tohum etiketi ve etkin m); karar aynıdır.
Ön kayıt: `KRITERLER_L3_2026-12-08.md` (özeti `KRITERLER_L3_2026-12-08.sha256`, yazıldıktan sonra değiştirilmedi, özet doğrulandı). Sapmalar: `SAPMA_L3.md`. Kod: `D:\ISEF2\mcrc_v9\labelscarcity\`. Sonuç dosyaları: `D:\ISEF2\Plan\Plan_v9\labels\L3_*`. Çıktı özetleri: `L3_SHA256_ciktilar.txt`.

## 1. Sorunun kısa yanıtı

Soru: MCR-C'nin SDR/NADPH katlanmasına akraba enzimlerin varyant-düzeyi verisiyle eğitilen bir katman, genel (tüm enzimler) katmanın başaramadığı aile-içi aktarımı yapabilir mi?

Yanıt: Bu veriyle hayır; ve bunun ötesinde, sıkı SDR ailesinde soruyu yanıtlamak için yeterli bağımsız birim yok.

1. Elimizdeki tüm yerel etiketli veriyi topladığımızda sıkı SDR-benzeri aile (AILE1) yalnız 3 bağımsız kümedir (15 enzim, 17 panel, 294 varyant). İmin redüktazlarla gevşetilmiş aile (AILE2) 4 kümedir. Bu sayılarla tek yönlü kesin işaret-çevirme testinin alabileceği en küçük p-değeri m = 3 için 0,125, m = 4 için 0,0625'tir; yani p < 0,05'e matematiksel olarak ulaşılamaz. SDR ailesi için güç yetersizdir; hiçbir karar verilmedi.
2. Çıkarım yapabildiğimiz en dar aile AILE3'tür (SDR + IRED + EC 1.1.1.* NAD(P) oksidoredüktazlar; 47 enzim, 19 bağımsız küme, 73 panel, 2736 varyant). Birincil hipotez (F1: yalnız aile panelleriyle eğitilmiş ridge, kümeyi dışarıda bırakan doğrulama) başarısız: küme-düzeyi ΔSpearman (F1 - zs_rank) = -0,057, %95 GA [-0,125; +0,008], tek yönlü p (Δ > 0) = 0,937, kümelerin %42'sinde Δ > 0. Önceden yazılı ölme kuralı (ortalama Δ <= 0 ve GA üst sınırı < +0,02) tetiklendi: aileye özgü gözetimli ridge, bu veri bütçesinde zs_rank'in üzerine bir şey eklemiyor.
3. Aileyi daralttıkça iyileşme olmadı: F1 AILE4'te (EC 1.*, 76 etkin küme) -0,011, AILE3'te -0,057. Dar aile ile genel havuz (F2) farkı: AILE3'te -0,043 [-0,110; +0,025], AILE4'te -0,017 [-0,050; +0,013]; aile-özgülük (S4) hiçbir ailede sağlanmadı.
4. Aileye özgü ikame matrisi (F3, ağırlık 0,25) AILE3'te +0,007 [-0,016; +0,031] (belirsiz; bu ailede saptanabilir en küçük etki +0,032, yani +0,03'lük kazancı ancak sınırda görebilen bir güç) ve AILE4'te -0,004 [-0,015; +0,007] (ölme kuralı: GA üst sınırı < +0,02).
5. Genel katman F2 (tüm enzimlerle eğitilmiş ridge, başarısız katmanın yeniden üretimi) Spearman'da zs_rank'i geçmedi (AILE4: +0,007 [-0,018; +0,035]; AILE3: -0,014 [-0,041; +0,013]); yani önceki bulgu bu havuzda da yeniden üretildi (panel başına zs_rank ile korelasyonu ortalama 0,96).
6. GOase etiketleri açılmadı: bölüm 8'deki başarı koşulu hiçbir (aile, yöntem) için sağlanmadığından tek seferlik doğrulama hakkı kullanılmadı ve kilitli dış doğrulama korundu.

Yöntem sonucu (mühendislik yorumu): etiket kıtlığında aileye özgü gözetimli katman yerine zs_rank (etiketsiz) çizgisi korunmalı. Aile bilgisinin bir işe yarayacağı yol, düşük varyanslı eklemeli önsellerdir (F3 gibi); bunların +0,03'lük etkisini ayırt etmek için yaklaşık 20 SDR-benzeri bağımsız küme gerekir (bölüm 5-6).

## 2. Veri ve aile tanımı (etiketsiz, dizi düzeyinde)

Havuz (en az 5 tekli, WT referanslı, üç model skorlu): 860 panel, 12 002 varyant, 391 bağımsız küme (ekip kuralı v2.2: SW kimlik >= 0,30 VE kapsama >= 0,50 VE E <= 1e-5, single linkage; kod özeti depodakiyle aynı). Kaynaklar: EnzyArena 240 panel, MCKcat 435, EnzyExtractDB C2 178, yoğun paneller 6 (PafA, SrIRED, PcIRED, BglB, PjxA, GDH), Ssal-KRED 1 (bu çalışmada Ssal-KRED, ekibin üç modeliyle ilk kez puanlandı; 114 benzersiz tekli; GPU kilidi alındı ve bırakıldı).

SDR-benzerlik kuralı (etiketlere bakılmadan, kodda sabit): klasik TGxxxGxG veya genişletilmiş TGxxGxxG halkası (ilk 60 kalıntıda) ve 70-220 kalıntı aşağıda YxxxK; VEYA MCR-C alanıyla (550-1219) SW ham skoru >= 100. Aile merdiveni:

| Aile | Tanım | Enzim | Bağımsız küme | Panel | Varyant |
| --- | --- | --- | --- | --- | --- |
| AILE1 | SDR-benzeri (motif veya SW) | 15 | 3 | 17 | 294 |
| AILE2 | AILE1 + SrIRED, PcIRED | 17 | 4 | 19 | 2251 |
| AILE3 | AILE2 + EC 1.1.1.* | 47 | 19 | 73 | 2736 |
| AILE4 | AILE3 + EC 1.* | 131 | 77 | 209 | 3896 |
| TÜMÜ | F2 eğitim havuzu | 546 | 391 | 860 | 12 002 |

AILE1'in üç kümesi: küme 230 (8 enzim, 10 panel, 129 varyant; klasik SDR, HBDH benzerleri ve GDH), küme 305 (3 enzim, 3 panel, 29 varyant; genişletilmiş SDR), küme 390 (4 enzim, 4 panel, 136 varyant; Ssal-KRED dahil, genişletilmiş SDR). AILE2'ye eklenen küme 389 (SrIRED ve PcIRED, 2 panel, 1957 varyant) sayı olarak baskındır (ridge'de panel ağırlığı 1/sqrt(n) ile azaltıldı). İyileştirici (oran >= 1,5) sayısı: AILE1 43/294, AILE2 207/2251, AILE3 270/2736, AILE4 412/3896. AUROC'un tanımlı olduğu (n >= 10, her iki sınıf) panel sayısı: AILE1 6, AILE2 8, AILE3 13, AILE4 31.

Not: bu kuralla ProteinGym'in 217 hedef dizisinden hiçbiri SDR-benzeri çıkmadı (`L3_proteingym_aile_envanteri.csv`, etiketsiz); ProteinGym bu test için ek aile verisi sağlamıyor. NucB sıralı sınıf etiketlidir, ProteinGym WT referanssızdır; ikisi havuz dışıdır.

Kümeleme uyarısı: ekip kuralı (>= %30 kimlik ve E-değeri) çok muhafazakardır; küme 230 içindeki enzimler farklı işlevlere sahiptir ve süper-aile düzeyinde hepsi SDR'dir. "Bağımsız küme" sayısı bu yüzden bağımsız enzim aileleri değil, ekip kuralına göre birbirine bağlanmayan dizi grupları demektir; aile düzeyi sorusu için etkin bağımsızlık bu sayıdan da küçük olabilir.

## 3. Yöntem menüsü (önceden sabit)

M0 zs_rank (üç LLR sıra toplamı; yeniden hesabın depodaki zs_rank ile Spearman uyumu 184 panelde en az 0,9999999999999998, yoğun altı panelde 1,0000). F1: aile paneli ridge (F4 tarzı: LLR + panel içi yüzdelik + ikame + yapı bağlamı; alfa = 30 sabit; hedef panel içi oran yüzdeliği; ağırlık 1/sqrt(n)). F2: aynı model, tüm havuzla. F3: zs yüzdeliği + 0,25 x aileye özgü 6x6 sınıf log-oran matrisi (Laplace +1). Düzen: LOCO (birincil, test kümesinin tüm enzimleri eğitimde yok) ve LOEO (ikincil; aynı kümedeki akrabalar eğitimde kalır, sızıntılıdır). Ölçütler: Spearman (birincil), AUROC ve ilk-%10 isabeti (yardımcı). Toplulaştırma panel, enzim, küme sırasıyla ortalama; küme-düzeyi kümeli bootstrap (10 000) ve kesin işaret-çevirme (m <= 20; m > 20 için 200 000 Monte Carlo). Birim testleri (9 test) geçti (`L3_birim_testleri.json`).

## 4. Sonuçlar (LOCO, ΔSpearman = yöntem - zs_rank; küme düzeyi)

zs_rank düzeyi (kümeler arası ortalama Spearman): AILE1 0,378; AILE2 0,358; AILE3 0,337; AILE4 0,351. Bunlar daha önce bağımsız enzimlerde ölçülen 0,35-0,55 bandının alt ucundadır.

| Aile | m | Yöntem | Δ | %95 GA | p (Δ > 0) | Δ > 0 olan küme | Karar (önceden yazılı kural) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| AILE1 | 3 | F1 | -0,048 | [-0,112; -0,001] | 1,000 | %0 | güç yetersiz, karar yok |
| AILE1 | 3 | F2 | +0,011 | [-0,028; +0,065] | 0,500 | %33 | güç yetersiz |
| AILE1 | 3 | F3 | +0,010 | [-0,010; +0,022] | 0,250 | %67 | güç yetersiz |
| AILE2 | 4 | F1 | +0,024 | [-0,062; +0,133] | 0,375 | %50 | güç yetersiz |
| AILE2 | 4 | F2 | +0,011 | [-0,018; +0,048] | 0,375 | %50 | güç yetersiz |
| AILE2 | 4 | F3 | +0,014 | [+0,004; +0,022] | 0,125 | %75 | güç yetersiz (m = 4: p >= 0,0625) |
| AILE3 | 19 | F1 (birincil) | -0,057 | [-0,125; +0,008] | 0,937 | %42 | ÖLME |
| AILE3 | 19 | F2 | -0,014 | [-0,041; +0,013] | 0,838 | %42 | (genel katman; karar kuralı F1/F3 için) |
| AILE3 | 19 | F3 | +0,007 | [-0,016; +0,031] | 0,289 | %42 | belirsiz |
| AILE4 | 77 (etkin 76) | F1 | -0,011 | [-0,044; +0,027] | 0,710 | %38 | ÖLME (ortalama <= 0) |
| AILE4 | 77 (etkin 76) | F2 | +0,007 | [-0,018; +0,035] | 0,329 | %38 | (genel katman) |
| AILE4 | 77 (etkin 76) | F3 | -0,004 | [-0,015; +0,007] | 0,744 | %40 | ÖLME (GA üst sınırı < +0,02) |

Dar aile - genel havuz farkı (S4; küme düzeyi ΔSpearman, F1 - F2): AILE1 -0,059 [-0,084; -0,027] (m = 3), AILE2 +0,013 [-0,041; +0,081], AILE3 -0,043 [-0,110; +0,025], AILE4 -0,017 [-0,050; +0,013]. F3 - F2: AILE3 +0,021 [-0,009; +0,057], AILE4 -0,010 [-0,039; +0,015]. Hiçbir ailede alt sınır > 0 değildir; "aileye özgü" sözü verilemez. Holm düzeltmesi gerekmedi (hiçbir p < 0,05 yok).

Duyarlılık ve dürüstlük notları:
* LOEO (sızıntılı) sonuçlar LOCO ile aynı yönde: AILE3 F1 -0,048 [-0,118; +0,021], F3 +0,003 [-0,021; +0,028]; AILE4 F1 -0,007, F3 -0,004 (`L3_ozet_tablo.csv`). Sızıntı F1'e fayda sağlamadı.
* Küme baskınlığı: AILE3'te en çok panelli küme (230) çıkarılınca F1 ortalaması -0,064, F3 +0,006; tek küme çıkarma aralığı F1 [-0,073; -0,040], F3 [0,000; +0,014] (`L3_ozet_etkin_m.csv`). Sonuç tek kümeyle sürülmüyor.
* Dikkat çekici ama karar dışı: AILE2'de F1, küme 230'da +0,181 (IRED ve genişletilmiş SDR'lerle eğitilip klasik SDR'de test) kazandırdı, küme 390'da -0,088 kaybettirdi (`L3_kume_basina_delta_spearman.csv`); m = 4 olduğu için bu gürültüden ayırt edilemez. Bir hipotez olarak saklanabilir, bulgu değildir.
* Yardımcı ölçütlerde F2'nin AUROC'ta nominal bir artışı var (LOCO; AILE4 etkin 16 küme: +0,028 [+0,003; +0,056]; AILE3 etkin 6 küme: +0,028 [+0,003; +0,065]). Bu, ön kayıtta karar dışı bırakılmış yardımcı bir son noktadır; 3 ölçüt x 4 aile x 3 yöntem = 36 aralıktan biri olarak çoklu-karşılaştırma altında şans eseri olabilir, ilk-%10 isabetinde karşılığı yok (F2: +0,006 [0,000; +0,017]) ve bir sonuç olarak taşınmamalıdır; yeni, bağımsız veride sınanması gerekir.
* F1, F2, F3'ün panel başına zs_rank ile ortalama Spearman korelasyonu (AILE3, LOCO): F1 0,90; F2 0,96; F3 0,98. Öğrenen katmanlar zs_rank'ten çok uzaklaşmıyor ve uzaklaştıkları yerde (F1) kaybediyor.

## 5. Bağımsız enzim sayısı ve saptanabilir etki

Bağımsız küme (çıkarım birimi) sayıları: AILE1 3, AILE2 4, AILE3 19, AILE4 77 (ΔSpearman için etkin 76). Aynı enzim EnzyArena, MCKcat ve EnzyExtractDB'de tekrarlandığında küme kuralı tek birime topluyor; yine de her küme içinde ortalama 3-8 panel olabiliyor (AILE3: küme başına panel medyanı 3, en çok 10; küme başına varyant medyanı 30).

Saptanabilir en küçük etki (MDE; %80 güç, tek yönlü alfa = 0,05, SD gözlenen küme-düzeyi Δ dağılımından; küçük m'de SD'nin kendisi belirsiz):

| Aile | Yöntem | m | SD(Δ) | MDE (Spearman) | +0,03 için gereken küme | +0,02 için gereken küme |
| --- | --- | --- | --- | --- | --- | --- |
| AILE1 | F1 | 3 | 0,058 | 0,132 | 23 | 51 |
| AILE1 | F3 | 3 | 0,018 | 0,041 | 2 | 5 |
| AILE2 | F1 | 4 | 0,113 | 0,188 | 88 | 197 |
| AILE2 | F3 | 4 | 0,011 | 0,019 | 1 | 2 |
| AILE3 | F1 | 19 | 0,154 | 0,092 | 163 | 368 |
| AILE3 | F3 | 19 | 0,054 | 0,032 | 20 | 44 |
| AILE4 | F1 | 76 | 0,158 | 0,046 | 172 | 387 |
| AILE4 | F3 | 76 | 0,048 | 0,014 | 16 | 36 |

Okuma: (a) AILE1 ve AILE2'de m = 3-4 olduğundan MDE ve SD tahminleri anlamsızdır (F3'ün küçük SD'si 3-4 küme üzerinden hesaplandığı için güvenilmez); bu ailelerde güç yetersizdir. Önceden yazılı kural gereği +0,03 ΔSpearman'ı saptayamayan her ailede "güç yetersiz" yazılır: AILE1, AILE2 (m < 10 olduğundan) ve AILE3'te F1 (MDE 0,092) bu kapsamdadır. (b) AILE3'te F3 için MDE 0,032, yani +0,03'lük etkiyi yalnızca sınırda saptayabilen bir güç. (c) F1 türü esnek öğrenicinin Δ'sı kümeler arasında çok değişkendir (SD yaklaşık 0,15); +0,03'ü saptamak için yüzlerce küme gerekir, bu SDR ailesinde bulunabilecek bir sayı değildir. F3 türü düşük varyanslı eklemeli ön için yaklaşık 20 küme yeterlidir. (d) Gözlenen F1 etkisi negatif olduğundan, daha fazla veri F1'in sıfırdan yukarı çıkacağını göstermez; ancak SD büyük olduğundan küçük bir pozitif etkiyi de dışlayamayız (AILE3'te F1 GA üst sınırı +0,008, yani +0,02'nin üzerindeki kazancı dışlıyoruz; bu AILE3 ve bu menü için geçerlidir, sıkı SDR için değildir).

## 6. Bu testi güçlü kılmak için gereken public veri (indirme yapılmadı)

Hedef: sıkı SDR-benzeri (AILE1) ailede en az 20-25 bağımsız küme (ekip küme kuralıyla), her kümede en az 30 tekli ikame, aynı kaynakta ölçülmüş WT referansı ve kinetik veya enzim aktivitesi okuması, panel başına en az 3 iyileştirici (AUROC ve isabet ölçütleri için). Mevcut yerel kaynaklar bu sayıya ulaşmıyor (3 küme). Gereken veri türleri ve adaylar (hepsi ek doğrulama ister; dosya içeriği ve lisans indirilmeden doğrulanmadı):
1. EnzyExtractDB tam sürümü (Wei ve ark., Protein Sci 2025; veri CC BY-NC 4.0, ekibin eski taramasına göre): yerelde yalnız C2 süzgecinden geçen panellerin puanları var; EC 1.1.1.* ve SDR-benzeri tüm paneller (WT satırı olanlar) için AlphaFold yapısı ile üç modelle puanlama gerekir. Yerel eski taramada panel kuralını geçen 490 panelin 23'ü EC 1.1.1'dir; bu sayı ek veriyle büyüyebilir ama LLM çıkarımı kalitesi elle örnek denetimi ister.
2. BRENDA ve SABIO-RK mutant kcat kayıtları, EnzyArena ve MCKcat dışındaki (UniProt, mutasyon) çiftleri: SDR, KRED, alkol dehidrojenaz ve aldo-keto redüktazlar için EC 1.1.1.* ve 1.2.1.* süzgeciyle ham kayıt çekimi; lisans koşulu kaynak sitesinden doğrulanmalı.
3. Hollfelder grubu lrDMS-IRED paketi (SrIRED, PcIRED; Zenodo 14544486, CC-BY-4.0; yerelde var): yalnız 2 küme; diğer substratlar aynı enzim, yeni bağımsız birim eklemez.
4. Ssal-KRED kütüphaneleri (yerelde var): tek küme; tek ketoredüktaz kütüphanesi.
5. Dehidrojenaz/redüktaz yönlendirilmiş evrim ve ML güdümlü mühendislik makalelerinin ek tabloları (ör. ekibin literatür taramasında geçen TbSADH ortam sıcaklığı aktivitesi çalışması, Chem Commun 2017, doi 10.1039/c7cc05377k, veri varlığı doğrulanmadı): her makalede 10-100 tekli ikame ve WT ölçümü bulunabilir; her biri bir küme sayılır; toplanması elle iş ister.
6. Kıyas amaçlı: bu test için ProteinGym ek aile verisi vermiyor (217 hedef dizinin hiçbiri SDR-benzeri değil); FLIP2 IRED ve NucB zaten yerelde sayılan sistemlerdir.

Pratik hedef: yukarıdaki kaynaklardan SDR-benzeri en az 10 yeni küme eklenirse AILE1/AILE2 testi çıkarım için eşik olan m >= 10'a ulaşır; F3 türü ön için +0,03 ΔSpearman'ı saptayacak güce (yaklaşık 20 küme) yaklaşmak için 15-20 küme gerekir; F1 türü esnek öğrenici için bu SDR ailesinde ulaşılabilir bir güç yoktur.

## 7. Sınırlamalar

* Aile tanımı dizi-düzeyi vekildir (motif ve SW); AILE3 ve AILE4 EC numarasına dayanır ve EC bilgisi EnzyArena, MCKcat, EnzyExtractDB tablolarından gelir (hatalı eşleme olabilir). AILE3 "SDR ailesi" değil, NAD(P) bağımlı oksidoredüktazların geniş bir kümesidir.
* Etiket türleri karışıktır (kcat, kcat/Km, NADPH 340 nm eğimi, çıkarılmış kinetik); iyileştirici eşiği 1,5 sabit.
* Panel başına küçük n (AILE3'te 73 panelin 41'i n < 10): AUROC ve isabet ölçütleri çoğu panelde tanımsız; bu yüzden birincil son nokta Spearman'dı.
* MCKcat ve EnzyArena kaynakları BRENDA/SABIO türevidir; yayın yanlılığı iyileştirici oranını yükseltir ve aynı enzim için panel çoğalması olabilir (küme düzeyinde ortalama alınarak giderildi).
* Ridge, alfa ve ağırlık ayarlanmadı (ön kayıtla sabit); başka bir öğrenici (ör. küçük gradyan artırma, panel-içi sıralama kayıplı model) denenmedi; "hiçbir öğrenici işe yaramaz" iddiası bu çalışmadan çıkmaz, yalnız menüdeki F1/F3 için sonuçlar vardır.
* GOase kullanılmadı; MCR-C etiketleri (5 iyileştirici) hiçbir hesapta kullanılmadı; Liu 2016 verisi açılmadı.
* Disk/GPU: yeni indirme yalnız Ssal-KRED AlphaFold yapısı (küçük); GPU kilidi alınıp bırakıldı.

## 8. Dosyalar

* Ön kayıt: `D:\ISEF2\Plan\Plan_v9\labels\KRITERLER_L3_2026-12-08.md`, `.sha256`; sapma: `SAPMA_L3.md`.
* Üyelik ve envanter: `L3_enzim_aile_uyeligi.csv`, `L3_panel_envanteri.csv`, `L3_kume.json`, `L3_bagimsiz_birim_sayimi.csv`, `L3_proteingym_aile_envanteri.csv`.
* Sonuçlar: `L3_panel_sonuclari.csv` (panel başına), `L3_ozet_tablo.csv` (dondurulmuş betik çıktısı), `L3_ozet_etkin_m.csv` (NaN düzeltmeli, baskınlık, güç), `L3_kume_basina_delta_spearman.csv`, `L3_zs_uyum_kontrolu.json`, `L3_birim_testleri.json`.
* Kod: `D:\ISEF2\mcrc_v9\labelscarcity\` (`l3data.py`, `l3lib.py`, `s00_score_ssal.py`, `s01_family.py`, `s02_tests.py`, `s03_eval.py`, `s04_post.py`, `s05_pg_inventory.py`, `s06_zs_check.py`). Ara dosyalar: `D:\ISEF2\_scratch\l3\`.
