# P3 RAPORU: ikame tipi ve yon (neden sorusu)

Tarih: 2026-12-08. Durum: kesif/betimleme; hicbir bulgu dogrulama degildir, hepsi hipotez uretir. Plan: `P3_PLAN.md` (hesaptan once yazildi, degistirilmedi; plandaki bir yazim hatasi "ucr LLR" oldugu gibi birakildi). Kod: `D:\ISEF2\mcrc_v10\why\p3\`. Tablolar: `D:\ISEF2\Plan\Plan_v10\why\P3\`. Dondurulmus kod ve MCR-C (malonil-CoA redüktaz) etiketleri kullanilmadi.

## 0. Ne yapildi, ne yapilmadi

Plandaki A0-A8 analizlerinin hepsi calistirildi. Plana sonradan, A1 ve A6 tablolarini gorduktan SONRA iki analiz eklendi ve bu nedenle ikincil sayilmalidir: A4b (tek parametreli basit oncel: mutant sinif, WT sinifi, mutant G/P ikilisi) ve A5b (mutant-aa profillerinin enzimler arasi uyumu ve konum yari-bolmeli gurultu tavani). A8 plana yazili, ancak "AmiE zeta > 0,30" kolu ayri hesaplandi. Toplam: yaklasik 150 oncel x havuz x test grubu hucresi (A4 + A4b), yuzlerce lift/kismi-korelasyon satiri; bu cokluk nedeniyle tek tek "anlamli" denmedi, etki buyuklugu ve kume-bootstrap %95 GA verildi. Etiket: MCR-C etiketi yok; AmiE, GOase ve diger tum etiketli setler kesif verisi olarak kullanildi, hicbiri son bir yontemi ayarlamak icin kullanilmadi.

### Iyilestirici tanimi (tam)
* Oran >= 1,5 x WT (ekibin birincil tanimi): PafA, SrIRED, PcIRED, BglB, PjxA, GDH, GOase (good15), EnzyArena (kcat ve kcat/Km, WT degerli, panel basina en az 10 varyant; 177 panel, 2.353 varyant, 243 iyilestirici), EnzyExtractDB C2 (178 panel, 1.485 varyant, 161 iyilestirici), B hatti panelleri (127 varyant, yalniz egitim/betimleme).
* AmiE: zeta > 0,15 (kilitli birincil); ACT 88, PR 120, IB 483 iyilestirici. Uc substrat tek enzimdir ve havuzlu ozetlerde tek kume sayilir.
* ProteinGym: WT referansi yok; panel icinde y_rank >= 0,95 (ilk %5) VEKIL etiketi, yalniz Activity tipi paneller (AMIE_PSEAE paneli AmiE ile ortustugu icin cikarildi): 32 panel, 66.194 varyant, 3.249 vekil pozitif, 26 kume. Bu etiket iyilestirici degildir; "PG-vekil" diye ayri raporlanir.
* Bagimsiz birim = enzim kumesi (EV `clusters_ev.json`; PG icin `clusters_pg.json`; GOase ve AmiE kendi kumeleri; SrIRED ile PcIRED ayni kume). Iyilestirici tasiyan kume sayisi: doyurucu tarama (DMS) 5 (PafA, SrIRED+PcIRED, BglB, GOase, AmiE), EnzyArena 36 (toplam 70), C2 40 (toplam 109), PG-vekil 25 (toplam 26).
* Panel ici zs: uc LLR'nin panel ici sira toplami; yuzdelik = sira / n. Verili zs_rank ile Spearman 1,00 (PafA, GOase, AmiE-ACT).
* "Iyilestirici payi artisi" (lift): panelde sinif k icindeki iyilestirici sayisi / panel iyilestirici sayisi, bolu panel taban oranina gore beklenen pay; paneller kume icinde, kumeler birbirine esit agirlikli; lift = sum(gozlenen pay) / sum(beklenen pay); %95 GA kume-bootstrap (B = 2000). Bu olcu buyuk panellerin (AmiE, GOase, PG) baskinligini onler, ama az iyilestiricili kumelerde gurultuludur.

## 1. Kisa cevap (neden)

1. Ikame sinifi/yonu iyilestirici durumunu cok az aciklar. Kume-esit agirlikli lift degerleri genelde 0,8-1,3 araligindadir ve GA'lari cogu zaman 1'i icerir (bolum 3). Dort kaynakta (DMS 5 kume, EnzyArena 36, C2 40, PG-vekil 25) ayni yonde tutarli olan etkiler azdir ve kucuktur.
2. Sinif tablosu enzimler ve kaynaklar arasinda tasinmaz. 139 (test grubu x egitim havuzu x model) hucresinde, test kumesi egitimden cikarilarak, onselin tek basina panel-ici AUROC ortalamasi kaynak-disi 0,499, kaynak-ici 0,503'tur. GA'si sifiri dislayan pozitif 11 hucre, negatif 12 hucre vardir; pozitiflerin 5'i PG-vekil icinde PG'den ogrenilen onseldir (en iyisi 0,552) ve etiket anlami ayni (bolum 5).
3. Onseli zs_rank ile birlestirmek ortalamada AUROC'u dusurur: zs + 0,25 x onsel farki medyan -0,005, 0,5 icin -0,016, 1,0 icin -0,042; 139 hucrenin %22/%19/%18'inde pozitif, GA'si sifirin ustunde olan 4/1/0, altinda olan 46/58/68. Yogun 8 panelde ilk-26 isabeti: zs 39; 108 birlesimin medyani 28 (aralik 16-43), yalniz 2'si 39'un ustunde (ikisi de EnzyArena'dan ogrenilen fizikokimyasal onsel, 40 ve 43).
4. S4 onselinin PafA'da -4 isabet vermesinin nedeni olculdu ve yeniden uretildi (6 -> 2 isabet): onsel yalniz 13 ayri deger alir, PafA'nin %91,5'i mutant Gly veya Val oldugu icin "NQSTH>GP" hucresi (133 varyant, hepsi Gly) en ust onsel degerini alip ilk 26'nin 15'ini doldurur (ilk 26'da 21 Gly varyanti, zs'te 11); kesifteki "GP" sutunu fiilen Gly'dir (77 Gly, 14 Pro; Gly'de 17 iyilestirici, bunlarin 7'si tek bir enzim kumesinden) ve PafA'da Gly iyilestirici orani %2,8'dir (13/467, lift 0,30). Sinif tablosu kesif kaynagindaki literatur secilimi ile (mutant Ala payi %44) hedefin tarama bilesimi (PafA'da Gly+Val) arasindaki uyumsuzlugu tasidi (bolum 6).
5. zs_rank, "korunmus/benzer kalinti yonune" ait egilimlerin buyuk kismini zaten kodlar (AVILMC ve NQSTH mutantlarinin avantaji zs kosullu lift'te 1,0'a iner; MSA konsensus yonu ile zs arasi Spearman 0,85-0,92), ama mutant G/P cezasi ve buyuk hacim kaybi cezasi zs'ten sonra da kalir (DMS'te mutant G/P 0,46 -> 0,43; hacim <= -60 A^3: 0,46 -> 0,47). Bu kalan kisim kucuk ve buyuk olcude tek enzime (PafA) dayanir (bolum 7).
6. Konum ikameden baskindir, ama yalniz bazi enzimlerde: AmiE'de iyilestiriciler konumda kumelenir (konum yari-bolme AUROC 0,76 / 0,70 / 0,90), PafA, BglB, GOase ve IRED'lerde kumelenme rastgelelik duzeyindedir (0,48-0,56). Ikame sinifi kahini (ayni enzimin etiketleriyle, konum-gruplu CV) PafA'da 0,64-0,71, diger enzimlerde 0,43-0,59'dur (GOase'ta 4 iyilestirici nedeniyle anlamsiz). AmiE'de ilk-26 isabetlerinin 7/5/4 konumda toplanmasi bu konum kumelenmesiyle uyumludur (bolum 8).

## 2. Veri ozeti

| Grup | Panel | Kume (iyilestirici tasiyan / toplam) | Varyant | Iyilestirici | Taban orani |
|---|---|---|---|---|---|
| DMS (PafA, SrIRED, PcIRED, BglB, GOase, AmiE x3) | 8 | 5 / 5 | 29.022 | 1.008 | 0,035 |
| EnzyArena | 177 | 36 / 70 | 2.353 | 243 | 0,103 |
| C2 | 178 | 40 / 109 | 1.485 | 161 | 0,108 |
| PG-vekil (Activity) | 32 | 25 / 26 | 66.194 | 3.249 | 0,049 |
| Kucuk (PjxA, GDH, B hatti; yalniz egitim) | 5 | 4 / 5 | 271 | 13 | 0,048 |

Bilesim (`A0_mutant_aa_composition_by_group.csv`): doyurucu DMS'te her mutant aa yaklasik %5 (Gly %6,3, Val %6,7); EnzyArena'da mutant Ala %44,2 (alanin taramasi); C2'de %48,3; PafA'da Gly %46,0, Val %45,6, Ala %8,4, Ser 1 varyant (Gly+Val %91,5). Yani sinif tablolari "ne denendigini" da icerir.

## 3. Sinif duzeyi iyilestirici payi artisi (A1, A2)

Dosyalar: `A1_A2_lift_{DMS,EA,C2,PG_proxy,RATIO_ALL}.csv`, `A1_20x20_*.csv`. Lift [%95 GA]; parantez: iyilestirici tasiyan kume sayisi.

Mutant sinifi:

| Mutant sinif | DMS (5) | EnzyArena (36) | C2 (40) | PG-vekil (25) |
|---|---|---|---|---|
| AVILMC | 1,15 [0,86; 1,43] | 0,98 [0,83; 1,13] | 0,94 [0,75; 1,12] | 1,11 [1,02; 1,19] |
| FWY | 0,92 [0,50; 1,41] | 1,32 [0,63; 2,15] | 1,25 [0,58; 2,08] | 1,00 [0,84; 1,17] |
| NQSTH | 1,25 [0,96; 1,76] | 1,00 [0,59; 1,45] | 1,10 [0,58; 1,67] | 0,99 [0,93; 1,04] |
| KR | 0,87 [0,23; 1,43] | 0,98 [0,44; 1,36] | 0,34 [0,08; 0,69] | 1,04 [0,87; 1,21] |
| DE | 0,98 [0,31; 1,62] | 0,89 [0,18; 1,98] | 0,87 [0,23; 1,77] | 0,85 [0,69; 1,00] |
| GP | 0,46 [0,27; 0,94] | 0,77 [0,37; 1,39] | 2,00 [0,73; 2,49] (13 varyant) | 0,80 [0,62; 1,00] |

Gozlem: yalniz mutant G/P icin DMS'te ve PG-vekilde ayni yonde (lift < 1) bir desen var; EnzyArena'da nokta tahmini 0,77 (GA 1'i icerir), C2'de 13 varyanta dayanan 2,00. DMS'te mutant G/P lift'i 5/5 kumede 1'in altindadir (ama buyuklukler esit degil: PafA 0,29; BglB 0,78; PcIRED 0,74; AmiE ACT/PR/IB 1,14/0,92/0,84 ile 1 civari; SrIRED 1,11; GOase'ta 4 iyilestiricinin hicbiri G/P degil). Havuzlu DMS degeri 0,46, beklenen payi buyuk olan PafA (Gly-agirlikli) tarafindan surulur; bu nedenle "bes enzimde tutarli" degil "bes enzimde isaret tutarli, buyukluk PafA'ya dayali" denmelidir. WT sinifinda (6) hicbir sinifin GA'si dort kaynakta birden 1'den ayrilmaz; tek yonlu tutarli olan PG-vekilde WT NQSTH 1,19 [1,08; 1,30] (kumelerin %79'u > 1) ve WT AVILMC 0,89 [0,80; 0,98].

Ikame duzeyi: mutant aa (20) lift'leri DMS'te 0,12 (W, PafA/GOase kaynakli) ile 2,51 (M) arasinda, GA'lar cok genis; EnzyArena, C2, PG-vekil ve DMS arasinda mutant-aa lift siralamasi uyumsuzdur (A5 ve A5b). 20x20 yumusatilmis tablolarda DMS ile EnzyArena arasi Spearman 0,13 (236 hucre) ve yeterince dolu hucrelerde (DMS n >= 20, EA n >= 3) 0,04 (89 hucre): hucre duzeyinde ortak bilgi yok. RATIO_ALL'da en yuksek yumusatilmis 20x20 hucreler (V>N 3,26; S>Y 2,91; H>Y 2,83; I>M 2,78; A>D 2,72; her biri 45-137 varyant) enzim-ozgul sicak noktalara dayanir ve diger kaynaklarda dogrulanmadi.

Fizikokimyasal degisim (kullanilan olcekler: Kyte-Doolittle ve Zamyatnin hacmi; magazadaki d_hydro, d_vol, d_chg ile 1e-13 duzeyinde dogrulandi):
* Hacim kaybi >= 60 A^3 (buyuk kalintidan kucuge): DMS 0,46 [0,24; 0,76] (5 kume, 3.279 varyant, kumelerin %20'si > 1); PG-vekil 0,86 [0,75; 0,99]; EnzyArena 0,90 [0,66; 1,15]; C2 1,31 [0,90; 1,76]. Yani DMS'teki ceza diger kaynaklarda tekrarlanmadi.
* Hidropatide >= 4 birim dusus (hidrofilik yone): PG-vekil 0,71 [0,63; 0,79] (25 kume, yalniz %8 > 1; en tutarli etki); DMS 1,13 [0,33; 2,41]; EnzyArena 1,62 [0,58; 3,23]; C2 0,91 [0,24; 1,73].
* Pozitif yuk kazanimi (+1): EnzyArena 0,56 [0,27; 0,82], C2 0,65 [0,36; 0,92], havuzlu (RATIO_ALL, 39 kume) 0,61 [0,42; 0,80]; DMS 1,10 [0,78; 1,42] ve PG-vekil 1,05 [0,93; 1,15] ayni yonde degil. Literatur kcat etiketlerinde ortak, doyurucu taramalarda yok: bu fark kaynak/etiket turune ait olabilir (neden test edilmedi).
* Yuk degisimi olmayan ikameler: havuzlu 1,12 [1,03; 1,22]; PG-vekil 1,01.

## 4. Yon (A3)

### 4.1 MSA'ya gore konsensusa dogru / uzakta (3 enzim: PafA, SrIRED, BglB; ColabFold MSA'lari, Neff 4.890 / 6.133 / 6.050; 960 / 631 / 551 varyant kullanildi, SrIRED'de bosluk orani > %50 sutunlar atildi)

LOR = ln((f_mut + 0,01) / (f_wt + 0,01)); "dogru" LOR > 0.

| Olcu | PafA | SrIRED | BglB |
|---|---|---|---|
| lift, dogru (LOR > 0) | 1,67 [1,00; 2,43] (98 var.) | 2,13 [0,95; 3,49] (62) | 2,06 [1,38; 2,93] (106) |
| lift, uzak (LOR < 0) | 0,92 [0,84; 1,00] | 0,88 [0,74; 1,01] | 0,75 [0,59; 0,91] |
| lift, dogru, zs kosullu | 1,31 | 1,33 | 1,30 |
| mutant = sutun konsensusu ve WT degil | 1,33 (41) | 2,29 (32) | 3,58 [2,05; 5,50] (29) |
| ayni, zs kosullu | 1,02 | 1,42 | 2,31 |
| AUROC LOR / zs | 0,622 / 0,627 | 0,653 / 0,636 | 0,697 / 0,682 |
| Spearman(LOR, zs) | 0,85 | 0,85 | 0,92 |
| kismi Spearman (LOR, iyilestirici \| zs) | 0,027 | 0,064 | 0,080 |
| konum-ici AUROC LOR / zs | 0,53 / 0,60 | 0,62 / 0,64 | 0,65 / 0,59 |

Yorum (gozlem): konsensusa dogru yon uc enzimde de iyilestirici payini yaklasik iki kat artirir, ve bu zs ile buyuk olcude paylasilir (lift zs'e kosullandiginda 1,3'e iner, ama 1'e inmez). LOR tek basina zs kadar iyi ayirir (0,62-0,70) ve zs'ten bagimsiz katkisi kucuktur (kismi korelasyon 0,03-0,08). Uc enzim, uc bagimsiz kume; alt kume sayilari (29-41 varyant) kucuktur. Konum-ici AUROC'ta BglB'de LOR zs'ten yuksek (0,65 / 0,59), SrIRED'de biraz dusuk (0,62 / 0,64), PafA'da dusuk (0,53 / 0,60); konum sayisi 28-81. MSA yalniz bu uc enzimde var; AmiE, GOase ve IRED esi (PcIRED) icin yok.

### 4.2 LLR isaretine gore (tum kaynaklar)

PG-vekil (25 kume): kac modelin LLR'si > 0 ise lift 0/3 icin 0,86 [0,81; 0,90], 1/3 icin 1,33, 2/3 icin 1,72, 3/3 icin 2,37 [1,97; 2,87]. DMS (5 kume): 0/3 icin 0,71 [0,47; 0,92]; 1/3 1,36; 2/3 3,48 [1,60; 7,36]; 3/3 1,92 [0,91; 4,07] (642 varyant; monoton degil). EnzyArena'da 3/3 icin 14 varyant, lift 3,02 [0,85; 5,88]; C2'de 3/3 icin 14 varyant, 0 iyilestirici. Yani "dogal yone" etkisi PG-vekilde monoton ve tutarli, DMS'te ayni yonde ama monoton degil, EnzyArena/C2'de kanit yok. (`A3_direction_LLR_sign.csv`)

## 5. Sinif onselinin aktarimi (A4, A4b)

Yontem: her test kumesi egitim havuzundan cikarilarak (kume-disarida; DMS icin enzim-disarida) onsel ogrenildi. Modeller: S4rep (EnzyArena havuzlu Laplace 6x6, S4'un birebir yeniden uretimi; tablo S4_tablo.json ile max fark 0,0), L6 (kume-esit log-lift, 36 hucre), Lmt (mutant aa), L20 (20x20, toplamsala dogru yumusatma), Phys (hidropati/hacim/yuk ofsetli lojistik, ridge 1,0), Lcm (mutant sinif), Lcw (WT sinifi), Lgp (mutant G/P ikili). Havuzlar: EnzyArena, C2, DMS, RATIO (EnzyArena+C2+DMS+kucuk), PG-vekil. Olcu: panel-ici AUROC, kume ortalamasi, kume bootstrap GA. Tum satirlar: `A4_transfer_cluster_summary.csv`, `A4b_simple_priors_cluster_summary.csv`, panel duzeyi `A4_transfer_panel_level.csv`, `A4b_simple_priors_panel_level.csv`.

Test gruplari ve zs AUROC'u (kume ortalamasi): DMS 0,716 (5 kume), EnzyArena 0,588 (35), C2 0,629 (10), PG-vekil 0,661 (25).

Bulgular:
* Onsel tek basina: ortalama AUROC 0,499 (kaynak-disi) ve 0,503 (kaynak-ici); 139 hucrede medyan 0,499. GA'si sifiri dislayan pozitifler: PG<-PG (L6 0,552 [0,534; 0,570], L20 0,537, Phys 0,532, Lcw 0,526, Lcm 0,520), DMS<-PG (L20 0,570 [0,509; 0,630]), DMS<-{DMS, EA, PG} Lgp (0,548 [0,503; 0,618]), C2<-DMS Lmt (0,666 [0,549; 0,785], 10 kume) ve PG<-EA Lgp (0,511). GA'si sifiri dislayan negatifler: 12 hucre (ornegin EA<-EA Lmt 0,412; DMS<-RATIO L6 0,464; PG<-EA S4rep 0,478 [0,459; 0,496]).
* DMS<-{DMS,EA,PG} Lgp pozitifligi PafA'dan gelir: Lgp'nin panel AUROC'u PafA 0,679, GOase 0,549, digerleri 0,49-0,51; zs ile birlestirmede AUROC farki +0,007 [-0,002; 0,022] ve ilk-26 toplam 38 (zs 39). Yani basit bir "mutant G/P cezasi" PafA'da ise yariyor, diger yedi panelde etkisiz.
* Birlestirme: yukaridaki istatistikler (kisa cevap madde 3). En iyi senaryolarda bile (kume-ici PG onseli) birlesim AUROC'u zs'in altinda: ornegin PG<-PG L6: onsel 0,552, ama zs + 0,25 x onsel farki -0,001 [-0,006; 0,003].
* Ilk-26 isabeti, yogun 8 panelde (`A4_DMS_hits26_sums.csv`): zs = 39 (PafA 6, SrIRED 4, PcIRED 5, BglB 4, AmiE ACT/PR/IB 10/6/4, GOase 0). 108 birlesimde medyan 28, aralik 16-43. Mekanizma: ucuncu bir bilesenin AUROC'u 0,5'e yakinsa, zs'in sivri ust ucundaki siraya gurultu ekler; ilk-26 gibi dar dilimler, AUROC'tan daha cok etkilenir.
* Gozlem: onsel kaynagi ve agirlik semasi degisince ayni enzimde yon degisir: PafA'da S4-benzeri havuzlu-sayim onseli yalnizca DMS'ten (PafA haric) ogrenilince AUROC 0,58 ve 4'lu toplam 6 isabet; tum oranli kaynaklardan (PafA haric) 0,70 ve 7 isabet; ancak ayni verinin kume-esit agirlikli L6 surumunde RATIO havuzu PafA'da 0,40 verir. Tek enzimde bu fark, tablonun agirlik semasina duyarliligini, yani aktarilmadigini gosterir.

Aktarimin neden basarisiz oldugunun olculebilir bilesenleri: (i) ayni mutant aa'nin lift profili enzimler arasinda uyumsuz: 8 DMS paneli arasinda, ayni sistemden olmayan 24 cift icin mutant-aa Spearman ortalamasi -0,095 (medyan -0,12; bes bagimsiz enzimde -0,106); mutant sinif duzeyinde -0,021; WT-aa duzeyinde +0,018 (`A5b_profile_agreement.json`). Ayni sistemin okumalari uyumlu (AmiE ACT-PR 0,81; SrIRED-PcIRED sinif duzeyi 0,71). (ii) Ayni panelin konumlari ikiye bolununce iki yarinin profil uyumu da dusuk: mutant aa icin ortalama 0,17, mutant sinif icin 0,28 (Spearman-Brown ile tam veri icin kabaca 0,29 ve 0,44); yani ornek buyuklugu (az iyilestirici) profilin kendisini zor olcer; enzimler arasi uyumun sifira yakin olmasi "enzimler farkli" ile "olcum gurultulu"yu tam ayiramaz. (iii) Siniflar karisik: "AVILMC" ile "GP" gibi siniflar, hidrofobiklik ve hacim bakimindan heterojen.

## 6. S4 onseli PafA'da neden zarar verdi (A5; tanisal, tasarim degisikligi degil)

Dosya: `A5_S4_diagnosis.json`, `A5_cells_PafA_vs_EA.csv`.

* Yeniden uretim: EnzyArena tablosu (177 panel, 2.353 varyant, 243 iyilestirici) ve n/iyi sayilari S4_tablo.json ile birebir; PafA ilk-26: zs 6 isabet, S4 (4'lu sira toplami) 2 isabet; onsel tek basina 0/26, AUROC 0,374.
* Bilesim: PafA mutantlari Gly 467, Val 463, Ala 85, Ser 1. Dolu hucre 13/36; onsel 13 ayri deger alir. "NQSTH>GP" hucresi (WT S/T/N/Q/H -> Gly; 133 varyant) kesif tablosunda en yuksek log-oran (-0,85) hucresidir ve S4 ilk-26'nin 15'ini doldurur; ilk-26'da 21 Gly (zs'te 11 Gly, 11 Val, 4 Ala). zs'in 4 isabeti (V70A, A390V, A397V, A165G) listeden dustu; yerine 16 varyant girdi (14'u Gly), hepsi iyilestirici degil.
* PafA'da Gly: 13/467 = %2,8 iyilestirici (lift 0,30); Val 67/463 = %14,5; Ala 16/85 = %18,8. PafA iyilestiricileri: Val 67, Ala 16, Gly 13. Gly'nin zs ile AUROC'u mutant Gly altkumesinde 0,683, Val altkumesinde 0,584, Ala altkumesinde 0,673: zs bu bilesimde zaten isliyor.
* Kesifte mutant Gly: 77 varyant (19 kume), 17 iyilestirici (%22,1); iyilestiriciler 9 kume ve 13 panelden gelir: bir kumede 7, ikisinde 2'ser, altisinda 1'er. Mutant Pro: 14 varyant, 0 iyilestirici; mutant Ala: 1.039 varyant, 91 iyilestirici (%8,8). S4 "GP" sutunu bu nedenle fiilen "Gly"dir ve 6-29 varyantlik hucrelerdir (Laplace +1/+1 duzeltmesi bu ornek buyuklugunde kucuk). Kume-esit agirlikli ayni olcude (kume basina bir oy) EnzyArena mutant G/P lift'i 0,77 [0,37; 1,39]'dur: S4'un havuzlu sayimi tek bir enzim kumesinin Gly sonuclarini buyuttu.
* Kesif bilesimi: EnzyArena'da mutant Ala payi %44,2 (iyilestiricilerde %37,4, iyilestirici olmayanlarda %44,9). Literatur mutantlari yazarlarin sectigi (alanin taramasi, rasyonel tasarim) ikamelerdir; sinif orani "ikamenin dogal iyilestirme olasiligi"ndan cok "neyin denendigi"ni yansitir. Secilim mekanizmasi bu veride dogrudan olculemedi (hipotez).
* PafA ve kesif ayni hucrelerde ters sirali: 12 hucrede (PafA n >= 20) hucre iyilestirici orani Spearman'i -0,14. Ornegin AVILMC>GP: PafA %2,1 (3/146), EnzyArena %8,7 (2/23); NQSTH>GP: PafA %3,8 (5/133), EnzyArena %27,8 (5/18).
* Tanisal varyantlar (hepsi PafA'da, ayni tek enzim, n = 26; kanit degil): kesif sadece EnzyArena + C2 iken 4'lu 2 isabet; yalniz DMS (PafA haric) 6; oranli tum kaynaklar (PafA haric) 7; mutant aa (20 duzey, G ve P ayri, EnzyArena'dan) 7 isabet ve AUROC 0,402. Yani sayilar, onselin tanimina ve agirlik semasina duyarlidir.
* Etki tek basina "G ve P'yi birlestirmek" degildir: 20 duzeyli mutant-aa onseli PafA'da AUROC 0,40'tir (hala ters yonlu), ama 4'lu toplamda 7 isabet verir; bu ikisinin nedeni bu veriyle ayristirilamadi (n = 26'da isabet sayisi gurultuludur).

## 7. zs_rank bu egilimleri zaten kodluyor mu (A6)

Dosyalar: `A6_lift_raw_vs_given_zs.csv`, `A6_partial_spearman_*.csv`, `A6_within_enzyme_CV_zs_vs_zs_plus_class.csv`, `A6_composition_*.csv`.

* zs'e kosullu lift (beklenen: grup icinde panel-ofsetli lojistik, zs dogrusal+kare): DMS'te mutant AVILMC 1,15 -> 0,99; mutant NQSTH 1,25 -> 1,02; PG'de mutant AVILMC 1,11 -> 1,01; PG'de hidropati <= -4: 0,71 -> 0,86 [0,77; 0,95] (yarisi aciklanir). Aciklanmayan: DMS mutant G/P 0,46 -> 0,43 [0,25; 0,91]; DMS hacim <= -60: 0,46 -> 0,47 [0,23; 0,76]; C2 mutant KR 0,34 -> 0,35 [0,08; 0,70].
* Kismi Spearman (zs yuzdeligi ve karesi cikarilmis; DMS'te 5 kume): mutant G/P ham -0,050 [-0,131; -0,007] -> kismi -0,042 [-0,120; 0,000]; |hacim degisimi| ham -0,058 -> kismi -0,032 [-0,059; -0,006]; diger degiskenlerde |kismi| <= 0,034 ve GA sifiri icerir (mutant Gly -0,034 [-0,115; 0,015]; |hidropati degisimi| +0,018; hacim degisimi +0,025 [-0,003; 0,058]). PG-vekil (25 kume): tum |kismi| < 0,015 (en buyuk: mutant NQSTH -0,013 [-0,021; -0,004], hacim degisimi +0,014 [0,004; 0,024]). EnzyArena ve C2 panelleri cogunlukla < 30 varyant; kismi korelasyon orada anlamsiz oldugu icin hesaplanmadi (yalniz lift tabanli kosullama kullanildi).
* Enzim-ici ust sinir (konum-gruplu 5x5 CV, ayni enzimin etiketleriyle ogrenilen mutant aa + WT aa + fizikokimyasal degiskenler, ridge): AUROC zs lojistik -> zs + sinif: PafA 0,580 -> 0,750 (+0,170); SrIRED -0,034; PcIRED +0,033; BglB +0,019; GOase -0,029 (4 iyilestirici); AmiE ACT -0,004, PR -0,006, IB -0,038. PafA disinda ortalama yaklasik -0,008. Sinif tek basina: PafA 0,727, digerleri 0,16-0,59 (GOase 4 iyilestirici, anlamsiz). Yani ayni enzimin kendi etiketleriyle bile sinif bilgisi yalnizca PafA'da (Gly/Val/Ala tarama bilesimi nedeniyle) buyuk ek bilgi verdi.
* zs ust %10'unun bilesimi (DMS, 5 kume): mutant FWY payi zs ust %10'da 0,465 kat (tum varyantlara gore), iyilestiricilerde 0,92 kat; mutant G/P zs'te 0,78 kat, iyilestiricilerde 0,46 kat; AVILMC 1,08 / 1,15 kat; NQSTH 1,15 / 1,25 kat; KR 1,30 / 0,87 kat. Yani zs, KR'yi hafif one cikarir ve FWY'yi belirgin kisarken iyilestiriciler FWY'de kisilmez; bu uyumsuzluk kucuk ve tek kume sayisi (5) ile sinirli.

## 8. Konum mu, ikame mi (A7)

Dosya: `A7_position_vs_substitution.csv`. 8 DMS paneli, 5 bagimsiz enzim.

| Panel | zs AUROC | Konum yari-bolme AUROC | Mutant-aa kahini (CV) | Mutant sinif (CV) | 20x20 (CV) | Konum-ici AUROC zs | Iyilestiricilerin konum paylasma orani (rastgele) |
|---|---|---|---|---|---|---|---|
| PafA | 0,633 | 0,503 | 0,649 | 0,640 | 0,714 | 0,612 | 0,10 (0,09) |
| SrIRED | 0,647 | 0,557 | 0,555 | 0,528 | 0,479 | 0,652 | 0,33 (0,21) |
| PcIRED | 0,556 | 0,556 | 0,549 | 0,484 | 0,518 | 0,638 | 0,31 (0,21) |
| BglB | 0,682 | 0,479 | 0,585 | 0,456 | 0,440 | 0,589 | 0,11 (0,35) |
| GOase | 0,866 | 0,497 | 0,162 | 0,368 | 0,700 | 0,708 (4 konum) | 0,00 (0,01) |
| AmiE ACT | 0,861 | 0,764 | 0,473 | 0,426 | 0,500 | 0,750 | 0,66 (0,21) |
| AmiE PR | 0,828 | 0,700 | 0,591 | 0,519 | 0,569 | 0,683 | 0,63 (0,29) |
| AmiE IB | 0,705 | 0,896 | 0,482 | 0,472 | 0,510 | 0,628 | 0,93 (0,75) |

Gozlem: yalniz AmiE'de iyilestiriciler konumda toplaniyor (konum yari-bolme AUROC'u zs'i IB'de asiyor); PafA, BglB, GOase'ta konum bilgisi rastgele duzeyde. Ikame-sinif kahini (mutant aa / sinif / 20x20) PafA ve (4 iyilestiricili) GOase disinda hicbir panelde 0,6'yi gecmez. GOase satirlarinda 4 iyilestirici var; sayilar anlamsizdir. Konum-ici (konum sabit) AUROC'ta zs 0,59-0,75 verir; ayni olcude fizikokimyasal degisim ancak PafA'da (hidropati 0,894, hacim 0,894; Gly/Val/Ala bilesimine bagli) yuksektir. Bu AmiE sonucunu (ilk-26'nin 7/5/4 konumda toplanmasi) aciklar: iyilestiriciler konumda kumelendigi icin ilk-26 az sayida konumun farkli ikamelerinden olusur. (Not: konum-LOO kullanilsaydi AUROC dusuk yanli cikardi; yari-bolme ve konum-gruplu CV kullanildi.)

## 9. Duyarlilik (A8)

`A8_threshold_sensitivity.csv`. Mutant G/P lift'i esige gore: DMS (5 kume): iyilestirici >= 1,0x (AmiE zeta > 0): 0,65 [0,57; 0,80]; >= 1,5x: 0,46 [0,27; 0,93]; >= 2,0x (AmiE zeta > 0,30): 0,60 [0,32; 1,13]. PG-vekil (25 kume): ilk %10 0,82 [0,70; 0,95]; ilk %5 0,80 [0,61; 1,01]; ilk %2 0,65 [0,44; 0,87]. EnzyArena: 1,00 / 0,77 / 0,80 (hepsinde GA 1'i icerir); C2 1,93 [1,11; 2,76] / 2,00 / 1,60 (8-20 varyant). AmiE yalniz zeta > 0,30 (tek kume): mutant sinif lift'i AVILMC 1,33, FWY 0,56, NQSTH 1,13, KR 0,21, DE 1,75, GP 0,38 (GA yok: tek kume). Yonler esikle degismiyor; buyuklukler degisiyor.

## 10. Sinirlar

* Dogrudan: doyurucu tarama yalniz 5 bagimsiz enzim kumesi (AmiE tek, uc substrat); PafA tarama bilesimi Gly+Val agirlikli ve havuzlu istatistikleri suruyor; GOase 4 iyilestirici.
* EnzyArena/C2 panelleri kucuk (cogu < 30 varyant) ve literatur secilimli; C2 etiketleri LLM cikarimli; mutant G/P hucreleri 13-77 varyant.
* PG-vekil etiketi iyilestirici degil; "ilk %5" bir uygunluk vekilidir (kararlilik/ifade ile karisabilir).
* MSA yalniz PafA, SrIRED, BglB icin; SrIRED varyantlarinin yaklasik yarisi bosluk filtresiyle atildi.
* zs'e kosullu lift, parametrik (zs dogrusal+kare) bir beklenen deger kullanir; zs ile ilgili dogrusal olmayan etkiler tam yakalanmayabilir.
* Cok sayida karsilastirma; GA'lar kume-bootstrap, ancak az kumeli gruplarda (DMS 5) %95 GA'nin kapsama garantisi zayiftir.
* A4b ve A5b sonuc gorulduktan sonra eklendi; dolayisiyla bu iki analizdeki yonler onceden belirlenmis degil.
* Bellek kitligi nedeniyle bazi calistirmalar yeniden denendi (retry.sh); sonuclar etkilenmedi (ayni tohum, ayni kod).

## 11. Daha iyi bir yontem icin hipotezler (hepsi test edilmemis; her biri YENI enzimlerde sinanacak)

H1. Gelecekteki yontem kesif tablosu ogrenen (literatur-cikarimli EnzyArena/C2 sayimina dayali) bir ikame onseli icermemeli. Kanit: 139 hucrede kaynak-disi onsel AUROC 0,499; S4 yeniden uretiminde PafA 6 -> 2; EnzyArena Gly iyilestirici orani %22 (77 varyant, 9 kume, birinde 7) kume-esit lift 0,77; mutant Ala payi %44 (secilim). Test: yeni doyurucu tarama enzimlerinde (tercihen >= 8 bagimsiz kume) kume-disarida egitilmis herhangi bir onselin zs'e eklenmesi; birincil olcu zs'e gore AUROC ve ilk-k farki, kume-bootstrap GA'nin alt siniri > 0 olmali; yeni enzimde bu bilgi etiketli olmayan veriden (yalniz diger enzimlerden) gelmeli. Bu hipotez negatif sonucu da kayit altina alir.

H2. Ucuncu bir bilesen, siralama toplamina degil, "ek elek" olarak zs'ten sonra kullanilmali. Kanit: 108 birlesimde ilk-26 isabeti medyan 28 (zs 39) ve yalniz 2'si ustun; AUROC'ta bile ortalama kayip; mekanizma sira toplaminin dar uc dilimi sulandirmasi. Test: yeni enzimlerde "zs'in ilk %5'ini yalniz kesin bir veto kuraliyla (ornegin LLR'si cok dusuk, ya da hacim kaybi cok buyuk) filtrele" ile "sira toplami" karsilastir; olcu ilk-26 isabeti, esli (paired) kume-bootstrap. Veto kurali yeni enzim etiketi gorulmeden onceden yazilmali.

H3. Mutant G/P cezasi ve buyuk hacim kaybi cezasi zs'ten sonra bile kaliyor (kosullu lift 0,43 ve 0,47; kismi Spearman -0,042 ve -0,032), ancak etkinin buyuklugu enzime bagli (PafA 0,30, AmiE ~1,0) ve kendi basina AUROC 0,548 (PafA 0,679, digerleri 0,49-0,55). Beklenen ek kazanc AUROC +0,007 duzeyinde. Test: bu cezanin H2'deki gibi veto olarak yeni enzimlerde etkisini ve yonunun tekrarlandigini sinamak; basari olcutu "yon tekrari" (mutant G/P lift < 1) >= %75 yeni kumede; buyukluk icin degil yon icin guc hesabi yapilmali. Kucuk beklenen kazanc nedeniyle onceligi dusuk.

H4. Konum bilgisi, ikame bilgisinden daha cok isi yariyor, ama enzime bagli: AmiE'de konum yari-bolme AUROC 0,70-0,90, diger enzimlerde 0,48-0,56; ikame sinifi kahini PafA disinda <= 0,6. Test (yeni enzimlerde): zs'i iki asamali yap (once konum puani, sonra konum icinde ikame siralamasi) ve ilk-k listesinin farkli konum sayisini hem izle hem raporla; olcu, ilk-k isabeti ve isabetlerin farkli konum sayisi. Konum puaninin ne olabilecegi baska merceklerin (yapi, korunmusluk) konusudur; bu mercekten yalniz "ikame sinifi konumun yerini tutmaz" cikar.

H5. Aile konsensusu yonu zs ile buyuk olcude cakisir (Spearman 0,85-0,92; kismi 0,03-0,08) ama konsensus-mutant altkumesi zs kosullu 1,0-2,3 kat; bu nedenle ayri bir MSA bileseni beklenen kazanc kucuk; ekibin onceki "MSA LOR uyesi sistematik artirmadi" bulgusuyla uyumlu. Test: MSA'si olan yeni enzimlerde "mutant = sutun konsensusu" alt kumesini zs'in ilk %10'u icinde oncelikli sirala; olcu o alt kumenin isabet orani ve zs'e kosullu lift (kumeler arasi >= 5 enzim, her enzimde alt kume >= 30 varyant olmak kosuluyla).

H6. Degerlendirme tarafi: iyilestirici orani taban oranina ve ikame bilesimine duyarli; rapor ederken (i) "ayni bilesimde rastgele" taban cizgisi (mutant-aa bilesimi korunarak), (ii) kume-esit lift ve (iii) toleransli varyantlar icinde iyilestirici payi birlikte verilmeli. Kanit: PafA'da Gly+Val %91,5 ve EnzyArena'da Ala %44; havuzlu lift tek enzime baglanabiliyor (DMS G/P 0,46 vs bes kumede 0,29-1,14). Test: yeni enzim panellerinde sistem ve taban cizgileri ayni bilesimde kiyaslanmali.

Her hipotezin ortak kosulu: yeni enzimde etiketler bu rapordaki herhangi bir ayarlama icin kullanilmamali; esikler ve kurallar etiket gorulmeden yazilmali; bagimsiz birim enzim kumesi sayilmali; hit sayisi 26 gibi dar bir dilimde gozlenen farklar (PafA'da 6 -> 2) tek enzimde kanit sayilmamali.

## 12. Dosyalar

Kod: `D:\ISEF2\mcrc_v10\why\p3\` (common.py, lift.py, run_a1_a2.py, run_a3_direction.py, msa_bglb.py, run_a4_transfer.py, run_a4b_simple.py, run_a5_s4.py, run_a5b_noise.py, run_a6_zs_encoding.py, run_a7_position.py, run_a8_sens.py, make_summary.py, retry.sh, README.md).
Tablolar: `D:\ISEF2\Plan\Plan_v10\why\P3\` (A0_*, A1_*, A1_A2_lift_*, A3_*, A4_*, A4b_*, A5_*, A5b_*, A6_*, A7_*, A8_*, P3_summary_numbers.json).
