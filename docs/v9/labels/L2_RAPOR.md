# L2 raporu: etiket yokluğu için veri ve alternatif hedef taraması (2026-12-08)

Durum: kesifsel (exploratory). Ön-kayıt: `KRITERLER_L2_2026-12-08.md` (SHA-256 `8d0da1bd9d16160f1293f826efa47c1cbabd28614e255c4ed974f8ad22ec44c8`), sapmalar: `SAPMA_L2.md`. Kanıt düzeyleri: A = veri sayfası, API yanıtı, yerel dosya veya tam metin okundu/hesaplandı; B = yalnız özet; C = ikincil kaynak. Kural uyumu: yalnız D: yazıldı; indirme toplamı 27 MB (üst sınır 300 MB); diskte boş yer 8,1 GB; GPU kullanılmadı; GOase ve track-B panellerinin etiketlerine bakılmadı ve indirilmedi.

Önceki taramalarda (A_yeni_veri.md, B_yerel_envanter.md, lit_sweep_result.json) zaten bulunan PafA, SrIRED, PcIRED, Ssal-KRED, DAAO-2024, DHFR, BglB, GDH, PjxA, NucB, MCKcat, EnzyExtractDB, EnzEngDB, GOase ve DeltaCata-DB kayıtları bu raporda yinelenmedi; yalnız yeni veya genişletilen bulgular verildi.

## 0. Kısa bulgu listesi

1. MCR-C ve bütün malonil-CoA reduktaz ailesi için UniProt "Mutagenesis" ek açıklaması yok (A). UniProt 2026_04: EC 1.2.1.75 ile 41 giriş, "malonyl-CoA reductase" adıyla 53 giriş, bunlardan 0 tanesinde ft_mutagen. Aile listesi 56 giriş (Chloroflexus A9WIU3 ve Q6QQP7, Roseiflexus A7NN59, Metallosphaera sedula Msed_0709 = A4YEN2, Sulfurisphaera tokodaii Q96YK1, Erythrobacter A0A6I4UL23 vb.); yalnız iki tanesi Swiss-Prot (Q96YK1, A4YEN2) ve ikisinde de mutagenezis kaydı yok. Mutagenezis ek açıklamaları yalnız Swiss-Prot girişlerinde kürasyonla yapıldığından TrEMBL girişlerinde (A9WIU3) beklenen sonuç budur.
2. MCR-C'nin kendi etiketli varyantı toplam 21 genotip: 13 tekli + 8 çoklu (Liu 2016: 5 tekli + 7 çoklu; Liu 2013: 2 tekli + 1 çift; Kabasakal 2024: 6 tekli). Yalnız Liu 2016'nın 12 genotipinin sayısal özgül aktivitesi var (birim doğrulanmadı); diğerleri nitel (ölü, benzer). Ailenin ortologları ve komşuları eklenince en fazla yaklaşık 57 genotip: bu, tablo 2'de ayrıntılı. Hepsi birlikte bile "binlerce" ile kıyaslanamaz.
3. Yeni ve işe yarar bir MCR-ailesi veri noktası: BRENDA EC 1.2.1.75 sayfasında Porphyrobacter/Erythrobacter dokdonensis MCR (A0A1A7BFR5; Son 2020) için 20 alanin varyantının WT'ye göre yaklaşık aktivitesi var (A, BRENDA sayfası okundu; asıl makale ödeme duvarında). Bunların hizalamayla A9WIU3'e eşlenmesi yapıldı (`L2_pdmcr_esleme.json`): C-alanındaki 15 varyantın 13'ünde WT kalıntısı A9WIU3'te aynı; 2'sinde farklı (M662A, R1166A); 5'i N-alanında (MCR-C dışı). Eşleme, Kabasakal'ın ölü varyantlarıyla tutarlı: R741A (PdMCR, <%5) = R734A (A9WIU3, ölü); R780A (neredeyse inaktif) = R773A (ölü); Y738A (~%10) = Y731A (ölü). Ayrıca ekibin tablosundaki "R789A (çözülmemiş)" kaydı BRENDA'da R780A olarak geçiyor; "R789A" büyük olasılıkla başka bir numaralama veya yazım farkı (varsayım, kanıt değil).
4. Etiket-zengin yeni veri: (a) AmiE amidaz (Wrenbeck 2017) üç substratta ~6.600 tekli (ProteinGym'de yalnız isobutiramid var; asetamid ve propiyonamid yeni); (b) Align pilotundaki Codexis "Imine reductase" klasörü: 4.035 diziyle SDR ailesinden bir enzim (ama dizisi etiketle çelişiyor, bölüm 4.2); (c) DAAO çok-substratlı EP-Seq 2025/2026: 5.800 tekli x 5 substrat, 432 sinonim WT-referans satırı ve replikat sütunları; (d) FLIP2 paketi (TrpB 228.298 satır, CC BY 4.0, 113,8 MB); (e) G6PD (NADP+ bağlayan Rossmann enzimi) için MaveDB'de CC0, 9.504 birleşik işlev skoru; (f) TadA-Bench (~410 bin protein-düzeyi etiket, çok turlu doğrudan evrim "replay"). Kinetik (kcat) düzeyinde yeni binlik bir tekli kümesi bulunamadı; kcat için yine tek ciddi aday PafA.
5. SABIO-RK verisi ticari olmayan amaçla serbest, CC BY değil (A: kullanım koşulları sayfası okundu); REST uç noktası bu ortamdan çalışmadı (302 yönlendirme, "bulunamadı"). BRENDA CC BY 4.0, sürüm 2026.1, JSON 79,35 MB; indirme, lisansı "aktif kabul" onay kutusuyla yapılıyor; bu onay ekibin kararıdır, bu yüzden toplu dosya indirilmedi.
6. Alternatif hedef önerisi (bölüm 5): SrIRED+PcIRED (NADPH, aynı 340 nm okuması), AmiE (en büyük ve en temiz tekli kümesi), PafA kcat (tek gerçek kcat). Yardımcı: Codexis SDR (aile uyumu), DAAO çok-substrat (aktivite-ifade ayrımı), TrpB (epistasis/çok-az-etiket "replay"). GOase kâğıt üstünde en güçlü aday (6.686 tekli) ama kilitli dış doğrulama paneli; ancak kilit kalkınca düşünülebilir.

## 1. Yöntem

- Sorgular: UniProt REST (sayılar ve TSV; betik `D:\ISEF2\mcrc_v9\labelscarcity\l2_uniprot_sorgulari.py`, çıktı `L2_uniprot.json`), BRENDA enzyme.php (EC 1.2.1.75), SABIO-RK terimler sayfası, MaveDB API, Zenodo API, Hugging Face API, GitHub API, RCSB API, Europe PMC (arama ve tam metin), PubMed (arama).
- İndirilen ve yerelde yeniden hesaplanan dosyalar: `data\` altında (AmiE 3 dosya; FLIP2 küçük enzim dosyaları ve README'ler; DAAO çok-substrat tablosu; Align pilotundan 4 üstveri + IRED/amilaz eğitim tabloları; VenusMutHub activity klasörünün 50 dosyası; UniProt JSON/TSV). SHA-256 listesi: `L2_SHA256_indirilenler.txt` (83 dosya). Sayımlar: `l2_dosya_sayimlari.py` -> `L2_sayimlar.json`; `l2_pdmcr_esleme.py` -> `L2_pdmcr_esleme.json`; `l2_sdr_benzerlik.py` -> `L2_sdr_benzerlik.json`.
- İyileştirici tanımı veri kümesine göre değişir; "WT'den iyi" ile "≥1,5x" aynı şey değildir ve her satırda hangisinin verildiği yazılı.
- Arama terimlerinde mcr-1, colistin veya EptA geçen sorgu çalıştırılmadı; yalnız "malonyl-CoA reductase" yazıldı.

## 2. MCR-C ailesi: yayımlanmış her etiketli varyant

### 2.1 Varyant dökümü

| # | Kaynak | Enzim / alan | Etiketli varyant | Okuma | Değer | Kanıt |
|---|---|---|---|---|---|---|
| 1 | Liu 2016, Metab Eng 34:104; PMID 26791242 | C. aurantiacus MCR-C (A9WIU3 numarası) | 12 genotip: tekli N940S, K1106R, S1114R, N940V, K1106W; çoklu N940V/K1106W, N940V/S1114R, K1106W/S1114R, N940V/K1106W/S1114R, L818P/N940S, A763T/T979A/S1114R, V739A/L843Q/S1114R | saflaştırılmış His6-MCR-C özgül aktivite | WT 1,51; tekliler 1,70-2,75x; çokluların 1,56-5,54x; birim doğrulanmadı | B (özet) + ekip paneli `mcrc_published_variants_verified.csv` (L01-L12, A olarak okundu); makale ödeme duvarında, tam metni okunmadı |
| 2 | Liu 2013, PLoS One 8:e75554; PMC3779250 | MCR-C parçası | G554R (WT'ye benzer), G579R (ölü), Y737G/K741G (çift, ölü) | LC-MS ürün tespiti | nitel | A (Results ve Şekil 5 metni okundu; çubuk değerleri metinden okunamıyor) |
| 3 | Liu 2013 | MCR-N (kapsam dışı) | G5R (hafif azalmış), G16R (ölü), Y171G/K175G (çift, ölü) | aynı | nitel | A |
| 4 | Kabasakal 2024, Biochimie; PMID 37952891; PDB 8A8T, 8AEO, 8AEQ, 8AER, 8AET | MCR-C 550-1219 | 6 tekli: R734A, R734Q, R773A, R773Q, Y731A, E779W, hepsi ölü | NADPH oksidasyonu 340 nm | WT 1,85 ± 0,22 µmol/dk/mg (n=5); varyantlar saptanamadı | A (ekip tablosu satırları R01-R06); makale bu oturumda yeniden okunmadı |
| 5 | Son 2020, Environ Microbiol; PMID 31814251 (BRENDA ref. 762978) | P. dokdonensis MCR (A0A1A7BFR5), ortolog; C-alanı yaklaşık %52 özdeş (ekip notu) | 20 alanin tekli (15 C-alanı, 5 N-alanı): I798A, K748A, K802A, K926A, L790A, M662A, N740A, N805A, R1166A, R741A, R780A, R794A, S726A, Y738A, Y744A; K195A, R188A, T178A, Y185A, Y191A | WT'ye göre aktivite | "~%95", "<%5", "neredeyse inaktif" gibi aralıklar | A (BRENDA sayfası) / makale C |
| 6 | Liang 2019, Green Chem 21:6103 (BRENDA ref. 763124) | N940V/K1106W/S1114R | 1 üçlü | katalitik verimlilik | WT'nin 14,2 katı (BRENDA yorumu) | C |
| 7 | Chang 2020, Catalysts 10:203 (BRENDA ref. 762880) | aynı üçlü | 1 | C-ucu aktivitesi | 5,54 kat (ikincil alıntı) | C |
| 8 | Konak/titre karşılaştırmaları: Lertsriwong 2025 (WT 60 vs 330 mg/L), Zhang Y 2023 (0,43 vs 1,29 g/L), Chang 2021, Lai 2021 (~1,75x), Fina 2021 (P. pastoris'te negatif), Lee 2018, Kim 2022, Li 2026 | aynı üçlü, tam uzunlukta veya bölünmüş | yeni varyant yok | 3-HP titresi veya ham ekstre | enzim etiketi sayılmaz | A (lit_sweep ve ekip tablosu) |
| 9 | Zhang X 2023 mBio; PMC10470521 | Roseiflexus castenholzii MCR (A7NN59, 1229 aa; PDB 8HI4-8HI6) | E576A, W574A/E576A, W574A/E576A/F579A | yalnız oligomer durumu | aktivite ölçülmedi | A |
| 10 | Ahn 2023, Int J Biol Macromol; PMID 37146856 | C. aurantiacus tam uzunluk | bağlayıcı esnekliği/uzatma yapıları (nokta ikame değil) | aktivite | yaklaşık 2 kat artış | B |
| 11 | Cavuzic 2024, BBA Proteins (C-alanı; PMID 39019246, PMC12786355) ve N-alanı (PMID 38122963) | MCR-C ve MCR-N | varyant yok (yalnız WT kinetik mekanizma) | kinetik | WT | A (C-alanı tam metni tarandı: "mutant" yalnız Liu 2016'dan alıntı olarak geçiyor) |
| 12 | Komşu: E. coli YdfG (P39831; EC 1.1.1.298 malonik semialdehit reduktaz = serin dehidrogenaz, NADP+ SDR) | SDR | UniProt'ta 8 mutagenezis ek açıklaması = 13 değişim (Y141A/F; F185A/H/L/W; R189A/K; 247-248 eksik; R247K; Q248A/N/eksik) | serin üzerinde işlev kaybı veya katalitik verimlilikte kat düşüş | MSA üzerinde değil, serin üzerinde ölçülmüş | A (UniProt) |
| 13 | Komşu: Msed_0709 (A4YEN2), S. tokodaii MCR (Q96YK1; PDB 4DPK-4DPM, Demmer 2013), Msed_1993 (A4YI81, MSR) | arkeal MCR / MSR | etiketli varyant yok (UniProt, BRENDA) | - | - | A |
| 14 | Kabasakal tezi (Imperial, DOI 10.25560/78744): "site-directed mutagenesis and kinetics" | MCR-C | makaledeki 6 varyanttan fazlası olup olmadığı bilinmiyor | - | - | B (özet); PDF betikle indirilemedi (Spiral içerik uç noktası 500 verdi) |

### 2.2 Toplam sayım

| Küme | Tekli | Çoklu | Sayısal etiketli | Not |
|---|---|---|---|---|
| MCR-C (A9WIU3 550-1219): Liu 2016 + Liu 2013 + Kabasakal 2024 | 13 | 8 | 12 (yalnız Liu 2016) | önceki "yaklaşık 13 etiketli varyant" bilgisi tekli sayısıdır; çoklu dahil 21 |
| + MCR-N tekli/çoklu (kapsam dışı) | 2 | 1 | 0 | Liu 2013 |
| + PdMCR ortolog alaninleri (MCR-C bölgesine eşlenen 15, bunların 13'ünde WT kalıntısı aynı) | 20 (15 C-alanı) | 0 | 0 (aralıklı yüzdeler) | Son 2020 / BRENDA |
| + YdfG (komşu SDR) | 13 | 0 | kısmen (kat düşüş) | UniProt |
| Toplam (aile ve komşu, üst sınır) | yaklaşık 48 | 9 | 12 | yaklaşık 57 genotip |

Yorum: sürekli, nicel ve MCR-C'ye ait etiket sayısı 12'dir, hepsi bir makaleden ve bir tahlilden gelir; 5 tekli iyileştirici içerir. MCR-C üzerinde gözetimli öğrenme için bu yetersizdir (daha önce de öyleydi); yeni olan, ortolog düzeyinde 13 ek "nitel" etiketin bulunması ve numaralama eşlemesinin yapılmış olmasıdır.

### 2.3 Ek etiket kaynaklarının durumu

| Kaynak | Sonuç | Kanıt |
|---|---|---|
| UniProt Mutagenesis (MCR ailesi) | 0 | A |
| UniProt Mutagenesis (SDR, Pfam PF00106) | 766 gözden geçirilmiş girişten 41'inde, toplam 213 ek açıklama; yalnız 45'i "kat" veya "%" içeriyor; metin biçiminde, standart değil. Gözden geçirilmemiş girişlerde 0 | A |
| UniProt Mutagenesis (tüm EC 1.*, gözden geçirilmiş) | 1.472 giriş, 6.871 ek açıklama, 1.346'sı kat/% içeriyor; "iyileşme" bildiren bir alt küme metin madenciliğiyle çıkarılabilir ama LLM-benzeri kontrol gerektirir | A |
| BRENDA EC 1.2.1.75 "Protein Variants" | PdMCR 20 alanin + üçlü için 4 kayıt; kcat: 2-50 s-1 aralığı (WT), 7,81 ve 18,6 s-1 (NADPH, tam uzunluk / C-ucu, Liu 2013) | A |
| BRENDA lisans ve toplu indirme | CC BY 4.0 (A). Metin 71,59 MB, JSON 79,35 MB, sürüm 2026.1 (Mart 2026). İndirme formu "lisansı aktif kabul et" onay kutusu istiyor (POST); SOAP API kayıt gerektiriyor; SPARQL uç noktası var. Uygulanabilir: boyut küçük, Windows/D: sorun yok. Onay ekibin işi olduğundan indirilmedi | A |
| SABIO-RK lisans ve API | "Non-Commercial Purpose License" (HITS; yalnız iç ticari olmayan araştırma ve akademik amaç; ticari ürün veya hizmetle bağlantılı kullanım dışlanır). CC BY değil. REST (`sabiork.h-its.org/sabioRestWebServices/...`) bu ağdan 302 ile /ui/404'e gitti; mutant sayıları sorgulanamadı. Eski sunucu (`sabio-old`) yalnız belge sayfalarını verdi | A (lisans) / bulunamadı (API) |
| PDB ile bağlı mutant makaleleri | MCR için 8A30, 8A7S, 8A8T, 8AEO, 8AEQ, 8AER, 8AET, 8AEW, 8HJW, 8I6Z, 8I70, 8J29-8J2E (A9WIU3 UniProt çapraz başvurusu); üçlü mutant yapıları 8J2C-8J2E yayımsız | A |
| MaveDB / ProteinGym / FLIP2 / Align / EnzEngDB içinde MCR veya MCR-benzeri | yok (MaveDB "short-chain" aramasında 0; "reductase" aramasında MCR yok; ProteinGym ve FLIP2 listelerinde yok) | A |

### 2.4 İş birliği yoluyla elde etme (yalnız meşru veri paylaşımı)

Aşağıdaki gruplar, makalelerin yazar bilgisinde görülen kurumlardır; yazışma yazarı kimliği her makalede ayrıca doğrulanmalıdır (burada yalnız yayınlanmış künye bilgisi kullanıldı).

- Liu 2013 ve Liu 2016: Qingdao Institute of Bioenergy and Bioprocess Technology (CAS) grubu; son yazar Zhao G. İstenebilecek veriler: Şekil 3'ün ham değerleri ve birimi, ek tablolar, kütüphane taramasındaki iyileştirici olmayan klonların listesi (isabet oranı tahmini için), tekrar sayıları.
- Kabasakal 2024: Imperial College (son yazar J. W. Murray; PubMed'de elektronik adres yayımlı); ilk yazar Kabasakal BV'nin bir bağlı kurumu Ankara'daki Türkiye Hızlandırıcı ve Radyasyon Laboratuvarı (TARLA) olarak görünüyor; bu, Türkiye'den bir iletişim noktası olabilir. İstenebilecek: varyant başına ham hız ölçümleri (tezde 3 tekrar), saptama sınırı, tezdeki ek varyantlar.
- Son 2020 ve Ahn 2023: Kyungpook National University (K. J. Kim). İstenebilecek: 20 alanin varyantının ham yüzde aktiviteleri.
- Cavuzic 2024: Louisiana State University (G. L. Waldrop) ve Michigan State University: C-alanı kinetik mekanizması; varyant verisi olup olmadığı sorulabilir.

Bu yol, MCR-C için en fazla onlarca etiket ekler; yani bu raporun asıl sorusunu (binlerce etiket) çözmez, ama aile düzeyi doğrulama ve gerçeklik kontrolü için faydalıdır. Veri paylaşım talebi atıf ve veri kullanım anlaşması önerisiyle yapılabilir.

## 3. Genel veri kümeleri (yeni veya genişletilen)

Sütunlar: ad | enzim | tekli | ≥1,5x veya "WT'den iyi" | okuma | lisans | URL / DOI | indirme boyutu | WT referansı | ekip diskinde mi | SDR/NADPH ilgisi | uygulanabilirlik | kanıt.

| # | Ad | Enzim | Tekli | İyileştirici | Okuma | Lisans | URL / DOI | Boyut | WT ref. | Ekipte | Aile ilgisi | Uygulanabilirlik | Kanıt |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D1 | AmiE üç-substrat seçimi (Wrenbeck 2017, Nat Commun 8:15695) | P. aeruginosa alifatik amidaz AmiE (346 aa; PDB 2UXY) | 6.630 (ACT), 6.632 (PR), 6.569 (IB) missense, 341 konum | WT'den iyi: 306 (%4,6), 328 (%4,9), 1.394 (%21,2); ζ≥0,15 (≥%10 büyüme artışı): 88, 120, 484 (%1,3, %1,8, %7,4); ≥1,5x kcat tanımsız | E. coli'de amid tek azot kaynağı iken büyüme-seçimi; ζ = büyüme uygunluğu | makale CC BY; figshare öğesinde lisans alanı boş (belirsiz) | doi:10.6084/m9.figshare.3505901 (v2) | 1,7 MB (3 dosya) | evet: ζ=0 WT; replikat sütunları ve okuma sayıları var | kısmen: yalnız IB substratı ProteinGym `AMIE_PSEAE_Wrenbeck_2017` (6.227 tekli) olarak var; ACT ve PR yeni | yok (hidrolaz) | çok kolay; yapı 2UXY; 346 aa | A (dosyalar indirildi ve yeniden sayıldı; makalenin 306, 328, 1.394 ve 483 sayılarını yeniden üretti) |
| D2 | Align Protein Engineering Tournament 2023 pilot verileri (GitHub deposu) | alfa-amilaz (B. subtilis), "Imine reductase" klasörü, PafA, BglB, aminotransferaz, ksilanaz | amilaz: 3.706 satır (FLIP2 'random_split'); IRED klasörü: 4.035 eğitim satırı | FIOP (pozitif kontrole göre kat iyileşme) | Codexis ve ortaklarından in vitro aktivite | depo lisansı CC BY 4.0 (GitHub API); IRED klasörü için Codexis onaylı açıklama (üstveri) | github.com/Align-to-Innovate/the-protein-engineering-tournament-2023 ; Zenodo 13323578 yalnız makale; Proteins 2025 | amilaz eğitim 5,3 MB, IRED eğitim 4,3 MB | pozitif kontrol var; WT yok (bölüm 4.2) | PafA ve BglB evet (yerel kcat/HT-MEK kopyaları); amilaz ve Codexis dizi klasörü hayır | **SDR** (bölüm 4.2) | kolay | A (indirildi) |
| D3 | DAAO çok-substratlı EP-Seq (Nat Commun 2026; PMC13062109) | R. gracilis D-amino asit oksidaz (364 aa; PDB 1C0P) | 5.800 missense x 5 substrat (D-Ala, D-Phe, D-Met, D-Asn, D-Gln) + ifade | ≥1,5x: 0 (maks. ~1,27x); WT+2σ üstü: 7, 5, 3, 8, 35 (replikatlarda ikisi birden: 0) | maya yüzeyi sunumu, aktivite/ifade | CC BY 4.0 (Zenodo kaydı) | doi:10.5281/zenodo.15846928; SRA PRJNA1289092 | tablo 5 MB; kayıt 357 MB | **evet**: 432 sinonim WT satırı (ort. 1,00-1,005; sd 0,04-0,05); replikat sütunları (kopya korelasyonu 0,92-0,95 ölçülmüş) | 2024 tablosu evet; 2025/2026 yeni | yok (FAD oksidaz) | kolay | A |
| D4 | FLIP2 paketi (Didi ve ark., ICML 2026) | IRED (SrIRED), alfa-amilaz, NucB, TrpB, rhodopsin vb. | `ired/random`: 8.586 satır; `amylase/random_split`: 3.706; `trpb/by_position`: 228.298; `rhomax`: 884 | uygulanabilir değil (bölme dosyaları, "target" sütunu) | çeşitli | CC BY 4.0 (kayıt) | doi:10.5281/zenodo.18433203 | 113,8 MB tümü; 3,7 MB indirildi | ebeveyn durumu veriye bağlı | IRED ve NucB zaten var; TrpB EnzEngDB içinde ('TrpB_B4') kısmen var; amilaz yeni | IRED NADPH | kolay | A (Zenodo API ve dosyalar) |
| D5 | TrpB dört-konumlu tam kombinatoryal manzara (Johnston 2024 PNAS; PMC11317637) | PfTrpB (triptofan sentaz beta alt birimi, PLP) | 160.000 varyant (tam kombinatoryal; tekli yalnız 76); EnzEngDB'de TrpB_B4 193.171 satır | yok tanımlı | doğal tepkime aktivitesi, doğal olmayan ortamda | CC0 (Caltech Data kaydı) | data.caltech.edu/records/h5rah-5z170 | tam veri 3,3 GB (indirilmedi); FLIP2 işlenmişi 3,6 MB | ebeveyn satırı var (EnzEngDB TrpB_B4 parent_rows=1) | EnzEngDB içinde yerel | yok | işlenmiş sürüm kolay; tam sürüm büyük | A (kayıt ve özet) |
| D6 | G6PD çoklu işlevsel tarama (Genome Biol 2026; doi:10.1186/s13059-026-04105-y) | insan G6PD (NADP+ bağlayan Rossmann; 515 aa) | 8.228 missense etkinlik skoru (maya büyümesi), 9.504 birleşik işlev skoru | iyileşme odaklı değil (kayıp-işlev) | maya komplementasyonu + VAMP-seq bolluk | MaveDB kayıtları CC0 | MaveDB urn:mavedb:00001266 | küçük (API) | sinonim = 1, nonsens = 0 olarak yeniden normalize | hayır | NADP+ yapısal; SDR değil | kolay | A (API ve tam metin) |
| D7 | HMGCR statin taraması (MaveDB) | insan HMG-CoA reduktaz (NADPH bağımlı) | 18.448 skorlu kayıt (urn:mavedb:00000035-a-2) | iyileşme odaklı değil | statin duyarlılığı altında büyüme | CC0 | MaveDB | küçük | evet (sinonim) | hayır | NADPH reduktaz | kolay; ancak insan hücresi okuması | A (API) |
| D8 | TadA-Bench (arXiv 2606.02624; ICML 2026) | TadA (adenin deaminaz; baz düzenleme) | AA düzeyinde 256.429 eğitim + 45.208 doğrulama + 108.232 test = 409.869; DNA/RNA düzeyi 1,0 milyona yakın | etiketler turlar arası uzlaştırılmış aktivite | 31 doğrudan evrim turundan zenginleşme | HF kartı Apache-2.0; makale CC BY 4.0 | huggingface.co/datasets/JinGao/TadABench-1M ; github.com/shiyegao/TadABench-1M | AA parquet yaklaşık 80 MB (kart); indirilmedi | tur 0 başlangıcı | hayır | yok | "gelecek tur" replay testi için; MCR-C ile alakasız | A (HF kartı) |
| D9 | ProteinGym "Activity" alt kümesi (yerel) | 43 aktivite tahlili | 145.367 tekli toplam; en büyükler LGK 7.890, DAAO 6.396, AmiE 6.227, HEM3 5.689, Q59976 2.999, OTC 1.570 | tanımlı değil: puan ölçeği tahlile göre değişiyor (örn. HEM3 medyan 0,61; DHFR medyan 0,98) | karışık | MIT | github.com/OATML-Markslab/ProteinGym | yerelde | WT sütunu yok | **evet** | yok | hazır | A (yerel dosya hesabı) |
| D10 | VenusMutHub activity alt klasörü | 50 küçük tahlil | 730 satır toplam; en büyük 7YVR 142 | WT eşikleri dosyaya göre | kcat, Km, aktivite | MIT (HF kartı) | huggingface.co/datasets/AI4Protein/VenusMutHub | 0,4 MB indirildi | belirsiz | hayır | yok | kolay ama küçük | A |
| D11 | Hollfelder grubu 2026: dETM (çok turlu IRED evrim manzarası) | imin reduktaz | bilinmiyor | - | katalitik hız haritası | bioRxiv, lisans belirsiz | doi:10.64898/2026.11.11.766033 | - | - | hayır | NADPH IRED | veri konumu bulunamadı | B |
| D12 | Yerel EnzEngDB (zaten var) | 179 dosya | 462.092 varyant, yalnız 1.682 tekli | - | - | CC BY 4.0 | doi:10.5281/zenodo.17310823 | yerelde | çoğunda yok | evet | - | - | A (yerel profil) |
| D13 | GOase GOh1052 (Sci Data 2026) | galaktoz oksidaz | 6.686 tekli | bkz. lit_sweep | - | CC BY 4.0 | doi:10.6084/m9.figshare.31120837 | 0,5 MB | ebeveyn kontrol | **kilitli dış doğrulama** | yok | **açılmadı, indirilmedi** | C (önceki tarama) |

Notlar:
- Enzim aktivitesi için çok-turlu uygulamalı yarış verisi (Align 2025 PETase turnuvası) 2026-12-07 itibarıyla sonuçları yayımlanmamış görünüyor (B; yalnız duyuru ve sonuçların turnuva bitiminde açılacağı beyanı bulundu).
- Muir 2025 (ADK HT-MEK) veri deposu bu taramada bulunamadı. Fordyce grubunun 2026 çalışmaları (ADAPT-M, APB-Display, DA-MEK yöntem bölümü) bağlayıcılar veya yöntem; enzim kinetik tablosu çıkmadı (B).
- SDR/KRED için küçük mühendislik kümeleri var ama sayıları düşük: BsSDR10 diastereoseçicilik veri seti 128 temizlenmiş varyant (JACS Au 2024; PMC11267543) ve maya ADH makine öğrenmesi çalışması (BMC/Biotechnol Biofuels 2026; PMC13729590; tüm veri makalede); ikisi de "yardımcı" bile olamayacak kadar küçük.
- SDR ailesinde derin mutasyonel tarama (aktivite okumalı) Europe PMC'de bulunamadı (başlık/özet taramaları: SDR, ketoredüktaz, karbonil reduktaz, alkol dehidrojenaz, aldo-keto reduktaz + deep mutational scanning: 0 sonuç; NADPH + deep mutational scanning: 0).

## 4. Yeni veri kümelerinin ayrıntıları

### 4.1 AmiE
- Dosyalar: `data\amie\amiE_Acetamide.txt`, `amiE_Propionamide.txt`, `amiE_Isobutyramide.txt`; 7.161 satır her biri (341 konum x ~21 amino asit); satır sonları CR, sütunlar: normalized_fitness, iki replikat, okuma sayıları, rawlog2.
- İyileştirici dağılımı IB substratında (%21,2) en yüksek; ACT ve PR'de ζ>0 yalnız %4,6-4,9; ≥1,5x anlamında bir eşik yok (ζ büyüme hızı bazlı). Makale, iyileştirici dağılımının üstel olduğunu ve substratlar arası iyileştirici korelasyonunun çok düşük olduğunu bildiriyor (A, metin).
- İki yeni substrat (ACT, PR) aynı mutasyon kümesi olduğundan "üç bağımsız test" gibi sunulmamalı (SrIRED substratlarında olduğu gibi).

### 4.2 Align pilotundaki "Imine reductase" klasörü (Codexis)
- Sayılar (`L2_sayimlar.json`): 4.035 satır, hepsi 261 aa; konsensus diziye göre Hamming dağılımı 0: 140, 1: 1.117, 2: 37, 3: 223, 4: 931, 5: 1.197, 6-11: 589. Konsensusa göre tekli: 1.117 satır = 553 benzersiz tekli, 105 konum (ortalama 2 kopya). Konsensus özdeş 140 satırın FIOP medyanı 1,61 (sd 0,52, yani ~%32 değişkenlik); FIOP maksimum 41,0.
- Ham "FIOP ≥1,5" payı %30,1 (1.216 satır) ama referans pozitif kontroldür, WT değil; konsensusun kendisi 1,61. Konsensusa göre ≥1,5 kat (yani ≥2,4 FIOP) iyileşen benzersiz tekli: 8 (%1,4); gürültü düzeyine yakın.
- **Tutarsızlık (kanıt A):** üstveri "Imine reductase, Nocardiopsis halophila, PDB 4D3S" diyor; RCSB'de 4D3S gerçekten N. halophila IRED yapısı (NADPH bağımlı, HIBADH benzeri). Fakat veri dosyasındaki 261 aa'lık dizinin konsensusu Bacillus subtilis glukoz 1-dehidrogenazı (P12310) ile %93,5 özdeş (sıralı, boşluksuz karşılaştırma) ve klasik SDR motifi (TGAATGLGK...) taşıyor. Yani veri ya GDH benzeri bir SDR'ye ait ya da klasör adı yanlış. Kullanılmadan önce Align Foundation veya Codexis'ten teyit alınmalı.
- Aile uyumu: konsensusun MCR-C 550-1219 ile yerel hizalaması %31,5 özdeşlik, 181 konum, sorgu kapsamı %69, skor 185 (200 karıştırmanın ortalaması 35,5, sd 4,7; z≈32); yani SDR homolojisi gerçek ve ekibin GDH (Q1MLL4) bulgusuna benzer düzeyde (`L2_sdr_benzerlik.json`).
- Önkoşul kuralım E2'ye göre (<1000 tekli) bu küme ana hedef olamaz; yardımcı aile kontrolü için uygundur.

### 4.3 DAAO çok-substratlı tablo
- `Fitness_scores_dataset.xlsx` (Zenodo 15846928): Missense 5.800 (hepsi tekli, 364 konum), Synonymous 432, Nonsense 330 sayfaları; her substrat için iki replikat ve "fitness" (WT=1 ölçeği). 2024 tablosundan farkı: 432 sinonim satır doğrudan ölçülmüş WT referansı sağlıyor (ekibin önceki notundaki "WT yok" sorununu giderir). İyileştirici yok denecek kadar az (≥1,5x: 0; replikatların ikisinde birden WT+2σ üstü: 0), dolayısıyla "iyileştirme" göstergesi değil, "aktivite ve ifade ayrımı" ve "substrat seçiciliği kayması" (makale 230 kata kadar tercih değişimi bildiriyor) için uygun.

### 4.4 UniProt SDR ek açıklamaları
- Pfam PF00106: 766 gözden geçirilmiş giriş, 41'inde mutagenezis; toplam 213 ek açıklama (örn. YdfG için 8). Metin biçiminde, standart olmayan ("Loss of activity", "5-fold decrease ..."). Binlerce etiket sağlamaz; yalnız aile düzeyinde "ölümcül kalıntı" listesi çıkarmak için işe yarar.

## 5. Alternatif hedef önerisi (uçtan uca gösterim için)

Önkayıtlı kuralların uygulanması (E1-E5): hiçbir aday "kcat-düzeyi etiket + binlerce tekli + SDR ailesi + iyileştirici payı + bağımsızlık"ın hepsini birden sağlamıyor; bu yüzden üç aday ve üç yardımcı veriliyor.

### 5.1 Aday 1: SrIRED (+ PcIRED) lrDMS, NADPH bağımlı imin reduktaz

- Veri: SrIRED 1.207 (yerel) ve 1.288 (mepy) tekli, 3.212 çiftli, 8.336 çoklu; PcIRED-tecalcet 750 tekli (≥1,5x: 83, %11,1, "aktif" yanlılığıyla); yerelde ham ≥1,5x: 81 (%6,7), σ-güvenli 4 (A_yeni_veri ve B_yerel_envanter). CC BY 4.0; yerelde var; FLIP2'de de var (8.586 satır).
- Artıları: okuma NADPH tüketimi (340 nm), yani MCR-C laboratuvar tahliliyle aynı türden; konum-içi ayrım ve toplamsallık (çiftliler) testi yapılabilir; yapı 5OCM (NADP+ ve substratlı kompleks, RCSB başlığı okundu), 290 aa, 8 GB GPU'ya rahat sığar; ekibin ölçümü: zs_rank ile Spearman 0,37 (önceki çalışma); yani "tavan altı" davranışı hâlihazırda belgelenmiş.
- Eksileri: SDR değil (MCR-C ile yerel hizalamada E=0,18); iyileştirici etiketi gürültülü (σ-güvenli yalnız 4-9); sol-sansürlü; tüm-hücre damlacık tahlili ifade/kararlılık ile karışık; üç substrat tek enzimdir, bağımsız sayılamaz.

### 5.2 Aday 2: AmiE amidaz (3 substrat)

- Veri: ~6.600 tekli x 3, kapsama %96,3; IB substratında %21,2 WT üstü, %7,4 ≥%10 büyüme artışı; ζ=0 WT referansı; replikat sütunları (gürültü düzeltmesi mümkün).
- Artıları: bu raporda en büyük ve en temiz tekli kümesi; iyileştirici payı belirgin ve istatistiksel güç yüksek; 346 aa, yapı 2UXY, hızlı; substrata özgü iyileştirici ayrımı yapılabilir; ACT ve PR ProteinGym'de olmadığından IB dışındaki iki tahlil "ProteinGym ile eğitilmiş katmanlar" için sızıntısız kalabilir (aynı mutasyon kümesi ve aynı enzim olduğundan sınırlı bağımsızlık).
- Eksileri: hidrolaz, NADPH ve SDR yok; büyüme-seçimi okuması kcat değil (üstel aşırı büyüme ve toksisite karışabilir); IB substratı ProteinGym `AMIE_PSEAE` olarak ekibin eğitim havuzunda; figshare lisansı belirsiz (makale CC BY).

### 5.3 Aday 3: PafA HT-MEK (kcat)

- Veri: 1.016 kcat tekli (G/V/A taraması), WT 120 s-1, ≥1,5x: 96 (94'ü p<0,05), yerelde var (B_yerel_envanter, bölüm 3.1); kcat/KM ve kchem uç noktaları da var.
- Artıları: tek gerçek kcat-düzeyi ve replikatlı p-değerli küme; seçilim yanlılığı yok; ekip için hazır.
- Eksileri: "binlerce" değil (1.016); fosfataz; yalnız G/V/A ikameleri; kcat aralığı dar (maks. 2,67x); zs_rank ile Spearman 0,47 (önceki ölçüm).

### 5.4 Yardımcı veriler

- Codexis SDR (D2/4.2): aile uyumu (%31,5 özdeşlik, SDR) ve FIOP maks. 41; ama 553 benzersiz tekli, kimlik tutarsızlığı, WT yerine pozitif kontrol. Aile-uyum kontrolü için kullanılır; ana hedef olamaz.
- DAAO çok-substrat (D3): WT-referanslı (sinonim), replikatlı; iyileştirici yok; aktivite-ifade ayrımı ve seçicilik testi için.
- TrpB / TadA-Bench (D5, D8): çok-az-etiket ve doğrudan evrim "replay" kurgularında (örnekleme stratejisi, aktif öğrenme) çok büyük etiket havuzu; tekli etiketleme sorusuna doğrudan cevap değil.

### 5.5 Kilitli aday

GOase (6.686 tekli, 352 konum, CC BY 4.0 DataCite kaydı) etiket sayısı ve iyileştirici sayısı bakımından en güçlü kümelerden biri, fakat ekibin kilitli dış doğrulamasının parçası. Bu raporda açılmadı. Dış doğrulama tamamlandıktan sonra gösterim hedefi olarak yeniden değerlendirilebilir.

## 6. Etiket yokluğuna dair çıkarımlar (öneri, kanıt değil)

1. MCR-C ailesinde etiket kaynağı tükeniyor: UniProt 0, BRENDA'da ek olarak yalnız PdMCR alaninleri, SABIO-RK mutant sorgusu başarısız; yeni nicel veri ancak yazarlardan veya yeni ıslak laboratuvardan gelir.
2. Yöntem geliştirme için etiket-zengin vekil hedefler (SrIRED, AmiE, PafA) var; bunlarda "20-50 etiketle gözetimli katman zs_rank'i geçiyor mu" sorusu tekrarlı alt örneklemle sınanabilir (bu sınama bu bileşenin görevi değil; yalnız veri uygun mu diye bakıldı). Her üç kümede de WT referansı ve yeterli tekli var; ancak PafA'da yalnız 1.016, SrIRED'de σ-güvenli iyileştirici çok az, AmiE'de ölçüt büyümedir.
3. MCR-C'nin kendisi için etiketler, ancak "gerçeklik kontrolü" (retrodiksiyon) ve negatif kontrol (Kabasakal'ın 6 ölü varyantı, ortolog eşlemeli 13 ek) olarak kullanılabilir; bu gerçek bir ölçüm değil.
4. SDR ailesi için binlik etiket arayışı sonuçsuz kaldı (UniProt, MaveDB, Europe PMC, ProteinGym, FLIP2); en yakın yardımcı: Codexis SDR klasörü ve GDH/KRED küçük kümeleri.

## 7. Açık maddeler ve sınırlar

- Liu 2016 tam metni ve eki okunamadı; Şekil 3 değerleri ekip panelinden alınmış ikincil kaynaktır.
- Kabasakal tezi ve Son 2020 tam metni alınamadı; BRENDA metni ikincil kürasyondur (C).
- SABIO-RK mutant sayısı ve BRENDA toplu dosyasındaki EC 1.* mutant sayısı bu raporda yok; BRENDA toplu dosyası için lisans onayı ekibin kararıdır.
- Codexis klasörünün kimliği (IRED veya GDH benzeri SDR) çözülmeli; "pozitif kontrol" tanımı Align/Codexis'ten sorulmalı.
- AmiE figshare lisansı alanı boş; yayın CC BY; kullanımdan önce yazarlara veya figshare kaydına bakılmalı.
- DeltaCata-DB ve EnzyArena türevi Zenodo 24043955 (CC BY 4.0, 8,1 MB; EnzyArena verisini yeniden dağıtmıyor) bu raporda ayrıntılı incelenmedi (C/B).
- Tüm iyileştirici sayıları veri kümesine özgü tanımlarla verilmiştir; "≥1,5x kcat" ile "ζ≥0,15" veya "FIOP≥1,5" karşılaştırılamaz.

## 8. Dosyalar

- Rapor ve kayıtlar: `D:\ISEF2\Plan\Plan_v9\labels\` (`L2_RAPOR.md`, `KRITERLER_L2_2026-12-08.md` + `.sha256`, `SAPMA_L2.md`, `L2_sayimlar.json`, `L2_uniprot.json`, `L2_pdmcr_esleme.json`, `L2_sdr_benzerlik.json`, `L2_SHA256_indirilenler.txt`).
- İndirilen veri: `D:\ISEF2\Plan\Plan_v9\labels\data\` (toplam 27 MB): `amie`, `align2023`, `daao_multi`, `flip2`, `uniprot`, `venusmuthub`.
- Betikler: `D:\ISEF2\mcrc_v9\labelscarcity\l2_dosya_sayimlari.py`, `l2_uniprot_sorgulari.py`, `l2_pdmcr_esleme.py`, `l2_sdr_benzerlik.py`.
