# P2 mercegi: iyilestirici ile notr ayrimi (tolere edilen varyantlar icinde) - betimsel rapor

Durum: KESIF/BETIMSEL. Hipotez uretir, dogrulama degildir. Plan: `P2_PLAN.md` (hesaptan once yazildi, degistirilmedi). Kod: `D:\ISEF2\mcrc_v10\why\p2\`. Tablolar: `D:\ISEF2\Plan\Plan_v10\why\P2\`.
Tum etiketler kesif verisidir (acik); MCR-C etiketleri hicbir yerde acilmadi, MCR-1/colistin aramasi yapilmadi. Yalniz D: kullanildi, GPU kullanilmadi; tek indirme: uc kucuk UniProt JSON kaydi (D2B7Z8, P22505, A0A0G4PFF8; toplam yaklasik 34 KB).

## 1. Soru ve yontemin ozeti

Soru: PLM tabanli skor (zs_rank) zararli ile tolere edilen varyantlari ayirmada iyi. Tolere edilen varyantlarin icinde iyilestirici ile geri kalani hangi etiketsiz ozellikler ayiriyor, ve bu isaret bagimsiz enzimlerde tutarli mi?

Manzaralar: AmiE (ACT, PR, IB; ayni 341 konum, tek birim sayilir), GOase P0CS93, PafA Q9KJX5, SrIRED D2B7Z8, PcIRED A0A0G4PFF8, BglB P22505 (etiket kcat), RhlA Q51559, PLB1 O54728. PSEN1 plan geregi disarida.
Iyilestirici tanimi: birincil = ekibin tanimi (oran >= 1.5 x WT; AmiE zeta > 0.15); gevsek = oran > 1.0 x WT (AmiE zeta > 0). Birincil tanimda GOase 4, RhlA 3, PLB1 3 iyilestiriciye sahip oldugu icin uygun degil; GOase ve RhlA yalniz gevsek tanimda analize girer, PLB1 (12 varyant) iki tanimda da uygun degil.
Tolere kume: T_A (etiketsiz, birincil) = zs_rank manzara icinde ust yarim; T_B (etiketsiz) = uc LLR'den en az ikisi > 0; T_L ve T_L2 (etiketli) = oran >= 0.5 ve >= 0.8 x WT (AmiE zeta > -0.5 ve > -0.15); T_ALL = kisitsiz referans.
Ozellikler (23 etiketsiz aday + 5 MSA ozelligi yalniz PafA/SrIRED/BglB icin + 4 referans PLM skoru): yapisal (AlphaFold modeli, Biopython ShrakeRupley; UniProt aktif/baglanma kalintilari), evrimsel, uc/konum, ikame; listesi PLANda.
Olcut: tolere kume icinde AUROC (yuksek ozellik degeri = iyilestirici yonu), %95 GA konum-bootstrap (1000 tekrar). Bir hucre "uygun" sayilir: kume icinde >= 8 iyilestirici ve >= 8 diger.
Tutarlilik: uygun birimlerin >= 4'unde hepsi ayni isaret. Birim sayimi iki turlu: "kumelenmis" (baslik; AmiE tek birim, SrIRED+PcIRED ayni IRED kumesi tek birim) ve "ayri" (AmiE tek, SrIRED ile PcIRED ayri). Sans duzeyi: 200 konum-duzeyi ve 200 varyant-duzeyi rastgele gurultu ozelligi ayni boru hattindan gecirildi.

Esleme (P2_mapping_report.json): AmiE, PafA, SrIRED, RhlA, PLB1 icin panel WT harfleri AlphaFold dizisiyle %100 uyusuyor; GOase icin sabit kayma +18 (%97.7 uyum, uyusmayan %2.3 varyantin yapi ozellikleri bos birakildi), BglB kayma +3 (%99.1 uyum sonrasi), PcIRED kayma 0 (panel WT ile AF dizisi %96.5 uyumlu; uyusmayanlar bos birakildi). UniProt kayitlarinda aktif/baglanma kalintisi: AmiE 3 aktif; GOase 1 aktif + 4 baglanma; PafA 1 aktif + 11 baglanma; SrIRED 0 aktif + 9 baglanma (kofaktor); BglB 2 aktif; PLB1 3 aktif; PcIRED ve RhlA hic yok. Bu nedenle d_act yalniz AmiE, GOase, PafA, BglB, PLB1 icin; d_site (aktif + baglanma) PcIRED ve RhlA disindakiler icin hesaplandi, uydurma yok.

## 2. Gozlem 1: tolere kume ve iyilestiricilerin yeri (T_A, ust yarim)

Birincil iyilestirici (uygun olmayanlar da gosterilmistir):

| manzara | tolere n | iyilestirici (tum) | tolere icinde | geri cagirma | taban oran (tolere) | taban oran (tum) | farkli iyilestirici konumu | ilk-5 konum payi | uygun |
|---|---|---|---|---|---|---|---|---|---|
| AmiE_ACT | 3145 | 88 | 85 | 96.6% | 2.7% | 1.4% | 41 | 0.41 | evet |
| AmiE_PR | 3146 | 120 | 116 | 96.7% | 3.7% | 1.9% | 65 | 0.26 | evet |
| AmiE_IB | 3115 | 483 | 382 | 79.1% | 12.3% | 7.8% | 89 | 0.2 | evet |
| GOase | 3343 | 4 | 4 | 100.0% | 0.1% | 0.1% | 4 | 1.0 | hayir |
| PafA | 509 | 96 | 65 | 67.7% | 12.8% | 9.4% | 63 | 0.11 | evet |
| SrIRED | 604 | 81 | 53 | 65.4% | 8.8% | 6.7% | 48 | 0.19 | evet |
| PcIRED | 376 | 83 | 42 | 50.6% | 11.2% | 11.1% | 37 | 0.24 | evet |
| BglB | 278 | 53 | 41 | 77.4% | 14.7% | 9.5% | 40 | 0.15 | evet |
| RhlA | 53 | 3 | 3 | 100.0% | 5.7% | 2.9% | 3 | 1.0 | hayir |
| PLB1 | 7 | 3 | 3 | 100.0% | 42.9% | 25.0% | 3 | 1.0 | hayir |

Gevsek iyilestirici:

| manzara | tolere n | iyilestirici (tum) | tolere icinde | geri cagirma | taban oran (tolere) | taban oran (tum) | farkli iyilestirici konumu | ilk-5 konum payi | uygun |
|---|---|---|---|---|---|---|---|---|---|
| AmiE_ACT | 3145 | 306 | 288 | 94.1% | 9.2% | 4.9% | 113 | 0.2 | evet |
| AmiE_PR | 3146 | 328 | 312 | 95.1% | 9.9% | 5.2% | 123 | 0.16 | evet |
| AmiE_IB | 3115 | 1394 | 1188 | 85.2% | 38.1% | 22.4% | 209 | 0.08 | evet |
| GOase | 3343 | 264 | 240 | 90.9% | 7.2% | 3.9% | 81 | 0.24 | evet |
| PafA | 509 | 265 | 179 | 67.5% | 35.2% | 26.1% | 158 | 0.06 | evet |
| SrIRED | 604 | 231 | 147 | 63.6% | 24.3% | 19.1% | 109 | 0.11 | evet |
| PcIRED | 376 | 126 | 68 | 54.0% | 18.1% | 16.8% | 60 | 0.16 | evet |
| BglB | 278 | 115 | 87 | 75.7% | 31.3% | 20.7% | 63 | 0.2 | evet |
| RhlA | 53 | 13 | 12 | 92.3% | 22.6% | 12.4% | 12 | 0.42 | evet |
| PLB1 | 7 | 4 | 4 | 100.0% | 57.1% | 33.3% | 4 | 1.0 | hayir |

Okuma (gozlem): zs_rank'in ust yarimina giren iyilestirici payi (geri cagirma) AmiE ACT/PR'de %96.6-96.7, AmiE IB'de %79.1, BglB'de %77.4, PafA'da %67.7, SrIRED'de %65.4, PcIRED'de %50.6. Yani bagimsiz uc enzimde (PafA, IRED, BglB) iyilestiricilerin %23-49'u PLM'nin "tolere degil" yarisinda; PcIRED'de ust yarim zenginlestirme yok (taban oran %11.2 'e karsi %11.1). Tolere kume icindeki taban oran tum manzaradakinin yalniz 1.0-1.9 kati (ust yarimda geri cagirma x 2). Daha siki etiketsiz kume T_B'de (>= 2/3 LLR > 0; manzaranin %6-19'u) taban oran 1.4-7.1 kat artiyor (AmiE ACT %1.4 -> %10.0, PR %1.9 -> %9.7, IB %7.8 -> %18.8, PafA %9.4 -> %18.8, SrIRED %6.7 -> %13.8, PcIRED %11.1 -> %15.9, BglB %9.5 -> %16.0) ama geri cagirma %13.5-45.5'e dusuyor (P2_tolerated_descriptives.csv): siki filtre iyilestiricilerin cogunu eliyor.
Konum yogunlasmasi: AmiE ACT'de 85 tolere iyilestirici 41 konumda, ilk 5 konum payi 0.41; PR'de 116 iyilestirici 65 konumda (0.26); PafA'da 65 iyilestirici 63 konumda (0.11); SrIRED 53/48 (0.19); PcIRED 42/37 (0.24); BglB 41/40 (0.15). Yani yogunlasma yalniz AmiE ACT'de belirgin; diger panellerde hemen her iyilestirici ayri konumda (panel basina konum basina cok az varyant oldugu icin bu kismen panel tasariminin sonucu).

## 3. Gozlem 2: tolere kume icinde ozellik AUROC'lari (T_A; * = GA 0.5'i disliyor; - = uygun degil)

Hucre: AUROC [GA]. Tam tablo: `P2_auroc_long.csv`, `P2_headline_tolA_*.csv`.

### T_A, imp_primary

| ozellik | AmiE_ACT | AmiE_PR | AmiE_IB | GOase | PafA | SrIRED | PcIRED | BglB | RhlA |
|---|---|---|---|---|---|---|---|---|---|
| rsa | 0.56 [0.45;0.69] | 0.56 [0.49;0.64] | 0.57 [0.50;0.64]* | - | 0.51 [0.43;0.59] | 0.59 [0.52;0.66]* | 0.52 [0.42;0.62] | 0.54 [0.45;0.64] | - |
| cn10 | 0.45 [0.34;0.57] | 0.44 [0.37;0.51] | 0.44 [0.37;0.52] | - | 0.47 [0.39;0.55] | 0.40 [0.33;0.47]* | 0.50 [0.40;0.61] | 0.45 [0.35;0.56] | - |
| rad | 0.59 [0.47;0.68] | 0.57 [0.51;0.63]* | 0.49 [0.41;0.58] | - | 0.56 [0.47;0.64] | 0.55 [0.47;0.63] | 0.56 [0.46;0.65] | 0.63 [0.53;0.74]* | - |
| d_site | 0.60 [0.50;0.69]* | 0.59 [0.51;0.66]* | 0.53 [0.45;0.61] | - | 0.58 [0.50;0.65]* | 0.53 [0.44;0.61] | - | 0.59 [0.50;0.69] | - |
| d_act | 0.60 [0.50;0.69]* | 0.59 [0.51;0.66]* | 0.53 [0.45;0.61] | - | 0.57 [0.49;0.65] | - | - | 0.59 [0.50;0.69] | - |
| plddt | 0.37 [0.26;0.50]* | 0.45 [0.38;0.52] | 0.44 [0.36;0.53] | - | 0.52 [0.43;0.60] | 0.42 [0.35;0.51] | 0.47 [0.39;0.57] | 0.49 [0.38;0.59] | - |
| n15 | 0.61 [0.52;0.72]* | 0.58 [0.50;0.66]* | 0.56 [0.52;0.62]* | - | 0.50 [0.50;0.50] | 0.51 [0.49;0.54] | 0.50 [0.47;0.52] | 0.51 [0.50;0.54] | - |
| c15 | 0.61 [0.51;0.71]* | 0.54 [0.50;0.59]* | 0.53 [0.49;0.58] | - | 0.50 [0.48;0.52] | 0.49 [0.46;0.54] | 0.54 [0.49;0.60] | 0.52 [0.50;0.56] | - |
| term15 | 0.72 [0.61;0.80]* | 0.62 [0.54;0.70]* | 0.59 [0.53;0.65]* | - | 0.50 [0.48;0.52] | 0.50 [0.46;0.56] | 0.54 [0.49;0.60] | 0.53 [0.50;0.58] | - |
| rel_pos | 0.52 [0.34;0.70] | 0.46 [0.35;0.57] | 0.55 [0.45;0.64] | - | 0.45 [0.37;0.53] | 0.47 [0.39;0.56] | 0.62 [0.51;0.72]* | 0.49 [0.39;0.60] | - |
| blosum62 | 0.56 [0.47;0.64] | 0.54 [0.48;0.61] | 0.48 [0.44;0.51] | - | 0.53 [0.46;0.60] | 0.50 [0.43;0.57] | 0.52 [0.43;0.62] | 0.62 [0.52;0.70]* | - |
| d_vol | 0.44 [0.34;0.55] | 0.43 [0.36;0.51] | 0.50 [0.44;0.56] | - | 0.61 [0.54;0.67]* | 0.50 [0.42;0.59] | 0.46 [0.37;0.55] | 0.59 [0.48;0.67] | - |
| abs_d_vol | 0.53 [0.43;0.61] | 0.46 [0.40;0.53] | 0.49 [0.45;0.52] | - | 0.42 [0.35;0.48]* | 0.49 [0.42;0.57] | 0.49 [0.38;0.58] | 0.46 [0.36;0.58] | - |
| d_hyd | 0.50 [0.42;0.57] | 0.51 [0.45;0.57] | 0.48 [0.41;0.55] | - | 0.54 [0.46;0.62] | 0.53 [0.45;0.61] | 0.37 [0.28;0.45]* | 0.47 [0.39;0.56] | - |
| d_chg | 0.44 [0.35;0.52] | 0.46 [0.40;0.51] | 0.48 [0.43;0.52] | - | 0.48 [0.43;0.53] | 0.49 [0.43;0.55] | 0.50 [0.42;0.58] | 0.50 [0.41;0.57] | - |
| mut_hphob | 0.46 [0.40;0.52] | 0.48 [0.44;0.52] | 0.49 [0.47;0.52] | - | 0.67 [0.62;0.71]* | 0.52 [0.45;0.59] | 0.39 [0.33;0.47]* | 0.41 [0.35;0.47]* | - |
| mut_arom | 0.47 [0.45;0.50]* | 0.47 [0.45;0.50]* | 0.52 [0.50;0.54]* | - | 0.50 [0.50;0.50] | 0.48 [0.47;0.51] | 0.48 [0.46;0.51] | 0.49 [0.44;0.54] | - |
| mut_gly | 0.50 [0.48;0.52] | 0.50 [0.48;0.51] | 0.50 [0.49;0.51] | - | 0.33 [0.29;0.38]* | 0.52 [0.48;0.57] | 0.51 [0.47;0.55] | 0.51 [0.49;0.55] | - |
| mut_pro | 0.52 [0.50;0.54] | 0.51 [0.49;0.53] | 0.50 [0.50;0.51] | - | 0.50 [0.50;0.50] | 0.48 [0.48;0.49]* | 0.50 [0.48;0.53] | 0.50 [0.49;0.50] | - |
| lor | nan | nan | nan | nan | 0.50 [0.43;0.58] | 0.59 [0.51;0.67]* | nan | 0.57 [0.46;0.68] | nan |
| mut_freq | nan | nan | nan | nan | 0.51 [0.44;0.58] | 0.56 [0.47;0.63] | nan | 0.63 [0.53;0.72]* | nan |
| wt_freq | nan | nan | nan | nan | 0.51 [0.43;0.58] | 0.45 [0.36;0.54] | nan | 0.53 [0.42;0.63] | nan |
| col_entropy | nan | nan | nan | nan | 0.49 [0.41;0.57] | 0.50 [0.43;0.58] | nan | 0.45 [0.37;0.55] | nan |
| ref_zs_rank | 0.76 [0.67;0.84]* | 0.68 [0.62;0.75]* | 0.54 [0.48;0.60] | - | 0.50 [0.42;0.59] | 0.64 [0.56;0.71]* | 0.63 [0.54;0.72]* | 0.51 [0.40;0.62] | - |
| ref_sap_llr | 0.70 [0.61;0.79]* | 0.62 [0.55;0.69]* | 0.60 [0.55;0.66]* | - | 0.53 [0.45;0.60] | 0.59 [0.51;0.67]* | 0.62 [0.53;0.70]* | 0.56 [0.46;0.67] | - |
| ref_esm2_llr | 0.72 [0.65;0.78]* | 0.63 [0.57;0.69]* | 0.54 [0.48;0.61] | - | 0.47 [0.39;0.55] | 0.60 [0.51;0.67]* | 0.62 [0.54;0.72]* | 0.51 [0.40;0.62] | - |
| ref_esm1v_llr | 0.69 [0.55;0.81]* | 0.64 [0.56;0.72]* | 0.44 [0.38;0.51] | - | 0.51 [0.43;0.59] | 0.66 [0.59;0.73]* | 0.57 [0.47;0.67] | 0.44 [0.33;0.55] | - |

### T_A, imp_lenient

| ozellik | AmiE_ACT | AmiE_PR | AmiE_IB | GOase | PafA | SrIRED | PcIRED | BglB | RhlA |
|---|---|---|---|---|---|---|---|---|---|
| rsa | 0.57 [0.50;0.64]* | 0.60 [0.54;0.66]* | 0.62 [0.57;0.66]* | 0.58 [0.51;0.66]* | 0.53 [0.47;0.58] | 0.61 [0.56;0.66]* | 0.55 [0.48;0.64] | 0.54 [0.46;0.62] | 0.57 [0.38;0.74] |
| cn10 | 0.49 [0.42;0.56] | 0.44 [0.39;0.50]* | 0.41 [0.36;0.45]* | 0.49 [0.42;0.55] | 0.46 [0.41;0.52] | 0.41 [0.36;0.46]* | 0.46 [0.37;0.53] | 0.48 [0.40;0.57] | 0.44 [0.24;0.65] |
| rad | 0.52 [0.45;0.60] | 0.57 [0.50;0.62]* | 0.58 [0.53;0.63]* | 0.49 [0.41;0.59] | 0.55 [0.50;0.60] | 0.50 [0.45;0.56] | 0.56 [0.48;0.63] | 0.54 [0.47;0.62] | 0.56 [0.37;0.74] |
| d_site | 0.51 [0.45;0.58] | 0.55 [0.49;0.60] | 0.58 [0.53;0.63]* | 0.53 [0.46;0.63] | 0.56 [0.51;0.61]* | 0.54 [0.49;0.60] | - | 0.53 [0.45;0.61] | - |
| d_act | 0.51 [0.45;0.58] | 0.55 [0.49;0.60] | 0.58 [0.53;0.63]* | 0.49 [0.40;0.60] | 0.57 [0.51;0.62]* | - | - | 0.53 [0.45;0.61] | - |
| plddt | 0.44 [0.35;0.53] | 0.42 [0.35;0.48]* | 0.41 [0.36;0.47]* | 0.37 [0.29;0.46]* | 0.53 [0.48;0.59] | 0.46 [0.40;0.52] | 0.47 [0.39;0.54] | 0.48 [0.40;0.56] | 0.64 [0.46;0.82] |
| n15 | 0.52 [0.49;0.57] | 0.52 [0.49;0.56] | 0.51 [0.49;0.53] | 0.50 [0.50;0.50] | 0.50 [0.50;0.50] | 0.50 [0.49;0.52] | 0.50 [0.48;0.52] | 0.51 [0.50;0.52] | 0.50 [0.50;0.50] |
| c15 | 0.56 [0.50;0.62]* | 0.55 [0.51;0.60]* | 0.54 [0.51;0.58]* | 0.50 [0.48;0.52] | 0.51 [0.49;0.52] | 0.50 [0.47;0.52] | 0.52 [0.49;0.57] | 0.51 [0.50;0.53] | 0.50 [0.50;0.50] |
| term15 | 0.58 [0.52;0.65]* | 0.57 [0.52;0.63]* | 0.56 [0.52;0.60]* | 0.50 [0.48;0.52] | 0.51 [0.49;0.52] | 0.50 [0.47;0.53] | 0.52 [0.48;0.57] | 0.51 [0.50;0.54] | 0.50 [0.50;0.50] |
| rel_pos | 0.49 [0.40;0.59] | 0.50 [0.42;0.57] | 0.61 [0.55;0.67]* | 0.44 [0.34;0.55] | 0.45 [0.40;0.50] | 0.47 [0.42;0.52] | 0.57 [0.49;0.65] | 0.50 [0.42;0.58] | 0.49 [0.29;0.69] |
| blosum62 | 0.61 [0.57;0.65]* | 0.56 [0.52;0.59]* | 0.52 [0.48;0.55] | 0.52 [0.47;0.57] | 0.56 [0.51;0.60]* | 0.49 [0.44;0.54] | 0.51 [0.44;0.58] | 0.60 [0.52;0.67]* | 0.74 [0.58;0.89]* |
| d_vol | 0.48 [0.41;0.54] | 0.46 [0.41;0.52] | 0.55 [0.50;0.59]* | 0.52 [0.46;0.58] | 0.60 [0.54;0.65]* | 0.52 [0.45;0.58] | 0.46 [0.39;0.53] | 0.54 [0.46;0.61] | 0.57 [0.39;0.74] |
| abs_d_vol | 0.46 [0.42;0.51] | 0.47 [0.43;0.51] | 0.48 [0.45;0.51] | 0.46 [0.42;0.51] | 0.38 [0.33;0.43]* | 0.51 [0.45;0.57] | 0.50 [0.42;0.58] | 0.52 [0.45;0.60] | 0.31 [0.15;0.49]* |
| d_hyd | 0.50 [0.45;0.56] | 0.51 [0.47;0.56] | 0.52 [0.48;0.57] | 0.43 [0.36;0.50]* | 0.58 [0.53;0.63]* | 0.54 [0.48;0.59] | 0.47 [0.39;0.54] | 0.52 [0.44;0.61] | 0.49 [0.31;0.65] |
| d_chg | 0.48 [0.42;0.54] | 0.48 [0.43;0.52] | 0.49 [0.46;0.52] | 0.46 [0.40;0.52] | 0.48 [0.44;0.52] | 0.52 [0.47;0.56] | 0.49 [0.43;0.55] | 0.50 [0.43;0.57] | 0.42 [0.30;0.56] |
| mut_hphob | 0.49 [0.46;0.52] | 0.49 [0.46;0.52] | 0.51 [0.49;0.53] | 0.46 [0.43;0.49]* | 0.65 [0.61;0.69]* | 0.51 [0.46;0.56] | 0.45 [0.39;0.52] | 0.46 [0.41;0.51] | 0.45 [0.29;0.61] |
| mut_arom | 0.47 [0.45;0.48]* | 0.47 [0.46;0.49]* | 0.51 [0.49;0.52] | 0.51 [0.48;0.53] | 0.50 [0.50;0.50] | 0.50 [0.48;0.52] | 0.48 [0.46;0.50] | 0.48 [0.44;0.53] | 0.48 [0.39;0.59] |
| mut_gly | 0.49 [0.48;0.50] | 0.49 [0.48;0.50] | 0.49 [0.49;0.50] | 0.49 [0.48;0.51] | 0.35 [0.31;0.39]* | 0.51 [0.48;0.54] | 0.52 [0.48;0.55] | 0.51 [0.49;0.53] | 0.48 [0.44;0.50] |
| mut_pro | 0.50 [0.49;0.51] | 0.50 [0.49;0.52] | 0.50 [0.49;0.50] | 0.50 [0.49;0.51] | 0.50 [0.50;0.50] | 0.49 [0.48;0.50] | 0.50 [0.48;0.51] | 0.49 [0.49;0.50] | 0.49 [0.46;0.50] |
| lor | nan | nan | nan | nan | 0.49 [0.43;0.54] | 0.57 [0.51;0.62]* | nan | 0.58 [0.50;0.66] | nan |
| mut_freq | nan | nan | nan | nan | 0.50 [0.45;0.55] | 0.57 [0.51;0.62]* | nan | 0.59 [0.51;0.66]* | nan |
| wt_freq | nan | nan | nan | nan | 0.51 [0.45;0.56] | 0.49 [0.44;0.55] | nan | 0.50 [0.41;0.57] | nan |
| col_entropy | nan | nan | nan | nan | 0.49 [0.44;0.54] | 0.52 [0.46;0.57] | nan | 0.50 [0.42;0.58] | nan |
| ref_zs_rank | 0.74 [0.68;0.80]* | 0.72 [0.67;0.76]* | 0.62 [0.59;0.66]* | 0.63 [0.59;0.68]* | 0.52 [0.46;0.57] | 0.60 [0.56;0.66]* | 0.58 [0.50;0.66]* | 0.55 [0.48;0.63] | 0.52 [0.29;0.74] |
| ref_sap_llr | 0.67 [0.62;0.72]* | 0.64 [0.59;0.69]* | 0.62 [0.59;0.66]* | 0.64 [0.59;0.68]* | 0.50 [0.45;0.56] | 0.59 [0.54;0.64]* | 0.60 [0.53;0.67]* | 0.59 [0.52;0.67]* | 0.55 [0.34;0.75] |
| ref_esm2_llr | 0.61 [0.55;0.67]* | 0.61 [0.56;0.66]* | 0.53 [0.48;0.57] | 0.63 [0.58;0.68]* | 0.50 [0.45;0.55] | 0.54 [0.49;0.60] | 0.55 [0.47;0.63] | 0.56 [0.49;0.63] | 0.54 [0.33;0.74] |
| ref_esm1v_llr | 0.76 [0.69;0.81]* | 0.71 [0.66;0.76]* | 0.58 [0.54;0.63]* | 0.56 [0.51;0.61]* | 0.53 [0.48;0.59] | 0.61 [0.56;0.66]* | 0.57 [0.49;0.65] | 0.48 [0.41;0.55] | 0.52 [0.33;0.72] |

Okuma (gozlem): etiketsiz ozelliklerin cogu 0.45-0.60 araligindadir ve GA'lari 0.5'i iciriyor; en yuksekler rad BglB 0.63, mut_freq BglB 0.63, blosum62 BglB 0.62, d_site AmiE 0.60/PafA 0.58, lor SrIRED 0.59. Daha yuksek iki deger enzime ozgudur: mut_hphob PafA 0.67 (ayni ozellik PcIRED'de 0.39, BglB'de 0.41) ve AmiE term15 0.72 (asagida). Referans PLM skorlari da kendi tolere kumelerinde ancak orta: zs_rank AmiE ACT 0.76, PR 0.68, IB 0.54, SrIRED 0.64, PcIRED 0.63, PafA 0.50 [0.42;0.59], BglB 0.51 [0.40;0.62] (birincil iyilestirici). Kumelenmis birim ortalamasi zs_rank icin 0.577 (AmiE 0.660, PafA 0.502, IRED 0.634, BglB 0.511); gevsek tanimda 0.584 (alti birim). Yani PLM skoru tolere kume icinde AmiE ve IRED'de kismen siraliyor, PafA ve BglB'de siralamiyor (iki-uc enzim; readout tipi farkiyla (fitness/secilim vs saf enzim kinetigi) ortusuyor ama bu cikarimdir, test edilmedi).
Uc bolge (term15): AmiE'de tolere kume icinde ilk/son 15 kalintida iyilestirici orani ACT %12.9'a karsi %1.4 (AUROC 0.72 [0.61;0.80]), PR 0.62, IB 0.59 - ama diger panellerde bu bolgede cok az varyant var (T_A icinde BglB 4, PafA 16, PcIRED 29, SrIRED 63, GOase 91, RhlA/PLB1 0; P2_terminal_counts.csv). Bu nedenle uc bolge etkisi AmiE disinda sinanamadi; "tutarsiz" degil "sinanamaz".
MSA (yalniz 3 enzim, kriter >= 4 birim icin yetersiz): mut_freq uc enzimde de > 0.5 (PafA 0.51, SrIRED 0.56, BglB 0.63), lor da (0.50, 0.59, 0.57); WT sutun korunumu (wt_freq) ve sutun entropisi 0.45-0.53 arasinda, yani ayirmiyor. Gozlem: iyilestiriciler, homologlarda gorulen amino asitlere hafifce egilimli; aranan konumun korunumu ise ayirici degil.

## 4. Gozlem 3: isaret tutarliligi

Ana tablolar (T_A, kumelenmis birim sayimi). Birincil iyilestirici (en fazla 4 birim: AmiE, PafA, IRED, BglB):

| ozellik | grup | birim | + | - | tutarli | GA destekli birim | birim ort. AUROC | birim AUROC |
|---|---|---|---|---|---|---|---|---|
| col_entropy | evrimsel | 3 | 1 | 2 |  | 0 | 0.481 | PafA=0.49 BglB=0.45 IRED=0.50 |
| gap_frac | evrimsel | 3 | 2 | 1 |  | 0 | 0.528 | PafA=0.51 BglB=0.58 IRED=0.49 |
| lor | evrimsel | 3 | 3 | 0 |  | 1 | 0.556 | PafA=0.50 BglB=0.57 IRED=0.59 |
| mut_freq | evrimsel | 3 | 3 | 0 |  | 1 | 0.566 | PafA=0.51 BglB=0.63 IRED=0.56 |
| wt_freq | evrimsel | 3 | 2 | 1 |  | 0 | 0.496 | PafA=0.51 BglB=0.53 IRED=0.45 |
| abs_d_vol | ikame | 4 | 0 | 4 | EVET | 1 | 0.465 | AmiE=0.49 PafA=0.42 BglB=0.46 IRED=0.49 |
| blosum62 | ikame | 4 | 4 | 0 | EVET | 1 | 0.546 | AmiE=0.53 PafA=0.53 BglB=0.62 IRED=0.51 |
| d_chg | ikame | 4 | 0 | 4 | EVET | 0 | 0.482 | AmiE=0.46 PafA=0.48 BglB=0.50 IRED=0.49 |
| d_hyd | ikame | 4 | 1 | 3 |  | 0 | 0.49 | AmiE=0.50 PafA=0.54 BglB=0.47 IRED=0.45 |
| d_vol | ikame | 4 | 2 | 2 |  | 1 | 0.534 | AmiE=0.46 PafA=0.61 BglB=0.59 IRED=0.48 |
| mut_arom | ikame | 4 | 0 | 3 |  | 1 | 0.489 | AmiE=0.49 PafA=0.50 BglB=0.49 IRED=0.48 |
| mut_chg | ikame | 4 | 3 | 0 |  | 1 | 0.528 | AmiE=0.51 PafA=0.50 BglB=0.58 IRED=0.52 |
| mut_gly | ikame | 4 | 2 | 2 |  | 0 | 0.464 | AmiE=0.50 PafA=0.33 BglB=0.51 IRED=0.51 |
| mut_hphob | ikame | 4 | 1 | 3 |  | 1 | 0.502 | AmiE=0.48 PafA=0.67 BglB=0.41 IRED=0.46 |
| mut_hyd | ikame | 4 | 1 | 3 |  | 0 | 0.496 | AmiE=0.47 PafA=0.65 BglB=0.41 IRED=0.46 |
| mut_pro | ikame | 4 | 1 | 2 |  | 0 | 0.5 | AmiE=0.51 PafA=0.50 BglB=0.50 IRED=0.49 |
| wt_chg | ikame | 4 | 1 | 3 |  | 0 | 0.498 | AmiE=0.48 PafA=0.48 BglB=0.49 IRED=0.54 |
| wt_gly | ikame | 4 | 2 | 2 |  | 0 | 0.502 | AmiE=0.48 PafA=0.48 BglB=0.52 IRED=0.52 |
| c15 | konum | 4 | 3 | 1 |  | 1 | 0.525 | AmiE=0.56 PafA=0.50 BglB=0.52 IRED=0.52 |
| n15 | konum | 4 | 3 | 0 |  | 1 | 0.525 | AmiE=0.58 PafA=0.50 BglB=0.51 IRED=0.50 |
| rel_pos | konum | 4 | 2 | 2 |  | 0 | 0.498 | AmiE=0.51 PafA=0.45 BglB=0.49 IRED=0.54 |
| term15 | konum | 4 | 3 | 1 |  | 1 | 0.55 | AmiE=0.64 PafA=0.50 BglB=0.53 IRED=0.52 |
| ref_esm1v_llr | referans | 4 | 3 | 1 |  | 1 | 0.54 | AmiE=0.59 PafA=0.51 BglB=0.44 IRED=0.62 |
| ref_esm2_llr | referans | 4 | 3 | 1 |  | 2 | 0.555 | AmiE=0.63 PafA=0.47 BglB=0.51 IRED=0.61 |
| ref_sap_llr | referans | 4 | 4 | 0 | EVET | 2 | 0.584 | AmiE=0.64 PafA=0.53 BglB=0.56 IRED=0.60 |
| ref_zs_rank | referans | 4 | 4 | 0 | EVET | 2 | 0.577 | AmiE=0.66 PafA=0.50 BglB=0.51 IRED=0.63 |
| cn10 | yapisal | 4 | 0 | 4 | EVET | 0 | 0.454 | AmiE=0.44 PafA=0.47 BglB=0.45 IRED=0.45 |
| d_act | yapisal | 3 | 3 | 0 |  | 1 | 0.58 | AmiE=0.57 PafA=0.57 BglB=0.59 |
| d_site | yapisal | 4 | 4 | 0 | EVET | 2 | 0.567 | AmiE=0.57 PafA=0.58 BglB=0.59 IRED=0.53 |
| plddt | yapisal | 4 | 1 | 3 |  | 0 | 0.468 | AmiE=0.42 PafA=0.52 BglB=0.49 IRED=0.45 |
| rad | yapisal | 4 | 4 | 0 | EVET | 1 | 0.574 | AmiE=0.55 PafA=0.56 BglB=0.63 IRED=0.55 |
| rsa | yapisal | 4 | 4 | 0 | EVET | 0 | 0.543 | AmiE=0.57 PafA=0.51 BglB=0.54 IRED=0.55 |

Gevsek iyilestirici (en fazla 6 birim: AmiE, GOase, PafA, IRED, BglB, RhlA):

| ozellik | grup | birim | + | - | tutarli | GA destekli birim | birim ort. AUROC | birim AUROC |
|---|---|---|---|---|---|---|---|---|
| col_entropy | evrimsel | 3 | 2 | 1 |  | 0 | 0.502 | PafA=0.49 BglB=0.50 IRED=0.52 |
| gap_frac | evrimsel | 3 | 1 | 2 |  | 0 | 0.503 | PafA=0.50 BglB=0.54 IRED=0.47 |
| lor | evrimsel | 3 | 2 | 1 |  | 1 | 0.546 | PafA=0.49 BglB=0.58 IRED=0.57 |
| mut_freq | evrimsel | 3 | 3 | 0 |  | 2 | 0.552 | PafA=0.50 BglB=0.59 IRED=0.57 |
| wt_freq | evrimsel | 3 | 1 | 2 |  | 0 | 0.499 | PafA=0.51 BglB=0.50 IRED=0.49 |
| abs_d_vol | ikame | 6 | 2 | 4 |  | 2 | 0.442 | AmiE=0.47 GOase=0.46 PafA=0.38 BglB=0.52 RhlA=0.31 IRED=0.50 |
| blosum62 | ikame | 6 | 5 | 1 |  | 4 | 0.58 | AmiE=0.56 GOase=0.52 PafA=0.56 BglB=0.60 RhlA=0.74 IRED=0.50 |
| d_chg | ikame | 6 | 2 | 4 |  | 0 | 0.476 | AmiE=0.48 GOase=0.46 PafA=0.48 BglB=0.50 RhlA=0.42 IRED=0.50 |
| d_hyd | ikame | 6 | 4 | 2 |  | 1 | 0.506 | AmiE=0.51 GOase=0.43 PafA=0.58 BglB=0.52 RhlA=0.49 IRED=0.50 |
| d_vol | ikame | 6 | 4 | 2 |  | 1 | 0.535 | AmiE=0.49 GOase=0.52 PafA=0.60 BglB=0.54 RhlA=0.57 IRED=0.49 |
| mut_arom | ikame | 6 | 1 | 4 |  | 1 | 0.491 | AmiE=0.48 GOase=0.51 PafA=0.50 BglB=0.48 RhlA=0.48 IRED=0.49 |
| mut_chg | ikame | 6 | 5 | 0 |  | 1 | 0.534 | AmiE=0.51 GOase=0.53 PafA=0.50 BglB=0.55 RhlA=0.60 IRED=0.51 |
| mut_gly | ikame | 6 | 2 | 4 |  | 1 | 0.472 | AmiE=0.49 GOase=0.49 PafA=0.35 BglB=0.51 RhlA=0.48 IRED=0.51 |
| mut_hphob | ikame | 6 | 1 | 5 |  | 1 | 0.499 | AmiE=0.50 GOase=0.46 PafA=0.65 BglB=0.46 RhlA=0.45 IRED=0.48 |
| mut_hyd | ikame | 6 | 1 | 5 |  | 1 | 0.49 | AmiE=0.49 GOase=0.44 PafA=0.65 BglB=0.46 RhlA=0.41 IRED=0.48 |
| mut_pro | ikame | 6 | 1 | 4 |  | 0 | 0.496 | AmiE=0.50 GOase=0.50 PafA=0.50 BglB=0.49 RhlA=0.49 IRED=0.49 |
| wt_chg | ikame | 6 | 5 | 1 |  | 0 | 0.519 | AmiE=0.51 GOase=0.51 PafA=0.50 BglB=0.52 RhlA=0.56 IRED=0.52 |
| wt_gly | ikame | 6 | 3 | 3 |  | 0 | 0.499 | AmiE=0.51 GOase=0.49 PafA=0.48 BglB=0.51 RhlA=0.49 IRED=0.52 |
| c15 | konum | 6 | 4 | 1 |  | 1 | 0.513 | AmiE=0.55 GOase=0.50 PafA=0.51 BglB=0.51 RhlA=0.50 IRED=0.51 |
| n15 | konum | 6 | 3 | 0 |  | 0 | 0.504 | AmiE=0.52 GOase=0.50 PafA=0.50 BglB=0.51 RhlA=0.50 IRED=0.50 |
| rel_pos | konum | 6 | 3 | 3 |  | 0 | 0.49 | AmiE=0.54 GOase=0.44 PafA=0.45 BglB=0.50 RhlA=0.49 IRED=0.52 |
| term15 | konum | 6 | 4 | 1 |  | 1 | 0.517 | AmiE=0.57 GOase=0.50 PafA=0.51 BglB=0.51 RhlA=0.50 IRED=0.51 |
| ref_esm1v_llr | referans | 6 | 5 | 1 |  | 2 | 0.562 | AmiE=0.69 GOase=0.56 PafA=0.53 BglB=0.48 RhlA=0.52 IRED=0.59 |
| ref_esm2_llr | referans | 6 | 6 | 0 | EVET | 2 | 0.559 | AmiE=0.58 GOase=0.63 PafA=0.50 BglB=0.56 RhlA=0.54 IRED=0.55 |
| ref_sap_llr | referans | 6 | 6 | 0 | EVET | 4 | 0.587 | AmiE=0.64 GOase=0.64 PafA=0.50 BglB=0.59 RhlA=0.55 IRED=0.60 |
| ref_zs_rank | referans | 6 | 6 | 0 | EVET | 3 | 0.584 | AmiE=0.69 GOase=0.63 PafA=0.52 BglB=0.55 RhlA=0.52 IRED=0.59 |
| cn10 | yapisal | 6 | 0 | 6 | EVET | 1 | 0.458 | AmiE=0.45 GOase=0.49 PafA=0.46 BglB=0.48 RhlA=0.44 IRED=0.43 |
| d_act | yapisal | 4 | 3 | 1 |  | 1 | 0.534 | AmiE=0.55 GOase=0.49 PafA=0.57 BglB=0.53 |
| d_site | yapisal | 5 | 5 | 0 | EVET | 1 | 0.542 | AmiE=0.55 GOase=0.53 PafA=0.56 BglB=0.53 IRED=0.54 |
| plddt | yapisal | 6 | 2 | 4 |  | 2 | 0.485 | AmiE=0.42 GOase=0.37 PafA=0.53 BglB=0.48 RhlA=0.64 IRED=0.46 |
| rad | yapisal | 6 | 5 | 1 |  | 1 | 0.539 | AmiE=0.56 GOase=0.49 PafA=0.55 BglB=0.54 RhlA=0.56 IRED=0.53 |
| rsa | yapisal | 6 | 6 | 0 | EVET | 2 | 0.567 | AmiE=0.60 GOase=0.58 PafA=0.53 BglB=0.54 RhlA=0.57 IRED=0.58 |

Tum tolere-kume x iyilestirici-tanimi x birim-sayimi kombinasyonlari (referans PLM skorlari haric; gurultu orani = rastgele ozelligin "tutarli" sayilma orani, iki gurultu turunun ortalamasi; analitik beklenti 2 x 0.5^k: k=4 icin 0.125, k=5 icin 0.0625, k=6 icin 0.031, k=7 icin 0.016):

| birim sayimi | tolere kume | iyilestirici | azami birim | gurultu tutarlilik orani | test edilen (>=4 birim) | tutarli | tutarli ozellikler (yon) |
|---|---|---|---|---|---|---|---|
| kumelenmis | tolA | imp_primary | 4 | 0.110 | 22 | 7 | abs_d_vol-, blosum62+, cn10-, d_chg-, d_site+, rad+, rsa+ |
| kumelenmis | tolA | imp_lenient | 6 | 0.030 | 23 | 3 | cn10-, d_site+, rsa+ |
| kumelenmis | tolB | imp_primary | 4 | 0.103 | 22 | 2 | d_chg-, rad+ |
| kumelenmis | tolB | imp_lenient | 5 | 0.058 | 23 | 1 | plddt- |
| kumelenmis | tolL | imp_primary | 4 | 0.130 | 22 | 5 | blosum62+, cn10-, plddt-, rad+, rsa+ |
| kumelenmis | tolL | imp_lenient | 6 | 0.020 | 23 | 1 | rsa+ |
| kumelenmis | tolL2 | imp_primary | 4 | 0.138 | 22 | 2 | cn10-, plddt- |
| kumelenmis | tolL2 | imp_lenient | 6 | 0.033 | 23 | 0 | yok |
| kumelenmis | tolALL | imp_primary | 4 | 0.133 | 22 | 7 | abs_d_vol-, blosum62+, cn10-, d_site+, plddt-, rad+, rsa+ |
| kumelenmis | tolALL | imp_lenient | 6 | 0.035 | 23 | 8 | abs_d_vol-, blosum62+, cn10-, d_act+, d_site+, rad+, rsa+, wt_chg+ |
| ayri | tolA | imp_primary | 5 | 0.055 | 22 | 6 | abs_d_vol-, blosum62+, d_chg-, d_site+, rad+, rsa+ |
| ayri | tolA | imp_lenient | 7 | 0.018 | 23 | 3 | cn10-, d_site+, rsa+ |
| ayri | tolB | imp_primary | 5 | 0.050 | 22 | 2 | d_chg-, rad+ |
| ayri | tolB | imp_lenient | 6 | 0.035 | 23 | 1 | plddt- |
| ayri | tolL | imp_primary | 5 | 0.068 | 22 | 0 | yok |
| ayri | tolL | imp_lenient | 7 | 0.015 | 23 | 0 | yok |
| ayri | tolL2 | imp_primary | 5 | 0.065 | 22 | 0 | yok |
| ayri | tolL2 | imp_lenient | 7 | 0.013 | 23 | 0 | yok |
| ayri | tolALL | imp_primary | 5 | 0.065 | 22 | 7 | abs_d_vol-, blosum62+, cn10-, d_site+, plddt-, rad+, rsa+ |
| ayri | tolALL | imp_lenient | 7 | 0.013 | 23 | 8 | abs_d_vol-, blosum62+, cn10-, d_act+, d_site+, rad+, rsa+, wt_chg+ |

Okuma (gozlem):
- T_A ile (baslik hucreleri) tutarli isaretli tek aile yuzey acikligi/yuk kalinti: rsa +, cn10 -, rad +, d_site +. Gevsek tanimda (6 birim, gurultu orani 0.03) rsa + (alti birimin alti da > 0.5; birim ort. AUROC 0.567), cn10 - (6/6; 0.458), d_site + (5/5; 0.542). Birincil tanimda (4 birim, gurultu orani 0.11) bu uclunun yaninda rad +, blosum62 +, abs_d_vol -, d_chg - de tutarli; bunlar icin gurultu beklentisi 22 ozellikte yaklasik 2.4 yanlis tutarli ozellik; gozlenen 7. Ozellikler birbirinin ayni bilgisini tasidigindan (rsa, cn10, rad, d_site) bagimsiz test sayisi daha azdir.
- Etki kucuk: birim ortalama AUROC 0.54-0.57; GA'nin 0.5'i dislaadigi birim sayisi rsa icin gevsek tanimda en cok 2/6, birincil tanimda 0/4; d_site birincil 2/4. Hicbir ozellik >= 4 birimde hem ayni isaretli hem GA destekli degil.
- Dayaniklilik zayif: etiketli tolere kumede (T_L, T_L2) "ayri" sayimda hicbir ozellik tutarli degil; "kumelenmis" sayimda T_L gevsek yalniz rsa + (0.553, 1 birim GA destekli), T_L2 gevsek hic. Sebep PcIRED (rsa 0.475) ile SrIRED'in (0.583) ters isaretli olmasi; ikisini tek birime birlestirmek tutarliligi uretiyor. T_B'de (LLR oy kumesi) tutarli olan yalniz plddt - (gevsek, 0.452, 0 birim GA destekli) ve d_chg - / rad + (birincil).
- Kisitsiz kumede (T_ALL) ayni aile cok daha guclu ve cok daha tutarli: gevsek tanimda rsa + 0.652 (6 birimin 5'i GA destekli), blosum62 + 0.638, cn10 - 0.385, d_site + 0.604, rad + 0.603. Tolere kumeye girince AUROC 0.54-0.57'ye dusuyor; yani bu ozelliklerin bilgisinin buyuk kismi "zararli mi tolere mi" ayrimindadir, iyilestirici-notr ayriminda degil.
- Tutarsiz olanlar (isaret enzimden enzime degisiyor): mut_hphob (PafA 0.67, PcIRED 0.39, BglB 0.41), mut_hyd, d_hyd, d_vol (AmiE 0.46, PafA 0.61), mut_gly (PafA 0.33, digerleri 0.5), plddt (AmiE 0.37-0.45, PafA 0.52), rel_pos, wt_gly, wt_chg, mut_pro, mut_arom. 
- Duz cevap: katı kurala gore tutarli ozellik yok demek yanlis olur (yuzey acikligi ailesi gecer), ama "guvenilir ikinci asama ayirici var" demek de yanlis olur: etki 0.54-0.57, GA destekli birim <= 2, tolere kume tanimina ve birim sayimina duyarli.

Konum-ici (ayni konumda iyilestirici ve digerleri; yalniz ikame ozellikleri ve referans PLM; P2_auroc_long.csv, sutun within): BLOSUM62 gevsek tanimda 9 manzaranin 8'inde > 0.5 (AmiE 0.66/0.57/0.58, GOase 0.56, PafA 0.60, SrIRED 0.56, BglB 0.55, RhlA 0.71; PcIRED 0.46), birincil tanimda 7'nin 5'inde; PafA ve RhlA'da konum-ici cift sayisi cok az (66 ve 7), PafA icin guvenilmez. Yani ayni konumda iyilestirici, cogunlukla daha "muhafazakar" bir ikame; bu da PLM LLR ile buyuk olcude ortusen bir bilgidir (ref_zs_rank konum-ici 0.50-0.74).

## 5. Gozlem 4 (PLAN DISI, betimsel): bu ozellikler zs_rank'a tamamlayici mi

Plan dosyasinda yoktu; "ozellikler zs_rank'a ek bilgi mi katiyor" sorusuna tek bakis olarak eklendi, sonuc raporun ana bulgusuna dahil edilmedi. (a) Ozelligin AUROC'u zs_rank yuzdeligi decilleri icinde (katmanli, ciftli); (b) esit agirlikli sira-toplami zs_pct + w x isaret x ozellik_pct (w = 0.5 ve 1.0; isaret = diger birimlerde gozlenen ortalama isaret, birakilan-birim-disarida; ayarlama yok), konum-bootstrap (300) ile delta AUROC GA'si. "manzara" sutunu AmiE'nin uc substratini ayri sayar (bagimsiz birim degildir); d_site icin PcIRED ve RhlA yok.

| iyilestirici | kapsam | ozellik | manzara | zs_rank AUROC (ort.) | ozellik AUROC (ort.) | ozellik AUROC, zs-decil icinde (ort.) | delta w=0.5 (ort.) | delta w=1.0 (ort.) | delta>0 manzara |
|---|---|---|---|---|---|---|---|---|---|
| imp_primary | tolA | blosum62 | 7 | 0.609 | 0.535 | 0.521 | -0.001 | -0.011 | 3/7 (GA>0: 1, GA<0: 0) |
| imp_primary | tolA | cn10 | 7 | 0.609 | 0.451 | 0.468 | 0.003 | -0.008 | 4/7 (GA>0: 0, GA<0: 0) |
| imp_primary | tolA | d_site | 6 | 0.605 | 0.569 | 0.555 | 0.014 | 0.012 | 4/6 (GA>0: 0, GA<0: 0) |
| imp_primary | tolA | rad | 7 | 0.609 | 0.564 | 0.549 | 0.009 | 0.004 | 3/7 (GA>0: 1, GA<0: 0) |
| imp_primary | tolA | rsa | 7 | 0.609 | 0.551 | 0.528 | 0.001 | -0.008 | 4/7 (GA>0: 0, GA<0: 1) |
| imp_primary | tum | blosum62 | 7 | 0.702 | 0.592 | 0.514 | -0.009 | -0.025 | 2/7 (GA>0: 0, GA<0: 2) |
| imp_primary | tum | cn10 | 7 | 0.702 | 0.374 | 0.45 | 0.003 | -0.007 | 4/7 (GA>0: 1, GA<0: 0) |
| imp_primary | tum | d_site | 6 | 0.726 | 0.623 | 0.553 | 0.002 | -0.013 | 2/6 (GA>0: 0, GA<0: 0) |
| imp_primary | tum | rad | 7 | 0.702 | 0.624 | 0.546 | 0.0 | -0.01 | 2/7 (GA>0: 1, GA<0: 0) |
| imp_primary | tum | rsa | 7 | 0.702 | 0.632 | 0.547 | 0.003 | -0.006 | 4/7 (GA>0: 1, GA<0: 1) |
| imp_lenient | tolA | blosum62 | 9 | 0.61 | 0.567 | 0.554 | 0.012 | 0.008 | 4/9 (GA>0: 1, GA<0: 2) |
| imp_lenient | tolA | cn10 | 9 | 0.61 | 0.452 | 0.477 | 0.002 | -0.01 | 5/9 (GA>0: 0, GA<0: 1) |
| imp_lenient | tolA | d_site | 7 | 0.627 | 0.544 | 0.528 | -0.001 | -0.014 | 4/7 (GA>0: 0, GA<0: 1) |
| imp_lenient | tolA | rad | 9 | 0.61 | 0.542 | 0.532 | -0.001 | -0.012 | 5/9 (GA>0: 0, GA<0: 1) |
| imp_lenient | tolA | rsa | 9 | 0.61 | 0.575 | 0.548 | 0.011 | 0.009 | 7/9 (GA>0: 2, GA<0: 0) |
| imp_lenient | tum | blosum62 | 9 | 0.733 | 0.628 | 0.549 | 0.0 | -0.013 | 4/9 (GA>0: 0, GA<0: 2) |
| imp_lenient | tum | cn10 | 9 | 0.733 | 0.375 | 0.459 | -0.001 | -0.017 | 4/9 (GA>0: 2, GA<0: 1) |
| imp_lenient | tum | d_site | 7 | 0.754 | 0.615 | 0.539 | -0.005 | -0.027 | 3/7 (GA>0: 0, GA<0: 2) |
| imp_lenient | tum | rad | 9 | 0.733 | 0.612 | 0.539 | -0.007 | -0.026 | 3/9 (GA>0: 0, GA<0: 2) |
| imp_lenient | tum | rsa | 9 | 0.733 | 0.657 | 0.573 | 0.008 | -0.003 | 6/9 (GA>0: 1, GA<0: 1) |

Okuma (gozlem): ozelligin tek basina AUROC'u (tum manzara) 0.59-0.63 (rsa 0.632, d_site 0.623, rad 0.624, blosum62 0.592; cn10 0.374 = ters isaretle 0.626) iken zs_rank ile ayni zs_rank decilinde AUROC 0.51-0.55'e iniyor; zs_rank'a esit agirlikli (w = 0.5) eklemek ortalama delta AUROC'u -0.009 ile +0.014 arasinda, w = 1.0 ile -0.027 ile +0.012 arasinda birakiyor; manzara bazinda GA'lar sifiri iki yone de iciriyor (en iyi durum: gevsek tanim, tolere kume, rsa; 9 manzaranin 7'sinde delta > 0, ortalama +0.011, GA > 0 olan 2, GA < 0 olan 0). Yani bu ozelliklerin bilgisi buyuk olcude zs_rank ile ayni; ikinci asama olarak eklemeleri olculebilir bir kazanc vaat etmiyor. Bu bir yontem testi degildir.

## 6. Neden: betimsel cikarimlar (gozlem ile cikarim ayri)

Gozlem A. zs_rank'in iyilestirici-AUROC'u tum manzarada 0.70 (ort.; AmiE ACT 0.861, PR 0.828, IB 0.705, PafA 0.633, SrIRED 0.647, PcIRED 0.556, BglB 0.682), yani iyilestiriciler genel olarak PLM'in "tolere" yarisinda; ayni sey tek basina yuzey acikligi (0.632) veya aktif bolgeye uzaklik (0.623) ile de kismen goruluyor.
Gozlem B. Tolere kumeye girdikten sonra hem PLM skoru (zs_rank birim ort. 0.58) hem etiketsiz ozellikler (en iyi 0.54-0.57) yalniz zayif ayiriyor.
Gozlem C. PLM'nin tolere yarisi iyilestiricilerin tamamini icermiyor: PafA, SrIRED, PcIRED'de iyilestiricilerin %32-49'u alt yarimda.
Gozlem D. AmiE'de PLM tolere kume icinde de siralama yapiyor (ACT 0.76, PR 0.68; konum-ici 0.71/0.62) ve iyilestiricilerin %97'si ust yarimda; PafA/BglB'de bu yok (0.50/0.51). IRED'ler arasi (0.63-0.64) ara.

Cikarim 1 (neden calisiyor). Sistemin gorunen basarisi (AmiE ACT/PR EF 27/12) buyuk olcude iyilestiricilerin PLM'nin ust yarisinda toplanmasi ve PLM'nin bu yarida da (AmiE'ye ozgu biçimde) siralama yapmasindan geliyor; bu iki kosul (a) AmiE'de iyilestirici = secilim fitnessinde WT uzeri, (b) iyilestiriciler ayni konumda hafifce daha muhafazakar ikameler, ve hafifce daha acik yuzeyli konumlardir (AUROC 0.54-0.60 duzeyinde). Kanit: Gozlem A, D; BLOSUM62 konum-ici > 0.5. Bu cikarim yalniz bir enzim ailesine (AmiE) dayaniyor.
Cikarim 2 (neden basarisiz oluyor). (i) Iyilestiricilerin onemli kismi PLM'nin "zararli" yarisinda (PcIRED %49, SrIRED %35, PafA %32); hicbir ust-sira stratejisi bunlari bulamaz. (ii) Tolere yarida bile iyilestirici ile notr, etiketsiz yapisal/evrimsel ozelliklerle ve PLM ile ancak AUROC 0.5-0.6 ayrilabiliyor; yani tolere kume icinde ek siralama kazanci kucuk. (iii) Iyilestirici isareti enzime/readout'a bagimli (ikame ozelliklerinin cogu isaret degistiriyor).
Cikarim 3 (neden daha iyi bir ikinci asama kolay degil). Elde edilen tek tutarli aile (yuzey/uzak-bolge) zs_rank ile buyuk olcude ortak bilgi tasiyor (Gozlem 4); MSA korunumu (wt_freq, entropi) ayirmiyor; ikame sinifi ozellikleri isaret degistiriyor.

## 7. Daha iyi bir yontem icin hipotezler (her biri: kanit ve YENI enzimlerde sinama)

H1. Ikinci asama icin elle yapilmis etiketsiz ozellik eklemek (yuzey acikligi, aktif bolge uzakligi, BLOSUM) zs_rank'a olculebilir ek vermeyecek. Kanit: tutarli ailenin AUROC'u 0.54-0.57; zs_rank decilinde 0.51-0.55; delta AUROC -0.01..+0.014. Sinama: yeni enzimlerde onceden yazilmis tek kural (zs_pct + 0.5 x isaretli ozellik_pct, isaretler bu calismadan sabit) ile zs_rank'in iyilestirici-AUROC farki; en az 12-15 yeni bagimsiz enzim gerek (bkz. H7). Beklenen sonuc "fark yok"; sonuc bu degilse hipotez cokmus olur.
H2. Aktif bolgeye/ligand bolgesine uzaklik ve yuzey acikligi, gelistirilmis sirada "tutarli ama zayif bir on bilgi" olarak yalniz esit puanli adaylar arasinda kirici olarak kullanilmali. Kanit: d_site + (AmiE 0.57, PafA 0.58, BglB 0.59, IRED 0.53; 4/4), rsa + (4/4). Sinama: yeni enzimlerde, UniProt aktif/baglanma kaydi olanlarda, tolere kume (ust yarim) icinde d_site AUROC'unun 0.5 ustu cikma orani (onceden belirlenmis isaret +), en az 8 iyilestirici koşuluyla; ekibin MCR-C bilgisi (iyilestiriciler ligand'dan 22-28 A) yonu destekliyor, ama bu analizde MCR-C etiketi kullanilmadi.
H3. Iyilestiriciler homologlarda gorulen amino asitlere egilimli (mut_freq +, lor +; 3/3 enzim, 0.51-0.63), konum korunumu ise ayirmiyor. Bu, daha once gozlenen "MSA uyesi korelasyonu yukseltmedi" bulgusuyla celismez: korelasyon tum manzarada zararli/tolere ayriminin egemenliginde olculmustu; asil soru tolere kume icinde mut_freq. Sinama: >= 6 yeni enzimde (MSA sunucusu izni gerekir) tolere kume icinde mut_freq AUROC'u, isaret + onceden yazilmis.
H4. PLM'nin iyilestirici ayirma gucu readout tipine bagli: secilim/fitness (AmiE ACT/PR 0.76/0.68; IRED 0.63-0.64) saf enzim kinetigi (PafA 0.50, BglB 0.51) uzerine. Kanit: bu tablo, ama enzim sayisi 2 ve 3. Yontem sonucu: beklenti ve guven araligi readout tipine gore ayri raporlanmali (platformun gosterecegi "bu enzim icin beklenti" ifadesi). Sinama: yeni enzimlerde readout tipi once etiketlenir (fitness/secilim, kinetik, termostabilite), tolere kume icinde zs_rank AUROC'u iki grupta karsilastirilir; her grupta >= 4 enzim.
H5. Konum cesitliligi: AmiE ACT'de iyilestiricilerin %41'i 5 konumda (T_A icinde), diger panellerde dagınık; ust-k listesinin ayni konumdan cok varyant icermesi yapay olarak "tekil konum" isabetini sisirir (ust-26 isabetleri 7/5/4 konumda). Sinama: yeni enzimlerde ayni ust-k listesini konum basina en fazla 2 varyantla sinirlayip bulunan farkli iyilestirici-konum sayisini serbest listeyle karsilastirmak.
H6. Uc 15 kalinti (AmiE: %12.9 a karsi %1.4) bir secilim/ifade yapisi (ornek: ceviri baslangici, mRNA yapisi) olabilir; enzimin kendi aktivitesiyle ilgili degil. Sinama: yeni enzimlerde uc bolge varyantlarinin iyilestirici orani ile uc-bolge dizi/kodon ozellikleri karsilastirilir ve mumkunse ayni varyantlar ikinci bir readout'ta (ornek: saf enzim kinetigi) olculur; kanit yalniz AmiE oldugu icin dusuk guvenli.
H7. Mevcut kanitin istatistiksel gucu dusuk (4-6 bagimsiz birim; her birimde 8-300 iyilestirici). Bu bir yontem hipotezi degil bir sinama tasarimi: yukaridaki H1-H3 icin onceden yazilmis isaret ve ozellik listesiyle (rsa, d_site, mut_freq, blosum62, zs_rank) yeni bagimsiz enzim kumeleri (ProteinGym/EnzyArena'daki 76 kume dahil olmak uzere, kesif verisi oldugundan ayri tutulmus yeni kumeler tercih edilir) uzerinde tek seferlik tutarlilik testi yapilir; "tutarli" esigi ve gurultu orani (bu calismadaki gibi) onceden kilitlenir.

## 8. Sinirlar (acik)

- Bagimsiz birim sayisi cok az: uygun birimler birincil tanimda en cok 4-5, gevsek tanimda 6-7; her enzim tek kume; AmiE'nin uc substrati ayni varyantlar ve ayni konumlar (tek birim); SrIRED ile PcIRED kume kuralina gore ayni kume (iki sayim da verildi). 4 birimde rastgele ozelligin tutarli sayilma olasiligi %11-14.
- Konumlar kumeleniyor: bootstrap konum duzeyinde yapildi ama AmiE'de konum basina ~18 varyant, PafA/BglB'de ~1-2; panel yogunlugu farki AUROC'u etkileyebilir. Konum-ici AUROC PafA'da (<= 66 cift) ve RhlA'da (7 cift) guvenilmez.
- Iyilestirici etiketi gurultulu: SrIRED/PcIRED'de birincil iyilestiricilerin cogu nominal (sigma ile guvenli iyilestirici SrIRED'de 4, PcIRED'de 7); gevsek tanim (oran > 1.0 x WT) gurultu icindeki varyantlari da icerir. BglB etiketi kcat, PafA kcat/KM, AmiE ve IRED secilim/fitness, GOase tarama orani; ayni "iyilestirici" kelimesi farkli seyleri olcuyor.
- Etiketler ayni anda hem iyilestirici hem tolere tanimlarinda kullanildigindan T_L ve T_L2 kumeleri etiketle tanimlidir; T_A/T_B etiketsizdir ama zs_rank'a bagli oldugundan PLM ile ozellik iliskisi (ornek: rsa ile zs_rank Spearman 0.24 AmiE'de, 0.03-0.18 digerlerinde) kume icinde dolayli rol oynayabilir.
- Yapisal ozellikler AlphaFold monomer modelinden: oligomer arayuzu (AmiE'nin oligomerik oldugu literatur bilgisidir, burada dogrulanmadi) yuzey acik gorunur; GOase panelinde WT harflerinin %2.3'u UniProt dizisiyle uyusmuyor (muhtemelen tarama arka plani farki; dogrulanmadi); PcIRED ve RhlA icin UniProt aktif/baglanma kaydi yok, SrIRED'de yalniz kofaktor bagli kalintilar var; d_act/d_site bu yuzden eksik.
- MSA'lar yalniz PafA, SrIRED, BglB icin (Plan_v9/msa); AmiE icin MSA indirilmedi; evrimsel ozellikler >= 4 birim kriterini saglayamaz.
- Cok sayida ozellik, cok sayida tolere/iyilestirici tanimi denendi; tum kombinasyonlar tablolarda. Baslik hucreleri onceden belirlenmisti (T_A birincil + gevsek). Yukaridaki "tutarli" listeleri coklu karsilastirma duzeltmesi icermez; gurultu ozelligi orani ve analitik 2 x 0.5^k beklentisi baglam icin verildi.
- Eksik olan: uc 15 kalinti, term15, kendi dagilimi nedeniyle yalniz AmiE'de sinanabildi.

## 9. Dosyalar

`P2_auroc_long.csv` (tum hucreler: tolere kume x iyilestirici x manzara x ozellik; AUROC, GA, konum-ici), `P2_tolerated_descriptives.csv`, `P2_sign_consistency.csv`, `P2_null_rates.csv`, `P2_headline_tolA_imp_primary.csv`, `P2_headline_tolA_imp_lenient.csv`, `P2_extra_conditional_on_zs.csv` (plan disi), `P2_terminal_counts.csv`, `P2_mapping_report.json`. Kod: `p2lib.py`, `build_p2.py`, `run_p2.py`, `extra_p2.py`, `report_tables_p2.py`, `snips_p2.py`, `make_report_p2.py`, `summarize_p2.py`.
Teknik not (sonucu etkilemez): `run_p2.py` bellek sinirlari nedeniyle seri calistirildi; bootstrap 100'luk gruplarla yapildi (ayni tohum, ayni dagilim).
