# P4 plani: model bilesenleri ve toplama (hesaplamadan once yazildi, sonradan duzenlenmeyecek)

Tarih: 2026-12-08. Kapsam: betimsel/kesif. Hicbir sonuc dogrulama degildir. MCR-C (malonil-CoA redüktaz) etiketleri hicbir analizde kullanilmaz. Etiketler yalnizca bilesen karsilastirmasi ve "neden" tanisi icin okunur; son yontem ayarina girmez. Kural secimi sonuc gorulerek degistirilmez: asagida listelenen kurallar ve esik izgaralari onceden sabittir, hepsi raporlanir (basarisiz olanlar dahil).

## 0. Veri havuzu (hepsi ham LLR iceren paneller)
- Yogun/ozel: AmiE (ACT, PR, IB; ayni 6.2-6.4 bin varyant, uc etiket kumesi), GOase (6.685), PafA, SrIRED, PcIRED (benchmark csv), BglB, PjxA, GDH (v7 s8_rows), NucB (tekli; etiket kategorik: activity_level), B hatti (RhlA Q51559, PLB1 O54728, PSEN1 P49768; kucuk).
- Genis: EnzyArena WT-referansli kcat ve kcat/Km paneller (n>=10), C2 (EnzyExtractDB) paneller, MK store (kcat), ProteinGym tam DMS store (166 panel; pg_type: Activity, Binding, Expression, OrganismalFitness, Stability). Kume atamasi: clusters_ev.json (EV) ve clusters_pg.json.
- Iyilestirici tanimi: kinetik paneller ratio >= 1,5 x WT (EV ile ayni); AmiE zeta > 0,15 (kilitli sonuc dosyasindaki tanim) ve duyarlilik olarak zeta > 0,30; ProteinGym: panel icinde ust %5 (betimsel vekil, "iyilestirici" denmez). Sürekli etiketle Spearman her panelde hesaplanir.

## 1. Panel basina olcumler (her panel x her puanlayici)
Puanlayicilar: SaProt, ESM-2 650M, ESM-1v, zs_rank (uc siranin toplami, panel ici), z-skor ortalamasi (LLR'lerin panel ici z'si), max-sira, min-sira (uzlasi kapisi), medyan-sira, SaProt-agirlikli 2:1:1 sira toplami, sira carpimi, uclu icinden her ikili toplam (SaProt+ESM-1v, SaProt+ESM-2, ESM-2+ESM-1v), BLOSUM62, konum-ortalama LLR (konum etkisi).
Olcumler: AUROC_imp, Spearman (surekli etiket), precision@10, @26, ilk %1 (yogun panellerde), beklenen rastgele isabet. Kume duzeyinde ortalama (kume basina once panel ortalamasi, sonra kumeler uzerinde esit agirlik), kume-bootstrap %95 GA (B=2000, sabit tohum). Referans dogrulama: EV'deki 76 kume ortalamalarini (0,566 / 0,590 / 0,581 / 0,546 / 0,544) yeniden uretmek zorunlu kontrol; uyusmazsa raporlanir.

## 2. Bilesenlerin uyumu ve etkin oy sayisi
Panel basina uc bilesen arasi ikili Spearman, ortalama ikili rho; etkin oy sayisi N_eff = (toplam lambda)^2 / (toplam lambda^2) (3x3 Spearman korelasyon matrisinin ozdegerleri), ilk-26 ve ilk-%5 kesisim orani (Jaccard), "yalniz bir model ust %10'da diyor" orani. Yogun panellerde ve ProteinGym'de rho dagilimi; MCR-C'nin yalniz etiketsiz 0,71 degeri anilir (yeniden hesaplanmaz).

## 3. Toplama neden kazanir/kaybeder
(a) Topluluk kazanci G = AUROC(zs_rank) - ortalama(tek model AUROC) ve G' = AUROC(zs_rank) - max(tek model); G'nin ortalama ikili rho ve bilesen AUROC yayilimi (max-min) ile iliskisi (panel duzeyi Spearman, kume duzeyi).
(b) Esit korelasyonlu gurultu modeli ile saf-benzetim egrisi (yalniz kuramsal referans; sayi uydurma yok, parametreler olculen rho ve AUROC'tan).
(c) Kume ortalamasinda zs_rank - SaProt = -0,024 farkinin kaynagi: hangi kumeler/panel turleri (EA, C2, yogun) ve hangi panel buyuklugu katmaninda; panel buyuklugu katmanlari n<=10, 11-20, 21-100, >100 (kural onceden: esitler asagi katmana).
(d) AmiE ve GOase'de ust-26 icin isabetlerin hangi bilesen tarafindan surulduguu (her varyantin bilesen sirasi; etiket yalniz sayim icin).
(e) Konum duzeyi - konum ici ayrisim: her bilesenin sinyalinin kac kismi konum ortalamasindan (konum etkisi) kac kismi ayni konum icindeki ikame ayrimindan geliyor (AUROC_imp konum-ortalama LLR ve konum icinde ortalamasi cikarilmis LLR ile).

## 4. Katmanlama
Panel duzeyi ve (mumkunse) varyant duzeyi: ortalama pLDDT (<80, 80-90, >=90), protein uzunlugu (log uzunluk tertilleri), MSA derinligi (PafA, SrIRED, BglB, malonil-CoA redüktaz a3m dosyalarindan Neff, %80 kimlik agirliklandirmasi; MCR-C etiketleri kullanilmaz; yalniz 3 etiketli enzim oldugundan betimsel), bilesen entropisi (esm2_entropy, esm1v_entropy, sap_entropy ortalamasi: etiketsiz derinlik/guven vekili), analiz turu (kinetik: kcat/kcat-Km/benchmark ratio; buyume/fitness: AmiE, ProteinGym OrganismalFitness; stabilite ile baglantili: ProteinGym Stability/Expression; baglanma: Binding). Varyant duzeyinde konum pLDDT dilimlerine (<70, 70-90, >90) gore SaProt, ESM-2, ESM-1v ve zs_rank AUROC/Spearman (AmiE, GOase, PafA, SrIRED, PcIRED, BglB, ProteinGym).

## 5. Etiketsiz kural: hangi bilesen en iyi (leave-one-cluster-out)
Onceden sabit kurallar (hepsi test edilir, hicbiri sonuca gore eklenmez/cikarilmaz):
K1 medoid: panel icinde diger ikisiyle ortalama rho'su en yuksek bilesen; K2 pLDDT kapisi: ortalama pLDDT >= T ise SaProt, degilse zs_rank (T in {70, 80, 90}); K3 uyum kapisi: ortalama ikili rho >= T ise zs_rank, degilse SaProt (T in {0,6; 0,7; 0,8}); K4 en guvenli bilesen: panelde en dusuk ortalama tahmin entropili bilesen; K5 sabit kuralar: her zaman SaProt, her zaman zs_rank, her zaman 2:1:1; K6 konum-pLDDT agirliklari: pLDDT>=90 konumlarda SaProt agirligi 2, digerinde 1 (parametresiz). Esik (T) secimi: egitim kumelerinde ortalama AUROC'u (ProteinGym icin Spearman) en yuksek yapan izgara degeri; test: disarida birakilan kume. Olcut: secilen kuralin kume duzeyi farki (kural - zs_rank, kural - SaProt, kural - "kahin" en iyi bilesen); kume-bootstrap GA. Ayrica "kahin" ust siniri verilir (etiketle secilmis en iyi bilesen: gercek bir yontem degil, tavan).

## 6. SaProt pLDDT<70 maskesi
SaProt maskeli marjinalini ayni kodla (vendor/mcrc/structure.py saprot_logprobs) cut in {0 (maskesiz), 50, 70 (mevcut), 90} icin yeniden hesaplamak: PafA (Q9KJX5), SrIRED (D2B7Z8), PcIRED (A0A0G4PFF8), GOase (P0CS93), AmiE (P11436) ve AF yapisi hazir olan, dusuk pLDDT konumlu ek paneller. GPU yalniz kilit dizini ile (D:\ISEF2\_scratch\gpu_valid.lock). Once cut=70 sonucunun kayitli sap_llr ile uyumu dogrulanir. Olcut: AUROC_imp/Spearman/zs_rank degisimi, pLDDT<70 konumlarinda ayri. Maske etkisi yalniz bu paneller icin tahmin edilir; sonuc betimseldir.
ESM-1v tek tohum: ESM-1v'nin baska tohumlari yerelde yok, indirme sinirinin (1 GB) uzerinde; dolayisiyla tohum degisimi dogrudan olculmez. Yerel yaklasimlar: (i) mevcut ESM-1v varyant hesaplari (fp16/fp32, token_dropout acik/kapali; BglB, GDH, PjxA, NucB) ile LLR ve panel metrik kaymasi (sayisal/uygulama degisimi, tohum degisimi degildir; bu sinirla yorumlanir); (ii) uclu topluluktan her uyeyi cikarma (leave-one-member-out) etkisinin panel bootstrap duyarliligi.

## 7. Cikti
Kod: D:\ISEF2\mcrc_v10\why\p4\ (README satiri ile). Tablolar: D:\ISEF2\Plan\Plan_v10\why\P4\*.csv/json. Rapor: D:\ISEF2\Plan\Plan_v10\why\P4_RAPOR.md (Turkce, "neden" cevaplari sayilarla, ardindan her biri kanit ve YENI enzimlerde test yontemi ile daha iyi bir yontem icin hipotezler). Sinirlar: etiketli bagimsiz enzim az; kume basina bir enzim; konumlar kumelidir; kucuk paneller gurultulu; ProteinGym etiketi kinetik degil; hepsi kesif.
