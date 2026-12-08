# KRITERLER L2 - veri ve alternatif hedef taramasi (2026-12-08)

Durum: kisa on-kayit. Bu bilesen bir yontem degerlendirmesi degil, veri arastirmasidir; bu nedenle "basari/oldurme" kurallari veri kumelerinin elenmesi ve siralanmasi icindir. Sonuclar kesifseldir (exploratory).

## 1. Sabit tarama menusu (yalniz bunlar taranir)
1. UniProt "Mutagenesis" ek aciklamalari (malonyl-CoA reduktaz ailesi, EC 1.2.1.75 ve komsulari, Pfam PF00106 SDR, EC 1.* geneli).
2. BRENDA (lisans, toplu indirme, EC 1.2.1.75 "Protein Variants" bolumu) ve SABIO-RK (lisans, API).
3. PDB bagli mutant makaleleri (MCR ailesi: Chloroflexus, Roseiflexus, Porphyrobacter/Erythrobacter, Metallosphaera, Sulfurisphaera; malonat semialdehit reduktaz).
4. MaveDB, ProteinGym (yerel kopya), FLIP/FLIP2 (Zenodo 18433203), Align Foundation Protein Engineering Tournament verileri, EnzEngDB (yerel), Hugging Face (VenusMutHub, TadA-Bench), Zenodo/Figshare yayinlari 2024-2026, HT-MEK / EP-Seq / lrDMS / buyume-eslesmeli secim.
5. MCR-C ailesi icin yayimlanmis her olculmus varyantin dokumu (Liu 2013, Liu 2016, Zhang 2023, Kabasakal 2024, Lertsriwong 2025, Li 2026, Son 2020, Cavuzic 2024 ve diger).

## 2. Her veri kumesi icin kaydedilecek alanlar
ad, enzim, tekli sayisi, >=1,5x iyilestirici sayisi (verilmisse), olcut, lisans, URL/DOI, indirme boyutu, WT referansi var mi, ekibin diskinde var mi, SDR/NADPH ailesine uygunluk, Windows/D: uygulanabilirlik, kanit duzeyi (A: veri sayfasi veya tam metin okundu; B: yalniz ozet; C: ikincil kaynak).

## 3. Eleme (oldurme) kurallari - alternatif hedef adayi icin
- E1: lisans acik degilse (CC0, CC BY, MIT, Apache, CC BY-SA) aday disi; lisans belirsizse "belirsiz" yazilir ve aday sirasi dusurulur.
- E2: tekli ikame sayisi < 1000 ise "ana hedef" olamaz (yalniz yardimci olabilir).
- E3: WT / ebeveyn referansi yoksa veya iyilestirici tanimlanamiyorsa "iyilestirici gostergesi" icin kullanilamaz.
- E4: protein uzunlugu > 700 aa ise 8 GB GPU'da SaProt/ESM-2 650M puanlamasi icin "riskli" isaretlenir.
- E5: Kilitli dis dogrulama paneli (GOase ve track-B) bu bilesende acilmaz, indirilmez, etiketine bakilmaz; yalniz var oldugu not edilir.

## 4. Siralama olcutleri (agirliksiz, kural-tabanli)
(i) etiketli tekli sayisi, (ii) iyilestirici payi ve WT referansi, (iii) olcut tipi (kcat > aktivite > buyume), (iv) SDR/NADPH benzerligi, (v) yapi ve GPU uygunlugu, (vi) lisans, (vii) ekipte zaten var olma ve bagimsizlik. Hicbir aday tum olcutleri karsilamazsa bu acikca yazilir; siralama bir "en iyi 2-3" onerisidir, kanit degildir.

## 5. MCR-C ailesi icin sayim kurali
"Etiketli varyant" = yayinda bir olcum (sayisal veya nitel: olu / benzer / azalmis / artmis) ile iliskilendirilmis, UniProt numaralamasi dogrulanmis bir amino asit degisimi. Sayim tekli ve coklu ayri verilir; konak titresi (3-HP g/L) enzim etiketi sayilmaz, ayri listelenir.

## 6. Degismezlik
Bu dosya olusturulduktan sonra duzenlenmez; sapmalar SAPMA_L2.md dosyasina yazilir.
