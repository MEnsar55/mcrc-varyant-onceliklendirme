# P2 mercegi: iyilestirici ile notr ayrimi (tolere edilen varyantlar icinde) - ANALIZ PLANI

Durum: kesif/betimsel. Bu plan hesaptan ONCE yazildi ve sonradan DEGISTIRILMEZ. Sonuc hangi yonde cikarsa cikarsin raporlanir.
Hesap oncesi yalnizca tablo basliklarina, satir sayilarina ve etiketlerin marjinal dagilimina (kac iyilestirici var) bakildi; ozellik-etiket iliskisine bakilmadi.

## 1. Veri (hepsi KESIF verisi, etiketler acik)
AmiE ACT, PR, IB (6289/6291/6228 varyant; ayni 341 konum, ayni varyantlar), GOase P0CS93 (6685), PafA Q9KJX5 (1016), SrIRED D2B7Z8 (1207),
PcIRED A0A0G4PFF8 (750), BglB P22505 (556, etiket = kcat, oran = kcat / WT kcat 7.64773), RhlA Q51559 (105), PLB1 O54728 (12).
PSEN1 P49768 (10 varyant) bu mercekte listede olmadigi ve enzim olmadigi icin disarida. Kutuphane/etiket kaynaklari gorev metnindeki dosyalar. MCR-C etiketleri ACILMAZ.

## 2. Tanimlar (sabit)
Iyilestirici (birincil, ekibin tanimi): oran >= 1.5 x WT (good15); AmiE icin zeta > 0.15 (kilitli sonuc dosyasindaki esik).
Iyilestirici (gevsek, duyarlilik): oran > 1.0 x WT; AmiE icin zeta > 0. Gevsek tanim yalnizca birincil tanimda yeterli pozitif olmayan
manzaralar (GOase 4, RhlA 3, PLB1 3 iyilestirici) icin ve tutarlilik tablosunun ikinci kolu olarak kullanilir.
Tolere edilen kumeler (her manzara icinde ayri hesaplanir):
- T_A (ETIKETSIZ, birincil): zs_rank manzara icinde ortalama-sira yuzdeligi >= 0.50 (ust yarim).
- T_B (ETIKETSIZ): sap_llr, esm2_llr, esm1v_llr uc tanesinden en az ikisi > 0.
- T_L (ETIKETLI): oran >= 0.5 x WT; AmiE icin zeta > -0.5.
- T_L2 (ETIKETLI, siki): oran >= 0.8 x WT; AmiE icin zeta > -0.15.
- T_ALL: kume kisitlamasi yok (referans).
Birincil basliklar: T_A x birincil iyilestirici ve T_A x gevsek iyilestirici. Digerleri duyarlilik olarak tam tabloda verilir.
Bir (manzara, tolere kume, iyilestirici tanimi) hucresi "uygun" sayilir: kume icinde en az 8 iyilestirici VE en az 8 iyilestirici-olmayan varsa.
Uygun olmayan hucreler tabloda gosterilir, tutarlilik sayimina girmez.

## 3. Ozellikler (etiketsiz; hepsi bu listeyle sabit, sonradan eklenmez/cikarilmaz)
Yapisal (AlphaFold modeli, Biopython): rsa (ShrakeRupley, mech.py ile ayni MAXASA), cn10 (CA-CA 10 A icinde komsu sayisi, kendisi haric),
plddt (AF B-faktoru), d_act (en yakin UniProt "Active site" kalintisina CA uzakligi, 40 A ile kirpili), d_site (aktif + baglanma + metal
bolgelerine en kisa), rad (CA'nin agirlik merkezine uzakligi / en buyuk yaricap). UniProt'ta aktif/baglanma kaydi yoksa d_act/d_site o manzarada
YOK (NaN) sayilir, uydurulmaz. UniProt kaydi onbellekte yoksa REST'ten tek kucuk JSON indirilir (toplam << 1 MB).
Evrimsel (yalniz PafA, SrIRED, BglB; MSA = Plan_v9/msa, lor.py'nin build fonksiyonu, %80 kimlik agirliklari): col_entropy (agirlikli Shannon,
bosluk disi), wt_freq (WT harfinin agirlikli frekansi), gap_frac, lor (ln((f_mut+0.01)/(f_wt+0.01))), mut_freq. AmiE/GOase/PcIRED/RhlA/PLB1 icin MSA indirilmez, atlanir.
Dizi-konum: n15 (ilk 15 kalinti), c15 (son 15 kalinti), term15 (ikisinden biri), rel_pos (konum / uzunluk).
Ikame: d_hyd (Kyte-Doolittle mut - wt), mut_hyd, d_vol (Zamyatnin hacmi mut - wt), abs_d_vol, d_chg (yuk mut - wt; D,E -1; K,R +1), blosum62,
mut_pro, mut_gly, mut_arom (F,W,Y), mut_hphob (A,I,L,M,F,V,W,C), mut_chg (D,E,K,R), wt_gly, wt_chg.
Referans (aday degil; PLM'nin tolere kume icindeki kendi ayirma gucu): zs_rank, sap_llr, esm2_llr, esm1v_llr.
Konum esleme: panel WT harfleri ile yapi/MSA dizisi arasinda sabit kaydirma aranir (-60..+60); eslesme < 0.95 ise genel hizalama (PcIRED icin beklenen);
eslesme orani her manzara icin raporlanir.

## 4. Istatistik
Her (manzara, kume, tanim, ozellik): AUROC = P(ozellik_iyilestirici > ozellik_diger) + 0.5 P(esit), Mann-Whitney sira yontemi.
Yuksek ozellik degeri = iyilestirici yonu; sign = AUROC - 0.5. %95 GA: KONUM bootstrap (konumlar yerine koyarak 1000 kez, seed sabit 20261208), yuzdelik yontemi.
Konum-ici (ikame ozellikleri icin): her konumda en az bir iyilestirici ve bir diger bulunan konumlar uzerinden ciftlerin agirlikli AUROC'u (konum-ici, konum karistiricisini ayirir).
AmiE uc substrat TEK birim sayilir: birim isareti = uc AUROC'un ortalamasinin isareti (ayrica uc substratin isaret uyumu raporlanir).
Bagimsiz birim sayisi iki sekilde: (a) "ayri": AmiE, GOase, PafA, SrIRED, PcIRED, BglB, RhlA, PLB1 (uygun olanlar);
(b) "kumelenmis" (baslik): SrIRED+PcIRED ayni IRED kumesinde (ekibin v2.2 kume kurali) tek birim, isaret = iki AUROC ortalamasinin isareti.
"Tutarli" = uygun birim sayisi >= 4 ve hepsinde ayni isaret (AUROC tam 0.5 olan tutarsiz sayilir). Ek olarak "desteklenen birim" sayisi
(GA 0.5'i disliyor ve isaret ortak yonde) yazilir.
Sans duzeyi: her manzarada 200 rastgele konum-duzeyi ve 200 rastgele varyant-duzeyi gurultu ozelligi ayni boru hattindan gecirilir; "tutarli" sayilma orani
empirik sans orani olarak raporlanir. Cok sayida ozellik denendigi icin ozellik sayisi x sans orani beklenen yanlis-tutarli sayi olarak yazilir.
Ek betimsel olcumler: iyilestiricilerin kac tanesi tolere kumeye girer (geri cagirma), tolere kume icinde taban oran, farkli iyilestirici konum sayisi,
iyilestiricilerin en cok iyilestirici barindiran 5 konuma yogunlasma payi.

## 5. Yapilmayacaklar
Egitilmis model, ozellik secimi/ayarlama, esik taramasi yok. Yeni indirme yalnizca eksik UniProt kayitlari (kucuk JSON). GPU kullanilmaz. Hicbir ozellik
bu listeye sonradan eklenmez; ilginc bulunan ek iliskiler rapora "plan disi, betimsel" etiketiyle ayrica yazilir.
