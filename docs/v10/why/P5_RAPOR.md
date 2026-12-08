# P5: Kaçırılan iyileştiriciler, neden kaçırılıyorlar ve ne yapılabilir

Durum: keşifsel ve betimsel. Hiçbir sayı bir doğrulama değildir; hepsi hipotez üretmek içindir. Plan dosyası `P5_PLAN.md` (sha256 767ed9049695edca71cefee32b1e1711cf8b575db05a1a903d76a69823daab63) hesaplamadan önce yazıldı ve değiştirilmedi. Plana eklenen analizler aşağıda "plan dışı" etiketiyle verilmiştir. Hiçbir malonil-CoA redüktaz etiketi açılmadı. Dondurulmuş kod (mcrc_repo, mcrc_git) değiştirilmedi.

## 0. Kısa yanıt

1. zs_rank iyileştirici ile diğer varyantları değil, zararlı ile tolere edilen varyantları ayırıyor. Tolere edilen varyantların içinde, iyileştiriciyi diğerlerinden ayırma gücü kcat/kcat-KM panellerinde (PafA, SrIRED, PcIRED, BglB) şansa yakın (AUROC 0,48-0,55); AmiE ve GOase'de orta düzeyde (0,55-0,70). Bu nedenle zs_rank'ın "çalıştığı yerde" çalışma biçimi, iyileştiricilerin tolerans bakımından elverişli konumlarda ve uçlarda yoğunlaşmasından geliyor; "çalışmadığı yerde" ise iyileştiriciler PLM açısından sıradan, hatta ortalamadan biraz daha "doğal olmayan" varyantlar gibi görünüyor.
2. Kaçırılan iyileştiriciler (medyandan kötü sıralanan) PLM skorlarında belirgin biçimde negatif: üç LLR'nin ortalamasının medyanı kcat panellerinde -4,8 ile -5,5 (tüm varyantların medyanı -3,3 ile -4,3); MSA olan enzimlerde kaçırılanların %43-50'sinde ikame edilen amino asit homologlarda %1'in altında görülüyor (taban oranı %33-36). Ancak aynı grup, aynı sıra dilimindeki iyileştirici olmayan varyantlardan etiketsiz özelliklerle ayırt edilemiyor (bölüm 4.4). Yani "doğal olmama" bir kaçırma nedeni olarak gözleniyor, ama onu telafi edecek tutarlı bir etiketsiz işaret bulunamadı.
3. Doğallıkla saptanabilirlik tavanı düşük. Üç modelin ortalama LLR'si > 0 olan iyileştirici payı: AmiE ACT %36, PR %23, IB %4; GOase (en üst %1 oran) %25; PafA %12,5; SrIRED %15; PcIRED %28; BglB %25. Yani kcat panellerinde iyileştiricilerin %72-88'i doğallık kapısının dışında kalıyor (kapının tabanı %6-18).
4. "Aktif bölgeden uzak iyileştirici kaçırılır" kalıbı AmiE ve GOase'de yeniden üretilmedi (uzaklık-sıra ilişkisi işaret değiştiriyor: ACT +0,04, PR +0,06, IB -0,22, GOase +0,35). Uç bölgeler ise önemli: AmiE ACT iyileştiricilerinin %60'ı ilk 15 / son 15 konumda (tüm varyantların %10'u), GOase'de %31 (taban %4).
5. AmiE'de zeta > 0,15 etiketinin önemli bir kısmı gürültüyle açıklanabilir: sentetik-kodon gürültüsü sd 0,07-0,11 varsayımıyla, WT benzeri varyantlardan beklenen yanlış iyileştirici üst sınırı ACT için 21-111 (gözlenen 88), PR için 23-122 (120), IB için 56-302 (483). zeta > 0,30 eşiğinde bu üst sınır 0-4 (ACT, gözlenen 15), 0-5 (PR, 47), 0-11 (IB, 142); güçlü iyileştiricilerin çoğu gürültü değildir.
6. Etiketsiz özellikler bir bilgi taşıyor ama küçük: bir-birim-dışarıda lojistik modelde yalnız "konum toleransı" öbeği (konum-ortalama, konum-minimum LLR, modeller arası uyuşmazlık) zs_rank'a göre ilk-%10 geri çağırmayı 0,228'den 0,280'e çıkardı (fark +0,052, konum-bootstrap %95 GA [0,005; 0,076]); AUROC farkı +0,010 [0,000; 0,019]. Daha zengin öbekler (ikame, genel konum, MSA, yapı, ağaç modeli) bunun üstüne anlamlı bir şey eklemedi.

## 1. Veri, tanımlar, sınırlar

Manzaralar: AmiE ACT/PR/IB (n = 6289/6291/6228; zeta); GOase (6685 tekli; oran); PafA (1016), SrIRED (1207), PcIRED (750) (ratio); BglB (556; etiket / WT kcat = 7,648). PjxA ve GDH çok küçük olduğundan (4 ve 0 iyileştirici) dışarıda kaldı. Tüm etiketler keşif verisidir.

İyileştirici tanımları plandaki gibidir: AmiE zeta > 0,15 (ACT 88, PR 120, IB 483), zeta > 0,30 (15, 47, 142), üst onluk (9, 12, 48), tekrarlı (iki tekrar da eşik üstünde; 0,15 için 76, 104, 424); GOase oran >= 1,5 (4) ve en üst %1 oran (67); PafA/SrIRED/PcIRED/BglB oran >= 1,5 (96, 81, 83, 53) ve >= 2,0 (17, 34, 51, 21). "Kaçırılan": manzara içi zs_rank yüzdeliği medyandan kötü; "iyi sıralanan": ilk %10. Havuzlu tahminlerde birim = AmiE (üç substrat satır olarak birleştirildi, IB baskın), GOase (en üst %1), PafA, IRED (SrIRED + PcIRED), BglB; her birim eşit ağırlık; konum-bootstrap (A3: 2000, A3b: 500 tekrar).

Plandan sapmalar ve notlar:
- GOase aktif bölge kalıntıları: UniProt "Active site" numaraları (536 vb.) AlphaFold alan yapısının numaralamasıyla uyuşmadı (yapı resseq = olgun protein numarası; tablo konumu = resseq + 23). Bu nedenle Cu bağlayıcı kalıntılar yapıdan motifle bulundu (olgun Cys228, Tyr272, Tyr495, His496, His581; motif eşleşmesi 6/6), tablo konumları 251, 295, 518, 519, 604. GOase tablosunda sekiz konumda (152, 218, 268, 313, 353, 429, 558, 592) WT harfi yapıdakinden farklı (ekranlanan zemin mutantları); yapı özellikleri yine de kullanıldı.
- AmiE yapısı: AlphaFold P11436 (UniProt numaralaması). AmiE terminal tanımı kilitli analizdekiyle aynı (1-15 ve 323-341); diğer enzimlerde terminal15 = ölçülen aralığın ilk/son 15 konumu.
- MSA yalnız PafA, SrIRED, BglB için var (Plan_v9/msa); BglB'de 5 varyantın WT harfi uyuşmadığı için MSA özellikleri tanımsız. AmiE ve GOase için yeni MSA indirilmedi; PcIRED'de MSA ve yapı yok.
- Yapı özellikleri (uzaklık, gömülülük) yalnız AmiE ve GOase'de; gömülülük = 10 A içindeki C-beta sayısı (RSA yerine vekil).
- Seyrek tasarım: PafA'da konum başına 1,9, SrIRED 4,2, PcIRED 2,6, BglB 2,8 varyant var (AmiE 18,4; GOase 19,0). Konum-içi sıralama kcat panellerinde ölçülemez.
- Plan dışı eklenenler: A1b (tolere edilenler içinde ayırma), A3b (zs-katmanlı), A4e (gürültü üst sınırı), A10 (saptanabilirlik özeti), A11 (konum sınırı).
- Bağımsız birim sayısı beş civarıdır; her enzimde tek küme; konumlar kümelenmiştir. Bootstrap aralıkları yalnız birim içi konum değişkenliğini yansıtır, enzimler arası değişkenliği yansıtmaz. Yaklaşık 35 özellik x 3 karşıtlık bakıldığı için bireysel aralıklar çoklu karşılaştırma için düzeltilmemiştir.

## 2. Gözlemler (hangi iyileştirici nasıl sıralanıyor)

A1 (zs_rank; `A1_sira_dagilimi.csv`):

| Manzara, eşik | k | ilk %10'da | medyan altı | AUROC |
|---|---|---|---|---|
| AmiE ACT zeta>0,15 | 88 | %55,7 | %3,4 | 0,861 |
| AmiE ACT zeta>0,30 | 15 | %40,0 | %0 | 0,827 |
| AmiE PR zeta>0,15 | 120 | %39,2 | %3,3 | 0,828 |
| AmiE PR zeta>0,30 | 47 | %29,8 | %6,4 | 0,792 |
| AmiE IB zeta>0,15 | 483 | %19,9 | %20,9 | 0,705 |
| AmiE IB zeta>0,30 | 142 | %12,0 | %28,9 | 0,642 |
| GOase en üst %1 | 67 | %29,9 | %3,0 | 0,808 |
| GOase oran>=1,5 | 4 | %75 | %0 | 0,866 |
| PafA >=1,5 / >=2,0 | 96 / 17 | %14,6 / %11,8 | %32,3 / %41,2 | 0,633 / 0,601 |
| SrIRED >=1,5 / >=2,0 | 81 / 34 | %22,2 / %20,6 | %34,6 / %41,2 | 0,647 / 0,601 |
| PcIRED >=1,5 / >=2,0 | 83 / 51 | %18,1 / %21,6 | %49,4 / %49,0 | 0,556 / 0,570 |
| BglB >=1,5 / >=2,0 | 53 / 21 | %13,2 / %9,5 | %22,6 / %33,3 | 0,682 / 0,630 |

GOase'in dört güçlü iyileştiricisinin sıraları 174, 378, 452, 2584 (n = 6685): yani %2,6, %5,7, %6,8 ve %38,7 dilimlerinde; ilk 26'da yok ama üçü ilk %7'de. Rastgele ilk-%10 payı %10'dur; kcat panellerinde zs_rank bunu 0,95-2,2 kat aşıyor (AmiE ACT 5,6 kat).

Tek modeller (zeta>0,15 / oran>=1,5): AUROC SaProt / ESM-2 / ESM-1v / zs_rank, ACT 0,820 / 0,837 / 0,806 / 0,861; IB 0,729 / 0,696 / 0,624 / 0,705; PafA 0,631 / 0,609 / 0,644 / 0,633; SrIRED 0,629 / 0,625 / 0,666 / 0,647; BglB 0,702 / 0,677 / 0,647 / 0,682. Hiçbir modelin tutarlı üstünlüğü yok; birleşik skor ACT, PR ve GOase'de tek modellerin hepsini geçiyor.

A1b (plan dışı; `A1b_iyilestirici_vs_tolere.csv`): "tolere" etiketle tanımlı (zeta > -0,3 ya da oran >= 0,7; iyileştirici olmayanlar). zs_rank AUROC, tüm varyantlara karşı ve tolere olanlara karşı:

| Manzara | tolere payı | AUROC tüm | AUROC tolere içinde |
|---|---|---|---|
| AmiE ACT | %20 | 0,861 | 0,704 |
| AmiE PR | %22 | 0,828 | 0,630 |
| AmiE IB | %56 | 0,705 | 0,548 |
| GOase (en üst %1) | %32 | 0,808 | 0,655 |
| PafA | %47 | 0,633 | 0,498 |
| SrIRED | %39 | 0,647 | 0,552 |
| PcIRED | %24 | 0,556 | 0,480 |
| BglB | %36 | 0,682 | 0,504 |

Gözlem: zs_rank'ın kcat panellerindeki ayırma gücünün neredeyse tamamı "zararlı mı değil mi" ayrımından geliyor.

A5 (konum yapısı; `A5_konum_yapisi.csv`, `A5b_konum_tolerans_onluklari.csv`): zs_rank varyansının konumlar arası payı (eta kare) 0,52-0,83; yalnız konum-ortalama zs kullanıldığında AUROC hemen aynı (ACT 0,814 / 0,861; IB 0,710 / 0,705; GOase 0,817 / 0,808; PafA 0,606 / 0,633; BglB 0,682 / 0,682), konum-içi sapma tek başına 0,55-0,69. Konum toleransı (konumdaki tüm ikamelerin ortalama LLR'si) en yüksek üç onlukta iyileştirici payı: ACT %77, PR %77, GOase %81, IB %49, BglB %45, PcIRED %40, PafA %40, SrIRED %37 (rastgele %30). En düşük beş onlukta: ACT %9, PR %7,5, GOase %13, IB %20, BglB %19, PafA %33, SrIRED %36, PcIRED %47. İyileştiriciler az sayıda konumda yoğun: ACT 88 iyileştirici 43 konumda (ilk beş konum %41); GOase 67 iyileştirici 28 konumda (ilk beş konum %52); kcat panellerinde konum başına 1,05-1,23.

## 3. Doğallıkla ve diğer kapılarla saptanabilirlik (A2, A10)

`A2_dogallik_tavani.csv`, `A10_saptanabilirlik_ozeti.csv`. Kapı = ortalama LLR > 0 (plan içi); -2 ve -4 eşikleri plan dışı duyarlılıktır.

| Manzara | k | iyileştirici payı kapıda | kapı tabanı | kesinlik (kapıda iyileştirici oranı) | taban iyileştirici oranı | LLR>-2 kapısında iyileştirici payı (taban) |
|---|---|---|---|---|---|---|
| ACT zeta>0,15 | 88 | %36,4 | %3,2 | %16,0 | %1,4 | %68 (%19) |
| PR zeta>0,15 | 120 | %23,3 | %3,2 | %14,0 | %1,9 | %56 (%19) |
| IB zeta>0,15 | 483 | %4,3 | %3,2 | %10,5 | %7,8 | %32 (%19) |
| GOase en üst %1 | 67 | %25,4 | %7,4 | %3,4 | %1,0 | %70 (%27) |
| PafA >=1,5 | 96 | %12,5 | %5,7 | %20,7 | %9,4 | %37 (%25) |
| SrIRED >=1,5 | 81 | %14,8 | %7,5 | %13,2 | %6,7 | %46 (%29) |
| PcIRED >=1,5 | 83 | %27,7 | %18,1 | %16,9 | %11,1 | %61 (%56) |
| BglB >=1,5 | 53 | %24,5 | %16,0 | %14,6 | %9,5 | %60 (%37) |

En az bir modelde LLR > 0: ACT %73 (taban %21), PR %54, IB %37 (%21), GOase %42 (%18), PafA %17 (%14), SrIRED %30 (%16), PcIRED %34 (%33), BglB %42 (%29). MSA'da LOR > 0 (ikame edilen aa, WT'den homologlarda daha sık): PafA %16 (taban %10), SrIRED %11 (%5), BglB %40 (%19).

Okuma: doğallık kapısı kcat panellerinde tabanın 1,5-2,2 katı zenginleşme veriyor ve iyileştiricilerin dörtte üçünden fazlasını dışarıda bırakıyor. Etiketsiz bilgiyle, tek başına doğallıktan saptanabilen iyileştirici payı kcat panellerinde yaklaşık %12-28, AmiE ACT/PR'de %23-36, IB'de %4; kapıyı -2'ye gevşetince %32-70'e çıkıyor ama taban da aynı oranda büyüyor.

## 4. Kaçırılanlar ile iyi sıralananlar: ne farklı

### 4.1 PLM bileşenleri (A3c; `A3c_grup_ozetleri.csv`)

Üç LLR ortalamasının medyanı (tüm varyant / tüm iyileştirici / kaçırılan / iyi sıralanan):

| Manzara | tüm varyant | tüm iyileştirici | kaçırılan (n) | iyi sıralanan (n) |
|---|---|---|---|---|
| AmiE IB | -4,50 | -3,04 | -5,26 (101) | -0,64 (96) |
| GOase (en üst %1) | -4,10 | -0,94 | -5,23 (2) | +0,59 (20) |
| PafA | -4,34 | -3,53 | -5,26 (31) | +0,79 (14) |
| SrIRED | -3,68 | -2,29 | -5,48 (28) | +0,62 (18) |
| PcIRED | -1,58 | -1,54 | -2,89 (41) | +1,10 (15) |
| BglB | -3,27 | -1,35 | -4,80 (12) | +1,74 (7) |

AmiE ACT ve PR'de kaçırılan sayısı 3 ve 4'tür (medyanlar -6,98 ve -5,91); yorumlanmaz. Kaçırılanlar tüm varyant medyanından yalnız 1-2 LLR birimi aşağıda: PLM'e göre "sıradan bir zararlı görünümlü varyant". Modeller arası uyuşmazlık (sıra yüzdeliklerinin standart sapması) kaçırılanlarda daha yüksek (havuzlu AUC 0,74 [0,65; 0,81]), ama bu kısmen aritmetik bir sonuçtur (toplam sıra kötüyse ve bir model iyiyse sapma yüksek olur).

### 4.2 Olağandışı (OOD) ikame mi? MSA (PafA, SrIRED, BglB)

Kaçırılanlarda ikame edilen aa'nın MSA sıklığı < %1 olan pay: PafA %48, SrIRED %43, BglB %50; tüm varyantlarda %36, %34, %33; iyi sıralananlarda %0, %6, %0. LOR > 0 payı kaçırılanlarda %0, %4, %0; tabanda %10, %5, %19; iyi sıralananlarda %71, %28, %100. Kaçırılanların MSA sütunlarında WT harfi daha sık korunmuş (WT sıklığı AUC 0,84 [0,74; 0,92]). Yani kaçırılan iyileştiricilerin yaklaşık yarısı homologlarda nadiren ya da hiç görülmeyen ikameler ve korunmuş konumlarda; fakat tabanda da üçte biri öyle, dolayısıyla bu tek başına ayırt edici değil (4.4).

### 4.3 İkame türü, uçlar, uzaklık

- İkame türü (A6, `A6_ikame_zenginlesmesi.csv`): beş birimin ortalaması log2 zenginleşme: hedef Asp +0,95 (4/5 birimde pozitif), Met +0,94 (5/5), Lys +0,76, Glu +0,73 (5/5); yüklü aa'ya ikame +0,69 (4/5; tolere içinde +0,66, 5/5); WT'si Pro -1,04, WT'si Phe -1,38, hedef Gly -0,26. Bir-birim-dışarıda öncül AUROC yalnız 0,43-0,47 (PafA'da 0,31-0,42): ikame tercihi enzimler arasında aktarılmıyor (A6b).
- Uçlar: iyileştirici payı ilk/son 15 konumda AmiE ACT %60 / PR %40 / IB %35 (varyant payı %10), GOase %31 (%4), kcat panellerinde taban düzeyinde (%2-14). Kaçırılan IB iyileştiricilerinde uç payı %9, iyi sıralananlarda %67.
- Aktif bölgeye uzaklık (A8, `A8_aktif_bolge_uzakligi.csv`): ACT iyileştiricilerinin %77'si 15 A'dan uzakta (tüm varyantların %48'i), PR %76; IB %55; GOase %37 (taban %57). Uzaklık ile zs sıra yüzdeliği arasında Spearman (iyileştiriciler içinde): ACT +0,04 (p 0,68), PR +0,06 (0,50), IB -0,22 (<0,001), GOase en üst %1 +0,35 (0,004). IB'de aktif bölgeye 0-8 A içindeki iyileştiricilerin %36'sı kaçırılıyor (>25 A'da %11); GOase'de 25 A'dan uzak olan 16 iyileştiricinin %12,5'i kaçırılıyor, diğer uzaklıklarda sıfır. Gömülülük (C-beta sayısı) ile kötü sıra arasında ACT +0,25, IB +0,33 (gömülü iyileştiriciler daha kötü sıralanıyor), PR +0,06, GOase -0,17.
- pLDDT: kaçırılanlarda daha yüksek (AUC 0,68 [0,60; 0,75]), yani düzenli bölgeler; ama AmiE ve GOase'de pLDDT'nin medyanı 98'in üstünde, dinamik aralık dar.

### 4.4 Aynı sıra diliminde iyileştirici ve diğerleri (plan dışı A3b; `A3b_zs_katmanli.csv`)

4.1-4.3'teki karşılaştırmalar zs ile iç içe olduğundan, iyileştirici ile iyileştirici olmayanı aynı zs onluğu içinde karşılaştıran katmanlı AUC verildi (0,5 = ek bilgi yok; beş birim ortalaması, konum-bootstrap %95 GA):

- Aralığı 0,5'i dışarıda bırakanlar: konum-minimum LLR 0,578 [0,540; 0,612]; MSA LOR 0,567 [0,519; 0,619] (3 birim); terminal 0,557 [0,526; 0,584]; konum-ortalama LLR 0,553 [0,521; 0,585]; SaProt LLR 0,539 [0,508; 0,569]; pLDDT 0,431 [0,391; 0,475]; modeller arası uyuşmazlık 0,434 [0,405; 0,463]; konum içi göreli LLR 0,456 [0,425; 0,490]; SaProt sıra yüzdeliği 0,461 [0,431; 0,492].
- Aralığı 0,5'i içeren (ek bilgi yok): ikame türü özellikleri, hidrofobiklik/hacim/yük değişimi, Pro/Gly, uzaklık-uç özellikleri, aktif bölge uzaklığı (0,463 [0,404; 0,542], 2 birim), gömülülük (0,491), MSA entropisi, MSA hedef sıklığı, ESM-2/ESM-1v, yerel bağlam hidrofobikliği.
- Anlamı: aynı zs diliminde iyileştiriciler (i) konumu her ikameye karşı tolerant olan, (ii) modelleri birbirine daha uyumlu, (iii) daha az düzenli (düşük pLDDT) ve uçlara yakın, (iv) göreli olarak konumdaki diğer ikamelerden daha "zararlı görünen" varyantlar. Etki büyüklükleri küçük (0,43-0,58). 37 özellik arasından yaklaşık 9'unun aralığı 0,5'i dışarıda bırakıyor; beş yüzde düzeyinde şansla 2 civarı beklenir; bu yüzden hepsi hipotezdir.

## 5. Gürültü ve etiket güvenilirliği (A4)

`A4a_AmiE_tekrar_uyumu.csv`, `A4b_AmiE_gurultu_okuma_kovasi.csv`, `A4e_AmiE_gurultu_ust_siniri.csv`, `A4c_IRED_sigma.csv`.

- Tekrar uyumu (iki tekrar da eşiğin üstünde): zeta>0,15 için ACT %86, PR %87, IB %88; zeta>0,30 için %80, %91, %93. Kaçırılan grupta IB %90 (iyi sıralananlarda %81), yani kaçırılanlar gürültülü değil; IB'de kaçırılan iyileştiricilerin ortalama zeta'sı daha yüksek (0,322; iyi sıralananlarda 0,246), medyan seçilim-öncesi okuma sayısı daha düşük (48; 88,5). ACT ve PR'de kaçırılan sayısı 3 ve 4 olduğundan karşılaştırma yapılamaz.
- İki tekrar farkından hesaplanan ortalama zeta gürültüsü okuma >= 20 için yaklaşık 0,02-0,05, 5-20 okumada 0,08-0,09. Tekrar uyumu ortak kodon etkisini göstermez; sentetik-kodon gürültüsü sd 0,07-0,11 verildiği için üst sınır hesabı bu aralıkla yapıldı (A4e): zeta > 0,15 için WT benzeri varyantlardan beklenen yanlış iyileştirici sayısı (hepsinin gerçek etkisi 0 varsayımıyla, üst sınır) ACT 21 / 62 / 111, PR 23 / 67 / 122, IB 56 / 167 / 302 (sd 0,07 / 0,09 / 0,11); gözlenen 88, 120, 483. Yani zeta 0,15-0,30 aralığındaki zayıf iyileştiricilerin payı gürültüyle açıklanabilir; zeta > 0,30 için üst sınır ACT 0,0 / 0,6 / 4,1 (gözlenen 15), PR 0,0 / 0,6 / 4,5 (47), IB 0,0 / 1,5 / 11 (142): güçlü iyileştiriciler gürültüyle açıklanamıyor.
- SrIRED/PcIRED: nominal iyileştirici 81 ve 83; y - 1,96 sigma > 0 olan yalnız 4 ve 7. sigma'dan hesaplanan "gerçek etki sıfır" beklentisi gözlenenden büyük (312 ve 238 > 81 ve 83); yani sigma bu amaç için kalibre değil ve gürültü payı sayısal olarak çıkarılamadı. Yalnız "bireysel olarak anlamlı olan iyileştirici sayısı çok az" gözlemi geçerli.
- Güvenilir alt kümede (tekrarlı) sıralar değişmiyor (ACT tekrarlı >0,15: ilk %10 %55, medyan altı %2,6; IB: %18 / %21,5; A4d).

## 6. Etiketsiz özelliklerle kuramsal tavan (A7; `A7_*.csv`)

Bir birimi dışarıda bırakan lojistik regresyon (L2, C = 0,05; birim ve sınıf eşit ağırlıklı; özellikler manzara içi yüzdelik). Birim ortalamaları (AmiE ve IRED kendi içinde ortalandı; 5 birim):

| Model | AUROC | zs-katmanlı AUC | ilk %10 geri çağırma | tolere içinde AUROC |
|---|---|---|---|---|
| zs_rank | 0,705 | 0,530 | 0,228 | 0,589 |
| SaProt tek | 0,703 | 0,535 | 0,231 | 0,595 |
| S1: üç model yüzdeliği | 0,705 | 0,534 | 0,235 | 0,594 |
| S2: + konum toleransı | 0,715 | 0,585 | 0,280 | 0,615 |
| S3: + ikame özellikleri | 0,699 | 0,550 | 0,244 | 0,587 |
| S4: + genel konum (pLDDT, terminal, bağlam) | 0,704 | 0,569 | 0,286 | 0,605 |
| S5: + hedef aa | 0,698 | 0,573 | 0,287 | 0,603 |
| Ağaç modeli (S4 girdisi) | 0,700 | 0,560 | 0,272 | 0,601 |

zs_rank ile fark, konum-bootstrap (1000 tekrar, tahminler sabit; `A7d_zs_ile_fark_bootstrap.csv`): S2 için AUROC +0,010 [0,000; 0,019], zs-katmanlı AUC +0,055 [0,016; 0,090], ilk-%10 geri çağırma +0,052 [0,005; 0,076], tolere içinde AUROC +0,026 [0,006; 0,046]. S4 ve ağaç modeli için aralıkların hepsi sıfırı içeriyor. Birim bazında S2 AUROC: AmiE 0,800 (zs 0,798), BglB 0,714 (0,682), GOase 0,827 (0,808), PafA 0,641 (0,633), IRED 0,593 (0,602); yani dört birimde küçük artış (AmiE'de yalnız +0,002), bir birimde küçük düşüş. Bu, üç ayrı model ve dört ölçüt denendikten sonra seçilmiş en iyi sonuç olduğundan iyimserdir ve doğrulama sayılmaz.

MSA'lı üç birim (`A7c_MSA_yapi_altkumeleri.csv`): üç model + MSA öbeği, yalnız üç modele göre zs-katmanlı AUC 0,527 / 0,502, ilk %10 geri çağırma 0,164 / 0,177: net kazanç yok. Yapılı iki birim (AmiE, GOase): yapı özellikleri (gömülülük, aktif bölge uzaklığı) S3'e eklenince geri çağırma 0,348'den 0,313'e düştü; tek başına yapı AUROC 0,594. Konum-sınırlı ilk-26 seçimi (A11, plan dışı; `A11_konum_sinirli_ilk26.csv`) tutarlı bir kazanç vermedi: AmiE'de isabet düşüyor ya da aynı kalıyor (ACT zeta>0,15: sınırsız 10, sınır 2: 10, sınır 1: 6; farklı isabet konumu 7, 8, 6; PR 6, 6, 4; IB 4, 4, 4), kcat panellerinde 1-2 isabet artıyor (BglB 4 → 6, PafA 6 → 7, GOase en üst %1 0 → 1; SrIRED ve PcIRED aynı). Sayılar çok küçük olduğundan yön tutarsız.

## 7. En güçlü iyileştiriciler tek tek (A9; `A9_en_guclu_iyilestiriciler.csv`)

AmiE ACT'nin en yüksek 15 zeta'sında sıra yüzdeliği medyanı 0,13 (ilk %10'da %40); S9 (dört ikame), H3, Y339, R336 gibi uç konumlar tekrar ediyor. GOase'de en yüksek 20 oranın medyan sıra yüzdeliği 0,09 (ilk %10'da %50); PafA 0,39, SrIRED 0,42, PcIRED 0,52, BglB 0,36 (ilk %10'da %10-15). Yani en güçlü iyileştiriciler için de kcat panellerinde zs_rank şansın az üstünde.

## 8. "Neden" yanıtı: gözlem ile çıkarımın ayrımı

Gözlem 1. zs_rank konum tolerans bilgisinin büyük bölümünü taşıyor (eta kare 0,52-0,83; yalnız konum ortalamasıyla AUROC neredeyse aynı) ve iyileştiriciler tolerant konumlarda ve uçlarda yoğunlaşıyor (AmiE, GOase). Çıkarım: AmiE/GOase'de gözlenen "başarı", PLM'nin zararlı ve tolere ayrımı ile iyileştiricilerin tolerant bölgelerde bulunmasının birleşiminden doğuyor; ayrı bir "iyileştirici duyarlılığı" kanıtı değil (tolere içinde AUROC 0,55-0,70, kcat panellerinde 0,48-0,55).

Gözlem 2. Kaçırılan iyileştiriciler PLM'ye göre sıradan zararlı varyantlar gibi (medyan LLR -2,9 ile -5,5); homologlarda nadir ikameler ve korunmuş konumlar. Aynı sıra diliminde iyileştirici olmayanlardan güçlü bir etiketsiz işaretle ayrılamıyorlar. Çıkarım (hipotez): bu iyileştiricilerde kazanç mekanizması (katalitik dinamik, substrat bağlanması, ortak kodon/ifade etkisi) PLM'lerin eğitim dağılımının dışında; doğallıkla bu kazancı saptayan tek bir sinyal yok. Alternatif açıklama: etiket gürültüsü (SrIRED/PcIRED'de 81 ve 83 nominal iyileştiriciden yalnız 4 ve 7'si bireysel olarak anlamlı; AmiE zayıf iyileştiriciler).

Gözlem 3. Ekibin ölçümüyle uyumlu: kcat panellerinde zs_rank iyileştirici AUROC 0,56-0,68; "tolere edilenler içinde" şansa yakın. Çıkarım: bu tür verilerde PLM sıralaması bir "yaşayabilirlik süzgeci" olarak kullanılabilir (AmiE ACT/PR ve GOase'de iyileştiricilerin %97'si, IB'de %79'u zs ilk yarısında; kcat panellerinde PafA %68, SrIRED %65, PcIRED %51, BglB %77), ama süzgeç içindeki sıralama için ek bilgi gerekir.

Gözlem 4. MCR-C benzeşimi: AmiE/GOase'de "uzak iyileştirici kaçırılır" kalıbı yok; kaçırma uzaklıkla değil, varyantın PLM açısından "doğal olmayan" olmasıyla ilişkili. Malonil-CoA redüktazdaki K1106W benzeri kaçırmaların (sıra yüzdeliği yaklaşık %75) aynı mekanizmayla (sıradan zararlı görünümlü ikame) açıklanıp açıklanamayacağı bu veriyle test edilemez; etiket kullanılmadı.

## 9. Daha iyi bir yöntem için hipotezler

Her hipotezde kanıt, yeni enzimde sınama yolu ve çürütme ölçütü verilmiştir. Hiçbiri sınanmış değildir; hepsi beş keşif birimine dayanır.

H1. Konum düzeyi tolerans, değişken düzeyi LLR'ye bağımsız ikinci eksen olarak eklenmeli (konum-minimum ve konum-ortalama LLR, modeller arası uyuşmazlık).
- Kanıt: A5 (üst üç tolerans onluğunda AmiE/GOase iyileştiricilerinin %77-81'i), A3b (konum-minimum 0,578 [0,540; 0,612]), A7d (S2: ilk-%10 geri çağırma +0,052 [0,005; 0,076]; zs-katmanlı +0,055 [0,016; 0,090]).
- Yeni enzimde sınama: S2 ağırlıkları beş keşif biriminden dondurulur, yeniden uydurulmaz; aynı yeni manzarada zs_rank ile paired konum-bootstrap karşılaştırması; ölçüt ilk-%10 geri çağırma ve tolere içinde AUROC. Koşul: her konumda tüm 19 ikame skorlanmış (etiketsiz, ucuz) ve en az 20 iyileştirici, en az iki bağımsız enzim.
- Çürütme: iki yeni enzimin çoğunda fark aralığı sıfırı içeriyor ya da geri çağırma farkı +0,02'nin altında.

H2. İki aşamalı yaklaşım: PLM süzgeci ("yaşayabilir mi") ve ayrı bir ikinci aşama sıralayıcı ("tolere edilenler içinde hangisi iyileşir"). Mevcut tek sayı birinci aşamayı ölçüyor; ikinci aşama için hiçbir etiketsiz özellik kcat panellerinde tolere içinde şansın belirgin üstüne çıkmıyor (A1b: 0,48-0,55; S2 sonrası 0,615 birim ortalaması).
- Kanıt: A1b, A7 (tolere içinde AUROC), A2 (kapı tabanları).
- Yeni enzimde sınama: ikinci aşama adayları (örneğin ThermoMPNN ddG, MSA LOR, yapı tabanlı özellikler) tolere-içi AUROC ile ayrı ayrı ölçülür; bu rapordaki özelliklerle aynı biçimde etiketsiz olduğu için dondurma mümkün. Yeterli bulgu için en az üç bağımsız enzimde alt sınır > 0,5.
- Çürütme: aday ikinci aşama sinyalleri yeni enzimlerde tolere içinde AUROC <= 0,55.

H3. Modeller arası uyuşmazlığa ceza (rank-toplamı eksi lambda x sapma) ya da min-sıra türü uyuşmaya duyarlı birleştirici.
- Kanıt: A3b: iyileştiriciler aynı zs diliminde daha uyumlu (0,434 [0,405; 0,463]; beş birimin beşinde 0,5'in altında: 0,468, 0,420, 0,392, 0,478, 0,415).
- Yeni enzimde sınama: rank-toplamı, min-sıra, rank-toplamı eksi lambda x sapma karşılaştırılır; lambda keşif birimlerinde tek kez seçilir, sonra dondurulur. Ekibin v8 S1 raporundaki birleştirici denemeleriyle (zmean, rankprod, medrank, minrank) örtüşmesi önce kontrol edilmeli (bu çalışmada okunmadı).
- Çürütme: yeni enzimlerde iyileştirici AUROC farkı sıfırı içeriyor.

H4. Değerlendirme etiketi gürültüye duyarlı tanımlanmalı. AmiE'de zeta 0,15-0,30 aralığındaki iyileştiricilerin payı sentetik-kodon gürültüsüyle açıklanabilir (üst sınır ACT %24-100, IB %12-62), güçlü (zeta > 0,30) etiketlerde ise açıklanamıyor. kcat panellerinde bireysel olarak anlamlı iyileştirici sayısı çok küçük (4/81, 7/83).
- Yeni enzimde sınama: iyileştirici tanımı veri görülmeden sabitlenir (en az 2-3 sd üstü ya da alt %95 sınırı > 1), tekrar uyumu raporlanır; ilk-26 isabeti yalnız güçlü tanım için ana ölçüt sayılır, zayıf tanım duyarlılık olarak verilir.
- Çürütme: yok (tasarım önerisi); ancak güçlü tanım altında k < 10 çıkarsa bu panel bilgisiz sayılır.

H5. Uç ve düşük pLDDT bölgeleri ayrı bir sınıf olarak ele alınmalı. AmiE ACT iyileştiricilerinin %60'ı uç bölgede (taban %10), GOase %31 (taban %4); aynı zs diliminde uç özelliği 0,557 [0,526; 0,584], pLDDT 0,431 [0,391; 0,475]. AmiE'de uç bölgeler dışlandığında zs_rank hâlâ zenginleşiyor (kilitli sonuç: ACT'de uç dışı AUROC 0,845), yani uç etkisi tek açıklama değil. Uçlardaki iyileştirmelerin mekanizması (ifade, çözünürlük) katalitik iyileştirmeden farklı olabilir.
- Yeni enzimde sınama: sonuçlar uç/uç-dışı ayrı raporlanır; uçta iyileştirici zenginleşmesi ikinci bir bağımsız enzimde tekrarlanıyor mu.
- Çürütme: yeni enzimlerde uç iyileştirici payı tabana (kabaca %2-10) eşit.

H6. Hedef amino asit ya da ikame türü için genel bir öncül eklenmemeli. Pozitif işaretler (hedef Asp, Glu, Lys, Met, yüklü aa; WT'si Pro/Phe seyrek) beş birimin dördünde aynı yönde, ama bir-birim-dışarıda öncül AUROC 0,43-0,47 (PafA 0,31-0,42); yani aktarılamıyor.
- Sınama: yeni enzimde kuralın keşifte donmuş öncülünün AUROC'u; beklenti şans düzeyi.
- Çürütme: yeni enzimlerde AUROC > 0,55 olursa H6 çürür.

H7. Aktif bölgeye uzaklık ve konum başına seçim sınırı eklenmemeli: uzaklık-sıra ilişkisi işaret değiştiriyor (+0,04, +0,06, -0,22, +0,35); konum sınırı ilk-26 isabetini tutarlı artırmadı (A11: AmiE'de düşüş ya da aynı, kcat panellerinde 1-2 isabet artış). Bunlar "olumsuz bulgu" olarak kayda geçti; yeni enzimlerde yapı varsa uzaklık-sıra Spearman işaretinin tekrarlanıp tekrarlanmadığı ucuz bir kontroldür.

H8. MSA tabanlı LOR küçük ve tutarlı bir ek sinyal olabilir: aynı zs diliminde 0,567 [0,519; 0,619], üç birimde de 0,5'in üstü (0,546, 0,562, 0,592), fakat ekibin önceki B bileşeni korelasyonu sistematik artırmadı ve LOLO'da MSA öbeği net kazanç vermedi (A7c). Öneri: H1 ile birlikte tek öbekte, dondurularak sınansın; tek başına bir yöntem iddiası taşımaz.

H9 (tasarım koşulu). Yöntem ne olursa olsun, yeni enzimde en az 4 varyant/konum olmayan seyrek tasarımlarda konum düzeyi sinyal tahmin edilemez; bu nedenle H1'in sınanacağı panellerde konum başına varyant sayısı gerekliliği önceden yazılmalı.

## 10. Sınırlar

Beş civarı bağımsız birim, her enzimde tek küme; AmiE üç substrat tek enzim; AmiE IB baskın olduğu için havuzlu AmiE sütunu IB'ye ağırlıklı; GOase'de "güçlü" iyileştirici yalnız 4 (en üst %1 oranla çalışıldı); kaçırılan grubun AmiE ACT/PR ve GOase'de çok küçük (3, 4, 2) olması nedeniyle bu manzaralarda kaçırılan-iyi karşılaştırması bilgisiz; yapı özellikleri iki, MSA özellikleri üç enzimde; konum bootstrap'i yalnız birim içi değişkenliği yansıtır. Tüm "tolere" tanımları etiketle yapılmıştır ve yalnız betimlemedir; hiçbir etiket bir yöntem ayarında kullanılmadı, A7'deki modeller yeni enzimde sınanmamış varsayımdır ve bir yöntem önerisi değildir. A7 sonuçları (S2) üç model x dört ölçüt arasından seçilmiş en iyi satırdır.

## 11. Dosyalar

Kod: `D:\ISEF2\mcrc_v10\why\p5\` (README.md, common.py, features.py, msa_cache.py, a1_a2.py, a1b.py, a3.py, a3c.py, a4.py, a4e.py, a5.py, a6.py, a7.py, a9.py, a10.py, a11.py, stats_util.py). Tablolar: `D:\ISEF2\Plan\Plan_v10\why\P5\` (master_features.csv.gz; A1, A1b, A2, A3 (manzara başına, havuzlu, zs-katmanlı, grup özetleri), A4a/b/b2/c/d/e, A5, A5b, A6, A6b, A7 (manzara, birim, özet, c, d), A8, A9, A10, A11).
