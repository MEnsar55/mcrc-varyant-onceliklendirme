# P7 RAPOR: ek dil modelleri, zs_rank'a eklenince ya da onun yerine konunca ne oluyor

Durum: keşifsel ve betimsel. Hiçbir şey doğrulanmadı; bu belge hipotez üretir. Plan: `P7_PLAN.md` (hesaplamadan önce yazıldı, değiştirilmedi). Planda olmayan analizler "plan dışı" etiketiyle ayrıdır. Tablolar `D:\ISEF2\Plan\Plan_v10\why\P7\`, kod `D:\ISEF2\mcrc_v10\why\p7\`. MCR-C etiketlerine ve malonil-CoA redüktaz verisine dokunulmadı.

## 1. Ne yapıldı, ne yapılamadı

Yerelde hesaplanan iki model (beş enzim: AmiE, GOase, PafA, SrIRED, BglB; yedi etiket kümesi): ESM-2 150M (maskeli marjinal LLR, tüm 19 ikame) ve ProSST-2048 (yapı simgeleri AlphaFold yapısından; birincil sürüm maskeli marjinal, ikincil sürüm resmi kodun maskesiz WT-marjinali). Ek olarak ProteinGym v1.3 sıfır-atış arşivinin AMIE_PSEAE_Wrenbeck_2017 üyesindeki 95 hazır model sütunu (ESM-C 300M ve 600M, ESM2 8M-15B, ESM-1v beşli topluluk, VespaG, ESM3, PoET, VenusREM, ProSST ve diğerleri) AmiE'nin üç substratına uygulandı. Skorlar etikete bağlı olmadığından aynı skorlar ACT, PR ve IB için geçerlidir.

Yerelde ÇALIŞTIRILMAYANLAR ve nedeni (görev kuralı: toplam yeni indirme 1 GB altında):

| Aday | Hugging Face dosya boyutu | Durum |
|---|---|---|
| ESM-C 600M (esmc-600m-2024-12, biohub/ESMC-600M) | 2.300 MB (tek dosya) | Yerelde yok; yalnız AmiE için hazır sütun |
| ESM-C 300M | 1.332 MB | Yerelde yok; yalnız AmiE için hazır sütun |
| ESM2-3B | yaklaşık 11.400 MB (fp32 .bin, ağırlıklar iki parça) | Yerelde yok; yalnız AmiE için hazır sütun |
| VespaG | ESM2-3B gömmesi gerekir | Yerelde yok; yalnız AmiE için hazır sütun |

Görevin "600 MB altı" varsayımı ESM-C için tutmuyor: iki ESM-C dosyası da tek parça ve 1 GB'ın üstünde. Bu yüzden ESM-C yalnız tek enzimde (AmiE) ve başkasının hesapladığı skorlarla görüldü; PafA, SrIRED, BglB, GOase için ESM-C ve ESM2-3B sonucu YOKTUR.

İndirme toplamı: ProSST ağırlığı 468,6 MB, ProSST deposu (shallow clone, paket dosyası) 81,8 MB, ProteinGym AMIE üyesi 4,8 MB (sıkıştırılmış, Range istekleriyle): yaklaşık 555 MB. Hiçbir AlphaFold dosyası yeniden indirilmedi (mevcut dosyalar kullanıldı). Model önbelleği (ProSST ağırlığı + depo) yaklaşık 0,73 GB, 1 GB'ı aşmadığı için SİLİNMEDİ (`D:\ISEF2\_scratch\p7\`; sonraki çalışma kullanabilir; silmek tek komut). ESM-2 150M ağırlığı zaten yerel önbellekteydi (indirme yok).

Lisanslar: ESM-2: MIT. ProSST: depo CC BY-NC-ND 4.0 (ticari değil, türev yok; ağırlık sayfasında lisans alanı "More Information Needed"); araştırma çıkarımı yapıldı, ağırlık değiştirilmedi. ESM-C: model kartında "mit" ve "other" etiketleri, lisans bağlantısı üçüncü taraf bildirim dosyasına gidiyor; tam metin okunmadı, koşullar BELİRSİZ olarak kaydedildi (ticari kullanım ve yeniden dağıtım için ayrıca okunmalı). ProteinGym skorları: arşiv kamuya açık, lisans ayrıca denetlenmedi.

## 2. Önce doğrulama: yerel puanlar hazır skorlarla uyuşuyor mu (B0)

AmiE'de 6.227 ortak varyant, Spearman: yerel ESM-2 150M ile ProteinGym ESM2_150M 0,999998; GPU fp16 ile CPU fp32 aynı model 0,999998 (sayısal fark yok); ekibin tablodaki ESM-2 650M ile ProteinGym ESM2_650M 0,99999; tablodaki ESM-1v ile ProteinGym ESM1v_single 0,99999; tablodaki SaProt ile ProteinGym SaProt_650M_AF2 0,990. Yani zs_rank bileşenleri ProteinGym'in aynı model skorlarıdır ve karşılaştırmalar aynı tanımla yapılıyor. ProSST: yerel WT-marjinal ile ProteinGym ProSST-2048 0,955; yerel maskeli ile 0,863; yerel maskeli ile yerel WT-marjinal 0,900 (fark yapı kaynağından: ProteinGym kendi AlphaFold2 yapısını kullanıyor, biz AlphaFold DB yapısını; v7.4'te de aynı fark görülmüştü). Maskeli ProSST bu nedenle ProteinGym'in ProSST'i değildir.

Not: BglB için yapı olarak 2JIE zinciri A'nın 445 kalıntılık dizisi kullanıldı, 5 varyantın WT harfi uyuşmadığı için dışlandı (551 varyant); GOase için GOh1052 yapı kurgusunun 24-662 bölgesi, simgeler AlphaFold P0CS93 yapısından (ofset +18); diğer enzimlerde tam eşleşme.

## 3. Tek model başarımı (B1; AUROC_imp, iyileştirici tanımları planda)

| AUROC_imp | AmiE ACT | AmiE PR | AmiE IB | GOase | PafA | SrIRED | BglB | 5 birim ort. |
|---|---|---|---|---|---|---|---|---|
| zs_rank | 0,861 | 0,828 | 0,705 | 0,866 | 0,633 | 0,647 | 0,682 | 0,725 |
| SaProt | 0,820 | 0,783 | 0,729 | 0,817 | 0,631 | 0,629 | 0,701 | 0,711 |
| ESM-2 650M | 0,837 | 0,794 | 0,696 | 0,860 | 0,609 | 0,625 | 0,678 | 0,709 |
| ESM-1v | 0,806 | 0,789 | 0,624 | 0,856 | 0,644 | 0,666 | 0,646 | 0,710 |
| ESM-2 150M (yeni) | 0,778 | 0,730 | 0,703 | 0,809 | 0,589 | 0,593 | 0,662 | 0,678 |
| ProSST maskeli (yeni) | 0,717 | 0,697 | 0,680 | 0,712 | 0,573 | 0,579 | 0,589 | 0,630 |
| ProSST WT-marjinal (yeni) | 0,751 | 0,729 | 0,684 | 0,752 | 0,619 | 0,605 | 0,629 | 0,665 |

(Birim ortalaması: AmiE üç substratın ortalaması, her birim eşit ağırlık.) Spearman (zeta ya da oran ile), 5 birim ortalaması: zs_rank 0,515; ESM-1v 0,502; SaProt 0,482; ESM-2 650M 0,468; ESM-2 150M 0,375; ProSST WT-marjinal 0,380; ProSST maskeli 0,284. Precision@k tablosu `B1_tek_model.csv` içinde; GOase'de zs_rank üst 134'e (yüzde 2) hiç iyileştirici sokamıyor, tek modellerde en fazla 2 (4 iyileştirici). AmiE için üst-26 isabet oranı: zs_rank 0,385 / 0,231 / 0,154 (ACT, PR, IB; 10, 6, 4 isabet, kilitli sonuçla aynı); yeni modellerin hiçbiri bu değere ulaşmıyor (ESM-2 150M 0,154 / 0,038 / 0,077; ProSST maskeli 0 / 0 / 0).

İki gözlem: (1) Yeni iki model tek tek de bileşenlerden zayıf; ESM-2 150M, ESM-2 650M'den IB hariç her kümede düşük (ölçek etkisi, bölüm 6). (2) ProSST, çerçevemizin "maskeli marjinal" tanımında, resmi WT-marjinalden daha kötü (ort. AUROC 0,630'a karşı 0,665; Spearman 0,284'e karşı 0,380). Donmuş tanımı ProSST'e uygulamak onu haksız yere zayıflatmış olabilir; resmi tanımla bile zs_rank'ın altında.

## 4. Mevcut bileşenlerle ilişki (B2)

ESM-2 150M, ESM-2 650M ile çok benzer: Spearman 0,82 (AmiE), 0,80 (GOase), 0,86 (PafA), 0,84 (SrIRED), 0,92 (BglB); zs_rank ile 0,75-0,94. Konum ortalaması çıkarılınca (konum içi) ESM-2 650M ile 0,83-0,89. Yani yeni bir bilgi katmıyor, ESM-2 soyunun ağırlığını artırıyor. ProSST (maskeli) daha bağımsız: zs_rank ile 0,45-0,69 (konum içi 0,54-0,76), ESM-1v ile 0,36-0,63; ama tek başına zayıf. Tablo: `B2_korelasyon.csv`.

## 5. zs_rank'a ekleme ve değiştirme (B3, B4)

Sıra toplamı, zs_rank'a göre fark (AUROC_imp). Konum-kümeli bootstrap aralıkları `B3_birlesim_bootstrap.csv` içinde (B = 1.000):

| Birleşim | ACT | PR | IB | GOase | PafA | SrIRED | BglB | 5 birim ort. fark | Spearman ort. fark |
|---|---|---|---|---|---|---|---|---|---|
| E1a zs + ESM-2 150M | -0,004 | -0,010 | +0,010 | -0,009 | -0,008 | -0,008 | -0,004 | -0,006 | -0,024 |
| E1b zs + ProSST maskeli | -0,009 | -0,006 | +0,011 | -0,017 | -0,001 | -0,011 | -0,012 | -0,008 | -0,022 |
| E1c zs + ProSST WT-marjinal | 0,000 | +0,002 | +0,012 | -0,009 | +0,010 | -0,005 | -0,002 | 0,000 | +0,002 |
| E2 ESM-2 650M yerine 150M | -0,014 | -0,015 | +0,009 | -0,017 | -0,004 | -0,006 | -0,005 | -0,008 | -0,026 |
| E3 SaProt yerine ProSST | -0,013 | -0,009 | -0,008 | -0,023 | -0,006 | -0,012 | -0,032 | -0,017 | -0,038 |
| E4 zs + ProSST + ESM-2 150M | -0,011 | -0,015 | +0,016 | -0,022 | -0,009 | -0,016 | -0,013 | -0,013 | -0,039 |

Aralıklar (AUROC): E2 için ACT [-0,024, -0,005] ve PR [-0,025, -0,007] sıfırı dışlıyor (düşüş); E3 için BglB [-0,056, -0,006]; diğer hücrelerin çoğu sıfırı içeriyor. Spearman farkları daha net: E1a her enzimde negatif ve çoğu aralık sıfırı dışlıyor (ACT -0,047 [-0,057, -0,037]); E1c sıfır civarında (aralıklar sıfırı içeriyor). IB'de (en kırılgan küme) eklemeler +0,010 ile +0,016 AUROC veriyor ama aynı yön diğer altı kümede yok; bu, IB'nin tek enzim içinde üçüncü substrat olmasıyla birlikte tek başına bir bulgu sayılmaz. Precision@k farkları 1/26 (0,038) adımlarıyla sıçrıyor ve işaretleri tutarsız (`B3_birlesim.csv`).

Ağırlık (B4): skor = yüzdelik(zs_rank) + w x yüzdelik(yeni), w in {0; 0,25; 0,5; 1; 2; 4}; bir-enzim-dışarıda seçimi iki yeni model için de, beş dışarıda tutulan enzimin hepsinde w = 0 seçti (eğri her enzimde w arttıkça monoton düşüyor; ör. GOase'de ProSST için 0,866, 0,856, 0,841, 0,818, 0,793, 0,763). Dışarıda tutulan kazanç tam sıfır. Yedek etiket (oran en yüksek yüzde 1 / zeta > 0,30) ile yalnız ProSST'te BglB için w = 0,25 seçildi ve fark -0,024 oldu. Yani yerelde hesaplanabilen yeni modellerin hiçbirinde, ne ekleme ne yer değiştirme ne de ağırlıkla, ölçülebilir bir kazanç yok.

## 6. Hazır skorlarla geniş görünüm, yalnız AmiE (B5)

Kapsam: ACT için 6.114 (kapsam %97,2), PR için 6.117, IB için 6.227 varyant; karşılaştırma kesişimde yeniden sıralanarak yapıldı. 95 model sütunu.

zs_rank'ın modeller arasındaki yeri (AUROC_imp): ACT'de 95 modelin yalnız biri (ESM2_3B 0,875) zs_rank'tan (0,862) yüksek; PR'de hiçbiri (en yüksek ESM2_3B 0,824, zs_rank 0,827); IB'de dokuzu (en yüksek SaProt_650M_AF2 0,731, zs_rank 0,705). Model medyanı 0,774 / 0,757 / 0,639. Üst-26 isabet oranında zs_rank ACT'de 0,385 iken yalnız 6 model daha yüksek (medyan 0,154); PR'de 5, IB'de 17 model daha yüksek. Yani üç modelin sıra toplamı improver-AUROC'ta tek modellerin neredeyse hepsini geçiyor; ama ACT üst-26 isabeti (10/26) model dağılımının en üst ucunda, yani kısmen şans ve yüksek-gürültülü bir ölçü (adım 0,038).

Aday kümesi (planda önceden ilan edilmişti) zs_rank + aday, dört üye eşit ağırlık, AUROC farkı [konum-kümeli %95 aralık]:

| Aday | tek AUROC ACT/PR/IB | ACT fark | PR fark | IB fark | Spearman farkı ACT/PR/IB |
|---|---|---|---|---|---|
| ESM2_3B | 0,875 / 0,824 / 0,700 | +0,014 [+0,006, +0,023] | +0,010 [+0,001, +0,018] | +0,006 [-0,008, +0,020] | +0,021 / +0,024 / +0,028 |
| ESM2_15B | 0,813 / 0,795 / 0,615 | 0,000 | +0,007 | -0,014 [-0,028, -0,001] | +0,047 / +0,044 / +0,022 |
| ESM-C 600M | 0,810 / 0,757 / 0,718 | +0,002 [-0,006, +0,013] | -0,007 | +0,011 [+0,002, +0,022] | -0,046 / -0,046 / -0,025 |
| ESM-C 300M | 0,779 / 0,737 / 0,708 | -0,005 | -0,011 [-0,021, -0,002] | +0,010 | -0,045 / -0,048 / -0,034 |
| VespaG | 0,833 / 0,802 / 0,689 | +0,006 | +0,009 | +0,004 | +0,032 / +0,032 / +0,027 |
| ESM-1v beşli | 0,814 / 0,801 / 0,634 | -0,007 | +0,001 | -0,015 [-0,025, -0,005] | +0,037 / +0,034 / +0,018 |
| ProSST-2048 (resmi) | 0,746 / 0,725 / 0,712 | 0,000 | +0,001 | +0,020 [+0,005, +0,035] | -0,003 / -0,005 / -0,001 |
| VenusREM | 0,764 / 0,739 / 0,718 | 0,000 | +0,001 | +0,018 [+0,006, +0,031] | -0,007 / -0,008 / -0,003 |
| ESM3 | 0,717 / 0,712 / 0,699 | -0,020 | -0,013 | +0,012 | -0,022 / -0,020 / -0,016 |
| PoET | 0,795 / 0,788 / 0,650 | -0,009 | 0,000 | -0,008 | +0,042 / +0,037 / +0,020 |

Okuma: (1) ESM2_3B tek aday olarak üç substratta da AUROC'u artırıyor (0,862 → 0,882 ağırlık 1'de ACT'de; PR 0,827 → 0,839; IB 0,705 → 0,712; `B5z_agirlik_izgarasi_AmiE.csv`), ama bu, on önceden listelenmiş adayın en iyisi ve tek enzimde; "en iyi on aday" etkisi (seçim yanlılığı) ve substratların tek enzim sayılması nedeniyle bağımsız kanıt değildir. (2) ESM-C zayıf: tek başına ESM-2 650M'den (0,835 / 0,791 / 0,696) ACT ve PR'de düşük, eklenince Spearman'ı ACT'de 0,046 düşürüyor (ESM-C'nin zeta ile Spearman'ı ACT ve PR'de yalnız 0,268-0,291). (3) İyileştirici AUROC'una yardım eden modeller (IB'de ProSST, VenusREM) Spearman'a yardım etmiyor, Spearman'a yardım edenler (ESM-1v beşli, ESM2_15B, PoET, VespaG) AUROC'a yardım etmiyor; bu iki ölçü aynı şeyi ölçmüyor (95 model arasında AUROC ile Spearman sıra korelasyonu ACT 0,57, PR 0,73, IB 0,21; plan dışı). (4) ESM-2 boyut eğrisi (3 substrat ortalaması, AUROC / Spearman): 8M 0,661 / 0,240; 35M 0,704 / 0,299; 150M 0,734 / 0,310; 650M 0,774 / 0,424; 3B 0,800 / 0,568; 15B 0,741 / 0,580. Yani improver-AUROC 3B'ye kadar ölçekle yükseliyor, 15B'de düşüyor (ACT 0,875 → 0,813; IB 0,700 → 0,615), Spearman ise yükselmeye devam ediyor (`B5_ESM2_boyut_egrisi.csv`).

Plan dışı (etiketli) ek: modeller arası sıra kararlı değil. Aynı model listesinde substratlar arası AUROC sıra korelasyonu ACT-PR 0,935 (aynı enzim, benzer iyileştirici kümeleri) ama ACT-IB 0,31, PR-IB 0,19; en iyi beş model ACT ve PR'de ESM2_3B, xTrimoPGLM-1B, Progen2_large iken IB'de SaProt_650M_AF2, S2F, S3F, ESM-C 600M, VenusREM (`B5y_planDisi_model_siralamasi_kararliligi.json`). Plan dışı: 95 modelin tümünün ortalama sırası (seçim yok) zs_rank'ı geçmiyor (AUROC 0,834 / 0,822 / 0,687; zs_rank 0,862 / 0,827 / 0,705; Spearman ise +0,047 / +0,039 / +0,007 yüksek) (`B5x_planDisi_tum_model_ortalamasi.csv`).

## 7. Çalışma süresi ve bellek (B6)

ESM-2 150M, GPU fp16: tarama süresi AmiE 3,8 s, SrIRED 2,1 s, BglB 4,8 s, PafA 7,7 s, GOase 11,1 s; en yüksek GPU belleği 0,43-0,57 GB; en yüksek çalışma kümesi 1,6-2,2 GB, en yüksek sayfa dosyası kullanımı 4,3-5,7 GB. Aynı iş CPU'da (4 iş parçacığı, başka işlerle yarışırken) yalnız AmiE için 467 s sürdü. ProSST-2048, GPU: yapı simgeleştirme 1,9-11,9 s, maskeli tarama 5,2-38,1 s (maskesiz WT-marjinal 0,1 s), en yüksek GPU belleği 1,2-3,1 GB, sayfa dosyası 4,9-7,9 GB. Yani bu iki model hesaplama açısından ucuz; zorluk bellek durumuydu: makinede ortak sanal bellek sık 0,1-6 GB'a düşüyordu, GPU işi serbest sanal bellek 9 GB eşiğini toplam yaklaşık 15 dakika bekledi, bir CPU denemesi ise 1455 hatası verip GPU'ya devredildi. Tüm GPU işi GPU kilidi altında yapıldı ve bitince kilit bırakıldı.

## 8. Neden: bu merceğin cevabı

1. zs_rank neden çalışıyor (çalıştığı yerde)? Üç üyenin sıra toplamı, AmiE ACT ve PR'de her tek üyeden iyi (ACT 0,861; üyeler 0,806-0,837; PR 0,828; üyeler 0,783-0,794) ve 95 modelin ACT'de 94'ünü, PR'de tamamını geçiyor. Üyeler ikişer ikişer 0,8-0,9 ilişkili ama aynı olmadığı için hataların bir kısmı birbirini götürüyor: ESM-1v zeta ile iyi (Spearman 0,548 ACT), ESM-2 650M iyileştirici ayrımında iyi (AUROC 0,837), SaProt IB'de iyi. Toplulaştırma kazancı gerçek ama küçük (en iyi üyeye göre +0,02 ile +0,03 AUROC) ve her kümede değil: IB'de zs_rank (0,705) en iyi üyenin (SaProt 0,729) altında.
2. Neden yeni üyeler yardım etmiyor? Üç şey birleşiyor. (a) ESM-2 150M aynı soydan, ESM-2 650M ile 0,80-0,92 ilişkili ve daha zayıf; eklemek aynı bilgiyi tekrarlıyor ve ESM-2 soyunun ağırlığını artırıyor (bu soyun zeta ile Spearman'ı ESM-1v'den düşük: ACT 0,35 ve 0,55); sonuç Spearman'da kesin düşüş (-0,047). (b) ProSST bağımsız ama zayıf (tek başına 0,630-0,665 ortalama AUROC): zayıf ve az ilişkili bir üye topluluğu seyreltiyor; ProteinGym'de bile ProSST-2048 AmiE ACT/PR'de zs_rank'a yaramıyor (fark 0,000 / +0,001), yalnız IB'de +0,020. (c) Çerçevenin maskeli marjinal tanımı ProSST için resmi tanımdan kötü; resmi tanımda ekleme nötr (E1c: AUROC 0,000, Spearman +0,002), yani en iyi ihtimalle zarar vermiyor.
3. Nerede bir kazanç görüldü? Yalnız aynı soyun daha büyüğünde (ESM2_3B: ACT +0,014, PR +0,010, IB +0,006; ölçek eğrisi 3B'ye kadar monoton) ve hazır VespaG'de küçük (+0,004 ile +0,009). Bu yönler tek enzimde, küçük, ve "en iyi aday" seçimiyle şişmiş olabilir.
4. Tavan: improver-AUROC için AmiE'de 95 modelin en yükseği ACT'de 0,875, PR'de 0,824; zs_rank ACT'de bu tavanın 0,013 altında, PR'de ise en iyi tekil modelin (0,824) üstünde (0,827). Üst-26 isabeti ise 1/26 adımlarıyla sıçrıyor; ACT'deki 10/26 model dağılımının üst ucunda (6/95 model daha iyi), PR ve IB'de ortalamanın etrafında. Aynı ölçüler bu mercek açısından "model eklemekle bu sorun çözülmez" diyor: daha çok ya da başka dil modeli, improver sıralamasında en iyi durumda üçüncü ondalıkta kazanç veriyor.
5. Ölçü seçimi sonucu belirliyor: Spearman'a yardım eden model (ESM-1v beşli, ESM2_15B) improver AUROC'una yardım etmiyor, tersi de doğru; model sıralaması substrat değişince büyük ölçüde değişiyor (ACT-IB 0,31). Tek enzimde tek ölçüyle model seçmek kırılgan.

## 9. Daha iyi bir yöntem için hipotezler (her biri kanıtı ve YENİ enzimlerdeki sınanışıyla)

H1. ESM-2 3B'yi dördüncü üye olarak eklemek, ya da ESM-2 650M'nin yerine koymak. Kanıt: AmiE'de tek model AUROC en yüksek (ACT 0,875, PR 0,824), ekleme +0,014 / +0,010 / +0,006, Spearman +0,02; ölçek eğrisi 150M, 650M, 3B yönünde yükseliyor. Karşı kanıt: tek enzim, on adayın en iyisi, 15B'de düşüş, yerel indirme (yaklaşık 11 GB) 1 GB sınırının çok üstünde (onay gerekir). Sınama: ağırlığı (w = 1 yüzdelik birimi) ve üye listesini önceden yazıp dondurmak; en az 8 yeni enzimde (kümede tek birim) zs_rank'a karşı AUROC_imp, ortalama iyileştirici sırası ve Spearman farkını, kümeli bootstrap ve işaret sayısıyla bildirmek; kural: fark pozitif birim sayısı çoğunluk ve bootstrap aralığının alt sınırı sıfır üstü.
H2. Bu kararı yeni enzimde önce ücretsiz bir ortamda sınamak: ProteinGym sıfır-atış arşivi her panelde ESMC-600M, ESM2_3B, VespaG, ProSST, ESM3 ve PoET sütunlarını hazır veriyor. Etkinlik alt kümesi (v7.4'te 31 panel, 25 küme) üzerinde zs_rank benzeri üçlüyü (ESM2_650M, ESM1v_single, SaProt_650M_AF2 sütunları) bu adaylarla bir-küme-dışarıda sınamak yaklaşık birkaç yüz MB aktarım ister (tahmin; v7.4'te 143 panel 554 MB tutmuştu; yalnız etkinlik panelleri bunun küçük bir kesri). Böylece "model ekle" sorusu tek enzim yerine 20+ bağımsız kümede, yeni enzim indirmeden cevaplanır. Bu, bu çalışmada yapılmadı.
H3. ProSST'i sıra toplamı üyesi yapmamak; yapı-farkındalı bilgi gerekiyorsa resmi WT-marjinal tanımıyla ve ayrı rolde (örneğin kararlılık/tolerans kapısı) denemek. Kanıt: maskeli ProSST her enzimde tek başına en zayıf (ort. AUROC 0,630), zs_rank'a eklenince -0,008 (E1b); WT-marjinal nötr (E1c 0,000). Sınama: yapı kaynağı ProteinGym'in yapısına yaklaştırıldığında (yerel-ProteinGym 0,955 / 0,863 farkı) sonucun değişip değişmediğine bakmak, sonra yeni enzimde aynı dondurulmuş kuralla.
H4. Model/ağırlık seçimini tek enzimden ya da tek iyileştirici tanımından yapmamak. Kanıt: substratlar arası model sırası ACT-IB 0,31, en iyi beş model tamamen değişiyor. Sınama: seçim kuralını (bir-enzim-dışarıda, birim eşit ağırlık, en az 8 birim) önceden yazıp yeni enzimlerin hepsinde değişmeden uygulamak; her enzimde en az iki iyileştirici eşiği raporlamak.
H5. Değerlendirme ölçüsünü Spearman yerine (ya da yanında) iyileştirici odaklı yapmak ve precision@26 yerine bütün sıralama ölçüleri (AUROC_imp, iyileştiricilerin ortalama yüzdelik sırası) kullanmak. Kanıt: AUROC ile Spearman'ın farklı modelleri ödüllendirmesi, p@26'nın 1/26 sıçraması ve substratlar arası tutarsızlığı. Sınama: yeni enzimlerde aynı skor için iki ölçünün birlikte raporlanması; kazanç yalnız Spearman'daysa karara dahil edilmemesi.
H6. "Model eklemek" yerine toplulukta çeşitliliği ölçmek: ESM-2 soyundan ikinci model (150M) çeşitlilik getirmedi (korelasyon 0,80-0,92); ESM-1v beşli topluluk Spearman'ı +0,037 artırdı ama AUROC'u artırmadı. Sınama: aday üyenin mevcut üçlüyle konum içi korelasyonu ve tek başına AUROC_imp'i önceden hesaplayıp yalnız (tek başına bileşen düzeyinde AUROC) ve (korelasyon < 0,8) koşullarını sağlayanı yeni enzimde denemek.

## 10. Sınırlar

Beş bağımsız enzim birimi; her enzim tek küme; AmiE'nin üç substratı tek enzim sayılıyor; ProteinGym tabanlı sonuçlar (95 model, ESM-C, ESM2-3B, VespaG) yalnız AmiE'de; PafA, SrIRED, BglB, GOase için ESM-C, ESM2-3B, VespaG denenmedi. Konumlar kümeli; bootstrap aralıkları betimsel; çok sayıda hücre ve aday içinde seçim yanlılığı mümkün (on aday içinde en iyisi ESM2_3B). GOase'de yalnız 4 iyileştirici var, AUROC gürültülü. IB iyileştirici kümesi önceki çalışmalarda kırılgan bulunmuştu. ProteinGym skorlarının tanımı (maskeli ya da WT-marjinal) model başına kontrol edilmedi; yalnız ESM-2 650M, ESM-1v ve SaProt için bizim tablolarla uyum doğrulandı. Yerel ESM-2 150M ve ProSST için kullanılan dizi, bazı enzimlerde donmuş boru hattının kullandığı diziyle birebir aynı olmayabilir (BglB 445 kalıntılık yapı dizisi; PafA, SrIRED, AmiE UniProt dizileri). PcIRED puanlanmadı.

## 11. Dosyalar

Tablolar: `B0_yerel_dogrulama_AmiE.json`, `B1_tek_model.csv`, `B1_degerlendirme_kumesi.csv`, `B2_korelasyon.csv`, `B3_birlesim.csv`, `B3_birlesim_bootstrap.csv`, `B4_agirlik_bir_enzim_disarida.csv`, `B5_pg_AmiE_single.csv`, `B5_pg_AmiE_ensemble.csv`, `B5_pg_AmiE_ensemble_boot.csv`, `B5_ESM2_boyut_egrisi.csv`, `B5_aile_ozeti.csv`, `B5_ozet_zs_rank_yeri.json`, `B5z_agirlik_izgarasi_AmiE.csv`, `B6_calisma_suresi_bellek.csv`, `B7_ozet_birim_ortalamasi_5_birim.csv`; plan dışı: `B5x_planDisi_tum_model_ortalamasi.csv`, `B5y_planDisi_model_siralamasi_kararliligi.json`. Hepsi `D:\ISEF2\Plan\Plan_v10\why\P7\` altında. Ham log-olasılık matrisleri `D:\ISEF2\_scratch\p7\cache\`.
