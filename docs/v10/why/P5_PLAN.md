# P5 PLAN: kaçırılan iyileştiriciler (hesaplamadan önce yazıldı, sonradan değiştirilmez)

Durum: keşifsel / betimsel. Bu çalışma hipotez üretir, hiçbir şeyi doğrulamaz. Tüm etiketli manzaralar artık keşif verisidir. Kötü gruptan iyi gruba bakıp "bulgu aramadığımızın" denetlenebilmesi için aşağıdaki analizler, tanımlar ve eşikler önceden sabitlenmiştir. Planda olmayan her analiz raporda "plan dışı" etiketiyle ayrı verilir.

## 1. Manzaralar ve iyileştirici tanımları (sabit)

| Manzara | Kaynak | İyileştirici tanımları |
|---|---|---|
| AmiE ACT, PR, IB | AmiE_scores_*.csv | güçlü: zeta > 0,30; standart: zeta > 0,15; "üst onluk": zeta > 0,15 olanların zeta bakımından en yüksek %10'u; "tekrarlı": rep1 ve rep2 ikisi de eşiğin üstünde |
| GOase | GOase_scores.csv (6.685 tekli) | oran >= 1,5 (4 varyant); ek: oranı en yüksek %1 (yaklaşık 67 varyant) |
| PafA, SrIRED, PcIRED | mcrc_repo/results/benchmark | oran >= 1,5 ve oran >= 2,0; SrIRED/PcIRED için ayrıca good15_sigma |
| BglB (556) | mcrc_scale/v7/s8_rows_BglB.csv, etiket / WT | oran >= 1,5 ve >= 2,0 |

Bağımsız enzim birimleri: AmiE (ACT birincil, PR ve IB duyarlılık; üçü tek enzim sayılır), GOase, PafA, IRED (SrIRED + PcIRED tek birim), BglB. Havuzlu sonuçlarda her birim eşit ağırlıktadır. PjxA ve GDH çok küçük olduğundan (4 ve 0 iyileştirici) yalnız envanterde anılır.

Konum ve sıra: zs_rank'tan manzara içi yüzdelik P (1 = en iyi sıra). "Kaçırılan" iyileştirici: P < 0,5 (medyandan kötü). "İyi sıralanan": ilk %10 (birincil), ilk %25 (duyarlılık). Orta grup ayrı raporlanır.

## 2. Analizler (sırayla)

A1. Sıra dağılımı: her manzara ve eşik için iyileştiricilerin zs_rank yüzdeliklerinin dağılımı (ilk %1, %5, %10, %25, medyan altı payı). Ayrıca tek tek modellerin (SaProt, ESM-2, ESM-1v) ve BLOSUM62'nin aynı payları.

A2. Doğallık ile saptanabilirlik tavanı: LLR > 0 olan iyileştirici payı (her model için, üç modelin ortalama LLR'si için, "en az 2 model" için) ve aynı eşiğin tüm varyantlardaki taban oranı; zenginleşme ve kesinlik (precision). "Doğallık kapısının" kaçırılan grupta ne kadar iyileştirici dışarıda bıraktığı.

A3. Kaçırılan ile iyi sıralananın etiketsiz karşılaştırması (özellik kümesi sabit):
  a) LLR bileşenleri: üç LLR'nin ham değeri, manzara içi sıra yüzdeliği, modeller arası uyuşmazlık (yüzdelik standart sapması), LLR'nin negatif olma payı;
  b) ikame türü: hedef amino asit (mt), yabani tip (wt), BLOSUM62, hidrofobiklik değişimi (Kyte-Doolittle), hacim değişimi, yük değişimi, Pro/Gly'ye ikame, aromatik kazanımı, sınıf değişimi;
  c) konum: bağıl konum ve uçlara uzaklık (ilk/son 15 kalıntı), pLDDT, konum-ortalama LLR (konumun "tolerans" düzeyi: konumdaki tüm ikamelerin ortalama LLR'si) ve ikamenin konum içi göreli yeri (LLR eksi konum ortalaması);
  d) yapı varsa (AmiE, GOase: AlphaFold yapısı): C-beta komşu sayısıyla gömülülük vekili (10 A içinde C-beta sayısı), bilinen katalitik kalıntıya (UniProt "Active site" ek açıklaması) uzaklık; diğer enzimlerde yapı olmadığından uzaklık çalışılmaz;
  e) korunum: MSA bulunan enzimlerde (PafA, SrIRED, BglB; AmiE ve GOase için MSA yoktur, yeni MSA indirilmez) ağırlıklı sütun entropisi, yabani tip sıklığı, ikame edilen amino asidin MSA sıklığı (LOR);
  f) yerel dizi bağlamı: komşu +-3 kalıntının ortalama hidrofobikliği ve aynı konumdaki diğer ikamelerin LLR dağılımı.
  Her özellik için manzara içi etki büyüklüğü (Mann-Whitney AUC; kategorik özelliklerde Fisher oranı) ve havuzlu etki (birim başına eşit ağırlık; konum-bootstrap 2000 tekrar %95 GA). Çoklu karşılaştırma için yalnız betimsel sıralama, p değeri hipotez onayı sayılmaz.

A4. Gürültü ve etiket güvenilirliği:
  a) AmiE: iyileştiricilerde rep1/rep2 uyumu (iki tekrar da eşik üstünde olma payı), kaçırılan ve iyi sıralanan grupta bu pay; unsel_reads dağılımı;
  b) benzetim: gerçek zeta = 0 ve gürültü sd 0,07-0,11 varsayımıyla zeta > 0,15 ve > 0,30'a yanlışlıkla geçme olasılığı; gözlenen iyileştirici sayısının ne kadarı bu gürültüyle açıklanabilir;
  c) tekrarlı iyileştiricilerle A1-A3'ün yeniden hesabı (güvenilir alt küme);
  d) SrIRED: sigma tabanlı güvenli iyileştiriciler ile aynısı.

A5. Konum yapısı: iyileştiricilerin konumlara dağılımı, konum başına iyileştirici sayısı, konum düzeyinde geri çağırma (iyileştirici içeren konumların kaçında ilk %10'da en az bir iyileştirici var), zs_rank'ın konum-arası ve konum-içi varyans ayrıştırması (konum ortalaması ile manzara içi sıra korelasyonu), iyileştirici oranının konum-tolerans onluklarına göre dağılımı.

A6. İkame türü zenginleşmesi: iyileştirici oranının hedef amino aside ve ikame sınıfına göre dağılımı; "bir manzarada öğrenilen ikame öncülünün başka manzarada" saptanabilirliği (bir birimi dışarıda bırakarak, tek özellikli ve küçük lojistik modelle, yalnız betimsel AUROC).

A7. Etiketsiz özelliklerle kuramsal tavan: A3'teki özelliklerin tümüyle, bir birim dışarıda bırakma ile L2 düzgünleştirmeli lojistik regresyon (sklearn); iyileştirici-AUROC, ilk-%10 isabet payı; zs_rank, SaProt tek başına ve BLOSUM62 ile karşılaştırma. Bu bir yöntem önerisi değil, "etiketsiz bilgi ne kadar taşıyor" ölçüsüdür; etiket kullanan bu model hiçbir sonraki enzimde sınanmamış varsayım olarak kalır.

A8. MCR-C benzeşimi (etiket kullanılmadan): AmiE ve GOase'de "aktif bölgeden uzak ve düşük sıralı" iyileştirici payı; uzaklık ile sıra yüzdeliği ilişkisi. Malonil-CoA redüktaz etiketleri hiçbir analizde açılmaz.

## 3. Raporlama kuralları

Gözlem ile çıkarım ayrı yazılır. Bağımsız enzim sayısı beş civarıdır (AmiE üç substrat tek enzim, IRED tek birim); konumlar kümelenmiştir; yapı yalnız iki enzimde vardır; MSA yalnız üç enzimde vardır. Sonuçlar hipotez üretir. Her hipotez için kanıt, yeni enzimde sınama yolu ve çürütme ölçütü yazılır. Çıktılar: D:\ISEF2\Plan\Plan_v10\why\P5\ altında CSV/JSON; kod D:\ISEF2\mcrc_v10\why\p5\ altında; rapor D:\ISEF2\Plan\Plan_v10\why\P5_RAPOR.md.
