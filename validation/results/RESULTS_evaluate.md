# Dış doğrulama: kilitli analiz sonuçları (KEŞİF etiketli)

Ölçüt dosyası: `KRITERLER_2026-12-08.md`, sha256 `7e095771d9b4331e86094e69efe7bd5fa6abd83de025204d6ce843ecfceaf938` (doğrulandı, değiştirilmedi). Betik: `work/evaluate_locked.py`. Eşik 1,5, k=26 / %1 / ⌈0,10n⌉ / min(8,n), skor kuralı ve panel kümesi değiştirilmedi. Sonuç hangi yönde çıktıysa aynen yazılmıştır. Ekip içi belgedir, yarışma raporu metni değildir.

## 0. Karar (kilitli kural)

**yalnız P2 (çok enzimli) için uyumlu**

* P1 (GOase): ilk 26'da 0,00 iyileştirici, EF26 = 0,00, ham p = 1,0000, Holm sonrası p = 1,0000. P1 uyumlu: **HAYIR**.
* P2 (çok enzimli, 2 panel / 2 enzim): ortalama fazlalık = 1,093, küme-bootstrap %95 GA = [0,686; 1,500]. P2 uyumlu: **EVET**.

**Önemli yorum notu (verdiktin okunuşu).** Kilitli kural mekanik olarak 'yalnız P2 için uyumlu' etiketini veriyor, ama bu etiket zayıf bir kanıttır: (i) P2'nin bootstrap GA'sı yalnız 2 kümeden (2 enzim) gelir; GA fiilen iki enzimin fazlalıklarının alt-üst sınırıdır (0,686 ve 1,500) ve iki ortalama da pozitif olduğu için alt sınır 0'ın üstünde çıkar; bu bir belirsizlik ölçüsü değildir. (ii) Fazlalıklar küçük sayılardan gelir: O54728'de (12 tekli) ilk 2'de 2 bulundu, beklenen 0,5 (panel p 0,046); Q51559'da (105 tekli) ilk 11'de 1 bulundu, beklenen 0,31 (panel p 0,28). Panel p'lerinin Fisher birleşimi 0,069'dur. (iii) P2'nin Holm p-değeri bootstrap'ın en küçük olası değeri olduğu için (0,0005) mekanik olarak küçüktür. (iv) Büyük, bağımsız ve bu soruya gerçekten güç sağlayan P1 (GOase) hiç iyileştirici bulamadı (K = 4). (v) Üç tekil LLR de P2'de zs_rank ile aynı fazlalığı veriyor (1,093; sıralama bilgisi esasen tek modelden geliyor, ayırt edilemiyor). Dürüst özet: P1 uyumsuz (veri çok düşük güçlü), P2 kurala göre uyumlu ama 2 panelden; bu veri bir 'uyum' iddiasını taşımaz, 'uyumsuzluk' iddiasını da taşımaz.

**Sıralama bilgisi (betimsel, karar kuralına girmez):** GOase'da zs_rank AUROC = 0,866 (iyileştiriciler n=6685 içinde 174., 378., 452., 2584. sırada; ilk %1 = ilk 67'ye hiçbiri girmedi). Yani skor iyileştiricileri üst %2,6-%6,8'e koyuyor (3/4), ama ilk-26 (laboratuvar bütçesi) ölçütünde hiçbiri yok. Bu AUROC, bazı kısmi sıralama bilgisi olduğunu düşündürür; P1'in kilitli ölçütü (ilk 26) ise bunu yakalamıyor.

## 1. P1: GOase GOh1052 (Sci Data 2026), 6.685 tekli, iyileştirici = oran >= 1,5

n = 6685, K = 4 iyileştirici (E218F 2,13, Y599M 1,84, L226Q 1,66, A24H 1,51). Beklenen (rastgele, ilk 26) = 0,0156; ilk %1 = 67 varyant, beklenen 0,040.

| Yöntem | İlk 26 bulunan | beklenen | EF26 | tek yönlü hipergeometrik p | İlk %1 (67) bulunan | EF | p | AUROC | S_8 | Spearman |
|---|---|---|---|---|---|---|---|---|---|---|
| zs_rank (hazır skor) | 0,00 | 0,0156 | 0,00 | 1,0000 | 0,00 | 0,00 | 1,0000 | 0,866 | 0,0000 | 0,637 |
| BLOSUM62 | 0,00 | 0,0156 | 0,00 | 1,0000 | 0,00 | 0,00 | 1,0000 | 0,360 | 0,0000 | 0,250 |
| SaProt LLR | 0,00 | 0,0156 | 0,00 | 1,0000 | 0,00 | 0,00 | 1,0000 | 0,817 | 0,0000 | 0,604 |
| ESM-2 LLR | 0,00 | 0,0156 | 0,00 | 1,0000 | 0,00 | 0,00 | 1,0000 | 0,860 | 0,0000 | 0,650 |
| ESM-1v LLR | 0,00 | 0,0156 | 0,00 | 1,0000 | 0,00 | 0,00 | 1,0000 | 0,856 | 0,0000 | 0,543 |
| rastgele (beklenti) | 0,0156 | 0,0156 | 1,00 | 1 | 0,040 | 1,00 | 1 | 0,500 | 0,0048 | 0 |

İyileştiricilerin hazır skordaki sırası (n = 6685 içinde, 1 = en iyi; beraberlik ortalama sıra):

| Varyant | oran | zs_rank | sıra |
|---|---|---|---|
| E218F | 2,13 | 19101,0 | 174,0 |
| Y599M | 1,84 | 18364,5 | 378,0 |
| L226Q | 1,66 | 18058,0 | 452,0 |
| A24H | 1,51 | 12197,0 | 2584,0 |

Beraberlik: ilk 26 sınırında (zs_rank 19890) iki varyant eşit ama ikisi de içeride; sınırda belirsizlik yok.

## 2. P2: çok enzimli paneller (birincil katman T1), iyileştirici = oran >= 1,5

Panel eleme özeti (B_panels.csv, 481 satır): UYGUN T1 = 2, yalnız-T2 ek = 1. Elenme nedenleri (T1): accession_in_seen_set 329; lt10_singles_or_no_WT_reference 93; readout_not_allowed 22; sequence_cluster_overlap_with_seen 17; same_source_paper_not_identifiable 5; no_improver_or_no_non_improver_at_1.5 5; no_uniprot_accession_resolvable 5; numbering_gate_failed 3.
Ölçüme giren: 2 panel / 2 enzim (küme = UniProt; Track B üç enzimin ayrı kümede olduğunu bildirdi). 'En az bir iyileştirici ve bir iyileştirici-olmayan' şartıyla ayrıca dışarıda kalan T1 paneli: 0.

| Panel | Enzim | n | K (>=1,5) | k=⌈0,10n⌉ | bulunan | beklenen | fazlalık | EF | panel p | AUROC | S_k (k) | Spearman |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| VMH/O54728_activity | O54728 | 12 | 3 | 2 | 2,00 | 0,500 | 1,500 | 4,00 | 0,0455 | 0,944 | 1,000 (8) | 0,905 |
| VMH/Q51559_activity | Q51559 | 105 | 3 | 11 | 1,00 | 0,314 | 0,686 | 3,18 | 0,2849 | 0,846 | 1,000 (8) | 0,381 |

Yöntemlere göre P2 (aynı metrik, aynı paneller):

| Yöntem | ortalama fazlalık | bootstrap %95 GA (2000, seed crc32=1536097873) | bootstrap ham p (<=0) | Fisher p (betimsel) | panel AUROC ort. |
|---|---|---|---|---|---|
| zs_rank (hazır skor) | 1,093 | [0,686; 1,500] | 5,00e-04 | 0,0692 | 0,895 |
| BLOSUM62 | 0,674 | [-0,100; 1,448] | 0,2389 | 0,3159 | 0,748 |
| SaProt LLR | 1,093 | [0,686; 1,500] | 5,00e-04 | 0,0692 | 0,825 |
| ESM-2 LLR | 1,093 | [0,686; 1,500] | 5,00e-04 | 0,0692 | 0,896 |
| ESM-1v LLR | 1,093 | [0,686; 1,500] | 5,00e-04 | 0,0692 | 0,873 |
| rastgele | 0 (tanım gereği) | - | - | - | 0,500 |

Not: bootstrap tanımı = enzim (UniProt) kümesi başına panel fazlalıklarının ortalaması, kümeler 2000 kez yerine koyarak çekilir, ortalamaların yüzdelik %2,5-%97,5 aralığı. 2 kümeyle yalnız {a,a}, {a,b}, {b,b} ortalamaları mümkündür; GA fiilen iki enzim ortalamasının aralığıdır ve istatistiksel bir belirsizlik ölçüsü sayılmamalıdır.

## 3. Çoklu karşılaştırma (Holm) ve karar

P1 ham p = 1,0000. P2 için ölçütte p-değeri tanımlı değil; en yakın sadık seçim: bootstrap tek yönlü p = (ortalama <= 0 olan çekim sayısı + 1)/(2000 + 1) = 5,00e-04. Holm düzeltilmiş: P1 1,0000, P2 1,00e-03.
Duyarlılık (betimsel): P2 p-değeri yerine panel hipergeometrik p'lerinin Fisher birleşimi kullanılırsa Holm: P1 1,0000, P2 0,1385; P1 uyumlu: HAYIR.

Karar etiketi (kilitli kural, birincil seçimle): **yalnız P2 (çok enzimli) için uyumlu**.

## 4. Duyarlılık: iyileştirici eşiği 1,0 ve 2,0 (karar etiketi DEĞİŞTİRMEZ, betimsel)

| Eşik | GOase K | ilk-26 bulunan (beklenen) | EF26 | p | AUROC | P2 panel/enzim | P2 ort. fazlalık | P2 %95 GA | karar (kural uygulanırsa) |
|---|---|---|---|---|---|---|---|---|---|
| >= 1,5 | 4 | 0,00 (0,016) | 0,00 | 1,0000 | 0,866 | 2/2 | 1,093 | [0,686; 1,500] | yalnız P2 (çok enzimli) için uyumlu |
| >= 1,0 | 264 | 3,00 (1,027) | 2,92 | 0,0812 | 0,784 | 2/2 | 1,986 | [1,333; 2,638] | yalnız P2 (çok enzimli) için uyumlu |
| >= 2,0 | 1 | 0,00 (0,004) | 0,00 | 1,0000 | 0,974 | 2/2 | 0,781 | [-0,105; 1,667] | bu veride uyum gösterilemedi |

Baz çizgiler (eşik başına, ilk-26 EF / P2 ortalama fazlalık):

| Eşik | zs_rank (hazır skor) | BLOSUM62 | SaProt LLR | ESM-2 LLR | ESM-1v LLR |
|---|---|---|---|---|---|
| >= 1,5 | EF26 0,00 / fazlalık 1,093 | EF26 0,00 / fazlalık 0,674 | EF26 0,00 / fazlalık 1,093 | EF26 0,00 / fazlalık 1,093 | EF26 0,00 / fazlalık 1,093 |
| >= 1,0 | EF26 2,92 / fazlalık 1,986 | EF26 0,92 / fazlalık 1,310 | EF26 4,87 / fazlalık 1,486 | EF26 2,92 / fazlalık 1,486 | EF26 2,92 / fazlalık 1,486 |
| >= 2,0 | EF26 0,00 / fazlalık 0,781 | EF26 0,00 / fazlalık 0,071 | EF26 0,00 / fazlalık 0,781 | EF26 0,00 / fazlalık 0,781 | EF26 0,00 / fazlalık 0,781 |

## 5. Ek (birincil değil): T2 katmanını (PSEN1, P49768) da içeren P2

| Eşik | panel/enzim | ortalama fazlalık | %95 GA | not |
|---|---|---|---|---|
| >= 1,5 | 3/3 | 0,629 | [-0,300; 1,500] | T2: EnzyExtractDB dışlamada kullanılmadı; birincil analize girmez |
| >= 1,0 | 3/3 | 1,490 | [0,500; 2,638] | T2: EnzyExtractDB dışlamada kullanılmadı; birincil analize girmez |
| >= 2,0 | 2/2 | 0,781 | [-0,105; 1,667] | T2: EnzyExtractDB dışlamada kullanılmadı; birincil analize girmez |

P49768 paneli (n=10, K=3): bulunan 0,00, beklenen 0,300, AUROC 0,429.

## 6. Bağlam: daha önce görülmüş setler (görülmüş set, doğrulama sayılmaz)

Kaynak: `Plan/Cozum/veri_taramasi/B_yerel_envanter.md` bölüm 3.2, birebir kopya. Etiket >= 1,0x iyileştirici; beraberlik bozma sırası veri sırası. Bu tablo yeni hesap değildir ve karar kuralına girmez.

| Set | AUROC | Ilk-4 (bulunan/beklenen) | Ilk-10 | Ilk-26 | Spearman |
|---|---|---|---|---|---|
| SrIRED | 0,635 | 1 / 0,77 | 3 / 1,91 | 7 / 4,98 | 0,374 |
| PafA kcat | 0,678 | 1 / 1,22 | 5 / 3,05 | 11 / 7,93 | 0,467 |
| PafA kcat/KM (cMUP) | 0,689 | 1 / 1,46 | 4 / 3,65 | 10 / 9,50 | 0,469 |
| PafA kcat/KM (MeP) | 0,768 | 0 / 0,32 | 1 / 0,81 | 5 / 2,10 | 0,639 |
| PafA kchem | 0,591 | 1 / 0,72 | 1 / 1,79 | 7 / 4,66 | 0,351 |
| BglB-556 | 0,710 | 1 / 0,83 | 4 / 2,07 | 12 / 5,38 | 0,541 |
| PjxA (model-öncelikli) | 0,617 | 2 / 1,14 | 3 / 2,86 | 10 / 7,43 | 0,349 |
| GDH (3 pozitif) | 0,946 | 2 / 0,26 | 3 / 0,65 | 3 / 1,70 | 0,665 |
| NucB-tekli | 0,709 | 0 / 0,08 | 0 / 0,19 | 1 / 0,50 | 0,500 |

## 6b. GOase dizisinin görülmüş dizilerle örtüşmesi (değerlendirici eki, bilgilendirici)

Track A bu kontrolü yapamadığını bildirmişti; `work/E_goase_overlap.py` ile GOh1052 ebeveyn dizisi (665 aa) Track B'nin 22.595 benzersiz görülmüş dizisine karşı Smith-Waterman ile tarandı (B3_cluster_lib: BLOSUM62, 11/1). Sonuç: kimlik>=%30 ve kapsama>=%50 isabeti 58, E<=1e-5 isabeti 192, üçünü birden sağlayan (v2.2 kuralı) 10 dizi. En iyi isabet: kimlik %98.1, kapsama %96.1, E = 0, kaynaklar EnzyExtractDB, MCKcat (MCKcat ve EnzyExtractDB'de galaktoz oksidaz dizileri var). Yani GOase ENZİMİ, ölçütün kendi küme kuralına göre görülmüş enzimlerle örtüşüyor (ikincil setler için konan kural bu; birincil set için ölçüt yalnız 'etiketler hiç görülmemiş' diyor). Etkisi: hazır skor eğitimsiz (sıfır-atış) olduğu ve bu taramanın ETİKETLERİ hiçbir yerde kullanılmadığı için skor tarafında döngüsellik yoktur; ancak 'enzim ailesi hiç görülmemiş' ifadesi GOase için DOĞRU DEĞİL, yalnız 'bu deneyin etiketleri hiç görülmemiş' doğrudur. Dil modelleri GOase dizilerini ön eğitimde görmüş olabilir.

## 7. Kontroller ve sınırlar

* zs_rank yeniden hesaplandı (ölçülmüş küme içinde sap+esm2+esm1v rankdata toplamı): GOase maksimum fark 0.0, B panelleri 0.0.
* İyileştirici sayıları (GOase): >=1,0: 264, >=1,5: 4, >=2,0: 1. good15 sütunu oranla tutarlı: GOase True, B True.
* Beraberlik kuralı (değerlendirici tarafından sabitlendi, etiketsiz): k. sıradaki beraberlik grubunda seçim rastgele kabul edilir; bulunan sayı bu durumda beklenen değerdir, p ve S_k beraberlik dağılımı üzerinden tam ortalanır. BLOSUM62 çok sayıda beraberlik içerdiğinden onun 'ilk 26'sı' fiilen beraberlik dağılımıdır.
* P2 için p-değeri ölçütte tanımsızdı; bootstrap tek yönlü p (ve duyarlılık olarak Fisher) kullanıldı, bu bir sapmadır, bkz. `SAPMA_evaluate.md`.
* Birincil panel yalnız 2 kümedir, bu yüzden P2 bir popülasyon çıkarımı değil, iki panelin betimidir. Panel seçimi (T1) küme kuralının 'VE' okumasına dayanır (bkz. `SAPMA_B.md` madde 3); literal 'VEYA' okumasıyla T1 panel sayısı 0'dır ve P2 hesaplanamazdı.
* Veri sınırları: lizat tahlili/tek substrat/seçilim yanlılığı; VenusMutHub 'activity' birimleri standart değil, oran WT'ye göre göreli; dil modelleri bu dizileri ön eğitimde görmüş olabilir (etiketleri değil); GOase lisansı doğrulanamadı (iç kullanım); bu bir MCR-C kanıtı değildir.
