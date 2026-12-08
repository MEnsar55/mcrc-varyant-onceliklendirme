# Dış doğrulama ölçütleri (hafif kilit): hiç görülmemiş wet-lab verisinde dondurulmuş boru hattı

Yazıldığı tarih: 2026-12-08, hiçbir yeni skor ya da etiket hesabı yapılmadan ÖNCE. Bu dosyanın SHA-256 özeti `KRITERLER_2026-12-08.sha256` dosyasındadır. Sonuçlar "keşif" etiketiyle raporlanır; ölçütler sonuç görüldükten sonra değiştirilmez, sapma olursa bu dosyaya değil ayrı bir `SAPMA_*.md` dosyasına yazılır. Ekip içi belgedir, yarışma raporu metni değildir.

## 1. Soru
Dondurulmuş hazır skor (zs_rank), daha önce hiç skorlamadığımız ve hiçbir tasarım kararında kullanmadığımız, başkalarının yaptığı wet-lab ölçümlerinde WT'den iyi varyantları rastgeleden daha iyi sıralıyor mu?

## 2. Dondurulan boru hattı (tek geçiş, ayar yok)
* Kod: `D:\ISEF2\mcrc_repo`, commit `85a0cd7` (mcrc_tool 0.2.1). Skor: `zs_rank` = SaProt, ESM-2 650M (UR50D) ve ESM-1v (seed 1) maskeli marjinal LLR'lerinin ölçülmüş varyant kümesi içindeki sıra toplamı. Aynı yerel ağırlıklar. Yapı: ilgili UniProt için AlphaFold DB modeli (pLDDT < 70 maskesi, aracın varsayılanı).
* Kararlılık kolu, güvenlik süzgeci, ProteinMPNN, GP-UCB ve v8.0 çözümleri bu testte KULLANILMAZ. Boru hattında hiçbir parametre, eşik veya kural bu testin sonucuna göre değiştirilmez.
* Karşılaştırma tabanları: rastgele seçim (hipergeometrik), BLOSUM62 ikame skoru ve üç modelin tek tek LLR'si.

## 3. Veri ve uygunluk (etiketlere bakmadan, yalnız kurallarla)
**Birincil (hiç görülmemiş) set:** galaktoz oksidaz GOh1052 doyurucu mutajenez, 6.686 tekli, parent kontrollü plakalar, kaynak Sci Data 2026 (doi:10.1038/s41597-026-08020-6; figshare doi:10.6084/m9.figshare.31120837; CC BY 4.0).

**İkincil (çok enzimli) setler, yalnızca daha önce skorlamadığımız kaynaklardan:** yerel kinetik katalog (`from_C_scratchpad/kin/catlog/c.gz`), DeltaCata-DB tekli satırları, VenusMutHub aktivite alt kümeleri (lisans doğrulanmadı; yalnız iç analiz). Panel kuralı: aynı enzim + aynı substrat + aynı kaynak makale, aynı panelde WT/parent referans değeri, nicel aktivite (kcat, kcat/Km veya özgül aktivite), en az 10 tekli varyant. Enzim, EnzyArena/MCKcat/ProteinGym ve aşağıdaki "görülmüş" listesindeki kümelerle örtüşmemeli (küme kuralı: yerel Smith-Waterman, kimlik ≥ %30 ve kapsama ≥ %50 veya E ≤ 1e-5). Panel seçimi yalnız bu kurallarla yapılır; skor ya da etiket sonucuna bakarak panel eklenmez veya çıkarılmaz.

**Daha önce görülmüş setler (doğrulama SAYILMAZ; yalnız bağlam için ayrı tabloda):** PafA, BglB, SrIRED, PcIRED, GDH, PjxA, NucB, EnzyExtractDB küme-dışı alt kümesi (v8.0 C2), EnzyArena, MCKcat-DB, ProteinGym, MCR-C Liu 2016 ve Kabasakal 2024 varyantları.

## 4. Ölçütler
* İyileştirici: aynı panelde parent/WT'ye oran ≥ 1,5. Duyarlılık analizi: ≥ 1,0 ve ≥ 2,0.
* **Birincil sonuç P1 (GOase):** ilk 26 varyantta bulunan iyileştirici sayısı; rastgele beklenti 26·K/n; zenginleşme çarpanı EF26 = (bulunan/26)/(K/n); tek yönlü hipergeometrik p. Ek olarak ilk %1 için aynı ölçü.
* **Birincil sonuç P2 (çok enzimli):** her panel için ilk ⌈0,10·n⌉ varyantta (bulunan − beklenen) fazlalığı; enzim kümeleri üzerinde ortalama ve küme-bootstrap %95 GA (2000 tekrar, tohum crc32). Panel başına en az bir iyileştirici ve bir iyileştirici-olmayan şartı aranır (aksi halde panel ölçüme girmez, ama kaç panelin dışarıda kaldığı bildirilir).
* İkincil: panel başına AUROC; S_k (ilk k = min(8, n) içinde en az bir iyileştirici); Spearman (betimsel).
* Çoklu karşılaştırma: P1 ve P2 iki birincil sonuçtur; Holm düzeltmesi uygulanır. İkincil sonuçlar betimseldir.

## 5. Karar kuralı ("uyumlu" etiketi)
* **P1 için uyumlu:** EF26 ≥ 1,5 ve Holm sonrası p < 0,05.
* **P2 için uyumlu:** ortalama fazlalık > 0 ve %95 GA alt sınırı > 0.
* İkisi de sağlanırsa: "hazır skor, hiç görülmemiş wet-lab verisinde WT'den iyi varyantları rastgeleden daha iyi sıraladı". Yalnız biri sağlanırsa o birinin adıyla. Hiçbiri sağlanmazsa: "bu veride uyum gösterilemedi". Sonuç hangi yönde çıkarsa çıksın aynen raporlanır.
* Sınırlar baştan yazılıdır: literatür verisi seçilim yanlılığı taşır (aktif bölge çevresi, tek substrat, lizat tahlili), dil modelleri bu dizileri ön eğitimde görmüş olabilir (etiketleri değil), bu bir MCR-C kanıtı değildir.

## 6. Yasaklar
Sonuç görüldükten sonra: eşik, k, iyileştirici tanımı, panel kümesi, skor kuralı değiştirmek; yalnız olumlu çıkan paneli öne çıkarmak. Yeni bir çözüm denenecekse bu dosyaya dokunmadan yeni bir kilit dosyasıyla ve "keşif" etiketiyle denenir.
