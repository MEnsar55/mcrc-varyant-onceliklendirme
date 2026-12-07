# v0.2 ZS4'lü MÜHÜRSÜZ TASLAK (example_mcrc.json + evidence.mpnn=true) — varyant önceliklendirme raporu

> Bu skor aktivite artışını garanti etmez; ilk tur ölçümüyle sınanmalıdır.

## Girdi

- UniProt: A9WIU3; bölge: [550, 1219]; yapı: AlphaFold DB (tam boy)
- Hedef özellik: activity; kollar: {"zs_rank": 8, "activity": 0, "stab": 8, "random": 6}; güvenlik süzgeci (Å): 5.0
- Varyant sayısı: 12730; aktif/bağlanma kalıntı sayısı: 31

## Uyarılar

- **Bilgi · LONG_SEQUENCE:** Tam dizi 1219 kalıntı (ESM sınırı 1022); yalnızca 550–1219 bölgesi puanlandı, bağlam kesilmiştir.
- **Bilgi · BOUNDARY_REGION:** 380 varyant bölgenin ilk/son 10 kalıntısında; sınır etkisi ve yapı belirsizliği nedeniyle önerilmeden önce kontrol edilmelidir.
- **Uyarı · UNVALIDATED_TARGET:** Kararlılık kolu kararlılık deneylerinde hazır skoru geçti (benchmark) ama aktivite deneylerinde geçmedi; aktivite için kanıtlanmamış bir hipotez koludur.
- **Bilgi · SUBSTRATE_NOT_MODELED:** Substrat/kofaktör kimyası modellenmez; yalnızca girilen/anotlanan kalıntılara uzaklık ve elektrostatik bağlam hesaplanır.
- **Uyarı · SMALL_VALIDATION:** Doğrulama kanıtı sınırlıdır: MCR-C'de yayınlanmış veri 5 iyileştiren (3 konum, tek laboratuvar) ve 7 tekli ölü varyanttan ibarettir; benchmark'ta hazır skor şansın üstündedir, öğrenen katmanın katkısı gösterilememiştir. Sonuçlar ilk tur ölçümüyle sınanmalıdır.
- **Bilgi · PLM_LEAKAGE_POSSIBLE:** Dil modelleri ön eğitimde bu enzim ailesini görmüş olabilir; yayınlanmış varyantlarla uyum bu nedenle kanıt sayılmaz.
- **Bilgi · ESM1V_SINGLE_MODEL:** ESM-1v için tek kontrol noktası (seed 1) kullanıldı; yayınlardaki 5'li topluluk değildir.
- **Bilgi · SAPROT_STRUCTURE_SOURCE:** SaProt için yapı kaynağı: AlphaFold DB (tam boy); ProteinGym her hedefin kendi AF2 modelini kullanır, bu fark bazı küçük alanlarda skoru değiştirebilir.
- **Bilgi · ZS4_EVIDENCE_ONLY:** ProteinMPNN sütunları (mpnn_llr, zs4_score, zs4_rank) ek kanıt; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı. Benchmark'ta ZS4 yalnız ProteinGym'de (ağırlıkla kararlılık) hazır skoru geçti; aktivitede ve EnzyArena'da gösterilemedi. Varsayılan sıralama ve seçim hazır skordur, değişmedi.

## Seçilen liste (ilk tur)

| Kol | Sıra | Varyant | Konum | Kol sırası | Gerekçe |
|---|---|---|---|---|---|
| zs_rank | 1 | F754E | 754 | 1.0 | zs_rank sırası 1 |
| zs_rank | 2 | S550M | 550 | 2.0 | zs_rank sırası 2 |
| zs_rank | 3 | T659R | 659 | 3.0 | zs_rank sırası 3 |
| zs_rank | 4 | F689A | 689 | 5.0 | zs_rank sırası 5 |
| zs_rank | 5 | F689Q | 689 | 6.0 | zs_rank sırası 6 |
| zs_rank | 6 | P1058A | 1058 | 7.0 | zs_rank sırası 7 |
| zs_rank | 7 | F689E | 689 | 8.0 | zs_rank sırası 8 |
| zs_rank | 8 | M1034E | 1034 | 9.0 | zs_rank sırası 9 |
| stab | 1 | K701R | 701 | 1.0 | stab sırası 1 |
| stab | 2 | E622A | 622 | 2.0 | stab sırası 2 |
| stab | 3 | S618A | 618 | 3.0 | stab sırası 3 |
| stab | 4 | G683R | 683 | 4.0 | stab sırası 4 |
| stab | 5 | S655A | 655 | 5.0 | stab sırası 5 |
| stab | 6 | K708R | 708 | 6.0 | stab sırası 6 |
| stab | 7 | K707R | 707 | 7.0 | stab sırası 7 |
| stab | 8 | K701L | 701 | 8.0 | stab sırası 8 |
| random | 1 | G668M | 668 | 12125.0 | hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için) |
| random | 2 | G668L | 668 | 12276.0 | hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için) |
| random | 3 | A614H | 614 | 8460.0 | hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için) |
| random | 4 | A929W | 929 | 11038.0 | hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için) |
| random | 5 | D903N | 903 | 8083.5 | hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için) |
| random | 6 | L975W | 975 | 9250.0 | hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için) |
| control_pos | 1 | N940V | 940 | 220.0 | pozitif kontrol (literatürde iyileştirici) |
| control_pos | 2 | K1106R | 1106 | 110.0 | pozitif kontrol (literatürde iyileştirici) |
| control_pos | 3 | S1114R | 1114 | 678.0 | pozitif kontrol (literatürde iyileştirici) |
| control_neg | 1 | R773A | 773 | 1339.5 | ölü/negatif kontrol |

## Yöntem özeti

- Hazır skor: SaProt, ESM-2 (650M) ve ESM-1v (tek model) log-olabilirlik oranlarının panel içi sıra toplamı.
- Kararlılık kolu: yalnız ProteinGym kararlılık deneyleriyle eğitilmiş model (protokol v6.1).
- Mekanizma özellikleri (protokol v6.0): aktif/bağlanma bölgesi uzaklığı, çözücüye açıklık, yük değişimi, perdelenmiş Coulomb.
- Ölçüt: laboratuvar sorusundan türetilmiş 'ilk k içinde WT'den iyi en az bir varyant'; ayrıntı: ölçek çalışması protokolleri.

## Ek kanıt (ZS4)

- variants.csv'deki `mpnn_llr`, `zs4_score`, `zs4_rank` sütunları ProteinMPNN (resmi kod, v_48_020) ile üretildi: ek kanıt; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı.
- Seçim ve varsayılan sıralama hazır skordur; bu sütunlar seçimi değiştirmedi.

## Mühür

Bu iş henüz mühürlenmedi. Ölçümden önce mühürleyin.
