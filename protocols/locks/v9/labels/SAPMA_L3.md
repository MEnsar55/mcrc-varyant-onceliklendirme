# SAPMA_L3: KRITERLER_L3_2026-12-08.md'den sapmalar ve notlar

KRITERLER_L3_2026-12-08.md dondurulduktan sonra değiştirilmedi (özeti `KRITERLER_L3_2026-12-08.sha256` ile doğrulandı: OK).

1. Etkin küme sayısı (kod hatası, karar etkilemez). `s03_eval.py` özet tablosunda `m_cluster` sütunu, AUROC ve ilk-%10 isabeti için ölçütü tanımsız (NaN) olan kümeleri de saydı; bu yüzden bu iki ölçütte m ve MDE olduğundan küçük/büyük görünüyordu (örnek: AILE3 AUROC'ta 19 yazıyor, etkin 6). Dondurulmuş betik değiştirilmedi; NaN'sız yeniden hesap `s04_post.py` ile `L3_ozet_etkin_m.csv` içine yazıldı. Birincil son nokta (ΔSpearman) için etkilenme: yalnız AILE4'te bir panelde Spearman tanımsızdı (etkin m = 76; s03'te 77); karar değişmedi (ΔSpearman F1 -0,011 her iki hesapta).
2. Kuralın üyelik taslağı. Bölüm 1'de KRITERLER'de yazıldığı gibi: motif kuralı etiketsiz dizi-düzeyi inceleme sonrası (konum sınırı, genişletilmiş motif) düzeltildi; bu KRITERLER yazılmadan önce yapıldı, sapma değildir, yalnız kayıt için tekrarlanır.
3. Karar sonrası keşif hesapları (kararı değiştirmez, ayrı etiketli): `s04_post.py` (etkin m, küme baskınlığı, güç, küme başına Δ), `s05_pg_inventory.py` (ProteinGym hedef dizilerinde aile kuralı, etiketsiz), `s06_zs_check.py` (zs yeniden hesabı ile depodaki zs_rank uyumu, etiketsiz).
4. GOase etiketleri AÇILMADI: KRITERLER bölüm 8'deki başarı koşulu hiçbir (aile, yöntem) için sağlanmadı.
5. Ssal-KRED puanlaması (GPU, kilit dizini alındı ve bırakıldı) etiket kullanmadı; yapı için AlphaFold DB'den Q9UUN9 dosyası indirildi (küçük).
