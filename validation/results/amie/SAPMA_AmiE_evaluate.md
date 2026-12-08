# SAPMA_AmiE_evaluate: değerlendirme adımı (adım 2) kayıt notu

Tarih: 2026-12-08. Kapsam: kilitli analizin uygulanması (`work\evaluate_amie_locked.py`, hafif ortam, GPU yok). Çıktılar: `RESULTS_AmiE.json`, `RESULTS_AmiE.md`. Kilit dosyasına dokunulmadı; SHA-256 betik başında doğrulanıyor (8fccb8b3f5c6fc1450bb4580feb1dd761f21ef4c8936250de7ae91f1d84a37ef, eşleşti). `mcrc_repo` (85a0cd7) git status temiz.

## Kilitten sapma

Eşik, k, iyileştirici tanımı, varyant kümesi, beraberlik kuralı, Holm ailesi, karar sözlüğü ve taban çizgilerinde sapma yoktur. Sonuç görüldükten sonra hiçbir şey değiştirilmedi. Betik iki kez çalıştırıldı; ikinci çalıştırma yalnız betimsel bir çıktı satırı ekledi (ilk 26 içindeki iyileştirici varyantların farklı konum sayısı); sayısal sonuçlar aynıdır.

## Görülmüş dosya kaydı

Skorlama bitene kadar ve değerlendirme boyunca kilit bölüm 4'te adı geçen eski panel/sonuç tablolarının, ProteinGym `zs_scores` klasörünün, `zs_spearman_*.csv` ve `sup_spearman_dms_level.csv` dosyalarının İÇERİĞİ açılmadı. Hesaplamadan sonra yalnız dosya varlığı sorgulandı (içerik okunmadı): kilit bölüm 4'te adı geçen on dosyanın hepsi diskte VAR (C_panel_PG.csv, pg_panel.csv, P_paneller.csv, b1_mask.csv, B_paneller.csv, validation_gpucb.json, pg_proxy_cells_A.csv, L1_A_rows.csv, L1_B_rows.csv, p0_yerel_c_pg_paneller.csv) ve ProteinGym `zs_scores` klasöründe `AMIE_PSEAE_Wrenbeck_2017.csv` dosyası vardır. Bu, kilit bölüm 4'e göre yalnız IB etiketini "IB: önceden skorlanmış olası" olarak tutar; IB için "sonuç önceden görülmüştü" etiketi, bu oturumda bu dosyalara bakılmadığı için, kullanılmamıştır. Hiçbir sonuç, eşik veya ölçüt bu dosyalara göre ayarlanmadı.

## Uygulama ayrıntıları (sonuç görülmeden verilmiş kararlar)

* Konum-bootstrap: 341 konum yerine koymalı çekilir, 2000 tekrar, `numpy.random.default_rng(crc32("ISEF2|AmiE|konum_bootstrap|2026-12-08"))`; aynı çekim matrisi tüm substrat ve yöntemlerde kullanıldı. Çekilen konumların tüm varyantları (çekim sayısı kadar kopya) alınır; skor değerleri (alt küme içi sıralar) sabit tutulur, AUROC ve Spearman sıraları her tekrarda yeniden alınır. GA = yüzdelik %2,5 ve %97,5. Kilit "AUROC ve Spearman için" dediğinden birincil ölçüler (tüm yöntemler) ve U alt kümesindeki AUROC için GA hesaplandı; diğer duyarlılık kümeleri için GA hesaplanmadı (kilit istemiyor).
* Spearman "alt sınırın üstünde": ζ > ζ_LB (ACT -1,3; PR -0,8; IB -0,6), kesin büyüktür; n = 3.887 / 3.031 / 4.769.
* Beraberlik kuralı kilit bölüm 5'teki gibi: bulunan = beraberlik üzerinden beklenen isabet, p = tam hipergeometrik karışım. zs_rank için ilk-26 ve ilk-%1 sınırında beraberlik yoktur (tek eleman); BLOSUM62 için sınır 70'lik bir beraberlik grubunu keser. AUROC'ta beraberlik ortalama sıra. Beraberlik etiketle ya da başka skorla kırılmadı.
* Alt kümeler (D0, D2, DR aynı varyant kümesinde farklı etiket; U, E, O alt küme) etiket tablosundan (`AmiE_labels_long.csv`: terminal, enzyarena_own, reliable_reads) bağımsız kurulup kilit bölüm 3.5 ve 8'deki n ve K ile eşleştirildi (hepsi eşleşti; varsayım denetimi betikte assert). Skorlama dosyasındaki U, E, O sütunları `1 = o özelliğe sahip` anlamındadır (U = uç bölgede, E = EnzyArena örneğinde, O = okuma güvenilir); alt kümeler bunların tersi (U ve E için 0) ve O için 1 ile seçilir. Bu sütunlar etiket tablosuyla tutarlıdır.
* Her alt kümede zs_rank ve tek-model sıraları küme içinde yeniden hesaplandı (`rankdata` ortalama sıra); tam küme için dosyadaki zs_rank betikte yeniden hesaplanan değerle birebir aynıdır (maksimum mutlak fark 0).
* Karar etiketi betikte kilit bölüm 7 sözlüğüyle koddan üretilir; etiket el ile yazılmadı.
* Güç tablosu betikte yeniden hesaplandı. Tek fark: IB için gerçek EF = 3 gücü yeniden hesapta 0,58 çıktı; kilit tablosunda 0,59 yazıyor (yuvarlama/hesap biçimi farkı, en az isabet ve EF eşikleri aynı). Kilit metni değiştirilmedi; RESULTS_AmiE.md güç metninde kilidin değerleri, yanındaki tabloda yeniden hesaplanan değerler verilir.

## Sonuç özeti (ayrıntı `RESULTS_AmiE.md`)

* Karar etiketi (sabit sözlük, madde 1): "uyumlu, iki yeni etiketli okumada". ACT ve PR geçti, IB geçmedi.
* ACT: ilk 26'da 10 iyileştirici (beklenen 0,364), EF26 27,5, ham p 7,55e-13, Holm p 2,26e-12. PR: 6 (beklenen 0,496), EF26 12,1, ham p 7,16e-6, Holm p 1,43e-5. IB: 4 (beklenen 2,016), EF26 1,98, ham p 0,138, Holm p 0,138; EF26 eşiği (1,5) sağlanır ama Holm p sağlanmaz, geçmedi.
* Dikkat: ACT ve PR ilk 26'sındaki isabetler 7 ve 5 farklı konumda (ilk 26 toplam 14 farklı konum); hipergeometrik p bu kümelenmeyi hesaba katmaz (kilit bölüm 9). ACT ve PR aynı enzimin ilişkili iki okumasıdır (r = 0,83), bağımsız kanıt birimi iki'den fazla değildir; sonuç tek enzimdir.
* Uç-dışı duyarlılık (U) sonucu bozmaz: ACT 9 / 0,161 (EF26 56,0), PR 6 / 0,330 (EF26 18,2), IB 4 / 1,457 (EF26 2,75, ham p 0,0546); AUROC U: 0,845 / 0,839 / 0,668. zs_rank ilk 26'sında uçta 4 varyant (konum 331 ve 339), rastgele beklenti yaklaşık 2,6.
* Betimsel olarak zs_rank tek-model sıralarından ACT ve PR'de yukarıdadır; ESM-1v ACT ve PR'de ilk-26 sayısında zs_rank'e yakındır. BLOSUM62 rastgele düzeyindedir (EF26 1,0 ve 1,5, p > 0,5). Taban çizgilerine karşı çıkarımsal test yapılmadı.
