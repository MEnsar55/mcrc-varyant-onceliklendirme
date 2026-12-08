# SAPMA_AmiE_score: skorlama adımı (adım 1) kayıt notu

Tarih: 2026-12-08. Kapsam: yalnız skorlama; etiket-skor istatistiği (zenginleşme, AUROC, Spearman vb.) hesaplanmadı. Kilit dosyasına dokunulmadı; SHA-256 çalışma başında doğrulandı (8fccb8b3f5c6fc1450bb4580feb1dd761f21ef4c8936250de7ae91f1d84a37ef, eşleşti).

## Kilitten sapma

Kilidin ölçütlerinden (eşik, k, iyileştirici tanımı, varyant kümesi, beraberlik kuralı, Holm ailesi, karar sözlüğü, boru hattı) sapma yoktur.

## Görülmüş dosya kaydı

Bölüm 4'te adı geçen eski panel/sonuç tablolarına, ProteinGym `zs_scores` klasörüne, `zs_spearman_*.csv` ve `sup_spearman_dms_level.csv` dosyalarına bu adımda bakılmadı; EnzyArena model skor sütunları açılmadı. IB için "sonuç önceden görülmüştü" etiketi gerekmez.

## Uygulama ayrıntıları ve karar noktaları (sonuç görülmeden, skor-bağımsız)

* Betik: `scripts\S1_score.py`; günlük `work\S1_score.log`, çıktı `work\S1_run.out`, özet `work\S1_summary.json`. Çalıştırma ortamı: feas_esm venv, `-I`, ortam değişkenleri görev metnindeki gibi. GPU kilidi `D:\ISEF2\_scratch\gpu_valid.lock` altında alındı ve serbest bırakıldı; serbest sanal bellek 14,3 GB (eşik 9 GB), hostta bellek hatası olmadı, yeniden deneme gerekmedi.
* `mcrc_repo` (85a0cd7) `git status` temiz; kod değiştirilmedi.
* Girdi: UniProt P11436 tam 346 aa dizisi (`data_ref\P11436.fasta`), bölge [1,346], ofset 0, `structure.source = alphafold`. AlphaFold yapısı (AF-P11436-F1) aracın kendi `fetch_af` işleviyle indirildi (`work\data\af\P11436.pdb`, 224.612 B, sha256 d12bf1f95d0d85280778f8dffbd44f1e7c55cff58627c1ea4d099517466047bb; VERI_NOTU'daki curl 403 sorunu aracın tarayıcı kimlikli indirmesinde yaşanmadı). UniProt kaydı aracın kendi önbellek yoluyla (`work\cache\uniprot_P11436.json`) alındı. Ortalama pLDDT 98,06 (kilit: 98,06). Aktif bölge kalıntısı sayısı (G_mech için) 3; skoru etkilemez.
* `build_variant_table` 346 x 19 = 6.574 varyantın tamamı için bir kez çalıştırıldı (92,9 s); birleşim kümesi (6.416 varyant) bundan alındı. Tam tablo `work\AmiE_full_variant_table.csv` (etiket içermez). Birleşim varyantları 6.416/6.416 konum, WT ve mutant harfi açısından aracın tablosuyla uyumlu (numaralama kapısı geçti); WT harfleri UniProt ile 341/341 aynı.
* `zs_rank`: her substratın kendi ölçüm kümesinde `models.zs_rank_score` ile (üç `rankdata` toplamı, ortalama sıra) hesaplandı ve elle aynı formülle çapraz denetlendi (aynı). Beraberlikler (ortalama sıra nedeniyle yarım tamsayılar) değiştirilmeden bırakıldı; beraberlik kuralı değerlendirme adımında uygulanacak. Tek-model sıraları dosyaya yazılmadı; LLR sütunlarından ilgili alt kümede hesaplanır.
* BLOSUM62: `Bio.Align.substitution_matrices.load('BLOSUM62')[wt][mt]`; aracın tablosundaki `blosum62` sütunuyla 0 uyuşmazlık.
* İyileştirici bayrakları (good_primary, good_D0, good_D2, good_DR) etiket tablosundaki bayraklarla bağımsız yeniden hesaplanıp 3 substratta da birebir eşleşti; K: ACT 88/306/15/76, PR 120/328/47/104, IB 483/1.394/142/424 (kilit bölüm 3.5 ile aynı).
* Alt küme bayrakları sütun adlarıyla: `U` = 1 ise uç bölge (konum 1-15 ve 323-341), `E` = 1 ise o substratın EnzyArena 100'lük örneğinde, `O` = 1 ise seçilim öncesi okuma >= yarı-medyan (63/49/31). Bayrak sayıları: ACT U 623, E 100, O 4.350; PR U 621, E 100, O 4.632; IB U 607, E 100, O 4.494 (kilit ile aynı).
* `good_*` ve diğer etiket sütunları yalnız `scores\` dosyalarındadır; etiketsiz LLR tablosu (`work\AmiE_LLR_labelfree.csv`, 6.416 satır: variant, position, wt, mt, sap_llr, esm2_llr, esm1v_llr, plddt, blosum62) zeta ya da türevi sütun içermez.
* `plddt` sütunu aracın varsayılan pLDDT < 70 maskesiyle ilgili özelliğin ham pLDDT değeridir; zs_rank'e girmez, filtre uygulanmadı.

## Sağlık denetimi (yalnız satır sayısı ve sıra tutarlılığı)

Satır sayıları ACT 6.289, PR 6.291, IB 6.228 (kilit 3.5); her dosyada 341 konum, NaN yok (unsel_reads hariç tüm sütunlar tam). zs_rank aralıkları ACT 61-18.856, PR 62-18.862, IB 73-18.673 (beklenen üst sınır 3n); zs_rank ile tek-model sıraları arasındaki Pearson r yaklaşık 0,86-0,91 (etiket içermeyen sıra tutarlılığı).

## Kaynak kullanımı

Toplam çalışma süresi 94,2 s (model hesabı 92,9 s); işlem tepe çalışma kümesi 5,22 GB, tepe sayfa dosyası kullanımı 12,05 GB. GPU/bellek hatası ya da çökme olmadı.

## Dosya özetleri (SHA-256)

* `scores\AmiE_scores_ACT.csv`: e93bd184af3ce452896bb50ac7ebae2e32733a11f5db72c5ddaf60388dbd6644
* `scores\AmiE_scores_PR.csv`: 1ad052dfa3ed9f513733357959aaf5a5a466d937f0231fffdef24c990486fac5
* `scores\AmiE_scores_IB.csv`: 6a223c315e47b4445c7353d0658266facb3d4c18f95ccbde7de8d57ffa0f1944
* `work\AmiE_LLR_labelfree.csv`: 9a42218cb5f10a09b5040ebe57f15500d2e9412c3832b0ae5bbcbdc89711cfd7
* `work\AmiE_full_variant_table.csv`: 70e67a7168ef3da05544f08db1a7765089111cc0b7a66e1481f01e65886a9cf9

Not: bu dosyalar iç analiz içindir; ham veya etiket içeren türetilmiş tablolar depo dışına verilmez (kilit bölüm 9, lisans).
