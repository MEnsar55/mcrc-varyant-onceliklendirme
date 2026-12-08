# HAZIRLIK_NOTU: taze enzim doğrulaması (SHP2 birincil, TEV ikincil ve iç kullanım) için skorlama ve değerlendirme adımlarının girdileri

Tarih: 2026-12-08. Okuyucu: bir sonraki adımı (skorlama, sonra değerlendirme) yürütecek ekip üyesi ya da ajan. Bu not kilidin parçası değildir; kilit `KRITERLER_FRESH_2026-12-08.md` dosyasıdır (SHA-256 5c100c3df7b3f485e086f323030f217730aa1daf961f7f641e54583e132050d5, `KRITERLER_FRESH_2026-12-08.sha256`, yazıldığı an 2026-12-08T08:47:57+03:00). Not ile kilit çelişirse kilit geçerlidir. Bu hazırlık aşamasında hiçbir model skoru, hiçbir LLR ve hiçbir etiket-skor istatistiği hesaplanmadı; MCR-C etiketlerine dokunulmadı; mevcut belgeler ve dondurulmuş kod (`D:\ISEF2\mcrc_repo`, commit 85a0cd7, `git status` temiz) değiştirilmedi. Hiçbir şey GitHub'a gönderilmedi. Hiçbir çıktı yarışma raporu metni değildir.

## 1. Ne hazır, ne yok

Hazır: kilit, etiket havuz tabloları (etiketli, iç kullanım) ve etiketsiz varyant listeleri, skor-bağımsız sayımlar, yapı dosyaları ve model öncesi yapı adımlarının denemesi, G_mech ön-koşusu.
Yok (bir sonraki adımların işi): skorlama betiği, değerlendirme betikleri, simülasyon sarmalayıcısı, testler, SAPMA dosyaları.

## 2. Dosya yolları

Kök: `D:\ISEF2\Plan\Plan_v10\fresh\`.

| amaç | yol |
|---|---|
| Kilit ve özeti | `KRITERLER_FRESH_2026-12-08.md`, `KRITERLER_FRESH_2026-12-08.sha256` |
| Skor-bağımsız sayımlar | `hazirlik_sayimlar.json` (sha256 403330292cc7174997dd72f0b34432b3a72e9b1229becb65a12b15a47d04da56) |
| SHP2 etiketli havuz FL (iç kullanım) | `etiket\SHP2_FL_havuz.csv` |
| SHP2 etiketli havuz PTP (iç kullanım) | `etiket\SHP2_PTP_havuz.csv` |
| TEV etiketli havuz, bölge 1-221 (İÇ KULLANIM, dışa açılamaz) | `etiket\TEV_havuz_1_221.csv`; tam 236 konum: `etiket\TEV_havuz_tam.csv` |
| ETİKETSİZ varyant listeleri (skorlama adımında yalnız bunlar kullanılır) | `etiket\SHP2_FL_varyant_listesi.csv`, `etiket\SHP2_PTP_varyant_listesi.csv`, `etiket\TEV_varyant_listesi_1_221.csv` |
| Yapılar | `yapi\AF_Q06124\AF-Q06124-F1-model.pdb` (sha256 e9a415cf...debc, sürüm 6), `yapi\PDB_1LVM\1LVM.pdb`, `yapi\TEV_1LVM_A_sahte_plddt.pdb`, `yapi\UNIPROT_Q06124\Q06124.json` |
| Yapı denetim çıktıları | `yapi\yapi_kontrol.json`, `yapi\yapi_hazirla.json`, `yapi\mech_deneme.json` (kilit sonrası eklendi; kilidin kuralını etkilemez, yalnız G_mech adımının çalıştığını gösterir) |
| Model öncesi deneme çalışma klasörü (silinebilir) | `yapi\work_deneme\` |
| SHP2 dizisi | `D:\ISEF2\Plan\Plan_v10\newenz\_seen_check\Q06124.fasta` (593 aa) |
| TEV veri WT dizisi (236 aa, `*` ile biter) | `D:\ISEF2\Plan\Plan_v10\newenz\TEV_GROQseq\WT_from_dataset.fasta` |
| Ham etiket tabloları | `newenz\SHP2_DMS\SHP2_FL_cSrcKD_enrichment_clean.csv`, `SHP2_PTP_vSrcFL_enrichment_clean.csv`; `newenz\TEV_GROQseq\data\TEV_Pilot_SSVL_EP_output_v1.1.csv` |
| Hazırlık kodu | `D:\ISEF2\mcrc_v10\fresh_etiket_sayimlari.py`, `fresh_varyant_listeleri.py`, `fresh_yapi_kontrol.py`, `fresh_yapi_hazirla.py`, `fresh_mech_deneme.py` |
| H4 simülasyon kodu (değiştirilmeden içe aktarılacak) | `D:\ISEF2\mcrc_v10\sim_h4.py` (sha256 63858377d469e982fb85301ffac0aa88842c12ca38de456de286adc07d7415b8) |
| Önerilen çıktı klasörleri (henüz yok) | `fresh\skorlar\`, `fresh\sonuc\`, `fresh\SAPMA_FRESH_skor.md`, `fresh\SAPMA_FRESH_degerlendirme.md` |

Etiketli dosyalar iç kullanımdır: SHP2 makalesi CC BY-NC-ND 4.0 (türetilmiş tabloyu dağıtmayın), TEV Align Veri Kullanım Anlaşması altındadır (dağıtmayın, GitHub'a koymayın, dış belgede kullanmayın). Bu dosyalar bu sürümde zaten tek makinede ve bu klasörde kalır.

## 3. Sütun tanımları

`etiket\SHP2_FL_havuz.csv` ve `SHP2_PTP_havuz.csv` (satır = bir missense ikame): `variant` (ör. M1K; WT harfi + UniProt konumu + mutant harfi), `position`, `wt`, `mt`, `enrichment` (ortalama zenginleşme; 0 = WT), `enrichment_sd` (tekrarlar arası standart sapma), `reps` (tekrar sayısı), `lb` (= enrichment - 2 x sd / karekök(reps)), `imp_strict` (KARAR: reps >= 2 ve lb > 0,15), `imp_raw` (enrichment > 0,15), `imp_strong` (enrichment > 0,30), `tol_lab` (enrichment >= -0,05 ve imp_raw = 0).

`etiket\TEV_havuz_1_221.csv` ve `TEV_havuz_tam.csv`: `variant` (ör. A169C), `position` (veri numaralaması, 1 = G; PDB 1LVM zincir A numarasıyla aynı; UniProt P04517 poliprotein numarası = position + 2037), `wt`, `mt`, `library_type` (SSVL ya da EP), `log_dhfr_S12`, `log_ec50_prot_Sal10`, `log_ec50_prot_Sal25` (log10; KÜÇÜK değer = YÜKSEK etkinlik), `log_ec50_prot_Sal25_err`, `delta_Sal25` (= kütüphanesine göre WT satırı - varyant; büyük = iyi), `imp2x_Sal25` (KARAR: delta >= 0,3010), `imp2x_z3_Sal25` (betimsel, hata-dahil), `imp2x_S12`, `imp2x_Sal10` (betimsel), `tol_lab` (delta > -0,3010 ve imp2x_Sal25 = 0), `total_counts`.

`etiket\*_varyant_listesi*.csv`: `variant`, `position`, `wt`, `mt` (etiket yok). Değerlendirme havuzunun tanımıdır (kilitteki bölüm 3).

Beklenen skor tablosu (skorlama adımı üretir, `AmiE_LLR_labelfree.csv` ile aynı biçim): `variant`, `position`, `wt`, `mt`, `sap_llr`, `esm2_llr`, `esm1v_llr`, `plddt`, `blosum62` (BLOSUM62 `Bio.Align.substitution_matrices` ile; aracın tablosundaki sütunla uyuşmazlık 0 olmalı). Olası TÜM 19 ikame hesaplanır (SHP2 FL 593 x 19 = 11.267, TEV 221 x 19 = 4.199, SHP2 PTP-izole 289 x 19 = 5.491); havuzdaki varyantlar sonradan seçilir; zs_rank değerlendirmede, havuz içinde yeniden sıralanarak hesaplanır.

## 4. Skor-bağımsız sayımlar (özet; ayrıntı kilit bölüm 3 ve `hazirlik_sayimlar.json`)

* SHP2 FL: n = 10.899, 593 konum, KARAR K = 492 (107 konum, ters Simpson 48,1, ICC 0,49, tasarım etkisi 9,6), ham K = 656 (145 konum), güçlü K = 148 (29 konum), taban oranı 0,0451, rastgele ilk-26 beklentisi 1,17, n = 1 varyant 90 (ham iyileştirici 3). `tol_lab` = 7.307.
* SHP2 PTP: n = 5.282, 289 konum, KARAR K = 277 (66 konum), ham 334, güçlü 154, `tol_lab` = 2.448. FL ile ortak 5.240 varyant, etiket-etiket Spearman 0,44.
* TEV (Sal25, `imp2x`, bölge 1-221): n = 3.664, 221 konum, K = 29 (15 konum; konum 49: 8, 177: 4), beklenti 0,206, `tol_lab` = 1.051. Hata-dahil sıkı K = 7. 222-236'da 241 varyant (1 iyileştirici) dışlanır. N1 raporundaki 3.937 sayısı 32 durdurma tekilini içeriyordu; doğru missense sayısı 3.905 (tam 236 konum), 3.664 (bölge 1-221).
* Güç eşikleri (kilit 6.5 ve 8): SHP2 T1 p < 0,05 için 4 isabet, Holm'daki en küçük p için 5; kümelenmeli null altında 5 ile 6. TEV T1 için 2 (kümelenmeli null: 2 ve 3). AUROC: SHP2'de kümelenmeyle en küçük tespit edilebilir 0,615, TEV'de 0,776.

## 5. Yapı planı

### 5.1 SHP2 (UniProt Q06124, 593 aa; ofset 0)

* Spec: `{"sequence": <593 aa>, "uniprot": "Q06124", "region": [1, 593], "structure": {"source": "alphafold", "path": None}, "site": {"active": [], "binding": []}}`.
* AF dosyasını ağ kullanmadan yerleştirin: `<MCRC_WORK_ROOT>\data\af\Q06124.pdb` (fetch_af dosya var ve > 5000 bayt ise indirmez) = `yapi\AF_Q06124\AF-Q06124-F1-model.pdb`. UniProt kaydını da `<MCRC_CACHE_DIR>\uniprot_Q06124.json` olarak yerleştirin (= `yapi\UNIPROT_Q06124\Q06124.json`). Her ikisinin SHA-256 değeri kilitle aynı olmalıdır.
* Ortam değişkenleri, `mcrc_tool` İÇE AKTARILMADAN ÖNCE: `MCRC_WORK_ROOT`, `MCRC_CACHE_DIR`, `MCRC_JOBS_DIR` = `fresh\skorlar\work\...` altı (aksi halde araç dondurulmuş deponun `work`, `cache`, `jobs` klasörlerine yazar). `sys.dont_write_bytecode = True`. Python: `D:\ISEF2\_scratch\feas_esm\venv\Scripts\python.exe -I`, `PYTHONIOENCODING=utf-8`, `TEMP`/`TMP` = `D:\ISEF2\_scratch\tmp`.
* Model öncesi denemede: `map_positions` tam eşleme (uyuşmazlık 0), 593 kalıntı, ortalama pLDDT 85,94, pLDDT < 70 olan 88 kalıntı, 3Di uzunluğu 593. ESM sınırı 1.022 aa (uygun). G_mech: UniProt aktif bölge 459, bağlanma 9 konum, çalışıyor.
* PTP-izole duyarlılık (betimsel): aynı spec, `"region": [243, 531]`; kesit 289 aa, 12 kalıntı pLDDT < 70. Ayrı bir çalışma klasörü kullanın (domain_structure.pdb üzerine yazılmasın).
* AlphaFold modeli kapalı (otoinhibe) durumla uyumludur (D61-C459 CA 8,4 Å, N-SH2/PTP arasında 49 CA çifti < 8 Å); başka konformasyon denenmez.

### 5.2 TEV (veri WT 236 aa; skorlanan bölge [1, 221])

* Yapı: PDB 1LVM zincir A. Dönüştürülmüş dosya hazır: `yapi\TEV_1LVM_A_sahte_plddt.pdb` (229 kalıntı: etiket -8..0 ve 1-221; yalnız zincir A, yalnız standart kalıntılar, B-faktörü = 100 yani sahte pLDDT). Dönüştürme kodu `fresh_yapi_hazirla.py` içindedir.
* Spec: `{"sequence": <veri WT'sinin ilk 221 harfi>, "uniprot": None, "region": [1, 221], "structure": {"source": "upload", "path": "<...>\\TEV_1LVM_A_sahte_plddt.pdb"}, "site": {"active": [], "binding": []}}`. `uniprot` verilmez; UniProt numarası veri numarasından 2037 kayıktır, aktif bölge eşlemesi yanlış olurdu ve zs_rank etkilenmez.
* Harf uyuşmazlığı (yalnız konum 219: yapıda D, veri WT'sinde V) için `features.load_struct` sarmalayıcısı `Dis_Dogrulama\work\A_score.py` ile aynı kalıptır; yapıdan gelen kalıntı harfleri veri WT harfleriyle değiştirilir:

```python
_orig = features.load_struct
def load_struct_parent(path):
    st = _orig(path)
    if st['aa'] != seq221:
        assert len(st['aa']) == len(seq221)
        st['aa'] = seq221          # yalnız konum 219 farklıdır; sayıyı günlüğe yazın
    return st
features.load_struct = load_struct_parent
```

* Model öncesi denemede: `map_positions` tam eşleme, 221 / 221 konum yapıda, kesit uzunluğu 221, uyuşmazlık sarmalayıcı sonrası 0, 3Di uzunluğu 221, pLDDT >= 70 olan 221 kalıntı (sahte pLDDT). G_mech: çalışıyor (221 / 221 geçerli).
* Neden [1, 221] ve neden tam 236 değil: tam 236 aa dizisi `map_positions` kimlik eşiğinde (0,95) takılır (1LVM'de 222-236 çözünmemiş; kimlik 0,93) ve `get_structure`/`features` "Seçilen bölgenin bir kısmı yapıda yok" der. Çözüm yapı jetonu uydurmak değil, bölgeyi 221'e indirmektir; 222-236 değerlendirme havuzundan çıkar.
* Elenen yapılar: 1LVB (SeMet nedeniyle `load_af` KeyError, 8-221, altı iç boşluk, C151A), 1Q31 (C151A, 4-222 + 235-242, C ucu farklı). AF/ColabFold modeli üretilmedi ve üretilmeyecek (yedek yapı yok).
* Sahte pLDDT'nin nedeni: kristal B-faktörleri ~ 20-45 olduğundan araç varsayılanında (pLDDT < 70 için '#') tüm yapı jetonları maskelenir ve SaProt yapısız çalışırdı. Dönüştürülmüş dosyada B = 100 olduğundan hiçbir jeton maskelenmez. Bu kilitte yazılıdır.

### 5.3 Aygıt ve sarmalayıcı (dondurulmuş kod `device="cuda"` varsayılanlı)

`features._saprot` içinde `.to("cuda")` sabit; `features.load_model` ve `features.masked_logprobs` varsayılan `device="cuda"`. GPU kullanılacaksa sarmalayıcı gerekmez (keşifle aynı yol, float16). CPU kullanılacaksa, `features` modülü içindeki adlar yeniden bağlanır (dondurulmuş dosya değişmez):

```python
import functools, torch
from mcrc.esm_score import load_model as _lm, masked_logprobs as _ml
from mcrc.structure import saprot_logprobs
from transformers import AutoTokenizer, EsmForMaskedLM
from scale.common import SAPROT
features.load_model = functools.partial(_lm, device="cpu")
features.masked_logprobs = functools.partial(_ml, device="cpu")
def _saprot_cpu(st, need):
    tk = AutoTokenizer.from_pretrained(SAPROT); sm = EsmForMaskedLM.from_pretrained(SAPROT, dtype=torch.float32).eval()
    lps = saprot_logprobs(st["aa"], st["di"], st["pl"], need, tk, sm, device="cpu"); del sm; return lps
features._saprot = _saprot_cpu
```

`features._free` içindeki `torch.cuda.empty_cache()` CPU'da zararsızdır. Kural (kilit 5.3): SHP2 ve TEV aynı yolla skorlanır; hangi yol kullanıldıysa `SAPMA_FRESH_skor.md` içinde yazılır. CPU fp32 ile keşifteki GPU fp16 arasında küçük sayısal fark olabilir; isteğe bağlı bir kontrol (kilit dışı, yalnız rapor): AmiE'nin LLR tablosundan 10 konum seçip aynı konumları CPU yolunda yeniden hesaplamak ve LLR farklarını yazmak.

## 6. Skorlama adımı (adım 1): sıra ve kapılar

1. Çalışma başında: kilit SHA-256 doğrula (`sha256sum -c`), girdi SHA-256'larını (kilit bölüm 15) doğrula, `git -C D:\ISEF2\mcrc_repo status --short` boş olmalı, serbest sanal bellek >= 9 GB (AmiE betiğindeki `free_vm_gb` kalıbı), disk >= 3 GB.
2. ETİKET DOSYALARI AÇILMAZ (`etiket\*havuz*.csv`, `TEV_havuz_*`). Yalnız `*_varyant_listesi*.csv` ve dizi/yapı dosyaları okunur.
3. SHP2 FL: spec, `build_variant_table` bir kez (11.267 varyant); kapılar: satır sayısı 593 x 19, numaralama (`position_tool` = `position`, `wt`/`mt` uyumu), WT harfleri UniProt ile 593 / 593, havuz listesindeki 10.899 varyantın tamamı tabloda, ortalama pLDDT 85,94.
4. TEV: spec ve sarmalayıcı, bir kez (4.199 varyant); kapılar: 221 x 19, havuz listesindeki 3.664 varyantın tamamı tabloda, WT harfi uyumu 221 / 221 (konum 219'da V), harf değiştirme sayısı günlükte 1.
5. SHP2 PTP-izole (betimsel): spec bölge [243, 531] (5.491 varyant; havuz listesindeki 5.282 varyantın tamamı tabloda).
6. Çıktılar: `skorlar\SHP2_FL_LLR_etiketsiz.csv`, `skorlar\TEV_LLR_etiketsiz.csv`, `skorlar\SHP2_PTP_izole_LLR_etiketsiz.csv` (sütunlar bölüm 3), meta JSON'ları, günlük, SHA-256'lar; aygıt, sürümler, süre, tepe bellek `SAPMA_FRESH_skor.md`.
7. Sağlık denetimi (yalnız etiketsiz): zs_rank havuz içinde `models.zs_rank_score` ile hesaplanıp elle aynı formülle (üç `rankdata` toplamı) çapraz denetlenir; aralık 3-3n; zs_rank ile tek-model sıraları arasındaki Pearson r (AmiE'de 0,86-0,91 idi). Etiketli hiçbir sütunla ilişki hesaplanmaz.
8. Bitince skor dosyalarının SHA-256'sı kayda geçer; bundan sonra değerlendirme adımına geçilir.

## 7. Değerlendirme adımı (adım 2): iş listesi

Etiketler yalnız burada ve BİR KEZ açılır. Betikler (yazılacak): `fresh_degerlendir.py` (bölüm 6 ölçüleri), `sim_fresh.py` (bölüm 7; `sim_h4.py`'den `simulate_group`, `boot_matrix`, `analyse_cells`, `analyse_pairs`, `BUDGETS`, `RULE_BUDGETS` içe aktarılır; yeni yükleyici ve tek-enzim karar işlevi), `test_fresh.py` (birim testler: hipergeometrik beraberlik karışımı, AUROC ortalama sıra, permütasyon algoritması sayı çoklu kümesini korur, Holm, S2 ve S0'ın bilinen küçük örneklerde elle doğrulanan çıktıları, H4'te yazılmış testlerin yeniden çalıştırılması).

* Her okuma için `zs_rank` = `rankdata(sap_llr) + rankdata(esm2_llr) + rankdata(esm1v_llr)` yalnız o okumanın havuzunda (SHP2 FL 10.899; PTP 5.282; TEV 3.664).
* Tohumlar: `zlib.crc32(("FRESH-2026-12-08:" + etiket).encode())`; etiketler kilitte: `aucboot:SHP2_FL`, `perm:SHP2_FL`, `sim:SHP2_FL`, `boot:SHP2_FL`, `bilesim`, ve TEV için `...:TEV_Sal25`. Ek etiketler gerekirse (PTP, ham, güçlü) aynı kalıpta yeni adlarla yazılır ve günlüğe kaydedilir.
* `sim_fresh.py` yükleyicisi, `sim_h4.load_groups` ile aynı yapıyı kurar: `g["positions"]`, `g["nvar"]`, `L["pos"]`, `L["zs"]`, `L["variant"]`, `L["imps"]` ve türetilen `pidx`, `vidx`. R = 200, B = 2000 (`H4_R`, `H4_B` ortam değişkenlerine DOKUNULMAZ; varsayılanlar 200 ve 2000). Sonuç tabloları ortak çıktı kalıbıyla (`h4_hucreler.csv` biçimi) yazılır.
* Karar: kilit bölüm 6.3, 7.3; etiketler kilit bölüm 11 sözlüğünden. TEV raporu "İÇ KULLANIM, DIŞA AÇILAMAZ" başlığıyla ayrı dosya olur (`sonuc\TEV_ICKULLANIM_...`).
* Kilitte olmayan her ek hesap `SAPMA_FRESH_degerlendirme.md` dosyasına "POST HOC, karar dışı" etiketiyle yazılır.
* Beklenen testler: `test_fresh.py` ve `D:\ISEF2\mcrc_v10\test_h4.py` geçmeli; sonuç günlüğü `sonuc\test_log.txt`.

## 8. Beklenen çalışma süresi, bellek, disk

* GPU (RTX 4070 Laptop, 8 GB; makinede başka süreçler yaklaşık 2,1 GB kullanıyor): AmiE (346 aa) `build_variant_table` 92,9 s sürmüştü. Hesap yükü konum sayısı x dizi uzunluğu ile ölçeklenir: SHP2 FL yaklaşık 3 kat (yaklaşık 4-6 dk), TEV yaklaşık 0,4 kat (yaklaşık 1 dk), PTP-izole yaklaşık 0,7 kat (yaklaşık 1-2 dk) artı model yükleme; toplam 10 dakikanın altı.
* CPU (20 iş parçacığı, ölçülen fp32 GEMM tepe değeri yaklaşık 760 GFLOPS; sürdürülebilir verim %25-50 varsayıldı): üç model için yaklaşık 2 x 0,65e9 x L x (konum sayısı) FLOP; SHP2 FL yaklaşık 1,5e15 FLOP (yaklaşık 1,2-2,2 saat), TEV yaklaşık 2,2e14 (yaklaşık 10-20 dk), PTP-izole yaklaşık 3,3e14 (yaklaşık 15-30 dk); toplam yaklaşık 2-3 saat, model yükleme ve ESM-2/ESM-1v/SaProt ardışık çalıştığından bu sınırlar tahmindir ve ÖLÇÜLMEDİ (bu hazırlıkta model çalıştırılmadı).
* Bellek: AmiE koşusunda tepe çalışma kümesi 5,2 GB, tepe sayfa dosyası 12 GB; ≥ 9 GB serbest sanal bellek eşiği korunmalıdır. Disk: skor tabloları ve günlükler toplam 50 MB'ın altında; boş alan şu an yaklaşık 7,1 GB (3 GB altına inerse durulur).
* Değerlendirme: 10.000 permütasyon, 2000 bootstrap ve R = 200 simülasyon CPU'da dakikalar mertebesindedir (süre bu hazırlıkta ölçülmedi); yalnız numpy, pandas, scipy (`D:\ISEF2\_scratch\nb_env\Scripts\python.exe -I`).

## 9. Çözülen belirsizlikler (karar kayıtları)

1. H4 keşif sonucu "belirsiz" (öldü değil) olduğundan bölüm 7 (S2) çalıştırılır; yalnız S2 karar stratejisidir, S1 biçimleri (H4'te ÖLÜ) karar dışıdır. Kod tüm stratejileri hesaplar ve değiştirilmez; fazlalar betimsel.
2. FL ile PTP: iki okuma, tek küme; FL birincil, PTP betimsel.
3. SHP2 karar tanımı: sıkı (n >= 2 ve alt güven sınırı > 0,15), ham ve güçlü yan yana. TEV karar tanımı: 2 kat (WT standart sapmasının 2,9 katı); hata-dahil z >= 3 tanımı K = 7 olduğundan karar dışı.
4. TEV birincil okuma Sal25 (S12 ve Sal10 aynı kümenin betimsel okumaları); WT başvurusu kütüphane başına birleştirilmiş WT satırı.
5. TEV havuzu: N1'in 3.937'sinden 32 durdurma çıkarıldı (3.905); yapı kapsamı nedeniyle 1-221 (3.664).
6. TEV yapısı 1LVM A (S219D, ürün-peptid kompleksi), sahte pLDDT = 100, konum 219'da harf V; yedek yapı yok.
7. Aygıt: GPU / fp16 tercih; CPU / fp32 sarmalayıcı kabul edilir ve kayda geçer; iki enzim aynı yolla.
8. SHP2'nin PTP okuması için FL bağlamındaki LLR'ler birincil, izole skorlama duyarlılık satırı.
9. Kinaz ortağı (c-Src kinaz alanı, v-Src) modellenmez.

## 10. Açık noktalar ve riskler

* Bellek ve sanal bellek: AmiE koşusunda tepe 12 GB sayfa dosyası görülmüştü; SHP2 593 aa için model yükleme sırasında bellek baskısı artabilir. `free_vm_gb >= 9` kapısını koruyun; ana makine hatası (1455 ya da out of memory) için AmiE betiğindeki yeniden deneme kalıbı kullanılabilir.
* `build_variant_table` tek parça; G_mech adımı LLR hesabından SONRA çalışır. Ön-koşu iki enzim için başarılı olduğundan beklenen hata yok, ama LLR hesabından sonra bir hata çıkarsa saatler kaybolabilir (CPU yolunda); bu yüzden CPU yolunda ara kayıt eklemek (LLR sözlüklerini diske yazan sarmalayıcı) SAPMA_FRESH_skor.md'ye yazılarak yapılabilir.
* AF dosya sürümü: `fetch_af` güncel sürümü indirir; kilitte SHA-256 ile sabitlenmiş v6 dosyası önceden yerleştirilmelidir.
* TEV dosyaları ve sonuçları iç kullanımdır; sonuç raporu dış belgeye kopyalanmaz. Align ile lisans uyumsuzluğu çözülmedi (ekip ve danışman kararı).
* Güç düşüktür (kilit 6.5, 7.4, 8): en olası SHP2 sonuçları "uyum gösterilemedi" ve "S2 belirsiz"dir; TAHMİN-1 (zs_rank'in SHP2'de iyileştiricileri zararlı gibi görmesi) kilitte yazılıdır, sonradan gerekçeye çevrilemez.
