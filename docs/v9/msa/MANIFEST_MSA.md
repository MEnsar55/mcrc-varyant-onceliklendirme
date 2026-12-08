# MANIFEST_MSA (bileşen B ikinci çalıştırma) - 2026-12-08

Kaynak: herkese açık ColabFold MMseqs2 sunucusu (`https://api.colabfold.com`), `colabfold.colabfold.run_mmseqs2` (colabfold 1.6.3) ile, kullanıcının izniyle, TEK sorgu seri, her sorgunun bitmesi beklenerek çağrıldı (`use_env=True, use_filter=True, use_templates=False, use_pairing=False`; kullanıcı-aracısı genel `msa-client/0.1`, kişi, e-posta ya da proje adı yok). Yalnızca halka açık diziler gönderildi. Hiçbir sorguda hata ya da hız sınırı olmadı; tüm sorgular ilk denemede bitti (yeniden deneme 0).

Birleştirme (`combine_a3m.py`): sorgu ilk satır (başlık `>query`), sonra UniRef (`uniref.a3m`), sonra çevresel (`bfd.mgnify30.metaeuk30.smag30.a3m`) diziler; sorgunun kendisi ve tam dizi dizgisi (küçük harfli eklemeler dahil) yinelenenler atıldı. Hizalama uzunluğu (küçük harfler atıldıktan sonra) tüm satırlarda sorgu uzunluğuna eşit (MCR-C için doğrulandı: 9.932 satır, hepsi 670).

| Dosya | Sorgu | L | UniRef kaydı (sorgu dahil) | Env kaydı (sorgu dahil) | Tekrar atılan | Yazılan satır (sorgu dahil) | Bayt | SHA-256 |
|---|---|---|---|---|---|---|---|---|
| `A9WIU3_550-1219.a3m` | MCR-C parçası 550-1219 (`Dis_Dogrulama\A9WIU3_550-1219.fasta`) | 670 | 4.313 | 5.628 | 8 | 9.932 | 7.327.561 | ef5a8b0e8126d83bcfabb8575ffab58654cb941d52818ab34c2228c09cae2ab7 |
| `Q9KJX5.a3m` | PafA Q9KJX5 (UniProt, 546 aa, ofset 0) | 546 | 4.010 | 6.738 | 7 | 10.740 | 6.640.655 | 5022c3f4bb650a2c394e1cd525909a56d651de13d60b04e330ac9cf3d0b8138a |
| `SrIRED_panelWT.a3m` | SrIRED panel WT (`srired_chx_menh2_WT.fasta`, 290 aa) | 290 | 5.077 | 5.689 | 39 | 10.726 | 3.819.866 | bdbba60a7dc7ebda54c5c3412a85025e97ac26187217f46b1f45e2441eb8f712 |
| `BglB_panelWT.a3m` | BglB panel WT (`BglB_data.csv` WT satırı, 448 aa) | 448 | 7.903 | 10.841 | 10 | 18.733 | 9.875.351 | ed9df36e728deaa6bcb10ca53a417fad6bac89abdbca2841e229c1e958566ac4 |

MCR-C için ham sunucu çıktısı (ilk M çalıştırmasından, `mcrc_ws_env\`) ve diğer üç sorgunun ham çıktısı (`ws_<ad>_env\`: `uniref.a3m`, `bfd...a3m`, `pdb70.m8`, `out.tar.gz`) saklandı. Komut dosyaları: `run_msa_mcrc.py` (ilk), `run_msa_panels.py` (PafA, SrIRED, BglB; kayıt `run_msa_panels.log`, `run_msa_panels_log.json`), `combine_a3m.py`.

PcIRED: görev gereği atlandı (kayıt defterinde SrIRED ile aynı küme; temiz UniProt numarası yok).

Panel eşleme doğrulamaları (WT harfi, MSA sorgusuna karşı): PafA ofset 0, 1016/1016 uyuşur; SrIRED 1207/1207; BglB (varyant n = dizide n+3. harf) 551/556 uyuşur, 5 varyantın WT harfi uyuşmaz (LOR tanımsız bırakıldı; ayrıntı `B\discovery_diag_ek.json`).

Temizlik: `D:\ISEF2\_scratch\cf_env2` (205.072.260 bayt) ve `D:\ISEF2\_scratch\pip_cache_cf2` (50.147.553 bayt) silindi; silindikleri doğrulandı. D: boş alan silmeden önce 8.236.941.312 bayt (yaklaşık 7,67 GiB), sonra 8.511.090.688 bayt (yaklaşık 7,93 GiB). Tüm `.a3m` dosyaları korundu.
