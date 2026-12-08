# B_RAPOR: numpy LOR hipotez kolu (bileşen B), durum: BAŞARISIZ (girdi yok)

Tarih: 2026-12-08. Bu not bir mühendislik kaydıdır; yarışma raporu metni değildir.

## Ne oldu
Bileşen B'nin tek girdisi, bileşen M'nin üretmesi gereken MCR-C parçası (A9WIU3, kalıntı 550-1219) MSA dosyasıdır (`D:\ISEF2\Plan\Plan_v9\msa\A9WIU3_550-1219.a3m`). Bu klasörde yalnızca `MANIFEST.md` var; hiçbir `.a3m` yok (klasör ve `mcrc_v9`, `_scratch\tmp` altında `.a3m` araması da boş döndü). `MANIFEST.md`'ye göre M başarısız oldu: `pip install colabfold` kuruldu, ancak `colabfold_batch` içe aktarma sırasında `alphafold` paketini istedi (`RuntimeError: alphafold is not installed`), görev kısıtı alphafold eklerinin kurulmasını yasakladığı için hiçbir dizi MSA sunucusuna gönderilmedi.

Görev tanımındaki kural gereği MSA uydurulmadı ve başka yol denenmedi (örneğin `colabfold.colabfold.run_mmseqs2` fonksiyonunun doğrudan çağrısı, curl ile sunucu çağrısı, yerel arama, başka bir üretim yolu).

## Yapılanlar
* `KRITERLER_B_2026-12-08.md` ve `.sha256` Aşama 0 sonuçlarından önce yazıldı (SHA-256: 0f063d3a686146f4a6c89268acc03bd2ceedadf5e5f41834771a4327b97ca65a). İçeriği: LOR tanımı, sabit sözde sayım lam = 0,01 (Neff'ten bağımsız, ayarsız), %80 kimlik ağırlıkları, kapı G(v), skor S, 3 varyantlık menü (V-a, V-b, V-c), Aşama 0 öldürme kuralları (Neff80/L < 1, |rho| > 0,80, rho < 0,25 için yalnız +1 ve 549 ötelemeleri), keşif başarı/öldürme kuralları, girdi eksikliği kuralı.
* Ön kayıt dosyasının bölüm 4 kuralı bu durumu önceden kapsıyor: MSA yoksa Aşama 0 hesaplanamaz, kol KAPALI, keşif çalıştırılmaz.
* Hiçbir değerlendirme sonucu hesaplanmadı: Neff80/L, rho(LOR, zs_rank), kapı havuzu büyüklüğü ve keşif panel metrikleri üretilmedi. Hiçbir MCR-C etiketi açılmadı. `mcrc_repo` değiştirilmedi. GPU ve indirme kullanılmadı.
* `D:\ISEF2\mcrc_v9\lor_arm\` klasörü boş açıldı (kod yazılmadı: MSA olmadan sınanabilir bir çıktı yok, sentetik MSA ile "çalışıyor" izlenimi vermemek için bilinçli).

## Sonuç ve entegratör için karar
Plan metnindeki sert durma kuralı uygulanır: MSA yok, Aşama 0 yok, bu nedenle hipotez kolu 0 slot; ayrılması düşünülen en çok 4 slot tasarım A'ya gider; LOR yalnız (şimdilik boş) bir tanı sütunudur. Bu sonuç, LOR kolunun zayıf çıktığı anlamına gelmez; kol hiç sınanmadı. Sistem zs_rank + güvenlik filtresi ile aynen kalır.

## Yeniden başlatma seçenekleri (ekip ve mentor karar verir)
1. M'nin kendi notundaki seçenek 1: colabfold kütüphanesinin MSA fonksiyonunu doğrudan Python'dan, seri ve yalnızca herkese açık diziyle çağırmak için ayrıca izin verilmesi. İzin verilirse MSA'lar `msa\` altına konur ve B şu sırayla çalışır: Aşama 0 (MCR-C), keşif (PafA, SrIRED, PcIRED, BglB). Not (M'nin ön kontrolünden): BglB panelinde varyant numaraları dizi indeksine göre +3 kayık (n numaralı varyant dizide n+3. harf); SrIRED için 290 aa panel dizisi kullanılmalı; PcIRED'in temiz bir UniProt numarası yok, bu nedenle MSA'sı kurulamayabilir. Bu bilgiler ön kayıt dosyasındaki keşif kurallarını değiştirmez; panel ile MSA eşlemesinde konum kayması ancak WT harf uyumuyla doğrulanıp SAPMA_B.md'ye yazılarak uygulanabilir.
2. MSA ancak 14 Aralık sert durma tarihine kadar gelirse B hâlâ işe yarar; sonrasında plan gereği LOR yalnız tanıdır.

Dosyalar: `D:\ISEF2\Plan\Plan_v9\KRITERLER_B_2026-12-08.md`, `D:\ISEF2\Plan\Plan_v9\KRITERLER_B_2026-12-08.sha256`, bu rapor.
