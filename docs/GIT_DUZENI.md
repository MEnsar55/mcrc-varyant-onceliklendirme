# Git düzeni: dallar, etiketler, kilitler ve neyin depoda olmadığı

Bu belge ekip içi çalışma düzenini anlatır. Yarışma raporu metni değildir.

## 1. Depoların rolü

Bu GitHub deposu (özel) tek merkezdir. Yerelde iki klasör vardır ve karıştırılmamalıdır.

`D:\ISEF2\mcrc_repo`, **dondurulmuş referanstır**: commit `85a0cd7`, mcrc_tool 0.2.1. Dış doğrulamalar ve gece deneyleri bu klasördeki kodu çalıştırdı ve bu klasör hiçbir zaman değiştirilmedi. Üzerinde çalışılmaz, yalnızca referans olarak okunur.

`D:\ISEF2\mcrc_git` geliştirme klonudur. Yeni iş burada yapılır. Yerel çalışma klasörleri (`D:\ISEF2\Plan`, `D:\ISEF2\mcrc_scale`, `D:\ISEF2\mcrc_v9`) ham veri, indirmeler ve ara dosyaları barındırır; depoya yalnızca kod, kilit dosyaları, raporlar ve küçük sonuç dosyaları alınır.

## 2. Dallar

`main` dondurulmuş referans durumudur (v0.2.1, commit `85a0cd7`). Doğrudan commit atılmaz; yalnızca ekip ve danışman kararıyla, bilinçli bir sürüm olarak ilerler.

`dev` entegrasyon dalıdır. v9 çalışması, kilitler ve sonuçlar buraya birleştirilir.

`locks/<ad>` dalları bir kilit dosyasını (ölçütleri) sonuçlardan önce depoya almak içindir. `results/<ad>` dalları aynı işin sonuçlarını taşır ve ilgili kilit dalından açılır. İkisi de `dev` dalına `--no-ff` ile birleştirilir; böylece geçmişte "önce kilit, sonra sonuç" sırası görünür kalır.

Yeni bileşenler için `feat/<ad>` dalı açılır, işi bitince `dev` dalına birleştirilir.

## 3. Etiketler

`frozen/...` dondurulmuş bir durumu işaretler (örneğin `frozen/zs_rank-v0.2.1`, commit `85a0cd7`).

`lock/...` bir kilit dosyasının commit'ini işaretler. Örnekler: `lock/external-validation-2026-12-08`, `lock/amie-2026-12-08`. Bu etiket sonuç hesaplanmadan önce GitHub'a gönderilir.

`result/...` bir doğrulamanın sonuç commit'ini işaretler (`result/external-validation-2026-12-08`, `result/amie-2026-12-08`).

`snapshot/...` dev dalının belirli bir günkü durumunu işaretler.

Etiketler bir kez konunca taşınmaz ve silinmez.

## 4. Kilit prosedürü (hafif ön kayıt)

Bir deneyin başarı ve öldürme ölçütleri şu sırayla kaydedilir. Önce `KRITERLER_<ad>_<tarih>.md` yazılır. Sonra SHA-256 özeti `KRITERLER_<ad>_<tarih>.sha256` dosyasına yazılır (ilk satır `özet *dosya_adı`). Sonra `lock(<ad>): ...` başlıklı bir commit atılır, `lock/<ad>-<tarih>` etiketi konur ve **dal ile etiket GitHub'a gönderilir**. Ancak bundan sonra sonuç hesaplanır. Sonuç, `result(<ad>): ...` başlıklı ayrı bir commit'tedir.

Kilit dosyası bir kez commit edildikten sonra değiştirilmez. Bir sapma gerekirse `SAPMA_<ad>.md` dosyasına, gerekçe ve zamanla yazılır. `tools/verify_locks.py` her `*.sha256` dosyasını denetler; `.githooks/pre-commit` bunu her commit'ten önce çalıştırır, `.github/workflows/locks.yml` ise her gönderimde GitHub üzerinde çalıştırır. Kancayı her klonda bir kez `git config core.hooksPath .githooks` ile etkinleştirin.

`.gitattributes` kilit dosyalarını `-text` olarak işaretler; Windows'ta satır sonu dönüşümü özeti bozmasın diye.

## 5. Bu düzenin neyi kanıtlayıp neyi kanıtlamadığı

Kanıtladığı: bir kilit dosyasının commit'ten sonra değişmediği (özet eşleşiyor), ve kilit commit'inin GitHub'a ne zaman gönderildiği (etiketin gönderim zamanı GitHub'ın kendi kaydından okunabilir).

Kanıtlamadığı: bir kilidin sonuçlardan önce yazıldığı. Commit tarihleri yerelde değiştirilebilir. Sonuçlardan önceki en güçlü kayıt, kilit etiketinin sonuçlardan önce gönderilmiş olmasıdır. Bu bile bir aracı olmayan bağımsız zaman damgası değildir; OSF ya da Zenodo kaydı henüz alınmadı ve ayrıca alınmalıdır.

Not: 8 Aralık 2026 gecesindeki v9 bileşen kilitlerinin (A, B, C, D, EV, L1-L3) yazım sırası dosya değişiklik zamanlarıyla bağımsız denetçi tarafından doğrulandı, ancak bu kilitler GitHub'a sonuçlardan SONRA alındı. Yani bu sekiz kilit için yalnızca özet bütünlüğü ve dosya zamanları vardır; harici bir öncelik kaydı yoktur. Dış doğrulama kilidi (`lock/external-validation-2026-12-08`) ve AmiE kilidi (`lock/amie-2026-12-08`) ise sonuçlardan önce gönderildi.

## 6. Depoda olmayanlar

Ham etiket tabloları (GOase, AmiE, VenusMutHub, DeltaCata) depoya alınmaz; lisansları doğrulanmamıştır veya yalnızca iç kullanıma izin verir. Hesaplanmış skor tabloları (etiket sütunu taşıyanlar) da dışarıda tutulur. Model ağırlıkları, MSA dosyaları (`*.a3m`, toplam yaklaşık 27 MB), iş dizinleri, ThermoMPNN klonu ve önbellekler `.gitignore` ile dışarıdadır.

`models/stab_F4.joblib` 56 MB'tır ve GitHub'ın önerilen sınırının üstündedir; ileride Git LFS'e taşınması düşünülebilir (geçmişi yeniden yazar, bu yüzden ekip kararıdır).

`v9/` altındaki kod yerel mutlak yollar (`D:\ISEF2\...`) kullanır; bu makinede yeniden üretim ve inceleme için arşivlenmiştir, başka makineye taşınabilir değildir. Taşınabilir olan, `mcrc_tool/` ve `vendor/` altındaki araçtır.

## 7. Commit iletileri ve emek kaydı

Başlık biçimi: `lock(<ad>)`, `result(<ad>)`, `feat(<ad>)`, `fix(<ad>)`, `docs(<ad>)`, `chore(<ad>)`. Gövde ne yapıldığını, neden yapıldığını ve sınırları yazar. Yapay zekâ destekli commit'lerde `Co-Authored-By` satırı bulunur. Yapay zekâ kullanım kaydı `docs/ai_log.md`, kararlar `docs/decisions.md` dosyasındadır; araştırma planı, özgünlük ve sonuç metinlerini ekip kendi sözleriyle yazar.
