# Arayüz tasarım rehberi (tasarımcı için)

Arayüz düz HTML, CSS ve JavaScript'tir; çerçeve ve dış bağlantı (CDN, web yazı tipi) yoktur, çevrimdışı çalışır. **Sadece `static/` klasörünü değiştirin.** Sunucu (`api.py`) ve çekirdek (`core.py`) dokunulmaz.

## Nereden ne değişir
| Ne | Nerede |
|---|---|
| Renkler, yazı tipi, boşluklar, köşe yuvarlaklığı | `style.css` dosyasının en üstündeki `:root { ... }` değişkenleri (`--renk-*`, `--yazi-*`, boşluk değişkenleri). Çoğu görünüm yalnızca buradan değişir. |
| Sayfa yapısı, başlıklar, form alanlarının sırası | `index.html` |
| Tablo sütunları, sayfalama, sekme davranışı | `app.js` (yorum satırlı, bölüm bölüm) |
| Uyarı düzey renkleri | `:root` içinde `--renk-info-*`, `--renk-warn-*`, `--renk-critical-*` |

## Değiştirmeyin (JavaScript buna dayanır)
1. `index.html` içindeki **`id="..."` değerleri** (ör. `g-uniprot`, `btn-calistir`, `varyant-tablosu`, `uyari-listesi`, `ilerleme-dolgu`, `karsilastirma-alan`). Bir öğeyi taşıyabilir, sarmalayabilir veya yeniden biçimlendirebilirsiniz; id'sini silmeyin veya değiştirmeyin.
2. **Sınıf adları** `gizli` (öğeyi saklar), `etiket-sahte` / `sahte-kutu` (sahte veri uyarısı), `uyari-*` ve `birincil`/`ikincil` (düğme türleri): JavaScript bunları ekleyip çıkarır.
3. **API alan adları** (`variant`, `rank_zs_rank`, `skor_stab`, `arm`, `interpret_blocked`, ...): `app.js` bu adlarla okur. Sütun başlığı metnini değiştirmek serbest, alan adlarını değiştirmek değildir.

## Kesin kurallar (bilimsel güvenlik)
- Sayfanın en üstündeki **uyarı bandı** her ekranda görünür kalmalıdır. Metni: "Bu skor aktivite artışını garanti etmez; ilk tur ölçümüyle sınanmalıdır." Silmeyin, gizlemeyin, küçültmeyin.
- **Uyarılar** (`uyari-listesi`) her çalıştırmadan sonra görünür olmalıdır; "kritik" düzey diğerlerinden belirgin ayrışmalıdır.
- Islak lab ekranında **"yorumlanamaz" (interpret_blocked)** bildirimi belirgin olmalıdır; kontrol varyantları başarısızsa sonuçlar sunulmaz.
- "SAHTE VERİ (mock)" etiketi, sahte çekirdekle çalışırken görünür kalmalıdır.

## Kendi tasarımınızı denemek
1. `python run_ui.py --mock` (sahte veriyle, GPU gerekmez) veya `python run_ui.py` (gerçek çekirdek).
2. Tarayıcıda `http://127.0.0.1:5000`. `static/` dosyalarını kaydedip sayfayı yenilemeniz yeter.
3. Küçük ekran (telefon genişliği) ve klavye odağı (Tab) kontrol edilmelidir; `:focus-visible` stilleri `style.css` içindedir.

## Yeni işlevler ve yeni id'ler (v0.2.0; tasarım yapılmadı, yalnız işlev eklendi; v0.2.1'de arayüz id'leri değişmedi, yalnız API alanı `pos_control_rule` eklendi)
Yeni öğeler `index.html`'de düz, süssüz eklendi; mevcut id'ler ve uyarı bandı değişmedi. Yeni id'leri de silmeyin/değiştirmeyin (JavaScript bunlara dayanır). Tasarımınızda bu öğeleri istediğiniz gibi taşıyabilir, sarmalayabilir ve biçimlendirebilirsiniz.

### Yeni sekmeler (`TABS` dizisi `app.js` başında: `girdi, durum, sonuc, muhur, lab, tasarim, tur2`)
| Id | Ne |
|---|---|
| `sekme-tasarim`, `panel-tasarim` | 6 Tasarım hesaplayıcı (sekme düğmesi ve paneli) |
| `sekme-tur2`, `panel-tur2` | 7 İkinci tur |

### 1 Girdi: ek kanıt (ZS4 / ProteinMPNN)
| Id | Ne |
|---|---|
| `kanit-alani` | "Ek kanıt (isteğe bağlı)" kutusu |
| `g-kanit-mpnn` | onay kutusu (iş tanımına `evidence.mpnn` olarak gider; kullanılamıyorsa JavaScript devre dışı bırakır) |
| `g-kanit-etiket` | etiket metni: "ek kanıt; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı" (**silmeyin**) |
| `g-kanit-not` | ProteinMPNN kullanılamıyorsa nedeni (başta gizli, `GET /api/capabilities` doldurur) |

### 3 Sonuç tablosu
| Id | Ne |
|---|---|
| `ek-kanit-notu` | `mpnn_llr`, `zs4_score`, `zs4_rank` sütunları varken görünen not: "ek kanıt; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı" (**ek kanıt sütunları görünüyorsa bu etiket de görünmeli**). Sütunlar `data.columns` ile otomatik gelir; başlık metni `COLUMN_LABELS` içindedir. |

### 5 Islak lab
| Id | Ne |
|---|---|
| `o-ek-kanit-kap`, `o-ek-kanit` | (yalnız ek kanıtlı işte görünür) ZS4'ü betimsel karşılaştırmaya `zs4_ek_kanit` kolu olarak katar |

### 6 Tasarım hesaplayıcı
| Id | Ne |
|---|---|
| `form-tasarim`, `btn-tasarim-hesapla`, `btn-tasarim-varsayilan` | form ve düğmeler |
| `t-n1`, `t-n2`, `t-p1`, `t-p2`, `t-alpha`, `t-yon`, `t-hedef-guc`, `t-n-max`, `t-n-sec`, `t-p-iyi` | girdi alanları (boş = varsayılan; yer tutucular varsayılanları gösterir) |
| `tasarim-varsayim-notu` | "varsayımlar sizindir, veriden öğrenilmemiştir" notu (**silmeyin**) |
| `tasarim-hata` | anlaşılır hata iletisi |
| `tasarim-sonuc` | sonuç alanı (başta gizli) |
| `tasarim-kiyaslanamaz` | **"!!!!!!!! kollar kıyaslanamaz" uyarı kutusu** (güç hedefin altındaysa görünür; belirgin kalmalı) |
| `tasarim-uyarilar` | diğer uyarılar (varsayım, varsayılan kullanımı, daha fazla ölçüm gerekir) |
| `tasarim-tablo-en-az-bir`, `tasarim-en-az-bir-baslik`, `tasarim-en-az-bir-govde` | n seçimde en az bir iyi varyant olasılığı tablosu |
| `tasarim-guc`, `tasarim-gereken-n`, `tasarim-not`, `tasarim-girdiler` | güç, gereken kol büyüklüğü, not ve kullanılan girdiler (varsayılanlar işaretli) |

### 7 İkinci tur
| Id | Ne |
|---|---|
| `r2-is-yok`, `r2-icerik` | iş seçili/bitmiş değilse mesaj, bitmişse içerik |
| `form-tur2`, `btn-tur2` | form ve üret düğmesi (hot seçiliyken deneysel bayrağı işaretlenmeden devre dışı kalır) |
| `r2-strateji` | `static` (varsayılan) veya `hot` |
| `r2-n`, `r2-konum-sinir`, `r2-haric-konum`, `r2-haric-varyant`, `r2-dusuk-plddt` | liste boyutu ve süzgeçler |
| `r2-hot-alan`, `r2-deneysel`, `r2-hot-uyari` | yalnız `hot` seçilince görünür; **"DENEYSEL, benchmark'ta kanıtlanmadı" uyarısı silinmemeli, belirgin kalmalı** |
| `r2-hata` | anlaşılır hata iletisi (ör. ölçüm yok, kontrol başarısız) |
| `r2-sonuc`, `r2-uyarilar`, `r2-ozet`, `r2-tablo`, `r2-baslik`, `r2-govde`, `r2-indir` | sonuç alanı, uyarılar, özet, tablo ve indirme bağlantıları |

### 7 İkinci tur: gpucb (DENEYSEL; yeni id'ler)
| Id | Ne |
|---|---|
| `r2-strateji` | artık üç seçenek: `static` (varsayılan), `hot`, `gpucb` |
| `r2-gpucb-uyari` | yalnız `gpucb` seçilince görünür; **kanıt durumu metni (ProteinGym kararlılık / aktivite / EnzyArena / S) aynen kalmalı, silinmemeli, belirgin kalmalı** |
| `r2-gpucb-not` | gpucb koşulları (≥ 2 ölçüm, ham değer, gömme dosyası) notu; yalnız `gpucb` seçilince görünür |
| `r2-hot-alan`, `r2-deneysel` | artık `hot` VE `gpucb` için görünür (strateji değişince onay kutusu sıfırlanır; deneysel onayı olmadan düğme devre dışı) |
| `r2-hata` | gömme dosyası yok/uyumsuz (409 `GOMME_YOK`, `GOMME_UYUMSUZ`), ölçüm yetersiz (`OLCUM_YETERSIZ`) iletileri burada görünür (uzun yollar satır kırar: `overflow-wrap: anywhere`) |
| `r2-ozet` | gpucb sonucunda ek satırlar: gömmesi olmayan varyant sayısı, etiket sayısı, gömme dosyası SHA-256 |

Yeni API alanları: `POST /api/jobs/<id>/round2` isteğinde `strategy: "gpucb"`, `seed`; yanıtta `gpucb.{n_labels,n_panel,ell,embedding_sha256,...}` ve `excluded.no_embedding`; `GET /api/capabilities` → `round2.gpucb.{evidence,warning,embedding_available,embedding_reason}`.
- `r2-gpucb-uyari` (gpucb deneyseldir; kanıt durumu) `gpucb` seçiliyken görünür olmalıdır; varsayılan strateji `static` kalmalıdır.

### Yeni API alan adları (`app.js` bunlarla okur)
`GET /api/capabilities`: `evidence.mpnn.{available,reason,label}`, `mock`. `POST /api/design/calc`: `warnings[].code` (`NOT_COMPARABLE`), `at_least_one.rows[].{p,prob,expected_good}`, `power.{power,comparable,...}`, `required_n.{reached,n1,n2,n1_stable,n2_stable,power_at_n,reason}`, `min_detectable_p1.p1`, `defaults_used`, `inputs`. `POST /api/jobs/<id>/round2`: `rows[].{arm,order,variant,position,rank_in_arm,score,bonus,reason}`, `warnings[]`, `excluded.*`, `params.max_per_position`, `list_sha256`. Tüm alanlar için şema: `GET /api/schema` (`mcrc_tool/schemas.py`).

### Yeni kesin kurallar (bilimsel güvenlik)
- `tasarim-kiyaslanamaz` ("!!!!!!!! kollar kıyaslanamaz") güç hedefin altındayken görünür ve belirgin kalmalıdır; varsayımların kullanıcıya ait olduğunu söyleyen not (`tasarim-varsayim-notu`) silinmemelidir.
- `r2-hot-uyari` (hot stratejisi deneyseldir, benchmark'ta kanıtlanmadı) `hot` seçiliyken görünür olmalıdır; varsayılan strateji `static` kalmalıdır.
- Ek kanıt sütunları (`mpnn_llr`, `zs4_score`, `zs4_rank`) varsayılan sıralama gibi sunulmamalı; `ek-kanit-notu` etiketi görünür olmalıdır.
- Güvenli denetim: `tests/smoke_ui.py` (Playwright) sekmeleri açar, düğmelere tıklar ve konsol hatası/4xx/5xx arar; tasarımınızı değiştirdikten sonra çalıştırın (komut dosyanın başında).
