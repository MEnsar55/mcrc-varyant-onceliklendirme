# mcrc_tool — enzim varyant önceliklendirme ve ıslak lab karşılaştırma aracı (v0.2.1)

Bir enzim için (dizi veya UniProt no, yapı, isteğe bağlı aktif bölge/temas kalıntıları, hedef özellik) ilk tur tekli varyantlarını önceliklendirir, her çalıştırmada **uyarı** verir, listeyi **mühürler** ve ıslak lab ölçümleriyle **karşılaştırır**. MCR-C vaka çalışmasıdır. Arayüz geneldir; doğrulama yalnızca MCR-C ve benchmark ile sınırlıdır ("her enzimde çalışır" iddiası yoktur).

## Ne yapar, ne yapmaz
| Yapar | Yapmaz |
|---|---|
| Hazır skor: SaProt + ESM-2 + ESM-1v sıra toplamı | Substrat kimyasını öğrenmez; yalnızca girilen/anotlanan kalıntılara uzaklık ve elektrostatik bağlam |
| Kararlılık kolu (ProteinGym kararlılık deneyleriyle eğitilmiş model) | Aktivite artışını garanti etmez |
| Aktif bölge güvenlik süzgeci (isteğe bağlı) | Çoklu mutant önermez |
| SHA-256 mühür, rapor (md/html), denetim izi | Her enzimde doğrulanmamıştır |
| Plaka okuyucu analizi, WT'ye oran, tabakalı karşılaştırma (ρ, AUC, S_k) | Gerçek plaka dosyası biçimlerini henüz görmedi (yalnız sentetik sınandı) |
| **Ek kanıt (isteğe bağlı):** ProteinMPNN LLR ve ZS4 sütunları (`mpnn_llr`, `zs4_score`, `zs4_rank`) | Ek kanıt varsayılan sıralamayı/seçimi DEĞİŞTİRMEZ; yapı tabanlı, kararlılık ağırlıklıdır, aktivitede kanıtlanmamıştır |
| **Tasarım hesaplayıcı:** n seçimde en az bir iyi varyant olasılığı, iki kolun kesin Fisher gücü, hedef güç için gereken kol büyüklüğü | p değerlerini veriden öğrenmez (kullanıcı varsayımıdır); güç düşükse "!!!!!!!! kollar kıyaslanamaz" der; kolları ayırt etmeyi vaat etmez |
| **İkinci tur:** ölçülenleri ve güvenlik süzgecini dışlayarak hazır skor sırasıyla ("static", varsayılan) sonraki liste; "hot" (konum yayılımı) ve "gpucb" (GP-UCB, ESM-2 gömmeleri) yalnız deneysel bayrağıyla | "hot" benchmark'ta kanıtlanmadı (kapalı döngü uyarlaması hazır skoru geçmedi); "gpucb" yalnız kararlılık deneylerinde kazanç gösterdi (aşağıdaki "gpucb kanıt durumu"); varsayılan her zaman "static" |

## Kurulum ve çalıştırma (Windows, yalnız D: diski)
Python: `D:\ISEF2\_scratch\feas_esm\venv\Scripts\python.exe` (flask, openpyxl, pytest, torch, transformers, biopython, scikit-learn kurulu). GPU: ≥ 8 GB (ESM-2, ESM-1v, SaProt sırayla yüklenir). Bağımlılık: `D:\ISEF2\mcrc_scale` (özellik ve model kodu) ve `D:\ISEF2\mcrc_test` (ESM/yapı yardımcıları); yollar `mcrc_tool/_paths.py` içindedir.
```
cd D:\ISEF2\mcrc_tool
python run_ui.py            # arayüz: http://127.0.0.1:5000   (--mock: sahte veri, GPU gerekmez; --port, --jobs-dir)
python -m mcrc_tool.cli example ornek.json     # MCR-C örnek iş tanımı
python -m mcrc_tool.cli run ornek.json         # işi çalıştırır, iş kimliğini yazar
python -m mcrc_tool.cli seal <iş_kimliği>      # listeyi mühürler
python -m mcrc_tool.cli verify <iş_kimliği>    # mührün bozulmadığını doğrular
python -m mcrc_tool.cli compare <iş_kimliği> olcum.csv
python -m mcrc_tool.cli design --n1 8 --n2 6 --p1 0.3 --p2 0.15       # tasarım hesaplayıcı (JSON)
python -m mcrc_tool.cli round2 <iş_kimliği> [--strategy static|hot|gpucb] [--n 8] [--max-per-position N] [--experimental] [--embedding GOMME.npz] [--seed 0]   # ikinci tur (ölçümler yüklenmiş olmalı; hot ve gpucb için --experimental)
python tools/make_embeddings.py --uniprot A9WIU3 --region 550 1219 --out gomme.npz   # gpucb gömme dosyası (GPU, ağır; --dry-run: GPU'suz özet)
python -m pytest tests -q   # birim testleri (GPU gerekmez);  python -m pytest tests -q --runslow   # + yavaş/GPU testleri (ProteinMPNN referans eşleşmesi)
python tests/e2e_real.py    # gerçek çekirdekle uçtan uca
# başsız tarayıcı duman testi (mdkit ortamının Playwright'ı): D:\ISEF2\_scratch\mdkit_env\venv\Scripts\python.exe tests\smoke_ui.py [--real]
```
**Süre (ölçülmüş; `example_mcrc.json`, 12.730 varyant, RTX 4070 Laptop 8 GB, 2026-11-30):** ZS4'süz (`evidence.mpnn=false`) **115,9 s (≈ 1,9 dk)**; ZS4'lü (`evidence.mpnn=true`, ProteinMPNN dahil) **276,6 s (≈ 4,6 dk)**. İki ölçüm ardışık ve kontrolsüz alındı (GPU başka süreçlerle paylaşılıyor); fark yalnız ProteinMPNN'den gelmez (ProteinMPNN adımı tek başına ≈ 37 s: `tools/validation_mpnn.json`). Süre GPU doluluğuna bağlıdır (başka süreçler GPU'yu paylaşırken daha uzun sürebilir; belgelenmiş bir uzun süre ölçümü yoktur).

### Ayarlar (ortam değişkenleri ve iş tanımı)
| Ayar | Varsayılan | Anlamı |
|---|---|---|
| `MCRC_MPNN_REPO` | `D:\ISEF2\mcrc_scale\audit11\dl_mpnn\repo` | resmi ProteinMPNN deposu (`protein_mpnn_utils.py`, `vanilla_model_weights\`) |
| `MCRC_MPNN_WEIGHTS` | `v_48_020` | ağırlık adı (`vanilla_model_weights\<ad>.pt`). Güvenlik: ağırlık `torch.load(weights_only=True)` ile yüklenir; başarısız olursa pickle'a SESSİZCE düşülmez, yalnız dosyanın SHA-256'sı koda gömülü bilinen değerle eşleşirse izin verilir, aksi halde hata; `MCRC_MPNN_REPO` başka klasöre yönlendirilse de aynı denetim geçerlidir; her geri düşüşte uyarı günlüğü yazılır |
| iş tanımı `evidence.mpnn` | `false` | ZS4/ProteinMPNN ek kanıt sütunları; yol yoksa sessizce devre dışı + `MPNN_UNAVAILABLE` uyarısı |
| ikinci tur `strategy` | `static` | `hot` ve `gpucb` yalnız `experimental=true` ile (aksi halde 400 `DENEYSEL_GEREKLI`) |
| `MCRC_EMBED_PATH` | `D:\ISEF2\mcrc_scale\out\embed\mcrc_pca16.npz` | gpucb için ESM-2 650M PCA(16) gömme dosyası (npz; anahtarlar `variants`, `Z`). MCR-C için hazır; başka enzim için `tools/make_embeddings.py`. Dosya yoksa 409 `GOMME_YOK` + üretim yönergesi (API yol kabul etmez; yalnız ortam değişkeni / komut satırı `--embedding`) |
| tasarım hesaplayıcı sınırları | kol başına n ≤ 2000; `n_max` ≤ 400 (iki yönlüde ≤ 200) | aşılırsa 400 + Türkçe ileti. Varsayılan girdide `calculate()` **≈ 0,45 s** (ölçüm: medyan, soğuk önbellek; eski tam tablo yöntemi ≈ 7,0 s ve 8000 vs 8000 için ≈ 20 s'ydi). Sonuçlar eski yavaş tam hesapla aynıdır (fark ≤ 1e-14; `tests/test_design_perf.py`) |
| tasarım hesaplayıcı | p1 0,30; p2 0,15; α 0,05 tek yönlü; hedef güç 0,80; 8 vs 6 | **kullanıcı varsayımları**; Plan/MCR-C_Ogrenen_Katman_Analizi güç tablosundan alındı, ölçüm sonucu değildir |

## Dosya haritası
| Yol | İçerik |
|---|---|
| `mcrc_tool/features.py`, `mech.py` | özellikler (ESM-2, ESM-1v, SaProt, ikame, yapı bağlamı, G_mech) |
| `mcrc_tool/models.py`, `tools/train_final.py` | hazır skor, eğitilmiş model dosyaları (`models/*.joblib`) |
| `mcrc_tool/selection.py`, `checks.py`, `seal.py`, `report.py`, `core.py`, `cli.py` | seçim, uyarılar, mühür, rapor, iş akışı, komut satırı |
| `mcrc_tool/plate.py`, `measurements.py`, `compare.py` | ıslak lab: plaka analizi, ölçüm içe alma, karşılaştırma |
| `mcrc_tool/structmodel.py` | ProteinMPNN LLR ve ZS4 sütunları (isteğe bağlı ek kanıt) |
| `mcrc_tool/design.py` | tasarım hesaplayıcı (kesin Fisher gücü: hipergeometrik kritik değerlerle O(n1+n2) bellek; gereken n; en az bir iyi olasılığı) |
| `mcrc_tool/definitions.py`, `numbering.py` | v0.2.1: tek tanım dosyası ("iyileştirici" ≥ 1,5, ölü kontrol ≤ 0,2, pozitif kontrol kuralı, ±2 kırpma, pLDDT 70) ve numaralandırma kapısı (WT harfi uyuşmazlığı → hata) |
| `mcrc_tool/validate.py` | ortak girdi doğrulayıcı: NaN, Infinity, 1e999, bool, metin-sayı ve tamsayı olmayan değer → 400 + `{error, code}` (hiçbir uçta 500 yok) |
| `mcrc_tool/gpucb.py` | **DENEYSEL** GP-UCB (v7.2 ve v7.3 ile aynı hesap; etiket sızıntısı yok: yalnız ölçülmüş varyantların ham etiketi); gömme dosyası yükleyici |
| `tools/make_embeddings.py`, `tools/validate_gpucb_vs_v7.py`, `tools/smoke_gpucb_mcrc.py`, `tools/validation_gpucb.json` | gömme üretici (v7/s9_mcrc_embed.py uyarlaması; GPU, testlerde çalıştırılmaz), v7 betikleriyle birebir doğrulama, MCR-C duman testi (SAHTE ölçümler), doğrulama çıktısı |
| `mcrc_tool/round2.py` | ikinci tur listesi (static / deneysel hot / deneysel gpucb); sessiz dönüştürme yok (`n`, `exclude_positions` tamsayı olmalı); tabloda olmayan `exclude_variants` ve pLDDT'si NaN olan satırlar için uyarı (`exclude_low_plddt` açıkken pLDDT'si NaN olan satırlar DIŞLANIR) |
| `mcrc_tool/schemas.py` | tüm REST uçlarının şemaları (`GET /api/schema`) ve doğrulayıcı |
| `mcrc_tool/api.py`, `static/` | REST API ve arayüz (tasarım: `static/README_TASARIM.md`) |
| `SPEC.md` | şartname (iş dizini yerleşimi, API, uyarı kodları) |
| `tests/` | 1213 test geçer, 6 atlanır (v0.2.1: 1169'dan 1213'e, +44 `tests/test_v021_s6.py`; `--runslow` sayıları aşağıda v0.2.0 değerleridir, bu sürümde yeniden çalıştırılmadı; v0.2.0 denetim düzeltmelerinde 386'dan 1108'e, gpucb için `tests/test_gpucb.py` ile +61; atlananlar yavaş/GPU testleridir); `--runslow` ile 1174 geçer, 1 atlanır (ProteinMPNN referans eşleşmesi, gpucb v7 doğrulaması: 4 panel ve 166 panel, MCR-C gömmeli duman testi; tmp dizinleri D: altında) + `e2e_real.py` (GPU) + `smoke_ui.py` (Playwright duman testi) |

## Doğrulama durumu (özet; ayrıntı: ölçek çalışması raporları)
- **Hazır skor**, MCR-C'de 26 Kasım'da dondurulan sıralamayı birebir yeniden üretir (Spearman 1,0).
- ESM-2 ve ESM-1v skorları ProteinGym'in resmi skorlarıyla sayısal olarak özdeştir (V6); SaProt yapı kaynağı farkı nedeniyle bazı küçük alanlarda yayımlanandan farklıdır. ESM-1v tek modeldir (5'li topluluk değil).
- MCR-C alan (550–1219) ve geniş pencere (300–1219) skorları uyumludur (zs_rank Spearman 0,995; V8).
- Öğrenen katmanlar benchmark'ta hazır skoru aktivitede geçemedi; kararlılık kolu kararlılıkta geçti, aktiviteye aktarılmadı.
- **ZS4 (ProteinMPNN eklenmiş hazır skor)** benchmark'ta yalnız ProteinGym'de (ağırlıkla kararlılık deneyleri) hazır skoru geçti; aktivite deneylerinde ve EnzyArena'da gösterilemedi. Bu yüzden yalnız isteğe bağlı kanıt sütunudur. MCR-C için hesaplanan `mpnn_llr`, `audit11/mcrc_mpnn_scores.csv` ve `out/mcrc/liste_zs4_tum.csv` ile sayısal olarak eşleşir (12.730 varyantta en büyük mutlak fark 2,4e-7, Spearman 1,0; zs4_score ve zs4_rank dondurulmuş listeyle birebir aynı; tools/validate_mpnn_reference.py, tools/validation_mpnn.json).
- Kapalı döngü uyarlaması ve öğrenen katmanlar hazır skoru geçmedi; ikinci turun varsayılanı hazır skor sırasıdır ("hot" deneyseldir).
- Islak lab paketindeki kollar (8 vs 6) birbirinden istatistiksel olarak ayırt edilemez (tasarım hesaplayıcı; kesin Fisher gücü p 0,30/0,15 varsayımında 0,022 bkz. paket "Tasarımın gücü ve sınırı"). Kol karşılaştırmaları betimseldir.
- Plan PDF'indeki eski güç tablosu 3000 simülasyonla üretilmişti; tam (kesin) değerler küçük farklarla ayrışır (en büyük sapma 26 vs 26, p 0,40/0,15: tam 0,554, simülasyon 0,53; 8 vs 6, p 0,40/0,15: tam 0,069, simülasyon 0,06). Islak lab paketindeki değerler tam hesaptır (`design.py`); karşılaştırma: `mcrc_scale/v7/guc_tam_hesap.csv`.
- **MCR-C'de ıslak lab sonucu yoktur.** Bu araç ölçümden önce önerir, ölçümden sonra karşılaştırır.

## gpucb kanıt durumu (DENEYSEL; varsayılan strateji "static" kalır)
Kanıt durumu (belgede ve arayüzde aynen): **ProteinGym'de yalnız KARARLILIK deneylerinde hazır skordan fazla isabet buldu (ΔH₂₆ +2,48, GA +1,56…+3,45); AKTİVİTE deneylerinde gösterilemedi (−0,21, GA −0,81…+0,36); EnzyArena'da (panel çok küçük) hazır skoru neredeyse hiç değiştirmedi; en az bir iyi varyantı bulma olasılığı (S) artmadı. Kazanç yalnız 26 ölçümlük toplam bütçede (2+8+8+8) ve 1000'lik havuzda ölçüldü: 10 ölçümde hazır skordan anlamlı olarak AZ isabet buldu (ΔH₁₀ −0,31, GA −0,54…−0,10), 18 ölçümde fark belirsiz (+0,18, GA −0,14…+0,53). Önceden kayıtlı kural (iki ortamda geçerlilik) sağlanmadı.**

- Kaynak: önceden kayıtlı `mcrc_scale/protocol_amendments_v7_2.md` ve `v7_3.md`; sonuçlar `mcrc_scale/v7/s6_results.json` (v7.3, ham etiket, 166 panel / 118 küme). Tüm ProteinGym panellerinde birleşik ΔH₂₆ = +0,823 (GA +0,344…+1,342), ama bu kazanç kararlılık panellerinden gelir (56 panel: +2,481, GA +1,560…+3,448); aktivite panellerinde (33 panel) −0,210 (GA −0,815…+0,358). S₂₆ farkı −0,016 (GA −0,067…+0,035): en az bir iyi varyantı bulma olasılığı artmadı. Etiketleri panel içinde karıştırma kontrolünde H₂₆ hazır skor düzeyinin (3,386) altında kaldı (2,746…2,965).
- **Ne yapar:** ESM-2 650M PCA(16) gömmeleri üzerinde GP-UCB (ortalama 0,3·z0; RBF; uzunluk ölçeği = E içi ikili uzaklık medyanı; sinyal 1,0; gürültü 0,5; β = 1,0). Etiket = HAM ölçüm (`measurements` modülünün `value` sütunu; replikatlar ortalanır), yalnız ölçülmüş küme üzerinden standardize edilip ±2'ye kırpılır (yüksek = iyi varsayılır). Hiperparametre ayarı yoktur.
- **Koşullar:** `experimental=true`; ≥ 2 ölçülmüş varyant (WT, boş vektör ve pozitif/negatif kontrol satırları etiket sayılmaz; kontrol varyantları yine de adaylardan dışlanır); kontrol denetimi geçmiş olmalı (aksi halde 409 `YORUMLANAMAZ`); gömme dosyası var ve iş tablosuyla uyumlu olmalı (varyantların ≥ %90'ı dosyada; aksi halde 409 `GOMME_UYUMSUZ`). Ölçülenler, güvenlik süzgeci (`NEAR_SITE`), iş içi dışlamalar, kullanıcı dışlamaları, `exclude_low_plddt` ve verilmişse konum sınırı (`max_per_position`; varsayılan sınırsız, simülasyondaki gibi) adaylardan çıkar.
- **Aracın z0'ı** aday tablosu içi z-puanıdır (v7.3'ün `pool_z0` duyarlılığı: ΔH₂₆ +0,845, GA +0,359…+1,369; birincil analizde z0 tüm DMS üzerinden hesaplanıp havuza altküme alınmıştı: +0,823). Tablo ad sırasıyla işlenir; eşit skorlar `seed` ile (varsayılan 0) bozulur.
- **Sınırlar:** Gömme MCR-C alanı (550–1219) içindir. Ham ölçümler farklı batch'lerden geliyorsa batch etkisi normalize edilmez (`BATCH_RAW_MIXED` uyarısı). 15.000 üstü adayda uzunluk ölçeği sabit tohumlu altkümeden hesaplanır (`ELL_SUBSAMPLED`; MCR-C 12.730 aday: tam hesap). Sahte/gerçek olmayan ölçümlerle yalnız duman testi yapıldı; MCR-C'de ıslak lab sonucu yoktur.
- **Doğrulama (zorunlu, yapıldı):** aracın seçimleri v7 betiklerinin (`v7/s4_loop.py` + `s6_loop_realistic.py`) seçimleriyle ProteinGym'de **166 panelin tümünde** 4 turlu (2+8+8+8) tam indeks dizisi düzeyinde BİREBİR aynıdır (saf işlev: 166/166; `round2.next_round` entegrasyonu: 166/166); farklı panel yok; `v7/s6_rows_pg.csv`'deki S ve H değerleri 166/166 panelde yeniden üretildi. Sızıntı testi: ölçülmemiş varyant etiketleri çöple (1e9 gürültü, NaN, Infinity) değiştirildiğinde seçimler 166/166 panelde değişmedi; ölçülmüş etiketler çöple değiştirilince 166/166 panelde değişti (testin duyarlılığı). Çıktı: `tools/validation_gpucb.json`; yeniden üretme: `python tools/validate_gpucb_vs_v7.py all` (≈ 75 s) veya `pytest tests --runslow`.

## Değişiklik notu v0.2.1 (sertleştirme; ayrıntı: SPEC.md "Değişiklik notu v0.2.1")
- **Pozitif kontrol kuralı lab paketine getirildi:** pozitif kontrollerin en az biri ≥ 1,5×WT ise yorumlanır (varsayılan `pos_rule="any"`); v0.2.0'daki "hepsi geçmeli" kuralı `pos_rule="all"` / API `pos_control_rule=all` ile sürer. Hangi kuralın kullanılacağı ölçümden ÖNCE yazılmalıdır (ekip kararı).
- İlk turda tabloda olmayan kontrol/dışlama adları artık uyarı verir (`CONTROL_NOT_IN_TABLE`, `EXCLUDE_VARIANT_NOT_IN_TABLE`; `strict_names` ile hata).
- Numaralandırma kapısı: ad-dizi WT harfi uyuşmazlığı (ör. başka UniProt kaydının numarası) hata verir.
- "İyileştirici" ve eşikler tek dosyada: `mcrc_tool/definitions.py`.

## Sahiplik
Bu yazılım yapay zekâ desteğiyle üretildi; kodu satır satır okumak, sonuçları yorumlamak ve kararları vermek ekibin sorumluluğudur (`ai_log.md`, `decisions.md`).
