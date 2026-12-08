# MCR-C varyant önceliklendirme: araç, model ve sonuç defterleri

Bu depo, **malonil-CoA redüktaz C-terminal parçasının (MCR-C, UniProt A9WIU3, kalıntı 550–1219)** tekli ikame varyantlarını laboratuvara götürülecek sırayla öneren
bir **karar-destek ve ölçme çerçevesidir**: kod, eğitilmiş model dosyası, hazır çıktılar ve çalıştırılabilir defterler (notebook).

> **Durum ve sınır (önce bunu okuyun).** Bu bir **aktivite tahmini değil, laboratuvarın sınayacağı bir aday listesidir.** MCR-C'de ıslak laboratuvar sonucu yoktur.
> Kanıtlar başka enzimlerdeki ölçülmüş verilerden ve MCR-C'nin yayımlanmış 5 bilinen iyileştiricisinden gelir. Eğitilmiş katmanlar hazır dil modeli skorunu savunulabilir biçimde **geçemedi**;
> varsayılan sıralama eğitimsiz (sıfır-atış) dil modeli skorudur. Ayrıntı: `docs/MCR-C_Sistem_ve_Neden.pdf`.
> Depo ekip içi çalışma kopyasıdır; yarışma raporunun metni değildir. Üretimin bir kısmı yapay zekâ destekli yapıldı (`docs/ai_log.md`); yorum ve karar ekibindir.

## Depo düzeni ve kilitler (8 Aralık 2026 güncellemesi)

`main` dondurulmuş referanstır (v0.2.1); geliştirme `dev` dalındadır. Dış doğrulamalar ve v9 bileşenleri için ölçütler **sonuçlardan önce** kilitlenir: kilit dosyaları (`KRITERLER_*.md` + `.sha256`) `validation/locks/` ve `protocols/locks/v9/` altındadır, `python tools/verify_locks.py` bütünlüklerini denetler. Dal ve etiket düzeni, kilit prosedürü ve bu düzenin neyi kanıtlayıp neyi kanıtlamadığı: `docs/GIT_DUZENI.md`. Dış doğrulama sonuçları `validation/results/` altındadır; en önemli iki sonuç GOase (güçsüz, 4 iyileştirici) ve AmiE'dir (ACT ve PR'de ilk 26'da 10 ve 6 iyileştirici; tek enzim, ilişkili okumalar, enzim ve IB etiketleri görülmüş setlerde). Ayrıntı ve sınırlar `validation/results/amie/RESULTS_AmiE.md` dosyasındadır.

## Hızlı başlangıç

| Ne yapmak istiyorsunuz? | Nasıl |
|---|---|
| Sonuçlara bakmak, sayıları yeniden hesaplamak (GPU/ağ gerekmez) | `notebooks/01_sonuclari_incele.ipynb` (çıktılarıyla birlikte kayıtlıdır) |
| Boru hattını baştan çalıştırmak (GPU ≥ 8 GB, internet) | `notebooks/02_pipeline_calistir.ipynb` veya aşağıdaki komut satırı |
| Eğitilmiş model dosyasını incelemek | `models/stab_F4.joblib` (bkz. "Model dosyası"); `02_...` defterinde yüklenir |
| Arayüzü açmak | `python run_ui.py` → http://127.0.0.1:5000 (`--mock`: sahte veri, GPU gerekmez) |

```bash
pip install -r requirements.txt                  # çalıştırma için
pip install -r requirements-notebook.txt         # defterler için (jupyter, matplotlib)
python -m mcrc_tool.cli run example_mcrc.json    # iş çalıştırır, iş kimliğini yazar (jobs/ altına)
python -m mcrc_tool.cli seal <iş_kimliği>        # listeyi SHA-256 ile mühürler
python -m mcrc_tool.cli verify <iş_kimliği>      # mührün bozulmadığını doğrular
python -m pytest tests -q                        # birim testleri (GPU gerekmez)
```

Ağırlıklar ve yapı ilk çalıştırmada indirilir: ESM-2 (`facebook/esm2_t33_650M_UR50D`), ESM-1v (`facebook/esm1v_t33_650M_UR90S_1`), SaProt (`westlake-repl/SaProt_650M_AF2`) ve AlphaFold DB yapısı;
toplam birkaç GB disk gerekir. Yerel kopyalar için ortam değişkenleri: `MCRC_ESM1V`, `MCRC_SAPROT`, `MCRC_HF_CACHE`, `MCRC_JOBS_DIR`, `MCRC_WORK_ROOT`, `MCRC_MPNN_REPO`.
**SaProt sürüm adı doğrulanmadı:** bizim yerel kopyamızın bu HF sürümüyle aynı olduğunu kendi makinemizde karşılaştırmadık; farklı bir kopya hafif farklı skor verebilir.

## Sistem (sekiz adım)

1. **Girdi:** MCR-C dizisi, çalışılan bölge 550–1219 (ESM girdi sınırı 1022 olduğu için tam boy değil), AlphaFold yapısı (SaProt için), 8A8T (aktif bölge tanımı).
2. **Adaylar:** 670 konum × 19 harf = 12.730 tekli ikame; her varyantın WT harfi dizide doğrulanır.
3. **Dil modeli skorları:** konum maskelenir, skor = log p(yeni harf) − log p(WT harf). ESM-2 650M, ESM-1v (tek tohum), SaProt (dizi + 3Di yapı alfabesi, pLDDT < 70'te yapı maskeli). İsteğe bağlı: ProteinMPNN (ZS4).
4. **Sıra toplamı (`zs_rank`):** her modelin sıralaması toplanır; eğitim ve ağırlık yok.
5. **Süzgeç:** katalitik/bağlanma kalıntılarına ≤ 5 Å varyantlar seçimden çıkarılır.
6. **Seçim ve mühür:** 26 varyant (8 hazır skor, 8 kararlılık kolu, 6 rastgele, 4 kontrol), SHA-256 ile mühürlenir.
7. **Laboratuvar:** WT'ye oranlı ölçüm, önceden yazılmış karar kuralı.
8. **Sonuç:** S_k / H_k / ρ güven aralığıyla; ikinci tur varsayılan olarak aynı sıralama.

## Model dosyası: `models/stab_F4.joblib`

Eğitilmiş **kararlılık kolu**: ProteinGym kararlılık deneylerinin 56 panelinde, F4 özellik kümesiyle (üç dil modeli skoru, ikame bilgisi, yapı bağlamı), küme bazlı seçimle eğitilmiş ağaç tabanlı topluluk (ExtraTrees/HistGradientBoosting, 3 tohum).
Benchmark'ta kararlılık deneylerinde hazır skoru geçti (Δρ +0,165), **aktiviteye aktarılamadı (−0,035)**; bu yüzden MCR-C için bir *hipotez kolu*dur ve MCR-C etiketleri görüldükten sonra kurulmuştur (doğrulama sayılmaz).
Eğitim mantığı `tools/train_final.py` ve `vendor/scale/engine.py` içindedir, ancak `train_final.py` ana çalışma klasöründeki `r1_run.py` ve `r4_run.py` betiklerine ve D: yollarına bağlıdır; **bu depodan çalışmaz**, yalnız eğitimin nasıl yapıldığını belgeler. Eğitim verileri (ProteinGym vb.) depoda yoktur, bu yüzden model bu depodan yeniden üretilemez.
`joblib` dosyaları pickle içerir: **yalnız güvendiğiniz kaynaktan yükleyin**. Sürüm: scikit-learn 1.7.2.

## Neler ölçüldü (özet; ayrıntı defterde ve `docs/`'ta)

| Ölçüt | Sonuç | Sınır |
|---|---|---|
| PafA (1.016 varyant, bağımsız) ilk 26 | 6 iyi varyant; rastgele beklenti 2,46 | tek enzim, tek panel |
| MCR-C bilinen 5 iyileştirici | sıra 110 / 220 / 641 / 678 / 9591; AUC 0,82; 4'ü ilk %5,4'te | n = 5, 3 konum; kanıt değil, tutarlılık |
| Hazır skor ile öğrenen katman | korelasyon 0,90; kcat panellerinde ρ 0,278 ve 0,274 | öğrenen katman geçemedi |
| v8.0 altı önceden kayıtlı çözüm (PafA) | hiçbiri karar kuralını geçmedi | düşük güçlü test |
| Laboratuvar tasarımı 8 vs 6 varyant | kesin Fisher gücü ≈ %2 | kollar birbirinden ayırt edilemez |

## Bu kopyanın doğrulama durumu (3 Aralık 2026, tek Windows 11 makinesi)

* **Testler:** `pytest tests` → 1212 geçti, 7 atlandı, 0 başarısız. Atlananlar yavaş/GPU testleri ve depoda bulunmayan MCR-C gömme dosyası / UniProt önbelleği gerektirenlerdir (orijinal çalışma klasöründe 1213 geçiyordu, 6 atlanıyordu).
* **Boru hattı:** depo klasöründen `example_mcrc.json` ile baştan çalıştırıldı (≈ 3,5 dakika, yerel ağırlıklarla). Hazır skor ve kararlılık skoru `results/mcrc_run/` ile **birebir aynı** (Spearman 1,0, en büyük fark 0); seçilen 26 varyant aynı.
* **Defter 01:** GPU'suz, ayrı bir Python 3.10 ortamında hatasız çalıştı; çıktılarıyla kayıtlıdır.
* **Defter 02:** çıktısız kayıtlıdır. Hücrelerin GPU gerektirmeyen kısmı (hazır çıktıyla karşılaştırma, model dosyası, mühür/doğrulama, sahte ölçümle `compare`) gerçek bir işin çıktısıyla çalıştırıldı. GPU'lu çalıştırma hücresi ise bu makinede iki kez başarılı koştu, ancak sonraki denemelerde makinenin boş sanal belleği düşünce hata verdi (aşağıya bakın); bu yüzden defterde saklı bir çıktısı yoktur.
* **Yerel ağırlıklarla** doğrulandı. Aynı sonucun sizin makinenizde HF'den inen ağırlıklarla çıkıp çıkmadığı doğrulanmadı (özellikle SaProt; yukarıya bakın).

## Sorun giderme (Windows, 8 GB GPU)

Boru hattı üç 650M-parametreli modeli sırayla yükler. Windows'ta **boş sanal bellek (commit) yaklaşık 7–8 GB'ın altına** inerse şu hatalardan biri görülebilir: `os error 1455` (disk belleği dosyası çok küçük),
`CUDA out of memory` (GPU'da yer olduğu hâlde, küçük bir istekte) veya `0xC0000005` çıkış kodu. Bunlar koddaki bir hata değil, sistem belleğinin yetmemesidir. Çözüm: gereksiz uygulamaları (emülatör, sanal makine, tarayıcı) kapatmak
veya sayfa dosyasını büyütmek. Kontrol: Görev Yöneticisi → Performans → Bellek → "Taahhüt edilen" (Committed). Defter 02'de ayrıca kernel içinde `torch` yüklenmez; çünkü ek bir CUDA bağlamı bu belleği daraltır.

## Açık kararlar ve eksikler

* **Süzgeç tanımı:** 1.501 (katalitik + bağlanma birleşimi, 79 konum) / 532 (yalnız 8 katalitik) / 741 (motif 578–585) varyant; ekip ve mentor kararı.
* **Listenin kendisi:** sınır bayraklı bir varyant (S550M) ve hazır skor kolunda tek konumda üç varyant (F689) var; liste **mühürlenmedi**, harici zaman damgası (OSF/Zenodo) yok.
* **Kontroller:** pozitif kontrol K1106R mi K1106W mu; "iyi" eşiği (laboratuvarda ≥ 1,5×WT, kıyas verisinde bazen > WT); pozitif kontrol kuralı ("en az biri") istatistiksel olarak gevşek.
* **Numaralandırma:** Q6QQP7 kaydı A9WIU3'e göre bir kayık; plazmit numaralandırması laboratuvardan önce kontrol edilmeli (araçta WT harf kapısı var).
* **Ölçüm biçimi:** gerçek plaka okuyucu dosyaları araca henüz gösterilmedi; ıslak lab modülleri yalnız sentetik veriyle sınandı.
* **Başarı olasılığı:** rastgele değişikliğin başarı oranı (p0) enzimden enzime çok değişir (240 panelde ortalama %9,7, medyan ≈ %1); gerçekçi beklenti %40–70 aralığında hesaplandı, laboratuvar belirleyecek.
* **Veri lisansları:** `results/benchmark/` altındaki tablolar herkese açık veri kümelerinden türetilmiştir (PafA: OSF, MIT; SrIRED: CC-BY; PcIRED: lrDMS, Zenodo, lisansı bu depoda doğrulanmadı). Yeniden dağıtmadan önce kaynak lisansları kontrol edilmeli.
* **Depo lisansı:** eklenmedi; karar ekibindir (lisans yokken varsayılan olarak tüm haklar saklıdır).

## Depo haritası

| Yol | İçerik |
|---|---|
| `mcrc_tool/` | araç: özellikler, seçim, mühür, rapor, ıslak lab karşılaştırması, tasarım hesaplayıcı, API (v0.2.1) |
| `vendor/scale`, `vendor/mcrc` | ölçek çalışmasının ve ilk fizibilite testinin özellik/model kodu (yollar ortam değişkenli) |
| `models/` | eğitilmiş kararlılık modeli, alan referansı |
| `results/` | MCR-C çıktısı (`mcrc_run/`), geriye dönük sıra tablosu, bağımsız sınav tabloları (`benchmark/`) |
| `notebooks/` | 01: sonuçlar (GPU yok), 02: boru hattı (GPU) |
| `docs/` | **kod rehberi (PDF: `MCR-C_Kod_Rehberi.pdf`, kodu inceleyecek kişi için önce bunu okuyun)**, sistem ve neden belgesi (PDF), araç README'si, protokol değişikliği v8.0 ve mühür özetleri, `ai_log.md`, `decisions.md` |
| `tests/` | birim testleri (ProteinMPNN ve GPU testleri `--runslow` ile) |

Ayrıntılı araç belgesi: `docs/ARAC_README.md`, şartname: `SPEC.md`.
