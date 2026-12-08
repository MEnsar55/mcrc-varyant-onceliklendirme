# Değişiklik kaydı

## [dev] 2026-12-08 (öğleden sonra): neden analizi, H4 ve yeni enzim doğrulaması
- Eklendi: yedi betimsel "neden" analizi (`docs/v10/why/`), H4 iki turlu strateji keşif simülasyonu ve kilidi (`protocols/locks/v10/`, `docs/v10/H4_RAPOR.md`): S1 öldürüldü, S2 belirsiz.
- Eklendi: yeni enzim doğrulama kilidi (`validation/locks/fresh/`, tag `lock/fresh-2026-12-08`). Sonuçlar (SHP2 ve TEV) lisans nedeniyle depoda yoktur; yerelde `Plan/Plan_v10/fresh/`.
- Düzeltildi: Liu 2016 seçilim yöntemi (β-alanin oksotrofisi, 37 °C; 57 °C ve titre ifadesi desteklenmiyor); belgelerde düzeltme ve yedekler yerelde, `docs/v9/DUZELTME_LIU2016_2026-12-08.md`.

## [dev] 2026-12-08: v9 çalışması, dış doğrulamalar, git düzeni
- Eklendi: iki kilitli dış doğrulama (GOase: `lock/external-validation-2026-12-08`, `result/external-validation-2026-12-08`; AmiE: `lock/amie-2026-12-08`, `result/amie-2026-12-08`).
- Eklendi: v9 bileşenleri (`v9/`): kanıt altyapısı (evidence), veto ve seçim (veto_select), LOR hipotez kolu (lor_arm; Stage 0 kapattı), laboratuvar sonrası protokol (postlab; genişletme kuralı öldürüldü), kararlılık politikası ve ThermoMPNN duman testi (thermompnn_smoke), birleşik aday sistem (system; aday liste mühürsüz), etiket kıtlığı deneyleri (labelscarcity).
- Eklendi: kilit dosyaları ve sapmalar (`protocols/locks/v9/`), raporlar (`docs/v9/`), küçük sonuç dosyaları (`results/v9/`), Liu 2016 düzeltme kaydı (`docs/v9/DUZELTME_LIU2016_2026-12-08.md`).
- Eklendi: kilit denetimi (`tools/verify_locks.py`, `.githooks/pre-commit`, `.github/workflows/locks.yml`) ve `docs/GIT_DUZENI.md`.
- Değişmedi: `mcrc_tool/`, `vendor/`, `models/`; `main` dondurulmuş referanstır (v0.2.1).

## [main] 0.2.1 (commit 85a0cd7)
- Dondurulmuş referans: aracın MCR-C çıktısı, sonuç ve pipeline defterleri, kod rehberi.
