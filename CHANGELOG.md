# Değişiklik kaydı

## [dev] 2026-12-08: v9 çalışması, dış doğrulamalar, git düzeni
- Eklendi: iki kilitli dış doğrulama (GOase: `lock/external-validation-2026-12-08`, `result/external-validation-2026-12-08`; AmiE: `lock/amie-2026-12-08`, `result/amie-2026-12-08`).
- Eklendi: v9 bileşenleri (`v9/`): kanıt altyapısı (evidence), veto ve seçim (veto_select), LOR hipotez kolu (lor_arm; Stage 0 kapattı), laboratuvar sonrası protokol (postlab; genişletme kuralı öldürüldü), kararlılık politikası ve ThermoMPNN duman testi (thermompnn_smoke), birleşik aday sistem (system; aday liste mühürsüz), etiket kıtlığı deneyleri (labelscarcity).
- Eklendi: kilit dosyaları ve sapmalar (`protocols/locks/v9/`), raporlar (`docs/v9/`), küçük sonuç dosyaları (`results/v9/`), Liu 2016 düzeltme kaydı (`docs/v9/DUZELTME_LIU2016_2026-12-08.md`).
- Eklendi: kilit denetimi (`tools/verify_locks.py`, `.githooks/pre-commit`, `.github/workflows/locks.yml`) ve `docs/GIT_DUZENI.md`.
- Değişmedi: `mcrc_tool/`, `vendor/`, `models/`; `main` dondurulmuş referanstır (v0.2.1).

## [main] 0.2.1 (commit 85a0cd7)
- Dondurulmuş referans: aracın MCR-C çıktısı, sonuç ve pipeline defterleri, kod rehberi.
