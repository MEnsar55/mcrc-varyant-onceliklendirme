"""Sıralama skorlarını ıslak lab ölçümüyle karşılaştırma.

Girdi:
  scores : variants.csv benzeri tablo (variant + `skor_*` sütunları; yüksek skor = daha iyi)
  meas   : measurements.to_ratio çıktısı (variant, ratio, n_rep, control, ...)

ÖNEMLİ: Ölçülen varyantlar kollardan tabakalı örneklenmiştir (rastgele değildir). Buradaki ρ ve AUC
yalnız ölçülen örnek içindir; tüm varyant evrenine genellenemez.

Her skor sütunu bir "kol"dur (skor_zs_rank -> kol "zs_rank"). Kol bazında hesaplananlar:
  - Spearman ρ (ortalama sıra; eşitlikler dahil) ve iki %95 bootstrap GA:
      * varyant bootstrap'i (varyantlar yerine koyarak çekilir),
      * konum bootstrap'i (konumlar çekilir, o konumdaki tüm varyantlar birlikte gelir; daha temkinli)
  - AUC: "ratio >= eşik" olan varyantları skorla ayırma (sıra tabanlı / Mann-Whitney)
  - S_k, H_k: kolun KENDİ skoruyla, ölçülenler içinde ilk k; S_k = en az biri eşik üstü mü,
    H_k = kaç tanesi eşik üstü; en iyi oran; rastgele beklenti (hipergeometrik, ölçülen kümeden)
"""
import re
from math import comb

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from . import definitions as D
from . import numbering
from .numbering import NumberingError  # noqa: F401  (compare.NumberingError: numaralandırma kapısı hatası)

CI_LEVEL = (2.5, 97.5)
# Tanımlar tek dosyada (definitions.py); burada yalnız eski adlar korunur (geriye uyumluluk).
NEG_CONTROL_MAX = D.NEG_CONTROL_MAX  # ölü kontrol oranı bunu aşarsa deney geçersiz
MIN_N = D.MIN_N
MIN_POSITIONS = D.MIN_POSITIONS


# --------------------------------------------------------------------------- küçük yardımcılar
def _num(x):
    """JSON'a uygun sayı: NaN -> None, numpy -> python float."""
    if x is None:
        return None
    x = float(x)
    return None if np.isnan(x) else x


def _parse_position(variant):
    """'N940V' -> 940. Konum bulunamazsa None."""
    m = re.search(r"\d+", str(variant))
    return int(m.group()) if m else None


def _spearman(x, y):
    """Spearman ρ = sıraların Pearson korelasyonu (eşitlikte ortalama sıra). Sabit girdide NaN."""
    rx, ry = rankdata(x), rankdata(y)
    rx, ry = rx - rx.mean(), ry - ry.mean()
    denom = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / denom) if denom > 0 else np.nan


def _spearman_many(xs, ys):
    """Birçok yeniden örneklem için ρ (satır başına bir örneklem). Sabit satır -> NaN."""
    rx = rankdata(xs, axis=1)
    ry = rankdata(ys, axis=1)
    rx = rx - rx.mean(axis=1, keepdims=True)
    ry = ry - ry.mean(axis=1, keepdims=True)
    denom = np.sqrt((rx ** 2).sum(axis=1) * (ry ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(denom > 0, (rx * ry).sum(axis=1) / denom, np.nan)


def _percentile_ci(draws, n_boot):
    """Geçerli (NaN olmayan) bootstrap çekimlerinden %95 aralık; çekimlerin yarısından azı geçerliyse (None, None)."""
    draws = np.asarray(draws, float)
    draws = draws[~np.isnan(draws)]
    if len(draws) < max(10, n_boot // 2):
        return [None, None]
    lo, hi = np.percentile(draws, CI_LEVEL)
    return [float(lo), float(hi)]


def _auc(score, is_pos):
    """Sıra tabanlı AUC (Mann-Whitney U / (n_poz * n_neg)); eşit skorlar ortalama sıra alır."""
    is_pos = np.asarray(is_pos, bool)
    n_pos, n_neg = int(is_pos.sum()), int((~is_pos).sum())
    if n_pos == 0 or n_neg == 0:
        return np.nan
    ranks = rankdata(score)
    return float((ranks[is_pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


# --------------------------------------------------------------------------- bootstrap
def _bootstrap_variants(x, y, n_boot, rng):
    """Varyantlar yerine koyarak çekilir; her çekimde ρ yeniden hesaplanır."""
    n = len(x)
    idx = rng.integers(0, n, size=(n_boot, n))
    return _spearman_many(x[idx], y[idx])


def _bootstrap_positions(x, y, positions, n_boot, rng):
    """Konumlar yerine koyarak çekilir; seçilen konumun TÜM varyantları örnekleme girer (küme bootstrap)."""
    uniq = np.unique(positions)
    groups = [np.flatnonzero(positions == p) for p in uniq]
    draws = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, len(groups), size=len(groups))
        idx = np.concatenate([groups[i] for i in pick])
        draws[b] = _spearman(x[idx], y[idx])
    return draws


# --------------------------------------------------------------------------- rastgele beklenti
def hypergeom_expectations(n_total, n_hits, k, observed_h=None):
    """Ölçülen n_total varyantın n_hits tanesi eşik üstüyse, rastgele k varyant seçince:
       expected_h = k * n_hits / n_total          (beklenen isabet sayısı)
       expected_s = P(en az 1 isabet) = 1 - C(N-K, k) / C(N, k)
       p_h_ge_obs = P(H >= observed_h)           (observed_h verilirse)"""
    k = min(k, n_total)
    total = comb(n_total, k)
    p_none = comb(n_total - n_hits, k) / total
    result = dict(expected_h=k * n_hits / n_total, expected_s=1.0 - p_none)
    if observed_h is not None:
        tail = sum(comb(n_hits, h) * comb(n_total - n_hits, k - h)
                   for h in range(observed_h, min(k, n_hits) + 1))
        result["p_h_ge_obs"] = tail / total
    return result


def _top_k_stats(df, score_col, k, threshold):
    """Kolun kendi skoruyla ilk k (ölçülenler içinde) için S_k, H_k, en iyi oran, rastgele beklenti."""
    # Eşit skorda sıra deterministik olsun diye varyant adıyla ikincil sıralama
    ordered = df.sort_values([score_col, "variant"], ascending=[False, True])
    n = len(ordered)
    k_eff = min(k, n)
    top = ordered.head(k_eff)
    hits = int(D.is_improver(top["ratio"], threshold).sum())
    n_hits = int(D.is_improver(df["ratio"], threshold).sum())
    expect = hypergeom_expectations(n, n_hits, k_eff, observed_h=hits)
    tie_at_cutoff = bool(k_eff < n and ordered[score_col].iloc[k_eff - 1] == ordered[score_col].iloc[k_eff])
    return dict(
        k=k, k_eff=k_eff, S=hits >= 1, H=hits,
        best_ratio=_num(top["ratio"].max()),
        top_variants=top["variant"].tolist(),
        expected_h=_num(expect["expected_h"]),
        expected_s=_num(expect["expected_s"]),
        p_h_ge_obs=_num(expect["p_h_ge_obs"]),
        tie_at_cutoff=tie_at_cutoff,
    )


# --------------------------------------------------------------------------- kontroller
def _check_pos_rule(pos_rule):
    if pos_rule not in D.POS_CONTROL_RULES:
        raise ValueError(f"pos_rule {D.POS_CONTROL_RULES} değerlerinden biri olmalı (verilen: {pos_rule!r}).")
    return pos_rule


def check_controls(meas, threshold=D.IMPROVER_RATIO, neg_max=D.NEG_CONTROL_MAX, pos_rule=D.POS_CONTROL_RULE):
    """Kontrol kapısı: pozitif kontrol kuralı veya ölü kontrol kuralı başarısızsa yorum engellenir.
      pos_rule="any" (varsayılan; lab paketi karar kuralı): pozitif kontrollerin EN AZ BİRİ oran >= eşik olmalı; hiçbiri değilse engellenir.
      pos_rule="all" (v0.2.0 kod davranışı): HER pozitif kontrol oran >= eşik olmalı; biri bile altındaysa engellenir.
      Ölü kontrol: oran <= neg_max olmalı (her ölü kontrol için).
    Dönüş: dict(interpret_blocked, block_reasons, controls={varyant: {type, ratio}}, missing=[...], pos_rule, pos_failed=[...], pos_passed=[...])"""
    _check_pos_rule(pos_rule)
    reasons, controls, missing = [], {}, []
    pos_failed, pos_passed = [], []
    if "control" not in meas.columns:
        meas = meas.assign(control="")
    for kind, label in (("pos", "Pozitif"), ("neg", "Ölü (negatif)")):
        sub = meas[meas["control"] == kind]
        if sub.empty:
            missing.append(kind)
            continue
        for r in sub.itertuples():
            controls[r.variant] = dict(type=kind, ratio=_num(r.ratio))
            if kind == "pos":
                (pos_passed if D.is_improver(r.ratio, threshold) else pos_failed).append((r.variant, float(r.ratio)))
            if kind == "neg" and r.ratio > neg_max:
                reasons.append(f"{label} kontrol '{r.variant}' oranı {r.ratio:.2f} > {neg_max:g}: "
                               "arka plan/kirlenme olabilir, sonuçlar yorumlanmamalı.")
    if pos_failed:
        if pos_rule == "all":
            for v, ratio in pos_failed:
                reasons.append(f"Pozitif kontrol '{v}' oranı {ratio:.2f} < eşik {threshold:g}: "
                               "deneyde beklenen aktivite görülmedi, sonuçlar yorumlanmamalı.")
        elif not pos_passed:
            shown = ", ".join(f"'{v}' {ratio:.2f}" for v, ratio in pos_failed)
            reasons.append(f"Pozitif kontrollerin hiçbiri eşiği geçmedi (eşik {threshold:g}; {shown}): "
                           "deneyde beklenen aktivite görülmedi, sonuçlar yorumlanmamalı.")
    return dict(interpret_blocked=bool(reasons), block_reasons=reasons, controls=controls, missing=missing,
                pos_rule=pos_rule, pos_failed=[v for v, _ in pos_failed], pos_passed=[v for v, _ in pos_passed])


# --------------------------------------------------------------------------- ana işlev
def _warn(code, level, message, arm=None):
    return dict(code=code, level=level, message=message, arm=arm)


def _prepare_scores(scores):
    if not isinstance(scores, pd.DataFrame):
        scores = pd.read_csv(scores)
    if "variant" not in scores.columns:
        raise ValueError("Skor tablosunda 'variant' sütunu yok.")
    score_cols = [c for c in scores.columns if c.startswith("skor_")]
    if not score_cols:
        raise ValueError("Skor tablosunda 'skor_' ile başlayan sütun yok (ör. skor_zs_rank, skor_activity).")
    if scores["variant"].duplicated().any():
        dup = scores.loc[scores["variant"].duplicated(), "variant"].tolist()[:5]
        raise ValueError(f"Skor tablosunda tekrarlanan varyantlar var: {dup}")
    return scores, score_cols


def _prepare_meas(meas):
    for col in ("variant", "ratio"):
        if col not in meas.columns:
            raise ValueError(f"Ölçüm tablosunda '{col}' sütunu yok (measurements.to_ratio çıktısı verin).")
    meas = meas.copy()
    if "control" not in meas.columns:
        meas["control"] = ""
    if "n_rep" not in meas.columns:
        meas["n_rep"] = 1
    if meas["variant"].duplicated().any():
        dup = meas.loc[meas["variant"].duplicated(), "variant"].tolist()[:5]
        raise ValueError(f"Ölçüm tablosunda varyant başına birden fazla satır var ({dup}); "
                         "önce measurements.to_ratio ile birleştirin.")
    return meas


def _analyze_arm(data, score_col, threshold, ks, n_boot, seed):
    """Tek kol (skor sütunu) için tüm metrikler. `data`: variant, position, ratio, skor sütunu (NaN'sız)."""
    x = data[score_col].to_numpy(float)
    y = data["ratio"].to_numpy(float)
    positions = data["position"].to_numpy()
    n = len(data)
    n_pos = len(np.unique(positions[~pd.isna(positions)])) if n else 0

    rho = _spearman(x, y) if n >= 3 else np.nan
    ci_variant = ci_position = [None, None]
    if n >= 3:
        rng = np.random.default_rng(seed)  # her kol aynı tohumla başlar: kolun sonucu diğerlerinden bağımsız
        ci_variant = _percentile_ci(_bootstrap_variants(x, y, n_boot, rng), n_boot)
        if n_pos >= 2 and not pd.isna(positions).any():
            ci_position = _percentile_ci(
                _bootstrap_positions(x, y, positions.astype(int), n_boot, rng), n_boot)

    is_hit = D.is_improver(y, threshold)
    return dict(
        n=n, n_hits=int(is_hit.sum()), n_positions=int(n_pos),
        spearman=dict(rho=_num(rho), ci_variant=ci_variant, ci_position=ci_position),
        auc=_num(_auc(x, is_hit)),
        top_k=[_top_k_stats(data, score_col, k, threshold) for k in ks],
    )


def compare(scores, meas, threshold=D.IMPROVER_RATIO, ks=(1, 2, 3, 5), n_boot=2000, seed=0, neg_max=D.NEG_CONTROL_MAX,
            pos_rule=D.POS_CONTROL_RULE, check_numbering=True):
    """Skorları ölçümle karşılaştırır. Dönüş (JSON'a yazılabilir dict):
      threshold, n_measured, n_hits, n_positions, n_unmatched,
      interpret_blocked, block_reasons, controls, pos_control_rule,
      arms: {kol: {n, n_hits, n_positions, spearman{rho, ci_variant, ci_position}, auc, top_k[...]}},
      warnings: [{code, level, message, arm}], note
    pos_rule: pozitif kontrol kuralı ("any": en az biri eşiği geçmeli = lab paketi, varsayılan; "all": hepsi, v0.2.0 davranışı).
    check_numbering: ölçüm adlarının WT harfi skor tablosundaki aynı konumla uyuşmalı; uyuşmazlıkta NumberingError (ValueError alt sınıfı).
    """
    _check_pos_rule(pos_rule)
    scores, score_cols = _prepare_scores(scores)
    meas = _prepare_meas(meas)
    if check_numbering:
        numbering.check_names(meas["variant"], numbering.wt_map_from_table(scores), context="ölçüm adları ve skor tablosu")
    control_info = check_controls(meas, threshold, neg_max, pos_rule)

    normal = meas[meas["control"] == ""]
    in_scores = normal["variant"].isin(scores["variant"])
    unmatched = normal.loc[~in_scores, "variant"].tolist()
    keep_cols = ["variant", "ratio", "n_rep"]
    data = normal[in_scores][keep_cols].merge(scores, on="variant", how="left")
    if data.empty:
        raise ValueError("Ölçülen varyantlarla skor tablosu arasında eşleşen varyant yok. "
                         "Varyant adı biçimlerini (ör. N940V) kontrol edin.")
    if "position" in data.columns:
        data["position"] = data["position"].where(~data["position"].isna(), data["variant"].map(_parse_position))
    else:
        data["position"] = data["variant"].map(_parse_position)

    n = len(data)
    n_hits = int(D.is_improver(data["ratio"], threshold).sum())
    n_positions = int(data["position"].dropna().nunique())

    warns = []
    if n < MIN_N:
        warns.append(_warn("N_SMALL", "warn", f"Ölçülen varyant sayısı küçük (n={n} < {MIN_N}); "
                           "ρ ve AUC güvenilir değildir, güven aralıkları çok geniştir."))
    if n_positions < MIN_POSITIONS:
        warns.append(_warn("FEW_POSITIONS", "warn", f"Ölçülenler yalnız {n_positions} farklı konumdan "
                           f"(< {MIN_POSITIONS}); konum bazlı güven aralığı anlamlı değildir."))
    if n_hits == 0:
        warns.append(_warn("NO_HITS", "warn", f"Hiçbir varyant eşiği (oran >= {threshold:g}) geçmedi; "
                           "skorların isabet yakalama gücü bu veriyle değerlendirilemez."))
    if unmatched:
        shown = ", ".join(unmatched[:5]) + (" ..." if len(unmatched) > 5 else "")
        warns.append(_warn("UNMATCHED_VARIANTS", "warn", f"{len(unmatched)} ölçülen varyant skor tablosunda yok "
                           f"ve analize alınmadı: {shown}"))
    for kind, label in (("pos", "pozitif"), ("neg", "ölü")):
        if kind in control_info["missing"]:
            warns.append(_warn("NO_CONTROL_" + kind.upper(), "warn",
                               f"Ölçümde {label} kontrol yok; deney geçerliliği denetlenemedi."))
    if control_info["pos_failed"] and control_info["pos_passed"] and pos_rule == "any":
        warns.append(_warn("POS_CONTROL_PARTIAL", "warn",
                           f"Bazı pozitif kontroller eşiğin altında ({', '.join(control_info['pos_failed'])}); lab paketi kuralına göre "
                           f"en az biri geçtiği için ({', '.join(control_info['pos_passed'])}) sonuçlar yorumlanabilir, ama düzenek tutarlılığı kontrol edilmeli. "
                           "Katı kural için pos_rule='all'."))
    if control_info["interpret_blocked"]:
        warns.append(_warn("CONTROL_FAILED", "critical", "Kontrol denetimi başarısız; sonuçlar yorumlanmamalı."))

    arms = {}
    for col in score_cols:
        arm = col[len("skor_"):]
        arm_data = data[data[col].notna()]
        if len(arm_data) < n:
            warns.append(_warn("MISSING_SCORES", "info",
                               f"{n - len(arm_data)} ölçülen varyantın '{arm}' skoru yok; bu kolda kullanılmadı.", arm))
        if len(arm_data) == 0:
            continue
        if len(arm_data) < n and len(arm_data) < MIN_N:
            warns.append(_warn("N_SMALL", "warn", f"'{arm}' kolunda n={len(arm_data)} < {MIN_N}.", arm))
        if arm_data[col].nunique() <= 1:
            warns.append(_warn("SCORE_CONSTANT", "warn",
                               f"'{arm}' skoru tüm ölçülen varyantlarda aynı; sıralama bilgisi yok, ρ/AUC anlamsız.", arm))
        result = _analyze_arm(arm_data, col, threshold, ks, n_boot, seed)
        result["score_col"] = col
        arms[arm] = result

    return dict(
        threshold=threshold, n_measured=n, n_hits=n_hits, n_positions=n_positions,
        n_unmatched=len(unmatched), unmatched_variants=unmatched,
        interpret_blocked=control_info["interpret_blocked"],
        block_reasons=control_info["block_reasons"],
        controls=control_info["controls"], pos_control_rule=pos_rule,
        arms=arms, warnings=warns,
        note=("Ölçülen varyantlar kollardan tabakalı örneklenmiştir; sonuçlar yalnız bu örnek içindir, "
              "tüm varyant evrenine genellenemez."),
    )
