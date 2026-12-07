"""compare.py testleri. Önemli kısım: sonuçlar scipy/sklearn ve kaba kuvvet (brute-force) ile
bağımsız olarak yeniden hesaplanır; planted-signal ve null sentetik verilerle bilinen cevap sınanır."""
import itertools
import json
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from sklearn.metrics import roc_auc_score

from mcrc_tool import compare as C
from mcrc_tool import measurements as M


# ------------------------------------------------------------------ sentetik veri yardımcıları
def make_data(scores, ratios, positions=None, arm="a"):
    """scores/ratios aynı uzunlukta diziler -> (scores_df, meas_df). Varyantlar 'A{konum}{i}' biçiminde adlandırılır."""
    n = len(scores)
    if positions is None:
        positions = np.arange(100, 100 + n)
    names = [f"N{p}{chr(65 + i % 20)}" for i, p in enumerate(positions)]
    names = [f"{nm}{i}" if names.count(nm) > 1 else nm for i, nm in enumerate(names)]
    sc = pd.DataFrame({"variant": names, f"skor_{arm}": scores})
    me = pd.DataFrame({"variant": names, "ratio": ratios, "n_rep": 1, "control": ""})
    return sc, me


def planted(n_pos=20, per_pos=4, seed=0, noise=0.3):
    """Ratio skorla monoton ilişkili (planted signal)."""
    rng = np.random.default_rng(seed)
    positions = np.repeat(np.arange(100, 100 + n_pos), per_pos)
    score = rng.normal(size=len(positions))
    ratio = np.exp(0.8 * score + rng.normal(0, noise, len(positions)))
    return make_data(score, ratio, positions)


def null(n_pos=20, per_pos=3, seed=0):
    """Skor ve ratio birbirinden bağımsız."""
    rng = np.random.default_rng(seed)
    positions = np.repeat(np.arange(100, 100 + n_pos), per_pos)
    score = rng.normal(size=len(positions))
    ratio = np.exp(rng.normal(0.3, 0.6, len(positions)))
    return make_data(score, ratio, positions)


# ------------------------------------------------------------------ ρ ve AUC: bağımsız doğrulama
@pytest.mark.parametrize("seed", range(5))
def test_spearman_matches_scipy_including_ties(seed):
    rng = np.random.default_rng(seed)
    n = 40
    score = np.round(rng.normal(size=n), 1)       # eşitlik üretir
    ratio = np.round(np.exp(rng.normal(size=n)), 1)
    sc, me = make_data(score, ratio)
    res = C.compare(sc, me, n_boot=50)["arms"]["a"]
    assert len(set(score)) < n and len(set(ratio)) < n  # gerçekten eşitlik var
    assert res["spearman"]["rho"] == pytest.approx(stats.spearmanr(score, ratio).statistic, abs=1e-12)


@pytest.mark.parametrize("seed", range(5))
def test_auc_matches_sklearn_including_ties(seed):
    rng = np.random.default_rng(100 + seed)
    n = 50
    score = np.round(rng.normal(size=n), 1)
    ratio = np.round(np.exp(rng.normal(0.3, 0.6, n)), 2)
    sc, me = make_data(score, ratio)
    res = C.compare(sc, me, threshold=1.5, n_boot=50)["arms"]["a"]
    y = ratio >= 1.5
    assert 0 < y.sum() < n
    assert res["auc"] == pytest.approx(roc_auc_score(y, score), abs=1e-12)


def test_variant_and_position_ci_match_independent_scipy_bootstrap():
    """Aynı tohumla çekimleri yeniden üretip scipy.spearmanr ile döngüde hesaplar; GA'lar birebir aynı olmalı."""
    sc, me = planted(n_pos=8, per_pos=3, seed=11)
    score, ratio = sc["skor_a"].to_numpy(), me["ratio"].to_numpy()
    positions = np.repeat(np.arange(100, 108), 3)
    B, seed = 300, 5
    res = C.compare(sc, me, n_boot=B, seed=seed)["arms"]["a"]["spearman"]

    rng = np.random.default_rng(seed)
    n = len(score)
    idx = rng.integers(0, n, size=(B, n))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v = [stats.spearmanr(score[i], ratio[i]).statistic for i in idx]
    assert res["ci_variant"] == pytest.approx(np.percentile(v, [2.5, 97.5]), abs=1e-9)

    groups = [np.flatnonzero(positions == p) for p in np.unique(positions)]
    p_draws = []
    for _ in range(B):
        pick = rng.integers(0, len(groups), size=len(groups))
        i = np.concatenate([groups[g] for g in pick])
        p_draws.append(stats.spearmanr(score[i], ratio[i]).statistic)
    assert res["ci_position"] == pytest.approx(np.percentile(p_draws, [2.5, 97.5]), abs=1e-9)


# ------------------------------------------------------------------ hipergeometrik rastgele beklenti
def brute_force_random(ratios, threshold, k):
    """Tüm k'lı alt kümeleri sayar: (E[H], P(H>=1), {h: P(H>=h)})."""
    hit = np.asarray(ratios) >= threshold
    subsets = list(itertools.combinations(range(len(hit)), k))
    hs = np.array([hit[list(s)].sum() for s in subsets])
    return hs.mean(), (hs >= 1).mean(), lambda h: (hs >= h).mean()


@pytest.mark.parametrize("ratios", [
    [2.0, 0.5, 0.2, 1.6, 0.9, 0.1, 1.5, 0.3],      # N=8, K=3 (1.5 eşik dahil)
    [3.0, 2.0, 1.0, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3],  # N=9, K=2
    [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],                 # N=6, K=0
    [2.0, 2.5, 3.0, 1.6, 1.7, 5.0, 9.0],            # N=7, K=7
])
def test_hypergeometric_expectation_matches_brute_force(ratios):
    n = len(ratios)
    score = np.arange(n, 0, -1, dtype=float)  # sıralama: dizinin kendi sırası
    sc, me = make_data(score, ratios)
    res = C.compare(sc, me, threshold=1.5, ks=(1, 2, 3, 5), n_boot=20)["arms"]["a"]
    for t in res["top_k"]:
        k = t["k_eff"]
        e_h, e_s, tail = brute_force_random(ratios, 1.5, k)
        assert t["expected_h"] == pytest.approx(e_h, abs=1e-12)
        assert t["expected_s"] == pytest.approx(e_s, abs=1e-12)
        assert t["p_h_ge_obs"] == pytest.approx(tail(t["H"]), abs=1e-12)


def test_top_k_S_H_best_ratio_by_hand():
    # skor sırası: v1 > v2 > v3 > v4 > v5 > v6
    ratios = [0.4, 1.8, 0.2, 1.6, 0.1, 0.9]
    sc = pd.DataFrame({"variant": [f"A{i}B" for i in range(1, 7)], "skor_a": [6, 5, 4, 3, 2, 1]})
    me = pd.DataFrame({"variant": sc["variant"], "ratio": ratios})
    top = {t["k"]: t for t in C.compare(sc, me, ks=(1, 2, 3, 5, 10), n_boot=20)["arms"]["a"]["top_k"]}
    assert (top[1]["S"], top[1]["H"], top[1]["best_ratio"]) == (False, 0, 0.4)
    assert (top[2]["S"], top[2]["H"], top[2]["best_ratio"]) == (True, 1, 1.8)
    assert (top[3]["S"], top[3]["H"]) == (True, 1)
    assert (top[5]["H"], top[5]["best_ratio"]) == (2, 1.8)
    assert top[10]["k_eff"] == 6 and top[10]["H"] == 2  # k > n -> n ile sınırlanır
    assert top[2]["top_variants"] == ["A1B", "A2B"]


def test_each_arm_uses_its_own_score_among_measured():
    ratios = [2.0, 0.1, 0.1, 0.1, 0.1, 0.1]
    names = [f"A{i}B" for i in range(1, 7)]
    sc = pd.DataFrame({"variant": names,
                       "skor_good": [6, 5, 4, 3, 2, 1],      # en yüksek skor = isabet
                       "skor_bad": [1, 2, 3, 4, 5, 6]})      # isabet en altta
    me = pd.DataFrame({"variant": names, "ratio": ratios})
    arms = C.compare(sc, me, ks=(1,), n_boot=20)["arms"]
    assert arms["good"]["top_k"][0]["S"] is True and arms["bad"]["top_k"][0]["S"] is False
    assert arms["good"]["auc"] == 1.0 and arms["bad"]["auc"] == 0.0


# ------------------------------------------------------------------ planted signal ve null
def test_planted_signal_high_rho_ci_excludes_zero():
    sc, me = planted(seed=1)
    res = C.compare(sc, me, threshold=1.5, n_boot=500, seed=2)
    arm = res["arms"]["a"]
    assert arm["spearman"]["rho"] > 0.8
    assert arm["spearman"]["ci_variant"][0] > 0
    assert arm["spearman"]["ci_position"][0] > 0
    assert arm["auc"] > 0.9
    assert arm["top_k"][0]["S"] is True and arm["top_k"][-1]["H"] >= 2
    assert res["interpret_blocked"] is False


def test_null_ci_includes_zero_and_auc_near_half_over_many_seeds():
    rhos, aucs, cover_v, cover_p = [], [], [], []
    for s in range(150):
        # 30 konum: küme bootstrap'in kapsaması az kümede (~20) nominalin biraz altındadır (bkz. kapsama notu)
        sc, me = null(n_pos=30, seed=s)
        arm = C.compare(sc, me, threshold=1.5, n_boot=200, seed=s)["arms"]["a"]
        rhos.append(arm["spearman"]["rho"])
        aucs.append(arm["auc"])
        lo, hi = arm["spearman"]["ci_variant"]
        cover_v.append(lo <= 0 <= hi)
        lo, hi = arm["spearman"]["ci_position"]
        cover_p.append(lo <= 0 <= hi)
    assert abs(np.mean(rhos)) < 0.05           # ρ'nın ortalaması ~0
    assert abs(np.mean(aucs) - 0.5) < 0.03     # AUC ortalaması ~0.5
    # %95 GA'nın nominal kapsaması ~0.95; küçük örneklemde biraz altına inebilir
    assert np.mean(cover_v) >= 0.88
    assert np.mean(cover_p) >= 0.88
    print(f"\nnull: mean rho={np.mean(rhos):.4f}, mean AUC={np.mean(aucs):.4f}, "
          f"CI(variant) covers 0: {np.mean(cover_v):.3f}, CI(position) covers 0: {np.mean(cover_p):.3f}")


def test_null_single_dataset_ci_includes_zero():
    sc, me = null(seed=3)
    arm = C.compare(sc, me, n_boot=1000, seed=0)["arms"]["a"]
    lo, hi = arm["spearman"]["ci_variant"]
    assert lo < 0 < hi


def test_null_hit_capture_matches_random_expectation_on_average():
    """Skor bilgisiz ise S_3 başarı oranı, rastgele beklentiye (hipergeometrik) yakın olmalı."""
    hits, expected = [], []
    for s in range(300):
        sc, me = null(seed=1000 + s)
        t = {x["k"]: x for x in C.compare(sc, me, ks=(3,), n_boot=10)["arms"]["a"]["top_k"]}[3]
        hits.append(t["S"])
        expected.append(t["expected_s"])
    assert abs(np.mean(hits) - np.mean(expected)) < 0.06


def test_position_ci_is_wider_when_positions_cluster():
    """Değerler konuma göre kümeleniyorsa, konum bootstrap'i varyant bootstrap'inden daha temkinli (geniş) olmalı."""
    rng = np.random.default_rng(7)
    n_pos, per_pos = 12, 6
    positions = np.repeat(np.arange(100, 100 + n_pos), per_pos)
    pos_effect = rng.normal(size=n_pos)
    pos_effect2 = 0.5 * pos_effect + rng.normal(size=n_pos)
    score = np.repeat(pos_effect, per_pos) + rng.normal(0, 0.05, len(positions))
    ratio = np.exp(np.repeat(pos_effect2, per_pos) + rng.normal(0, 0.05, len(positions)))
    sc, me = make_data(score, ratio, positions)
    s = C.compare(sc, me, n_boot=1000, seed=0)["arms"]["a"]["spearman"]
    width_v = s["ci_variant"][1] - s["ci_variant"][0]
    width_p = s["ci_position"][1] - s["ci_position"][0]
    assert width_p > 1.5 * width_v
    print(f"\nkümelenmiş veri: GA genişliği varyant={width_v:.3f}, konum={width_p:.3f}")


# ------------------------------------------------------------------ kontroller
def planted_with_controls(pos_ratio, neg_ratio):
    sc, me = planted(seed=3)
    extra = pd.DataFrame({"variant": ["POSCTRL", "NEGCTRL", "WT"], "ratio": [pos_ratio, neg_ratio, 1.0],
                          "n_rep": 2, "control": ["pos", "neg", "wt"]})
    return sc, pd.concat([me, extra], ignore_index=True)


def test_controls_ok_not_blocked():
    sc, me = planted_with_controls(pos_ratio=2.5, neg_ratio=0.05)
    res = C.compare(sc, me, n_boot=50)
    assert res["interpret_blocked"] is False and res["block_reasons"] == []
    assert res["controls"]["POSCTRL"]["type"] == "pos"
    assert res["n_measured"] == 80  # kontroller analiz kümesine girmez


def test_positive_control_fails_blocks_interpretation():
    sc, me = planted_with_controls(pos_ratio=1.2, neg_ratio=0.05)  # 1.2 < eşik 1.5
    res = C.compare(sc, me, threshold=1.5, n_boot=50)
    assert res["interpret_blocked"] is True
    assert any("Pozitif kontrol" in r and "POSCTRL" in r for r in res["block_reasons"])
    assert any(w["code"] == "CONTROL_FAILED" and w["level"] == "critical" for w in res["warnings"])
    assert "arms" in res and res["arms"]["a"]["spearman"]["rho"] is not None  # sayılar yine de verilir, yorum engelli


def test_negative_control_high_blocks_interpretation():
    sc, me = planted_with_controls(pos_ratio=2.5, neg_ratio=0.35)
    res = C.compare(sc, me, n_boot=50, threshold=1.5)
    assert res["interpret_blocked"] is True
    assert any("Ölü" in r and "NEGCTRL" in r for r in res["block_reasons"])


def test_negative_control_exactly_at_limit_is_ok():
    sc, me = planted_with_controls(pos_ratio=1.5, neg_ratio=0.2)  # sınır değerleri geçerli
    assert C.compare(sc, me, n_boot=50)["interpret_blocked"] is False


def test_missing_controls_warn_but_do_not_block():
    sc, me = planted(seed=2)
    res = C.compare(sc, me, n_boot=50)
    codes = {w["code"] for w in res["warnings"]}
    assert {"NO_CONTROL_POS", "NO_CONTROL_NEG"} <= codes and res["interpret_blocked"] is False


# ------------------------------------------------------------------ uyarılar
def codes(res):
    return {w["code"] for w in res["warnings"]}


def test_warning_small_n():
    sc, me = make_data([1, 2, 3, 4, 5, 6], [0.1, 2.0, 0.3, 1.9, 0.2, 0.5])
    res = C.compare(sc, me, n_boot=50)
    assert "N_SMALL" in codes(res)
    assert any("n=6" in w["message"] for w in res["warnings"] if w["code"] == "N_SMALL")


def test_warning_fewer_than_three_positions():
    sc, me = planted(n_pos=2, per_pos=10, seed=4)
    res = C.compare(sc, me, n_boot=50)
    assert "FEW_POSITIONS" in codes(res)
    assert res["n_positions"] == 2
    assert planted(n_pos=3, per_pos=10, seed=4) and "FEW_POSITIONS" not in codes(
        C.compare(*planted(n_pos=3, per_pos=10, seed=4), n_boot=50))


def test_warning_single_position_has_no_position_ci():
    sc, me = planted(n_pos=1, per_pos=12, seed=4)
    arm = C.compare(sc, me, n_boot=50)["arms"]["a"]
    assert arm["spearman"]["ci_position"] == [None, None] and arm["spearman"]["ci_variant"][0] is not None


def test_warning_no_hits():
    sc, me = make_data(np.arange(20.0), np.linspace(0.05, 1.0, 20))
    res = C.compare(sc, me, threshold=1.5, n_boot=50)
    assert "NO_HITS" in codes(res) and res["n_hits"] == 0
    assert res["arms"]["a"]["auc"] is None  # tek sınıf: AUC tanımsız
    assert all(t["S"] is False for t in res["arms"]["a"]["top_k"])


def test_warning_constant_scores_and_ties():
    ratios = np.linspace(0.2, 2.5, 20)
    sc, me = make_data(np.ones(20), ratios)
    res = C.compare(sc, me, n_boot=50)
    assert "SCORE_CONSTANT" in codes(res)
    arm = res["arms"]["a"]
    assert arm["spearman"]["rho"] is None and arm["spearman"]["ci_variant"] == [None, None]
    assert arm["auc"] == 0.5  # tüm skorlar eşit -> ortalama sıra -> AUC 0.5 (sklearn ile aynı)
    assert arm["auc"] == roc_auc_score(ratios >= 1.5, np.ones(20))
    assert arm["top_k"][0]["tie_at_cutoff"] is True


def test_warning_unmatched_and_missing_scores():
    sc, me = planted(n_pos=5, per_pos=4, seed=6)
    me = pd.concat([me, pd.DataFrame({"variant": ["Z999Q"], "ratio": [1.0], "n_rep": 1, "control": ""})],
                   ignore_index=True)
    sc.loc[0, "skor_a"] = np.nan
    res = C.compare(sc, me, n_boot=50)
    assert {"UNMATCHED_VARIANTS", "MISSING_SCORES"} <= codes(res)
    assert res["unmatched_variants"] == ["Z999Q"] and res["arms"]["a"]["n"] == 19


# ------------------------------------------------------------------ biçim, tekrarlanabilirlik, hatalar
def test_result_is_json_serializable_and_reproducible():
    sc, me = planted(seed=5)
    r1 = C.compare(sc, me, n_boot=200, seed=3)
    r2 = C.compare(sc, me, n_boot=200, seed=3)
    assert json.dumps(r1, allow_nan=False) == json.dumps(r2, allow_nan=False)  # NaN yok, aynı tohum aynı sonuç
    assert "tabakalı" in r1["note"]


def test_multiple_arms_are_reported_separately():
    sc, me = planted(seed=5)
    rng = np.random.default_rng(0)
    sc["skor_noise"] = rng.normal(size=len(sc))
    arms = C.compare(sc, me, n_boot=100)["arms"]
    assert set(arms) == {"a", "noise"}
    assert arms["a"]["spearman"]["rho"] > 0.7 > abs(arms["noise"]["spearman"]["rho"])


def test_position_column_used_when_present():
    sc, me = planted(n_pos=6, per_pos=3, seed=2)
    sc["position"] = 1  # hepsi aynı konum diye bildirilir (adlardan farklı)
    assert C.compare(sc, me, n_boot=50)["n_positions"] == 1


def test_input_errors():
    sc, me = planted(seed=2)
    with pytest.raises(ValueError, match="skor_"):
        C.compare(sc.rename(columns={"skor_a": "x"}), me)
    with pytest.raises(ValueError, match="eşleşen varyant yok"):
        C.compare(sc, me.assign(variant="Q1Z"[:3] + me["variant"]))
    with pytest.raises(ValueError, match="'ratio'"):
        C.compare(sc, me.drop(columns=["ratio"]))
    with pytest.raises(ValueError, match="birden fazla satır"):
        C.compare(sc, pd.concat([me, me.iloc[:1]]))
    with pytest.raises(ValueError, match="tekrarlanan"):
        C.compare(pd.concat([sc, sc.iloc[:1]]), me)


def test_end_to_end_with_measurements_to_ratio():
    """Ham ölçüm -> load -> to_ratio -> compare zinciri; pozitif kontrol düşükse engellenir."""
    sc, me = planted(n_pos=5, per_pos=4, seed=8)
    wt_value = 10.0
    raw = [dict(variant="WT", value=wt_value, batch="b1", control="wt") for _ in range(2)]
    raw += [dict(variant=v, value=r * wt_value, batch="b1") for v, r in zip(me["variant"], me["ratio"])]
    raw += [dict(variant="POS1", value=9.0, batch="b1", control="pos"),   # oran 0.9 < 1.5 -> başarısız
            dict(variant="NEG1", value=0.2, batch="b1", control="neg")]
    ratio_table = M.to_ratio(M.load_measurements(pd.DataFrame(raw)))
    res = C.compare(sc, ratio_table, n_boot=100)
    assert res["interpret_blocked"] is True and res["n_measured"] == 20
    assert res["arms"]["a"]["spearman"]["rho"] > 0.6
