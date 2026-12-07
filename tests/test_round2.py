"""İkinci tur modülü (mcrc_tool.round2): static varsayılan, hot yalnız deneysel; v7/s2_closedloop.py HOT2 kuralıyla birebir karşılaştırma."""
import ast
import hashlib
import json
import os

import numpy as np
import pandas as pd
import pytest

from mcrc_tool import round2

S2_PATH = r"D:\ISEF2\mcrc_scale\v7\s2_closedloop.py"


def make_variants(n_pos=30, per_pos=3, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for pos in range(1, n_pos + 1):
        for k in range(per_pos):
            rows.append(dict(variant=f"A{pos}{'CDEFGHIKLMNPQRSTVWY'[k]}", position=pos, plddt=90.0 if pos % 7 else 55.0, flags=""))
    df = pd.DataFrame(rows)
    score = rng.permutation(len(df)).astype(float)               # yüksek = iyi
    df["skor_zs_rank"] = score
    df["rank_zs_rank"] = (-score).argsort().argsort() + 1.0       # 1 = en iyi
    return df


def meas(rows):
    """rows: [(variant, ratio, control)] -> to_ratio benzeri tablo."""
    return pd.DataFrame([dict(variant=v, ratio=r, n_rep=2, control=c) for v, r, c in rows])


def test_static_is_default_and_follows_ready_score_order():
    v = make_variants()
    res = round2.next_round(v, meas([]), n=8)
    assert res["strategy"] == "static" and res["experimental"] is False
    ranks = [r["rank_in_arm"] for r in res["rows"]]
    assert ranks == sorted(ranks) and len(res["rows"]) == 8
    assert {w["code"] for w in res["warnings"]} == {"STATIC_BASELINE"}
    assert all(r["arm"] == "round2_static" for r in res["rows"])


def test_static_excludes_measured_but_ignores_their_values():
    v = make_variants()
    first = round2.next_round(v, meas([]), n=8)["rows"]
    measured = [first[0]["variant"], first[1]["variant"]]
    a = round2.next_round(v, meas([(measured[0], 3.0, ""), (measured[1], 0.1, "")]), n=8)
    b = round2.next_round(v, meas([(measured[0], 0.1, ""), (measured[1], 3.0, "")]), n=8)
    assert [r["variant"] for r in a["rows"]] == [r["variant"] for r in b["rows"]]       # ölçüm değeri sıralamayı değiştirmez
    assert not set(measured) & {r["variant"] for r in a["rows"]}
    assert a["excluded"]["measured"] == 2
    assert [r["variant"] for r in a["rows"]][:6] == [r["variant"] for r in first[2:8]]  # kalan sıra korunur


def test_static_position_cap_default_two_and_configurable():
    v = make_variants(n_pos=5, per_pos=10)
    res = round2.next_round(v, meas([]), n=20)
    counts = pd.Series([r["position"] for r in res["rows"]]).value_counts()
    assert counts.max() <= 2 and res["params"]["max_per_position"] == 2
    res1 = round2.next_round(v, meas([]), n=20, max_per_position=1)
    assert pd.Series([r["position"] for r in res1["rows"]]).value_counts().max() == 1 and len(res1["rows"]) == 5
    assert any(w["code"] == "FEWER_THAN_REQUESTED" for w in res1["warnings"])


def test_safety_filter_and_exclusions_applied():
    v = make_variants()
    best = v.sort_values("rank_zs_rank").head(6)["variant"].tolist()
    v.loc[v.variant == best[0], "flags"] = "NEAR_SITE;EXCLUDED;"       # güvenlik süzgeci (core.run_job böyle işaretler)
    v.loc[v.variant == best[1], "flags"] = "EXCLUDED;"
    pos2 = int(v[v.variant == best[2]].position.iloc[0])
    res = round2.next_round(v, meas([]), n=10, exclude_variants=[best[3].lower()], exclude_positions=[pos2])
    got = {r["variant"] for r in res["rows"]}
    assert not got & {best[0], best[1], best[3]} and pos2 not in {r["position"] for r in res["rows"]}
    ex = res["excluded"]
    assert ex["safety_filter"] == 1 and ex["excluded_in_job"] == 1 and ex["excluded_by_user"] >= 2


def test_low_plddt_optional_and_wt_empty_rows_ignored():
    v = make_variants()
    res = round2.next_round(v, meas([("WT", 1.0, "wt"), ("EV", 0.0, "empty")]), n=30, exclude_low_plddt=True)
    assert res["n_measured_used"] == 0
    low_pos = set(v[v.plddt < 70].position)
    assert not low_pos & {r["position"] for r in res["rows"]}
    assert res["excluded"]["low_plddt"] == int((v.plddt < 70).sum())


def test_controls_that_are_variants_count_as_measured():
    v = make_variants()
    top = v.sort_values("rank_zs_rank").iloc[0]["variant"]
    res = round2.next_round(v, meas([(top, 2.0, "pos")]), n=5)
    assert top not in {r["variant"] for r in res["rows"]} and res["excluded"]["measured"] == 1


def test_measured_not_in_table_is_reported():
    res = round2.next_round(make_variants(), meas([("Z999Z", 1.0, "")]), n=3)
    assert any(w["code"] == "MEASURED_NOT_IN_TABLE" for w in res["warnings"])


def test_hot_requires_experimental_flag():
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(make_variants(), meas([]), strategy="hot", n=5)
    assert e.value.code == "DENEYSEL_GEREKLI" and e.value.status == 400 and "deneysel" in str(e.value)


def test_unknown_strategy_and_bad_n():
    v = make_variants()
    for kw in ({"strategy": "bay"}, {"n": 0}, {"n": "x"}, {"n": 10 ** 6}, {"max_per_position": 0}, {"max_per_position": "a"}):
        with pytest.raises(round2.Round2Error):
            round2.next_round(v, meas([]), **kw)


def test_hot_experimental_has_warning_and_boosts_positions_near_good_measurement():
    v = make_variants(n_pos=40, per_pos=3)
    mid = v.sort_values("rank_zs_rank").iloc[60]                       # ortalama sıralı bir varyant, ölçümde 4x (log2 = 2)
    same = set(v[(v.position == mid.position) & (v.variant != mid.variant)].variant)
    near = set(v[(abs(v.position - mid.position).isin([1, 2]))].variant)
    far = v[abs(v.position - mid.position) > 2].variant.tolist()[:3]
    res = round2.next_round(v, meas([(mid.variant, 4.0, "")]), strategy="hot", experimental=True, n=119)
    assert res["strategy"] == "hot" and res["experimental"] is True
    w = {x["code"]: x for x in res["warnings"]}
    assert w["HOT_EXPERIMENTAL"]["level"] == "critical" and "kanıtlanmadı" in w["HOT_EXPERIMENTAL"]["message"]
    assert res["params"]["max_per_position"] is None                   # benchmark kuralı: konum sınırı yok
    by = {r["variant"]: r for r in res["rows"]}
    assert all(by[x]["bonus"] == pytest.approx(2.0) for x in same | near)       # tek ölçüm: ağırlıklı ortalama = kırpılmış etiket
    assert all(by[x]["bonus"] == 0.0 for x in far)
    assert all(r["arm"] == "round2_hot" for r in res["rows"]) and "DENEYSEL" in res["rows"][0]["reason"]


def test_hot_with_no_measurements_equals_ready_score_order():
    v = make_variants()
    hot = round2.next_round(v, meas([]), strategy="hot", experimental=True, n=10)
    static = round2.next_round(v, meas([]), strategy="static", n=10, max_per_position=3)
    assert [r["variant"] for r in hot["rows"]] == [r["variant"] for r in static["rows"]]
    assert any(w["code"] == "HOT_NO_MEASUREMENTS" for w in hot["warnings"])


def test_hot_refused_when_controls_failed_static_allowed_with_warning():
    v = make_variants()
    cmp_ = {"interpret_blocked": True, "n_hits": 0}
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(v, meas([]), strategy="hot", experimental=True, comparison=cmp_)
    assert e.value.status == 409 and e.value.code == "YORUMLANAMAZ"
    res = round2.next_round(v, meas([]), comparison=cmp_)
    codes = {w["code"] for w in res["warnings"]}
    assert {"CONTROLS_FAILED", "NO_HITS_ROUND1"} <= codes and res["interpret_blocked"] is True


def _load_original_score():
    """v7/s2_closedloop.py'den yalnız zsc ve score işlevlerini AST ile çıkarır (modülün ağır içe aktarmalarını çalıştırmadan)."""
    src = open(S2_PATH, encoding="utf-8").read()
    tree = ast.parse(src)
    keep = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ("zsc", "score")]
    keep += [n for n in tree.body if isinstance(n, ast.Assign) and any(getattr(t, "id", "") in ("ALPHA", "LAM") for t in n.targets)]
    ns = {"np": np}
    exec(compile(ast.Module(body=keep, type_ignores=[]), S2_PATH, "exec"), ns)
    return ns


@pytest.mark.skipif(not os.path.exists(S2_PATH), reason="v7/s2_closedloop.py yok")
def test_hot2_rule_is_identical_to_benchmark_implementation():
    ns = _load_original_score()
    rng = np.random.default_rng(3)
    n = 60
    pos = rng.integers(1, 15, n).astype(float)
    z0 = ns["zsc"](rng.normal(size=n))
    meas_idx = rng.choice(n, 9, replace=False)
    rl = rng.normal(0, 2, n)
    rp = np.clip(rl[meas_idx], -2, 2)
    ref = ns["score"]("HOT2", z0, None, pos, meas_idx, rp)
    mine, bonus = round2.hot2_scores(z0, pos, meas_idx, rp)
    assert np.allclose(ref, mine, atol=1e-12)
    ref_none = ns["score"]("HOT2", z0, None, pos, np.array([], dtype=int), np.array([]))
    assert np.allclose(ref_none, round2.hot2_scores(z0, pos, [], [])[0])


def test_hot_label_uses_log2_ratio_clipped_to_plus_minus_two():
    v = make_variants(n_pos=10, per_pos=2)
    top = v.sort_values("rank_zs_rank").iloc[0]
    res_hi = round2.next_round(v, meas([(top.variant, 1000.0, "")]), strategy="hot", experimental=True, n=19)
    res_hi2 = round2.next_round(v, meas([(top.variant, 4.0, "")]), strategy="hot", experimental=True, n=19)      # log2(4) = 2: kırpma sınırı
    assert [r["score"] for r in res_hi["rows"]] == [r["score"] for r in res_hi2["rows"]]
    res_zero = round2.next_round(v, meas([(top.variant, 0.0, "")]), strategy="hot", experimental=True, n=19)     # oran 0 -> -2'ye kırpılır
    other = [r for r in res_zero["rows"] if r["position"] == top.position]
    assert other and other[0]["bonus"] == pytest.approx(-2.0)


def test_list_hash_is_deterministic_and_depends_on_strategy():
    v = make_variants()
    a = round2.next_round(v, meas([]), n=6)
    b = round2.next_round(v, meas([]), n=6)
    assert a["list_sha256"] == b["list_sha256"]
    h = round2.next_round(v, meas([]), strategy="hot", experimental=True, n=6, max_per_position=2)
    assert h["list_sha256"] != a["list_sha256"]


def test_missing_columns_message():
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(pd.DataFrame({"variant": ["A1C"]}), meas([]))
    assert "eksik sütun" in str(e.value)


def test_run_for_job_writes_new_files_only_and_keeps_sealed_files(tmp_path):
    jd = tmp_path
    make_variants().to_csv(jd / "variants.csv", index=False)
    (jd / "selection.csv").write_text("arm,order,variant,position,rank_in_arm,reason\n")
    sealed = {n: hashlib.sha256((jd / n).read_bytes()).hexdigest() for n in ("variants.csv", "selection.csv")}
    with pytest.raises(round2.Round2Error) as e:
        round2.run_for_job(str(jd))
    assert e.value.status == 409 and e.value.code == "OLCUM_YOK"
    top = make_variants().sort_values("rank_zs_rank").iloc[0].variant
    (jd / "measurements.csv").write_text(f"variant,value,replicate,batch,control\nWT,1.0,1,b1,wt\nWT,1.0,2,b1,wt\n{top},2.0,1,b1,\n{top},2.2,2,b1,\n")
    res = round2.run_for_job(str(jd), n=5)
    assert top not in {r["variant"] for r in res["rows"]} and len(res["rows"]) == 5
    assert json.loads((jd / "round2.json").read_text(encoding="utf-8"))["list_sha256"] == res["list_sha256"]
    assert len(pd.read_csv(jd / "round2.csv")) == 5
    assert sealed == {n: hashlib.sha256((jd / n).read_bytes()).hexdigest() for n in sealed}   # mühürlü dosyalar değişmedi
