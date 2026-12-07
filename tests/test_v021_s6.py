"""v0.2.1 sertleştirme (protokol v8.0 bölüm 2, S6): kontrol kapısı kuralı (lab paketi), ilk tur adlarının uyarısı,
numaralandırma kapısı (WT harf uyuşmazlığı), tek tanım dosyası (definitions.py) ve tutarsızlık testleri.
Kırmızı-yeşil sırasıyla yazıldı: bu dosya kod değişikliğinden ÖNCE eklendi."""
import ast
import inspect
import json
import os
import re
import warnings

import numpy as np
import pandas as pd
import pytest

from mcrc_tool import api, compare, core, features, gpucb, round2, selection

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PKG = os.path.join(ROOT, "mcrc_tool")
SEQ_PATH = os.path.join(ROOT, "tests", "data", "A9WIU3_tam_dizi.txt")
LAB_PACKAGE = r"D:\ISEF2\mcrc_scale\wetlab\MCR-C_Islak_Lab_Paketi.md"


def mcrc_sequence():
    """MCR-C (A9WIU3) tam dizisi, 1219 kalıntı (AlphaFold PDB'sinden; N940V, K1106R, S1114R ve R773A harfleri dizide doğrulandı)."""
    return open(SEQ_PATH, encoding="utf-8").read().strip()


def q6qqp7_like(seq):
    """Q6QQP7 numaralandırması: A9WIU3 ile 1-383 özdeş, 384 civarında 1 kalıntı ekleme, sonrası +1 (mcrc_site_definition.json notu).
    !!!!!!!! Eklenen kalıntının harfi bu depoda doğrulanamadı; test için yer tutucu 'G' alındı (testler yalnız +1 kaymaya dayanır)."""
    return seq[:384] + "G" + seq[384:]


# ---------------------------------------------------------------- (d) tanım dosyası
def test_definitions_module_values():
    from mcrc_tool import definitions as D
    assert D.IMPROVER_RATIO == 1.5 and D.NEG_CONTROL_MAX == 0.2
    assert D.POS_CONTROL_THRESHOLD == D.IMPROVER_RATIO
    assert D.POS_CONTROL_RULES == ("any", "all") and D.POS_CONTROL_RULE == "any"
    assert D.LABEL_CLIP == 2.0 and D.PLDDT_LOW == 70.0 and D.MIN_N == 10 and D.MIN_POSITIONS == 3
    assert D.is_improver(1.5) and D.is_improver(2.0) and not D.is_improver(1.4999)
    assert D.is_improver(1.2, threshold=1.0)
    assert D.AA == "ACDEFGHIKLMNPQRSTVWY"


def test_code_uses_the_single_definition_file():
    from mcrc_tool import definitions as D
    assert compare.NEG_CONTROL_MAX == D.NEG_CONTROL_MAX and compare.MIN_N == D.MIN_N and compare.MIN_POSITIONS == D.MIN_POSITIONS
    assert gpucb.LABEL_CLIP == D.LABEL_CLIP and round2.HOT_CLIP == D.LABEL_CLIP        # iki "clip(log2, -2, 2)" aynı kaynaktan
    assert features.AA == D.AA
    assert api.DEFAULT_THRESHOLD == D.IMPROVER_RATIO
    sig = inspect.signature(compare.compare).parameters
    assert sig["threshold"].default == D.IMPROVER_RATIO and sig["neg_max"].default == D.NEG_CONTROL_MAX
    assert sig["pos_rule"].default == D.POS_CONTROL_RULE
    sig = inspect.signature(compare.check_controls).parameters
    assert sig["threshold"].default == D.IMPROVER_RATIO and sig["pos_rule"].default == D.POS_CONTROL_RULE


def _numeric_literals(path, values):
    tree = ast.parse(open(path, encoding="utf-8").read())
    return sorted({(n.lineno, n.value) for n in ast.walk(tree)
                   if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)) and not isinstance(n.value, bool) and n.value in values})


@pytest.mark.parametrize("module,values", [("compare.py", {1.5, 0.2}), ("api.py", {1.5}), ("selection.py", {1.5, 0.2, 70}),
                                           ("round2.py", {1.5, 70}), ("checks.py", {70}), ("core.py", {70, 1.5}), ("gpucb.py", {1.5})])
def test_no_stray_definition_literals(module, values):
    """Tanım değerleri (1.5, 0.2, 70) tanım dosyası dışında koda gömülü kalmamalı (tutarsızlık kaynağı)."""
    assert _numeric_literals(os.path.join(PKG, module), values) == [], f"{module}: tanım değeri koda gömülü"


def test_ui_default_threshold_matches_definitions():
    from mcrc_tool import definitions as D
    html = open(os.path.join(ROOT, "static", "index.html"), encoding="utf-8").read()
    js = open(os.path.join(ROOT, "static", "app.js"), encoding="utf-8").read()
    m = re.search(r'id="o-esik"[^>]*\bvalue="([0-9.]+)"', html)
    assert m and float(m.group(1)) == D.IMPROVER_RATIO
    m = re.search(r'form\.append\("threshold",\s*\$\("o-esik"\)\.value \|\| "([0-9.]+)"\)', js)
    assert m and float(m.group(1)) == D.IMPROVER_RATIO


@pytest.mark.skipif(not os.path.isfile(LAB_PACKAGE), reason="lab paketi bu makinede yok")
def test_lab_package_decision_rule_matches_definitions():
    """Lab paketi karar kuralı (önceden yazılı) ile tanım dosyası aynı sayıları ve aynı pozitif kontrol kuralını söyler."""
    from mcrc_tool import definitions as D
    text = open(LAB_PACKAGE, encoding="utf-8").read()
    tr = lambda x: f"{x:g}".replace(".", ",")
    assert f"oran ≥ {tr(D.IMPROVER_RATIO)}" in text                                  # WT'den iyi
    assert f"En az biri ≥ {tr(D.POS_CONTROL_THRESHOLD)}×WT" in text and D.POS_CONTROL_RULE == "any"
    assert f"≤ {tr(D.NEG_CONTROL_MAX)}×WT" in text and f"ölü kontrol > {tr(D.NEG_CONTROL_MAX)}×WT" in text
    assert f"pozitif kontrollerin hiçbiri ≥ {tr(D.POS_CONTROL_THRESHOLD)}×WT değilse" in text


# ---------------------------------------------------------------- (a) kontrol kapısı kuralı
def _meas(pos_ratios, neg_ratio=0.05):
    rows = [dict(variant=f"POS{i}", ratio=r, n_rep=2, control="pos") for i, r in enumerate(pos_ratios, 1)]
    rows += [dict(variant="NEG1", ratio=neg_ratio, n_rep=2, control="neg"), dict(variant="WT", ratio=1.0, n_rep=2, control="wt")]
    return pd.DataFrame(rows)


def test_default_rule_is_lab_package_at_least_one_positive_passes():
    r = compare.check_controls(_meas([2.5, 1.2, 1.0]))               # biri >= 1,5: lab paketi: yorumlanabilir
    assert r["interpret_blocked"] is False and r["block_reasons"] == []


def test_rule_all_keeps_old_behaviour_any_failing_positive_blocks():
    r = compare.check_controls(_meas([2.5, 1.2]), pos_rule="all")
    assert r["interpret_blocked"] is True
    assert any("POS2" in x and "Pozitif" in x for x in r["block_reasons"])
    assert compare.check_controls(_meas([2.5, 1.8]), pos_rule="all")["interpret_blocked"] is False


@pytest.mark.parametrize("rule", ["any", "all"])
def test_no_positive_control_reaches_threshold_blocks_under_both_rules(rule):
    r = compare.check_controls(_meas([1.4, 1.2, 0.9]), pos_rule=rule)
    assert r["interpret_blocked"] is True
    assert any("hiçbiri" in x or "POS" in x for x in r["block_reasons"])


@pytest.mark.parametrize("rule", ["any", "all"])
def test_single_positive_control_failing_blocks(rule):
    assert compare.check_controls(_meas([1.2]), pos_rule=rule)["interpret_blocked"] is True
    assert compare.check_controls(_meas([1.5]), pos_rule=rule)["interpret_blocked"] is False     # sınır değeri geçerli


@pytest.mark.parametrize("rule", ["any", "all"])
def test_negative_control_rule_unchanged_by_pos_rule(rule):
    assert compare.check_controls(_meas([2.5], neg_ratio=0.35), pos_rule=rule)["interpret_blocked"] is True
    assert compare.check_controls(_meas([2.5], neg_ratio=0.2), pos_rule=rule)["interpret_blocked"] is False


def test_pos_rule_is_validated():
    with pytest.raises(ValueError, match="pos_rule"):
        compare.check_controls(_meas([2.0]), pos_rule="majority")
    sc, me = _planted_with_controls([2.5])
    with pytest.raises(ValueError, match="pos_rule"):
        compare.compare(sc, me, n_boot=20, pos_rule="none")


def test_positive_threshold_follows_threshold_argument_as_before():
    assert compare.check_controls(_meas([1.8]), threshold=2.0)["interpret_blocked"] is True
    assert compare.check_controls(_meas([1.8]), threshold=1.7)["interpret_blocked"] is False


def _planted_with_controls(pos_ratios):
    n = 40
    rng = np.random.default_rng(5)
    names = [f"N{100 + i}{chr(65 + i % 20)}" for i in range(n)]
    sc = pd.DataFrame({"variant": names, "skor_a": rng.normal(size=n)})
    me = pd.DataFrame({"variant": names, "ratio": np.exp(rng.normal(size=n)), "n_rep": 1, "control": ""})
    return sc, pd.concat([me, _meas(pos_ratios)], ignore_index=True)


def test_compare_default_and_flag_and_partial_warning():
    sc, me = _planted_with_controls([2.5, 1.2])
    res = compare.compare(sc, me, n_boot=20)
    assert res["interpret_blocked"] is False and res["pos_control_rule"] == "any"
    part = [w for w in res["warnings"] if w["code"] == "POS_CONTROL_PARTIAL"]
    assert len(part) == 1 and part[0]["level"] == "warn" and "POS2" in part[0]["message"]
    old = compare.compare(sc, me, n_boot=20, pos_rule="all")
    assert old["interpret_blocked"] is True and old["pos_control_rule"] == "all"
    assert not [w for w in old["warnings"] if w["code"] == "POS_CONTROL_PARTIAL"]


def test_compare_all_pass_has_no_partial_warning():
    sc, me = _planted_with_controls([2.5, 1.9])
    assert not [w for w in compare.compare(sc, me, n_boot=20)["warnings"] if w["code"] == "POS_CONTROL_PARTIAL"]


def test_api_pos_control_rule_flag(tmp_path):
    """POST /measurements: pos_control_rule (form alanı veya JSON) bayrağı; varsayılan lab paketi kuralı."""
    from test_api import SPEC, core_mock, wait_for_state, upload  # noqa: F401
    jobs = str(tmp_path / "jobs"); os.makedirs(jobs)
    client = api.create_app(jobs, core=core_mock).test_client()
    jid = client.post("/api/jobs", json=dict(SPEC)).get_json()["job_id"]
    wait_for_state(client, jid)
    sel = [r for r in client.get(f"/api/jobs/{jid}/selection").get_json()["rows"] if r["arm"] in ("zs_rank", "activity", "stab", "random")]
    lines = ["variant,value,replicate,batch,arm,control", "WT,1.0,1,1,,wt", "WT,1.0,2,1,,wt", "POS1,2.0,1,1,,pos", "POS2,0.5,1,1,,pos", "NEG1,0.05,1,1,,neg"]
    lines += [f"{r['variant']},{0.5 + 0.2 * i:.2f},1,1,{r['arm']}," for i, r in enumerate(sel)]
    text = "\n".join(lines) + "\n"
    url = f"/api/jobs/{jid}/measurements"
    r = upload(client, url, text)
    assert r.status_code == 200, r.get_data(as_text=True)
    assert r.get_json()["comparison"]["interpret_blocked"] is False and r.get_json()["comparison"]["pos_control_rule"] == "any"
    r = upload(client, url, text, pos_control_rule="all")
    assert r.get_json()["comparison"]["interpret_blocked"] is True and r.get_json()["comparison"]["pos_control_rule"] == "all"
    rows = [dict(zip(lines[0].split(","), l.split(","))) for l in lines[1:]]
    rows = [{**d, "value": float(d["value"]), "replicate": int(d["replicate"])} for d in rows]
    r = client.post(url, json={"rows": rows, "pos_control_rule": "all"})
    assert r.status_code == 200 and r.get_json()["comparison"]["interpret_blocked"] is True
    bad = upload(client, url, text, pos_control_rule="coğunluk")
    assert bad.status_code == 400 and bad.get_json()["code"] == "GECERSIZ_PARAMETRE"


# ---------------------------------------------------------------- (b) ilk tur adları tabloda yok
def _table(n=60):
    names = [f"A{i}C" for i in range(1, n + 1)]
    r = np.arange(1, n + 1)
    return pd.DataFrame(dict(variant=names, pos_full=np.arange(1, n + 1), rank_zs_rank=r, rank_activity=r, rank_stab=r, m_has_act=0, m_has_bind=0, m_d_site=9.0))


def _spec(**kw):
    return {**dict(arms={"zs_rank": 4, "random": 2}, seed=1, controls={"pos": ["A5C"], "neg": ["A6C"]}, exclude_variants=[]), **kw}


def test_selection_warns_for_controls_and_exclusions_not_in_table():
    df = _table()
    spec = _spec(controls={"pos": ["A5C", "N940V"], "neg": ["R773A"]}, exclude_variants=["A9C", "Z9Z", "K1106R"])
    with pytest.warns(selection.SelectionWarning) as rec:
        sel = selection.select_variants(df, spec)
    assert any("N940V" in str(w.message) and "R773A" in str(w.message) for w in rec)
    codes = {w["code"]: w for w in sel.attrs["warnings"]}
    assert set(codes) == {"CONTROL_NOT_IN_TABLE", "EXCLUDE_VARIANT_NOT_IN_TABLE"}          # ikinci tur modülündeki kodla aynı
    assert codes["CONTROL_NOT_IN_TABLE"]["level"] == "critical"
    assert "N940V" in codes["CONTROL_NOT_IN_TABLE"]["message"] and "R773A" in codes["CONTROL_NOT_IN_TABLE"]["message"]
    assert "Z9Z" in codes["EXCLUDE_VARIANT_NOT_IN_TABLE"]["message"] and "K1106R" in codes["EXCLUDE_VARIANT_NOT_IN_TABLE"]["message"]
    assert "A9C" not in codes["EXCLUDE_VARIANT_NOT_IN_TABLE"]["message"]                    # tabloda olan ad uyarıya girmez
    assert codes["EXCLUDE_VARIANT_NOT_IN_TABLE"]["level"] == "warn"                        # round2 ile aynı kod ve aynı düzey


def test_selection_without_unknown_names_is_silent():
    df = _table()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sel = selection.select_variants(df, _spec(exclude_variants=["A9C"]))
    assert sel.attrs["warnings"] == []


def test_selection_result_rows_unchanged_by_the_warning():
    """Eski davranış korunur: bilinmeyen ad atlanır, geri kalan seçim birebir aynıdır."""
    df = _table()
    base = selection.select_variants(df, _spec())
    with pytest.warns(selection.SelectionWarning):
        more = selection.select_variants(df, _spec(controls={"pos": ["A5C", "N940V"], "neg": ["A6C"]}))
    assert base.equals(more) and list(more["variant"][more["arm"] == "control_pos"]) == ["A5C"]


def test_strict_names_raises_instead_of_warning():
    df = _table()
    spec = _spec(controls={"pos": ["N940V"], "neg": []}, strict_names=True)
    with pytest.raises(selection.SelectionError, match="N940V"):
        selection.select_variants(df, spec)
    assert issubclass(selection.SelectionError, ValueError)


def test_name_warnings_helper_normalizes_case_like_round2():
    df = _table()
    w = selection.name_warnings(df, _spec(exclude_variants=["a9c", "z9z"]))
    assert len(w) == 1 and "Z9Z" in w[0]["message"]


# ---------------------------------------------------------------- (c) numaralandırma kapısı
def test_parse_name():
    from mcrc_tool import numbering as N
    assert N.parse_name("N940V") == ("N", 940, "V") and N.parse_name(" k1106r ") == ("K", 1106, "R")
    assert N.parse_name("WT") is None and N.parse_name("EV") is None and N.parse_name("POS1") is None and N.parse_name("N940") is None
    assert N.parse_name("B12A") is None and N.parse_name("") is None


def test_mcrc_sequence_matches_declared_controls():
    from mcrc_tool import numbering as N
    seq = mcrc_sequence()
    assert len(seq) == 1219
    r = N.check_names(["N940V", "K1106R", "S1114R", "R773A", "WT", "EV", "POS1"], N.wt_map_from_sequence(seq), context="kontrol")
    assert r["mismatches"] == [] and r["n_checked"] == 4 and r["unverifiable"] == []


def test_q6qqp7_plus_one_shift_is_an_error_with_shift_hint():
    """Regresyon: Q6QQP7 numaralandırmasıyla (384 sonrası +1) yazılmış adlar A9WIU3 dizisine karşı REDDEDİLİR; kayma ipucu verilir."""
    from mcrc_tool import numbering as N
    seq = mcrc_sequence()
    q = q6qqp7_like(seq)
    assert q[941 - 1] == seq[940 - 1] and q[1107 - 1] == "K" and q[1115 - 1] == "S" and q[774 - 1] == "R"       # Q numarası: N941, K1107, S1115, R774
    shifted = ["N941V", "K1107R", "S1115R", "R774A"]
    with pytest.raises(N.NumberingError) as ei:
        N.check_names(shifted, N.wt_map_from_sequence(seq), context="ölçüm")
    err = ei.value
    assert isinstance(err, ValueError) and err.code == "NUMARALANDIRMA_UYUSMAZLIGI"
    assert err.shift == 1 and "+1" in str(err) and "N941V" in str(err)
    assert {m["name"] for m in err.mismatches} == set(shifted)
    # doğru dizi (Q6QQP7 benzeri) ile aynı adlar geçerli; A9WIU3 numarasıyla yazılmış adlar Q dizisine karşı ters yönde kayma verir
    assert N.check_names(shifted, N.wt_map_from_sequence(q), context="ölçüm")["mismatches"] == []
    with pytest.raises(N.NumberingError) as ei:
        N.check_names(["N940V", "K1106R", "S1114R", "R773A"], N.wt_map_from_sequence(q), context="ölçüm")
    assert ei.value.shift == -1
    # 384 öncesi adlar iki numaralandırmada aynıdır (kayma yok)
    a = seq[100 - 1] + "100A"
    assert N.check_names([a], N.wt_map_from_sequence(q), context="x")["mismatches"] == []


def test_mismatch_without_a_consistent_shift_has_no_hint():
    from mcrc_tool import numbering as N
    seq = mcrc_sequence()
    near = set(seq[936:943])                                                                # ±3 komşuluktaki harfler: şans eşleşmesi olmasın
    bad = next(a for a in "ACDEFGHIKLMNPQRSTVWY" if a not in near) + "940V"
    with pytest.raises(N.NumberingError) as ei:
        N.check_names([bad, "K1106R"], N.wt_map_from_sequence(seq), context="kontrol")
    assert ei.value.shift is None and "+1" not in str(ei.value) and "940" in str(ei.value)


def test_unverifiable_positions_are_reported_not_failed():
    from mcrc_tool import numbering as N
    r = N.check_names(["N940V", "A5000C"], N.wt_map_from_sequence(mcrc_sequence()), context="ölçüm")
    assert r["unverifiable"] == ["A5000C"] and r["mismatches"] == []


def test_wt_map_from_table_uses_wt_column_and_names():
    from mcrc_tool import numbering as N
    t = pd.DataFrame(dict(variant=["N10V", "N10A", "K20R"], position=[10, 10, 20], wt=["N", "N", "K"]))
    assert N.wt_map_from_table(t) == {10: {"N"}, 20: {"K"}}
    t2 = pd.DataFrame(dict(variant=["N10V", "K20R"]))
    assert N.wt_map_from_table(t2) == {10: {"N"}, 20: {"K"}}


def test_check_spec_names_covers_controls_and_exclusions():
    from mcrc_tool import numbering as N
    seq = mcrc_sequence()
    ok = dict(controls={"pos": ["N940V", "K1106R", "S1114R"], "neg": ["R773A"]}, exclude_variants=["N940A"])
    N.check_spec_names(ok, seq)
    for key, spec in (("controls", dict(controls={"pos": ["N941V"], "neg": []})), ("exclude_variants", dict(exclude_variants=["K1107R"]))):
        with pytest.raises(N.NumberingError) as ei:
            N.check_spec_names(spec, seq)
        assert key in str(ei.value)


def test_example_job_spec_passes_the_gate_on_mcrc_sequence():
    """Regresyon: örnek MCR-C iş tanımındaki kontrol adları A9WIU3 dizisiyle uyumlu (eski davranış korunur)."""
    from mcrc_tool import numbering as N
    spec = json.load(open(os.path.join(ROOT, "example_mcrc.json"), encoding="utf-8"))
    N.check_spec_names(spec, mcrc_sequence())


def test_compare_rejects_measurement_names_with_wt_mismatch():
    n = 30
    names = [f"N{100 + i}{chr(65 + i % 20)}" for i in range(n)]
    sc = pd.DataFrame({"variant": names, "skor_a": np.linspace(0, 1, n)})
    me = pd.DataFrame({"variant": names, "ratio": np.linspace(0.5, 2, n), "n_rep": 1, "control": ""})
    compare.compare(sc, me, n_boot=20)                                                           # tutarlı: geçer
    bad = me.copy(); bad.loc[3, "variant"] = "K103" + bad.loc[3, "variant"][-1]                  # tabloda N103x; ölçümde K103x
    with pytest.raises(compare.NumberingError, match="K103"):
        compare.compare(sc, bad, n_boot=20)
    r = compare.compare(sc, bad, n_boot=20, check_numbering=False)                               # bayrakla kapatılırsa eski davranış
    assert r["n_unmatched"] == 1


def test_compare_detects_shifted_numbering_in_controls_and_measurements():
    seq = mcrc_sequence()
    pos = list(range(930, 960))
    names = [f"{seq[p - 1]}{p}{'A' if seq[p - 1] != 'A' else 'C'}" for p in pos]
    sc = pd.DataFrame({"variant": names, "skor_a": np.linspace(0, 1, len(pos))})
    me = pd.DataFrame({"variant": names, "ratio": np.linspace(0.5, 2, len(pos)), "n_rep": 1, "control": ""})
    shifted_pos = pd.DataFrame(dict(variant=["N941V"], ratio=2.0, n_rep=2, control="pos"))        # Q6QQP7 numarası ile yazılmış pozitif kontrol
    with pytest.raises(compare.NumberingError) as ei:
        compare.compare(sc, pd.concat([me, shifted_pos], ignore_index=True), n_boot=20)
    assert ei.value.code == "NUMARALANDIRMA_UYUSMAZLIGI"
    ok_pos = pd.DataFrame(dict(variant=["N940V"], ratio=2.0, n_rep=2, control="pos"))
    compare.compare(sc, pd.concat([me, ok_pos], ignore_index=True), n_boot=20)


def test_api_returns_400_for_numbering_mismatch(tmp_path):
    from test_api import SPEC, core_mock, wait_for_state, upload
    jobs = str(tmp_path / "jobs"); os.makedirs(jobs)
    client = api.create_app(jobs, core=core_mock).test_client()
    jid = client.post("/api/jobs", json=dict(SPEC)).get_json()["job_id"]
    wait_for_state(client, jid)
    row = [r for r in client.get(f"/api/jobs/{jid}/variants?page_size=5").get_json()["rows"]][0]
    wrong = ("A" if row["wt"] != "A" else "C") + str(row["position"]) + row["mt"]
    text = f"variant,value,replicate,batch,arm,control\nWT,1.0,1,1,,wt\nWT,1.0,2,1,,wt\n{wrong},1.7,1,1,,\n{row['variant']},0.9,1,1,,\n"
    r = upload(client, f"/api/jobs/{jid}/measurements", text)
    assert r.status_code == 400 and r.get_json()["code"] == "OLCUM_GECERSIZ" and wrong in r.get_json()["error"]


def test_run_job_fails_early_on_numbering_mismatch(tmp_path, monkeypatch):
    """core.run_job: kontrol/dışlama adı dizide uyuşmazsa pahalı hesaptan ÖNCE anlaşılır hatayla durur."""
    seq = mcrc_sequence()
    monkeypatch.setattr(features, "resolve_sequence", lambda spec: (seq, "A9WIU3"))
    monkeypatch.setattr(features, "build_variant_table", lambda *a, **k: pytest.fail("pahalı hesap çalıştırıldı"))
    jid = core.create_job(dict(uniprot="A9WIU3", region=[550, 1219], controls={"pos": ["N941V"], "neg": ["R773A"]}), str(tmp_path))
    core.run_job(jid, str(tmp_path))
    st = json.load(open(tmp_path / jid / "status.json", encoding="utf-8"))
    assert st["state"] == "error" and "N941V" in st["message"] and "numaralandırma" in st["message"].lower()


def test_run_job_gate_passes_on_correct_mcrc_names_and_reaches_table_build(tmp_path, monkeypatch):
    seq = mcrc_sequence()
    monkeypatch.setattr(features, "resolve_sequence", lambda spec: (seq, "A9WIU3"))
    class Reached(Exception):
        pass
    def boom(*a, **k):
        raise Reached()
    monkeypatch.setattr(features, "build_variant_table", boom)
    jid = core.create_job(dict(uniprot="A9WIU3", region=[550, 1219], controls={"pos": ["N940V", "K1106R", "S1114R"], "neg": ["R773A"]}), str(tmp_path))
    core.run_job(jid, str(tmp_path))
    st = json.load(open(tmp_path / jid / "status.json", encoding="utf-8"))
    assert st["state"] == "error" and "Beklenmeyen hata" in st["message"]                        # kapıyı geçti, tablo adımına ulaştı


def test_round2_rejects_exclude_names_with_wt_mismatch():
    v = _table(80).assign(position=lambda d: d.pos_full, wt="A", mt="C", plddt=90.0, flags="", skor_zs_rank=lambda d: -d.rank_zs_rank.astype(float))
    ok = round2.next_round(v, None, n=4, exclude_variants=["A5C"])
    assert ok["rows"]
    with pytest.raises(round2.Round2Error) as ei:
        round2.next_round(v, None, n=4, exclude_variants=["K5C"])
    assert ei.value.code == "NUMARALANDIRMA_UYUSMAZLIGI" and ei.value.status == 400 and "K5C" in str(ei.value)
    again = round2.next_round(v, None, n=4, exclude_variants=["A5C"])
    assert [r["variant"] for r in ok["rows"]] == [r["variant"] for r in again["rows"]]


# ---------------------------------------------------------------- (e) uyarı kodları belgelenmiş
def test_new_warning_codes_documented_in_spec():
    spec = open(os.path.join(ROOT, "SPEC.md"), encoding="utf-8").read()
    for code in ("POS_CONTROL_PARTIAL", "CONTROL_NOT_IN_TABLE", "NUMARALANDIRMA_UYUSMAZLIGI", "definitions.py", "pos_control_rule"):
        assert code in spec, code
