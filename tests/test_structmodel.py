"""ProteinMPNN ek kanıtı (mcrc_tool.structmodel): devre dışı davranışı, ZS4 sütunları, iş hattı entegrasyonu (hızlı testler) ve
referans dosyalarla sayısal eşleşme (yavaş test; --runslow veya MCRC_SLOW=1)."""
import os

import numpy as np
import pandas as pd
import pytest
from scipy.stats import rankdata, spearmanr

from mcrc_tool import _paths, core, features, models, structmodel

REF_MPNN = r"D:\ISEF2\mcrc_scale\audit11\mcrc_mpnn_scores.csv"
REF_ZS4 = r"D:\ISEF2\mcrc_scale\out\mcrc\liste_zs4_tum.csv"
REF_STORE = r"D:\ISEF2\mcrc_scale\out\mcrc\store_mcrc.pkl"
AF_PDB = r"D:\ISEF2\mcrc_scale\data\af\A9WIU3.pdb"


# ---------------------------------------------------------------- devre dışı davranışı
def test_unavailable_when_repo_missing(monkeypatch, tmp_path):
    monkeypatch.setattr(_paths, "MPNN_REPO", str(tmp_path / "yok"))
    ok, why = structmodel.availability()
    assert ok is False and "bulunamadı" in why and "MCRC_MPNN_REPO" in why


def test_unavailable_when_weights_missing(monkeypatch, tmp_path):
    (tmp_path / "protein_mpnn_utils.py").write_text("")
    monkeypatch.setattr(_paths, "MPNN_REPO", str(tmp_path))
    ok, why = structmodel.availability()
    assert ok is False and "ağırlık" in why and "v_48_020" in why


def test_unavailable_when_utils_missing(monkeypatch, tmp_path):
    monkeypatch.setattr(_paths, "MPNN_REPO", str(tmp_path))
    ok, why = structmodel.availability()
    assert ok is False and "protein_mpnn_utils.py" in why


def test_paths_are_configurable_by_environment_variables():
    src = open(os.path.join(os.path.dirname(_paths.__file__), "_paths.py"), encoding="utf-8").read()
    assert "MCRC_MPNN_REPO" in src and "MCRC_MPNN_WEIGHTS" in src
    assert _paths.MPNN_WEIGHTS == os.environ.get("MCRC_MPNN_WEIGHTS", "v_48_020")


def test_evidence_not_requested_is_silent():
    df = pd.DataFrame({"pos_full": [1], "wt": ["A"], "mt": ["C"]})
    info = features._mpnn_evidence({"evidence": {"mpnn": False}}, df, "x.pdb", {}, lambda *a: None)
    assert info["status"] == "not_requested" and "mpnn_llr" not in df.columns
    assert features._mpnn_evidence({}, df, "x.pdb", {}, lambda *a: None)["status"] == "not_requested"


def test_evidence_requested_but_unavailable_does_not_raise(monkeypatch, tmp_path):
    monkeypatch.setattr(_paths, "MPNN_REPO", str(tmp_path / "yok"))
    df = pd.DataFrame({"pos_full": [1], "wt": ["A"], "mt": ["C"]})
    info = features._mpnn_evidence({"evidence": {"mpnn": True}}, df, "x.pdb", {1: 1}, lambda *a: None)
    assert info["status"] == "unavailable" and "bulunamadı" in info["message"] and "mpnn_llr" not in df.columns


def test_evidence_runtime_failure_is_reported_not_raised(monkeypatch):
    monkeypatch.setattr(structmodel, "availability", lambda: (True, "ok"))

    def boom(*a, **k):
        raise ValueError("yapı uyuşmuyor")
    monkeypatch.setattr(structmodel, "llr_for_variants", boom)
    df = pd.DataFrame({"pos_full": [1], "wt": ["A"], "mt": ["C"]})
    info = features._mpnn_evidence({"evidence": {"mpnn": True}}, df, "x.pdb", {1: 1}, lambda *a: None)
    assert info["status"] == "error" and "yapı uyuşmuyor" in info["message"]


def test_failed_or_unavailable_evidence_yields_warning_and_no_columns():
    from mcrc_tool import checks
    df = pd.DataFrame({"plddt": [90.0] * 5, "esm2_llr": [0.0] * 5, "esm2_entropy": [0.0] * 5, "loglen": [5.0] * 5, "pos_full": [20] * 5})
    meta = dict(n_site_residues=1, full_length=100, region=[1, 100], structure_source="x", mpnn=dict(status="unavailable", message="depo yok"))
    w = checks.run_checks({"target": "activity", "arms": {}}, df, meta, {"models": {}})
    codes = {x["code"]: x for x in w}
    assert codes["MPNN_UNAVAILABLE"]["level"] == "warn" and "depo yok" in codes["MPNN_UNAVAILABLE"]["message"]
    meta["mpnn"] = dict(status="ok")
    w = checks.run_checks({"target": "activity", "arms": {}}, df, meta, {"models": {}})
    ok = {x["code"]: x for x in w}["ZS4_EVIDENCE_ONLY"]
    assert "kanıtlanmadı" in ok["message"] and "hazır skor" in ok["message"]


# ---------------------------------------------------------------- zs4 sütunları ve varsayılan sıranın değişmemesi
def _panel(n=50, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({c: rng.normal(size=n) for c in ("sap_llr", "esm2_llr", "esm1v_llr", "mpnn_llr")})


def test_zs4_is_rank_sum_of_four_scorers():
    df = _panel()
    score, rank = structmodel.zs4_columns(df)
    expected = sum(rankdata(df[c]) for c in ("sap_llr", "esm2_llr", "esm1v_llr", "mpnn_llr"))
    assert np.array_equal(score, expected)
    assert np.array_equal(rank, rankdata(-expected, method="average"))
    assert rank.min() == 1.0 or rank.min() < 1.6                      # 1 = en iyi


def test_zs4_nan_rows_get_nan_and_ranks_are_within_defined_rows():
    df = _panel(20)
    df.loc[[3, 7], "mpnn_llr"] = np.nan
    score, rank = structmodel.zs4_columns(df)
    assert np.isnan(score[[3, 7]]).all() and np.isnan(rank[[3, 7]]).all()
    assert np.nanmax(rank) <= 18 and np.nanmin(rank) >= 1
    assert np.isnan(structmodel.zs4_columns(df.assign(mpnn_llr=np.nan))[1]).all()


def test_score_table_adds_zs4_without_changing_default_ranking(monkeypatch):
    monkeypatch.setattr(models, "learned_score", lambda df, kind: None)   # öğrenen modeller bu testte gerekmez
    df = _panel(60).assign(variant=[f"A{i}C" for i in range(60)])
    base, _ = models.score_table(df.drop(columns=["mpnn_llr"]))
    withm, _ = models.score_table(df)
    assert {"zs4_score", "zs4_rank"} <= set(withm.columns) and not {"zs4_score", "zs4_rank"} & set(base.columns)
    for c in ("skor_zs_rank", "rank_zs_rank"):                        # varsayılan skor ve sıra BİREBİR aynı
        assert np.array_equal(base[c].values, withm[c].values)
    assert not np.array_equal(withm["rank_zs_rank"].values, withm["zs4_rank"].values)


def test_variants_csv_columns_and_selection_unchanged_by_evidence(monkeypatch):
    monkeypatch.setattr(models, "learned_score", lambda df, kind: None)
    from mcrc_tool import selection
    assert core.EVIDENCE_COLS == ["mpnn_llr", "zs4_score", "zs4_rank"]
    assert not set(core.EVIDENCE_COLS) & set(core.VARIANT_COLS)
    df = _panel(80).assign(variant=[f"A{i}C" for i in range(80)], pos_full=range(1, 81), m_has_act=0, m_has_bind=0, m_d_site=9.0)
    spec = {"arms": {"zs_rank": 8, "random": 4}, "seed": 3}
    a, _ = models.score_table(df.drop(columns=["mpnn_llr"]))
    b, _ = models.score_table(df)
    sa, sb = selection.select_variants(a, spec), selection.select_variants(b, spec)
    assert sa.equals(sb)                                              # evidence.mpnn seçimi DEĞİŞTİRMEZ


def test_create_job_validates_evidence(tmp_path):
    assert core.DEFAULTS["evidence"] == {"mpnn": False}               # varsayılan kapalı
    jid = core.create_job({"uniprot": "P12345", "evidence": {"mpnn": True}}, str(tmp_path))
    import json
    assert json.load(open(tmp_path / jid / "job.json", encoding="utf-8"))["evidence"] == {"mpnn": True}
    jid2 = core.create_job({"uniprot": "P12345"}, str(tmp_path))
    assert json.load(open(tmp_path / jid2 / "job.json", encoding="utf-8"))["evidence"] == {"mpnn": False}
    for bad in ({"mpnn": "evet"}, {"x": 1}, [1]):
        with pytest.raises(ValueError):
            core.create_job({"uniprot": "P12345", "evidence": bad}, str(tmp_path))


# ---------------------------------------------------------------- YAVAŞ: referans dosyalarla sayısal eşleşme (GPU)
@pytest.mark.slow
def test_mcrc_mpnn_llr_matches_audit11_reference():
    """A9WIU3 AF yapısıyla 12.730 MCR-C tekli varyantı için mpnn_llr, audit11/mcrc_mpnn_scores.csv (mpnn_cond_n0.0) ve
    out/mcrc/liste_zs4_tum.csv (mpnn_llr) ile eşleşmeli."""
    ok, why = structmodel.availability()
    assert ok, why
    from mcrc.structure import load_af, map_positions
    aa, _, _ = load_af(AF_PDB)
    mp = map_positions(aa, aa)
    ref = pd.read_csv(REF_MPNN)
    llr = structmodel.llr_for_variants(AF_PDB, mp, ref["konum"].values, ref["wt"].values, ref["mutant"].values)
    d = np.abs(llr - ref["mpnn_cond_n0.0"].values)
    assert d.max() < 1e-5, d.max()
    assert spearmanr(llr, ref["mpnn_cond_n0.0"].values)[0] > 0.99999
    z4 = pd.read_csv(REF_ZS4).set_index("variant")
    m = pd.Series(llr, index=ref["variant"]).reindex(z4.index)
    assert np.abs(m - z4["mpnn_llr"]).max() < 1e-5
    assert spearmanr(m, z4["mpnn_llr"])[0] > 0.99999


@pytest.mark.slow
def test_mcrc_zs4_rank_matches_frozen_zs4_list():
    """liste_zs4_tum.csv'deki sira_zs4 ile aynı sıra (SaProt/ESM-2/ESM-1v LLR'leri ölçek çalışmasının deposundan)."""
    store = pd.read_pickle(REF_STORE)
    z4 = pd.read_csv(REF_ZS4).set_index("variant")
    store = store.set_index("variant").loc[z4.index]
    df = pd.DataFrame({"sap_llr": store["sap_llr"].values, "esm2_llr": store["esm2_llr"].values, "esm1v_llr": store["esm1v_llr"].values,
                       "mpnn_llr": z4["mpnn_llr"].values}, index=z4.index)
    score, rank = structmodel.zs4_columns(df)
    assert np.array_equal(score, z4["skor_zs4"].values)
    assert np.array_equal(rank, z4["sira_zs4"].values)
