"""v0.2.0 denetim düzeltmeleri: ikinci tur sessiz dönüştürme yok + uyarılar, ZS4 NaN-farkında sıralama, ProteinMPNN ağırlık yükleme güvenliği.
Çalıştırma: python -m pytest tests\\test_v02_fixes.py -q"""
import hashlib
import io
import json
import logging
import os
import warnings

import numpy as np
import pandas as pd
import pytest

from mcrc_tool import _paths, checks, round2, structmodel
from test_api import client, done_job, jobs_dir, synthetic_measurements, upload  # noqa: F401
from test_round2 import make_variants, meas

REAL_WEIGHTS = r"D:\ISEF2\mcrc_scale\audit11\dl_mpnn\repo\vanilla_model_weights\v_48_020.pt"
REAL_SHA = "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd"


# ================================================================ madde 4: round2 sessiz dönüştürme yok
@pytest.mark.parametrize("bad", [3.7, 7.5, True, False, "8", None, float("nan"), float("inf"), 0, 501, [8]])
def test_round2_n_must_be_integer(bad):
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(make_variants(), meas([]), n=bad)
    assert e.value.status == 400 and e.value.code == "GECERSIZ_PARAMETRE" and "'n'" in str(e.value)


def test_round2_n_integer_valued_float_is_accepted_exactly():
    assert len(round2.next_round(make_variants(), meas([]), n=8.0)["rows"]) == 8


@pytest.mark.parametrize("bad", [2.5, True, "2", 0, float("nan")])
def test_round2_max_per_position_must_be_integer(bad):
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(make_variants(), meas([]), max_per_position=bad)
    assert e.value.status == 400


@pytest.mark.parametrize("bad", [[3.7], [True], ["12"], [None], "12", 12, [float("nan")], [float("inf")]])
def test_round2_exclude_positions_must_be_integers(bad):
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(make_variants(), meas([]), exclude_positions=bad)
    assert e.value.status == 400 and "exclude_positions" in str(e.value)


@pytest.mark.parametrize("bad", ["A2C", [1], [None], 5])
def test_round2_exclude_variants_must_be_list_of_strings(bad):
    with pytest.raises(round2.Round2Error):
        round2.next_round(make_variants(), meas([]), exclude_variants=bad)


@pytest.mark.parametrize("field", ["experimental", "exclude_low_plddt"])
@pytest.mark.parametrize("bad", [1, 0, "true", None])
def test_round2_flags_must_be_bool(field, bad):
    with pytest.raises(round2.Round2Error):
        round2.next_round(make_variants(), meas([]), **{field: bad})


def test_round2_valid_integer_positions_work_and_exclude():
    v = make_variants()
    res = round2.next_round(v, meas([]), n=30, exclude_positions=[1, 2.0, 3])
    assert not {1, 2, 3} & {r["position"] for r in res["rows"]}
    assert res["params"]["exclude_positions"] == [1, 2, 3]


def test_round2_unknown_exclude_variants_are_reported_in_warnings():
    v = make_variants()
    known = v["variant"].iloc[0]
    res = round2.next_round(v, meas([]), n=10, exclude_variants=[known, "ZZ99Q", "a1b", known.lower()])
    codes = {w["code"]: w for w in res["warnings"]}
    w = codes["EXCLUDE_VARIANT_NOT_IN_TABLE"]
    assert w["level"] == "warn" and "ZZ99Q" in w["message"] and "A1B" in w["message"] and "2 ad" in w["message"]
    assert known.upper() not in w["message"] and known not in {r["variant"] for r in res["rows"]}      # tablodaki ad uyarıya girmez, dışlanır


def test_round2_no_warning_when_all_excluded_variants_exist():
    v = make_variants()
    res = round2.next_round(v, meas([]), n=5, exclude_variants=[v["variant"].iloc[3]])
    assert "EXCLUDE_VARIANT_NOT_IN_TABLE" not in {w["code"] for w in res["warnings"]}


def test_round2_low_plddt_excludes_nan_plddt_rows_and_counts_them():
    v = make_variants()
    nan_rows = [2, 5, 11, 40]
    v.loc[nan_rows, "plddt"] = np.nan
    res = round2.next_round(v, meas([]), n=60, exclude_low_plddt=True)
    assert res["excluded"]["plddt_missing"] == 4
    low = int((v["plddt"] < 70).sum())
    assert res["excluded"]["low_plddt"] == low
    assert not set(v.loc[nan_rows, "variant"]) & {r["variant"] for r in res["rows"]}
    w = {x["code"]: x for x in res["warnings"]}["PLDDT_MISSING_EXCLUDED"]
    assert "4" in w["message"] and "NaN" in w["message"] and w["level"] == "warn"


def test_round2_nan_plddt_rows_are_kept_when_flag_is_off_and_no_warning():
    v = make_variants()
    v.loc[[0, 1], "plddt"] = np.nan
    res = round2.next_round(v, meas([]), n=len(v), max_per_position=100)
    assert res["excluded"]["plddt_missing"] == 0 and "PLDDT_MISSING_EXCLUDED" not in {w["code"] for w in res["warnings"]}
    assert {v["variant"].iloc[0], v["variant"].iloc[1]} <= {r["variant"] for r in res["rows"]}


def test_round2_missing_plddt_column_all_nan_with_flag_warns_with_full_count():
    v = make_variants().drop(columns=["plddt"])
    res = round2.next_round(v, meas([]), n=5, exclude_low_plddt=True)
    assert res["excluded"]["plddt_missing"] == len(v) and res["rows"] == []
    assert "PLDDT_MISSING_EXCLUDED" in {w["code"] for w in res["warnings"]}


def test_round2_api_returns_the_new_warnings(client, done_job):
    assert upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job)).status_code == 200
    r = client.post(f"/api/jobs/{done_job}/round2", json={"n": 3, "exclude_variants": ["NOPE1X"], "exclude_low_plddt": True})
    assert r.status_code == 200, r.get_data(as_text=True)
    codes = {w["code"] for w in r.get_json()["warnings"]}
    assert "EXCLUDE_VARIANT_NOT_IN_TABLE" in codes
    for body in ({"n": 3.7}, {"n": True}, {"n": 7.5}, {"exclude_positions": [3.7]}, {"exclude_positions": [True]}):
        rr = client.post(f"/api/jobs/{done_job}/round2", json=body)
        assert rr.status_code == 400 and rr.get_json()["code"] == "GECERSIZ_PARAMETRE", body


# ================================================================ madde 5: zs4_columns NaN-farkında
def _panel(n=40, seed=3):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({c: rng.normal(size=n) for c in structmodel.ZS4_COMPONENTS})


@pytest.mark.parametrize("comp", structmodel.ZS4_COMPONENTS)
def test_zs4_nan_in_one_component_only_affects_those_rows(comp):
    df = _panel()
    bad = [4, 9, 30]
    df.loc[bad, comp] = np.nan
    with pytest.warns(UserWarning, match="3/40"):
        score, rank = structmodel.zs4_columns(df)
    assert np.isnan(score[bad]).all() and np.isnan(rank[bad]).all()
    ok = np.ones(len(df), bool); ok[bad] = False
    assert not np.isnan(score[ok]).any() and not np.isnan(rank[ok]).any()           # tüm sütun NaN OLMAZ (eski hata)
    ref_score, ref_rank = structmodel.zs4_columns(df[ok].reset_index(drop=True))     # geçerli satırlar içinde sıralamayla birebir aynı
    assert np.array_equal(score[ok], ref_score) and np.array_equal(rank[ok], ref_rank)
    assert rank[ok].min() == pytest.approx(1.0, abs=0.6) and rank[ok].max() <= ok.sum()


def test_zs4_nans_in_different_components_are_unioned_and_warning_names_counts():
    df = _panel()
    df.loc[1, "sap_llr"] = np.nan; df.loc[2, "esm2_llr"] = np.nan; df.loc[2, "mpnn_llr"] = np.nan; df.loc[3, "esm1v_llr"] = np.nan
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        score, rank = structmodel.zs4_columns(df)
    assert np.isnan(score[[1, 2, 3]]).all() and np.isfinite(score[4:]).all() and np.isfinite(score[0])
    msg = str(w[0].message)
    assert "3/40" in msg and "sap_llr" in msg and "esm2_llr" in msg and "mpnn_llr" in msg and "esm1v_llr" in msg


def test_zs4_all_nan_component_gives_all_nan_with_warning_and_clean_panel_no_warning():
    df = _panel(); df["esm2_llr"] = np.nan
    with pytest.warns(UserWarning):
        score, rank = structmodel.zs4_columns(df)
    assert np.isnan(score).all() and np.isnan(rank).all()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        score, rank = structmodel.zs4_columns(_panel())
    assert np.isfinite(score).all()


def test_zs4_nan_warning_is_logged(caplog):
    df = _panel(); df.loc[0, "sap_llr"] = np.nan
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"), pytest.warns(UserWarning):
        structmodel.zs4_columns(df)
    assert any("NaN" in r.getMessage() and r.levelno == logging.WARNING for r in caplog.records)


def test_score_table_reports_nan_rows_and_checks_emit_warning(monkeypatch):
    from mcrc_tool import models
    monkeypatch.setattr(models, "learned_score", lambda df, kind: None)
    df = _panel(60).assign(variant=[f"A{i}C" for i in range(60)])
    df.loc[[5, 6], "mpnn_llr"] = np.nan
    with pytest.warns(UserWarning):
        out, info = models.score_table(df)
    assert info["zs4_nan_rows"] == 2 and out["zs4_score"].isna().sum() == 2
    dd = pd.DataFrame({"plddt": [90.0] * 5, "esm2_llr": [0.0] * 5, "esm2_entropy": [0.0] * 5, "loglen": [5.0] * 5, "pos_full": [20] * 5})
    meta = dict(n_site_residues=1, full_length=100, region=[1, 100], structure_source="x", mpnn=dict(status="ok"))
    w = {x["code"]: x for x in checks.run_checks({"target": "activity", "arms": {}}, dd, meta, {"models": {}, "zs4_nan_rows": 2})}
    assert w["ZS4_NAN_ROWS"]["level"] == "warn" and "2 satırda" in w["ZS4_NAN_ROWS"]["message"]
    w = {x["code"] for x in checks.run_checks({"target": "activity", "arms": {}}, dd, meta, {"models": {}, "zs4_nan_rows": 0})}
    assert "ZS4_NAN_ROWS" not in w


# ================================================================ madde 6: ProteinMPNN ağırlık yükleme güvenliği
class _NeedsPickle:
    """weights_only=True ile yüklenemeyen (rastgele sınıf) nesne: klasik pickle gerektirir."""

    def __init__(self):
        self.x = 1


def _pickle_checkpoint(path):
    import torch
    torch.save({"num_edges": 48, "model_state_dict": {}, "obj": _NeedsPickle()}, str(path))
    return str(path)


def test_known_sha256_is_embedded_for_v_48_020():
    assert structmodel.KNOWN_PICKLE_SHA256[REAL_SHA] == "v_48_020.pt"
    if os.path.isfile(REAL_WEIGHTS):
        assert structmodel.file_sha256(REAL_WEIGHTS) == REAL_SHA               # koda gömülü değer, dosyadan hesaplanan değerdir


def test_real_weights_load_safely_without_pickle_fallback(caplog):
    if not os.path.isfile(REAL_WEIGHTS):
        pytest.skip("ağırlık dosyası yok")
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"):
        ck = structmodel.load_checkpoint(REAL_WEIGHTS, "cpu")
    assert {"num_edges", "model_state_dict"} <= set(ck)
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]      # güvenli yol: geri düşüş yok


def test_unsafe_checkpoint_with_unknown_hash_is_refused_not_silently_unpickled(tmp_path, caplog):
    path = _pickle_checkpoint(tmp_path / "v_48_020.pt")
    digest = structmodel.file_sha256(path)
    assert digest not in structmodel.KNOWN_PICKLE_SHA256
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"):
        with pytest.raises(structmodel.WeightsError) as e:
            structmodel.load_checkpoint(path, "cpu")
    assert digest in str(e.value) and "pickle" in str(e.value)
    recs = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert recs and "REDDEDİLDİ" in recs[0].getMessage() and digest in recs[0].getMessage()


def test_unsafe_checkpoint_with_known_hash_loads_with_warning_log(tmp_path, caplog, monkeypatch):
    path = _pickle_checkpoint(tmp_path / "w.pt")
    monkeypatch.setitem(structmodel.KNOWN_PICKLE_SHA256, structmodel.file_sha256(path), "test_weights.pt")
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"):
        ck = structmodel.load_checkpoint(path, "cpu")
    assert isinstance(ck["obj"], _NeedsPickle)
    recs = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert recs and "weights_only=False" in recs[0].getMessage() and "test_weights.pt" in recs[0].getMessage()


def test_hash_changes_with_file_content_so_modified_weights_are_refused(tmp_path, monkeypatch):
    path = _pickle_checkpoint(tmp_path / "w.pt")
    monkeypatch.setitem(structmodel.KNOWN_PICKLE_SHA256, structmodel.file_sha256(path), "x.pt")
    structmodel.load_checkpoint(path, "cpu")                                     # izinli
    with open(path, "ab") as f:                                                  # bir bayt eklendi -> özet değişir -> artık izinli değil
        f.write(b"\0")
    with pytest.raises(structmodel.WeightsError):
        structmodel.load_checkpoint(path, "cpu")


class _StubMPNN:
    def __init__(self, **kw):
        self.kw = kw

    def to(self, dev):
        return self

    def load_state_dict(self, sd):
        self.sd = sd

    def eval(self):
        return self


def _redirect_repo(monkeypatch, tmp_path, checkpoint_builder):
    """MCRC_MPNN_REPO başka klasöre yönlendirilmiş gibi: sahte depo + ağırlık dosyası."""
    repo = tmp_path / "baska_depo"
    (repo / "vanilla_model_weights").mkdir(parents=True)
    (repo / "protein_mpnn_utils.py").write_text("")
    checkpoint_builder(repo / "vanilla_model_weights" / "v_48_020.pt")
    monkeypatch.setattr(_paths, "MPNN_REPO", str(repo))
    monkeypatch.setattr(_paths, "MPNN_WEIGHTS", "v_48_020")
    monkeypatch.setattr(structmodel, "_state", {"mod": None, "models": {}})
    monkeypatch.setattr(structmodel, "_import", lambda: type("M", (), {"ProteinMPNN": _StubMPNN}))
    return repo


def test_redirected_repo_gets_the_same_check_unknown_hash_refused(monkeypatch, tmp_path, caplog):
    _redirect_repo(monkeypatch, tmp_path, _pickle_checkpoint)
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"):
        with pytest.raises(structmodel.WeightsError):
            structmodel._get_model()
    assert any("REDDEDİLDİ" in r.getMessage() for r in caplog.records)
    assert structmodel._state["models"] == {}


def test_redirected_repo_with_known_hash_is_allowed_and_logged(monkeypatch, tmp_path, caplog):
    repo = _redirect_repo(monkeypatch, tmp_path, _pickle_checkpoint)
    monkeypatch.setitem(structmodel.KNOWN_PICKLE_SHA256, structmodel.file_sha256(str(repo / "vanilla_model_weights" / "v_48_020.pt")), "kopya")
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"):
        model = structmodel._get_model()
    assert isinstance(model, _StubMPNN) and model.kw["k_neighbors"] == 48
    assert any("weights_only=False" in r.getMessage() for r in caplog.records)


def test_redirected_repo_with_safe_checkpoint_loads_without_hash_requirement(monkeypatch, tmp_path, caplog):
    import torch

    def safe(path):
        torch.save({"num_edges": 32, "noise_level": 0.2, "model_state_dict": {"a": torch.zeros(1)}}, str(path))
    _redirect_repo(monkeypatch, tmp_path, safe)
    with caplog.at_level(logging.WARNING, logger="mcrc_tool.structmodel"):
        model = structmodel._get_model()
    assert model.kw["k_neighbors"] == 32 and not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_source_has_no_silent_pickle_fallback():
    import inspect
    src = inspect.getsource(structmodel)
    assert src.count("torch.load(path, map_location=device, weights_only=False)") == 1          # pickle yüklemesi tek ve denetimli yerde
    assert src.count("torch.load(") == 2                                                         # biri weights_only=True, biri yukarıdaki
    assert "torch.load" not in inspect.getsource(structmodel._get_model)                       # _get_model doğrudan torch.load çağırmaz
