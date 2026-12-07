"""measurements.py testleri: içe alma, kontrol etiketleri, batch içi WT normalizasyonu."""
import numpy as np
import pandas as pd
import pytest

from mcrc_tool import measurements as M


def sample_df():
    return pd.DataFrame({
        "variant": ["WT", "WT", "N940V", "N940V", "A12G", "DEAD", "POSC"],
        "value": [10.0, 10.0, 30.0, 34.0, 5.0, 0.5, 20.0],
        "batch": ["b1"] * 7,
        "control": ["", "", "", "", "", "neg", "pos"],
    })


def test_load_columns_defaults_and_inference():
    out = M.load_measurements(pd.DataFrame({"variant": ["WT", "N940V", "N940V", "EV"], "value": [1, 2, 3, 0.1]}))
    assert list(out.columns) == M.COLUMNS
    assert out["batch"].tolist() == ["1"] * 4
    assert out["replicate"].tolist() == [1, 1, 2, 1]  # (varyant, batch) içinde sayılır
    assert out["control"].tolist() == ["wt", "", "", "empty"]  # WT/EV adından çıkarım
    assert (out["arm"] == "").all()


def test_load_csv_xlsx_with_aliases_and_decimal_comma(tmp_path):
    raw = pd.DataFrame({"Varyant": ["WT", "A1B"], "Değer": ["10,5", "21"], "Parti": ["x", "x"],
                        "Kontrol": ["", "pozitif"], "Kol": ["", "zs_rank"]})
    f = tmp_path / "m.csv"
    raw.to_csv(f, index=False, sep=";")
    out = M.load_measurements(f)
    assert out["value"].tolist() == [10.5, 21.0]
    assert out["control"].tolist() == ["wt", "pos"] and out["arm"].tolist() == ["", "zs_rank"]
    fx = tmp_path / "m.xlsx"
    raw.assign(Değer=[10.5, 21.0]).to_excel(fx, index=False)
    assert M.load_measurements(fx)["batch"].tolist() == ["x", "x"]


def test_load_errors_are_explicit():
    with pytest.raises(ValueError, match="eksik sütun.*value"):
        M.load_measurements(pd.DataFrame({"variant": ["a"]}))
    with pytest.raises(ValueError, match="Sayı olmayan"):
        M.load_measurements(pd.DataFrame({"variant": ["a", "b"], "value": [1.0, "abc"]}))
    with pytest.raises(ValueError, match="Boş varyant"):
        M.load_measurements(pd.DataFrame({"variant": ["a", None], "value": [1.0, 2.0]}))
    with pytest.raises(ValueError, match="Bilinmeyen kontrol etiketi"):
        M.load_measurements(pd.DataFrame({"variant": ["a"], "value": [1.0], "control": ["garip"]}))
    with pytest.raises(ValueError, match="boş hücre"):
        M.load_measurements(pd.DataFrame({"variant": ["a", "b"], "value": [1.0, 2.0], "batch": ["x", None]}))
    with pytest.raises(FileNotFoundError):
        M.load_measurements("yok.csv")


def test_to_ratio_replicate_aware_and_keeps_controls():
    r = M.to_ratio(M.load_measurements(sample_df())).set_index("variant")
    assert r.loc["WT", "ratio"] == pytest.approx(1.0)
    assert r.loc["N940V", "ratio"] == pytest.approx(3.2)  # ort(3.0, 3.4)
    assert r.loc["N940V", "n_rep"] == 2
    assert r.loc["N940V", "ratio_sd"] == pytest.approx(np.std([3.0, 3.4], ddof=1))
    assert np.isnan(r.loc["A12G", "ratio_sd"]) and r.loc["A12G", "n_rep"] == 1
    assert r.loc["DEAD", "control"] == "neg" and r.loc["POSC", "control"] == "pos"
    assert r.loc["WT", "control"] == "wt"


def test_to_ratio_normalizes_within_each_batch():
    df = pd.DataFrame({
        "variant": ["WT", "V1", "WT", "V1", "V2"],
        "value": [10.0, 20.0, 40.0, 40.0, 100.0],
        "batch": ["b1", "b1", "b2", "b2", "b2"],
    })
    r = M.to_ratio(df).set_index("variant")
    assert r.loc["V1", "ratio"] == pytest.approx((2.0 + 1.0) / 2)  # b1: 20/10, b2: 40/40
    assert r.loc["V2", "ratio"] == pytest.approx(2.5)
    rows = M.to_ratio_rows(M.load_measurements(df))
    assert rows["ratio"].tolist() == pytest.approx([1.0, 2.0, 1.0, 1.0, 2.5])


def test_to_ratio_error_when_a_batch_has_no_wt():
    df = pd.DataFrame({"variant": ["WT", "V1", "V2"], "value": [10.0, 20.0, 5.0], "batch": ["b1", "b1", "b2"]})
    with pytest.raises(ValueError, match="WT ölçümü yok: b2"):
        M.to_ratio(df)


def test_to_ratio_custom_wt_label_and_nonpositive_wt():
    df = pd.DataFrame({"variant": ["vahsi", "V1"], "value": [10.0, 25.0]})
    assert M.to_ratio(df, wt_label="vahsi").set_index("variant").loc["V1", "ratio"] == pytest.approx(2.5)
    with pytest.raises(ValueError, match="WT ölçümü yok"):
        M.to_ratio(df)  # varsayılan "WT" etiketi bulunamaz
    with pytest.raises(ValueError, match="sıfır veya negatif"):
        M.to_ratio(pd.DataFrame({"variant": ["WT", "V1"], "value": [0.0, 1.0]}))
