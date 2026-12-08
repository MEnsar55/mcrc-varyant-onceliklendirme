"""plate.py testleri: dosya okuma (uzun/geniş, CSV/XLSX), hız hesabı, WT'ye oran ve QC."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mcrc_tool import plate

PATH_CM = 0.55
TIMES = np.arange(0, 361, 15.0)  # 0-360 sn, 15 sn aralık


def slope_for_rate(rate_uM_min):
    """Verilen hız (µM/dk) için A340 eğimi (1/sn); hız formülünün tersi."""
    return -rate_uM_min * 1e-6 * plate.EPS_NADPH_340 * PATH_CM / 60.0


def make_long(spec, noise=0.0, seed=0, a0=1.2):
    """spec: {yapı: [kuyu başına hız (µM/dk), ...]} -> uzun biçim DataFrame."""
    rng = np.random.default_rng(seed)
    rows = []
    for construct, rates in spec.items():
        for i, rate in enumerate(rates, start=1):
            well = f"{construct}_{i}"
            a = a0 + slope_for_rate(rate) * TIMES + rng.normal(0, noise, len(TIMES))
            rows += [dict(construct=construct, well=well, time_s=t, a340=v) for t, v in zip(TIMES, a)]
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ hız hesabı
def test_well_rate_recovers_known_rate_and_matches_scipy():
    rng = np.random.default_rng(1)
    a = 1.2 + slope_for_rate(25.0) * TIMES + rng.normal(0, 0.002, len(TIMES))
    r = plate.well_rate(TIMES, a, path_cm=PATH_CM)
    assert r["ok"] and r["rate_uM_min"] == pytest.approx(25.0, rel=0.02)
    # bağımsız doğrulama: scipy.linregress ile eğim ve R2
    m = (TIMES >= 60) & (TIMES <= 300)
    lr = stats.linregress(TIMES[m], a[m])
    assert r["rate_uM_min"] == pytest.approx(-lr.slope * 60 / (plate.EPS_NADPH_340 * PATH_CM) * 1e6)
    assert r["r2"] == pytest.approx(lr.rvalue ** 2)


def test_well_rate_rejects_positive_slope_noise_and_short_window():
    up = plate.well_rate(TIMES, 0.5 + 0.001 * TIMES)
    assert not up["ok"] and "pozitif" in up["reason"]
    noisy = np.random.default_rng(3).normal(1.0, 0.05, len(TIMES))
    assert not plate.well_rate(TIMES, noisy)["ok"]
    short = plate.well_rate(TIMES[:3], [1, 0.9, 0.8])
    assert not short["ok"] and "<5" in short["reason"]


# ------------------------------------------------------------------ okuma
def test_read_plate_long_csv_and_aliases(tmp_path):
    long = make_long({"WT": [20, 20], "EV": [1, 1]})
    f = tmp_path / "p.csv"
    long.to_csv(f, index=False)
    out = plate.read_plate(f)
    assert list(out.columns) == ["construct", "well", "time_s", "a340"]
    assert len(out) == len(long)

    # Türkçe sütun adları + noktalı virgül ayraç + ondalık virgül
    tr = long.rename(columns={"construct": "Yapı", "well": "Kuyu", "time_s": "Zaman", "a340": "A340"})
    g = tmp_path / "tr.csv"
    g.write_text(tr.to_csv(index=False, sep=";", decimal=","), encoding="utf-8")
    out2 = plate.read_plate(g)
    assert out2["a340"].to_numpy() == pytest.approx(long["a340"].to_numpy())


def test_read_plate_long_xlsx(tmp_path):
    long = make_long({"WT": [20, 20], "EV": [1, 1]})
    f = tmp_path / "p.xlsx"
    long.to_excel(f, index=False)
    out = plate.read_plate(f)
    assert set(out["construct"]) == {"WT", "EV"} and len(out) == len(long)


def make_wide(spec):
    long = make_long(spec)
    wide = long.pivot(index="time_s", columns="well", values="a340").reset_index()
    layout = {w: c for c, w in set(zip(long["construct"], long["well"]))}
    return wide, layout


def test_read_plate_wide_with_dict_layout_csv_and_xlsx(tmp_path):
    wide, layout = make_wide({"WT": [20, 20], "EV": [1, 1], "V1": [10, 10]})
    f = tmp_path / "w.csv"
    wide.to_csv(f, index=False)
    out = plate.read_plate(f, layout=layout)
    assert set(out["construct"]) == {"WT", "EV", "V1"}
    assert len(out) == wide.shape[0] * (wide.shape[1] - 1)

    fx = tmp_path / "w.xlsx"
    wide.to_excel(fx, index=False)
    assert len(plate.read_plate(fx, layout=layout)) == len(out)

    # yerleşim CSV dosyası olarak
    lay = tmp_path / "layout.csv"
    pd.DataFrame({"well": list(layout), "construct": list(layout.values())}).to_csv(lay, index=False)
    assert set(plate.read_plate(f, layout=lay)["construct"]) == {"WT", "EV", "V1"}


def test_read_plate_wide_minutes_converted_to_seconds(tmp_path):
    wide, layout = make_wide({"WT": [20], "EV": [1]})
    wide = wide.rename(columns={"time_s": "time_min"})
    wide["time_min"] = wide["time_min"] / 60.0
    out = plate.read_plate(wide, layout=layout)
    assert out["time_s"].max() == pytest.approx(360.0)


def test_read_plate_layout_normalizes_well_names():
    wide = pd.DataFrame({"time_s": TIMES, "A01": 1.0 - 0.001 * TIMES, "A2": 1.0 - 0.002 * TIMES})
    out = plate.read_plate(wide, layout={"a1": "WT", "A02": "EV"})
    assert set(out["construct"]) == {"WT", "EV"}


def test_read_plate_errors_are_clear_turkish():
    long = make_long({"WT": [20]})
    with pytest.raises(ValueError, match="eksik sütun.*a340"):
        plate.read_plate(long.drop(columns=["a340"]))
    with pytest.raises(ValueError, match="eksik sütun.*time_s"):
        plate.read_plate(long.drop(columns=["time_s"]))
    with pytest.raises(ValueError, match="construct"):
        plate.read_plate(long.drop(columns=["construct"]))
    wide, layout = make_wide({"WT": [20], "EV": [1]})
    with pytest.raises(ValueError, match="yerleşim"):
        plate.read_plate(wide)  # geniş biçim, layout yok
    with pytest.raises(ValueError, match="Yerleşimde bulunmayan kuyular"):
        plate.read_plate(wide, layout={"WT_1": "WT"})
    with pytest.raises(ValueError, match="tanınamadı"):
        plate.read_plate(pd.DataFrame({"foo": [1], "bar": [2]}))
    with pytest.raises(FileNotFoundError, match="bulunamadı"):
        plate.read_plate("yok_dosya.csv")
    with pytest.raises(ValueError, match="Desteklenmeyen"):
        plate.read_plate(__file__)


def test_read_plate_warns_on_unusable_rows():
    long = make_long({"WT": [20]})
    long.loc[0, "a340"] = np.nan
    with pytest.warns(UserWarning, match="kullanılmadı"):
        out = plate.read_plate(long)
    assert len(out) == len(long) - 1


# ------------------------------------------------------------------ analiz
def test_analyze_plate_recovers_known_ratios():
    spec = {"EV": [2.0, 2.2, 1.8], "WT": [42.0, 41.0, 43.0, 42.0],
            "V_half": [22.0, 21.0, 23.0], "V_dead": [2.1, 1.9, 2.0], "V_two": [82.0, 84.0, 86.0]}
    res = plate.analyze_plate(make_long(spec, noise=0.001, seed=2), n_boot=500, seed=1).set_index("construct")
    # net hız = hız - EV(2.0); WT net = 40
    assert res.loc["V_half", "ratio"] == pytest.approx(20.0 / 40.0, rel=0.05)
    assert res.loc["V_two", "ratio"] == pytest.approx(82.0 / 40.0, rel=0.05)
    assert res.loc["V_dead", "ratio"] == pytest.approx(0.0, abs=0.05)
    assert res.loc["WT", "ratio"] == 1.0
    for c in ("V_half", "V_two"):
        assert res.loc[c, "lo"] <= res.loc[c, "ratio"] <= res.loc[c, "hi"]
    assert list(plate.analyze_plate(make_long(spec), n_boot=100).columns[:7]) == \
        ["construct", "ratio", "lo", "hi", "n", "n_ok_wells", "qc"]


def test_analyze_plate_never_drops_constructs_and_reports_qc():
    spec = {"EV": [2.0, 2.2, 1.8], "WT": [40.0, 41.0, 42.0], "GOOD": [20.0, 21.0, 22.0],
            "FLAT": [0.0, 0.0, 0.0], "ONE_OK": [30.0, 30.0, 30.0]}
    long = make_long(spec, noise=0.0005, seed=4)
    # ONE_OK: iki kuyuyu bozuk (gürültü) yap, tek kuyu sağlam kalsın
    for w in ("ONE_OK_2", "ONE_OK_3"):
        m = long["well"] == w
        long.loc[m, "a340"] = np.random.default_rng(9).normal(1.0, 0.1, m.sum())
    res = plate.analyze_plate(long, n_boot=300).set_index("construct")
    assert set(res.index) == set(spec)  # hiçbiri atılmadı
    assert res.loc["FLAT", "n_ok_wells"] == 0 and np.isnan(res.loc["FLAT", "ratio"])
    assert "oran hesaplanamadı" in res.loc["FLAT", "qc"]
    assert res.loc["ONE_OK", "n_ok_wells"] == 1 and not np.isnan(res.loc["ONE_OK", "ratio"])
    assert np.isnan(res.loc["ONE_OK", "lo"]) and "GA hesaplanamadı" in res.loc["ONE_OK", "qc"]
    assert "ONE_OK_2" in res.loc["ONE_OK", "flagged"]
    assert res.loc["GOOD", "qc"].startswith("TAMAM") and res.loc["GOOD", "n"] == 3
    assert "Boş vektör" in res.loc["EV", "qc"] and np.isnan(res.loc["EV", "ratio"])


def test_analyze_plate_empty_vector_spread_reported():
    spec = {"EV": [1.0, 2.0, 3.0], "WT": [40.0, 40.0, 40.0], "V": [20.0, 20.0, 20.0]}
    res = plate.analyze_plate(make_long(spec), n_boot=100)
    ev = res.attrs["empty_vector"]
    assert ev["n"] == 3 and ev["mean"] == pytest.approx(2.0, rel=1e-3)
    assert ev["sd"] == pytest.approx(np.std([1, 2, 3], ddof=1), rel=1e-3)
    assert ev["cv"] == pytest.approx(ev["sd"] / 2.0, rel=1e-3)
    assert res.attrs["wt_net"] == pytest.approx(38.0, rel=1e-3)


def test_analyze_plate_flags_signal_inside_ev_noise():
    spec = {"EV": [0.0, 4.0, 8.0], "WT": [60.0, 60.0, 60.0], "WEAK": [4.0, 5.0, 4.5]}
    res = plate.analyze_plate(make_long(spec), n_boot=100, min_r2=0.0).set_index("construct")
    assert "boş vektör SD" in res.loc["WEAK", "qc"] and res.loc["WEAK", "qc"].startswith("UYARI")


def test_analyze_plate_errors_and_no_empty_option():
    spec = {"WT": [40.0, 41.0], "V": [20.0, 21.0]}
    long = make_long(spec)
    with pytest.raises(ValueError, match="Boş vektör etiketi 'EV' plakada yok"):
        plate.analyze_plate(long)
    res = plate.analyze_plate(long, empty=None, n_boot=100).set_index("construct")
    assert res.loc["V", "ratio"] == pytest.approx(20.5 / 40.5, rel=1e-3)
    with pytest.raises(ValueError, match="WT etiketi"):
        plate.analyze_plate(long, wt="XX", empty=None)
    with pytest.raises(ValueError, match="Eksik sütun"):
        plate.analyze_plate(long.drop(columns=["a340"]), empty=None)
    bad_wt = make_long({"WT": [0.0, 0.0], "V": [20.0, 21.0]})
    with pytest.raises(ValueError, match="WT için süzgeçten geçen kuyu yok"):
        plate.analyze_plate(bad_wt, empty=None)


def test_analyze_plate_is_reproducible_with_seed():
    spec = {"EV": [2.0, 2.2, 1.8], "WT": [40.0, 42.0, 41.0], "V": [20.0, 23.0, 21.0]}
    long = make_long(spec, noise=0.001, seed=5)
    a = plate.analyze_plate(long, n_boot=300, seed=7)
    b = plate.analyze_plate(long, n_boot=300, seed=7)
    pd.testing.assert_frame_equal(a, b)
