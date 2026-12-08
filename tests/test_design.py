"""Tasarım hesaplayıcısı (mcrc_tool.design): kesin Fisher gücü bağımsız yolla yeniden hesaplanır; Plan/MCR-C_Ogrenen_Katman_Analizi
güç tablosu (3000 simülasyon) ile karşılaştırılır. Tam hesapla simülasyon arasındaki küçük fark BELGELENİR (aşağıdaki PDF_TABLE)."""
import itertools
import math

import pytest
from scipy.stats import binom, fisher_exact

from mcrc_tool import design

# Plan/MCR-C_Ogrenen_Katman_Analizi.pdf, "Kol farkını görme gücü (Fisher tek yönlü, α = 0,05, 3000 simülasyon)"
PDF_TABLE = [
    (8, 6, 0.30, 0.15, 0.02),
    (8, 6, 0.40, 0.15, 0.06),
    (8, 6, 0.50, 0.15, 0.16),
    (26, 26, 0.30, 0.15, 0.27),
    (26, 26, 0.40, 0.15, 0.53),
    (26, 26, 0.50, 0.15, 0.81),
]
# 3000 denemede güç ≈ 0,5 için standart hata ≈ 0,009; 3 SE ≈ 0,027 -> 0,03 toleransı
SIM_TOL = 0.03


def brute_power(n1, p1, n2, p2, alpha, alternative):
    """Bağımsız yol: her (x1, x2) için scipy.stats.fisher_exact; binom ağırlıklı toplam."""
    total = 0.0
    for x1, x2 in itertools.product(range(n1 + 1), range(n2 + 1)):
        _, p = fisher_exact([[x1, n1 - x1], [x2, n2 - x2]], alternative="greater" if alternative == "greater" else "two-sided")
        if p <= alpha + 1e-9:
            total += binom.pmf(x1, n1, p1) * binom.pmf(x2, n2, p2)
    return total


@pytest.mark.parametrize("n1,n2,p1,p2,sim", PDF_TABLE)
def test_exact_power_matches_pdf_simulation_within_monte_carlo_error(n1, n2, p1, p2, sim):
    exact = design.fisher_power(n1, p1, n2, p2, 0.05, "greater")
    assert abs(exact - sim) <= SIM_TOL, f"{n1} vs {n2} ({p1}/{p2}): tam {exact:.4f}, PDF (simülasyon) {sim}"


def test_documented_differences_between_exact_and_simulation():
    """Fark tablosu: en büyük sapma 26 vs 26, p 0,40/0,15 (tam 0,554 vs simülasyon 0,53; ≈ 2,6 standart hata)."""
    diffs = {(n1, n2, p1): design.fisher_power(n1, p1, n2, 0.15) - sim for n1, n2, p1, _, sim in PDF_TABLE}
    worst = max(diffs, key=lambda k: abs(diffs[k]))
    assert worst == (26, 26, 0.40)
    assert 0.02 < diffs[worst] < 0.03
    assert all(abs(d) < 0.03 for d in diffs.values())


@pytest.mark.parametrize("n1,n2", [(1, 1), (2, 3), (4, 4), (5, 7), (8, 6), (10, 3)])
@pytest.mark.parametrize("p1,p2", [(0.3, 0.15), (0.5, 0.5), (0.9, 0.1), (0.0, 0.4), (1.0, 0.2)])
@pytest.mark.parametrize("alt", ["greater", "two-sided"])
def test_power_matches_scipy_fisher_bruteforce(n1, n2, p1, p2, alt):
    assert design.fisher_power(n1, p1, n2, p2, 0.05, alt) == pytest.approx(brute_power(n1, p1, n2, p2, 0.05, alt), abs=1e-9)


def test_power_matches_bruteforce_at_the_pdf_designs():
    for n1, n2, p1, p2, _ in PDF_TABLE:
        assert design.fisher_power(n1, p1, n2, p2) == pytest.approx(brute_power(n1, p1, n2, p2, 0.05, "greater"), abs=1e-9)


def test_type1_error_never_exceeds_alpha_exact_test():
    for n1, n2 in [(8, 6), (10, 10), (26, 26), (5, 20)]:
        for p in (0.05, 0.15, 0.3, 0.5):
            assert design.type1_error(n1, n2, p, 0.05) <= 0.05 + 1e-9


def test_power_limits_and_monotone_in_p1():
    assert design.fisher_power(20, 0.15, 20, 0.15) <= 0.05 + 1e-9               # fark yok: en çok alfa
    assert design.fisher_power(20, 1.0, 20, 0.0) == pytest.approx(1.0)           # mutlak fark
    vals = [design.fisher_power(26, p1, 26, 0.15) for p1 in (0.2, 0.3, 0.4, 0.5, 0.6)]
    assert vals == sorted(vals)


@pytest.mark.parametrize("n,p,expected", [(8, 0.1, 0.5695327899), (8, 0.2, 0.8322278400), (8, 0.3, 0.94235199), (26, 0.05, 0.7365)])
def test_at_least_one_matches_pdf_values(n, p, expected):
    got = design.at_least_one(n, p)
    assert got == pytest.approx(expected, abs=5e-5)
    assert got == pytest.approx(1 - (1 - p) ** n)
    # PDF'teki yuvarlanmış yüzdeler: %57, %83, %94, %74
    assert round(100 * got) in (57, 83, 94, 74)


def test_at_least_one_edges():
    assert design.at_least_one(0, 0.5) == 0.0
    assert design.at_least_one(5, 0.0) == 0.0
    assert design.at_least_one(5, 1.0) == 1.0


def test_n_for_at_least_one():
    n = design.n_for_at_least_one(0.1, 0.8)
    assert design.at_least_one(n, 0.1) >= 0.8 > design.at_least_one(n - 1, 0.1)
    assert design.n_for_at_least_one(0.0, 0.8) is None


def test_required_n_first_crossing_and_stability():
    r = design.required_n(0.50, 0.15, 0.80)
    assert r["reached"] and r["n1"] == r["n2"] == 26                              # PDF: kol başına ≈ 26 (güç 0,81)
    assert design.fisher_power(r["n1"], 0.5, r["n2"], 0.15) >= 0.80
    assert design.fisher_power(r["n1"] - 1, 0.5, r["n2"] - 1, 0.15) < 0.80       # bir önceki n yetmiyor
    assert r["n1_stable"] >= r["n1"]
    for n in range(r["n1_stable"], r["n1_stable"] + 15):                          # kararlı n'den sonra güç hedefin altına inmez
        assert design.fisher_power(n, 0.5, n, 0.15) >= 0.80 - 1e-12


def test_required_n_values_for_pdf_scenarios_are_computed_not_invented():
    a = design.required_n(0.30, 0.15, 0.80)
    b = design.required_n(0.40, 0.15, 0.80)
    assert a["reached"] and b["reached"] and a["n1"] > b["n1"] > 26
    assert design.fisher_power(a["n1"], 0.3, a["n2"], 0.15) >= 0.80
    assert design.fisher_power(b["n1"], 0.4, b["n2"], 0.15) >= 0.80


def test_required_n_unreachable_and_bad_direction():
    r = design.required_n(0.2, 0.15, 0.80, n_max=20)
    assert not r["reached"] and r["n1"] is None and "ulaşılamadı" in r["reason"]
    r = design.required_n(0.1, 0.3, 0.80)
    assert not r["reached"] and "p1" in r["reason"]


def test_required_n_unequal_ratio():
    r = design.required_n(0.5, 0.15, 0.80, ratio=2.0, n_max=100)
    assert r["reached"] and r["n2"] == 2 * r["n1"]
    assert design.fisher_power(r["n1"], 0.5, r["n2"], 0.15) >= 0.80


def test_min_detectable_p1_is_consistent():
    p1 = design.min_detectable_p1(26, 26, 0.15, 0.80)
    assert p1 is not None and 0.45 < p1 <= 0.55
    assert design.fisher_power(26, p1, 26, 0.15) >= 0.80
    assert design.fisher_power(26, p1 - 0.001, 26, 0.15) < 0.80
    assert design.min_detectable_p1(3, 3, 0.15, 0.80) is None


# ---------------------------------------------------------------- birleşik hesap ve uyarılar
def test_calculate_defaults_emit_not_comparable_and_list_defaults():
    r = design.calculate({})
    assert r["inputs"]["n1"] == 8 and r["inputs"]["n2"] == 6 and r["inputs"]["p1"] == 0.30 and r["inputs"]["p2"] == 0.15
    assert {"n1", "n2", "p1", "p2", "alpha", "target_power"} <= set(r["defaults_used"])
    codes = {w["code"]: w for w in r["warnings"]}
    assert "NOT_COMPARABLE" in codes and codes["NOT_COMPARABLE"]["level"] == "critical"
    assert codes["NOT_COMPARABLE"]["message"].startswith("!!!!!!!! kollar kıyaslanamaz")
    assert "ASSUMPTION" in codes and "DEFAULTS_USED" in codes
    assert r["power"]["power"] == pytest.approx(0.0224, abs=5e-4) and r["power"]["comparable"] is False
    assert r["required_n"]["reached"] and r["required_n"]["n1"] > 8


def test_calculate_comparable_design_has_no_not_comparable_warning():
    r = design.calculate({"n1": 30, "n2": 30, "p1": 0.5, "p2": 0.15})
    assert r["power"]["comparable"] is True
    assert "NOT_COMPARABLE" not in {w["code"] for w in r["warnings"]}
    assert "n1" not in r["defaults_used"] and "alpha" in r["defaults_used"]


def test_calculate_user_values_override_and_roundtrip():
    r = design.calculate({"n1": 12, "n2": 12, "p1": 0.6, "p2": 0.2, "alpha": 0.1, "alternative": "two-sided", "p_good": [0.05], "n_select": 10})
    assert r["inputs"]["alpha"] == 0.1 and r["inputs"]["alternative"] == "two-sided"
    assert r["power"]["power"] == pytest.approx(brute_power(12, 0.6, 12, 0.2, 0.1, "two-sided"), abs=1e-9)
    assert r["at_least_one"]["rows"][0]["prob"] == pytest.approx(1 - 0.95 ** 10)


@pytest.mark.parametrize("bad", [
    {"p1": 1.5}, {"p2": -0.1}, {"p1": "x"}, {"n1": 0}, {"n1": 2.5}, {"n2": "a"}, {"alpha": 0}, {"alpha": 1}, {"alternative": "less"},
    {"target_power": 2}, {"p_good": []}, {"p_good": "0.1"}, {"p_good": [1.5]}, {"bilinmeyen": 1}, {"n_max": 1}, {"n1": 10 ** 7},
])
def test_calculate_rejects_bad_input_with_turkish_message(bad):
    with pytest.raises(design.DesignError) as e:
        design.calculate(bad)
    assert str(e.value).strip()


def test_calculate_non_dict():
    with pytest.raises(design.DesignError):
        design.calculate([1, 2])


def test_reference_table_rows():
    rows = design.reference_table([(8, 6)], extra_equal=(26,))
    assert len(rows) == 6 and rows[0]["n1"] == 8 and rows[-1]["n1"] == 26
    assert all(0 <= r["power"] <= 1 for r in rows)
    assert math.isclose(rows[0]["power"], design.fisher_power(8, 0.3, 6, 0.15))
