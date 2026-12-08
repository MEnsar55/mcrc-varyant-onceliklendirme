"""Tasarım hesaplayıcısı: hesap yükü sınırları, verimli kesin Fisher gücü ve ESKİ yavaş tam hesapla BİREBİR aynı sonuçlar.

Eski yöntem (v0.2 ilk sürüm): her (x1, x2) için ret tablosu + dış çarpım (O(n1 * n2) bellek, 8000 vs 8000 için ≈ 20 s). Burada
  * `reference_*` işlevleri bu eski yöntemin kopyasıdır (yalnız test referansı),
  * scipy.stats.fisher_exact tabanlı kaba kuvvet (8v6 ve 26v26 hücreleri) bağımsız ikinci referanstır,
  * tests/design_golden.json: eski kodla (değişiklikten ÖNCE) üretilmiş altın değerler.
"""
import itertools
import json
import os
import time
import tracemalloc

import numpy as np
import pytest
from scipy.special import gammaln
from scipy.stats import binom, fisher_exact

from mcrc_tool import design

GOLDEN = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "design_golden.json"), encoding="utf-8"))
TOL = 1e-12


# ---------------------------------------------------------------- eski yavaş tam hesap (test referansı)
def _hyper_pmf(a, N, K, n1):
    lc = lambda n, k: gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return np.exp(lc(K, a) + lc(N - K, n1 - a) - lc(N, n1))


def reference_reject_table(n1, n2, alpha, alternative):
    N = n1 + n2
    rej = np.zeros((n1 + 1, n2 + 1), bool)
    for K in range(N + 1):
        lo, hi = max(0, K - n2), min(K, n1)
        a = np.arange(lo, hi + 1)
        pm = _hyper_pmf(a, N, K, n1)
        if alternative == "greater":
            p = np.cumsum(pm[::-1])[::-1]
        else:
            order = np.argsort(pm); cum = np.cumsum(pm[order])
            idx = np.searchsorted(pm[order], pm * (1 + 1e-7), side="right")
            p = cum[idx - 1]
        rej[a, K - a] = p <= alpha + 1e-9
    return rej


def reference_power(n1, p1, n2, p2, alpha=0.05, alternative="greater"):
    rej = reference_reject_table(n1, n2, alpha, alternative)
    return float((rej * np.outer(binom.pmf(np.arange(n1 + 1), n1, p1), binom.pmf(np.arange(n2 + 1), n2, p2))).sum())


def scipy_bruteforce_power(n1, p1, n2, p2, alpha, alternative):
    total = 0.0
    for x1, x2 in itertools.product(range(n1 + 1), range(n2 + 1)):
        _, p = fisher_exact([[x1, n1 - x1], [x2, n2 - x2]], alternative="greater" if alternative == "greater" else "two-sided")
        if p <= alpha + 1e-9:
            total += binom.pmf(x1, n1, p1) * binom.pmf(x2, n2, p2)
    return total


def assert_same(a, b, path=""):
    """İç içe yapıları karşılaştırır: sayılar TOL içinde, geri kalanı eşit."""
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a) == set(b), path
        for k in a:
            assert_same(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)):
            assert_same(x, y, f"{path}[{i}]")
    elif isinstance(a, float) and isinstance(b, float):
        assert abs(a - b) <= TOL, f"{path}: {a} != {b}"
    else:
        assert a == b, f"{path}: {a!r} != {b!r}"


# ---------------------------------------------------------------- eski sonuçlarla birebir aynı
def test_power_matches_golden_values_from_old_implementation():
    assert len(GOLDEN["power"]) >= 400
    for n1, n2, p1, p2, alpha, alt, expected in GOLDEN["power"]:
        assert design.fisher_power(n1, p1, n2, p2, alpha, alt) == pytest.approx(expected, abs=TOL), (n1, n2, p1, p2, alpha, alt)


def test_required_n_min_detectable_and_calculate_match_golden():
    for p1, p2, tp, a, alt, ratio, nm, expected in GOLDEN["required_n"]:
        assert_same(design.required_n(p1, p2, tp, a, alt, ratio, nm), expected, "required_n")
    for n1, n2, p2, tp, a, alt, expected in GOLDEN["min_detectable"]:
        assert design.min_detectable_p1(n1, n2, p2, tp, a, alt) == expected
    assert_same(design.calculate({}), GOLDEN["calculate_default"], "calculate_default")
    assert_same(design.calculate({"n1": 26, "n2": 26, "p1": 0.5, "p2": 0.15, "n_max": 120}), GOLDEN["calculate_custom"], "calculate_custom")


@pytest.mark.parametrize("n1,n2", [(8, 6), (26, 26)])
@pytest.mark.parametrize("p1,p2", [(0.30, 0.15), (0.40, 0.15), (0.50, 0.15), (0.15, 0.30), (0.5, 0.5)])
def test_pdf_cells_match_scipy_fisher_exact_bruteforce(n1, n2, p1, p2):
    """8v6 ve 26v26 hücreleri: scipy.stats.fisher_exact tabanlı yavaş tam hesapla aynı (tek ve iki yönlü)."""
    for alt in ("greater", "two-sided"):
        assert design.fisher_power(n1, p1, n2, p2, 0.05, alt) == pytest.approx(scipy_bruteforce_power(n1, p1, n2, p2, 0.05, alt), abs=TOL)


def test_documented_exact_values_for_the_pdf_cells():
    """Plan PDF'indeki eski 3000-simülasyon değerleri tam hesaptan sapar (belgelenmiş): tam değerler sabit."""
    assert design.fisher_power(8, 0.40, 6, 0.15) == pytest.approx(0.0689, abs=5e-4)
    assert design.fisher_power(26, 0.40, 26, 0.15) == pytest.approx(0.5541, abs=5e-4)
    assert design.fisher_power(8, 0.30, 6, 0.15) == pytest.approx(0.0224, abs=5e-4)


def test_grid_against_old_reference_table_one_and_two_sided():
    sizes = [1, 2, 3, 5, 8, 13, 26, 41, 60]
    n_checked = 0
    for n1, n2 in itertools.product(sizes, sizes):
        for alt in ("greater", "two-sided"):
            for alpha in (0.01, 0.05, 0.2):
                for p1, p2 in ((0.3, 0.15), (0.6, 0.1), (0.05, 0.9), (0.0, 0.5), (1.0, 0.3)):
                    assert design.fisher_power(n1, p1, n2, p2, alpha, alt) == pytest.approx(reference_power(n1, p1, n2, p2, alpha, alt), abs=TOL), (n1, n2, alt, alpha, p1, p2)
                    n_checked += 1
    assert n_checked > 2000


def test_random_larger_designs_against_old_reference_table():
    rng = np.random.default_rng(7)
    for _ in range(25):
        n1, n2 = int(rng.integers(30, 160)), int(rng.integers(30, 160))
        p1, p2 = float(rng.uniform(0, 1)), float(rng.uniform(0, 1))
        alpha = float(rng.choice([0.01, 0.05, 0.1]))
        assert design.fisher_power(n1, p1, n2, p2, alpha, "greater") == pytest.approx(reference_power(n1, p1, n2, p2, alpha, "greater"), abs=TOL)


def test_critical_values_equal_first_rejected_x1_of_reference_table():
    for n1, n2, alpha in [(8, 6, 0.05), (26, 26, 0.05), (5, 40, 0.1), (60, 9, 0.01), (1, 1, 0.05), (33, 33, 0.2)]:
        rej = reference_reject_table(n1, n2, alpha, "greater")
        expect = np.array([int(np.argmax(rej[:, x2])) if rej[:, x2].any() else n1 + 1 for x2 in range(n2 + 1)])
        assert np.array_equal(design._critical_greater(n1, n2, alpha, 0, n2), expect), (n1, n2, alpha)


def test_one_sided_rejection_region_is_monotone_which_justifies_the_staircase():
    """Hızlı yöntemin dayanağı: (x1, x2) reddedilirse (x1 + 1, x2) ve (x1, x2 - 1) de reddedilir."""
    for n1, n2, alpha in [(8, 6, 0.05), (26, 26, 0.05), (12, 30, 0.1), (40, 7, 0.01), (25, 25, 0.3)]:
        rej = reference_reject_table(n1, n2, alpha, "greater")
        assert not (rej[:-1, :] & ~rej[1:, :]).any()
        assert not (rej[:, 1:] & ~rej[:, :-1]).any()


def test_type1_error_and_symmetry_still_hold():
    for n1, n2 in [(8, 6), (26, 26), (200, 150)]:
        for p in (0.05, 0.3, 0.5):
            assert design.type1_error(n1, n2, p, 0.05) <= 0.05 + 1e-9
    assert design.fisher_power(20, 0.5, 30, 0.2, 0.05, "two-sided") == pytest.approx(design.fisher_power(30, 0.2, 20, 0.5, 0.05, "two-sided"), abs=TOL)


# ---------------------------------------------------------------- hesap yükü
def _fresh():
    design._critical_greater.cache_clear()
    design._critical_two_sided.cache_clear()


def test_default_calculate_is_under_one_second():
    design.calculate({})                       # modül/ısınma (ilk içe aktarma maliyeti ölçüme girmesin)
    best = 1e9
    for _ in range(3):
        _fresh()
        t = time.perf_counter(); r = design.calculate({}); best = min(best, time.perf_counter() - t)
    assert r["power"]["power"] == pytest.approx(0.0224, abs=5e-4)
    assert best < 1.0, f"calculate() varsayılan girdide {best:.2f} s"


def test_large_arms_are_fast_and_use_little_memory():
    _fresh()
    tracemalloc.start()
    p = design.fisher_power(2000, 0.30, 2000, 0.15)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert p == pytest.approx(1.0, abs=1e-6)
    assert peak < 8 * 1024 * 1024, f"tepe bellek {peak / 1e6:.1f} MB (n1 x n2 tablosu / dış çarpım olmamalı)"
    _fresh()
    t = time.perf_counter(); design.fisher_power(2000, 0.30, 2000, 0.15); dt = time.perf_counter() - t
    assert dt < 5.0, f"fisher_power(2000, 2000) {dt:.2f} s"


def test_worst_case_required_n_at_the_limits_finishes():
    _fresh()
    t = time.perf_counter()
    r = design.required_n(0.21, 0.20, 0.8, 0.05, "greater", 1.0, 400)
    assert time.perf_counter() - t < 20
    assert r["reached"] is False and "400" in r["reason"]


@pytest.mark.parametrize("body,fragment", [
    ({"n1": 2001}, "2000"), ({"n2": 2001}, "2000"), ({"n1": 10 ** 6}, "2000"), ({"n_max": 401}, "400"), ({"n_max": 2000}, "400"),
])
def test_input_upper_limits_give_clear_turkish_message(body, fragment):
    with pytest.raises(design.DesignError) as e:
        design.calculate(body)
    assert fragment in str(e.value) and "olabilir" in str(e.value)


def test_limits_are_inclusive_and_ratio_limit():
    assert design.calculate({"n1": 2000, "n2": 2000, "p1": 0.3, "p2": 0.15, "n_max": 20})["power"]["power"] > 0.99
    assert design.calculate({"n_max": 400})["inputs"]["n_max"] == 400
    with pytest.raises(design.DesignError):
        design.required_n(0.5, 0.15, 0.8, ratio=10.0, n_max=400)      # kol 2 = 4000 > 2000
    with pytest.raises(design.DesignError):
        design.fisher_power(2001, 0.3, 5, 0.1)
    with pytest.raises(design.DesignError):
        design.min_detectable_p1(8, 2001, 0.15)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf"), 1e999, True, False, "5", "0.3", None, [1], {}])
def test_non_numeric_values_are_rejected_in_python_calls(bad):
    for fn in (lambda v: design.fisher_power(v, 0.3, 6, 0.15), lambda v: design.fisher_power(8, v, 6, 0.15),
               lambda v: design.fisher_power(8, 0.3, 6, 0.15, v), lambda v: design.at_least_one(v, 0.2), lambda v: design.at_least_one(8, v)):
        with pytest.raises(design.DesignError):
            fn(bad)


# ---------------------------------------------------------------- min_detectable_p1 (ikili arama) ve iki yönlü sınırı
def _scan_min_detectable(n1, n2, p2, tp, alpha, alt):
    for k in range(int(round(p2 * 1000)) + 1, 1001):
        if design.fisher_power(n1, k / 1000, n2, p2, alpha, alt) >= tp - 1e-12:
            return k / 1000
    return None


@pytest.mark.parametrize("n1,n2,p2,tp,alpha", [(8, 6, 0.15, 0.8, 0.05), (26, 26, 0.15, 0.8, 0.05), (10, 40, 0.3, 0.9, 0.1), (3, 3, 0.15, 0.8, 0.05),
                                              (60, 25, 0.5, 0.7, 0.01), (15, 15, 0.97, 0.8, 0.05), (12, 12, 0.0, 0.8, 0.05)])
def test_min_detectable_p1_bisection_equals_full_scan_one_sided(n1, n2, p2, tp, alpha):
    assert design.min_detectable_p1(n1, n2, p2, tp, alpha, "greater") == _scan_min_detectable(n1, n2, p2, tp, alpha, "greater")


def test_one_sided_power_is_nondecreasing_in_p1_which_justifies_bisection():
    for n1, n2 in [(8, 6), (26, 26), (40, 12)]:
        vals = [design.fisher_power(n1, k / 100, n2, 0.15) for k in range(0, 101)]
        assert all(b >= a - 1e-12 for a, b in zip(vals, vals[1:]))


def test_min_detectable_p1_two_sided_matches_scan_on_typical_designs():
    for n1, n2, p2 in [(10, 12, 0.3), (20, 20, 0.15), (8, 6, 0.15)]:
        assert design.min_detectable_p1(n1, n2, p2, 0.8, 0.1, "two-sided") == _scan_min_detectable(n1, n2, p2, 0.8, 0.1, "two-sided")


def test_two_sided_scan_limit_and_default_clamp():
    with pytest.raises(design.DesignError) as e:
        design.calculate({"alternative": "two-sided", "n_max": 300})
    assert "200" in str(e.value) and "iki yönlü" in str(e.value).lower()
    r = design.calculate({"alternative": "two-sided", "p1": 0.6, "p2": 0.2})          # n_max verilmedi: iki yönlüde varsayılan 200'e iner
    assert r["inputs"]["n_max"] == 200 and "n_max" in r["defaults_used"]
    assert design.calculate({"alternative": "greater", "n_max": 400})["inputs"]["n_max"] == 400
