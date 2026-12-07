"""Tasarım hesaplayıcısı: ıslak lab ölçüm planının GÜCÜNÜ ve SINIRINI sayıyla gösterir (tam hesap, simülasyon yok).

  (a) at_least_one(n, p)            n seçimde en az bir iyi varyant olasılığı:  1 - (1 - p)^n
  (b) fisher_power(n1, p1, n2, p2)  iki kolun iyi-varyant oranını karşılaştıran kesin Fisher sınamasının gücü
                                    (her olası (x1, x2) sonucu için kesin Fisher kararı; sonuçlar iki binom dağılımın
                                    çarpımıyla tartılır; rastgelelik yoktur)
  (c) required_n(p1, p2, ...)       hedef güce ulaşmak için kol başına gereken ölçüm sayısı

ÖNEMLİ: p1, p2 (bir kolun seçtiği varyantın "WT'den iyi" çıkma olasılığı) VERİDEN ÖĞRENİLMİŞ DEĞİL, KULLANICI VARSAYIMIDIR.
Varsayılanlar (p1 = 0,30; p2 = 0,15; α = 0,05 tek yönlü; hedef güç 0,80; 8 vs 6) Plan/MCR-C_Ogrenen_Katman_Analizi'ndeki
güç tablosundan alınmıştır; bir ölçüm sonucu değildir (o tablo 3000 simülasyonla üretilmişti; tam değerler küçük farklarla ayrışır).
"Kesin Fisher"in tam gücü, sınamanın muhafazakâr (ayrık) yapısı nedeniyle n'ye göre testere dişi gibi dalgalanır;
bu yüzden required_n hem ilk geçişi hem de sonrasında hep üstte kalan kararlı değeri bildirir.

Hesap yükü: kol başına n <= 2000 ve n_max <= 400 (aşılırsa DesignError -> API 400). Tek yönlü güç O(n1 + n2) bellekle, kritik değerler
hypergeom.sf ile bulunur (aşağıya bakın); eski tam tablo (O(n1 * n2) bellek, 8000 vs 8000 için ≈ 20 s) kaldırıldı, sonuçlar birebir aynıdır
(tests/design_golden.json ve scipy.stats.fisher_exact kaba kuvvet testleri).
"""
import math
from functools import lru_cache

import numpy as np
from scipy.special import gammaln
from scipy.stats import binom, hypergeom, norm

try:                                    # scipy'nin hipergeometrik sf ufunc'ı (rv_discrete sarmalayıcısının ek yükü olmadan); yoksa genel yol
    from scipy.special import _ufuncs as _scu
    _hyper_sf_raw = _scu._hypergeom_sf
except (ImportError, AttributeError):  # pragma: no cover
    _hyper_sf_raw = None

from . import validate
from .validate import InputError

# Girdi üst sınırları (hesap yükü): kol başına n <= MAX_ARM_N, required_n tarama sınırı n_max <= MAX_N_MAX.
MAX_ARM_N = 2000
MAX_N_MAX = 400
MAX_N_MAX_TWO_SIDED = 200      # iki yönlü kesin sınamanın ret bölgesi K'ya göre döngüyle bulunur (tek yönlüden yavaş); tarama sınırı daha dardır
DEFAULTS = dict(p1=0.30, p2=0.15, n1=8, n2=6, alpha=0.05, alternative="greater", target_power=0.80, n_max=300,
                n_select=8, p_good=(0.1, 0.2, 0.3), target_prob=0.80)
ALTERNATIVES = ("greater", "two-sided")
NOT_COMPARABLE = "!!!!!!!! kollar kıyaslanamaz"
_EPS = 1e-9


class DesignError(InputError):
    """Kullanıcıya gösterilecek anlaşılır giriş hatası (API: 400 GECERSIZ_PARAMETRE)."""


# ----------------------------------------------------------------- doğrulama (ortak doğrulayıcı üzerinden; sessiz dönüştürme yok)
def _wrap(fn, *a, **k):
    try:
        return fn(*a, **k)
    except DesignError:
        raise
    except InputError as e:
        raise DesignError(str(e), e.code)


def _prob(x, name):
    return _wrap(validate.as_float, x, name, 0.0, 1.0)


def _count(x, name, minimum=1, maximum=100000):
    n = _wrap(validate.as_int, x, name)
    if not (minimum <= n <= maximum):
        raise DesignError(f"'{name}' {minimum} ile {maximum} arasında olmalı (verilen: {n}).")
    return n


def _arm_n(x, name):
    """Kol büyüklüğü: 1..MAX_ARM_N (hesap yükü sınırı; aşılırsa anlaşılır ileti)."""
    n = _wrap(validate.as_int, x, name)
    if n < 1:
        raise DesignError(f"'{name}' en az 1 olmalı (verilen: {n}).")
    if n > MAX_ARM_N:
        raise DesignError(f"'{name}' en çok {MAX_ARM_N} olabilir (verilen: {n}); bu sınır hesap yükünü makul tutar. "
                          f"Bir ıslak lab kolu için {MAX_ARM_N} ölçümden fazlası gerçekçi değildir.")
    return n


def _n_max(x, alternative="greater"):
    n = _wrap(validate.as_int, x, "n_max")
    if n < 2:
        raise DesignError(f"'n_max' en az 2 olmalı (verilen: {n}).")
    if n > MAX_N_MAX:
        raise DesignError(f"'n_max' en çok {MAX_N_MAX} olabilir (verilen: {n}); gereken-n taraması bu sınırla sınırlıdır. "
                          f"Hedef güce kol başına {MAX_N_MAX} ölçümde ulaşılamıyorsa fark pratikte ayırt edilemez demektir.")
    if alternative == "two-sided" and n > MAX_N_MAX_TWO_SIDED:
        raise DesignError(f"İki yönlü sınamada 'n_max' en çok {MAX_N_MAX_TWO_SIDED} olabilir (verilen: {n}); iki yönlü kesin sınamanın taraması daha yavaştır. "
                          f"Daha büyük tarama için tek yönlü ('greater') sınamayı kullanın (en çok {MAX_N_MAX}).")
    return n


def _alpha(x):
    a = _prob(x, "alpha")
    if not (0.0 < a < 1.0):
        raise DesignError("'alpha' 0 ile 1 arasında (uçlar hariç) olmalı.")
    return a


def _alt(x):
    if not isinstance(x, str) or x not in ALTERNATIVES:
        raise DesignError(f"'alternative' {ALTERNATIVES} değerlerinden biri olmalı (verilen: {x!r}).")
    return x


# ----------------------------------------------------------------- (a) en az bir iyi varyant
def at_least_one(n, p):
    """n bağımsız seçimde, her biri olasılık p ile iyi ise, en az birinin iyi olma olasılığı."""
    n = _count(n, "n", 0); p = _prob(p, "p")
    return float(1.0 - (1.0 - p) ** n)


def n_for_at_least_one(p, target_prob=0.80, n_max=100000):
    """En az bir iyi varyant olasılığı >= target_prob olan en küçük n; n_max içinde yoksa None."""
    p = _prob(p, "p"); target_prob = _prob(target_prob, "target_prob")
    if p <= 0.0:
        return None
    if p >= 1.0 or target_prob <= 0.0:
        return 1
    n = int(math.ceil(math.log(1.0 - target_prob) / math.log(1.0 - p) - 1e-12))
    n = max(n, 1)
    return n if n <= n_max else None


# ----------------------------------------------------------------- (b) kesin Fisher gücü
# Kesin Fisher: satır-sütun toplamları sabitken (N = n1 + n2 havuz, K = x1 + x2 havuzdaki iyi sayısı) sıfır altında x1 ~ Hipergeometrik(N, K, n1).
# Tek yönlü ("greater") p-değeri  P(X >= x1 | K) = hypergeom.sf(x1 - 1; N, K, n1).
# Tekdüzelik: x2 sabitken x1 arttıkça bu p-değeri AZALIR (artmaz). Eşleme argümanı: (x1 + 1, x2) tablosunda havuzdaki iyi sayısı K + 1'dir;
# fazladan iyi öğe en çok bir ekler (X_{K+1} <= X_K + 1), dolayısıyla P_{K+1}(X >= x1 + 1) <= P_K(X >= x1).
# Bu yüzden her x2 için ret bölgesi tek bir eşikle tanımlanır (x1 >= c[x2] ise ret) ve güç
#     sum_{x2} w2[x2] * P(Bin(n1, p1) >= c[x2])
# olur: O(n1 + n2) bellek, n1 x n2 tablo ve dış çarpım yok. c[x2], x1 üzerinde ikili aramayla ve hypergeom.sf ile bulunur
# ((n1, n2, alpha) için önbelleğe alınır; p1/p2 değişince yeniden hesaplanmaz).
def _hyper_pmf(a, N, K, n1):
    """Hipergeometrik olasılık kütlesi P(X = a): N havuz, K iyi, n1 çekiliş (log-gamma ile, vektörleştirilmiş)."""
    lc = lambda n, k: gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return np.exp(lc(K, a) + lc(N - K, n1 - a) - lc(N, n1))


def _hyper_sf(k, N, K, n1):
    """P(X > k), X ~ Hipergeometrik(N havuz, K iyi, n1 çekiliş) (scipy.stats.hypergeom.sf ile aynı değer)."""
    if _hyper_sf_raw is not None:
        return _hyper_sf_raw(k, K, n1, N)
    return hypergeom.sf(k, N, K, n1)    # pragma: no cover


def _binom_pmf(k, n, p):
    """Binom(n, p) olasılık kütlesi (scipy.stats.binom.pmf ile aynı değer; rv_discrete sarmalayıcısının ek yükü olmadan)."""
    k = np.asarray(k)
    try:
        return binom._pmf(k, n, p)
    except Exception:  # noqa: BLE001  # pragma: no cover - özel API yoksa genel yol
        return binom.pmf(k, n, p)


def _binom_support(n, p):
    """Kütlesi >= 1e-18 olan sonuçların [lo, hi] aralığı (dışarıda kalan toplam kütle <= (n + 1) * 1e-18 <= 2e-15; güç buna kadar kesindir)."""
    sd = math.sqrt(n * p * (1 - p)); t = 12 * sd + 40
    lo0, hi0 = max(0, int(math.floor(n * p - t))), min(n, int(math.ceil(n * p + t)))
    w = _binom_pmf(np.arange(lo0, hi0 + 1), n, p)
    idx = np.nonzero(w >= 1e-18)[0]
    if len(idx) == 0:
        return lo0, hi0
    return lo0 + int(idx[0]), lo0 + int(idx[-1])


def _rejected_at(n1, n2, q, m, x2):
    """m: aday eşik x1 değerleri (0..n1+1), x2: aynı uzunlukta. True = (x1=m, x2) tablosunda tek yönlü kesin Fisher p <= q. m = n1 + 1: "ret yok" göstergesi (True)."""
    out = np.ones(m.shape, bool)
    inr = m <= n1
    if inr.any():
        mm = m[inr]
        out[inr] = _hyper_sf(mm - 1, n1 + n2, mm + x2[inr], n1) <= q
    return out


def _bisect_critical(n1, n2, q, x2):
    """Yedek yol: x1 üzerinde ikili arama (ret koşulu x1'de tekdüze). Dönüş: her x2 için en küçük ret x1 (hiçbiri yoksa n1 + 1)."""
    lo = np.zeros(len(x2), dtype=np.int64)
    hi = np.full(len(x2), n1 + 1, dtype=np.int64)
    while True:
        act = lo < hi
        if not act.any():
            return lo
        mid = (lo + hi) // 2
        rej = _rejected_at(n1, n2, q, np.where(act, mid, 0), x2) & act
        hi = np.where(rej, mid, hi)
        lo = np.where(act & ~rej, mid + 1, lo)


@lru_cache(maxsize=2048)
def _critical_greater(n1, n2, alpha, xlo, xhi):
    """x2 = xlo..xhi için c[x2] = tek yönlü kesin Fisher p <= alpha olan en küçük x1 (0..n1); hiçbiri yoksa n1 + 1.
    Yöntem: normal yaklaşımla tahmin g, sonra hypergeom.sf ile DOĞRULAMA (g-1 ret değil, g ret ise c = g; g+1 ise c = g+1);
    doğrulanamayan x2'ler için ikili arama. Böylece sonuç tahmine değil, hypergeom.sf kararlarına dayanır (kesin)."""
    N = n1 + n2
    q = alpha + _EPS
    x2 = np.arange(xlo, xhi + 1)
    if q >= 1.0:
        c = _bisect_critical(n1, n2, q, x2)
    else:
        z = float(norm.isf(alpha))
        K = x2 * (N / n2)
        a = n1 * x2 / n2
        for _ in range(2):
            Kc = np.clip(K, 0, N)
            sd = np.sqrt(np.maximum(n1 * (Kc / N) * (1 - Kc / N) * (N - n1) / max(N - 1, 1), 0.0))
            a = (n1 * x2 + N * (z * sd + 0.5)) / n2
            K = a + x2
        g = np.clip(np.ceil(a).astype(np.int64), 1, n1 + 1)
        e0 = _rejected_at(n1, n2, q, g - 1, x2)
        e1 = _rejected_at(n1, n2, q, g, x2)
        e2 = _rejected_at(n1, n2, q, np.minimum(g + 1, n1 + 1), x2)
        c = np.full(len(x2), -1, dtype=np.int64)
        ok1 = ~e0 & e1
        c[ok1] = g[ok1]
        ok2 = (c < 0) & ~e1 & e2
        c[ok2] = g[ok2] + 1
        bad = c < 0
        if bad.any():
            c[bad] = _bisect_critical(n1, n2, q, x2[bad])
    c.setflags(write=False)
    return c


@lru_cache(maxsize=256)
def _critical_two_sided(n1, n2, alpha):
    """İki yönlü (scipy.stats.fisher_exact tanımı): her K için ret bölgesi iki kuyruktur (pmf tek tepeli): x1 <= L[K] veya x1 >= U[K].
    Dönüş: (L, U); boş kuyruk için L = lo - 1, U = hi + 1. O(N) bellek (N = n1 + n2)."""
    N = n1 + n2
    Ls = np.empty(N + 1, dtype=np.int64); Us = np.empty(N + 1, dtype=np.int64)
    for K in range(N + 1):
        lo, hi = max(0, K - n2), min(K, n1)
        a = np.arange(lo, hi + 1)
        pm = _hyper_pmf(a, N, K, n1)
        order = np.argsort(pm); cum = np.cumsum(pm[order])
        idx = np.searchsorted(pm[order], pm * (1 + 1e-7), side="right")
        p = cum[idx - 1]                              # olasılığı gözleminkinden büyük olmayan sonuçların toplamı
        rej = p <= alpha + _EPS
        k = 0                                          # ret kümesi = önek + sonek olmalı; doğrula (sessiz yanlış üretme)
        while k < len(rej) and rej[k]:
            k += 1
        j = len(rej)
        while j > k and rej[j - 1]:
            j -= 1
        if rej[k:j].any():
            raise RuntimeError("İki yönlü ret bölgesi iki kuyruk biçiminde değil (beklenmeyen sayısal durum).")
        Ls[K] = lo + k - 1
        Us[K] = lo + j
    Ls.setflags(write=False); Us.setflags(write=False)
    return Ls, Us


def _binom_tail_from(n, p):
    """T[j] = P(Bin(n, p) >= j), j = 0..n+1 (T[n+1] = 0)."""
    w = _binom_pmf(np.arange(n + 1), n, p)
    t = np.zeros(n + 2)
    t[:n + 1] = np.cumsum(w[::-1])[::-1]
    return t


def _power_greater(n1, p1, n2, p2, alpha):
    """sum_{x2} w2[x2] * P(Bin(n1,p1) >= c[x2]); c yalnız w2 kütlesinin taşındığı x2 aralığı için hesaplanır (dışarıdaki kütle <= 2e-15)."""
    xlo, xhi = _binom_support(n2, p2)
    c = _critical_greater(n1, n2, alpha, xlo, xhi)
    w2 = _binom_pmf(np.arange(xlo, xhi + 1), n2, p2)
    return float(min(1.0, max(0.0, (w2 * _binom_tail_from(n1, p1)[c]).sum())))


def _power_two_sided(n1, p1, n2, p2, alpha):
    Ls, Us = _critical_two_sided(n1, n2, alpha)
    N = n1 + n2
    w1 = _binom_pmf(np.arange(n1 + 1), n1, p1)
    w2 = _binom_pmf(np.arange(n2 + 1), n2, p2)
    total = 0.0
    for K in range(N + 1):
        lo, hi = max(0, K - n2), min(K, n1)
        prod = w1[lo:hi + 1] * w2[K - hi:K - lo + 1][::-1]       # prod[i] = w1[lo + i] * w2[K - lo - i]
        L, U = int(Ls[K]), int(Us[K])
        if L >= lo:
            total += prod[:L - lo + 1].sum()
        if U <= hi:
            total += prod[U - lo:].sum()
    return float(min(1.0, max(0.0, total)))


def fisher_power(n1, p1, n2, p2, alpha=0.05, alternative="greater"):
    """Kesin Fisher sınamasının tam gücü: kol 1'de her seçim olasılık p1, kol 2'de p2 ile iyi.
    alternative='greater': H1 = kol 1'in iyi olma olasılığı kol 2'den büyük. 'two-sided': iki yönlü.
    Dönüş: P(H0 reddedilir) (0-1). Kol başına n <= 2000."""
    n1 = _arm_n(n1, "n1"); n2 = _arm_n(n2, "n2")
    p1 = _prob(p1, "p1"); p2 = _prob(p2, "p2"); alpha = _alpha(alpha); alternative = _alt(alternative)
    if alternative == "greater":
        return _power_greater(n1, p1, n2, p2, alpha)
    return _power_two_sided(n1, p1, n2, p2, alpha)


def type1_error(n1, n2, p, alpha=0.05, alternative="greater"):
    """Her iki kolda gerçek olasılık p (fark yok) iken yanlış reddetme olasılığı (kesin sınama ≤ alpha olmalı)."""
    return fisher_power(n1, p, n2, p, alpha, alternative)


def required_n(p1, p2, target_power=0.80, alpha=0.05, alternative="greater", ratio=1.0, n_max=300):
    """Kol 2 = round(ratio * kol 1) olmak üzere, hedef güce ulaşan EN KÜÇÜK kol-1 büyüklüğü.
    Kesin Fisher gücü n'ye göre testere dişi olduğundan ayrıca 'n_stable' verilir: bu n'den n_max'a kadar
    güç hep >= hedef. Hedefe n_max içinde ulaşılamazsa değerler None ve reached=False. n_max <= 400; kol 2 en çok 2000."""
    p1 = _prob(p1, "p1"); p2 = _prob(p2, "p2"); target_power = _prob(target_power, "target_power")
    alpha = _alpha(alpha); alternative = _alt(alternative); n_max = _n_max(n_max, alternative)
    ratio = _wrap(validate.as_float, ratio, "ratio")
    if not (0.1 <= ratio <= 10):
        raise DesignError("'ratio' 0,1 ile 10 arasında olmalı.")
    if max(2, int(round(ratio * n_max))) > MAX_ARM_N:
        raise DesignError(f"'ratio' x 'n_max' = {ratio * n_max:g} kol 2 için {MAX_ARM_N} sınırını aşıyor; 'ratio' veya 'n_max' küçültülmeli.")
    if alternative == "greater" and p1 <= p2:
        return dict(reached=False, n1=None, n2=None, n1_stable=None, n2_stable=None, power_at_n=None, n_max=n_max, ratio=ratio,
                    reason="Tek yönlü sınamada kol 1'in olasılığı (p1) kol 2'den (p2) büyük olmalı; aksi halde güç hesaplanamaz.")
    if alternative == "two-sided" and p1 == p2:
        return dict(reached=False, n1=None, n2=None, n1_stable=None, n2_stable=None, power_at_n=None, n_max=n_max, ratio=ratio,
                    reason="p1 = p2: fark yok, güç yalnızca alfa kadardır; gereken n tanımsız.")
    powers = []
    first = None
    for n1 in range(2, n_max + 1):
        n2 = max(2, int(round(ratio * n1)))
        pw = fisher_power(n1, p1, n2, p2, alpha, alternative)
        powers.append((n1, n2, pw))
        if first is None and pw >= target_power - 1e-12:
            first = len(powers) - 1
    if first is None:
        return dict(reached=False, n1=None, n2=None, n1_stable=None, n2_stable=None, power_at_n=None, n_max=n_max, ratio=ratio,
                    reason=f"Hedef güce ({target_power:g}) kol başına n={n_max} içinde ulaşılamadı (n_max'ta güç {powers[-1][2]:.3f}).")
    stable = None
    for i in range(len(powers) - 1, -1, -1):
        if powers[i][2] < target_power - 1e-12:
            stable = i + 1
            break
    if stable is None:
        stable = 0
    stable_reached = stable < len(powers)
    return dict(reached=True, n1=powers[first][0], n2=powers[first][1], power_at_n=powers[first][2],
                n1_stable=powers[stable][0] if stable_reached else None, n2_stable=powers[stable][1] if stable_reached else None,
                power_at_n_stable=powers[stable][2] if stable_reached else None,
                n_max=n_max, ratio=ratio, nonmonotone=bool(stable > first),
                reason=None)


def min_detectable_p1(n1, n2, p2, target_power=0.80, alpha=0.05, alternative="greater"):
    """Kol 2'nin olasılığı p2 iken, kol 1'de hedef gücü veren EN KÜÇÜK p1 (0,001 adımlı ızgara); yoksa None.
    Tek yönlü: güç p1'de azalmaz (ret bölgesi x1'de yukarı kapalı), bu yüzden ızgarada ikili arama tam tarama ile aynı sonucu verir.
    İki yönlü: güç p1'de tekdüze olmayabilir; 0,01'lik kaba tarama + ilk isabetten önceki 0,01'lik aralıkta 0,001'lik inceltme yapılır."""
    n1 = _arm_n(n1, "n1"); n2 = _arm_n(n2, "n2"); p2 = _prob(p2, "p2"); target_power = _prob(target_power, "target_power")
    alpha = _alpha(alpha); alternative = _alt(alternative)
    ok = lambda k: fisher_power(n1, p2 if k <= 0 else k / 1000, n2, p2, alpha, alternative) >= target_power - 1e-12
    k0 = int(round(p2 * 1000)) + 1
    if k0 > 1000:
        return None
    if alternative == "greater":
        if not ok(1000):
            return None
        lo, hi = k0, 1000                       # en küçük k in [k0, 1000]: ok(k)
        while lo < hi:
            mid = (lo + hi) // 2
            if ok(mid):
                hi = mid
            else:
                lo = mid + 1
        return lo / 1000
    coarse = list(range(k0, 1001, 10))
    if coarse[-1] != 1000:
        coarse.append(1000)
    for c in coarse:
        if ok(c):
            for k in range(max(k0, c - 9), c + 1):
                if ok(k):
                    return k / 1000
    return None


# ----------------------------------------------------------------- birleşik hesap (API/CLI/rapor)
def _get(d, key, defaults_used):
    if d.get(key) is None:
        defaults_used.append(key)
        return DEFAULTS[key]
    return d[key]


def calculate(inputs=None):
    """Kullanıcı varsayımlarından (eksikler varsayılanla doldurulur) tüm hesapları üretir.
    Girdi alanları: n1, n2, p1, p2, alpha, alternative, target_power, n_max, n_select, p_good (liste), target_prob.
    Sınırlar: n1, n2 <= 2000; n_max <= 400. Dönüş: JSON'a uygun sözlük. 'defaults_used' hangi varsayılanların kullanıldığını söyler."""
    if inputs is not None and not isinstance(inputs, dict):
        raise DesignError("Girdi bir JSON nesnesi olmalı.")
    inp = dict(inputs or {})
    unknown = sorted(set(inp) - set(DEFAULTS))
    if unknown:
        raise DesignError(f"Bilinmeyen girdi alan(lar)ı: {', '.join(unknown)}. Geçerli: {', '.join(sorted(DEFAULTS))}.")
    used = []
    n1 = _arm_n(_get(inp, "n1", used), "n1"); n2 = _arm_n(_get(inp, "n2", used), "n2")
    p1 = _prob(_get(inp, "p1", used), "p1"); p2 = _prob(_get(inp, "p2", used), "p2")
    alpha = _alpha(_get(inp, "alpha", used)); alt = _alt(_get(inp, "alternative", used))
    tp = _prob(_get(inp, "target_power", used), "target_power")
    n_max_raw = _get(inp, "n_max", used)
    if "n_max" in used and alt == "two-sided":
        n_max_raw = min(n_max_raw, MAX_N_MAX_TWO_SIDED)      # varsayılan tarama iki yönlüde en çok 200
    n_max = _n_max(n_max_raw, alt)
    n_sel = _count(_get(inp, "n_select", used), "n_select", 1, 100000); tprob = _prob(_get(inp, "target_prob", used), "target_prob")
    pg = _get(inp, "p_good", used)
    if not isinstance(pg, (list, tuple)) or not pg or len(pg) > 20:
        raise DesignError("'p_good' 1-20 olasılıktan oluşan bir liste olmalı.")
    pg = [_prob(x, "p_good") for x in pg]

    power = fisher_power(n1, p1, n2, p2, alpha, alt)
    t1 = type1_error(n1, n2, (p1 + p2) / 2, alpha, alt)
    req = required_n(p1, p2, tp, alpha, alt, ratio=1.0, n_max=n_max)
    mdp = min_detectable_p1(n1, n2, p2, tp, alpha, alt)

    warnings = [dict(code="ASSUMPTION", level="info", message="p1, p2 ve p_good veriden öğrenilmemiş KULLANICI VARSAYIMLARIDIR; "
                     "değiştikçe sonuç değişir. Varsayılanlar bir ölçüm sonucu değildir.")]
    if used:
        warnings.append(dict(code="DEFAULTS_USED", level="info", message="Varsayılan kullanılan alanlar: " + ", ".join(used) + "."))
    if alt == "greater" and p1 <= p2:
        warnings.append(dict(code="P1_NOT_GREATER", level="warn", message="Tek yönlü sınamada p1 > p2 olmalı; verilen varsayımla 'güç' yalnızca yanlış-pozitif oranıdır."))
    if power < tp - 1e-12:
        warnings.append(dict(code="NOT_COMPARABLE", level="critical",
                             message=f"{NOT_COMPARABLE}: {n1} vs {n2} ölçümle, p1={p1:g} / p2={p2:g} varsayımıyla kesin Fisher gücü {power:.3f} "
                                     f"< hedef {tp:g}. Kollar arasında bu ölçümle istatistiksel karşılaştırma yapılamaz; yalnız betimsel yorum yapılabilir."))
    if req["reached"] and (req["n1"] > n1 or req["n2"] > n2):
        warnings.append(dict(code="MORE_MEASUREMENTS_NEEDED", level="warn",
                             message=f"Hedef güç {tp:g} için kol başına en az {req['n1']} ölçüm gerekir (planlanan: {n1} ve {n2})."))
    return dict(
        inputs=dict(n1=n1, n2=n2, p1=p1, p2=p2, alpha=alpha, alternative=alt, target_power=tp, n_max=n_max, n_select=n_sel,
                    p_good=pg, target_prob=tprob),
        defaults_used=used,
        at_least_one=dict(n=n_sel, rows=[dict(p=p, prob=at_least_one(n_sel, p), expected_good=n_sel * p) for p in pg],
                          n_for_target=[dict(p=p, target_prob=tprob, n=n_for_at_least_one(p, tprob)) for p in pg],
                          formula="1 - (1 - p)^n"),
        power=dict(n1=n1, n2=n2, p1=p1, p2=p2, alpha=alpha, alternative=alt, power=power, method="kesin Fisher; tüm (x1, x2) sonuçları üzerinden tam toplam (simülasyon yok)",
                   type1_error_at_mean_p=t1, comparable=bool(power >= tp - 1e-12)),
        required_n=req,
        min_detectable_p1=dict(n1=n1, n2=n2, p2=p2, target_power=tp, p1=mdp,
                               note=None if mdp is not None else "Bu n ile hiçbir p1 (<= 1) hedef gücü vermiyor."),
        warnings=warnings,
        note=("Kol karşılaştırmaları betimseldir; güç düşükse 'fark yok' sonucu 'kollar eşit' demek değildir. "
              "Kesin Fisher gücü n'ye göre dalgalanır; 'n_stable' sonrası her n hedefi karşılar."),
    )


def reference_table(arms_n, pairs=((0.30, 0.15), (0.40, 0.15), (0.50, 0.15)), alpha=0.05, alternative="greater", extra_equal=(26,)):
    """Rapor için: verilen kol büyüklükleri çiftleri (n1, n2) ve eşit-n örnekleri (extra_equal) için güç tablosu.
    arms_n: [(n1, n2), ...]. Dönüş: [dict(n1, n2, p1, p2, power)]. Tümü tam hesap."""
    rows = []
    designs = [tuple(a) for a in arms_n] + [(n, n) for n in extra_equal]
    for n1, n2 in designs:
        for p1, p2 in pairs:
            rows.append(dict(n1=n1, n2=n2, p1=p1, p2=p2, power=fisher_power(n1, p1, n2, p2, alpha, alternative)))
    return rows
