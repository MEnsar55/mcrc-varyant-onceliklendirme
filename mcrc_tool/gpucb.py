"""GP-UCB ikinci tur stratejisi (DENEYSEL): ESM-2 650M PCA(16) gömmeleri üzerinde Gauss süreci + üst güven sınırı.

Hesap, önceden kayıtlı protokollerle (D:\\ISEF2\\mcrc_scale\\protocol_amendments_v7_2.md bölüm 3 ve v7_3.md bölüm 1) ve
kodla (v7/s4_loop.py: gp_ucb / score / Panel; v7/s6_loop_realistic.py: std_labels / run_panel) AYNIDIR; hiperparametre ayarı YOKTUR:
  ortalama = 0,3 * z0 (z0 = adayların hazır skorunun aday kümesi içi z-puanı), çekirdek RBF, uzunluk ölçeği = E içi ikili uzaklıkların
  medyanı, sinyal varyansı 1,0, gürültü varyansı 0,5, skor = sonsal ortalama + 1,0 * sonsal sd.
  Etiket = HAM ölçüm; yalnızca ölçülmüş küme M üzerinden standardize edilir (nüfus sd, ddof = 0) ve ±2'ye kırpılır
  (sd = 0 ise hepsi 0). Gömmeler etiketsiz PCA(16) (tools/make_embeddings.py).

ETİKET SIZINTISI YOKTUR (yapısal): bu modüldeki hiçbir işlev tüm adayların etiketini almaz; yalnız ölçülmüş indekslerin etiketleri
(measured_idx, measured_y) verilir. Ölçülmemiş bir varyantın değeri bu modüle hiçbir yoldan ulaşamaz
(tests/test_gpucb.py ve tools/validate_gpucb_vs_v7.py çöp değer testleri).

KANIT DURUMU (belgede ve arayüzde AYNEN): EVIDENCE_TEXT. Varsayılan strateji 'static' kalır; gpucb yalnız experimental=true ile çalışır.
"""
import hashlib
import os
import threading
import zlib

import numpy as np
from scipy.spatial.distance import pdist

from . import _paths, definitions, validate

MEAN_W, SIGNAL, NOISE, BETA = 0.3, 1.0, 0.5, 1.0     # protokol v7.2 bölüm 3 (SABİT; ayar yok)
LABEL_CLIP = definitions.LABEL_CLIP                    # protokol v7.3 bölüm 1: clip(.., -2, 2); tanım dosyasından
MIN_LABELS = 2                                        # GP için en az 2 ölçülmüş varyant (v7: tur 2'de M = 2)
ELL_EXACT_MAX = 15000                                 # bundan çok adayda uzunluk ölçeği ölçülen altkümeden hesaplanır (aşağıya bakın)
ELL_SUBSAMPLE_SEED = 0
MIN_COVERAGE = 0.90                                   # varyant tablosunun en az bu oranı gömme dosyasında olmalı (yanlış enzim koruması)
TIEBREAK_SCALE = 1e-9                                 # v7: jit = rng.random(n) * 1e-9
CHUNK = 2000                                          # Kxm satır parçaları (bellek); satır başına sonuç parçadan bağımsızdır
EXAMPLE_LABEL_COUNTS = (2, 8, 8, 8)                   # protokolün tur yapısı (yalnız doğrulama için)

EVIDENCE_TEXT = ("ProteinGym'de yalnız KARARLILIK deneylerinde hazır skordan fazla isabet buldu (ΔH₂₆ +2,48, GA +1,56…+3,45); "
                 "AKTİVİTE deneylerinde gösterilemedi (−0,21, GA −0,81…+0,36); EnzyArena'da (panel çok küçük) hazır skoru neredeyse hiç "
                 "değiştirmedi"
                 "; en az bir iyi varyantı bulma olasılığı (S) artmadı. Kazanç yalnız 26 ölçümlük toplam bütçede (2+8+8+8) ve 1000'lik havuzda ölçüldü: "
                 "10 ölçümde hazır skordan anlamlı olarak AZ isabet buldu (ΔH₁₀ −0,31, GA −0,54…−0,10), 18 ölçümde fark belirsiz (+0,18, GA −0,14…+0,53). "
                 "Önceden kayıtlı kural (iki ortamda geçerlilik) sağlanmadı.")
WARNING_TEXT = ("Bu strateji (gpucb / GP-UCB, ESM-2 gömmeleri üzerinde) DENEYSELDİR. " + EVIDENCE_TEXT +
                " Varsayılan ve muhafazakâr seçim 'static' (hazır skor sırası) stratejisidir.")
EMBED_HELP = ("Gömme dosyası üretmek için (GPU gerekir, MCR-C alanı için yaklaşık 16 dk): "
              "python tools/make_embeddings.py --uniprot A9WIU3 --region 550 1219 --out <dosya.npz>. "
              "Dosyanın yolu MCRC_EMBED_PATH ortam değişkeniyle veya (komut satırında) --embedding ile verilir.")


class GpucbError(ValueError):
    """Kullanıcıya gösterilecek anlaşılır hata (API: status/code ile döner)."""

    def __init__(self, message, status=400, code="GECERSIZ_PARAMETRE"):
        super().__init__(message)
        self.status = status
        self.code = code


# ---------------------------------------------------------------- çekirdek hesap (v7/s4_loop.py, s6_loop_realistic.py ile aynı)
def zscore(a):
    """v7 zsc: nüfus sd (ddof=0); sd = 0 ise sıfırlar."""
    a = np.asarray(a, float)
    sd = a.std()
    return (a - a.mean()) / sd if sd > 0 else np.zeros_like(a, dtype=float)


def standardize_labels(y):
    """v7.3 std_labels: ham ölçüm -> (y - ort) / sd (nüfus sd, ddof=0; yalnız ölçülmüş küme), ±2'ye kırpılır; sd = 0 ise 0."""
    y = np.asarray(y, float)
    sd = y.std()
    return np.zeros_like(y) if sd == 0 else np.clip((y - y.mean()) / sd, -LABEL_CLIP, LABEL_CLIP)


def length_scale(E):
    """E içi ikili öklid uzaklıklarının medyanı (v7 Panel: float(np.median(pdist(E))); 1 aday ise 1,0).
    n <= ELL_EXACT_MAX: TAM hesap (v7 ile birebir). Daha çok adayda (MCR-C: 12.730 aday ≈ 81 milyon çift, ~0,7 GB) bellek için
    sabit tohumlu ELL_EXACT_MAX satırlık altkümeden hesaplanır; bu durum sonuçta bildirilir (ell_subsampled). Doğrulama (v7) havuzları <= 1000."""
    E = np.asarray(E, float)
    n = len(E)
    sub = False
    if n > ELL_EXACT_MAX:
        ix = np.sort(np.random.default_rng(ELL_SUBSAMPLE_SEED).choice(n, ELL_EXACT_MAX, replace=False))
        E = E[ix]
        sub = True
    d = pdist(E)
    return (float(np.median(d)) if len(d) else 1.0), sub


def posterior(z0, E, measured_idx, labels_std, ell):
    """Sonsal ortalama ve varyans (v7 gp_ucb ile aynı işlem sırası): ortalama 0,3*z0; artık = etiket - 0,3*z0[M]."""
    z0 = np.asarray(z0, float)
    E = np.asarray(E, float)
    meas = np.asarray(measured_idx, dtype=int)
    m0 = MEAN_W * z0
    res = np.asarray(labels_std, float) - m0[meas]
    Em = E[meas]
    ell2 = ell ** 2

    def k(A, B):
        d2 = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
        return SIGNAL * np.exp(-d2 / (2 * ell2))

    Kmm = k(Em, Em) + NOISE * np.eye(len(meas))
    Kxm = np.concatenate([k(E[i:i + CHUNK], Em) for i in range(0, len(E), CHUNK)]) if len(E) else np.zeros((0, len(meas)))
    Ainv = np.linalg.solve(Kmm, np.column_stack([res, Kxm.T]))
    mu = m0 + Kxm @ Ainv[:, 0]
    var = SIGNAL - (Kxm * Ainv[:, 1:].T).sum(1)
    return mu, var


def _check_inputs(z0, E, measured_idx, measured_y):
    try:
        z0 = np.asarray(z0, float)
        E = np.asarray(E, float)
    except (TypeError, ValueError):
        raise GpucbError("'z0' ve 'E' sayısal olmalı.")
    if z0.ndim != 1 or E.ndim != 2 or len(E) != len(z0) or E.shape[1] < 1:
        raise GpucbError("'z0' (n,) ve 'E' (n, d) biçiminde, aynı n ile olmalı.")
    if not (np.isfinite(z0).all() and np.isfinite(E).all()):
        raise GpucbError("'z0' ve 'E' sonlu sayılardan oluşmalı (NaN/Infinity yok).")
    try:
        meas = np.asarray(measured_idx)
        y = np.asarray(measured_y, float)
    except (TypeError, ValueError):
        raise GpucbError("'measured_idx' ve 'measured_y' sayısal olmalı.")
    if meas.size == 0:
        meas = np.array([], dtype=int)
        y = np.array([], dtype=float)
    if meas.ndim != 1 or y.ndim != 1 or len(meas) != len(y):
        raise GpucbError("'measured_idx' ve 'measured_y' aynı uzunlukta tek boyutlu olmalı (yalnız ölçülmüş varyantların etiketi verilir).")
    if meas.dtype.kind not in "iu":
        if meas.dtype.kind == "f" and np.array_equal(meas, np.floor(meas)):
            meas = meas.astype(int)
        else:
            raise GpucbError("'measured_idx' tamsayı indeksler olmalı.")
    meas = meas.astype(int)
    if len(meas) and (meas.min() < 0 or meas.max() >= len(z0)):
        raise GpucbError("'measured_idx' aralık dışında indeks içeriyor.")
    if len(set(meas.tolist())) != len(meas):
        raise GpucbError("'measured_idx' yinelenen indeks içeriyor (varyant başına tek etiket verin; replikatları ortalayın).")
    if not np.isfinite(y).all():
        raise GpucbError("Ölçüm değerleri sonlu sayı olmalı (NaN/Infinity yok).")
    return z0, E, meas, y


def score_candidates(z0, E, measured_idx, measured_y, ell=None):
    """Tüm adaylar için GP-UCB skoru (v7 score('GPUCB')). Ölçülmüş küme boşsa hazır skor z0 (v7: len(meas)==0 -> z0).
    measured_y: HAM ölçümler (yalnız ölçülmüş varyantlar); standardizasyon/kırpma burada yapılır.
    Dönüş: dict(score, mu, sd, ell, ell_subsampled)."""
    z0, E, meas, y = _check_inputs(z0, E, measured_idx, measured_y)
    if len(meas) == 0:
        return dict(score=z0.copy(), mu=z0.copy(), sd=np.zeros(len(z0)), ell=None, ell_subsampled=False)
    sub = False
    if ell is None:
        ell, sub = length_scale(E)
    mu, var = posterior(z0, E, meas, standardize_labels(y), ell)
    sd = np.sqrt(np.maximum(var, 0.0))
    return dict(score=mu + BETA * sd, mu=mu, sd=sd, ell=float(ell), ell_subsampled=sub)


def tiebreak_jitter(n, seed):
    """v7: np.random.default_rng(seed).random(n) * 1e-9 (yalnız tam eşit skorları bozar)."""
    return np.random.default_rng(int(seed)).random(int(n)) * TIEBREAK_SCALE


def rank_candidates(z0, E, measured_idx, measured_y, eligible=None, tiebreak=None, ell=None):
    """Aday sırası: skor + eşitlik bozucu, ölçülmüşler ve uygun olmayanlar -inf. Dönüş: (indeksler azalan skor sırasıyla, skor dizisi, ayrıntı).
    eligible None ise yalnız ölçülmüşler dışlanır (v7 run_panel: sc[meas] = -inf; argsort(-sc))."""
    z0a, Ea, meas, y = _check_inputs(z0, E, measured_idx, measured_y)
    res = score_candidates(z0a, Ea, meas, y, ell=ell)
    sc = res["score"].copy()
    if tiebreak is not None:
        tb = np.asarray(tiebreak, float)
        if tb.shape != sc.shape or not np.isfinite(tb).all():
            raise GpucbError("'tiebreak' (n,) biçiminde sonlu değerler olmalı.")
        sc = sc + tb
    if eligible is not None:
        el = np.asarray(eligible, bool)
        if el.shape != sc.shape:
            raise GpucbError("'eligible' (n,) biçiminde olmalı.")
        sc[~el] = -np.inf
    sc[meas] = -np.inf
    order = np.argsort(-sc)
    order = order[np.isfinite(sc[order])]
    return order, sc, res


def select_next(z0, E, measured_idx, measured_y, m, tiebreak=None, eligible=None, ell=None):
    """Bir tur: ölçülmemiş en yüksek m aday (indeks dizisi)."""
    try:
        m = validate.as_int(m, "m", 1, 10 ** 6)
    except validate.InputError as e:
        raise GpucbError(str(e))
    return rank_candidates(z0, E, measured_idx, measured_y, eligible=eligible, tiebreak=tiebreak, ell=ell)[0][:m]


# ---------------------------------------------------------------- gömme dosyası
_CACHE = {}
_LOCK = threading.Lock()


def embedding_path(path=None):
    return os.fspath(path) if path else _paths.EMBED_PATH


def embedding_status(path=None):
    """(var mı, açıklama): arayüz/yetenekler için hızlı denetim (dosyayı yüklemez)."""
    p = embedding_path(path)
    if os.path.isfile(p):
        return True, f"Gömme dosyası var: {p}"
    return False, f"Gömme dosyası yok: {p}. " + EMBED_HELP


def load_embedding(path=None):
    """npz (anahtarlar 'variants' ve 'Z') -> dict(variants=list[str], Z=float64 (n,d), index={ad: satır}, path, sha256, n, dim). Önbellekli."""
    p = embedding_path(path)
    if not os.path.isfile(p):
        raise GpucbError(f"Gömme dosyası bulunamadı: {p}. gpucb stratejisi ESM-2 gömmeleri gerektirir. " + EMBED_HELP, 409, "GOMME_YOK")
    st = os.stat(p)
    key = (os.path.abspath(p), st.st_mtime_ns, st.st_size)
    with _LOCK:
        if key in _CACHE:
            return _CACHE[key]
    try:
        with np.load(p, allow_pickle=False) as z:
            names = z["variants"]
            Z = z["Z"]
    except KeyError as e:
        raise GpucbError(f"Gömme dosyasında {e} anahtarı yok; 'variants' ve 'Z' gerekir (tools/make_embeddings.py çıktısı).", 409, "GOMME_GECERSIZ")
    except Exception as e:
        raise GpucbError(f"Gömme dosyası okunamadı ({type(e).__name__}): {p}. " + EMBED_HELP, 409, "GOMME_GECERSIZ")
    if names.ndim != 1 or names.dtype.kind != "U" or Z.ndim != 2 or len(Z) != len(names) or Z.shape[1] < 1:
        raise GpucbError("Gömme dosyası biçimi geçersiz: 'variants' (n,) metin ve 'Z' (n, d) olmalı.", 409, "GOMME_GECERSIZ")
    Z = np.asarray(Z, float)
    if not np.isfinite(Z).all():
        raise GpucbError("Gömme dosyasında NaN/Infinity var.", 409, "GOMME_GECERSIZ")
    vs = [str(x) for x in names.tolist()]
    index = {v: i for i, v in enumerate(vs)}
    if len(index) != len(vs):
        raise GpucbError("Gömme dosyasında yinelenen varyant adı var.", 409, "GOMME_GECERSIZ")
    with open(p, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    out = dict(variants=vs, Z=Z, index=index, path=os.path.abspath(p), sha256=sha, n=len(vs), dim=int(Z.shape[1]))
    with _LOCK:
        _CACHE.clear()
        _CACHE[key] = out
    return out


def default_seed(name):
    """Yardımcı: ad -> sabit tohum (v7 deseni crc32(metin) % 2**31)."""
    return zlib.crc32(name.encode("utf-8")) % (2 ** 31)
