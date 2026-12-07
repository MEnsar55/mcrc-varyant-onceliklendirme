"""Ortak girdi doğrulayıcı: sayısal ve türsel girdiler SESSİZCE dönüştürülmez; geçersizse InputError (API: 400 + {error, code}).

Kurallar (JSON gövdesi ve Python çağrıları için):
  * bool ASLA sayı/tamsayı sayılmaz (true -> 1 dönüşümü yok);
  * metin ("5", "0.3") sayı sayılmaz;
  * NaN, +-Infinity ve taşan sayılar (1e999) reddedilir;
  * tamsayı alanlar: tamsayı veya tamsayı değerli ondalık (8.0); 3.7 ve 7.5 reddedilir (yuvarlama yok).
Form/sorgu alanları (zaten metin olarak gelir) için as_float/as_int `text=True` ile metni ayrıştırır.
Her ileti Türkçe ve alan adını içerir.
"""
import json
import math
import numbers

CODE_PARAM = "GECERSIZ_PARAMETRE"
CODE_JSON = "GECERSIZ_JSON"


class InputError(ValueError):
    """Kullanıcıya gösterilecek anlaşılır girdi hatası. code: API'nin döndüreceği kısa kod (HTTP 400)."""

    def __init__(self, message, code=CODE_PARAM):
        super().__init__(message)
        self.code = code


def _kind(x):
    if x is None:
        return "boş (null)"
    if isinstance(x, (bool,)) or type(x).__name__ == "bool_":
        return "true/false"
    if isinstance(x, str):
        return "metin"
    if isinstance(x, (list, tuple)):
        return "liste"
    if isinstance(x, dict):
        return "nesne"
    return type(x).__name__


def is_real(x):
    """bool olmayan gerçek sayı (int/float/numpy sayısı)."""
    return isinstance(x, numbers.Real) and not isinstance(x, bool) and type(x).__name__ != "bool_"


def as_float(x, name, minimum=None, maximum=None, text=False, min_exclusive=False, max_exclusive=False):
    """Sonlu ondalık sayı. text=True: metin de ayrıştırılır (form/sorgu alanı)."""
    if isinstance(x, str) and text:
        try:
            v = float(x.strip())
        except ValueError:
            raise InputError(f"'{name}' bir sayı olmalı (verilen: {x!r}).")
    elif is_real(x):
        try:
            v = float(x)
        except OverflowError:
            raise InputError(f"'{name}' sayısı çok büyük; sonlu bir sayı olmalı.")
    else:
        raise InputError(f"'{name}' bir sayı olmalı ({_kind(x)} verildi; metin, true/false veya boş değer kabul edilmez).")
    if not math.isfinite(v):
        raise InputError(f"'{name}' sonlu bir sayı olmalı (NaN ve sonsuz değerler kabul edilmez).")
    if minimum is not None and (v < minimum or (min_exclusive and v == minimum)):
        raise InputError(f"'{name}' {'>' if min_exclusive else '>='} {minimum:g} olmalı (verilen: {v:g}).")
    if maximum is not None and (v > maximum or (max_exclusive and v == maximum)):
        raise InputError(f"'{name}' {'<' if max_exclusive else '<='} {maximum:g} olmalı (verilen: {v:g}).")
    return v


def as_int(x, name, minimum=None, maximum=None, text=False):
    """Tamsayı. 3.7, 7.5, true, "5" (text=False) reddedilir; 8 ve 8.0 kabul edilir."""
    if isinstance(x, str) and text:
        try:
            return _check_int_range(int(x.strip()), name, minimum, maximum)
        except ValueError:
            raise InputError(f"'{name}' bir tamsayı olmalı (verilen: {x!r}).")
    if isinstance(x, numbers.Integral) and not isinstance(x, bool) and type(x).__name__ != "bool_":
        return _check_int_range(int(x), name, minimum, maximum)
    if is_real(x):
        try:
            f = float(x)
        except OverflowError:
            raise InputError(f"'{name}' sayısı çok büyük; sonlu bir tamsayı olmalı.")
        if not math.isfinite(f):
            raise InputError(f"'{name}' sonlu bir tamsayı olmalı (NaN ve sonsuz değerler kabul edilmez).")
        if f != math.floor(f):
            raise InputError(f"'{name}' tamsayı olmalı (verilen: {x}); ondalık değer yuvarlanmaz.")
        return _check_int_range(int(f), name, minimum, maximum)
    raise InputError(f"'{name}' bir tamsayı olmalı ({_kind(x)} verildi; metin, true/false veya boş değer kabul edilmez).")


def _check_int_range(n, name, minimum, maximum):
    if minimum is not None and n < minimum:
        raise InputError(f"'{name}' en az {minimum} olmalı (verilen: {n}).")
    if maximum is not None and n > maximum:
        raise InputError(f"'{name}' en çok {maximum} olabilir (verilen: {n}).")
    return n


def as_bool(x, name):
    if not isinstance(x, bool):
        raise InputError(f"'{name}' true veya false olmalı ({_kind(x)} verildi).")
    return x


def as_str(x, name, max_len=10000, allow_empty=True):
    if not isinstance(x, str):
        raise InputError(f"'{name}' metin olmalı ({_kind(x)} verildi).")
    if not allow_empty and not x.strip():
        raise InputError(f"'{name}' boş olamaz.")
    if len(x) > max_len:
        raise InputError(f"'{name}' çok uzun (en çok {max_len} karakter).")
    return x


def as_list(x, name, max_len=100000):
    if not isinstance(x, (list, tuple)):
        raise InputError(f"'{name}' bir liste olmalı ({_kind(x)} verildi).")
    if len(x) > max_len:
        raise InputError(f"'{name}' çok uzun (en çok {max_len} öğe).")
    return list(x)


def as_int_list(x, name, minimum=None, maximum=None, max_len=100000):
    return [as_int(v, f"{name}[{i}]", minimum, maximum) for i, v in enumerate(as_list(x, name, max_len))]


def as_str_list(x, name, max_len=100000, item_max_len=64):
    return [as_str(v, f"{name}[{i}]", item_max_len) for i, v in enumerate(as_list(x, name, max_len))]


# ---------------------------------------------------------------- JSON ayrıştırma
def _reject_constant(token):
    raise InputError(f"JSON'da {token} kabul edilmez: sayılar sonlu olmalı (NaN, Infinity ve -Infinity geçersizdir).", CODE_JSON)


def _parse_float(text):
    v = float(text)
    if not math.isfinite(v):
        raise InputError(f"JSON'da sayı aralığı aşıldı ({text[:30]}): sayılar sonlu olmalı (örn. 1e999 geçersizdir).", CODE_JSON)
    return v


def loads_strict(raw):
    """JSON metni/baytı ayrıştırır; NaN, Infinity ve 1e999 gibi sonlu olmayan sayıları InputError(GECERSIZ_JSON) ile reddeder.
    Bozuk JSON da InputError(GECERSIZ_JSON)."""
    if isinstance(raw, (bytes, bytearray)):
        try:
            raw = raw.decode("utf-8")
        except UnicodeDecodeError:
            raise InputError("İstek gövdesi UTF-8 olmalı.", CODE_JSON)
    try:
        return json.loads(raw, parse_constant=_reject_constant, parse_float=_parse_float)
    except InputError:
        raise
    except RecursionError:
        raise InputError("JSON çok iç içe.", CODE_JSON)
    except (ValueError, TypeError) as e:
        raise InputError(f"Geçerli bir JSON değil: {str(e)[:120]}", CODE_JSON)


# ---------------------------------------------------------------- iş tanımı (POST /api/jobs) - gerçek ve sahte çekirdek için ortak
CODE_SPEC = "GECERSIZ_IS_TANIMI"
SPEC_ARM_KEYS = ("zs_rank", "activity", "stab", "random")


def _spec_call(fn, *a, **k):
    try:
        return fn(*a, **k)
    except InputError as e:
        raise InputError(str(e), CODE_SPEC)


def validate_job_spec(spec):
    """İş tanımındaki SAYISAL ve TÜRSEL alanları doğrular (sessiz dönüştürme yok); geçersizse InputError(GECERSIZ_IS_TANIMI).
    Alan varlığı/anlam denetimleri (dizi veya UniProt gerekli, hedef değerleri, kol toplamı) çekirdekte kalır. Bilinmeyen anahtarlar serbest."""
    if not isinstance(spec, dict):
        raise InputError("İş tanımı bir JSON nesnesi olmalı.", CODE_SPEC)
    s = spec
    g = lambda k: s.get(k)
    c = _spec_call
    if g("name") is not None: c(as_str, g("name"), "name", 300)
    if g("sequence") is not None: c(as_str, g("sequence"), "sequence", 200000)
    if g("uniprot") is not None: c(as_str, g("uniprot"), "uniprot", 64)
    if g("target") is not None: c(as_str, g("target"), "target", 32)
    if g("region") is not None:
        r = c(as_int_list, g("region"), "region", 1, 10 ** 7)
        if len(r) != 2 or r[0] >= r[1]:
            raise InputError("'region' [başlangıç, bitiş] biçiminde iki tamsayı olmalı ve başlangıç < bitiş (ilk kalıntı 1).", CODE_SPEC)
    if g("structure") is not None:
        st = g("structure")
        if not isinstance(st, dict):
            raise InputError(f"'structure' bir nesne olmalı ({_kind(st)} verildi).", CODE_SPEC)
        if st.get("source") is not None: c(as_str, st.get("source"), "structure.source", 32)
        if st.get("path") is not None: c(as_str, st.get("path"), "structure.path", 1024)
    if g("site") is not None:
        site = g("site")
        if not isinstance(site, dict):
            raise InputError(f"'site' bir nesne olmalı ({_kind(site)} verildi).", CODE_SPEC)
        for key in ("active", "binding"):
            if site.get(key) is not None: c(as_int_list, site.get(key), f"site.{key}", 1, 10 ** 7, 100000)
    if g("k") is not None: c(as_int, g("k"), "k", 1, 100000)
    if g("arms") is not None:
        arms = g("arms")
        if not isinstance(arms, dict):
            raise InputError(f"'arms' bir nesne olmalı ({_kind(arms)} verildi).", CODE_SPEC)
        for key, val in arms.items():
            c(as_int, val, f"arms.{key}", 0, 100000)
    if g("exclude_positions") is not None: c(as_int_list, g("exclude_positions"), "exclude_positions", 1, 10 ** 7, 100000)
    if g("exclude_variants") is not None: c(as_str_list, g("exclude_variants"), "exclude_variants", 100000)
    if g("safety_filter_angstrom") is not None: c(as_float, g("safety_filter_angstrom"), "safety_filter_angstrom", 0.0, 1000.0)
    if g("controls") is not None:
        ctl = g("controls")
        if not isinstance(ctl, dict):
            raise InputError(f"'controls' bir nesne olmalı ({_kind(ctl)} verildi).", CODE_SPEC)
        for key in ("pos", "neg"):
            if ctl.get(key) is not None: c(as_str_list, ctl.get(key), f"controls.{key}", 10000)
    if g("evidence") is not None:
        ev = g("evidence")
        if not isinstance(ev, dict) or set(ev) - {"mpnn"}:
            raise InputError("'evidence' yalnız {\"mpnn\": true/false} biçiminde bir nesne olabilir.", CODE_SPEC)
        if ev.get("mpnn") is not None: c(as_bool, ev.get("mpnn"), "evidence.mpnn")
    if g("seed") is not None: c(as_int, g("seed"), "seed", 0, 2 ** 31 - 1)
    return spec
