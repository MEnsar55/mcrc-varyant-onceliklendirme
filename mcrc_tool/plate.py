"""Plaka okuyucu verisi: A340 zaman serisi -> NADPH tüketim hızı -> boş vektör (EV) çıkarılmış net hız
-> WT'ye oran (bootstrap %95 GA) + yapı başına kalite kontrol (QC).

Akış:
    read_plate(dosya)      -> uzun biçim tablo [construct, well, time_s, a340]
    construct_rates(df)    -> kuyu başına hız ve R2
    analyze_plate(df)      -> yapı başına oran, GA, QC

Mantık, mcrc_test/src/mcrc/plate.py dosyasından alınmıştır; farkı: hiçbir yapı sessizce
atılmaz (geçerli kuyusu olmayan yapı da çıktıda NaN oranla ve QC notuyla yer alır).
"""
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

EPS_NADPH_340 = 6220.0  # M^-1 cm^-1
LONG_COLUMNS = ["construct", "well", "time_s", "a340"]

# Kabul edilen sütun adları (küçük harfe çevrilmiş, boşluk/tire -> alt çizgi).
ALIASES = {
    "construct": ["construct", "yapı", "yapi", "variant", "varyant", "sample", "örnek", "ornek"],
    "well": ["well", "kuyu", "well_id", "kuyu_no"],
    "time_s": ["time_s", "time", "t", "zaman", "zaman_s", "süre", "sure", "time_sec", "seconds"],
    "a340": ["a340", "abs340", "od340", "a_340", "absorbance", "absorbans", "abs"],
}
# Dakika cinsinden zaman sütunları (60 ile çarpılıp saniyeye çevrilir).
TIME_MIN_ALIASES = ["time_min", "zaman_dk", "dakika", "minutes", "min"]


# --------------------------------------------------------------------------- dosya okuma
def _norm_name(name):
    """Sütun adını karşılaştırma için sadeleştirir."""
    return re.sub(r"[\s\-]+", "_", str(name).strip().lower())


def _read_table(path):
    """CSV/TSV/XLSX dosyasını DataFrame olarak okur (DataFrame verilirse kopyasını döndürür)."""
    if isinstance(path, pd.DataFrame):
        return path.copy()
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Dosya bulunamadı: {p}")
    suffix = p.suffix.lower()
    if suffix in (".xlsx", ".xlsm"):
        return pd.read_excel(p, engine="openpyxl")  # ilk sayfa
    if suffix in (".csv", ".tsv", ".txt"):
        # sep=None: ayracı (virgül, noktalı virgül, sekme) kendisi bulur
        return pd.read_csv(p, sep=None, engine="python", encoding="utf-8-sig")
    raise ValueError(f"Desteklenmeyen dosya türü '{suffix}'. CSV veya XLSX kullanın.")


def _to_number(series):
    """Sayıya çevirir; '0,512' gibi ondalık virgülü de kabul eder. Çevrilemeyenler NaN olur."""
    if series.dtype == object:
        series = series.astype(str).str.strip().str.replace(",", ".", regex=False)
    return pd.to_numeric(series, errors="coerce")


def _find_column(columns, names):
    """`columns` içinde (sadeleştirilmiş ad -> gerçek ad) `names` listesinden ilkini bulur."""
    for n in names:
        if n in columns:
            return columns[n]
    return None


def _norm_well(w):
    """'a01' ve 'A1' aynı kuyudur: harf(ler) büyük, sayı baştaki sıfırsız."""
    m = re.match(r"^([A-Za-z]+)\s*0*(\d+)$", str(w).strip())
    return f"{m.group(1).upper()}{int(m.group(2))}" if m else str(w).strip()


def _read_layout(layout):
    """Yerleşimi {kuyu: yapı} sözlüğüne çevirir. Kabul: sözlük, DataFrame ya da CSV/XLSX yolu
    (sütunlar: well, construct)."""
    if isinstance(layout, dict):
        return {_norm_well(k): str(v).strip() for k, v in layout.items()}
    tab = _read_table(layout)
    cols = {_norm_name(c): c for c in tab.columns}
    wcol = _find_column(cols, ALIASES["well"])
    ccol = _find_column(cols, ALIASES["construct"])
    if wcol is None or ccol is None:
        raise ValueError("Yerleşim dosyasında 'well' (kuyu) ve 'construct' (yapı) sütunları bulunmalı. "
                         f"Bulunan sütunlar: {list(tab.columns)}")
    return {_norm_well(w): str(c).strip() for w, c in zip(tab[wcol], tab[ccol])}


def _wide_to_long(tab, time_col, time_factor):
    """Geniş biçim (satır = zaman, sütun = kuyu) -> uzun biçim [well, time_s, a340]."""
    well_cols = [c for c in tab.columns if c != time_col and not str(c).startswith("Unnamed")]
    if not well_cols:
        raise ValueError("Geniş biçimde zaman sütunundan başka (kuyu) sütunu bulunamadı.")
    long = tab.melt(id_vars=[time_col], value_vars=well_cols, var_name="well", value_name="a340")
    long = long.rename(columns={time_col: "time_s"})
    long["time_s"] = _to_number(long["time_s"]) * time_factor
    long["well"] = long["well"].astype(str).str.strip()
    return long


def read_plate(path, layout=None):
    """Plaka dosyasını (CSV/XLSX) okur -> DataFrame[construct, well, time_s, a340].

    Desteklenen iki biçim:
      1) Uzun: sütunlar construct, well, time_s, a340 (Türkçe/İngilizce takma adlar kabul).
         'construct' yoksa `layout` verilmelidir.
      2) Geniş: ilk sütun zaman, diğer sütunlar kuyular (A1, A2, ...). `layout` zorunludur.
    `layout`: {kuyu: yapı} sözlüğü, DataFrame ya da CSV/XLSX yolu (sütunlar: well, construct).
    Zaman 'time_min' ise dakikadan saniyeye çevrilir.
    """
    tab = _read_table(path)
    cols = {_norm_name(c): c for c in tab.columns}
    well_col = _find_column(cols, ALIASES["well"])
    a_col = _find_column(cols, ALIASES["a340"])
    c_col = _find_column(cols, ALIASES["construct"])
    t_col = _find_column(cols, ALIASES["time_s"])
    t_factor = 1.0
    if t_col is None:
        t_col = _find_column(cols, TIME_MIN_ALIASES)
        t_factor = 60.0

    if well_col is not None or a_col is not None:
        # Uzun biçim: gerekli sütunların hepsi olmalı
        missing = []
        if well_col is None:
            missing.append("well")
        if a_col is None:
            missing.append("a340")
        if t_col is None:
            missing.append("time_s")
        if c_col is None and layout is None:
            missing.append("construct (ya da ayrı bir yerleşim/layout)")
        if missing:
            raise ValueError(
                f"Plaka dosyasında eksik sütun(lar): {', '.join(missing)}. "
                f"Uzun biçim için gerekli sütunlar: {', '.join(LONG_COLUMNS)}. "
                f"Dosyadaki sütunlar: {list(tab.columns)}")
        long = pd.DataFrame({
            "well": tab[well_col].astype(str).str.strip(),
            "time_s": _to_number(tab[t_col]) * t_factor,
            "a340": _to_number(tab[a_col]),
        })
        if c_col is not None:
            long["construct"] = tab[c_col]
    else:
        # Geniş biçim
        if t_col is None:
            raise ValueError(
                "Plaka dosyası tanınamadı. Uzun biçim için sütunlar: construct, well, time_s, a340. "
                "Geniş biçim için ilk sütunun adı 'time_s' (veya 'time_min') olmalı ve diğer sütunlar "
                f"kuyu adları olmalı. Dosyadaki sütunlar: {list(tab.columns)}")
        if layout is None:
            raise ValueError("Geniş biçimde hangi kuyunun hangi yapı olduğunu belirten bir yerleşim "
                             "(layout: sözlük veya CSV) gerekli.")
        long = _wide_to_long(tab, t_col, t_factor)
        long["a340"] = _to_number(long["a340"])

    if layout is not None:
        long = _apply_layout(long, _read_layout(layout))
    return _finish_long(long)


def _apply_layout(long, mapping):
    """Kuyu adından yapıyı doldurur; yerleşimde olmayan kuyu varsa hata verir."""
    keys = long["well"].map(_norm_well)
    unknown = sorted(set(long.loc[~keys.isin(mapping), "well"]))
    if unknown:
        raise ValueError(f"Yerleşimde bulunmayan kuyular: {', '.join(unknown)}. "
                         "Bu kuyuların hangi yapıya ait olduğunu yerleşime ekleyin.")
    unused = sorted(set(mapping) - set(keys))
    if unused:
        warnings.warn(f"Yerleşimde olup veride bulunmayan kuyular: {', '.join(unused)}", UserWarning)
    long = long.copy()
    long["construct"] = keys.map(mapping)
    return long


def _finish_long(long):
    """Son kontroller: yapı adı boş olamaz; sayısal olmayan satırlar uyarıyla atılır."""
    long = long.copy()
    if long["construct"].isna().any() or (long["construct"].astype(str).str.strip() == "").any():
        raise ValueError("Bazı satırlarda yapı (construct) adı boş. Boş kuyuları dosyadan çıkarın "
                         "ya da yerleşimde adlandırın.")
    long["construct"] = long["construct"].astype(str).str.strip()
    bad = long["time_s"].isna() | long["a340"].isna()
    if bad.any():
        warnings.warn(f"{int(bad.sum())} satırda zaman veya A340 sayı değil/boş; bu satırlar kullanılmadı.",
                      UserWarning)
        long = long[~bad]
    if long.empty:
        raise ValueError("Plaka dosyasında kullanılabilir veri satırı yok.")
    return long[LONG_COLUMNS].reset_index(drop=True)


# --------------------------------------------------------------------------- hız hesabı
def well_rate(t, a, window=(60.0, 300.0), path_cm=0.55, min_r2=0.90):
    """Sabit pencerede doğrusal uyum. Yalnız NEGATİF eğim kabul edilir (NADPH tükenir).
    Dönüş: dict(rate_uM_min, r2, ok, reason, n_points)."""
    t, a = np.asarray(t, float), np.asarray(a, float)
    m = (t >= window[0]) & (t <= window[1])
    n_pts = int(m.sum())
    if n_pts < 5:
        return dict(rate_uM_min=np.nan, r2=np.nan, ok=False, reason="pencerede <5 nokta", n_points=n_pts)
    x, y = t[m], a[m]
    slope, icpt = np.polyfit(x, y, 1)
    res = y - (slope * x + icpt)
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (res ** 2).sum() / ss_tot if ss_tot > 0 else 0.0
    rate = (-slope * 60.0) / (EPS_NADPH_340 * path_cm) * 1e6  # µM/dk
    if slope >= 0:
        return dict(rate_uM_min=rate, r2=r2, ok=False, reason="eğim pozitif/sıfır (tüketim yok)", n_points=n_pts)
    if r2 < min_r2:
        return dict(rate_uM_min=rate, r2=r2, ok=False, reason=f"R2<{min_r2}", n_points=n_pts)
    return dict(rate_uM_min=rate, r2=r2, ok=True, reason="", n_points=n_pts)


def construct_rates(df, **kw):
    """Her (yapı, kuyu) için hız tablosu: construct, well, rate_uM_min, r2, ok, reason, n_points."""
    missing = [c for c in LONG_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"Eksik sütun(lar): {', '.join(missing)}. Gerekli: {', '.join(LONG_COLUMNS)}")
    rows = []
    for (c, w), g in df.groupby(["construct", "well"], sort=False):
        g = g.sort_values("time_s")
        rows.append(dict(construct=c, well=w, **well_rate(g["time_s"], g["a340"], **kw)))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- QC ve oran
def empty_vector_spread(rates, empty="EV"):
    """Boş vektör kuyularının hız dağılımı: n, ortalama, SD, değişim katsayısı."""
    ev = rates.loc[rates["construct"] == empty, "rate_uM_min"].dropna().to_numpy(float)
    n = len(ev)
    mean = float(ev.mean()) if n else np.nan
    sd = float(ev.std(ddof=1)) if n >= 2 else np.nan
    cv = sd / abs(mean) if n >= 2 and mean != 0 else np.nan
    return dict(n=n, mean=mean, sd=sd, cv=float(cv))


def _bootstrap_ratio(x, w, ev, n_boot, rng):
    """Kuyu düzeyinde yeniden örnekleme ile oran GA'sı [%2.5, %97.5]. Dönüş: (lo, hi)."""
    ev_b = rng.choice(ev, (n_boot, len(ev))).mean(axis=1)
    w_b = rng.choice(w, (n_boot, len(w))).mean(axis=1) - ev_b
    x_b = rng.choice(x, (n_boot, len(x))).mean(axis=1) - ev_b
    keep = w_b > 0
    if keep.sum() < 100:
        return np.nan, np.nan
    lo, hi = np.percentile(x_b[keep] / w_b[keep], [2.5, 97.5])
    return float(lo), float(hi)


def _qc_text(n, n_ok, flagged, ci_ok, net_vs_ev):
    """Yapı için okunabilir Türkçe QC notu."""
    parts = [f"{n_ok}/{n} kuyu süzgeçten geçti"]
    if n_ok == 0:
        parts.append("geçerli kuyu yok, oran hesaplanamadı")
    elif not ci_ok:
        parts.append("GA hesaplanamadı (en az 2 geçerli kuyu gerekir)")
    if flagged:
        parts.append("işaretli kuyular: " + "; ".join(flagged))
    if net_vs_ev:
        parts.append(net_vs_ev)
    return ("TAMAM: " if n_ok == n and ci_ok and not net_vs_ev else "UYARI: ") + ", ".join(parts)


def analyze_plate(df, wt="WT", empty="EV", window=(60, 300), path_cm=0.55, min_r2=0.90,
                  n_boot=2000, seed=0):
    """Yapı başına WT'ye oran: DataFrame[construct, ratio, lo, hi, n, n_ok_wells, qc] (+ net, flagged).

    - Hız yalnız R2 süzgecini geçen (negatif eğimli) kuyulardan; boş vektör (EV) tüm kuyulardan.
    - net = ortalama(yapı) - ortalama(EV); oran = net(yapı) / net(WT).
    - Hiçbir yapı atılmaz: geçerli kuyusu yoksa oran NaN, `qc` nedeni söyler.
    - EV satırı da yer alır (ratio NaN); EV yayılımı sonucun `.attrs["empty_vector"]` alanında.
    - `empty=None`: boş vektör çıkarma yapılmaz.
    """
    rates = construct_rates(df, window=window, path_cm=path_cm, min_r2=min_r2)
    constructs = list(pd.unique(rates["construct"]))
    if wt not in constructs:
        raise ValueError(f"WT etiketi '{wt}' plakada yok. Plakadaki yapılar: {', '.join(map(str, constructs))}")
    if empty is not None and empty not in constructs:
        raise ValueError(f"Boş vektör etiketi '{empty}' plakada yok (yapılar: {', '.join(map(str, constructs))}). "
                         "Boş vektör çıkarmak istemiyorsanız empty=None verin.")

    rng = np.random.default_rng(seed)
    ev_info = empty_vector_spread(rates, empty) if empty is not None else dict(n=0, mean=0.0, sd=np.nan, cv=np.nan)
    ev = (rates.loc[rates["construct"] == empty, "rate_uM_min"].dropna().to_numpy(float)
          if empty is not None else np.array([0.0]))
    if empty is not None and len(ev) == 0:
        raise ValueError("Boş vektör kuyularından hiçbirinde hız hesaplanamadı (pencerede yeterli nokta yok).")
    ev_mean = float(ev.mean())

    def ok_rates(c):
        g = rates[rates["construct"] == c]
        return g.loc[g["ok"], "rate_uM_min"].to_numpy(float)

    w_ok = ok_rates(wt)
    if len(w_ok) == 0:
        reasons = rates.loc[rates["construct"] == wt, "reason"].tolist()
        raise ValueError(f"WT için süzgeçten geçen kuyu yok (nedenler: {reasons}). Oran hesaplanamaz.")
    wnet = float(w_ok.mean()) - ev_mean
    if wnet <= 0:
        raise ValueError("WT net hızı (WT - boş vektör) sıfır veya negatif; oran anlamlı değil. Plakayı kontrol edin.")

    out = []
    for c in constructs:
        g = rates[rates["construct"] == c]
        n, n_ok = len(g), int(g["ok"].sum())
        flagged = [f"{r.well} ({r.reason})" for r in g.itertuples() if not r.ok]
        if c == empty:
            n_fin = int(g["rate_uM_min"].notna().sum())
            qc = (f"Boş vektör: {n_fin} kuyu, ort. hız {ev_info['mean']:.3g} µM/dk, SD {ev_info['sd']:.3g}, "
                  f"WT net hızına göre SD oranı {ev_info['sd'] / wnet:.2f}")
            out.append(dict(construct=c, ratio=np.nan, lo=np.nan, hi=np.nan, n=n, n_ok_wells=n_fin,
                            qc=qc, net=ev_mean, flagged=""))
            continue
        x = ok_rates(c)
        if c == wt:
            qc = _qc_text(n, n_ok, flagged, True, "") + " (referans, oran = 1 tanım gereği)"
            out.append(dict(construct=c, ratio=1.0, lo=np.nan, hi=np.nan, n=n, n_ok_wells=n_ok,
                            qc=qc, net=wnet, flagged="; ".join(flagged)))
            continue
        if len(x) == 0:
            out.append(dict(construct=c, ratio=np.nan, lo=np.nan, hi=np.nan, n=n, n_ok_wells=0,
                            qc=_qc_text(n, 0, flagged, False, ""), net=np.nan, flagged="; ".join(flagged)))
            continue
        net = float(x.mean()) - ev_mean
        lo = hi = np.nan
        # GA için yapı, WT ve (varsa) boş vektör kuyularının her birinde en az 2 değer gerekir
        can_ci = len(x) >= 2 and len(w_ok) >= 2 and (empty is None or len(ev) >= 2)
        if can_ci:
            lo, hi = _bootstrap_ratio(x, w_ok, ev, n_boot, rng)
        note = ""
        if empty is not None and ev_info["n"] >= 2 and net < 2 * ev_info["sd"]:
            note = "net hız boş vektör SD'sinin 2 katından küçük (sinyal boş vektörden ayırt edilemeyebilir)"
        out.append(dict(construct=c, ratio=net / wnet, lo=lo, hi=hi, n=n, n_ok_wells=n_ok,
                        qc=_qc_text(n, n_ok, flagged, not np.isnan(lo), note), net=net,
                        flagged="; ".join(flagged)))
    result = pd.DataFrame(out)
    result.attrs["empty_vector"] = ev_info
    result.attrs["wt_net"] = wnet
    return result
