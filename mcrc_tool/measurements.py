"""Islak lab ölçümlerini içe alma ve batch içi WT'ye normalize etme.

    load_measurements(dosya)  -> DataFrame[variant, value, replicate, batch, arm, control]
    to_ratio(df, wt_label)    -> varyant başına WT'ye oran (batch içi WT ortalamasına bölünür)

Kontrol etiketleri (`control` sütunu): "" (normal varyant), "wt", "pos", "neg", "empty".
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

COLUMNS = ["variant", "value", "replicate", "batch", "arm", "control"]

# Kabul edilen sütun adları (küçük harf, boşluk/tire -> alt çizgi)
ALIASES = {
    "variant": ["variant", "varyant", "construct", "yapı", "yapi", "mutant", "mutasyon"],
    "value": ["value", "değer", "deger", "ratio", "oran", "rate", "activity", "aktivite", "hız", "hiz"],
    "replicate": ["replicate", "replikat", "rep", "tekrar"],
    "batch": ["batch", "parti", "plate", "plaka", "deney"],
    "arm": ["arm", "kol"],
    "control": ["control", "kontrol", "ctrl", "type", "tür", "tur"],
}

# Kontrol etiketi yazım biçimleri -> standart etiket
CONTROL_ALIASES = {
    "": "", "none": "", "nan": "", "variant": "", "varyant": "",
    "wt": "wt", "wildtype": "wt", "wild_type": "wt", "vahşi": "wt",
    "pos": "pos", "positive": "pos", "pozitif": "pos", "pos_control": "pos", "control_pos": "pos",
    "neg": "neg", "negative": "neg", "negatif": "neg", "ölü": "neg", "olu": "neg", "dead": "neg",
    "neg_control": "neg", "control_neg": "neg",
    "empty": "empty", "ev": "empty", "boş": "empty", "bos": "empty", "empty_vector": "empty",
}
# Sütun yokken varyant adından çıkarılan kontroller
LABEL_CONTROLS = {"WT": "wt", "EV": "empty", "EMPTY": "empty"}


def _norm_name(name):
    return re.sub(r"[\s\-]+", "_", str(name).strip().lower())


def _read_any(path_or_df):
    """CSV/TSV/XLSX yolu ya da DataFrame -> DataFrame."""
    if isinstance(path_or_df, pd.DataFrame):
        return path_or_df.copy()
    p = Path(path_or_df)
    if not p.exists():
        raise FileNotFoundError(f"Ölçüm dosyası bulunamadı: {p}")
    suffix = p.suffix.lower()
    if suffix in (".xlsx", ".xlsm"):
        return pd.read_excel(p, engine="openpyxl")
    if suffix in (".csv", ".tsv", ".txt"):
        return pd.read_csv(p, sep=None, engine="python", encoding="utf-8-sig")
    raise ValueError(f"Desteklenmeyen dosya türü '{suffix}'. CSV veya XLSX kullanın.")


def _rename_columns(tab):
    """Takma adları standart sütun adlarına çevirir (ilk eşleşen kazanır)."""
    lookup = {_norm_name(c): c for c in tab.columns}
    rename = {}
    for std, names in ALIASES.items():
        for n in names:
            if n in lookup and lookup[n] not in rename:
                rename[lookup[n]] = std
                break
    return tab.rename(columns=rename)


def _clean_control(raw, variant):
    """Kontrol etiketini standartlaştırır; boşsa ve varyant adı WT/EV ise ondan çıkarır."""
    key = _norm_name(raw)
    if key not in CONTROL_ALIASES:
        raise ValueError(f"Bilinmeyen kontrol etiketi '{raw}'. Geçerli: '', wt, pos, neg, empty "
                         "(ör. 'pozitif', 'ölü', 'EV' de kabul edilir).")
    ctrl = CONTROL_ALIASES[key]
    if ctrl == "":
        ctrl = LABEL_CONTROLS.get(variant.strip().upper(), "")
    return ctrl


def load_measurements(path_or_df):
    """Ölçüm tablosunu okur -> DataFrame[variant, value, replicate, batch, arm, control].

    Zorunlu: variant (varyant adı) ve value (ölçülen değer). Diğerleri yoksa:
    replicate = (varyant, batch) içinde 1,2,3...; batch = "1"; arm = ""; control = "" (WT/EV adlıysa otomatik).
    Sayı olmayan değer ya da boş varyant adı hata verir (sessizce atılmaz).
    """
    tab = _rename_columns(_read_any(path_or_df))
    missing = [c for c in ("variant", "value") if c not in tab.columns]
    if missing:
        raise ValueError(f"Ölçüm tablosunda eksik sütun(lar): {', '.join(missing)}. "
                         f"Zorunlu: variant, value. Dosyadaki sütunlar: {list(tab.columns)}")
    out = pd.DataFrame(index=tab.index)

    variant = tab["variant"]
    if variant.isna().any() or (variant.astype(str).str.strip() == "").any():
        rows = (np.flatnonzero(variant.isna() | (variant.astype(str).str.strip() == "")) + 2).tolist()
        raise ValueError(f"Boş varyant adı olan satır(lar) (dosyada satır no): {rows}")
    out["variant"] = variant.astype(str).str.strip()

    value = pd.to_numeric(tab["value"].astype(str).str.replace(",", ".", regex=False)
                          if tab["value"].dtype == object else tab["value"], errors="coerce")
    if value.isna().any():
        rows = (np.flatnonzero(value.isna()) + 2).tolist()
        raise ValueError(f"Sayı olmayan veya boş 'value' değeri olan satır(lar) (dosyada satır no): {rows}")
    value = value.astype(float)
    if not np.isfinite(value.values).all():
        rows = (np.flatnonzero(~np.isfinite(value.values)) + 2).tolist()
        raise ValueError(f"Sonsuz (inf/Infinity) 'value' değeri olan satır(lar) (dosyada satır no): {rows}; ölçümler sonlu sayı olmalı.")
    out["value"] = value

    if "batch" in tab.columns:
        if tab["batch"].isna().any():
            raise ValueError("'batch' sütununda boş hücre var; her satırın bir batch'i olmalı.")
        out["batch"] = tab["batch"].astype(str).str.strip()
    else:
        out["batch"] = "1"

    counter = out.groupby(["variant", "batch"]).cumcount() + 1
    if "replicate" in tab.columns:
        rep = pd.to_numeric(tab["replicate"], errors="coerce")
        out["replicate"] = rep.fillna(counter).astype(int)
    else:
        out["replicate"] = counter

    out["arm"] = tab["arm"].fillna("").astype(str).str.strip() if "arm" in tab.columns else ""
    raw_ctrl = tab["control"] if "control" in tab.columns else pd.Series([""] * len(tab), index=tab.index)
    out["control"] = [_clean_control(r, v) for r, v in zip(raw_ctrl.fillna(""), out["variant"])]
    return out[COLUMNS].reset_index(drop=True)


def _as_loaded(df):
    """Standart sütunlar yoksa load_measurements ile hazırlar."""
    if all(c in df.columns for c in COLUMNS):
        return df.copy()
    return load_measurements(df)


def to_ratio_rows(df, wt_label="WT"):
    """Satır düzeyinde oran: value / (aynı batch içindeki WT ortalaması). Sütun `ratio` eklenir.
    WT satırı: control == "wt" ya da variant == wt_label. Bir batch'te WT yoksa hata verir."""
    df = _as_loaded(df)
    is_wt = (df["control"] == "wt") | (df["variant"] == wt_label)
    wt_mean = df[is_wt].groupby("batch")["value"].mean()
    no_wt = sorted(set(df["batch"]) - set(wt_mean.index))
    if no_wt:
        raise ValueError(f"Şu batch(ler)de WT ölçümü yok: {', '.join(no_wt)}. Her batch WT içermeli "
                         f"(variant='{wt_label}' ya da control='wt').")
    bad = wt_mean[wt_mean <= 0]
    if len(bad):
        raise ValueError(f"WT ortalaması sıfır veya negatif olan batch(ler): {', '.join(bad.index)}; oran hesaplanamaz.")
    out = df.copy()
    out.loc[is_wt, "control"] = "wt"
    out["ratio"] = out["value"] / out["batch"].map(wt_mean)
    return out


def _first_nonempty(values):
    for v in values:
        if v != "":
            return v
    return ""


def to_ratio(df, wt_label="WT"):
    """Varyant başına WT'ye oran. Önce her satır kendi batch'inin WT ortalamasına bölünür,
    sonra replikatlar varyant bazında ortalanır.

    Dönüş: DataFrame[variant, ratio, n_rep, ratio_sd, batch, arm, control]
      ratio    = replikat oranlarının ortalaması
      n_rep    = replikat (satır) sayısı
      ratio_sd = replikatlar arası SD (tek replikatta NaN)
      control  = "", "wt", "pos", "neg", "empty" (korunur)
    """
    rows = to_ratio_rows(df, wt_label)
    out = []
    for variant, g in rows.groupby("variant", sort=False):
        controls = set(g["control"]) - {""}
        if len(controls) > 1:
            raise ValueError(f"'{variant}' için çelişen kontrol etiketleri: {sorted(controls)}")
        out.append(dict(
            variant=variant,
            ratio=float(g["ratio"].mean()),
            n_rep=len(g),
            ratio_sd=float(g["ratio"].std(ddof=1)) if len(g) > 1 else np.nan,
            batch=";".join(sorted(set(g["batch"]))),
            arm=_first_nonempty(g["arm"]),
            control=_first_nonempty(g["control"]),
        ))
    return pd.DataFrame(out)
