"""Eğitilmiş model dosyalarını yükler ve varyant tablosunu puanlar.
Skorlar: zs_rank (hazır skor: SaProt, ESM-2, ESM-1v LLR sıra toplamı), stab (kararlılık kolu), activity (öğrenen F5, varsa).
Sıra: 1 = en iyi. Eğitilmiş modeller `models/*.joblib` içindedir (tools/train_final.py ile üretilir)."""
import os, json
import numpy as np, pandas as pd
import joblib
from scipy.stats import rankdata
from . import _paths, structmodel

MODEL_FILES = {"stab": "stab_F4.joblib", "activity": "activity_F5.joblib"}


def available():
    return {k: os.path.exists(os.path.join(_paths.MODELS_DIR, v)) for k, v in MODEL_FILES.items()}


def _pct(x):
    return (rankdata(x) - 0.5) / len(x)


def zs_rank_score(df):
    """Üç dil modeli LLR'sinin panel içi sıra toplamı (büyük = iyi). Panel = bu iş."""
    return rankdata(df["sap_llr"].values) + rankdata(df["esm2_llr"].values) + rankdata(df["esm1v_llr"].values)


def learned_score(df, kind):
    """Kaydedilmiş modelin tohum ortalaması (sıra yüzdeliği düzeyinde); dosya yoksa None."""
    f = os.path.join(_paths.MODELS_DIR, MODEL_FILES[kind])
    if not os.path.exists(f): return None
    bundle = joblib.load(f); X = df[bundle["features"]].values.astype(np.float64)
    return np.mean([_pct(m.predict(X)) for m in bundle["models"]], axis=0), bundle


def score_table(df):
    """df'e skor ve sıra sütunları ekler; dönüş: (df, bilgi dict)."""
    out = df.copy(); info = {"models": {}}
    s = zs_rank_score(out); out["skor_zs_rank"] = s; out["rank_zs_rank"] = rankdata(-s, method="average")
    if "mpnn_llr" in out.columns and out["mpnn_llr"].notna().any():   # ek kanıt (zs_rank ve varsayılan sıra değişmez)
        out["zs4_score"], out["zs4_rank"] = structmodel.zs4_columns(out)
        info["zs4_nan_rows"] = int(out["zs4_score"].isna().sum())
    for kind, col in (("stab", "stab"), ("activity", "activity")):
        r = learned_score(out, kind)
        if r is None:
            out[f"skor_{col}"] = np.nan; out[f"rank_{col}"] = np.nan; info["models"][kind] = None; continue
        sc, bundle = r; out[f"skor_{col}"] = sc; out[f"rank_{col}"] = rankdata(-sc, method="average")
        info["models"][kind] = dict(featset=bundle["featset"], n_train_panels=bundle["n_train_panels"], families=bundle["families"], seeds=len(bundle["models"]), trained=bundle["trained_at"])
    return out, info
