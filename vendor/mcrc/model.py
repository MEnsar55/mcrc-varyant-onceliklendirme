"""Küçük öğrenen model: Ridge, hedef = panel içi yüzdelik sıra, ağırlık = 1/panel_n."""
import numpy as np
from scipy.stats import rankdata, spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler


def rank_target(y):
    return (rankdata(y) - 0.5) / len(y)


def stack(panels, idx):
    X = np.vstack([panels[i]["X"] for i in idx])
    t = np.concatenate([rank_target(panels[i]["y"]) for i in idx])
    w = np.concatenate([np.full(len(panels[i]["y"]), 1.0 / len(panels[i]["y"])) for i in idx])
    return X, t, w


def fit(panels, idx, alpha=10.0):
    X, t, w = stack(panels, idx)
    sc = StandardScaler().fit(X)
    m = Ridge(alpha=alpha).fit(sc.transform(X), t, sample_weight=w * len(w) / w.sum())
    return sc, m


def predict(model, X):
    sc, m = model
    return m.predict(sc.transform(X))


def panel_rho(panels, scorer):
    """scorer(panel_index) -> tahmin vektörü. Dönüş: panel başına Spearman."""
    out = []
    for i, p in enumerate(panels):
        s = scorer(i)
        out.append(spearmanr(s, p["y"])[0])
    return np.array(out)
