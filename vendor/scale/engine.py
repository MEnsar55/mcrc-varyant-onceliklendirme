"""Öğrenme-eğrisi motoru: iç içe model seçimi (kümeye göre iç CV), doğrusal ve doğrusal olmayan aileler,
önceden sabitlenmiş taban çizgileri, küme düzeyinde istatistik."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.linear_model import Ridge, ElasticNet
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from .store import FEATURE_GROUPS

G = FEATURE_GROUPS
FEATSETS = {
    "F0": G["G_sub"],
    "F1": G["G_sub"] + G["G_esm2"],
    "F2": G["G_sub"] + G["G_esm2"] + G["G_esm1v"],
    "F3": G["G_sub"] + G["G_esm2"] + G["G_esm1v"] + G["G_sap"],
    "F4": G["G_sub"] + G["G_esm2"] + G["G_esm1v"] + G["G_sap"] + G["G_ctx"],
    "ZS3": ["esm2_llr", "esm1v_llr", "sap_llr"],
}
# Aile -> yapılandırmalar (küçük ızgara). Sıra = basitten karmaşığa (eşitlikte ilk seçilir).
FAMILIES = {
    "ridge": [dict(alpha=a) for a in (1000.0, 100.0, 10.0)],  # ilk = en güçlü düzenleme (N<3 geri dönüşü)
    "enet": [dict(alpha=a, l1_ratio=l) for a in (0.003, 0.03) for l in (0.3, 0.9)],
    "rf": [dict(min_samples_leaf=l, max_features=f) for l in (5, 20) for f in (0.3,)],
    "et": [dict(min_samples_leaf=l, max_features=f) for l in (5, 20) for f in (0.3,)],
    "hgb": [dict(max_depth=3, learning_rate=0.05, max_iter=120, min_samples_leaf=20),
            dict(max_depth=5, learning_rate=0.05, max_iter=120, min_samples_leaf=40)],
    "mlp": [dict(h=(32,), alpha=1e-2), dict(h=(64, 32), alpha=1e-1)],
}
BASELINES = ["zs_saprot", "zs_esm2", "zs_esm1v", "zs_rank", "blosum", "random"]


def make_model(fam, cfg, seed=0):
    if fam == "ridge":
        return make_pipeline(StandardScaler(), Ridge(**cfg))
    if fam == "enet":
        return make_pipeline(StandardScaler(), ElasticNet(**cfg, max_iter=2000))
    if fam == "rf":
        return RandomForestRegressor(n_estimators=80, n_jobs=1, random_state=seed, **cfg)
    if fam == "et":
        return ExtraTreesRegressor(n_estimators=80, n_jobs=1, random_state=seed, **cfg)
    if fam == "hgb":
        return HistGradientBoostingRegressor(random_state=seed, early_stopping=False, **cfg)
    if fam == "mlp":
        return make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=cfg["h"], alpha=cfg["alpha"], max_iter=150, random_state=seed))
    raise ValueError(fam)


def fit_model(fam, cfg, X, y, w, seed=0):
    m = make_model(fam, cfg, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if fam == "mlp":  # sklearn MLP ağırlık desteklemez: ağırlıksız eğitilir (protokolde not)
            m.fit(X, y)
        elif fam in ("ridge", "enet"):
            m.fit(X, y, **{m.steps[-1][0] + "__sample_weight": w})
        else:
            m.fit(X, y, sample_weight=w)
    return m


def panel_rho(pred, y, const_zero=True):
    if len(y) < 3:
        return np.nan
    if np.ptp(pred) == 0:
        return 0.0 if const_zero else np.nan  # sabit tahmin = bilgi yok (protokol v1.1 madde 3)
    return spearmanr(pred, y)[0]


def weights(panel_of_row, cluster_of_row):
    """1/(panel satır sayısı) x 1/(kümedeki panel sayısı); toplamı satır sayısına ölçeklenir."""
    pr = pd.Series(panel_of_row)
    n_p = pr.map(pr.value_counts()).values.astype(float)
    cl = pd.Series(cluster_of_row)
    pan_per_cl = pd.DataFrame({"p": panel_of_row, "c": cluster_of_row}).drop_duplicates().groupby("c").p.nunique()
    n_c = cl.map(pan_per_cl).values.astype(float)
    w = 1.0 / n_p / n_c
    return w * len(w) / w.sum()


def inner_select(X, y, pan, clu, mask, seed, fams):
    """Kümeye göre 3 katlı iç CV. Eğitim tarafı mask (m sınırı) ile kısıtlı, DEĞERLENDİRME tarafı tüm varyantlar.
    Dönüş: ({aile: (cfg, iç_skor)}, seçim_yapılabildi)."""
    uc = np.unique(clu)
    if len(uc) < 3:  # protokol v1.1 madde 2
        return {f: (FAMILIES[f][0], np.nan) for f in fams}, False
    rng = np.random.default_rng(seed + 77)
    perm = rng.permutation(uc); folds = [perm[i::3] for i in range(3)]
    out = {}
    for f in fams:
        best_cfg, best = FAMILIES[f][0], -9.0
        for cfg in FAMILIES[f]:
            sc = []
            for fo in folds:
                te = np.isin(clu, fo); tr = mask & ~te
                if tr.sum() < 5: continue
                m = fit_model(f, cfg, X[tr], y[tr], weights(pan[tr], clu[tr]), seed)
                pr = m.predict(X[te])
                for p in np.unique(pan[te]):
                    k = pan[te] == p
                    r = panel_rho(pr[k], y[te][k])
                    if not np.isnan(r): sc.append(r)
            s = float(np.mean(sc)) if sc else np.nan
            if not np.isnan(s) and s > best + 1e-12:
                best_cfg, best = cfg, s
        out[f] = (best_cfg, best if best > -9 else np.nan)
    return out, True


def _random_rho(yt, seed, n=50):
    r = np.random.default_rng(seed)
    return float(np.nanmean([spearmanr(r.normal(size=len(yt)), yt)[0] for _ in range(n)]))


def run_task(spec, D):
    """spec: exp, rep, fold, N, m_by_source, m_label, draw, featset, test_panels, train_panels, seed, fams."""
    rng = np.random.default_rng(spec["seed"])
    X_all, y_all = D["X"][spec["featset"]], D["y"]
    pool = spec["train_panels"]
    clusters = sorted({c for _, c, _ in pool})
    N = spec["N"]
    keep = set(rng.choice(clusters, N, replace=False).tolist()) if (N is not None and N < len(clusters)) else set(clusters)
    test_c = {c for _, c, _ in spec["test_panels"]}
    assert not (keep & test_c), "küme sızıntısı"
    rows, pan, clu, mask = [], [], [], []
    for pid, c, src in pool:
        if c not in keep: continue
        idx = D["rows_by_panel"][pid]
        cap = spec["m_by_source"].get(src)
        mk = np.ones(len(idx), bool)
        if cap is not None and len(idx) > cap:
            mk[:] = False; mk[rng.choice(len(idx), cap, replace=False)] = True
        rows.append(idx); pan += [pid] * len(idx); clu += [c] * len(idx); mask.append(mk)
    if not rows:
        return []
    rows = np.concatenate(rows); pan = np.array(pan); clu = np.array(clu); mask = np.concatenate(mask)
    X, y = X_all[rows], y_all[rows]
    fams = spec["fams"]
    sel, selection = inner_select(X, y, pan, clu, mask, spec["seed"], fams)
    Xtr, ytr = X[mask], y[mask]
    w = weights(pan[mask], clu[mask])
    models = {f: fit_model(f, sel[f][0], Xtr, ytr, w, spec["seed"]) for f in fams}
    scores = {f: sel[f][1] for f in fams}
    if not selection or all(np.isnan(v) for v in scores.values()):
        auto_f = "ridge" if "ridge" in fams else fams[0]
    else:
        auto_f = max(fams, key=lambda f: -9 if np.isnan(scores[f]) else scores[f])
    out = []
    n_cl, n_rows = len(keep), int(mask.sum())
    for pid, c, src in spec["test_panels"]:
        idx = D["rows_by_panel"][pid]
        yt, Xt = y_all[idx], X_all[idx]
        res = {f: panel_rho(models[f].predict(Xt), yt) for f in fams}
        res["auto"] = res[auto_f]
        for b in BASELINES:
            res[b] = _random_rho(yt, spec["seed"] + len(pid)) if b == "random" else panel_rho(D["base"][b][idx], yt, const_zero=False)
        for mdl, r in res.items():
            out.append(dict(exp=spec["exp"], rep=spec["rep"], fold=spec["fold"], N=n_cl, N_req=spec["N"] if spec["N"] is not None else -1,
                            m=spec["m_label"], draw=spec["draw"], featset=spec["featset"], model=mdl, panel=pid, cluster=c, rho=r,
                            n_train_rows=n_rows, auto_family=auto_f, selection=selection,
                            inner_score=scores.get(auto_f if mdl == "auto" else mdl, np.nan)))
    return out
