"""Son modelleri eğitir ve D:\\ISEF2\\mcrc_tool\\models\\ altına kaydeder (ölçek çalışmasıyla aynı eğitim mantığı: t1_collect.run_task_preds / k6_stab_arm).
Kullanım:  python train_final.py stab        (yalnız ProteinGym Stability panelleri, F4; protokol v6.1)
           python train_final.py activity   (EnzyArena kcat/kcat-Km + MKcat + ProteinGym<=500, F5; protokol v6.0 öğrenen kol)
Test paneli yoktur; her model 3 tohumla eğitilir."""
import os, sys, json, time, pickle, zlib, datetime
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, r"D:\ISEF2\mcrc_scale\scripts"); sys.path.insert(0, r"D:\ISEF2\mcrc_scale\src")
import numpy as np, pandas as pd, joblib
from joblib import Parallel, delayed
import r1_run as R
from r4_run import prepare4
import scale.engine as E
from scale.engine import inner_select, fit_model, weights
from scale.common import OUT

MODELS = r"D:\ISEF2\mcrc_tool\models"; os.makedirs(MODELS, exist_ok=True)
GM = ["m_d_act", "m_d_bind", "m_d_site", "m_has_act", "m_has_bind", "m_rsa", "m_dq", "m_esp_site", "m_esp_local"]
E.FEATSETS["F5"] = E.FEATSETS["F4"] + GM


def seed(*a): return zlib.crc32(repr(a).encode()) % (2**31)


def fit_one(D, train_panels, featset, sd, cap):
    """run_task_preds'in eğitim kısmı (test yok)."""
    rng = np.random.default_rng(sd); X_all, y_all = D["X"][featset], D["y"]
    rows, pan, clu, mask = [], [], [], []
    for pid, c, src in train_panels:
        idx = D["rows_by_panel"][pid]; mk = np.ones(len(idx), bool); cp = cap.get(src)
        if cp is not None and len(idx) > cp:
            mk[:] = False; mk[rng.choice(len(idx), cp, replace=False)] = True
        rows.append(idx); pan += [pid] * len(idx); clu += [c] * len(idx); mask.append(mk)
    rows = np.concatenate(rows); pan = np.array(pan); clu = np.array(clu); mask = np.concatenate(mask)
    X, y = X_all[rows], y_all[rows]; fams = R.FAMS
    sel, selection = inner_select(X, y, pan, clu, mask, sd, fams)
    w = weights(pan[mask], clu[mask]); models = {f: fit_model(f, sel[f][0], X[mask], y[mask], w, sd) for f in fams}
    sc = {f: sel[f][1] for f in fams}
    auto_f = max(fams, key=lambda f: -9 if np.isnan(sc[f]) else sc[f]) if selection else "ridge"
    return models[auto_f], auto_f


def main(kind):
    t0 = time.time()
    if kind == "stab":
        pg = pickle.load(open(OUT + r"\store_pgfull.pkl", "rb")); pg["source"] = "PG"
        D, meta = prepare4(pg, json.load(open(OUT + r"\clusters_pg.json")), lambda s, w: "PG_" + w, fs=("F4",))
        train = [(p, r.cluster, r.source) for p, r in meta.iterrows() if r.source == "PG" and r.pg_type == "Stability"]; fs = "F4"; cap = {"PG": 500}
    else:
        ea = pickle.load(open(OUT + r"\store_ea.pkl", "rb")); mk = pickle.load(open(OUT + r"\store_mk.pkl", "rb")); pg = pickle.load(open(OUT + r"\store_pgfull.pkl", "rb")); pg["source"] = "PG"
        for s_, name in ((ea, "ea"), (mk, "mk"), (pg, "pg")):
            m = pickle.load(open(OUT + rf"\mech\mech_{name}.pkl", "rb")); assert (m.panel_id.values == s_.reset_index(drop=True).panel_id.values).all()
            for c in GM: s_[c] = m[c].values
        store = pd.concat([ea, mk, pg], ignore_index=True)
        cl = json.load(open(OUT + r"\clusters_xt.json"))
        D, meta = prepare4(store, cl, lambda s, w: ("PG_" + w) if s == "PG" else w, fs=("F5",))
        train = [(p, r.cluster, r.source) for p, r in meta.iterrows() if (r.source in ("MK", "PG")) or (r.source == "EA" and r.endpoint in ("kcat", "kcat/Km"))]; fs = "F5"; cap = {"PG": 500}
    print(kind, "eğitim paneli:", len(train), "küme:", len({c for _, c, _ in train}), flush=True)
    tag = "MCRC_stab" if kind == "stab" else ("final", kind)  # kararlılık: k6_stab_arm.py ile aynı tohumlar (mühürlü liste yeniden üretilebilsin)
    res = Parallel(n_jobs=3)(delayed(fit_one)(D, train, fs, seed(tag, i) if kind == "stab" else seed("final", kind, i), cap) for i in range(3))
    bundle = dict(features=E.FEATSETS[fs], featset=fs, models=[m for m, _ in res], families=[f for _, f in res], n_train_panels=len(train),
                  n_train_clusters=len({c for _, c, _ in train}), trained_at=datetime.datetime.now().isoformat(timespec="seconds"), kind=kind)
    f = os.path.join(MODELS, {"stab": "stab_F4.joblib", "activity": "activity_F5.joblib"}[kind]); joblib.dump(bundle, f)
    print("kaydedildi", f, bundle["families"], round(time.time() - t0), "sn", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
