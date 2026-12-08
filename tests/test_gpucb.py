"""gpucb (DENEYSEL GP-UCB ikinci tur stratejisi): saf işlev, gömme dosyası, round2 entegrasyonu, API, CLI, arayüz metinleri, sızıntı testleri.
Ağır doğrulama (v7 betikleriyle BİREBİR seçim eşleşmesi, ProteinGym panelleri) `--runslow` ile çalışır (sınıf: TestValidationVsV7).
Gerçek (MCR-C) gömme dosyası varsa duman testi de yavaş sınıftadır. Hiçbir test GPU/ESM çalıştırmaz."""
import ast
import inspect
import json
import os
import re

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import cdist, pdist

from mcrc_tool import _paths, gpucb, round2, schemas

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MCRC_NPZ = r"D:\ISEF2\mcrc_scale\out\embed\mcrc_pca16.npz"


# ---------------------------------------------------------------- yardımcılar
def make_panel(n=60, d=5, seed=0):
    rng = np.random.default_rng(seed)
    return rng.normal(size=n), rng.normal(size=(n, d))


def naive_ucb(z0, E, meas, y):
    """BAĞIMSIZ (açık matris tersi, tam çekirdek matrisi) GP-UCB: gpucb.posterior ile aynı protokol formülü, farklı kod yolu."""
    ell = np.median(pdist(E))
    yy = np.clip((y - y.mean()) / y.std(), -2, 2) if y.std() > 0 else np.zeros_like(y)
    m0 = 0.3 * z0
    K = np.exp(-cdist(E, E, "sqeuclidean") / (2 * ell ** 2))
    Kmm = K[np.ix_(meas, meas)] + 0.5 * np.eye(len(meas))
    Kxm = K[:, meas]
    inv = np.linalg.inv(Kmm)
    mu = m0 + Kxm @ inv @ (yy - m0[meas])
    var = 1.0 - np.einsum("ij,jk,ik->i", Kxm, inv, Kxm)
    return mu + 1.0 * np.sqrt(np.maximum(var, 0.0))


def make_variants(n_pos=40, per_pos=4, seed=0):
    rng = np.random.default_rng(seed)
    aa = "CDEFGHIKLMNPQRSTVWY"
    rows = [dict(variant=f"A{p}{aa[k]}", position=p, plddt=90.0, flags="") for p in range(1, n_pos + 1) for k in range(per_pos)]
    df = pd.DataFrame(rows)
    score = rng.permutation(len(df)).astype(float)
    df["skor_zs_rank"] = score
    df["rank_zs_rank"] = (-score).argsort().argsort() + 1.0
    return df


def write_npz(path, variants, d=8, seed=1, drop=()):
    rng = np.random.default_rng(seed)
    names = [v for v in variants["variant"] if v not in set(drop)]
    np.savez(path, variants=np.array(names), Z=rng.normal(size=(len(names), d)).astype(np.float32))
    return path


def raw(rows, batch="1"):
    """rows: [(variant, value, control)] -> measurements.load_measurements biçimi."""
    return pd.DataFrame([dict(variant=v, value=x, replicate=1, batch=batch, arm="", control=c) for v, x, c in rows])


@pytest.fixture
def setup(tmp_path):
    v = make_variants()
    emb = write_npz(str(tmp_path / "emb.npz"), v)
    return v, emb


def run(v, emb, measured, **kw):
    kw.setdefault("experimental", True)
    kw.setdefault("n", 8)
    return round2.next_round(v, None, strategy="gpucb", raw_measurements=raw(measured), embedding=emb, **kw)


def picks(v, k, seed=3):
    return v.sample(n=k, random_state=seed)["variant"].tolist()


# ---------------------------------------------------------------- 1 protokol sabitleri ve saf işlevler
def test_protocol_constants_are_fixed():
    assert (gpucb.MEAN_W, gpucb.SIGNAL, gpucb.NOISE, gpucb.BETA, gpucb.LABEL_CLIP) == (0.3, 1.0, 0.5, 1.0, 2.0)   # v7.2 bölüm 3, v7.3 bölüm 1
    assert gpucb.MIN_LABELS == 2 and "gpucb" in round2.STRATEGIES and round2.DEFAULT_N == 8
    assert "gpucb" in round2.EXPERIMENTAL_STRATEGIES


def test_standardize_labels_matches_protocol_v73():
    assert np.allclose(gpucb.standardize_labels([3.0, 5.0]), [-1.0, 1.0])               # M = 2: r' = ±1 (v7.3)
    assert np.array_equal(gpucb.standardize_labels([4.0, 4.0, 4.0]), np.zeros(3))      # sd = 0 -> 0
    y = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 100.0])
    s = gpucb.standardize_labels(y)
    assert (y[-1] - y.mean()) / y.std() > 2 and s.max() == 2.0 and np.allclose(s[:-1], np.clip((y[:-1] - y.mean()) / y.std(), -2, 2))     # nüfus sd (ddof=0), ±2 kırpma
    assert np.allclose(gpucb.standardize_labels(10 * y + 7), s)                          # ölçek/kaydırma değişmez


def test_zscore_population_sd_and_flat():
    a = np.array([1.0, 2.0, 3.0, 10.0])
    assert np.allclose(gpucb.zscore(a), (a - a.mean()) / a.std())
    assert np.array_equal(gpucb.zscore([2, 2, 2]), np.zeros(3))


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_gp_ucb_matches_independent_implementation(seed):
    z0, E = make_panel(80, 6, seed)
    rng = np.random.default_rng(seed + 10)
    meas = rng.choice(80, 7, replace=False)
    y = rng.normal(5, 3, size=7)
    got = gpucb.score_candidates(z0, E, meas, y)["score"]
    assert np.allclose(got, naive_ucb(z0, E, meas, y), atol=1e-10)


def test_no_measurements_returns_ready_score_and_two_labels_ok():
    z0, E = make_panel()
    r = gpucb.score_candidates(z0, E, [], [])
    assert np.array_equal(r["score"], z0)
    r2 = gpucb.score_candidates(z0, E, [3, 9], [1.0, 2.0])
    assert np.isfinite(r2["score"]).all() and (r2["sd"] >= 0).all()


def test_length_scale_exact_and_subsampled(monkeypatch):
    _, E = make_panel(50, 4)
    ell, sub = gpucb.length_scale(E)
    assert ell == float(np.median(pdist(E))) and sub is False                                 # v7 Panel ile aynı (tam)
    assert gpucb.length_scale(E[:1]) == (1.0, False)                                          # tek aday: v7 varsayılanı
    monkeypatch.setattr(gpucb, "ELL_EXACT_MAX", 20)
    a = gpucb.length_scale(E)
    assert a[1] is True and a == gpucb.length_scale(E) and a[0] > 0                           # belirli (sabit tohum)


def test_ranking_excludes_measured_and_ineligible_and_is_deterministic():
    z0, E = make_panel(40, 4)
    meas = [0, 1, 2]
    y = [1.0, 3.0, 2.0]
    elig = np.ones(40, bool)
    elig[[5, 6]] = False
    order, sc, _ = gpucb.rank_candidates(z0, E, meas, y, eligible=elig, tiebreak=gpucb.tiebreak_jitter(40, 7))
    assert not set(order.tolist()) & {0, 1, 2, 5, 6} and len(order) == 35
    assert np.array_equal(order, gpucb.rank_candidates(z0, E, meas, y, eligible=elig, tiebreak=gpucb.tiebreak_jitter(40, 7))[0])
    top = gpucb.select_next(z0, E, meas, y, 5, tiebreak=gpucb.tiebreak_jitter(40, 7), eligible=elig)
    assert np.array_equal(top, order[:5])


def test_tiebreak_only_affects_exact_ties():
    z0 = np.zeros(10)
    E = np.zeros((10, 2))
    a = gpucb.select_next(z0, E, [], [], 3, tiebreak=gpucb.tiebreak_jitter(10, 1))        # tam eşitlikte seçim tohumla belirlenir (v7 davranışı), aynı tohum aynı seçim
    assert np.array_equal(a, gpucb.select_next(z0, E, [], [], 3, tiebreak=gpucb.tiebreak_jitter(10, 1)))
    z0b, Eb = make_panel(30, 3)
    assert np.array_equal(gpucb.select_next(z0b, Eb, [], [], 5, tiebreak=gpucb.tiebreak_jitter(30, 1)),
                          gpucb.select_next(z0b, Eb, [], [], 5, tiebreak=gpucb.tiebreak_jitter(30, 99)))   # eşitlik yoksa tohum etkisiz


@pytest.mark.parametrize("kw", [
    dict(z0=np.zeros(5), E=np.zeros((4, 2)), measured_idx=[0], measured_y=[1.0]),                    # n uyuşmuyor
    dict(z0=np.array([np.nan] * 5), E=np.zeros((5, 2)), measured_idx=[0], measured_y=[1.0]),         # NaN z0
    dict(z0=np.zeros(5), E=np.full((5, 2), np.inf), measured_idx=[0], measured_y=[1.0]),             # inf E
    dict(z0=np.zeros(5), E=np.zeros((5, 2)), measured_idx=[0, 1], measured_y=[1.0]),                 # uzunluk
    dict(z0=np.zeros(5), E=np.zeros((5, 2)), measured_idx=[0, 0], measured_y=[1.0, 2.0]),            # yinelenen indeks
    dict(z0=np.zeros(5), E=np.zeros((5, 2)), measured_idx=[0, 9], measured_y=[1.0, 2.0]),            # aralık dışı
    dict(z0=np.zeros(5), E=np.zeros((5, 2)), measured_idx=[0, 1], measured_y=[1.0, np.nan]),         # NaN etiket
    dict(z0=np.zeros(5), E=np.zeros((5, 2)), measured_idx=[0.5, 1], measured_y=[1.0, 2.0]),          # tamsayı olmayan indeks
])
def test_pure_function_input_validation(kw):
    with pytest.raises(gpucb.GpucbError) as e:
        gpucb.score_candidates(**kw)
    assert e.value.status == 400 and e.value.code == "GECERSIZ_PARAMETRE" and str(e.value)


def test_no_full_label_vector_in_any_public_signature():
    """Yapısal sızıntı koruması: modüldeki hiçbir işlev tüm adayların etiketini almaz; etiket yalnız (measured_idx, measured_y) ile gelir."""
    funcs = [gpucb.score_candidates, gpucb.rank_candidates, gpucb.select_next, gpucb.posterior]
    for f in funcs:
        names = set(inspect.signature(f).parameters)
        assert not names & {"y", "y_all", "y_full", "labels", "rl", "labels_all"}, (f.__name__, names)
    tree = ast.parse(inspect.getsource(gpucb))
    attrs = {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
    assert not attrs & {"read_csv", "read_pickle", "read_excel"}                    # modül ölçüm/etiket dosyası okumaz
    assert "measured_y" in inspect.signature(gpucb.rank_candidates).parameters


def test_garbage_unmeasured_labels_cannot_change_pure_selection():
    """Tam uzunlukta etiket vektörü yalnız çağıran tarafta; modüle yalnız y[meas] gider. Ölçülmemişleri çöple değiştirmek seçimi DEĞİŞTİRMEZ,
    ölçülmüşleri değiştirmek DEĞİŞTİRİR (testin duyarlılığı)."""
    z0, E = make_panel(120, 6, 4)
    y_true = np.random.default_rng(5).normal(size=120)
    jit = gpucb.tiebreak_jitter(120, 11)

    def loop(label_vector):
        meas = np.array([], dtype=int)
        for m in (2, 8, 8):
            y = label_vector[meas] if len(meas) else np.array([])
            order = gpucb.rank_candidates(z0, E, meas, y, tiebreak=jit)[0]
            meas = np.concatenate([meas, order[:m]])
        return meas

    base = loop(y_true)
    for garbage in (np.full(120, np.nan), np.full(120, np.inf), np.random.default_rng(6).normal(size=120) * 1e9):
        g = garbage.copy()
        g[base] = y_true[base]                                  # ölçülmüşler gerçek, ölçülmemişler çöp
        assert np.array_equal(loop(g), base)
    g2 = y_true.copy()
    g2[base] = np.random.default_rng(7).normal(size=len(base)) * 100
    assert not np.array_equal(loop(g2), base)


# ---------------------------------------------------------------- 2 gömme dosyası
def test_embedding_missing_gives_clear_409_with_instructions(tmp_path):
    with pytest.raises(gpucb.GpucbError) as e:
        gpucb.load_embedding(str(tmp_path / "yok.npz"))
    assert e.value.status == 409 and e.value.code == "GOMME_YOK"
    assert "make_embeddings.py" in str(e.value) and "MCRC_EMBED_PATH" in str(e.value) and "yok.npz" in str(e.value)
    ok, reason = gpucb.embedding_status(str(tmp_path / "yok.npz"))
    assert ok is False and "make_embeddings.py" in reason


def test_embedding_path_from_paths_module_and_env(monkeypatch, tmp_path):
    monkeypatch.setattr(_paths, "EMBED_PATH", str(tmp_path / "x.npz"))
    assert gpucb.embedding_path() == str(tmp_path / "x.npz")
    assert gpucb.embedding_path("baska.npz") == "baska.npz"
    assert os.path.basename(_paths.EMBED_PATH) and _paths.SCALE_ROOT in os.path.join(_paths.SCALE_ROOT, "x")


@pytest.mark.parametrize("make", ["wrong_keys", "nan", "dup", "len_mismatch", "pickle_object", "not_npz", "bad_dims"])
def test_embedding_invalid_files_are_rejected(tmp_path, make):
    p = str(tmp_path / "bad.npz")
    names = np.array(["A1C", "A1D", "A1E"])
    if make == "wrong_keys":
        np.savez(p, names=names, Z=np.zeros((3, 2)))
    elif make == "nan":
        np.savez(p, variants=names, Z=np.array([[0, 0], [np.nan, 1], [1, 1.0]]))
    elif make == "dup":
        np.savez(p, variants=np.array(["A1C", "A1C", "A1E"]), Z=np.zeros((3, 2)))
    elif make == "len_mismatch":
        np.savez(p, variants=names, Z=np.zeros((2, 2)))
    elif make == "pickle_object":
        np.savez(p, variants=np.array(["A1C", {"x": 1}, "A1E"], dtype=object), Z=np.zeros((3, 2)))      # allow_pickle=False ile reddedilir
    elif make == "not_npz":
        open(p, "wb").write(b"bu bir npz degil")
    else:
        np.savez(p, variants=names, Z=np.zeros(3))
    with pytest.raises(gpucb.GpucbError) as e:
        gpucb.load_embedding(p)
    assert e.value.status == 409 and e.value.code == "GOMME_GECERSIZ"


def test_embedding_loads_and_is_cached(tmp_path):
    v = make_variants()
    p = write_npz(str(tmp_path / "e.npz"), v)
    a = gpucb.load_embedding(p)
    assert a["n"] == len(v) and a["dim"] == 8 and a["Z"].dtype == np.float64 and len(a["sha256"]) == 64
    assert gpucb.load_embedding(p) is a                                  # önbellek (yol + mtime + boyut)


def test_embedding_real_mcrc_file_matches_make_embeddings_variant_names():
    """tools/make_embeddings.py'nin varyant adı üretimi, v7'nin ürettiği gerçek MCR-C gömme dosyasının adlarıyla BİREBİR aynı olmalı (GPU'suz kontrol)."""
    if not os.path.isfile(MCRC_NPZ):
        pytest.skip("MCR-C gömme dosyası yok")
    seq_cache = os.path.join(_paths.CACHE_DIR, "uniprot_A9WIU3.json")
    if not os.path.isfile(seq_cache):
        pytest.skip("UniProt önbelleği yok")
    import sys
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import make_embeddings as me
    from mcrc_tool import features
    full = features.fetch_uniprot_sequence("A9WIU3")
    names, seqs = me.build_variants(me.domain_sequence(full, 550, 1219), 550)
    with np.load(MCRC_NPZ, allow_pickle=False) as z:
        assert names == z["variants"].tolist() and z["Z"].shape == (len(names), 16)
    assert len(names) == 12730 and all(len(s) == 670 for s in seqs[:50])


# ---------------------------------------------------------------- 3 round2 entegrasyonu
def test_gpucb_requires_experimental_flag_and_measurements(setup):
    v, emb = setup
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(v, None, strategy="gpucb", raw_measurements=raw([]), embedding=emb)
    assert e.value.code == "DENEYSEL_GEREKLI" and e.value.status == 400 and gpucb.EVIDENCE_TEXT in str(e.value)
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(v, None, strategy="gpucb", experimental=True, embedding=emb)           # ham ölçüm hiç verilmedi
    assert e.value.code == "OLCUM_YOK" and e.value.status == 409


def test_gpucb_needs_at_least_two_labels(setup):
    v, emb = setup
    p = picks(v, 3)
    for rows in ([], [(p[0], 1.0, "")], [(p[0], 1.0, ""), (p[0], 2.0, "")],              # aynı varyantın iki replikatı = 1 varyant
                 [(p[0], 1.0, ""), (p[1], 2.0, "pos")], [("WT", 1.0, "wt"), (p[0], 1.0, ""), ("Z9Z", 2.0, "")]):   # kontrol/WT/tablo dışı etiket sayılmaz
        with pytest.raises(round2.Round2Error) as e:
            run(v, emb, rows)
        assert e.value.code == "OLCUM_YETERSIZ" and e.value.status == 409 and "en az 2" in str(e.value)
    res = run(v, emb, [(p[0], 1.0, ""), (p[1], 2.0, "")])                                  # tam 2 ölçüm yeter
    assert res["gpucb"]["n_labels"] == 2 and len(res["rows"]) == 8


def test_gpucb_excludes_measured_safety_filter_user_exclusions_and_respects_cap(setup):
    v, emb = setup
    p = picks(v, 4)
    v = v.copy()
    best = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, "")], n=12)["rows"]
    near, excl = best[0]["variant"], best[1]["variant"]
    v.loc[v.variant == near, "flags"] = "NEAR_SITE;EXCLUDED;"
    v.loc[v.variant == excl, "flags"] = "EXCLUDED;"
    pos3 = best[2]["position"]
    res = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 2.0, "pos")], n=60, exclude_positions=[pos3], exclude_variants=[best[3]["variant"].lower()])
    got = {r["variant"] for r in res["rows"]}
    assert not got & {p[0], p[1], p[2], near, excl, best[3]["variant"]} and pos3 not in {r["position"] for r in res["rows"]}
    ex = res["excluded"]
    assert ex["measured"] == 3 and ex["safety_filter"] == 1 and ex["excluded_in_job"] == 1 and ex["excluded_by_user"] >= 2 and ex["no_embedding"] == 0
    capped = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, "")], n=200, max_per_position=1)
    assert pd.Series([r["position"] for r in capped["rows"]]).value_counts().max() == 1 and capped["params"]["max_per_position"] == 1
    assert res["params"]["max_per_position"] is None                                       # v7 simülasyonunda konum sınırı yoktu
    assert any(w["code"] == "FEWER_THAN_REQUESTED" for w in capped["warnings"])


def test_gpucb_rows_warnings_and_evidence_text_verbatim(setup):
    v, emb = setup
    p = picks(v, 5)
    res = run(v, emb, [(p[0], 1.0, ""), (p[1], 2.0, ""), (p[2], 1.5, "neg"), ("WT", 1.0, "wt"), ("EV", 0.0, "empty")])
    assert res["strategy"] == "gpucb" and res["experimental"] is True and all(r["arm"] == "round2_gpucb" for r in res["rows"])
    assert res["interpret_blocked"] is False
    w = {x["code"]: x for x in res["warnings"]}
    assert w["GPUCB_EXPERIMENTAL"]["level"] == "critical" and gpucb.EVIDENCE_TEXT in w["GPUCB_EXPERIMENTAL"]["message"]
    for must in ("KARARLILIK", "ΔH₂₆ +2,48, GA +1,56…+3,45", "AKTİVİTE deneylerinde gösterilemedi (−0,21, GA −0,81…+0,36)",
                 "EnzyArena'da (panel çok küçük) hazır skoru neredeyse hiç değiştirmedi", "(S) artmadı"):
        assert must in w["GPUCB_EXPERIMENTAL"]["message"]
    assert "STATIC_BASELINE" not in w and "GPUCB_LABELS" in w and "GPUCB_CONTROLS_NOT_USED" in w
    assert res["gpucb"]["n_labels"] == 2 and res["gpucb"]["controls_not_used"] == 1                  # yalnız kontrol olmayan varyantlar etiket
    assert res["gpucb"]["hyperparameters"]["beta"] == 1.0 and res["gpucb"]["evidence"] == gpucb.EVIDENCE_TEXT
    assert len(res["gpucb"]["embedding_sha256"]) == 64 and res["n_measured_used"] == 3             # kontrol varyantı da "ölçülen" (dışlanır)
    scores = [r["score"] for r in res["rows"]]
    assert scores == sorted(scores, reverse=True) and res["rows"][0]["order"] == 1
    assert "DENEYSEL gpucb" in res["rows"][0]["reason"]
    json.dumps(res, allow_nan=False)


def test_gpucb_selection_independent_of_row_order_and_replicates_are_averaged(setup):
    v, emb = setup
    p = picks(v, 4)
    rows = [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 2.0, "")]
    a = run(v, emb, rows, n=15)
    b = run(v.sample(frac=1, random_state=3).reset_index(drop=True), emb, list(reversed(rows)), n=15)       # tablo ve ölçüm satır sırası farklı
    assert [r["variant"] for r in a["rows"]] == [r["variant"] for r in b["rows"]] and a["list_sha256"] == b["list_sha256"]
    c = run(v, emb, [(p[0], 1.0, ""), (p[0], 3.0, ""), (p[1], 5.0, "")], n=15)           # p0 replikatları ortalanır -> 2.0
    d = run(v, emb, [(p[0], 2.0, ""), (p[1], 5.0, "")], n=15)
    assert [r["variant"] for r in c["rows"]] == [r["variant"] for r in d["rows"]]


def test_gpucb_matches_pure_function_on_table_panel(setup):
    """next_round'un seçimi, aynı veriye saf işlev uygulanarak elle üretilenle aynı (ad sırasıyla panel, z0 = skor z-puanı)."""
    v, emb = setup
    p = picks(v, 6)
    rows = [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 2.0, ""), (p[3], 0.5, "")]
    res = run(v, emb, rows, n=10, seed=5)
    panel = v.sort_values("variant").reset_index(drop=True)
    E = gpucb.load_embedding(emb)
    Z = E["Z"][[E["index"][x] for x in panel["variant"]]]
    z0 = gpucb.zscore(panel["skor_zs_rank"].values)
    idx = [panel.index[panel.variant == x][0] for x, _, _ in rows]
    order = gpucb.select_next(z0, Z, idx, [y for _, y, _ in rows], 10, tiebreak=gpucb.tiebreak_jitter(len(panel), 5))
    assert [r["variant"] for r in res["rows"]] == panel["variant"].iloc[order].tolist()


def test_gpucb_labels_change_the_list_but_not_via_unmeasured_columns(setup):
    v, emb = setup
    p = picks(v, 4)
    base = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 2.0, "")], n=20)
    flipped = run(v, emb, [(p[0], 3.0, ""), (p[1], 1.0, ""), (p[2], 2.0, "")], n=20)
    assert [r["variant"] for r in base["rows"]] != [r["variant"] for r in flipped["rows"]]        # ölçüm değerleri gerçekten kullanılıyor
    garbage = v.copy()                                       # ölçülmemişler dahil her varyant için çöp "etiket" sütunları: modül bunları görmez
    rng = np.random.default_rng(0)
    for c in ("value", "y", "y_rank", "ratio", "label", "skor_activity", "rank_activity", "skor_stab", "rank_stab"):
        garbage[c] = rng.normal(size=len(garbage)) * 1e9
    garbage.loc[::3, "y"] = np.nan
    same = run(garbage, emb, [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 2.0, "")], n=20)
    assert [r["variant"] for r in same["rows"]] == [r["variant"] for r in base["rows"]] and same["list_sha256"] == base["list_sha256"]
    ctl = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 2.0, ""), ("WT", 9e9, "wt"), ("EV", -9e9, "empty")], n=20)    # WT/EV değerleri etiket değil
    assert [r["variant"] for r in ctl["rows"]] == [r["variant"] for r in base["rows"]]


def test_gpucb_controls_values_do_not_enter_labels(setup):
    v, emb = setup
    p = picks(v, 5)
    a = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], 100.0, "pos")], n=20)
    b = run(v, emb, [(p[0], 1.0, ""), (p[1], 3.0, ""), (p[2], -100.0, "pos")], n=20)
    assert [r["variant"] for r in a["rows"]] == [r["variant"] for r in b["rows"]]


def test_gpucb_coverage_mismatch_and_partial_coverage(tmp_path):
    v = make_variants()
    p = picks(v, 4)
    other = make_variants(n_pos=40, per_pos=4).assign(variant=lambda d: "X" + d["variant"])            # başka enzim: adlar uyuşmuyor
    emb_other = write_npz(str(tmp_path / "o.npz"), other)
    with pytest.raises(round2.Round2Error) as e:
        run(v, emb_other, [(p[0], 1.0, ""), (p[1], 2.0, "")])
    assert e.value.code == "GOMME_UYUMSUZ" and e.value.status == 409 and "%0.0" in str(e.value) and "make_embeddings.py" in str(e.value)
    drop = [x for x in v["variant"] if x not in p][:10]                                                  # %6,25 eksik: kabul, dışlanır, uyarı verilir
    emb_part = write_npz(str(tmp_path / "p.npz"), v, drop=drop)
    res = run(v, emb_part, [(p[0], 1.0, ""), (p[1], 2.0, "")], n=100)
    assert res["excluded"]["no_embedding"] == 10 and not set(drop) & {r["variant"] for r in res["rows"]}
    assert any(w["code"] == "NO_EMBEDDING" for w in res["warnings"])
    drop2 = [x for x in v["variant"] if x not in p][:40]                                                 # %25 eksik: reddedilir
    with pytest.raises(round2.Round2Error) as e:
        run(v, write_npz(str(tmp_path / "q.npz"), v, drop=drop2), [(p[0], 1.0, ""), (p[1], 2.0, "")])
    assert e.value.code == "GOMME_UYUMSUZ"


def test_gpucb_missing_embedding_file_error_through_round2(tmp_path, setup):
    v, _ = setup
    p = picks(v, 3)
    with pytest.raises(round2.Round2Error) as e:
        run(v, str(tmp_path / "yok.npz"), [(p[0], 1.0, ""), (p[1], 2.0, "")])
    assert e.value.code == "GOMME_YOK" and e.value.status == 409 and "make_embeddings.py" in str(e.value)


def test_gpucb_warnings_for_batches_flat_labels_and_unusable_labels(setup):
    v, emb = setup
    p = picks(v, 5)
    two = pd.concat([raw([(p[0], 1.0, ""), (p[1], 2.0, "")], batch="1"), raw([(p[2], 3.0, "")], batch="2")], ignore_index=True)
    res = round2.next_round(v, None, strategy="gpucb", experimental=True, raw_measurements=two, embedding=emb, n=3)
    assert any(w["code"] == "BATCH_RAW_MIXED" and w["level"] == "warn" for w in res["warnings"])
    flat = run(v, emb, [(p[0], 4.0, ""), (p[1], 4.0, "")])
    assert any(w["code"] == "GPUCB_FLAT_LABELS" for w in flat["warnings"])
    dropped = run(v, emb, [(p[0], 1.0, ""), (p[1], 2.0, ""), ("Q99Z", 3.0, "")])
    assert any(w["code"] == "GPUCB_LABELS_DROPPED" for w in dropped["warnings"]) and any(w["code"] == "MEASURED_NOT_IN_TABLE" for w in dropped["warnings"])


def test_gpucb_blocked_controls_refused_and_bad_inputs(setup):
    v, emb = setup
    p = picks(v, 3)
    rows = raw([(p[0], 1.0, ""), (p[1], 2.0, "")])
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(v, None, strategy="gpucb", experimental=True, raw_measurements=rows, embedding=emb, comparison={"interpret_blocked": True})
    assert e.value.code == "YORUMLANAMAZ" and e.value.status == 409
    for bad in (dict(seed=1.5), dict(seed=-1), dict(seed=True), dict(seed="0"), dict(n=0), dict(max_per_position=0)):
        with pytest.raises(round2.Round2Error) as e:
            run(v, emb, [(p[0], 1.0, ""), (p[1], 2.0, "")], **bad)
        assert e.value.code == "GECERSIZ_PARAMETRE" and e.value.status == 400
    nan_rows = raw([(p[0], 1.0, ""), (p[1], float("nan"), "")])
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(v, None, strategy="gpucb", experimental=True, raw_measurements=nan_rows, embedding=emb)
    assert e.value.code == "OLCUM_GECERSIZ"
    with pytest.raises(round2.Round2Error) as e:
        round2.next_round(v, None, strategy="gpucb", experimental=True, raw_measurements=pd.DataFrame({"variant": [p[0]]}), embedding=emb)
    assert e.value.code == "OLCUM_GECERSIZ"


def test_static_and_hot_unchanged_by_gpucb_addition():
    v = make_variants()
    m = pd.DataFrame([dict(variant="A1C", ratio=2.0, n_rep=1, control="")])
    s = round2.next_round(v, m, n=6)
    assert s["strategy"] == "static" and "no_embedding" not in s["excluded"] and "gpucb" not in s
    assert {w["code"] for w in s["warnings"]} == {"STATIC_BASELINE"}
    h = round2.next_round(v, m, strategy="hot", experimental=True, n=6)
    assert "gpucb" not in h and any(w["code"] == "HOT_EXPERIMENTAL" for w in h["warnings"])


# ---------------------------------------------------------------- 4 API
from test_api import client, done_job, jobs_dir, synthetic_measurements, upload  # noqa: E402,F401
from test_api_extra import assert_error, assert_valid, endpoint  # noqa: E402


@pytest.fixture
def api_job(client, done_job, jobs_dir, monkeypatch, tmp_path):
    """Sahte çekirdekli iş + ona uyan rastgele gömme dosyası (yalnız test; gerçek gömme değil) + ölçümler."""
    vt = pd.read_csv(os.path.join(jobs_dir, done_job, "variants.csv"))
    emb = write_npz(str(tmp_path / "mock_emb.npz"), vt)
    monkeypatch.setattr(_paths, "EMBED_PATH", emb)
    assert upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job)).status_code == 200
    return done_job


def test_api_capabilities_list_gpucb_with_evidence(client, tmp_path, monkeypatch):
    monkeypatch.setattr(_paths, "EMBED_PATH", str(tmp_path / "yok.npz"))
    cap = client.get("/api/capabilities").get_json()
    assert_valid(cap, endpoint("GET /api/capabilities")["response"])
    r = cap["round2"]
    assert r["strategies"] == ["static", "hot", "gpucb"] and r["default"] == "static" and "gpucb" in r["experimental_strategies"]
    assert r["gpucb"]["requires_experimental"] is True and r["gpucb"]["evidence"] == gpucb.EVIDENCE_TEXT and r["gpucb"]["min_measurements"] == 2
    assert r["gpucb"]["embedding_available"] is False and "make_embeddings.py" in r["gpucb"]["embedding_reason"]


def test_api_gpucb_end_to_end_and_error_codes(client, api_job, jobs_dir):
    url = f"/api/jobs/{api_job}/round2"
    assert_error(client.post(url, json={"strategy": "gpucb"}), 400, "DENEYSEL_GEREKLI")
    r = client.post(url, json={"strategy": "gpucb", "experimental": True, "n": 5, "seed": 3})
    assert r.status_code == 200, r.get_data(as_text=True)
    body = r.get_json()
    assert_valid(body, endpoint("POST /api/jobs/<id>/round2")["response"])
    assert body["strategy"] == "gpucb" and len(body["rows"]) == 5 and body["params"]["seed"] == 3
    assert any(w["code"] == "GPUCB_EXPERIMENTAL" and w["level"] == "critical" for w in body["warnings"])
    assert client.get(url).get_json() == body
    assert client.get(f"/api/jobs/{api_job}/download/round2.csv").status_code == 200
    csv_text = open(os.path.join(jobs_dir, api_job, "round2.csv"), encoding="utf-8").read()
    assert "round2_gpucb" in csv_text and "DENEYSEL gpucb" in csv_text
    # varsayılan değişmedi
    assert client.post(url, json={}).get_json()["strategy"] == "static"


@pytest.mark.parametrize("body", [{"seed": 1.5}, {"seed": True}, {"seed": "1"}, {"seed": -1}, {"seed": 2 ** 31}, {"seed": None}, {"strategy": "gpucb2"}])
def test_api_gpucb_bad_input_is_400(client, api_job, body):
    assert_error(client.post(f"/api/jobs/{api_job}/round2", json={"strategy": "gpucb", "experimental": True, **body}), 400)


def test_api_gpucb_missing_embedding_and_mismatch_are_409(client, api_job, monkeypatch, tmp_path):
    url = f"/api/jobs/{api_job}/round2"
    monkeypatch.setattr(_paths, "EMBED_PATH", str(tmp_path / "yok.npz"))
    b = assert_error(client.post(url, json={"strategy": "gpucb", "experimental": True}), 409, "GOMME_YOK")
    assert "make_embeddings.py" in b["error"]
    other = write_npz(str(tmp_path / "other.npz"), make_variants().assign(variant=lambda d: "Z" + d["variant"]))
    monkeypatch.setattr(_paths, "EMBED_PATH", other)
    assert_error(client.post(url, json={"strategy": "gpucb", "experimental": True}), 409, "GOMME_UYUMSUZ")


def test_api_gpucb_needs_two_measurements_and_blocked_controls(client, done_job, jobs_dir, monkeypatch, tmp_path):
    vt = pd.read_csv(os.path.join(jobs_dir, done_job, "variants.csv"))
    monkeypatch.setattr(_paths, "EMBED_PATH", write_npz(str(tmp_path / "e.npz"), vt))
    url = f"/api/jobs/{done_job}/round2"
    assert_error(client.post(url, json={"strategy": "gpucb", "experimental": True}), 409, "OLCUM_YOK")
    v0 = vt["variant"].iloc[0]
    one = f"variant,value,replicate,batch,arm,control\nWT,1.0,1,1,,wt\nPOS1,2.0,1,1,,pos\nNEG1,0.05,1,1,,neg\n{v0},0.7,1,1,,\n"
    assert upload(client, f"/api/jobs/{done_job}/measurements", one).status_code == 200
    assert_error(client.post(url, json={"strategy": "gpucb", "experimental": True}), 409, "OLCUM_YETERSIZ")
    assert upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job, pos_value=0.5)).status_code == 200   # pozitif kontrol başarısız
    assert_error(client.post(url, json={"strategy": "gpucb", "experimental": True}), 409, "YORUMLANAMAZ")


def test_api_sealed_files_untouched_by_gpucb(client, api_job, jobs_dir):
    import hashlib
    client.post(f"/api/jobs/{api_job}/seal")
    jd = os.path.join(jobs_dir, api_job)
    sealed = json.load(open(os.path.join(jd, "SEAL.json"), encoding="utf-8"))["files"]
    assert client.post(f"/api/jobs/{api_job}/round2", json={"strategy": "gpucb", "experimental": True}).status_code == 200
    for name, digest in sealed.items():
        assert hashlib.sha256(open(os.path.join(jd, name), "rb").read()).hexdigest() == digest


# ---------------------------------------------------------------- 5 CLI
def test_cli_round2_gpucb(api_job, jobs_dir, capsys, tmp_path):
    from mcrc_tool import cli
    emb = _paths.EMBED_PATH
    assert cli.main(["round2", api_job, "--strategy", "gpucb", "--jobs", jobs_dir, "--n", "4", "--embedding", emb, "--seed", "2"]) == 1       # bayrak yok
    assert "deneysel" in capsys.readouterr().out
    assert cli.main(["round2", api_job, "--strategy", "gpucb", "--experimental", "--jobs", jobs_dir, "--n", "4", "--embedding", emb, "--max-per-position", "1"]) == 0
    out = capsys.readouterr().out
    assert "GPUCB_EXPERIMENTAL" in out and "KARARLILIK" in out and len(json.load(open(os.path.join(jobs_dir, api_job, "round2.json"), encoding="utf-8"))["rows"]) == 4
    assert cli.main(["round2", api_job, "--strategy", "gpucb", "--experimental", "--jobs", jobs_dir, "--embedding", str(tmp_path / "yok.npz")]) == 1
    assert "bulunamadı" in capsys.readouterr().out


# ---------------------------------------------------------------- 6 tools/make_embeddings.py (GPU'suz kısımlar)
def _me():
    import sys
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import make_embeddings as me
    return me


def test_make_embeddings_variant_names_and_guards(tmp_path, capsys):
    me = _me()
    names, seqs = me.build_variants("MKA", 10)
    assert names[:3] == ["M10A", "M10C", "M10D"] and len(names) == 3 * 19 and len(seqs) == len(names)
    assert seqs[0] == "AKA" and all(len(s) == 3 for s in seqs) and "K11K" not in names
    with pytest.raises(me.EmbedError):
        me.domain_sequence("MKA" * 400, 1, 1200)
    with pytest.raises(me.EmbedError):
        me.domain_sequence("MKAX", 1, 4)
    with pytest.raises(me.EmbedError):
        me.domain_sequence("MKA", 3, 2)
    assert me.main(["--sequence", "MKAYIAKQ", "--region", "1", "8", "--dry-run"]) == 0
    assert json.loads(capsys.readouterr().out)["n"] == 8 * 19
    exists = tmp_path / "var.npz"
    exists.write_bytes(b"x")
    assert me.main(["--sequence", "MKAYIAKQ", "--out", str(exists)]) == 1                 # var olan dosyanın üzerine yazmaz (ağır kısma geçmeden)
    assert me.main(["--sequence", "MKAYIAKQ"]) == 1                                       # --out yok
    assert me.main([]) == 1


# ---------------------------------------------------------------- 7 arayüz ve belgeler: kanıt durumu AYNEN
def _read(*parts):
    return open(os.path.join(ROOT, *parts), encoding="utf-8").read()


def test_ui_has_gpucb_option_ids_and_verbatim_evidence():
    html = _read("static", "index.html")
    assert 'value="gpucb"' in html and 'id="r2-gpucb-uyari"' in html and 'id="r2-gpucb-not"' in html and 'id="r2-hot-uyari"' in html
    assert 'value="static">static (hazır skor sırası; varsayılan)' in html
    ui = re.search(r'id="r2-gpucb-uyari"[^>]*>(.*?)</div>', html, re.S).group(1)
    assert gpucb.EVIDENCE_TEXT in ui
    assert 'strateji === "gpucb"' in _read("static", "app.js") or 'strategy === "gpucb"' in _read("static", "app.js")


def test_docs_contain_evidence_verbatim():
    for f in (os.path.join("docs", "ARAC_README.md"), "SPEC.md"):
        assert gpucb.EVIDENCE_TEXT in _read(f), f
    assert "gpucb" in _read("static", "README_TASARIM.md") and "r2-gpucb-uyari" in _read("static", "README_TASARIM.md")


def test_schema_accepts_gpucb():
    assert schemas.validate({"strategy": "gpucb", "experimental": True, "seed": 3}, schemas.ENDPOINTS["POST /api/jobs/<id>/round2"]["request"]) == []
    assert schemas.validate({"strategy": "gpucb2"}, schemas.ENDPOINTS["POST /api/jobs/<id>/round2"]["request"])


# ---------------------------------------------------------------- 8 YAVAŞ: v7 betikleriyle birebir doğrulama (--runslow)
@pytest.mark.slow
class TestValidationVsV7:
    PANELS = {"PG_A0A1I9GEU1_NEIME_Kennouche_2019"}

    @staticmethod
    def _mod():
        import sys
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import validate_gpucb_vs_v7 as v
        return v

    def _check(self, res, n):
        a = res["aggregate"]
        assert res["n_panels"] == n and not res["differences"]
        assert a["A_exact"] == a["A_set"] == a["B_exact"] == a["B_set"] == a["B_n"] == a["SH_match"] == a["SH_n"] == a["z0_pool_equal"] == n
        assert a["C_garbage_same"] == a["C_n"] == n and a["C_sensitivity_changed"] == n

    def test_four_panels_identical_selections_and_leakage(self):
        mod = self._mod()
        import pickle
        from scale.common import OUT
        pg = pickle.load(open(OUT + r"\store_pgfull.pkl", "rb"))
        types = pg.groupby("panel_id")["pg_type"].first()
        picks_ = {types[types == "Stability"].index[0], types[types == "Activity"].index[0], types[types == "Stability"].index[5], types[types == "Activity"].index[7]}
        picks_ &= set(mod._pool_tables())
        res = mod.run(picks_, write=False, log=lambda *a: None)
        self._check(res, len(picks_))
        assert len(picks_) >= 3

    def test_all_166_panels(self):
        res = self._mod().run(None, write=False, log=lambda *a: None)
        self._check(res, 166)

    @pytest.mark.skipif(not os.path.isfile(MCRC_NPZ), reason="MCR-C gömme dosyası yok")
    def test_mcrc_real_embedding_smoke(self, tmp_path):
        import sys
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import smoke_gpucb_mcrc as smoke
        out = smoke.main()
        assert out["steps"]["gpucb_calisir"]["ok"] and out["deterministic"] and out["gpucb"]["n_panel"] == 12730
