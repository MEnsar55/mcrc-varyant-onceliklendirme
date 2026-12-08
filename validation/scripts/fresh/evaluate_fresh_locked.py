"""FRESH adim 2: KILITLI degerlendirme (tek betik, hafif ortam, GPU yok).
Kilit: Plan_v10/fresh/KRITERLER_FRESH_2026-12-08.md (SHA-256 5c100c3d...). Bu betik kilidi AYNEN uygular; esik, k, iyilestirici tanimi,
havuz, beraberlik kurali, Holm ailesi, butce, tohum ve etiket sozlugu degistirilmez. Etiketler yalniz bu adimda ve BIR KEZ acilir.
Calistirma: nb_env python -I evaluate_fresh_locked.py            (gercek mod: etiketleri acar, ciktilari fresh/ altina yazar)
            FRESH_DRYRUN=1 ... evaluate_fresh_locked.py            (SENTETIK etiketlerle tesisat denemesi; etiket dosyasi ACILMAZ; fresh/work/eval_dryrun/)
TEV ciktilari DAHILI (ic kullanim); RESULTS_FRESH.md/json icinde TEV sayisi YOKTUR.
"""
import os, sys, json, math, time, zlib, hashlib, subprocess, importlib.util, traceback, datetime
sys.dont_write_bytecode = True
DRY = os.environ.get("FRESH_DRYRUN") == "1"
F = "D:/ISEF2/Plan/Plan_v10/fresh/"
OUTD = F + ("work/eval_dryrun/" if DRY else "work/eval/")
RESD = F + ("work/eval_dryrun/" if DRY else "")
os.makedirs(OUTD, exist_ok=True)
for v in ("H4_R", "H4_B"):
    assert v not in os.environ, f"{v} ortam degiskeni tanimli olmamali (kilit: DOKUNULMAZ)"
os.environ["H4_OUT"] = F + "work/"          # sim_h4 import-zamani makedirs icin; sim_h4.main() CAGRILMAZ
import numpy as np
import pandas as pd
from scipy.stats import rankdata, hypergeom, spearmanr

T0 = time.time()
LOGL = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGL.append(s)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def seed_for(tag):
    return zlib.crc32(("FRESH-2026-12-08:" + tag).encode("utf-8"))


B_BOOT = 2000
B_PERM = 10000
N_COMP = 1000

# ----------------------------------------------------------------------------- kayit / dogrulama
LOCK_SHA = "5c100c3df7b3f485e086f323030f217730aa1daf961f7f641e54583e132050d5"
SIM_SHA = "63858377d469e982fb85301ffac0aa88842c12ca38de456de286adc07d7415b8"
SCORE_SHA = {
    "scores/SHP2_FL_scores.csv": "64f228fc39609aa05f2eeb1dfd9b38f288a03d89e0c5eaf8965a530456c6bfce",
    "scores/SHP2_PTP_scores.csv": "b0de1e5df23363475bd31fb0a309de15a765133d257d82ed58dc887bb52a3e74",
    "scores/TEV_Sal25_scores_DAHILI.csv": "25b16b687995175f5b50704bee51c859ea68a0495ad617190889e17efd3693fd",
    "work/SHP2_FL_LLR_etiketsiz.csv": "b435229992b5168330ab74d2b1d1e2b4f7c40fb3eed665b6a880a29883f2b1f1",
    "work/SHP2_PTPiso_LLR_etiketsiz.csv": "81ec44ef39aee288fc588ee57d2021c67eee738c1f9068fd156e3427954ed64b",
    "work/TEV_LLR_etiketsiz_DAHILI.csv": "00e52f1d677dacdb7d80e901997e9a45243d3bc084e675914a37de5725828eb8",
}
LABEL_SHA = {
    "etiket/SHP2_FL_havuz.csv": "c936673b91d55cdd97dd82e170b0656f595840139e6aa0efb43eb6e4c8563bca",
    "etiket/SHP2_PTP_havuz.csv": "f01e141d56624c96690606cfc23de1d61e9ae45c904576f6ed8167f4de90adb8",
    "etiket/TEV_havuz_1_221.csv": "53f6ff15eab8b2f29f7fb3411b0d808cb1bc1bca26eb85543b051ea131af2471",
}
VERIFY = {}


def verify_inputs():
    VERIFY["lock_sha256"] = sha(F + "KRITERLER_FRESH_2026-12-08.md")
    assert VERIFY["lock_sha256"] == LOCK_SHA, "kilit SHA-256 uyusmuyor"
    VERIFY["sim_h4_sha256"] = sha("D:/ISEF2/mcrc_v10/sim_h4.py")
    assert VERIFY["sim_h4_sha256"] == SIM_SHA, "sim_h4.py SHA-256 uyusmuyor"
    VERIFY["scores"] = {}
    for k, v in SCORE_SHA.items():
        h = sha(F + k)
        assert h == v, f"skor dosyasi SHA-256 uyusmuyor: {k}"
        VERIFY["scores"][k] = h
    if not DRY:
        VERIFY["labels"] = {}
        for k, v in LABEL_SHA.items():
            h = sha(F + k)
            assert h == v, f"etiket dosyasi SHA-256 uyusmuyor: {k}"
            VERIFY["labels"][k] = h
    try:
        VERIFY["repo_status"] = subprocess.run(["git", "-C", "D:/ISEF2/mcrc_repo", "status", "--short"], capture_output=True, text=True, timeout=60).stdout.strip()
        VERIFY["repo_head"] = subprocess.run(["git", "-C", "D:/ISEF2/mcrc_repo", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception as e:  # git yoksa kayit
        VERIFY["repo_status"] = f"git calistirilamadi: {e}"
    log("dogrulama:", json.dumps({k: (v if not isinstance(v, dict) else "ok") for k, v in VERIFY.items()}, ensure_ascii=False))


# ----------------------------------------------------------------------------- temel istatistik
def zs_from_llr(df):
    return rankdata(df.sap_llr.values) + rankdata(df.esm2_llr.values) + rankdata(df.esm1v_llr.values)


def topk_expected(score, y, k):
    """Beraberlik kurali (kilit 6.1): k. siradaki beraberlik grubunda secim esit olasilikli rastgele; bulunan = BEKLENEN sayi;
    hipergeometrik p = beraberlik dagilimi uzerinden tam karisim. Monte Carlo yok."""
    n = len(score)
    k = min(k, n)
    thr = np.sort(score)[::-1][k - 1]
    above = score > thr
    tie = score == thr
    a, g = int(above.sum()), int(tie.sum())
    c = k - a
    K = int(y.sum())
    ha, m = int(y[above].sum()), int(y[tie].sum())
    found = ha + c * m / g
    js = np.arange(0, min(c, m) + 1)
    pj = hypergeom.pmf(js, g, m, c)
    ps = hypergeom.sf(ha + js - 1, n, K, k)
    p = float((pj * ps).sum())
    w = np.zeros(n)
    w[above] = 1.0
    w[tie] = c / g
    base = K / n
    return dict(k=k, found=float(found), EF=float((found / k) / base) if base > 0 else float("nan"), p_hyper=p, expected_random=float(k * base),
                n_above=a, tie_group=g, tie_slots=int(c), hits_above=ha, hits_in_tie=m, w=w)


def auroc(score, y):
    r = rankdata(score)
    K = int(y.sum())
    n = len(score)
    return float((r[y == 1].sum() - K * (K + 1) / 2) / (K * (n - K)))


def auc_matrix(score, y, pcode, P):
    """A[i,j] = (konum i iyilestiricileri) x (konum j iyilestirici-olmayanlari) uzerinde 1[s_i > s_j] + 0.5 1[s_i == s_j]."""
    imp = np.flatnonzero(y == 1)
    non = np.flatnonzero(y == 0)
    ii = imp[np.argsort(pcode[imp], kind="stable")]
    nn = non[np.argsort(pcode[non], kind="stable")]
    si, sn = score[ii].astype(np.float64), score[nn].astype(np.float64)
    pi, pn = pcode[ii], pcode[nn]
    upn, stn = np.unique(pn, return_index=True)
    upi, sti = np.unique(pi, return_index=True)
    M = np.empty((len(ii), len(upn)))
    for a0 in range(0, len(ii), 128):
        sl = slice(a0, min(a0 + 128, len(ii)))
        C = (si[sl, None] > sn[None, :]).astype(np.float32) + 0.5 * (si[sl, None] == sn[None, :]).astype(np.float32)
        M[sl] = np.add.reduceat(C, stn, axis=1)
    M2 = np.add.reduceat(M, sti, axis=0)
    A = np.zeros((P, P))
    A[np.ix_(upi, upn)] = M2
    return A


def auc_boot(score, y, pcode, seed, B=B_BOOT):
    """Konum-bootstrap (konumlar yerine koymali, zs yeniden hesaplanmaz); %95 yuzdelik araligi."""
    P = int(pcode.max()) + 1
    K = int(y.sum())
    n = len(y)
    if K == 0 or K == n:
        return None
    A = auc_matrix(score, y, pcode, P)
    point = float(A.sum() / (K * (n - K)))
    assert abs(point - auroc(score, y)) < 1e-9, "AUROC bootstrap matrisi ile sira formulu uyusmuyor"
    npos = np.bincount(pcode, minlength=P).astype(float)
    kpos = np.bincount(pcode, weights=y, minlength=P)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, P, size=(B, P))
    W = np.zeros((B, P))
    for b in range(B):
        W[b] = np.bincount(idx[b], minlength=P)
    U = ((W @ A) * W).sum(1)
    den = (W @ kpos) * (W @ (npos - kpos))
    ok = den > 0
    a = U[ok] / den[ok]
    return dict(point=point, lo=float(np.percentile(a, 2.5)), hi=float(np.percentile(a, 97.5)), n_valid=int(ok.sum()), se=float(a.std(ddof=1)))


def block_perm(pcode, y, vecs, B, seed):
    """Konum-blok permutasyonu (kilit 6.1): konum basina iyilestirici sayilari coklu kumesi korunur; sayilar buyukten kucuge, her sayi icin
    kullanilmamis ve olculmus varyant sayisi >= sayi olan konumlardan rastgele biri; konum icinde o sayida varyant rastgele iyilestirici.
    vecs: ad -> varyant-duzeyi vektor; null = permute edilmis iyilestirici kumesi uzerinde vektor toplami."""
    order = np.argsort(pcode, kind="stable")
    P = int(pcode.max()) + 1
    n_p = np.bincount(pcode, minlength=P)
    start = np.r_[0, np.cumsum(n_p)[:-1]]
    k_p = np.bincount(pcode, weights=y, minlength=P).astype(int)
    counts = np.sort(k_p[k_p > 0])[::-1]
    cand = {int(c): np.flatnonzero(n_p >= c) for c in set(counts.tolist())}
    vs = {nm: np.asarray(v)[order] for nm, v in vecs.items()}
    rng = np.random.default_rng(seed)
    nulls = {nm: np.empty(B) for nm in vecs}
    for b in range(B):
        used = set()
        parts = []
        for c in counts:
            cc = cand[int(c)]
            for _ in range(10000):
                p = int(cc[rng.integers(len(cc))])
                if p not in used:
                    break
            else:
                raise RuntimeError("permutasyonda uygun konum bulunamadi")
            used.add(p)
            parts.append(start[p] + rng.permutation(n_p[p])[:c])
        idx = np.concatenate(parts)
        for nm in vs:
            nulls[nm][b] = vs[nm][idx].sum()
    return nulls


def perm_once_counts(pcode, y, seed):
    """Birim test icin: bir permutasyondan konum basina sayilar coklu kumesi."""
    order = np.argsort(pcode, kind="stable")
    P = int(pcode.max()) + 1
    n_p = np.bincount(pcode, minlength=P)
    start = np.r_[0, np.cumsum(n_p)[:-1]]
    k_p = np.bincount(pcode, weights=y, minlength=P).astype(int)
    counts = np.sort(k_p[k_p > 0])[::-1]
    rng = np.random.default_rng(seed)
    used = set()
    out = []
    for c in counts:
        cc = np.flatnonzero(n_p >= c)
        while True:
            p = int(cc[rng.integers(len(cc))])
            if p not in used:
                break
        used.add(p)
        out.append((p, int(c), len(set((start[p] + rng.permutation(n_p[p])[:c]).tolist()))))
    return sorted(k_p[k_p > 0].tolist()), sorted(c for _, c, _ in out), all(c == u for _, c, u in out)


def holm2(p1, p2):
    """Kilit 6.2: p(1) <= p(2); duzeltilmis p(1) = min(1, 2 p(1)), duzeltilmis p(2) = max(duzeltilmis p(1), min(1, p(2)))."""
    ps = [p1, p2]
    o = np.argsort(ps, kind="stable")
    a1 = min(1.0, 2 * ps[o[0]])
    a2 = max(a1, min(1.0, ps[o[1]]))
    adj = [None, None]
    adj[o[0]], adj[o[1]] = a1, a2
    return adj


def pct_str(x, d=3):
    return "NA" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{d}f}".replace(".", ",")


def pfmt(p):
    if p is None:
        return "NA"
    if p < 0.0001:
        return "< 0,0001"
    return f"{p:.4f}".replace(".", ",")


def topk_positions(score, y, pos, k, ends=None):
    tk = topk_expected(score, y, k)
    w = tk["w"]
    sel_hi = w > 0
    sel_lo = w >= 1.0
    out = dict(n_pos_lo=int(len(np.unique(pos[sel_lo]))), n_pos_hi=int(len(np.unique(pos[sel_hi]))),
               hit_pos_lo=int(len(np.unique(pos[sel_lo & (y == 1)]))), hit_pos_hi=int(len(np.unique(pos[sel_hi & (y == 1)]))))
    wp = pd.Series(w[sel_hi]).groupby(pos[sel_hi]).sum().values
    pr = wp / wp.sum()
    out["eff_positions_invsimpson"] = float(1.0 / (pr ** 2).sum())
    if ends is not None:
        out["ends_weight_in_topk"] = float(w[ends].sum())
        out["ends_expected_hits_in_topk"] = float((w * y)[ends].sum())
    return out


def measure(score, y, pos, tag, cont=None, boot=True, ends=None, k_small=26, extra_k=True):
    """Bir (skor, etiket) icin ortak olculer. score: buyuk = iyi. pos: konum (int)."""
    y = np.asarray(y).astype(np.int8)
    score = np.asarray(score, float)
    pos = np.asarray(pos)
    n, K = len(y), int(y.sum())
    out = dict(tag=tag, n=n, K=K, base_rate=K / n, n_positions=int(len(np.unique(pos))), n_pos_with_imp=int(len(np.unique(pos[y == 1]))))
    if K == 0 or K == n:
        out["note"] = "K = 0 ya da K = n; olculer tanimsiz"
        return out
    t1 = topk_expected(score, y, k_small)
    out["t1"] = {k: v for k, v in t1.items() if k != "w"}
    if extra_k:
        k1p = int(math.ceil(0.01 * n))
        t1p = topk_expected(score, y, k1p)
        out["top1pct"] = {k: v for k, v in t1p.items() if k != "w"}
        k10 = int(math.ceil(0.10 * n))
        t10 = topk_expected(score, y, k10)
        out["top10pct_recall"] = dict(k=k10, found=t10["found"], recall=t10["found"] / K, EF=t10["EF"])
    out["auroc"] = auroc(score, y)
    pc = np.unique(pos, return_inverse=True)[1]
    if boot:
        out["auroc_boot"] = auc_boot(score, y, pc, seed_for("aucboot:" + tag))
    r = rankdata(score) / n
    out["mean_improver_percentile"] = float(r[y == 1].mean())
    if cont is not None:
        out["spearman"] = float(spearmanr(score, cont).statistic)
    out["top26_positions"] = topk_positions(score, y, pos, k_small, ends=ends)
    return out


# ----------------------------------------------------------------------------- tolere-ici, yeniden siralama
def reranked_subset(df, mask):
    s = df[mask].copy().reset_index(drop=True)
    s["zs_sub"] = zs_from_llr(s)
    return s


# ----------------------------------------------------------------------------- birincil sinama
LABELS = {
    1: "zs_rank, SHP2'de iyileştiricileri rastgeleden iyi sıraladı (iki birincil ölçüde); tek enzim, tek küme, seçilim türü okuma",
    2: "kısmi: yalnız AUROC; ilk-26 ölçüsünde uyum gösterilemedi",
    3: "kısmi: yalnız ilk-26; AUROC ölçüsünde uyum gösterilemedi",
    4: "bu veride uyum gösterilemedi",
    5: "zs_rank, SHP2'de iyileştiricileri rastgeleden KÖTÜ sıraladı",
}
POWER_SENT = "orta düzey zenginleşme (EF yaklaşık 3'e kadar) ve AUROC yaklaşık 0,60'a kadar dışlanmadı"
S2_LABELS = {
    "helps": "S2, SHP2'de yardım eder (ileriye dönük tek enzimde, keşif sonucu yönünde; genelleme yok)",
    "dead": "S2, SHP2'de ölü (iki bütçede nokta fark <= 0)",
    "uncertain": "S2, SHP2'de belirsiz (yardım eder değil, ölü değil)",
}


def primary_test(df, ycol, tag, cont=None, ends=None):
    """T1 + T2 (kilit 6.1-6.3) + permutasyon + Holm + etiket. zs = df['zs_rank'] (havuz ici)."""
    y = df[ycol].values.astype(np.int8)
    score = df["zs_rank"].values
    pos = df["position"].values
    pc = np.unique(pos, return_inverse=True)[1]
    m = measure(score, y, pos, tag, cont=cont, boot=True, ends=ends)
    n, K = m["n"], m["K"]
    t1 = topk_expected(score, y, 26)
    w26 = t1["w"]
    rk = rankdata(score)
    nulls = block_perm(pc, y, {"t1": w26, "rk": rk}, B_PERM, seed_for("perm:" + tag))
    obs1 = float((w26 * y).sum())
    obs2 = float(rk[y == 1].sum())
    p1_perm = float((1 + (nulls["t1"] >= obs1 - 1e-9).sum()) / (B_PERM + 1))
    p2_perm = float((1 + (nulls["rk"] >= obs2 - 1e-9).sum()) / (B_PERM + 1))
    adj = holm2(t1["p_hyper"], p2_perm)
    auc = m["auroc"]
    ci = m["auroc_boot"]
    t1_pass = bool(t1["EF"] >= 1.5 and adj[0] < 0.05 and p1_perm < 0.05)
    t2_pass = bool(auc >= 0.55 and adj[1] < 0.05)
    reverse = bool(ci["hi"] < 0.5)
    if reverse:
        lab = 5
    elif t1_pass and t2_pass:
        lab = 1
    elif t2_pass:
        lab = 2
    elif t1_pass:
        lab = 3
    else:
        lab = 4
    perm_info = dict(B=B_PERM, seed=seed_for("perm:" + tag), p_T1_perm=p1_perm, p_T2_perm=p2_perm,
                     null_T1_mean=float(nulls["t1"].mean()), null_T1_p95=float(np.percentile(nulls["t1"], 95)),
                     null_T2_auc_mean=float((nulls["rk"].mean() - K * (K + 1) / 2) / (K * (n - K))),
                     null_T2_auc_p95=float((np.percentile(nulls["rk"], 95) - K * (K + 1) / 2) / (K * (n - K))))
    dec = dict(T1=dict(found=t1["found"], EF26=t1["EF"], p_hyper=t1["p_hyper"], p_holm=adj[0], p_perm=p1_perm, pass_=t1_pass),
               T2=dict(auroc=auc, ci=[ci["lo"], ci["hi"]], p_perm=p2_perm, p_holm=adj[1], pass_=t2_pass),
               reverse=reverse, label_no=lab)
    return dict(measures=m, perm=perm_info, decision=dec)


def desc_with_perm(df, ycol, tag, cont=None):
    """Betimsel T1/T2 (ham, guclu, PTP): ayni olculer + permutasyon p; Holm/karar YOK."""
    y = df[ycol].values.astype(np.int8)
    score = df["zs_rank"].values
    pos = df["position"].values
    pc = np.unique(pos, return_inverse=True)[1]
    m = measure(score, y, pos, tag, cont=cont, boot=True)
    if "t1" not in m:
        return dict(measures=m)
    n, K = m["n"], m["K"]
    t1 = topk_expected(score, y, 26)
    rk = rankdata(score)
    nulls = block_perm(pc, y, {"t1": t1["w"], "rk": rk}, B_PERM, seed_for("perm:" + tag))
    p1 = float((1 + (nulls["t1"] >= float((t1["w"] * y).sum()) - 1e-9).sum()) / (B_PERM + 1))
    p2 = float((1 + (nulls["rk"] >= float(rk[y == 1].sum()) - 1e-9).sum()) / (B_PERM + 1))
    return dict(measures=m, perm=dict(B=B_PERM, seed=seed_for("perm:" + tag), p_T1_perm=p1, p_T2_perm=p2))


def baselines(df, ycol, tag, cols, cont=None, extra_scores=None):
    """Karsilastirma tabanlari (betimsel). cols: ad -> sutun. rastgele (analitik), konum-ortalama zs, bilesim-koruyan rastgele."""
    y = df[ycol].values.astype(np.int8)
    pos = df["position"].values
    n, K = len(y), int(y.sum())
    out = {}
    out["random_analytic"] = dict(found26=26 * K / n, EF26=1.0, auroc=0.5, top1pct_found=math.ceil(0.01 * n) * K / n)
    for nm, c in cols.items():
        out[nm] = measure(df[c].values, y, pos, f"{tag}:{nm}", cont=cont, boot=True, extra_k=True)
    pm = df.groupby("position")["zs_rank"].transform("mean").values
    out["position_mean_zs"] = measure(pm, y, pos, f"{tag}:posmean", cont=cont, boot=True)
    # bilesim-koruyan rastgele: iyilestirici etiketleri mutant harfi katmanlari icinde karistirilir (1000 permutasyon), ayni zs ile olculer
    rng = np.random.default_rng(seed_for(f"{tag}:bilesim"))
    mt = df["mt"].values
    groups = [np.flatnonzero(mt == a) for a in np.unique(mt)]
    t1 = topk_expected(df["zs_rank"].values, y, 26)
    w = t1["w"]
    rk = rankdata(df["zs_rank"].values)
    f26, aucs = np.empty(N_COMP), np.empty(N_COMP)
    for b in range(N_COMP):
        yp = np.zeros(n, np.int8)
        for gi in groups:
            yp[gi] = rng.permutation(y[gi])
        f26[b] = float((w * yp).sum())
        aucs[b] = (rk[yp == 1].sum() - K * (K + 1) / 2) / (K * (n - K))
    letter_rate = pd.Series(y).groupby(mt).mean()
    analytic = float(sum(w[i] * letter_rate[mt[i]] for i in np.flatnonzero(w > 0)))
    out["composition_matched_random"] = dict(permutations=N_COMP, seed=seed_for(f"{tag}:bilesim"), found26_mean=float(f26.mean()),
                                             EF26_mean=float(f26.mean() / (26 * K / n)), auroc_mean=float(aucs.mean()),
                                             found26_analytic_check=analytic,
                                             note="iyilestirici etiketleri mutant harfi katmanlari icinde karistirildi; zs_rank sabit")
    return out


def tolerated_within(df, ycol, tolcol, tag):
    """Tolere-ici AUROC iki tanimla (kilit 6.4). zs her alt kume icinde yeniden siralanir."""
    res = {}
    m1 = ((df[tolcol].values == 1) | (df[ycol].values == 1))
    s1 = reranked_subset(df, m1)
    y1 = s1[ycol].values.astype(np.int8)
    res["labeled_tolerated"] = measure(s1["zs_sub"].values, y1, s1["position"].values, f"{tag}:tolerelab", boot=True, extra_k=False)
    zs = df["zs_rank"].values
    m2 = zs >= np.median(zs)
    s2 = reranked_subset(df, m2)
    y2 = s2[ycol].values.astype(np.int8)
    res["unlabeled_tolerated_upper_half"] = measure(s2["zs_sub"].values, y2, s2["position"].values, f"{tag}:toleresiz", boot=True, extra_k=False)
    a, b = res["labeled_tolerated"].get("auroc"), res["unlabeled_tolerated_upper_half"].get("auroc")
    if a is not None and b is not None:
        res["direction"] = "aynı yönde" if ((a - 0.5) * (b - 0.5) > 0) else "farklı yönde"
    else:
        res["direction"] = "belirlenemedi"
    return res


def sens_subset(df, mask, ycol, tag, cont_col=None):
    s = reranked_subset(df, mask)
    y = s[ycol].values.astype(np.int8)
    cont = s[cont_col].values if cont_col else None
    m = measure(s["zs_sub"].values, y, s["position"].values, tag, cont=cont, boot=(int(y.sum()) >= 5), extra_k=True)
    return m


# ----------------------------------------------------------------------------- simulasyon (sim_h4 AYNEN)
def import_sim():
    import importlib.util
    spec = importlib.util.spec_from_file_location("sim_h4", "D:/ISEF2/mcrc_v10/sim_h4.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.R == 200 and mod.B == 2000 and mod.SUBFRAC == 0.5, "sim_h4 parametreleri beklenenden farkli"
    assert mod.BUDGETS == [(12, 14), (16, 10), (8, 18), (24, 16)] and mod.RULE_BUDGETS == [(12, 14), (16, 10), (8, 18)]
    return mod


def make_group(df, imp_cols, land):
    allpos = np.unique(df["position"].values)
    pmap = {p: i for i, p in enumerate(allpos)}
    var = df["variant"].values.astype(str)
    allvar = np.unique(var)
    vmap = {x: i for i, x in enumerate(allvar)}
    L = dict(pos=df["position"].values.astype(int), zs=df["zs_rank"].values.astype(float), variant=var,
             imps={k: df[c].values.astype(np.int8) for k, c in imp_cols.items()})
    L["pidx"] = np.array([pmap[p] for p in L["pos"]], int)
    L["vidx"] = np.array([vmap[x] for x in var], int)
    return dict(kind="dense", lands={land: L}, positions=allpos, nvar=len(allvar))


def sim_verdict(cells_primary, budgets):
    pt, lo = [], []
    for b in budgets:
        r = cells_primary[("S2", b)]
        pt.append(r["diff"])
        lo.append(r["ci"][0])
    helps = sum(1 for p, l in zip(pt, lo) if p > 0 and l > 0) >= 2
    kill = sum(1 for p in pt if p <= 0) >= 2
    key = "helps" if helps else ("dead" if kill else "uncertain")
    return dict(point=pt, lower=lo, helps=helps, kill=kill, nonpos_budgets=sum(1 for p in pt if p <= 0), verdict=key, label=S2_LABELS[key])


def run_sim(S, df, imp_cols, tag, land):
    g = make_group(df, imp_cols, land)
    rng = np.random.default_rng(seed_for("sim:" + tag))
    t = time.time()
    cells, rows, dropped = S.simulate_group(land, g, rng)
    nvalid = S.R - dropped
    P = len(g["positions"])
    seed_boot = seed_for("boot:" + tag)
    W = S.boot_matrix(P, seed_boot)
    res = dict(land=land, n_positions=P, R=S.R, B=S.B, nvalid=nvalid, dropped=dropped, seed_sim=seed_for("sim:" + tag), seed_boot=seed_boot, imps={})
    for dn in imp_cols:
        ac = S.analyse_cells(cells, W, nvalid, [land], dn)
        ap = S.analyse_pairs(cells, W, nvalid, [land], dn)
        # S2 - S3 (betimsel, H4 analyse_pairs'te yok)
        extra = {}
        for budget in S.BUDGETS:
            d = (cells[(land, dn, "S2", budget)]["all"] - cells[(land, dn, "S3", budget)]["all"]) / nvalid
            bt = W @ d
            extra[f"S2-S3|{budget[0]}-{budget[1]}"] = dict(diff=float(d.sum()), ci=S.ci(bt))
        res["imps"][dn] = dict(cells=ac, pairs=ap, pairs_extra=extra)
    # hucre ozetleri (rows)
    rdf = rows
    summ = []
    for (dn, s, k1, k2), gdf in rdf.groupby(["imp", "strat", "k1", "k2"]):
        rec = dict(imp=dn, strat=s, k1=int(k1), k2=int(k2), mean_found=float(gdf.found.mean()), mean_h1=float(gdf.h1.mean()), mean_h2=float(gdf.h2.mean()),
                   P_h1_ge1=float((gdf.h1 > 0).mean()), tot_imp_pool_mean=float(gdf.tot_imp.mean()), ceil_glob_mean=float(gdf.ceil_glob.mean()),
                   n_pool_mean=float(gdf.n_pool.mean()))
        if s == "S0":
            rec["round2_slot_hit_rate_S0"] = float(gdf.h2.mean() / k2)
        else:
            tn = float(gdf.n_sib.sum())
            rec.update(mean_n_hitpos=float(gdf.n_hitpos.mean()), mean_ready_sibs=float(gdf.navail.mean()),
                       mean_ready_sibs_per_hitpos=float(gdf.navail.sum() / max(gdf.n_hitpos.sum(), 1)),
                       mean_sib_slots=float(gdf.n_sib.mean()), mean_fill_slots=float(gdf.n_fill.mean()),
                       sib_slot_hit_rate=float(gdf.sib_hits.sum() / tn) if tn > 0 else None,
                       fill_slot_hit_rate=float(gdf.fill_hits.sum() / gdf.n_fill.sum()) if gdf.n_fill.sum() > 0 else None,
                       ceil_sib_mean=float(gdf.ceil_sib.mean()))
        summ.append(rec)
    res["cell_summary"] = summ
    res["verdict"] = sim_verdict(res["imps"]["primary"]["cells"], S.RULE_BUDGETS)
    res["seconds"] = time.time() - t
    return res, rows


# ----------------------------------------------------------------------------- birim testler (kucuk, elle dogrulanan)
def selftest(S):
    # AUROC ortalama sira + Mann-Whitney
    s = np.array([1, 2, 2, 3, 4.0])
    y = np.array([0, 1, 0, 1, 0])
    # pozitifler 2 ve 3; negatifler 1, 2, 4: ciftler (2>1)=1, (2=2)=.5, (2<4)=0, (3>1)=1, (3>2)=1, (3<4)=0 -> 3.5/6
    assert abs(auroc(s, y) - 3.5 / 6) < 1e-12
    pc = np.array([0, 0, 1, 1, 1])
    A = auc_matrix(s, y, pc, 2)
    assert abs(A.sum() - 3.5) < 1e-12
    # beraberlik karisimi: skor [5,4,3,3,3,1], k=3 -> kesin ust 2, beraberlik grubu 3, 1 yuva; iyilestirici: bir tanesi kesin ust, 2 tanesi beraberlikte
    sc = np.array([5, 4, 3, 3, 3, 1.0])
    yy = np.array([1, 0, 1, 1, 0, 0])
    t = topk_expected(sc, yy, 3)
    assert abs(t["found"] - (1 + 1 * 2 / 3)) < 1e-12
    # elle p: n=6, K=3, k=3; X_tie ~ Hyp(g=3, m=2, c=1): P(0)=1/3, P(1)=2/3; kesin ust isabeti 1 -> toplam 1 ya da 2
    from math import comb
    def hp(x):  # P(X >= x | n=6, K=3, k=3)
        return sum(comb(3, j) * comb(3, 3 - j) for j in range(x, 4)) / comb(6, 3)
    assert abs(t["p_hyper"] - (1 / 3 * hp(1) + 2 / 3 * hp(2))) < 1e-12
    # Holm
    assert holm2(0.01, 0.03) == [0.02, 0.03]
    assert holm2(0.03, 0.01) == [0.03, 0.02]
    a = holm2(0.4, 0.3)
    assert abs(a[1] - 0.6) < 1e-12 and abs(a[0] - 0.6) < 1e-12
    # permutasyon: konum basina sayi coklu kumesi korunur ve her sayi icin yeterli olculmus varyant
    rng = np.random.default_rng(7)
    pcode = np.repeat(np.arange(30), rng.integers(8, 20, 30))
    ylab = np.zeros(len(pcode), np.int8)
    for p, c in zip(rng.choice(30, 9, replace=False), [8, 5, 5, 3, 2, 2, 1, 1, 1]):
        ix = np.flatnonzero(pcode == p)
        ylab[rng.choice(ix, min(c, len(ix)), replace=False)] = 1
    for sd in range(20):
        orig, new, okk = perm_once_counts(pcode, ylab, sd)
        assert orig == new and okk
    # S0 / S2 elle dogrulanan kucuk ornek
    po = np.array([0, 1, 0, 2, 1, 3, 2, 0, 3, 1, 2, 3])
    pct = (12 - np.arange(12)) / 12
    ps = S.build_pos_struct(po, pct)
    assert np.allclose(ps["score"], [0.75, 22 / 36, 17 / 36, 12 / 36])
    io = np.zeros(12, np.int8)
    for r in (2, 7, 9, 5):
        io[r] = 1
    ranking = np.arange(4)
    a1, a2, info = S.s23_run(po, io, ps, ranking, 4, 2)
    assert sorted(a1.tolist()) == [0, 1, 2, 4] and sorted(a2.tolist()) == [3, 7] and info["n_sib"] == 1 and info["n_fill"] == 1
    assert int(io[a1].sum()) == 1 and int(io[a2].sum()) == 1
    b1, b2, _ = S.s0_run(6, 4)
    assert b1.tolist() == [0, 1, 2, 3] and b2.tolist() == [4, 5]
    log("birim testler gecti (AUROC, beraberlik karisimi, Holm, permutasyon coklu kumesi, S0/S2 el ornegi)")


# ----------------------------------------------------------------------------- veri yukleme
SHP2_REG = [("1-5", 1, 5), ("SH2-1 (6-102)", 6, 102), ("bağlayıcı (103-111)", 103, 111), ("SH2-2 (112-216)", 112, 216), ("bağlayıcı (217-246)", 217, 246),
            ("PTP (247-517)", 247, 517), ("kuyruk (518-593)", 518, 593)]


def synth_labels(sc, kind, seed):
    """SADECE dry-run: sentetik etiketler (etiket dosyasi ACILMAZ). Konum etkisi + zayif skor iliskisi."""
    rng = np.random.default_rng(seed)
    d = sc[["variant", "position", "wt", "mt"]].copy()
    up = np.unique(d.position)
    eff = dict(zip(up, rng.normal(0, 1, len(up))))
    pe = d.position.map(eff).values
    z = (sc.zs_rank.values - sc.zs_rank.mean()) / sc.zs_rank.std()
    if kind == "shp2":
        e = -0.12 + 0.12 * pe + 0.03 * z + rng.normal(0, 0.1, len(d))
        sd = np.abs(rng.normal(0.02, 0.01, len(d)))
        reps = rng.choice([1, 2, 3, 4], len(d), p=[0.01, 0.8, 0.02, 0.17])
        d["enrichment"], d["enrichment_sd"], d["reps"] = e, sd, reps
        d["lb"] = e - 2 * sd / np.sqrt(reps)
        d["imp_strict"] = ((reps >= 2) & (d.lb > 0.15)).astype(int)
        d["imp_raw"] = (e > 0.15).astype(int)
        d["imp_strong"] = (e > 0.30).astype(int)
        d["tol_lab"] = ((e >= -0.05) & (d.imp_raw == 0)).astype(int)
    else:
        delta = -0.8 + 0.5 * pe + 0.1 * z + rng.normal(0, 0.6, len(d))
        d["library_type"] = rng.choice(["SSVL", "EP"], len(d), p=[0.95, 0.05])
        d["log_dhfr_S12"] = rng.normal(2.7, 0.5, len(d))
        d["log_ec50_prot_Sal10"] = rng.normal(3, 0.5, len(d))
        d["log_ec50_prot_Sal25"] = 2.766 - delta
        d["log_ec50_prot_Sal25_err"] = np.abs(rng.normal(0.6, 0.2, len(d)))
        d["delta_Sal25"] = delta
        d["imp2x_Sal25"] = (delta >= 0.3010).astype(int)
        z3 = delta / np.sqrt(d.log_ec50_prot_Sal25_err ** 2 + 0.1034 ** 2)
        d["imp2x_z3_Sal25"] = ((d.imp2x_Sal25 == 1) & (z3 >= 3)).astype(int)
        d["imp2x_S12"] = (rng.random(len(d)) < 0.006).astype(int)
        d["imp2x_Sal10"] = (rng.random(len(d)) < 0.006).astype(int)
        d["tol_lab"] = ((delta > -0.3010) & (d.imp2x_Sal25 == 0)).astype(int)
        d["total_counts"] = rng.integers(10, 1000, len(d))
    return d


def load_pool(scorefile, labelfile, kind, seed):
    sc = pd.read_csv(F + "scores/" + scorefile)
    chk = zs_from_llr(sc)
    assert np.allclose(chk, sc.zs_rank.values), f"{scorefile}: zs_rank LLR'lerden yeniden hesaplananla uyusmuyor"
    if DRY:
        lab = synth_labels(sc, kind, seed)
    else:
        lab = pd.read_csv(F + "etiket/" + labelfile)
    m = sc.merge(lab, on="variant", how="inner", suffixes=("", "_lab"))
    assert len(m) == len(sc) == len(lab), f"{scorefile}: skor ve etiket havuzlari ayni degil"
    for c in ("position", "wt", "mt"):
        assert (m[c] == m[c + "_lab"]).all(), f"{scorefile}: {c} uyusmuyor"
    m = m.drop(columns=["position_lab", "wt_lab", "mt_lab"])
    return m


# ----------------------------------------------------------------------------- ana akis
def jclean(o):
    if isinstance(o, dict):
        return {(str(k) if not isinstance(k, str) else k): jclean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jclean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, float):
        return o if np.isfinite(o) else None
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return jclean(o.tolist())
    return o


def safe(name, fn, errs, tev=False):
    try:
        return fn()
    except Exception:
        tb = traceback.format_exc()
        errs[name] = tb
        (print if tev else log)("HATA (alt analiz atlandi, kayda gecti):", name, tb.splitlines()[-1])
        return None


def checkpoint(name, obj):
    """Ara kayit (cokme halinde etiketleri yeniden acmadan sonuclari kurtarmak icin). TEV ara kayitlari DAHILI adli dosyaya gider."""
    with open(OUTD + name, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(jclean(obj), fh, ensure_ascii=False, indent=1)


def main():
    verify_inputs()
    S = import_sim()
    log("sim_h4 import edildi (DEGISTIRILMEDEN): R", S.R, "B", S.B, "SUBFRAC", S.SUBFRAC)
    selftest(S)
    errs = {}
    # ------------------------------------------------------------------ SHP2 verisi
    fl = load_pool("SHP2_FL_scores.csv", "SHP2_FL_havuz.csv", "shp2", 11)
    ptp = load_pool("SHP2_PTP_scores.csv", "SHP2_PTP_havuz.csv", "shp2", 12)
    if not DRY:
        assert len(fl) == 10899 and int(fl.imp_strict.sum()) == 492 and int(fl.imp_raw.sum()) == 656 and int(fl.imp_strong.sum()) == 148 and int(fl.tol_lab.sum()) == 7307
        assert fl.position.nunique() == 593 and int((fl.reps == 1).sum()) == 90
        assert len(ptp) == 5282 and int(ptp.imp_strict.sum()) == 277 and int(ptp.imp_raw.sum()) == 334 and int(ptp.imp_strong.sum()) == 154 and int(ptp.tol_lab.sum()) == 2448
    log("SHP2 FL n", len(fl), "K", int(fl.imp_strict.sum()), "| PTP n", len(ptp), "K", int(ptp.imp_strict.sum()))
    ends_fl = ((fl.position <= 15) | (fl.position >= 579)).values

    R = dict(label="keşif (taze enzim, ileriye dönük kilit)", lock="KRITERLER_FRESH_2026-12-08.md", lock_sha256=VERIFY["lock_sha256"], dryrun=DRY,
             verify=VERIFY, started=datetime.datetime.now().isoformat(timespec="seconds"))
    SH = dict(n_enzyme_units=1)
    R["SHP2"] = SH

    # ---- (a) birincil sinama: FL, siki tanim
    t = time.time()
    prim = primary_test(fl, "imp_strict", "SHP2_FL", cont=fl.enrichment.values, ends=ends_fl)
    SH["primary_FL_strict"] = prim
    log("birincil FL bitti", round(time.time() - t), "s", json.dumps(jclean(prim["decision"]), ensure_ascii=False))
    checkpoint("ckpt_SHP2_birincil.json", prim)
    # ---- ham ve guclu tanim (betimsel)
    SH["raw_K656"] = safe("FL_raw", lambda: desc_with_perm(fl, "imp_raw", "SHP2_FL_raw", cont=fl.enrichment.values), errs)
    SH["strong_K148"] = safe("FL_strong", lambda: desc_with_perm(fl, "imp_strong", "SHP2_FL_strong", cont=fl.enrichment.values), errs)
    # ---- taban cizgileri
    SH["baselines"] = safe("FL_baselines", lambda: baselines(fl, "imp_strict", "SHP2_FL", {"BLOSUM62": "blosum62", "SaProt_LLR": "sap_llr", "ESM2_LLR": "esm2_llr", "ESM1v_LLR": "esm1v_llr"}, cont=fl.enrichment.values), errs)
    # ---- tolere-ici
    SH["tolerated_within"] = safe("FL_tol", lambda: tolerated_within(fl, "imp_strict", "tol_lab", "SHP2_FL"), errs)
    # ---- duyarlilik: uc disi, tekrar >= 2
    SH["sens_ends_excluded"] = safe("FL_ends", lambda: sens_subset(fl, ~ends_fl, "imp_strict", "SHP2_FL_ucdisi", cont_col="enrichment"), errs)
    SH["sens_reps_ge2"] = safe("FL_reps", lambda: sens_subset(fl, (fl.reps >= 2).values, "imp_strict", "SHP2_FL_rep2", cont_col="enrichment"), errs)
    # ---- bolge katmanlari
    strata = {}
    for nm, lo, hi in SHP2_REG:
        m = ((fl.position >= lo) & (fl.position <= hi)).values
        strata[nm] = safe("FL_reg_" + nm, lambda m=m, nm=nm, lo=lo: sens_subset(fl, m, "imp_strict", f"SHP2_FL_bolge_{lo}", cont_col="enrichment"), errs)
    SH["region_strata"] = strata
    # ---- PTP okumasi (betimsel)
    ptpd = {}
    ptpd["FL_context"] = safe("PTP_fl", lambda: desc_with_perm(ptp, "imp_strict", "SHP2_PTP", cont=ptp.enrichment.values), errs)
    pt_iso = ptp.copy()
    pt_iso["zs_rank"] = pt_iso["iso_zs_rank"]
    ptpd["isolated"] = safe("PTP_iso", lambda: desc_with_perm(pt_iso, "imp_strict", "SHP2_PTP_iso", cont=ptp.enrichment.values), errs)
    ptpd["baselines_FLcontext"] = safe("PTP_base", lambda: baselines(ptp, "imp_strict", "SHP2_PTP", {"BLOSUM62": "blosum62", "SaProt_LLR": "sap_llr", "ESM2_LLR": "esm2_llr", "ESM1v_LLR": "esm1v_llr"}, cont=ptp.enrichment.values), errs)
    ptpd["raw"] = safe("PTP_raw", lambda: measure(ptp.zs_rank.values, ptp.imp_raw.values, ptp.position.values, "SHP2_PTP_raw", cont=ptp.enrichment.values), errs)
    ptpd["strong"] = safe("PTP_strong", lambda: measure(ptp.zs_rank.values, ptp.imp_strong.values, ptp.position.values, "SHP2_PTP_strong", cont=ptp.enrichment.values), errs)
    SH["PTP_second_readout"] = ptpd
    checkpoint("ckpt_SHP2_betimsel.json", {k: v for k, v in SH.items() if k != "sim_S2"})

    # ---- (b) S2 simulasyonu (SHP2 FL, bir kez)
    sim_res, sim_rows = run_sim(S, fl, {"primary": "imp_strict", "raw": "imp_raw", "strong": "imp_strong"}, "SHP2_FL", "SHP2_FL")
    SH["sim_S2"] = sim_res
    sim_rows.to_csv(OUTD + "SHP2_FL_sim_draws.csv.gz", index=False)
    log("S2 simulasyonu bitti", round(sim_res["seconds"]), "s; karar:", sim_res["verdict"]["verdict"])
    checkpoint("ckpt_SHP2_sim.json", sim_res)
    errs_t = {}

    # ------------------------------------------------------------------ TEV (DAHILI)
    tv = load_pool("TEV_Sal25_scores_DAHILI.csv", "TEV_havuz_1_221.csv", "tev", 13)
    if not DRY:
        assert len(tv) == 3664 and int(tv.imp2x_Sal25.sum()) == 29 and int(tv.tol_lab.sum()) == 1051 and int(tv.imp2x_z3_Sal25.sum()) == 7
    TV = dict(DAHILI=True, header="İÇ KULLANIM, DIŞA AÇILAMAZ")
    tprim = primary_test(tv, "imp2x_Sal25", "TEV_Sal25", cont=tv.delta_Sal25.values)
    TV["primary_Sal25_imp2x"] = tprim
    TV["baselines"] = safe("TEV_base", lambda: baselines(tv, "imp2x_Sal25", "TEV_Sal25", {"BLOSUM62": "blosum62", "SaProt_LLR": "sap_llr", "ESM2_LLR": "esm2_llr", "ESM1v_LLR": "esm1v_llr"}, cont=tv.delta_Sal25.values), errs_t, True)
    TV["tolerated_within"] = safe("TEV_tol", lambda: tolerated_within(tv, "imp2x_Sal25", "tol_lab", "TEV_Sal25"), errs_t, True)
    TV["other_reads"] = {
        "S12": safe("TEV_S12", lambda: measure(tv.zs_rank.values, tv.imp2x_S12.values, tv.position.values, "TEV_S12", boot=True), errs_t, True),
        "Sal10": safe("TEV_Sal10", lambda: measure(tv.zs_rank.values, tv.imp2x_Sal10.values, tv.position.values, "TEV_Sal10", boot=True), errs_t, True),
        "err_included_z3_K7": safe("TEV_z3", lambda: measure(tv.zs_rank.values, tv.imp2x_z3_Sal25.values, tv.position.values, "TEV_z3", cont=tv.delta_Sal25.values, boot=True), errs_t, True),
    }
    tev_sim, tev_rows = run_sim(S, tv, {"primary": "imp2x_Sal25"}, "TEV_Sal25", "TEV_Sal25")
    TV["sim_S2"] = tev_sim
    tev_rows.to_csv(OUTD + "TEV_Sal25_sim_draws_DAHILI.csv.gz", index=False)
    print("TEV (DAHILI) bitti; S2 karar:", tev_sim["verdict"]["verdict"], flush=True)
    TV["errors"] = errs_t
    checkpoint("ckpt_TEV_DAHILI.json", TV)

    # ------------------------------------------------------------------ tahminler
    auc_fl = prim["decision"]["T2"]["auroc"]
    auc_tv = tprim["decision"]["T2"]["auroc"]
    tol_fl = SH["tolerated_within"]["labeled_tolerated"].get("auroc") if SH.get("tolerated_within") else None
    tol_tv = TV["tolerated_within"]["labeled_tolerated"].get("auroc") if TV.get("tolerated_within") else None
    pred = dict(
        P1_SHP2_AUROC_lt_055=dict(auroc=auc_fl, holds=bool(auc_fl < 0.55), label="tahmin tutuyor" if auc_fl < 0.55 else "tahmin çürütüldü"),
        P3_SHP2_half=dict(tol_within_auroc_labeled=tol_fl, gt_055=(None if tol_fl is None else bool(tol_fl > 0.55))),
    )
    pred_tev = dict(
        P2_SHP2_lt_TEV=dict(shp2_auroc=auc_fl, tev_auroc=auc_tv, holds=bool(auc_fl < auc_tv), label="tahmin tutuyor" if auc_fl < auc_tv else "tahmin tutmadı"),
        P3_SHP2_half=dict(tol_within_auroc_labeled=tol_fl, gt_055=(None if tol_fl is None else bool(tol_fl > 0.55))),
        P3_TEV_half=dict(tol_within_auroc_labeled=tol_tv, gt_055=(None if tol_tv is None else bool(tol_tv > 0.55))),
    )
    holds3 = (tol_fl is not None and tol_fl > 0.55) or (tol_tv is not None and tol_tv > 0.55)
    pred_tev["P3_combined_H5"] = dict(holds=bool(holds3), label="tahmin tutuyor" if holds3 else "tahmin çürütüldü")
    SH["predictions"] = pred
    TV["predictions"] = pred_tev
    R["errors"] = errs
    R["seconds"] = time.time() - T0
    R["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
    R["log"] = LOGL
    R["script_sha256"] = sha(os.path.abspath(__file__))
    R["versions"] = dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=__import__("scipy").__version__)
    return R, SH, TV, sim_res, tev_sim, fl, tv


# ----------------------------------------------------------------------------- rapor yazimi
def tr(x, d=3):
    return pct_str(x, d)


def ci_str(ci, d=3):
    return f"[{tr(ci[0], d)}; {tr(ci[1], d)}]"


def meas_row(nm, m):
    if m is None or "t1" not in m:
        return f"| {nm} | NA | NA | NA | NA | NA | NA | NA |"
    ab = m.get("auroc_boot")
    cis = ci_str([ab["lo"], ab["hi"]]) if ab else "NA"
    return (f"| {nm} | {m['n']} | {m['K']} | {tr(m['t1']['found'], 2)} | {tr(m['t1']['EF'], 2)} | {pfmt(m['t1']['p_hyper'])} | "
            f"{tr(m['auroc'])} | {cis} |")


MEAS_HDR = "| ad | n | K | ilk-26 isabet (beklenen) | EF26 | hipergeometrik p | AUROC | AUROC konum-bootstrap %95 |\n|---|---|---|---|---|---|---|---|"


def sim_table(res, imp="primary", budgets=None, strats=None):
    S_ = ["S0", "S2", "S1c1", "S1c2", "S3", "S1n1", "S1n2", "S2n"] if strats is None else strats
    cs = {(r["strat"], r["k1"], r["k2"]): r for r in res["cell_summary"] if r["imp"] == imp}
    cells = res["imps"][imp]["cells"]
    lines = ["| bütçe (k1,k2) | strateji | ortalama bulunan | tur 1 isabet | tur 2 isabet | P(tur 1 >= 1 isabet) | fark (S eksi S0), koşulsuz [%95 alt; üst] | koşullu fark |", "|---|---|---|---|---|---|---|---|"]
    for b in (budgets or [(12, 14), (16, 10), (8, 18), (24, 16)]):
        for s in S_:
            r = cs[(s, b[0], b[1])]
            c = cells[(s, b)] if (s, b) in cells else cells[str((s, b))]
            if s == "S0":
                fd, fc = "-", "-"
            else:
                fd = f"{tr(c['diff'], 2)} [{tr(c['ci'][0], 2)}; {tr(c['ci'][1], 2)}]"
                fc = "NA" if c.get("diff_cond") is None else f"{tr(c['diff_cond'], 2)} [{tr(c['ci_cond'][0], 2)}; {tr(c['ci_cond'][1], 2)}]"
            lines.append(f"| ({b[0]},{b[1]}) | {s} | {tr(r['mean_found'], 2)} | {tr(r['mean_h1'], 2)} | {tr(r['mean_h2'], 2)} | {tr(r['P_h1_ge1'], 2)} | {fd} | {fc} |")
    return "\n".join(lines)


def slot_table(res, imp="primary"):
    lines = ["| bütçe | strateji | ortalama hazır kardeş (toplam) | hazır kardeş / isabet konumu | kardeş yuvası sayısı | doldurma yuvası sayısı | kardeş yuvası isabet oranı | doldurma yuvası isabet oranı | S0 tur-2 yuva isabet oranı |", "|---|---|---|---|---|---|---|---|---|"]
    cs = {(r["strat"], r["k1"], r["k2"]): r for r in res["cell_summary"] if r["imp"] == imp}
    for b in [(12, 14), (16, 10), (8, 18), (24, 16)]:
        s0 = cs[("S0", b[0], b[1])]["round2_slot_hit_rate_S0"]
        for s in ("S2", "S1c1", "S1c2", "S3"):
            r = cs[(s, b[0], b[1])]
            lines.append(f"| ({b[0]},{b[1]}) | {s} | {tr(r['mean_ready_sibs'], 2)} | {tr(r['mean_ready_sibs_per_hitpos'], 2)} | {tr(r['mean_sib_slots'], 2)} | {tr(r['mean_fill_slots'], 2)} | "
                         f"{tr(r['sib_slot_hit_rate'], 3) if r['sib_slot_hit_rate'] is not None else 'NA'} | {tr(r['fill_slot_hit_rate'], 3) if r['fill_slot_hit_rate'] is not None else 'NA'} | {tr(s0, 3)} |")
    return "\n".join(lines)


def pair_lines(res, imp="primary"):
    pr = res["imps"][imp]["pairs"]
    ex = res["imps"][imp]["pairs_extra"]
    lines = ["| bütçe | karşılaştırma | fark [%95] |", "|---|---|---|"]
    for b in [(12, 14), (16, 10), (8, 18), (24, 16)]:
        for nm in ("S2-S2n", "S2-S3", "S2n-S0", "S1c1-S1n1", "S1c2-S1n2"):
            d = pr.get(f"{nm}|{b[0]}-{b[1]}") or ex.get(f"{nm}|{b[0]}-{b[1]}")
            if d:
                lines.append(f"| ({b[0]},{b[1]}) | {nm} | {tr(d['diff'], 2)} [{tr(d['ci'][0], 2)}; {tr(d['ci'][1], 2)}] |")
    return "\n".join(lines)


def build_md_shp2(R, SH, sim):
    p = SH["primary_FL_strict"]
    d = p["decision"]
    m = p["measures"]
    t1, t2 = d["T1"], d["T2"]
    lab = LABELS[d["label_no"]]
    if d["label_no"] == 4:
        lab = lab + "; " + POWER_SENT
    pr = SH["predictions"]
    v = sim["verdict"]
    top26 = m["top26_positions"]
    L = []
    A = L.append
    A("# RESULTS_FRESH: SHP2/PTPN11 taze enzim doğrulaması, kilitli değerlendirme (adım 2)")
    A("")
    A("Etiket: keşif (taze enzim, ileriye dönük kilit). Bu belge ekip içi mühendislik kaydıdır; yarışma raporu metni değildir. SHP2 etiket tabloları CC BY-NC-ND 4.0 kaynaklıdır, bu dosya ve türev tablolar iç kullanımdır, dışarı verilmez ve GitHub'a konmaz. TEV sonuçları bu dosyada YOKTUR; ayrı iç kullanım dosyasındadır.")
    A("")
    A(f"Kayıt: kilit `KRITERLER_FRESH_2026-12-08.md` (SHA-256 {R['lock_sha256'][:16]}..., doğrulandı, değişmedi); `sim_h4.py` SHA-256 {R['verify']['sim_h4_sha256'][:16]}... (doğrulandı, değiştirilmeden içe aktarıldı); skor dosyalarının SHA-256 değerleri adım 1 kaydıyla aynıdır; etiket dosyaları yalnız bu çalıştırmada, bir kez açıldı. Dondurulmuş depo commit {R['verify'].get('repo_head')}, `git status` çıktısı: {'boş' if not R['verify'].get('repo_status') else R['verify']['repo_status']}. Değerlendirme betiği SHA-256: {R['script_sha256']}.")
    A("")
    A("## 1. Sonuç cümlesi (kilit bölüm 11 şablonu)")
    A("")
    ab = m["auroc_boot"]
    A(f"SHP2-FL (sıkı tanım): {lab}; AUROC = {tr(t2['auroc'])} [{tr(ab['lo'])}; {tr(ab['hi'])}]; ilk-26: {tr(t1['found'], 2)} isabet (rastgele beklenti 1,17); {v['label']}; "
      f"TAHMİN-1: {pr['P1_SHP2_AUROC_lt_055']['label']}; TAHMİN-3 (yalnız SHP2 bileşeni): tolere içi AUROC (etiketli tolere) = {tr(pr['P3_SHP2_half']['tol_within_auroc_labeled'])}, 0,55'in üstünde: {'evet' if pr['P3_SHP2_half']['gt_055'] else 'hayır'}. "
      f"Tek enzim, seçilim türü okuma, keşif (taze enzim, ileriye dönük kilit). Bağımsız kanıt birimi sayısı = 1 (SHP2 FL ve PTP aynı küme).")
    A("")
    A("## 2. Birincil sınama: SHP2-FL, sıkı tanım (n = %d, K = %d, %d konum)" % (m["n"], m["K"], m["n_positions"]))
    A("")
    A("| ölçü | değer | geçme koşulu | sonuç |")
    A("|---|---|---|---|")
    A(f"| T1 ilk-26 bulunan (beklenen, beraberlik kuralıyla) | {tr(t1['found'], 3)} (rastgele {tr(m['t1']['expected_random'], 3)}) | | |")
    A(f"| T1 EF26 | {tr(t1['EF26'], 2)} | >= 1,5 | {'sağlandı' if t1['EF26'] >= 1.5 else 'sağlanmadı'} |")
    A(f"| T1 hipergeometrik p (tek yönlü, beraberlik karışımı) | {pfmt(t1['p_hyper'])} | | |")
    A(f"| T1 Holm düzeltmeli p | {pfmt(t1['p_holm'])} | < 0,05 | {'sağlandı' if t1['p_holm'] < 0.05 else 'sağlanmadı'} |")
    A(f"| T1 konum-blok permütasyon p (B = 10.000, düzeltmesiz) | {pfmt(t1['p_perm'])} | < 0,05 | {'sağlandı' if t1['p_perm'] < 0.05 else 'sağlanmadı'} |")
    A(f"| **T1 sonuç** | | | **{'GEÇER' if t1['pass_'] else 'GEÇMEZ'}** |")
    A(f"| T2 AUROC (nokta) | {tr(t2['auroc'])} | >= 0,55 | {'sağlandı' if t2['auroc'] >= 0.55 else 'sağlanmadı'} |")
    A(f"| T2 AUROC konum-bootstrap %95 aralığı (2000 çekim) | {ci_str(t2['ci'])} | üst sınır >= 0,5 ise ters yön yok | {'ters yön VAR' if d['reverse'] else 'ters yön yok'} |")
    A(f"| T2 konum-blok permütasyon p (B = 10.000) | {pfmt(t2['p_perm'])} | | |")
    A(f"| T2 Holm düzeltmeli p | {pfmt(t2['p_holm'])} | < 0,05 | {'sağlandı' if t2['p_holm'] < 0.05 else 'sağlanmadı'} |")
    A(f"| **T2 sonuç** | | | **{'GEÇER' if t2['pass_'] else 'GEÇMEZ'}** |")
    A("")
    A(f"Holm ailesi m = 2 (T1 için hipergeometrik p, T2 için konum-blok permütasyon p). Permütasyon null özeti: T1 isabet ortalaması {tr(p['perm']['null_T1_mean'], 3)}, %95 yüzdeliği {tr(p['perm']['null_T1_p95'], 2)}; T2 AUROC null ortalaması {tr(p['perm']['null_T2_auc_mean'])}, %95 yüzdeliği {tr(p['perm']['null_T2_auc_p95'])}. "
      f"İlk-26 beraberlik durumu: kesin üst kümede {m['t1']['n_above']} varyant, k. sıradaki beraberlik grubunda {m['t1']['tie_group']} varyant ve {m['t1']['tie_slots']} yuva (grupta {m['t1']['hits_in_tie']} iyileştirici).")
    A("")
    A(f"**Kilit etiketi (bölüm 11, madde {d['label_no']}): {lab}**")
    A("")
    A("## 3. Güç ifadesi (kilit 6.5; sonucun yanında)")
    A("")
    A("Bu sınamanın gücü düşüktür. T1 yalnız yaklaşık 5 kat ve üstü zenginleşmeyi güvenle yakalar (p < 0,05 için en az 4 isabet; Holm'daki en küçük p için en az 5; konum-kümelenmeli null altında 5 ile 6); EF 2-3 civarında güç %8-48'dir. "
      "T2'de ICC 0,49 ve tasarım etkisi 9,6 nedeniyle, %80 güçle tespit edilebilen en küçük gerçek AUROC kümelenmeyle yaklaşık 0,615'tir (bağımsız varsayımla yaklaşık 0,537). "
      f"Bu nedenle \"uyum gösterilemedi\" türü bir sonuç, {POWER_SENT}. Aksi yönde \"uyumlu\" sonucu, zs_rank'in iyileştiricileri rastgeleden iyi sıraladığını söyler; nedenini söylemez.")
    A("")
    A("## 4. Önceden yazılmış tahminler (kilit bölüm 9; sonradan gerekçe değildir)")
    A("")
    A(f"* TAHMİN-1 (SHP2, yönlü): kilitte yazıldığı gibi, SHP2-FL'de zs_rank'in iyileştirici AUROC'u (sıkı tanım) 0,55'in ALTINDA kalacak (nokta tahmin < 0,55); olası biçimi iyileştiricilerin zararlıya benzer görünmesiydi (AUROC 0,5'in altı). Kilitteki gerekçe, yazarların beyanına dayanır (etkinlik artışının büyük ölçüde otoinhibisyon gevşemesi olduğu; burada ölçülmedi ve doğrulanmadı) ve bir mekanizma iddiası değil tahmindir. "
      f"Sonuç: AUROC nokta tahmini = {tr(t2['auroc'])}, aralık {ci_str(t2['ci'])}. **{pr['P1_SHP2_AUROC_lt_055']['label']}.** "
      f"Aralığın üst sınırı 0,5'in {'altında' if d['reverse'] else 'üstündedir'}; ters yön koşulu {'sağlandı' if d['reverse'] else 'sağlanmadı'}. Kilit gereği hangi sonuç çıkarsa çıksın otoinhibisyon ya da başka bir mekanizma cümlesi yazılmaz; bölge dağılımı yalnız etiket sayımı olarak bölüm 6'dadır.")
    A(f"* TAHMİN-2 (iç kullanım karşılaştırması, SHP2 ile TEV): yalnız iç kullanım dosyasındadır.")
    A(f"* TAHMİN-3 (H5, tolere içi AUROC > 0,55 en az bir okumada): bu dosyada yalnız SHP2 yarısı; SHP2-FL tolere içi AUROC (etiketli tolere tanımı) = {tr(pr['P3_SHP2_half']['tol_within_auroc_labeled'])}, 0,55'in üstünde: {'evet' if pr['P3_SHP2_half']['gt_055'] else 'hayır'}. İki bileşenin birleşik etiketi (TEV dahil) yalnız iç kullanım dosyasındadır.")
    A("")
    A("## 5. İkincil, betimsel ölçüler (SHP2-FL, sıkı tanım; hiçbirine ayrı p yorumu yapılmaz)")
    A("")
    t1p = m["top1pct"]
    A(f"* İlk %1 (k = {t1p['k']}): bulunan {tr(t1p['found'], 2)} (rastgele {tr(t1p['expected_random'], 2)}), EF {tr(t1p['EF'], 2)}, hipergeometrik p {pfmt(t1p['p_hyper'])} (Holm ailesine girmez).")
    A(f"* İlk %10 geri çağırma: {tr(m['top10pct_recall']['recall'], 3)} (k = {m['top10pct_recall']['k']}; beklenen 0,100).")
    A(f"* İyileştiricilerin ortalama zs yüzdeliği: {tr(m['mean_improver_percentile'], 3)} (beklenen 0,500).")
    A(f"* Spearman (zs_rank ile ortalama zenginleşme, tüm havuz): {tr(m['spearman'], 3)}.")
    A(f"* İlk-26'daki farklı konum sayısı: {top26['n_pos_lo']}" + (f" ile {top26['n_pos_hi']} arası (beraberlik grubu nedeniyle)" if top26['n_pos_hi'] != top26['n_pos_lo'] else "") +
      f"; bunlardan isabet içeren konum sayısı: {top26['hit_pos_lo']}" + (f" ile {top26['hit_pos_hi']} arası" if top26['hit_pos_hi'] != top26['hit_pos_lo'] else "") + f"; etkin konum sayısı (ters Simpson, beklenen ağırlıkla): {tr(top26['eff_positions_invsimpson'], 2)}.")
    A(f"* Uç bölgelerde (konum 1-15 ve 579-593) ilk-26 içinde beklenen varyant: {tr(top26['ends_weight_in_topk'], 2)}, bunlardan beklenen isabet: {tr(top26['ends_expected_hits_in_topk'], 2)}.")
    tw = SH.get("tolerated_within")
    if tw:
        a, b = tw["labeled_tolerated"], tw["unlabeled_tolerated_upper_half"]
        A(f"* Tolere içi AUROC: etiketli tolere (n = {a['n']}, K = {a['K']}): {tr(a['auroc'])} {ci_str([a['auroc_boot']['lo'], a['auroc_boot']['hi']]) if a.get('auroc_boot') else ''}; etiketsiz tolere (havuz zs_rank üst yarısı; n = {b['n']}, K = {b['K']}): {tr(b['auroc'])} {ci_str([b['auroc_boot']['lo'], b['auroc_boot']['hi']]) if b.get('auroc_boot') else ''}; iki tanım {tw['direction']} (0,5'e göre işaret). zs_rank her alt küme içinde yeniden sıralandı.")
    A("")
    A("### 5.1 Tanım duyarlılığı (betimsel; konum-blok permütasyon p ve bootstrap yalnız ham ve güçlü için de verilir)")
    A("")
    A(MEAS_HDR)
    A(meas_row("SIKI (karar), K = 492", m))
    for nm, key in (("ham (> 0,15), K = 656", "raw_K656"), ("güçlü (> 0,30), K = 148", "strong_K148")):
        x = SH.get(key)
        if x:
            A(meas_row(nm, x["measures"]))
    A("")
    for nm, key in (("ham", "raw_K656"), ("güçlü", "strong_K148")):
        x = SH.get(key)
        if x and "perm" in x:
            A(f"* {nm} tanım: T1 konum-blok permütasyon p = {pfmt(x['perm']['p_T1_perm'])}, T2 konum-blok permütasyon p = {pfmt(x['perm']['p_T2_perm'])} (düzeltmesiz, betimsel).")
    A("")
    A("### 5.2 Duyarlılık alt kümeleri (zs_rank her alt küme içinde yeniden sıralandı; sıkı tanım)")
    A("")
    A(MEAS_HDR)
    A(meas_row("uç bölgeler dışlandı (konum 16-578)", SH.get("sens_ends_excluded")))
    A(meas_row("tekrar sayısı >= 2", SH.get("sens_reps_ge2")))
    for nm, mm in (SH.get("region_strata") or {}).items():
        A(meas_row("bölge: " + nm, mm))
    A("")
    A("Bölge sayıları betimseldir ve mekanizma iddiası içermez. Tek bir bölge, eşik ya da alt kümenin olumlu çıkması birincil sonucun yerine geçirilemez.")
    A("")
    A("## 6. Karşılaştırma tabanları (aynı havuzda, aynı ölçülerle; betimsel, tabanlara karşı çıkarımsal test yok)")
    A("")
    bl = SH.get("baselines")
    if bl:
        A(MEAS_HDR)
        A(meas_row("zs_rank (dondurulmuş skor)", m))
        for nm in ("BLOSUM62", "SaProt_LLR", "ESM2_LLR", "ESM1v_LLR", "position_mean_zs"):
            A(meas_row(nm, bl[nm]))
        ra = bl["random_analytic"]
        cm = bl["composition_matched_random"]
        A(f"| rastgele (analitik) | {m['n']} | {m['K']} | {tr(ra['found26'], 2)} | 1,00 | | 0,500 | |")
        A(f"| mutant harfi bileşimi korunan rastgele (1000 permütasyon ortalaması) | {m['n']} | {m['K']} | {tr(cm['found26_mean'], 2)} | {tr(cm['EF26_mean'], 2)} | | {tr(cm['auroc_mean'])} | |")
        A("")
        A("Konum-ortalama zs: her varyantın zs_rank değeri kendi konumundaki havuz ortalamasıyla değiştirilir (aynı konumdaki tüm varyantlar beraberdir; beraberlik kuralı uygulanır). Bileşim-koruyan taban: iyileştirici etiketleri mutant harfi katmanları içinde karıştırıldı (kilitteki ifadenin yorumu; sapma dosyasında kayıtlıdır).")
    A("")
    A("## 7. SHP2-PTP: aynı kümenin ikinci okuması (betimsel; karar kuralına girmez, FL ile havuzlanmaz)")
    A("")
    pd_ = SH["PTP_second_readout"]
    A(MEAS_HDR)
    if pd_.get("FL_context"):
        A(meas_row("PTP, FL-bağlam skorlama, sıkı (K = 277)", pd_["FL_context"]["measures"]))
    if pd_.get("isolated"):
        A(meas_row("PTP, izole PTP skorlama (duyarlılık), sıkı", pd_["isolated"]["measures"]))
    if pd_.get("raw"):
        A(meas_row("PTP, FL-bağlam, ham (K = 334)", pd_["raw"]))
    if pd_.get("strong"):
        A(meas_row("PTP, FL-bağlam, güçlü (K = 154)", pd_["strong"]))
    pb = pd_.get("baselines_FLcontext")
    if pb:
        for nm in ("BLOSUM62", "SaProt_LLR", "ESM2_LLR", "ESM1v_LLR", "position_mean_zs"):
            A(meas_row("PTP taban: " + nm, pb[nm]))
    for nm, key in (("FL-bağlam", "FL_context"), ("izole", "isolated")):
        x = pd_.get(key)
        if x and "perm" in x:
            A(f"* PTP {nm}: T1 konum-blok permütasyon p = {pfmt(x['perm']['p_T1_perm'])}; T2 konum-blok permütasyon p = {pfmt(x['perm']['p_T2_perm'])} (düzeltmesiz, betimsel).")
    A("")
    A("## 8. (b) S2 iki turlu strateji simülasyonu (SHP2-FL, bir kez; `sim_h4.py` değiştirilmeden)")
    A("")
    A(f"Ayarlar (kilit 7.2): R = {sim['R']}, bootstrap B = {sim['B']} (konum bloğu), alt havuz %50 konum, tohumlar crc32 simülasyon {sim['seed_sim']} ve bootstrap {sim['seed_boot']}; geçerli tekrar {sim['nvalid']} (atılan {sim['dropped']}). Metrik: tur 2 sonunda kümülatif bulunan sıkı iyileştirici. Fark = S2 eksi S0, aynı tekrarda eşleşmiş; bootstrap seçimi yeniden çalıştırmaz.")
    A("")
    A("### 8.1 Karar (kilit 7.3; karar yalnız üç bütçeye uygulanır)")
    A("")
    A("| bütçe (k1,k2) | S2 eksi S0 (koşulsuz) | bootstrap alt %95 sınır | nokta fark > 0 ve alt sınır > 0 |")
    A("|---|---|---|---|")
    for b, pt_, lo_ in zip(["(12,14)", "(16,10)", "(8,18)"], v["point"], v["lower"]):
        A(f"| {b} | {tr(pt_, 3)} | {tr(lo_, 3)} | {'evet' if (pt_ > 0 and lo_ > 0) else 'hayır'} |")
    A("")
    A(f"Nokta farkı <= 0 olan bütçe sayısı: {v['nonpos_budgets']}. **Kilit etiketi: {v['label']}.**")
    A("")
    A("Güç notu (kilit 7.4): tek enzimde +1 büyüklüğünde bir farkın bootstrap alt sınırının sıfırın üstüne çıkması zor beklenir; bu bir güven aralığı kanıtı değildir. 'Belirsiz' sonucu bir başarısızlık değil tasarımın gücünün yansımasıdır; 'ölü' sonucu ise yalnız nokta tahminin iki bütçede <= 0 olduğunu söyler.")
    A("")
    A("### 8.2 Tüm hücreler (sıkı tanım; S1, S3 ve etiketsiz ikizler yalnız betimsel, karar dışı)")
    A("")
    A(sim_table(sim, "primary"))
    A("")
    A("Toplam 40 bütçesi (24,16) bir duyarlılık satırıdır ve kurala girmez.")
    A("")
    A("### 8.3 Yuva türü ve hazır kardeş sayıları")
    A("")
    A(slot_table(sim, "primary"))
    A("")
    A("### 8.4 Etiket geri bildirimi etkisi ve S3 karşılaştırması (betimsel)")
    A("")
    A(pair_lines(sim, "primary"))
    A("")
    A("### 8.5 Ham ve güçlü tanımlarla S2 (duyarlılık; kurala girmez)")
    A("")
    for dn, nm in (("raw", "ham (K = 656)"), ("strong", "güçlü (K = 148)")):
        cs = sim["imps"][dn]["cells"]
        A(f"* {nm}: " + "; ".join(f"({b[0]},{b[1]}): S2 eksi S0 = {tr(cs[('S2', b)]['diff'], 2)} [{tr(cs[('S2', b)]['ci'][0], 2)}; {tr(cs[('S2', b)]['ci'][1], 2)}]" for b in [(12, 14), (16, 10), (8, 18), (24, 16)]))
    A("")
    A("## 9. Sınırlar (kilit bölüm 12'den, kısaca)")
    A("")
    A("Seçilim türü okuma (kinetik ölçüm değil). Tek enzim, tek küme; SHP2 FL ve PTP bağımsız kanıt birimi değildir ve hiçbir sonuç enzimler arası genelleme kanıtı değildir. İyileştiriciler konumlarda yoğun kümelenir (ICC 0,49); hipergeometrik p iyimserdir, konum-blok permütasyonu ve bootstrap betimsel güvencedir ve bootstrap seçim kuralını yeniden çalıştırmaz. Sıkı tanım ve 0,15 eşiği ekibin seçimidir. Yapı: tek bir AlphaFold modeli, kinaz ortağı modellenmedi. Aygıt: GPU / float16 (adım 1). Simülasyonda her ölçülmüş varyant test edilebilir sayılır. Bu bir MCR-C kanıtı değildir; MCR-C etiketleri açılmadı.")
    A("")
    A("## 10. Çalıştırma kaydı")
    A("")
    A(f"Başlangıç {R['started']}, bitiş {R['finished']}, toplam {tr(R['seconds'], 0)} s. Python {R['versions']['python']}, numpy {R['versions']['numpy']}, pandas {R['versions']['pandas']}, scipy {R['versions']['scipy']}. Permütasyon B = {B_PERM}, bootstrap B = {B_BOOT}, bileşim permütasyonu {N_COMP}. Alt analiz hataları: {'yok' if not R['errors'] else ', '.join(R['errors'].keys())}.")
    return "\n".join(L)


def build_md_tev(R, TV, sim):
    p = TV["primary_Sal25_imp2x"]
    d = p["decision"]
    m = p["measures"]
    t1, t2 = d["T1"], d["T2"]
    lab = LABELS[d["label_no"]].replace("SHP2", "TEV")
    if d["label_no"] == 4:
        lab = lab + "; " + POWER_SENT
    pre, suf = "[İÇ KULLANIM, dışa açılamaz] ", " (TEV: K = 29, 15 konum; güç düşük)"
    pr = TV["predictions"]
    v = sim["verdict"]
    L = []
    A = L.append
    A("# İÇ KULLANIM, DIŞA AÇILAMAZ (DAHILI): TEV proteaz (Sal25) ikincil değerlendirme")
    A("")
    A("Bu dosya Align Foundation Veri Kullanım Anlaşması ile Zenodo CC BY 4.0 işareti arasındaki uyumsuzluk çözülene kadar hiçbir dış belgede kullanılamaz, alıntılanamaz, özetlenemez, tablo ya da şekil olarak gösterilemez; GitHub'a konmaz. TEV sonuçları SHP2'nin sonuç cümlesini değiştirmez ve onunla havuzlanmaz. Etiket: keşif (taze enzim, ileriye dönük kilit); kilit bölüm 8.")
    A("")
    A(f"Havuz: konum 1-221 (yapı kapsamı 1LVM A), birincil okuma Sal25, KARAR tanımı imp2x (WT'den en az iki kat), n = {m['n']}, K = {m['K']}, {m['n_pos_with_imp']} iyileştirici konum.")
    A("")
    A("## 1. Sonuç cümlesi")
    A("")
    ab = m["auroc_boot"]
    A(f"{pre}TEV (Sal25, imp2x): {lab}; AUROC = {tr(t2['auroc'])} [{tr(ab['lo'])}; {tr(ab['hi'])}]; ilk-26: {tr(t1['found'], 2)} isabet (rastgele beklenti 0,21); {v['label'].replace('SHP2', 'TEV')}{suf}.")
    A("")
    A("## 2. Birincil ölçüler (T1, T2; Holm ailesi TEV için ayrıdır, m = 2)")
    A("")
    A(f"| ölçü | değer | koşul | sonuç |\n|---|---|---|---|")
    A(f"| T1 ilk-26 bulunan | {tr(t1['found'], 3)} (rastgele {tr(m['t1']['expected_random'], 3)}) | | |")
    A(f"| T1 EF26 | {tr(t1['EF26'], 2)} | >= 1,5 | {'sağlandı' if t1['EF26'] >= 1.5 else 'sağlanmadı'} |")
    A(f"| T1 hipergeometrik p | {pfmt(t1['p_hyper'])} | | |")
    A(f"| T1 Holm düzeltmeli p | {pfmt(t1['p_holm'])} | < 0,05 | {'sağlandı' if t1['p_holm'] < 0.05 else 'sağlanmadı'} |")
    A(f"| T1 konum-blok permütasyon p | {pfmt(t1['p_perm'])} | < 0,05 | {'sağlandı' if t1['p_perm'] < 0.05 else 'sağlanmadı'} |")
    A(f"| T1 sonuç | | | {'GEÇER' if t1['pass_'] else 'GEÇMEZ'} |")
    A(f"| T2 AUROC | {tr(t2['auroc'])} {ci_str(t2['ci'])} | >= 0,55 | {'sağlandı' if t2['auroc'] >= 0.55 else 'sağlanmadı'} |")
    A(f"| T2 konum-blok permütasyon p | {pfmt(t2['p_perm'])} | | |")
    A(f"| T2 Holm düzeltmeli p | {pfmt(t2['p_holm'])} | < 0,05 | {'sağlandı' if t2['p_holm'] < 0.05 else 'sağlanmadı'} |")
    A(f"| T2 sonuç | | | {'GEÇER' if t2['pass_'] else 'GEÇMEZ'} (ters yön: {'VAR' if d['reverse'] else 'yok'}) |")
    A("")
    t1p = m["top1pct"]
    A(f"İlk %1 (k = {t1p['k']}): bulunan {tr(t1p['found'], 2)}, EF {tr(t1p['EF'], 2)}, p {pfmt(t1p['p_hyper'])}. İlk %10 geri çağırma {tr(m['top10pct_recall']['recall'], 3)}. İyileştirici ortalama yüzdeliği {tr(m['mean_improver_percentile'], 3)}. Spearman (zs_rank ile delta_Sal25) {tr(m['spearman'], 3)}. İlk-26 farklı konum {m['top26_positions']['n_pos_lo']}-{m['top26_positions']['n_pos_hi']}, isabet konumu {m['top26_positions']['hit_pos_lo']}-{m['top26_positions']['hit_pos_hi']}.")
    A("")
    A("Güç (kilit 8): T1 için p < 0,05 ve p < 0,025'in ikisinde de en az 2 isabet gerekir (konum-kümelenmeli null altında 2 ve 3); T2 için tasarım etkisi 3,4, kümelenmeyle %80 güçle tespit edilebilen en küçük AUROC yaklaşık 0,78. 'Uyum gösterilemedi' sonucu orta düzey bir zenginleşmeyi dışlamaz.")
    A("")
    A("## 3. Tahminler (iç kullanım)")
    A("")
    A(f"* TAHMİN-2: SHP2-FL AUROC ({tr(pr['P2_SHP2_lt_TEV']['shp2_auroc'])}) TEV Sal25 AUROC'tan ({tr(pr['P2_SHP2_lt_TEV']['tev_auroc'])}) düşük olacak: **{pr['P2_SHP2_lt_TEV']['label']}** (TEV aralığı çok geniştir; yalnız betimsel).")
    A(f"* TAHMİN-3 (H5): tolere içi AUROC (etiketli tolere tanımı) iki okumanın en az birinde 0,55'in üstünde olacak. SHP2-FL: {tr(pr['P3_SHP2_half']['tol_within_auroc_labeled'])} (0,55'in üstünde: {'evet' if pr['P3_SHP2_half']['gt_055'] else 'hayır'}); TEV: {tr(pr['P3_TEV_half']['tol_within_auroc_labeled'])} (0,55'in üstünde: {'evet' if pr['P3_TEV_half']['gt_055'] else 'hayır'}). Birleşik (iki bileşen): **{pr['P3_combined_H5']['label']}**.")
    A("")
    tw = TV.get("tolerated_within")
    if tw:
        a, b = tw["labeled_tolerated"], tw["unlabeled_tolerated_upper_half"]
        A(f"Tolere içi AUROC: etiketli tolere (n = {a['n']}, K = {a['K']}): {tr(a['auroc'])}; etiketsiz tolere (üst yarı; n = {b['n']}, K = {b['K']}): {tr(b['auroc'])}; iki tanım {tw['direction']}.")
        A("")
    A("## 4. Duyarlılık ve taban çizgileri (betimsel)")
    A("")
    A(MEAS_HDR)
    A(meas_row("zs_rank, Sal25 imp2x", m))
    for nm, mm in (TV.get("other_reads") or {}).items():
        A(meas_row("TEV " + nm, mm))
    bl = TV.get("baselines")
    if bl:
        for nm in ("BLOSUM62", "SaProt_LLR", "ESM2_LLR", "ESM1v_LLR", "position_mean_zs"):
            A(meas_row("taban: " + nm, bl[nm]))
        cm = bl["composition_matched_random"]
        A(f"| bileşim-koruyan rastgele | {m['n']} | {m['K']} | {tr(cm['found26_mean'], 2)} | {tr(cm['EF26_mean'], 2)} | | {tr(cm['auroc_mean'])} | |")
    A("")
    A("## 5. S2 simülasyonu (TEV, bir kez)")
    A("")
    A(f"R = {sim['R']}, B = {sim['B']}, geçerli tekrar {sim['nvalid']} (atılan {sim['dropped']}). Karar: **{v['label'].replace('SHP2', 'TEV')}** (nokta farklar (12,14), (16,10), (8,18): {', '.join(tr(x, 2) for x in v['point'])}; alt sınırlar {', '.join(tr(x, 2) for x in v['lower'])}).")
    A("")
    A(sim_table(sim, "primary"))
    A("")
    A(slot_table(sim, "primary"))
    A("")
    A("Kilit 8: 50% alt havuzda yaklaşık 7-8 iyileştirici konum olduğundan tur 1'de hiç isabet bulunmama olasılığı yüksektir; en olası sonuç belirsizdir ve tek başına bilgi taşımaz.")
    return "\n".join(L)


if __name__ == "__main__":
    R, SH, TV, sim_res, tev_sim, fl, tv = main()
    sfx = "" if not DRY else "_dryrun"
    md = build_md_shp2(R, SH, sim_res)
    with open(RESD + f"RESULTS_FRESH{sfx}.md", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(md + "\n")
    with open(RESD + f"RESULTS_FRESH{sfx}.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(jclean(dict(R, SHP2=SH)), fh, ensure_ascii=False, indent=1)
    mdt = build_md_tev(R, TV, tev_sim)
    with open(RESD + f"RESULTS_FRESH_TEV_DAHILI{sfx}.md", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(mdt + "\n")
    with open(RESD + f"RESULTS_FRESH_TEV_DAHILI{sfx}.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(jclean(dict(label="DAHILI: İÇ KULLANIM, DIŞA AÇILAMAZ", lock_sha256=R["lock_sha256"], TEV=TV, errors=TV.get("errors"))), fh, ensure_ascii=False, indent=1)
    log("yazildi:", RESD)
    log("toplam", round(time.time() - T0), "s")
