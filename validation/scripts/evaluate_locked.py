# -*- coding: utf-8 -*-
"""KILITLI analiz: KRITERLER_2026-12-08.md (sha256 7e095771...f938) uygulamasi.
Degerlendirici betigi. Esik/k/iyilestirici tanimi/skor kurali DEGISTIRILMEZ.
Calistirma: D:\\ISEF2\\_scratch\\nb_env\\Scripts\\python.exe -I evaluate_locked.py
"""
import json, math, zlib, hashlib, sys
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import hypergeom, rankdata, spearmanr, combine_pvalues

ROOT = r"D:/ISEF2/Plan/Dis_Dogrulama"
CRIT = ROOT + "/KRITERLER_2026-12-08.md"
EXPECT_SHA = "7e095771d9b4331e86094e69efe7bd5fa6abd83de025204d6ce843ecfceaf938"
sha = hashlib.sha256(open(CRIT, "rb").read()).hexdigest()
assert sha == EXPECT_SHA, "ölçüt dosyası değişmiş!"

THR_PRIMARY = 1.5
THR_SENS = [1.0, 2.0]
K_TOP_P1 = 26
FRAC_P1_PCT = 0.01
FRAC_P2 = 0.10
KS = 8
NBOOT = 2000
SEED_STR = "ISEF2|Dis_Dogrulama|P2_cluster_bootstrap|2026-12-08"
SEED = zlib.crc32(SEED_STR.encode("utf-8"))

SCORES = ["zs_rank", "blosum62", "sap_llr", "esm2_llr", "esm1v_llr"]
SCORE_TR = {"zs_rank": "zs_rank (hazır skor)", "blosum62": "BLOSUM62", "sap_llr": "SaProt LLR",
            "esm2_llr": "ESM-2 LLR", "esm1v_llr": "ESM-1v LLR"}


# ---------------------------------------------------------------- yardimcilar
def ceil_frac(frac, n):
    return int(math.ceil(round(frac * n, 9)))


def topk_stats(score, y, k):
    """Beraberlik kuralı (etiketsiz, önceden sabit): k. sıradaki beraberlik grubu içinde
    seçim rastgele (eşit olasılıklı) kabul edilir; bulunan sayı = beraberlik üzerinden beklenen değer,
    p ve S_k tam olarak beraberlik dağılımı üzerinden ortalanır (Monte Carlo yok)."""
    score = np.asarray(score, float); y = np.asarray(y, int)
    n = len(y); K = int(y.sum()); k = int(min(k, n))
    order = np.sort(score)[::-1]
    v = order[k - 1]
    above = score > v
    tie = score == v
    n_above = int(above.sum()); h_above = int(y[above].sum())
    t = int(tie.sum()); m = int(y[tie].sum()); r = k - n_above
    js = np.arange(0, min(m, r) + 1)
    pj = hypergeom.pmf(js, t, m, r)
    ok = pj > 0
    js, pj = js[ok], pj[ok]
    exp_hits = h_above + float((js * pj).sum())
    p_one = float(sum(w * hypergeom.sf(h_above + j - 1, n, K, k) for j, w in zip(js, pj)))
    p_none = float(sum(w for j, w in zip(js, pj) if h_above + j == 0))
    expected = k * K / n
    return dict(n=n, K=K, k=k, hits=exp_hits, hits_min=h_above + int(js.min()), hits_max=h_above + int(js.max()),
                tie_at_cutoff=(t > r), expected=expected,
                EF=(exp_hits / k) / (K / n) if K > 0 else float("nan"),
                excess=exp_hits - expected, p=p_one, S_k=1.0 - p_none)


def auroc(score, y):
    y = np.asarray(y, int)
    if y.sum() == 0 or y.sum() == len(y):
        return float("nan")
    r = rankdata(score)
    n1 = int(y.sum()); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def holm(pdict):
    items = sorted(pdict.items(), key=lambda kv: kv[1])
    m = len(items); adj = {}; run = 0.0
    for i, (name, p) in enumerate(items):
        a = min(1.0, (m - i) * p); run = max(run, a); adj[name] = run
    return adj


def jclean(o):
    if isinstance(o, dict): return {str(k): jclean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [jclean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        f = float(o); return None if (math.isnan(f) or math.isinf(f)) else f
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o


# ---------------------------------------------------------------- veri
go = pd.read_csv(ROOT + "/scores/GOase_scores.csv")
bs = pd.read_csv(ROOT + "/scores/B_scores.csv")
bp = pd.read_csv(ROOT + "/scores/B_panels.csv")

checks = {}
# zs_rank tutarlılığı: ölçülmüş küme içinde LLR sıra toplamı
zs_go = rankdata(go.sap_llr) + rankdata(go.esm2_llr) + rankdata(go.esm1v_llr)
checks["GOase_zs_rank_recomputed_maxabsdiff"] = float(np.abs(zs_go - go.zs_rank.values).max())
mx = 0.0
for pid, g in bs.groupby("panel_id"):
    z = rankdata(g.sap_llr) + rankdata(g.esm2_llr) + rankdata(g.esm1v_llr)
    mx = max(mx, float(np.abs(z - g.zs_rank.values).max()))
checks["B_zs_rank_recomputed_maxabsdiff"] = mx
checks["GOase_n"] = int(len(go)); checks["GOase_unique_variants"] = int(go.variant.nunique())
checks["B_rows"] = int(len(bs))
checks["criteria_sha256_ok"] = True
checks["seed_string"] = SEED_STR; checks["seed_crc32"] = SEED
for thr in [1.0, 1.5, 2.0]:
    checks[f"GOase_K_ge_{thr}"] = int((go.ratio >= thr).sum())
# iyilestirici tanimi tutarliligi (good15 sutunu ile)
checks["GOase_good15_matches_ratio"] = bool(((go.ratio >= 1.5).astype(int) == go.good15).all())
checks["B_good15_matches_ratio"] = bool(((bs.ratio >= 1.5).astype(int) == bs.good15).all())


# ---------------------------------------------------------------- P1
def p1_block(thr):
    y = (go.ratio.values >= thr).astype(int)
    n = len(y); K = int(y.sum())
    k1 = K_TOP_P1; k2 = ceil_frac(FRAC_P1_PCT, n)
    out = {"thr": thr, "n": n, "K": K, "k26": k1, "k_top1pct": k2, "methods": {}}
    for s in SCORES:
        sc = go[s].values
        a = topk_stats(sc, y, k1); b = topk_stats(sc, y, k2)
        out["methods"][s] = dict(top26=a, top1pct=b, auroc=auroc(sc, y),
                                 spearman=float(spearmanr(sc, go.ratio.values).correlation),
                                 S_k8=topk_stats(sc, y, min(KS, n))["S_k"])
    out["methods"]["random"] = dict(
        top26=dict(hits=k1 * K / n, expected=k1 * K / n, EF=1.0, p=1.0, excess=0.0),
        top1pct=dict(hits=k2 * K / n, expected=k2 * K / n, EF=1.0, p=1.0, excess=0.0),
        auroc=0.5, S_k8=1 - hypergeom.pmf(0, n, K, min(KS, n)))
    return out


P1 = {thr: p1_block(thr) for thr in [THR_PRIMARY] + THR_SENS}
# GOase iyilestirici siralari (betimsel)
rk = go.zs_rank.rank(ascending=False, method="average")
imp = go[go.ratio >= 1.5].copy(); imp["rank_desc_avg"] = rk[imp.index]
P1_improvers = imp[["variant", "ratio", "zs_rank", "rank_desc_avg"]].sort_values("ratio", ascending=False).to_dict("records")

# ---------------------------------------------------------------- P2
rng_state = np.random.default_rng(SEED)


def panel_table(df, thr, score):
    rows = []
    for pid, g in df.groupby("panel_id", sort=True):
        y = (g.ratio.values >= thr).astype(int)
        n = len(y); K = int(y.sum())
        info = dict(panel_id=pid, enzyme=g.enzyme.iloc[0], tier=g.tier.iloc[0], n=n, K=K,
                    eligible=(K >= 1 and (n - K) >= 1))
        if info["eligible"]:
            k = ceil_frac(FRAC_P2, n)
            st = topk_stats(g[score].values, y, k)
            kk = min(KS, n)
            st8 = topk_stats(g[score].values, y, kk)
            info.update(k=k, hits=st["hits"], expected=st["expected"], excess=st["excess"],
                        EF=st["EF"], p_panel=st["p"], tie_at_cutoff=st["tie_at_cutoff"],
                        auroc=auroc(g[score].values, y), S_k=st8["S_k"], k_S=kk,
                        spearman=float(spearmanr(g[score].values, g.ratio.values).correlation))
        rows.append(info)
    return rows


def boot_ci(cluster_means, seed):
    rng = np.random.default_rng(seed)
    a = np.asarray(cluster_means, float); c = len(a)
    if c == 0: return None
    draws = rng.integers(0, c, size=(NBOOT, c))
    bm = a[draws].mean(axis=1)
    return dict(mean=float(a.mean()), lo=float(np.percentile(bm, 2.5)), hi=float(np.percentile(bm, 97.5)),
                p_boot_le0=float((np.sum(bm <= 0) + 1) / (NBOOT + 1)), n_clusters=int(c),
                n_distinct_boot_means=int(len(np.unique(np.round(bm, 12)))))


def p2_block(df, thr, label):
    out = {"thr": thr, "set": label, "methods": {}}
    for s in SCORES:
        rows = panel_table(df, thr, s)
        el = [r for r in rows if r["eligible"]]
        by_enz = {}
        for r in el: by_enz.setdefault(r["enzyme"], []).append(r["excess"])
        cm = [float(np.mean(v)) for v in by_enz.values()]
        ci = boot_ci(cm, SEED) if cm else None
        # betimsel: tum panel ortalamasi, Fisher birlestirmesi
        fisher = None
        if el:
            ps = [max(r["p_panel"], 1e-300) for r in el]
            fisher = float(combine_pvalues(ps, method="fisher")[1])
        out["methods"][s] = dict(panels=rows, n_panels_total=len(rows), n_panels_included=len(el),
                                 n_enzymes_included=len(by_enz), enzyme_means=dict(zip(by_enz.keys(), cm)),
                                 boot=ci, fisher_p=fisher,
                                 mean_excess_over_panels=float(np.mean([r["excess"] for r in el])) if el else None)
    return out


prim = bs[bs.tier == "T1"]
P2 = {thr: p2_block(prim, thr, "T1 (birincil)") for thr in [THR_PRIMARY] + THR_SENS}
P2_T2 = {thr: p2_block(bs, thr, "T1+T2 (ek)") for thr in [THR_PRIMARY] + THR_SENS}


# ---------------------------------------------------------------- karar
def decide(p1blk, p2blk, label):
    z1 = p1blk["methods"]["zs_rank"]["top26"]
    b2 = p2blk["methods"]["zs_rank"]
    boot = b2["boot"]
    res = dict(label=label)
    p1 = z1["p"]
    res["P1_p_raw"] = p1; res["P1_EF26"] = z1["EF"]; res["P1_hits"] = z1["hits"]
    if boot is None:
        res.update(P2_estimable=False, P2_mean=None, P2_lo=None, P2_p_raw=None)
        p2 = 1.0
    else:
        res.update(P2_estimable=True, P2_mean=boot["mean"], P2_lo=boot["lo"], P2_hi=boot["hi"], P2_p_raw=boot["p_boot_le0"])
        p2 = boot["p_boot_le0"]
    adj = holm({"P1": p1, "P2": p2})
    res["holm_adj"] = adj
    res["P1_uyumlu"] = bool(z1["EF"] >= 1.5 and adj["P1"] < 0.05)
    res["P2_uyumlu"] = bool(boot is not None and boot["mean"] > 0 and boot["lo"] > 0)
    # P2 icin P-degeri ayrica Fisher (betimsel, korumaci) ile Holm
    f = b2["fisher_p"]
    if f is not None:
        adj2 = holm({"P1": p1, "P2": f})
        res["alt_holm_with_fisher_P2"] = adj2
        res["alt_P1_uyumlu_fisher"] = bool(z1["EF"] >= 1.5 and adj2["P1"] < 0.05)
    if res["P1_uyumlu"] and res["P2_uyumlu"]:
        res["verdict"] = "hazır skor, hiç görülmemiş wet-lab verisinde WT'den iyi varyantları rastgeleden daha iyi sıraladı"
    elif res["P1_uyumlu"]:
        res["verdict"] = "yalnız P1 (GOase) için uyumlu"
    elif res["P2_uyumlu"]:
        res["verdict"] = "yalnız P2 (çok enzimli) için uyumlu"
    else:
        res["verdict"] = "bu veride uyum gösterilemedi"
    return res


DEC = {thr: decide(P1[thr], P2[thr], f"esik>={thr}") for thr in P1}
DEC_T2 = {thr: decide(P1[thr], P2_T2[thr], f"esik>={thr}, T1+T2") for thr in P1}

# ---------------------------------------------------------------- dislanan paneller dokumu
reasons = bp.exclusion_reason_T1.fillna("ELIGIBLE").astype(str).str.split(":").str[0].str.split("(").str[0].value_counts().to_dict()
excl_summary = dict(total_rows=int(len(bp)), by_reason_T1=reasons,
                    eligible_T1=int((bp.included_primary_T1 == 1).sum()),
                    eligible_T2_only=int((bp.included_supplementary_T2_only == 1).sum()))

# ---------------------------------------------------------------- gorulmus set baglami (B_yerel_envanter.md 3.2, birebir)
seen_ctx = {
    "kaynak": "D:/ISEF2/Plan/Cozum/veri_taramasi/B_yerel_envanter.md bolum 3.2 (birebir kopya; görülmüş set, doğrulama sayılmaz)",
    "etiket": ">=1,0x iyilestirici; hazir skor zs_rank; beraberlik bozma: veri sirasi",
    "rows": [
        ["SrIRED", "0,635", "1 / 0,77", "3 / 1,91", "7 / 4,98", "0,374"],
        ["PafA kcat", "0,678", "1 / 1,22", "5 / 3,05", "11 / 7,93", "0,467"],
        ["PafA kcat/KM (cMUP)", "0,689", "1 / 1,46", "4 / 3,65", "10 / 9,50", "0,469"],
        ["PafA kcat/KM (MeP)", "0,768", "0 / 0,32", "1 / 0,81", "5 / 2,10", "0,639"],
        ["PafA kchem", "0,591", "1 / 0,72", "1 / 1,79", "7 / 4,66", "0,351"],
        ["BglB-556", "0,710", "1 / 0,83", "4 / 2,07", "12 / 5,38", "0,541"],
        ["PjxA (model-öncelikli)", "0,617", "2 / 1,14", "3 / 2,86", "10 / 7,43", "0,349"],
        ["GDH (3 pozitif)", "0,946", "2 / 0,26", "3 / 0,65", "3 / 1,70", "0,665"],
        ["NucB-tekli", "0,709", "0 / 0,08", "0 / 0,19", "1 / 0,50", "0,500"],
    ],
    "cols": ["Set", "AUROC", "Ilk-4 (bulunan/beklenen)", "Ilk-10", "Ilk-26", "Spearman"],
}

result = dict(criteria_sha256=sha, seed=SEED, seed_string=SEED_STR, checks=checks,
              tie_rule="k. siradaki beraberlik grubunda secim rastgele kabul edilir; bulunan = beklenen deger, p ve S_k beraberlik dagilimi uzerinden tam ortalama",
              P1={str(k): v for k, v in P1.items()}, P1_improvers_ge15=P1_improvers,
              P2={str(k): v for k, v in P2.items()}, P2_T1plusT2_supplementary={str(k): v for k, v in P2_T2.items()},
              decision={str(k): v for k, v in DEC.items()}, decision_T1plusT2={str(k): v for k, v in DEC_T2.items()},
              panel_exclusion_summary=excl_summary, seen_context=seen_ctx)
json.dump(jclean(result), open(ROOT + "/RESULTS_evaluate.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


# ---------------------------------------------------------------- Markdown (Turkce)
def f(x, d=3):
    if x is None: return "-"
    if isinstance(x, float) and (math.isnan(x)): return "-"
    return f"{x:.{d}f}".replace(".", ",")


def fp(x):
    if x is None: return "-"
    if x < 1e-3: return f"{x:.2e}".replace(".", ",")
    return f(x, 4)


L = []
A = L.append
A("# Dış doğrulama: kilitli analiz sonuçları (KEŞİF etiketli)")
A("")
A(f"Ölçüt dosyası: `KRITERLER_2026-12-08.md`, sha256 `{sha}` (doğrulandı, değiştirilmedi). Betik: `work/evaluate_locked.py`. Eşik 1,5, k=26 / %1 / ⌈0,10n⌉ / min(8,n), skor kuralı ve panel kümesi değiştirilmedi. Sonuç hangi yönde çıktıysa aynen yazılmıştır. Ekip içi belgedir, yarışma raporu metni değildir.")
A("")
d = DEC[THR_PRIMARY]
A("## 0. Karar (kilitli kural)")
A("")
A(f"**{d['verdict']}**")
A("")
A(f"* P1 (GOase): ilk 26'da {f(d['P1_hits'],2)} iyileştirici, EF26 = {f(d['P1_EF26'],2)}, ham p = {fp(d['P1_p_raw'])}, Holm sonrası p = {fp(d['holm_adj']['P1'])}. P1 uyumlu: **{'EVET' if d['P1_uyumlu'] else 'HAYIR'}**.")
if d["P2_estimable"]:
    A(f"* P2 (çok enzimli, {P2[THR_PRIMARY]['methods']['zs_rank']['n_panels_included']} panel / {P2[THR_PRIMARY]['methods']['zs_rank']['n_enzymes_included']} enzim): ortalama fazlalık = {f(d['P2_mean'],3)}, küme-bootstrap %95 GA = [{f(d['P2_lo'],3)}; {f(d['P2_hi'],3)}]. P2 uyumlu: **{'EVET' if d['P2_uyumlu'] else 'HAYIR'}**.")
else:
    A("* P2: ölçüme giren panel yok, hesaplanamadı. P2 uyumlu: **HAYIR**.")
A("")
A("**Önemli yorum notu (verdiktin okunuşu).** Kilitli kural mekanik olarak 'yalnız P2 için uyumlu' etiketini veriyor, ama bu etiket zayıf bir kanıttır: (i) P2'nin bootstrap GA'sı yalnız 2 kümeden (2 enzim) gelir; GA fiilen iki enzimin fazlalıklarının alt-üst sınırıdır (0,686 ve 1,500) ve iki ortalama da pozitif olduğu için alt sınır 0'ın üstünde çıkar; bu bir belirsizlik ölçüsü değildir. (ii) Fazlalıklar küçük sayılardan gelir: O54728'de (12 tekli) ilk 2'de 2 bulundu, beklenen 0,5 (panel p 0,046); Q51559'da (105 tekli) ilk 11'de 1 bulundu, beklenen 0,31 (panel p 0,28). Panel p'lerinin Fisher birleşimi 0,069'dur. (iii) P2'nin Holm p-değeri bootstrap'ın en küçük olası değeri olduğu için (0,0005) mekanik olarak küçüktür. (iv) Büyük, bağımsız ve bu soruya gerçekten güç sağlayan P1 (GOase) hiç iyileştirici bulamadı (K = 4). (v) Üç tekil LLR de P2'de zs_rank ile aynı fazlalığı veriyor (1,093; sıralama bilgisi esasen tek modelden geliyor, ayırt edilemiyor). Dürüst özet: P1 uyumsuz (veri çok düşük güçlü), P2 kurala göre uyumlu ama 2 panelden; bu veri bir 'uyum' iddiasını taşımaz, 'uyumsuzluk' iddiasını da taşımaz.")
A("")
A("**Sıralama bilgisi (betimsel, karar kuralına girmez):** GOase'da zs_rank AUROC = 0,866 (iyileştiriciler n=6685 içinde 174., 378., 452., 2584. sırada; ilk %1 = ilk 67'ye hiçbiri girmedi). Yani skor iyileştiricileri üst %2,6-%6,8'e koyuyor (3/4), ama ilk-26 (laboratuvar bütçesi) ölçütünde hiçbiri yok. Bu AUROC, bazı kısmi sıralama bilgisi olduğunu düşündürür; P1'in kilitli ölçütü (ilk 26) ise bunu yakalamıyor.")
A("")

# ---- P1
g1 = P1[THR_PRIMARY]
A("## 1. P1: GOase GOh1052 (Sci Data 2026), 6.685 tekli, iyileştirici = oran >= 1,5")
A("")
A(f"n = {g1['n']}, K = {g1['K']} iyileştirici ({', '.join(r['variant']+' '+f(r['ratio'],2) for r in P1_improvers)}). Beklenen (rastgele, ilk 26) = {f(26*g1['K']/g1['n'],4)}; ilk %1 = {g1['k_top1pct']} varyant, beklenen {f(g1['k_top1pct']*g1['K']/g1['n'],3)}.")
A("")
A("| Yöntem | İlk 26 bulunan | beklenen | EF26 | tek yönlü hipergeometrik p | İlk %1 (67) bulunan | EF | p | AUROC | S_8 | Spearman |")
A("|---|---|---|---|---|---|---|---|---|---|---|")
for s in SCORES:
    m = g1["methods"][s]
    A(f"| {SCORE_TR[s]} | {f(m['top26']['hits'],2)} | {f(m['top26']['expected'],4)} | {f(m['top26']['EF'],2)} | {fp(m['top26']['p'])} | {f(m['top1pct']['hits'],2)} | {f(m['top1pct']['EF'],2)} | {fp(m['top1pct']['p'])} | {f(m['auroc'],3)} | {f(m['S_k8'],4)} | {f(m['spearman'],3)} |")
r_ = g1["methods"]["random"]
A(f"| rastgele (beklenti) | {f(r_['top26']['hits'],4)} | {f(r_['top26']['expected'],4)} | 1,00 | 1 | {f(r_['top1pct']['hits'],3)} | 1,00 | 1 | 0,500 | {f(r_['S_k8'],4)} | 0 |")
A("")
A("İyileştiricilerin hazır skordaki sırası (n = 6685 içinde, 1 = en iyi; beraberlik ortalama sıra):")
A("")
A("| Varyant | oran | zs_rank | sıra |")
A("|---|---|---|---|")
for r in P1_improvers:
    A(f"| {r['variant']} | {f(r['ratio'],2)} | {f(r['zs_rank'],1)} | {f(r['rank_desc_avg'],1)} |")
A("")
A("Beraberlik: ilk 26 sınırında (zs_rank 19890) iki varyant eşit ama ikisi de içeride; sınırda belirsizlik yok." if not g1["methods"]["zs_rank"]["top26"]["tie_at_cutoff"] else "Not: ilk-26 sınırında beraberlik var; beklenen değer kuralı uygulandı.")
A("")

# ---- P2
A("## 2. P2: çok enzimli paneller (birincil katman T1), iyileştirici = oran >= 1,5")
A("")
ex = excl_summary
A(f"Panel eleme özeti (B_panels.csv, {ex['total_rows']} satır): UYGUN T1 = {ex['eligible_T1']}, yalnız-T2 ek = {ex['eligible_T2_only']}. Elenme nedenleri (T1): " + "; ".join(f"{k} {v}" for k, v in ex["by_reason_T1"].items() if k != "ELIGIBLE") + ".")
b2 = P2[THR_PRIMARY]["methods"]["zs_rank"]
A(f"Ölçüme giren: {b2['n_panels_included']} panel / {b2['n_enzymes_included']} enzim (küme = UniProt; Track B üç enzimin ayrı kümede olduğunu bildirdi). 'En az bir iyileştirici ve bir iyileştirici-olmayan' şartıyla ayrıca dışarıda kalan T1 paneli: {b2['n_panels_total']-b2['n_panels_included']}.")
A("")
A("| Panel | Enzim | n | K (>=1,5) | k=⌈0,10n⌉ | bulunan | beklenen | fazlalık | EF | panel p | AUROC | S_k (k) | Spearman |")
A("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in b2["panels"]:
    if r["eligible"]:
        A(f"| {r['panel_id'].replace('|','/')} | {r['enzyme']} | {r['n']} | {r['K']} | {r['k']} | {f(r['hits'],2)} | {f(r['expected'],3)} | {f(r['excess'],3)} | {f(r['EF'],2)} | {fp(r['p_panel'])} | {f(r['auroc'],3)} | {f(r['S_k'],3)} ({r['k_S']}) | {f(r['spearman'],3)} |")
    else:
        A(f"| {r['panel_id'].replace('|','/')} | {r['enzyme']} | {r['n']} | {r['K']} | - | dışarıda (şart sağlanmadı) | | | | | | | |")
A("")
A("Yöntemlere göre P2 (aynı metrik, aynı paneller):")
A("")
A("| Yöntem | ortalama fazlalık | bootstrap %95 GA (2000, seed crc32=" + str(SEED) + ") | bootstrap ham p (<=0) | Fisher p (betimsel) | panel AUROC ort. |")
A("|---|---|---|---|---|---|")
for s in SCORES:
    m = P2[THR_PRIMARY]["methods"][s]
    bt = m["boot"]
    aur = np.nanmean([r["auroc"] for r in m["panels"] if r["eligible"]]) if m["n_panels_included"] else float("nan")
    A(f"| {SCORE_TR[s]} | {f(bt['mean'],3)} | [{f(bt['lo'],3)}; {f(bt['hi'],3)}] | {fp(bt['p_boot_le0'])} | {fp(m['fisher_p'])} | {f(float(aur),3)} |")
A("| rastgele | 0 (tanım gereği) | - | - | - | 0,500 |")
A("")
A("Not: bootstrap tanımı = enzim (UniProt) kümesi başına panel fazlalıklarının ortalaması, kümeler 2000 kez yerine koyarak çekilir, ortalamaların yüzdelik %2,5-%97,5 aralığı. 2 kümeyle yalnız {a,a}, {a,b}, {b,b} ortalamaları mümkündür; GA fiilen iki enzim ortalamasının aralığıdır ve istatistiksel bir belirsizlik ölçüsü sayılmamalıdır.")
A("")

# ---- Holm
A("## 3. Çoklu karşılaştırma (Holm) ve karar")
A("")
A(f"P1 ham p = {fp(d['P1_p_raw'])}. P2 için ölçütte p-değeri tanımlı değil; en yakın sadık seçim: bootstrap tek yönlü p = (ortalama <= 0 olan çekim sayısı + 1)/(2000 + 1) = {fp(d['P2_p_raw'])}. Holm düzeltilmiş: P1 {fp(d['holm_adj']['P1'])}, P2 {fp(d['holm_adj']['P2'])}.")
if "alt_holm_with_fisher_P2" in d:
    A(f"Duyarlılık (betimsel): P2 p-değeri yerine panel hipergeometrik p'lerinin Fisher birleşimi kullanılırsa Holm: P1 {fp(d['alt_holm_with_fisher_P2']['P1'])}, P2 {fp(d['alt_holm_with_fisher_P2']['P2'])}; P1 uyumlu: {'EVET' if d['alt_P1_uyumlu_fisher'] else 'HAYIR'}.")
A("")
A("Karar etiketi (kilitli kural, birincil seçimle): **" + d["verdict"] + "**.")
A("")

# ---- duyarlilik
A("## 4. Duyarlılık: iyileştirici eşiği 1,0 ve 2,0 (karar etiketi DEĞİŞTİRMEZ, betimsel)")
A("")
A("| Eşik | GOase K | ilk-26 bulunan (beklenen) | EF26 | p | AUROC | P2 panel/enzim | P2 ort. fazlalık | P2 %95 GA | karar (kural uygulanırsa) |")
A("|---|---|---|---|---|---|---|---|---|---|")
for thr in [THR_PRIMARY] + THR_SENS:
    z = P1[thr]["methods"]["zs_rank"]; m = P2[thr]["methods"]["zs_rank"]; dd = DEC[thr]
    bt = m["boot"]
    ci = f"[{f(bt['lo'],3)}; {f(bt['hi'],3)}]" if bt else "-"
    A(f"| >= {str(thr).replace('.',',')} | {P1[thr]['K']} | {f(z['top26']['hits'],2)} ({f(z['top26']['expected'],3)}) | {f(z['top26']['EF'],2)} | {fp(z['top26']['p'])} | {f(z['auroc'],3)} | {m['n_panels_included']}/{m['n_enzymes_included']} | {f(bt['mean'],3) if bt else '-'} | {ci} | {dd['verdict']} |")
A("")
A("Baz çizgiler (eşik başına, ilk-26 EF / P2 ortalama fazlalık):")
A("")
A("| Eşik | " + " | ".join(SCORE_TR[s] for s in SCORES) + " |")
A("|---|" + "---|" * len(SCORES))
for thr in [THR_PRIMARY] + THR_SENS:
    cells = []
    for s in SCORES:
        z = P1[thr]["methods"][s]["top26"]; bt = P2[thr]["methods"][s]["boot"]
        cells.append(f"EF26 {f(z['EF'],2)} / fazlalık {f(bt['mean'],3) if bt else '-'}")
    A(f"| >= {str(thr).replace('.',',')} | " + " | ".join(cells) + " |")
A("")

# ---- T2
A("## 5. Ek (birincil değil): T2 katmanını (PSEN1, P49768) da içeren P2")
A("")
A("| Eşik | panel/enzim | ortalama fazlalık | %95 GA | not |")
A("|---|---|---|---|---|")
for thr in [THR_PRIMARY] + THR_SENS:
    m = P2_T2[thr]["methods"]["zs_rank"]; bt = m["boot"]
    A(f"| >= {str(thr).replace('.',',')} | {m['n_panels_included']}/{m['n_enzymes_included']} | {f(bt['mean'],3) if bt else '-'} | {('['+f(bt['lo'],3)+'; '+f(bt['hi'],3)+']') if bt else '-'} | T2: EnzyExtractDB dışlamada kullanılmadı; birincil analize girmez |")
A("")
pa = [r for r in P2_T2[THR_PRIMARY]["methods"]["zs_rank"]["panels"] if r["panel_id"].startswith("VMH|P49768")]
if pa and pa[0]["eligible"]:
    r = pa[0]
    A(f"P49768 paneli (n={r['n']}, K={r['K']}): bulunan {f(r['hits'],2)}, beklenen {f(r['expected'],3)}, AUROC {f(r['auroc'],3)}.")
A("")

# ---- gorulmus
A("## 6. Bağlam: daha önce görülmüş setler (görülmüş set, doğrulama sayılmaz)")
A("")
A("Kaynak: `Plan/Cozum/veri_taramasi/B_yerel_envanter.md` bölüm 3.2, birebir kopya. Etiket >= 1,0x iyileştirici; beraberlik bozma sırası veri sırası. Bu tablo yeni hesap değildir ve karar kuralına girmez.")
A("")
A("| " + " | ".join(seen_ctx["cols"]) + " |")
A("|" + "---|" * len(seen_ctx["cols"]))
for r in seen_ctx["rows"]:
    A("| " + " | ".join(r) + " |")
A("")

# ---- GOase overlap
ovj = json.load(open(ROOT + "/work/GOase_seen_overlap.json"))
A("## 6b. GOase dizisinin görülmüş dizilerle örtüşmesi (değerlendirici eki, bilgilendirici)")
A("")
A(f"Track A bu kontrolü yapamadığını bildirmişti; `work/E_goase_overlap.py` ile GOh1052 ebeveyn dizisi (665 aa) Track B'nin 22.595 benzersiz görülmüş dizisine karşı Smith-Waterman ile tarandı (B3_cluster_lib: BLOSUM62, 11/1). Sonuç: kimlik>=%30 ve kapsama>=%50 isabeti {ovj['identcov_hits']}, E<=1e-5 isabeti {ovj['E_hits']}, üçünü birden sağlayan (v2.2 kuralı) {ovj['v22_and_hits']} dizi. En iyi isabet: kimlik %{ovj['best5'][0]['ident']*100:.1f}, kapsama %{ovj['best5'][0]['cov']*100:.1f}, E = 0, kaynaklar {', '.join(ovj['best5'][0]['sources'])} (MCKcat ve EnzyExtractDB'de galaktoz oksidaz dizileri var). Yani GOase ENZİMİ, ölçütün kendi küme kuralına göre görülmüş enzimlerle örtüşüyor (ikincil setler için konan kural bu; birincil set için ölçüt yalnız 'etiketler hiç görülmemiş' diyor). Etkisi: hazır skor eğitimsiz (sıfır-atış) olduğu ve bu taramanın ETİKETLERİ hiçbir yerde kullanılmadığı için skor tarafında döngüsellik yoktur; ancak 'enzim ailesi hiç görülmemiş' ifadesi GOase için DOĞRU DEĞİL, yalnız 'bu deneyin etiketleri hiç görülmemiş' doğrudur. Dil modelleri GOase dizilerini ön eğitimde görmüş olabilir.")
A("")

# ---- kontroller / sinirlar
A("## 7. Kontroller ve sınırlar")
A("")
A(f"* zs_rank yeniden hesaplandı (ölçülmüş küme içinde sap+esm2+esm1v rankdata toplamı): GOase maksimum fark {checks['GOase_zs_rank_recomputed_maxabsdiff']}, B panelleri {checks['B_zs_rank_recomputed_maxabsdiff']}.")
A(f"* İyileştirici sayıları (GOase): >=1,0: {checks['GOase_K_ge_1.0']}, >=1,5: {checks['GOase_K_ge_1.5']}, >=2,0: {checks['GOase_K_ge_2.0']}. good15 sütunu oranla tutarlı: GOase {checks['GOase_good15_matches_ratio']}, B {checks['B_good15_matches_ratio']}.")
A("* Beraberlik kuralı (değerlendirici tarafından sabitlendi, etiketsiz): k. sıradaki beraberlik grubunda seçim rastgele kabul edilir; bulunan sayı bu durumda beklenen değerdir, p ve S_k beraberlik dağılımı üzerinden tam ortalanır. BLOSUM62 çok sayıda beraberlik içerdiğinden onun 'ilk 26'sı' fiilen beraberlik dağılımıdır.")
A("* P2 için p-değeri ölçütte tanımsızdı; bootstrap tek yönlü p (ve duyarlılık olarak Fisher) kullanıldı, bu bir sapmadır, bkz. `SAPMA_evaluate.md`.")
A("* Birincil panel yalnız 2 kümedir, bu yüzden P2 bir popülasyon çıkarımı değil, iki panelin betimidir. Panel seçimi (T1) küme kuralının 'VE' okumasına dayanır (bkz. `SAPMA_B.md` madde 3); literal 'VEYA' okumasıyla T1 panel sayısı 0'dır ve P2 hesaplanamazdı.")
A("* Veri sınırları: lizat tahlili/tek substrat/seçilim yanlılığı; VenusMutHub 'activity' birimleri standart değil, oran WT'ye göre göreli; dil modelleri bu dizileri ön eğitimde görmüş olabilir (etiketleri değil); GOase lisansı doğrulanamadı (iç kullanım); bu bir MCR-C kanıtı değildir.")
open(ROOT + "/RESULTS_evaluate.md", "w", encoding="utf-8").write("\n".join(L) + "\n")
print("OK", SEED)
print(json.dumps(jclean({"decision": {k: v for k, v in DEC.items()}}), ensure_ascii=False, indent=1))
