# -*- coding: utf-8 -*-
"""KILITLI analiz: KRITERLER_AmiE_2026-12-08.md (sha256 8fccb8b3...a37ef) uygulamasi.
Esik, k, iyilestirici tanimi, varyant kumesi, beraberlik kurali, Holm ailesi ve karar sozlugu DEGISTIRILMEZ.
Calistirma (hafif ortam, GPU yok):
  D:\\ISEF2\\_scratch\\nb_env\\Scripts\\python.exe -I evaluate_amie_locked.py
Girdi: scores/AmiE_scores_{ACT,PR,IB}.csv (skorlama adimi), AmiE_labels_long.csv (etiket tablosu, capraz denetim).
"""
import json, math, zlib, hashlib
import numpy as np, pandas as pd
from scipy.stats import hypergeom, rankdata, spearmanr, binom

ROOT = r"D:/ISEF2/Plan/Dis_Dogrulama/AmiE"
CRIT = ROOT + "/KRITERLER_AmiE_2026-12-08.md"
EXPECT_SHA = "8fccb8b3f5c6fc1450bb4580feb1dd761f21ef4c8936250de7ae91f1d84a37ef"
sha = hashlib.sha256(open(CRIT, "rb").read()).hexdigest()
assert sha == EXPECT_SHA, "olcut dosyasi degismis"

SUBS = ["ACT", "PR", "IB"]
SUB_TR = {"ACT": "ACT (asetamid)", "PR": "PR (propiyonamid)", "IB": "IB (izobutiramid)"}
K_TOP = 26
FRAC_P1 = 0.01
KS = 8
NBOOT = 2000
SEED_STR = "ISEF2|AmiE|konum_bootstrap|2026-12-08"
SEED = zlib.crc32(SEED_STR.encode("utf-8"))
ZLB = {"ACT": -1.3, "PR": -0.8, "IB": -0.6}
TERM_LO, TERM_HI = (1, 15), (323, 341)
SCORES = ["zs_rank", "blosum62", "sap_llr", "esm2_llr", "esm1v_llr"]
SCORE_TR = {"zs_rank": "zs_rank (hazır skor)", "blosum62": "BLOSUM62", "sap_llr": "SaProt LLR",
            "esm2_llr": "ESM-2 LLR", "esm1v_llr": "ESM-1v LLR"}
# kilit bolum 3.5 / 8 skor-bagimsiz beklenen degerler (capraz denetim)
EXPECT_N = {"ACT": 6289, "PR": 6291, "IB": 6228}
EXPECT_K = {"ACT": dict(primary=88, D0=306, D2=15, DR=76), "PR": dict(primary=120, D0=328, D2=47, DR=104),
            "IB": dict(primary=483, D0=1394, D2=142, DR=424)}
EXPECT_SUB = {"ACT": dict(U=(5666, 35), E=(6189, 88), O=(4350, 50)),
              "PR": dict(U=(5670, 72), E=(6191, 120), O=(4632, 86)),
              "IB": dict(U=(5621, 315), E=(6128, 479), O=(4494, 366))}


# ------------------------------------------------------------------ yardimcilar
def ceil_frac(frac, n):
    return int(math.ceil(round(frac * n, 9)))


def topk_stats(score, y, k):
    """Beraberlik kurali: k. siradaki beraberlik grubunda secim esit olasilikli rastgele; bulunan = beklenen
    isabet; p ve S_k beraberlik dagilimi uzerinden tam hipergeometrik karisim (Monte Carlo yok)."""
    score = np.asarray(score, float); y = np.asarray(y, int)
    n = len(y); K = int(y.sum()); k = int(min(k, n))
    v = np.sort(score)[::-1][k - 1]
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
    return dict(n=n, K=K, k=k, hits=exp_hits, hits_min=h_above + int(js.min()), hits_max=h_above + int(js.max()),
                tie_at_cutoff=bool(t > r), tie_group_size=t, expected=k * K / n,
                EF=(exp_hits / k) / (K / n) if K > 0 else float("nan"), p=p_one, S_k=1.0 - p_none)


def auroc(score, y):
    y = np.asarray(y, int)
    n1 = int(y.sum()); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = rankdata(score)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def spear(a, b):
    if len(a) < 3:
        return float("nan")
    return float(spearmanr(a, b).correlation)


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
        f_ = float(o); return None if (math.isnan(f_) or math.isinf(f_)) else f_
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o


def is_terminal(pos):
    pos = np.asarray(pos)
    return ((pos >= TERM_LO[0]) & (pos <= TERM_LO[1])) | ((pos >= TERM_HI[0]) & (pos <= TERM_HI[1]))


# ------------------------------------------------------------------ veri ve capraz denetim
data = {s: pd.read_csv(f"{ROOT}/scores/AmiE_scores_{s}.csv") for s in SUBS}
lab = pd.read_csv(f"{ROOT}/AmiE_labels_long.csv")
checks = {"criteria_sha256_ok": True, "seed_string": SEED_STR, "seed_crc32": SEED}
for s in SUBS:
    d = data[s]
    L = lab[lab.substrate == s].set_index("variant")
    assert len(d) == EXPECT_N[s] and d.variant.is_unique and set(d.variant) == set(L.index)
    d["terminal"] = is_terminal(d.position).astype(int)
    d["zeta_lab"] = L.loc[d.variant, "zeta"].values
    assert np.allclose(d.zeta_lab.values, d.zeta.values)
    # etiketler: kilit tanimina gore bagimsiz yeniden hesap
    prim = (d.zeta > 0.15).astype(int); d0 = (d.zeta > 0).astype(int); d2 = (d.zeta > 0.30).astype(int)
    dr = ((d.zeta > 0.15) & (d.zeta_rep1 > 0.15) & (d.zeta_rep2 > 0.15)).astype(int)
    d["y_primary"], d["y_D0"], d["y_D2"], d["y_DR"] = prim, d0, d2, dr
    for nm, col in [("primary", "imp_primary"), ("D0", "imp_gt0"), ("D2", "imp_gt030"), ("DR", "imp_gt015_both_reps")]:
        assert (d["y_" + nm].values == L.loc[d.variant, col].values).all(), (s, nm)
        assert int(d["y_" + nm].sum()) == EXPECT_K[s][nm], (s, nm, int(d["y_" + nm].sum()))
    # alt kume maskeleri
    d["m_U"] = 1 - d.terminal.values
    d["m_E"] = 1 - L.loc[d.variant, "enzyarena_own"].values
    d["m_O"] = L.loc[d.variant, "reliable_reads"].values
    assert (d.terminal.values == L.loc[d.variant, "terminal"].values).all()
    for nm, (en, ek) in EXPECT_SUB[s].items():
        mk = d["m_" + nm].values == 1
        assert int(mk.sum()) == en and int(d.y_primary[mk].sum()) == ek, (s, nm, int(mk.sum()), int(d.y_primary[mk].sum()))
    # dosyadaki U/E/O bayraklari etiket tablosuyla tutarli mi (U=1 uc bolge, E=1 ornekte, O=1 guvenilir)
    assert (d.U.values == d.terminal.values).all() and (d.E.values == 1 - d.m_E.values).all() and (d.O.values == d.m_O.values).all()
    # zs_rank yeniden hesap (tum olcum kumesi icinde)
    z = rankdata(d.sap_llr) + rankdata(d.esm2_llr) + rankdata(d.esm1v_llr)
    checks[f"{s}_zs_rank_maxabsdiff"] = float(np.abs(z - d.zs_rank.values).max())
    assert checks[f"{s}_zs_rank_maxabsdiff"] < 1e-9
    checks[f"{s}_n"] = int(len(d)); checks[f"{s}_positions"] = int(d.position.nunique())
    checks[f"{s}_K"] = EXPECT_K[s]
    checks[f"{s}_nan_in_scores"] = int(d[SCORES + ["zeta"]].isna().sum().sum())


def subset_scores(d, mask):
    """Alt kume icinde zs_rank ve tek-model siralari yeniden uretilir; BLOSUM62 ve LLR'ler ham degerdir."""
    g = d[mask].copy()
    g["zs_rank"] = rankdata(g.sap_llr) + rankdata(g.esm2_llr) + rankdata(g.esm1v_llr)
    return g


# ------------------------------------------------------------------ konum bootstrap (varyantlar konum kumesinde)
POS_ALL = np.arange(1, 342)
_rng = np.random.default_rng(SEED)
BOOT_DRAWS = _rng.integers(0, len(POS_ALL), size=(NBOOT, len(POS_ALL)))   # her tekrar 341 konum, yerine koymali
BOOT_COUNTS = np.stack([np.bincount(row, minlength=len(POS_ALL)) for row in BOOT_DRAWS])  # konum basina cekim sayisi


def boot_ci(g, score, y, zeta, zlb=None):
    """Konum-bootstrap: cekilen konumlarin tum varyantlari (cekim sayisi kadar kopya) ile AUROC ve Spearman.
    Skor degerleri sabit tutulur (alt kume ici siralar bir kez uretilir); ranklar her tekrarda yeniden alinir."""
    pos_idx = g.position.values.astype(int) - 1
    sc = g[score].values; yy = np.asarray(y); zz = np.asarray(zeta)
    ok_lb = None if zlb is None else (zz > zlb)
    a_list, s_list, sl_list = [], [], []
    for b in range(NBOOT):
        cnt = BOOT_COUNTS[b][pos_idx]
        ridx = np.repeat(np.arange(len(g)), cnt)
        a_list.append(auroc(sc[ridx], yy[ridx]))
        s_list.append(spear(sc[ridx], zz[ridx]))
        if ok_lb is not None:
            rr = ridx[ok_lb[ridx]]
            sl_list.append(spear(sc[rr], zz[rr]))
    def q(v):
        v = np.asarray(v, float); v = v[~np.isnan(v)]
        return None if len(v) == 0 else dict(lo=float(np.percentile(v, 2.5)), hi=float(np.percentile(v, 97.5)), n_valid=int(len(v)))
    out = dict(auroc=q(a_list), spearman_all=q(s_list))
    if ok_lb is not None:
        out["spearman_above_lb"] = q(sl_list)
    return out


# ------------------------------------------------------------------ olcu blogu
def measures(g, ycol, with_boot=False, zlb=None):
    y = g[ycol].values.astype(int); n = len(y); K = int(y.sum())
    k1 = K_TOP; k2 = ceil_frac(FRAC_P1, n)
    out = {"n": n, "K": K, "k26": k1, "k_top1pct": k2, "methods": {}}
    zeta = g.zeta.values
    for s in SCORES:
        sc = g[s].values
        m = dict(top26=topk_stats(sc, y, k1), top1pct=topk_stats(sc, y, k2),
                 auroc=auroc(sc, y), spearman_all=spear(sc, zeta),
                 S_k8=topk_stats(sc, y, KS)["S_k"])
        if zlb is not None:
            ab = zeta > zlb
            m["spearman_above_lb"] = spear(sc[ab], zeta[ab]); m["n_above_lb"] = int(ab.sum())
        if with_boot:
            m["boot"] = boot_ci(g, s, y, zeta, zlb)
        out["methods"][s] = m
    out["random"] = dict(top26_expected=k1 * K / n, top1pct_expected=k2 * K / n, EF=1.0, auroc=0.5,
                         S_k8=1 - hypergeom.pmf(0, n, K, min(KS, n)))
    return out


# ------------------------------------------------------------------ calistirma
RES = {s: {} for s in SUBS}
top26_lists = {}
terminal_desc = {}
for s in SUBS:
    d = data[s]
    RES[s]["primary"] = measures(d, "y_primary", with_boot=True, zlb=ZLB[s])
    for nm in ["D0", "D2", "DR"]:
        RES[s][nm] = measures(d, "y_" + nm)
    for nm in ["U", "E", "O"]:
        g = subset_scores(d, d["m_" + nm].values == 1)
        RES[s][nm] = measures(g, "y_primary", with_boot=(nm == "U"))
    # betimsel: ilk-26 icerigi, uc bolge yogunlasmasi, farkli konum
    sc = d.zs_rank.values
    v = np.sort(sc)[::-1][K_TOP - 1]
    above = d[d.zs_rank > v]; tied = d[d.zs_rank == v]
    r = K_TOP - len(above)
    if len(tied) == r:
        top = pd.concat([above, tied])
    else:
        top = above
    tie_flag = len(tied) != r
    top = top.sort_values("zs_rank", ascending=False)
    top26_lists[s] = [dict(variant=x.variant, position=int(x.position), zs_rank=float(x.zs_rank), zeta=float(x.zeta),
                           improver=int(x.y_primary), terminal=int(x.terminal)) for x in top.itertuples()]
    # tum 5 skor icin ilk 26 uc-bolge sayisi (beklenen, beraberlikte tam) ve zs_rank icin farkli konum
    term_stats = {}
    for sname in SCORES:
        st = topk_stats(d[sname].values, d.terminal.values, K_TOP)
        term_stats[sname] = dict(terminal_expected_in_top26=st["hits"], random_expectation=K_TOP * d.terminal.sum() / len(d),
                                 p_enrich=st["p"], tie_at_cutoff=st["tie_at_cutoff"])
    # iyilestiricilerin uc bolgede payi (skor-bagimsiz) ve zs_rank ile uc/uc-disi ayrimi
    imp = d[d.y_primary == 1]
    terminal_desc[s] = dict(
        n_terminal=int(d.terminal.sum()), frac_terminal=float(d.terminal.mean()),
        improvers_terminal=int(imp.terminal.sum()), improvers_total=int(len(imp)),
        top26_zs_rank=dict(variants=top26_lists[s], tie_unresolved=bool(tie_flag),
                           distinct_positions=int(top.position.nunique()), n_listed=int(len(top)),
                           terminal_count=int(top.terminal.sum()),
                           terminal_positions=sorted(set(int(p) for p in top[top.terminal == 1].position)),
                           improvers_listed=int(top.y_primary.sum()),
                           improver_distinct_positions=int(top[top.y_primary == 1].position.nunique()),
                           improver_positions=sorted(set(int(p) for p in top[top.y_primary == 1].position))),
        per_score=term_stats,
        mean_zs_rank_pct_terminal=float((rankdata(d.zs_rank)[d.terminal.values == 1] / len(d)).mean()),
    )

# ------------------------------------------------------------------ Holm ve karar
p_raw = {s: RES[s]["primary"]["methods"]["zs_rank"]["top26"]["p"] for s in SUBS}
adj = holm(p_raw)
passed = {}
for s in SUBS:
    t26 = RES[s]["primary"]["methods"]["zs_rank"]["top26"]
    passed[s] = bool(t26["EF"] >= 1.5 and adj[s] < 0.05)
n_pass = sum(passed.values())
SENT_SINGLE = "Tek enzim, tek küme (bağımsız enzim sayısı = 1); enzim ve IB etiketleri ekibin görülmüş setlerinde vardır; sonuç enzimler arası genelleme kanıtı değildir."
SENT_POWER_NULL = ("Güç notu: ACT ve PR'de ilk-26 sınaması yalnız büyük zenginleşmeyi (EF yaklaşık 6-8 ve üstü) güvenle yakalar; "
                   "EF 3 civarında güç %10-20'dir. Bu nedenle bu sonuç gücün altındadır ve orta düzey zenginleşmeyi dışlamaz.")
if passed["ACT"] and passed["PR"]:
    label = "uyumlu, iki yeni etiketli okumada"
    extra = ("ACT ve PR aynı enzimin birbiriyle ilişkili iki okumasıdır (ζ korelasyonu r = 0,83); bağımsız kanıt birimi iki'den fazla sayılmaz.")
elif n_pass >= 2:
    label = "uyumlu (çoğunluk), ancak yeni etiketli kanıt tek substrattan gelir; IB önceden skorlanmış olabilir"
    extra = ""
elif n_pass == 1:
    who = [s for s in SUBS if passed[s]][0]
    label = f"kısmi: yalnız {who}"
    extra = "Görülmemiş etiketlerde uyum gösterilemedi." if who == "IB" else ""
else:
    label = "bu veride uyum gösterilemedi"
    extra = "Bölüm 6'daki güç notu geçerlidir: orta düzey zenginleşme dışlanmadı."
DECISION = dict(label=label, passed=passed, holm_adj=adj, p_raw=p_raw, extra_sentence=extra, n_pass=n_pass,
                mandatory_single_cluster=SENT_SINGLE, mandatory_power=SENT_POWER_NULL,
                ib_status="IB: önceden skorlanmış olası (kilit bölüm 4)")

# ------------------------------------------------------------------ guc tablosu capraz denetim (kilit bolum 6)
POWER = {}
for s in SUBS:
    n = RES[s]["primary"]["n"]; K = RES[s]["primary"]["K"]
    row = {}
    for alpha_name, alpha in [("p<0.0167", 0.0167), ("p<0.05", 0.05)]:
        h = next(h for h in range(0, 27) if hypergeom.sf(h - 1, n, K, 26) < alpha)
        row[alpha_name] = dict(min_hits=h, EF_needed=(h / 26) / (K / n))
    h1 = row["p<0.0167"]["min_hits"]
    row["power"] = {f"EF={ef}": float(binom.sf(h1 - 1, 26, min(1.0, ef * K / n))) for ef in [3, 5, 8, 10]}
    POWER[s] = row

result = dict(criteria_sha256=sha, checks=checks, decision=DECISION, substrates=RES, terminal_descriptive=terminal_desc,
              power_recomputed=POWER, ties_note="Beraberlik kuralı kilit bölüm 5; BLOSUM62 için ilk 26 ve ilk %1 sınırı büyük bir beraberlik grubunu keser, beklenen isabet ve tam karışım p kullanıldı.",
              random_expectation_top26={s: RES[s]["primary"]["random"]["top26_expected"] for s in SUBS},
              bootstrap=dict(n_boot=NBOOT, seed=SEED, seed_string=SEED_STR,
                             note="341 konum yerine koymalı çekilir; skorlar (alt küme içi sıralar) sabit; AUROC ortalama sıra; "
                                  "Spearman tüm ölçüm kümesinde ve ζ alt sınırı üstünde."))
json.dump(jclean(result), open(ROOT + "/RESULTS_AmiE.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


# ------------------------------------------------------------------ Markdown (Turkce)
def f(x, d=3):
    if x is None or (isinstance(x, float) and math.isnan(x)): return "-"
    return f"{x:.{d}f}".replace(".", ",")


def fp(x):
    if x is None: return "-"
    if x < 1e-3: return f"{x:.2e}".replace(".", ",")
    return f(x, 4)


def ci(c):
    return "-" if not c else f"[{f(c['lo'], 3)}; {f(c['hi'], 3)}]"


M = []
A = M.append
A("# AmiE dış doğrulaması: kilitli analiz sonuçları (KEŞİF etiketli)")
A("")
A(f"Ölçüt dosyası: `KRITERLER_AmiE_2026-12-08.md`, sha256 `{sha}` (doğrulandı, değiştirilmedi). Betik: `work/evaluate_amie_locked.py`. Eşik ζ > 0,15, k = 26 ve ⌈0,01 n⌉, varyant kümesi, beraberlik kuralı, Holm ailesi ve karar sözlüğü değiştirilmemiştir. Sonuç hangi yönde çıktıysa aynen yazılmıştır. Ekip içi belgedir, yarışma raporu metni değildir.")
A("")
A("## 0. Karar (sabit sözlük, bölüm 7)")
A("")
A(f"**{label}**")
A("")
if extra:
    A(extra); A("")
A(SENT_SINGLE); A("")
A("IB etiketi: önceden skorlanmış olası (kilit bölüm 4); IB sonucu görülmemiş-veri iddiasının dayanağı sayılmaz.")
A("")
A("| Substrat | n | K | beklenen (rastgele, ilk 26) | bulunan | EF26 | ham p | Holm p | geçer (EF26 ≥ 1,5 ve Holm p < 0,05) |")
A("|---|---|---|---|---|---|---|---|---|")
for s in SUBS:
    t = RES[s]["primary"]["methods"]["zs_rank"]["top26"]
    A(f"| {SUB_TR[s]} | {t['n']} | {t['K']} | {f(t['expected'], 3)} | {f(t['hits'], 2)} | {f(t['EF'], 2)} | {fp(t['p'])} | {fp(adj[s])} | {'EVET' if passed[s] else 'HAYIR'} |")
A("")
A(f"Beraberlik: zs_rank için ilk-26 sınırında beraberlik yoktur (" + ", ".join(f"{s}: {'var' if RES[s]['primary']['methods']['zs_rank']['top26']['tie_at_cutoff'] else 'yok'}" for s in SUBS) + "); ilk-%1 sınırında: " + ", ".join(f"{s}: {'var' if RES[s]['primary']['methods']['zs_rank']['top1pct']['tie_at_cutoff'] else 'yok'}" for s in SUBS) + ".")
A("")
A("### Güç ifadesi (bölüm 6, sonuçla birlikte tekrarlanır)")
A("")
A("Rastgele seçimde ilk 26'da beklenen iyileştirici: ACT 0,364; PR 0,496; IB 2,016. Tek yönlü hipergeometrik p < 0,0167 için gereken en az isabet ve EF26 karşılığı: ACT 3 (8,25), PR 3 (6,05), IB 6 (2,98). Güç, gerçek EF = 3 için ACT 0,09, PR 0,18, IB 0,59; EF = 5 için 0,27, 0,46, 0,97; EF = 8 için 0,57, 0,78, 1,00. Bu nedenle ACT veya PR'de bir sıfır sonucu orta düzey bir zenginleşmeyi (EF yaklaşık 3-5) DIŞLAMAZ; yalnız büyük zenginleşmeyi (EF yaklaşık 8 ve üstü) dışlamaya yaklaşır. IB'de sıfır sonucu EF yaklaşık 5 ve üstünü dışlar, EF yaklaşık 3'ü ise yalnız yaklaşık %59 güçle yakalar; ayrıca IB önceden skorlanmış olabilir. Konum kümelenmesi yok sayıldığı için gerçek güç biraz daha düşüktür. Birincil karar ilk-26'ya bağlıdır; ilk %1 ve AUROC daha güçlüdür ama kararı değiştirmez.")
A("")
A("Bu çalıştırmada yeniden hesaplanan güç tablosu (ikili terimli yaklaşık, kilit tablosunun doğrulaması):")
A("")
A("| | ACT | PR | IB |")
A("|---|---|---|---|")
A("| p < 0,0167 için en az isabet (EF) | " + " | ".join(f"{POWER[s]['p<0.0167']['min_hits']} ({f(POWER[s]['p<0.0167']['EF_needed'], 2)})" for s in SUBS) + " |")
A("| p < 0,05 için en az isabet (EF) | " + " | ".join(f"{POWER[s]['p<0.05']['min_hits']} ({f(POWER[s]['p<0.05']['EF_needed'], 2)})" for s in SUBS) + " |")
for ef in [3, 5, 8, 10]:
    A(f"| Güç, gerçek EF = {ef} | " + " | ".join(f(POWER[s]['power'][f'EF={ef}'], 2) for s in SUBS) + " |")
A("")
A(SENT_POWER_NULL)
A("")

# ---- birincil
A("## 1. Birincil sonuç ve ikincil ölçüler, tüm yöntemler (iyileştirici ζ > 0,15)")
for s in SUBS:
    g1 = RES[s]["primary"]
    A("")
    A(f"### {SUB_TR[s]}: n = {g1['n']}, K = {g1['K']} ({f(100 * g1['K'] / g1['n'], 2)}%); ilk %1 = {g1['k_top1pct']} varyant")
    A("")
    A("Yüksek skor = iyi. Beklenen = rastgele seçimde beklenen sayı. Beraberlikte bulunan değer beklenen isabettir. İlk %1 betimseldir ve Holm ailesine girmez. AUROC ve Spearman için konum-bootstrap %95 GA (2000 tekrar, 341 konum).")
    A("")
    A("| Yöntem | İlk 26 bulunan | beklenen | EF26 | p (tek yönlü) | İlk %1 bulunan | beklenen | EF1% | p | AUROC [GA] | S_8 | Spearman tüm [GA] | Spearman ζ>alt sınır [GA] |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for sn in SCORES:
        m = g1["methods"][sn]; a = m["top26"]; b = m["top1pct"]; bt = m["boot"]
        A(f"| {SCORE_TR[sn]} | {f(a['hits'], 2)} | {f(a['expected'], 3)} | {f(a['EF'], 2)} | {fp(a['p'])} | {f(b['hits'], 2)} | {f(b['expected'], 2)} | {f(b['EF'], 2)} | {fp(b['p'])} | {f(m['auroc'], 3)} {ci(bt['auroc'])} | {f(m['S_k8'], 4)} | {f(m['spearman_all'], 3)} {ci(bt['spearman_all'])} | {f(m['spearman_above_lb'], 3)} {ci(bt.get('spearman_above_lb'))} |")
    r = g1["random"]
    A(f"| rastgele (analitik) | {f(r['top26_expected'], 3)} | {f(r['top26_expected'], 3)} | 1,00 | 1 | {f(r['top1pct_expected'], 2)} | {f(r['top1pct_expected'], 2)} | 1,00 | 1 | 0,500 | {f(r['S_8'] if 'S_8' in r else r['S_k8'], 4)} | 0 | 0 |")
    m = g1["methods"]["zs_rank"]
    A("")
    A(f"ζ alt sınırı {f(ZLB[s], 1)}: alt sınırın üstünde {m['n_above_lb']} varyant. Not: ilk-26 sınırındaki beraberlik grubu boyutu (zs_rank) = {m['top26']['tie_group_size']}, BLOSUM62 = {g1['methods']['blosum62']['top26']['tie_group_size']}; hits aralığı zs_rank [{m['top26']['hits_min']}; {m['top26']['hits_max']}], BLOSUM62 [{g1['methods']['blosum62']['top26']['hits_min']}; {g1['methods']['blosum62']['top26']['hits_max']}].")
    A("")
    td = terminal_desc[s]["top26_zs_rank"]
    A(f"zs_rank ilk 26 içindeki farklı konum sayısı: {td['distinct_positions']} (listelenen {td['n_listed']} varyant); uç bölgede (1-15, 323-341) olan: {td['terminal_count']}; iyileştirici: {td['improvers_listed']} (bunların farklı konum sayısı {td['improver_distinct_positions']}: {td['improver_positions']}). Hipergeometrik p varyantları bağımsız sayar; isabetler az sayıda konumda kümelendiği için p iyimser olabilir (kilit bölüm 9).")
    A("")
    A("zs_rank ilk 26 varyant (betimsel):")
    A("")
    A("| sıra | varyant | zs_rank | ζ | iyileştirici | uç bölge |")
    A("|---|---|---|---|---|---|")
    for i, r_ in enumerate(td["variants"], 1):
        A(f"| {i} | {r_['variant']} | {f(r_['zs_rank'], 1)} | {f(r_['zeta'], 3)} | {'evet' if r_['improver'] else 'hayır'} | {'evet' if r_['terminal'] else 'hayır'} |")

# ---- Holm
A("")
A("## 2. Çoklu karşılaştırma (Holm, m = 3, α = 0,05)")
A("")
A("| Substrat | ham p | Holm düzeltilmiş p |")
A("|---|---|---|")
for s in SUBS:
    A(f"| {s} | {fp(p_raw[s])} | {fp(adj[s])} |")
A("")

# ---- uc bolge betimsel
A("## 3. BETİMSEL: ilk 26'nın uç bölgelerde (1-15, 323-341) yoğunlaşması ve uç-dışı AUROC (duyarlılık U)")
A("")
A("Bu bölüm betimseldir ve karar etiketini değiştirmez. Kilit bölüm 9: bir skorun yalnız 'uçlar toleranslıdır' bilgisiyle isabet alması mümkündür; makale uç iyileştiricilerin bir kısmının ifade/çeviri etkisi olduğunu bildirir.")
A("")
A("| Substrat | uç bölge n (pay) | iyileştirici uçta / toplam | ilk 26 uçta (zs_rank, beklenen sayı) | rastgele beklenti | uç zenginleşme p | AUROC tüm | AUROC uç-dışı (U) [GA] | EF26 U | bulunan U / beklenen U | p U |")
A("|---|---|---|---|---|---|---|---|---|---|---|")
for s in SUBS:
    t = terminal_desc[s]; ts = t["per_score"]["zs_rank"]; u = RES[s]["U"]["methods"]["zs_rank"]; pm = RES[s]["primary"]["methods"]["zs_rank"]
    A(f"| {s} | {t['n_terminal']} ({f(100 * t['frac_terminal'], 1)}%) | {t['improvers_terminal']} / {t['improvers_total']} | {f(ts['terminal_expected_in_top26'], 1)} | {f(ts['random_expectation'], 2)} | {fp(ts['p_enrich'])} | {f(pm['auroc'], 3)} | {f(u['auroc'], 3)} {ci(u['boot']['auroc'])} | {f(u['top26']['EF'], 2)} | {f(u['top26']['hits'], 2)} / {f(u['top26']['expected'], 3)} | {fp(u['top26']['p'])} |")
A("")
A("Tek-model ve BLOSUM62 sıralarının ilk 26'sındaki uç bölge sayısı (beklenen; beraberlikte tam): " + "; ".join(
    s + ": " + ", ".join(f"{SCORE_TR[sn]} {f(terminal_desc[s]['per_score'][sn]['terminal_expected_in_top26'], 1)}" for sn in SCORES) for s in SUBS) + ".")
A("")
A("zs_rank ilk 26'daki uç bölge konumları: " + "; ".join(f"{s}: {terminal_desc[s]['top26_zs_rank']['terminal_positions'] or 'yok'}" for s in SUBS) + ".")
A("")

# ---- duyarlilik
A("## 4. Duyarlılık analizleri (bölüm 8; hepsi betimsel, karar etiketini değiştirmez, Holm yok)")
A("")
A("Her alt kümede zs_rank ve tek-model sıraları kümenin içinde yeniden sıralanmıştır. D0, D2 ve DR aynı varyant kümesinde farklı iyileştirici eşiğidir; U uç bölgeler dışlanmış, E EnzyArena 100'lük örneği dışlanmış, O seçilim öncesi okuması makalenin yarı-medyanına eşit veya üstü olan güvenilir alt kümedir. Hücre: bulunan (beklenen), EF26, p. AUROC ayrı sütunda.")
SETS = [("primary", "birincil (ζ > 0,15)"), ("D0", "D0 (ζ > 0)"), ("D2", "D2 (ζ > 0,30)"), ("DR", "DR (iki replikatta > 0,15)"),
        ("U", "U (uç bölgeler dışlanmış)"), ("E", "E (EnzyArena örneği dışlanmış)"), ("O", "O (okuma güvenilir)")]
for s in SUBS:
    A("")
    A(f"### {SUB_TR[s]}")
    A("")
    A("| Küme | n | K | " + " | ".join(f"{SCORE_TR[sn]}: ilk-26 bulunan (beklenen) / EF26 / p / AUROC" for sn in SCORES) + " |")
    A("|---|---|---|" + "---|" * len(SCORES))
    for key, nm in SETS:
        g1 = RES[s][key]
        cells = []
        for sn in SCORES:
            m = g1["methods"][sn]; a = m["top26"]
            cells.append(f"{f(a['hits'], 2)} ({f(a['expected'], 2)}) / {f(a['EF'], 2)} / {fp(a['p'])} / {f(m['auroc'], 3)}")
        A(f"| {nm} | {g1['n']} | {g1['K']} | " + " | ".join(cells) + " |")
    A("")
    A("İlk %1 ve Spearman (zs_rank):")
    A("")
    A("| Küme | ilk %1 k | bulunan (beklenen) | EF | p | Spearman (ζ, küme içi) | S_8 |")
    A("|---|---|---|---|---|---|---|")
    for key, nm in SETS:
        g1 = RES[s][key]; m = g1["methods"]["zs_rank"]; b = m["top1pct"]
        A(f"| {nm} | {g1['k_top1pct']} | {f(b['hits'], 2)} ({f(b['expected'], 2)}) | {f(b['EF'], 2)} | {fp(b['p'])} | {f(m['spearman_all'], 3)} | {f(m['S_k8'], 4)} |")

# ---- sinirlar
A("")
A("## 5. Sınırlar (kilit bölüm 9, kısaltılmış)")
A("")
A("Uygunluk seçilim bazlı büyümedir; ζ kcat değildir. Tek enzim, tek küme: ACT-PR korelasyonu 0,83, bağımsız kanıt birimi en çok iki. Enzim ve IB etiketleri görülmüş setlerdedir; dil modelleri diziyi veya homologlarını ön eğitimde görmüş olabilir. Varyantlar konumlar içinde kümelenir; hipergeometrik p bunu hesaba katmaz (iyimser olabilir), konum-bootstrap GA'sı betimsel karşılıktır. Spearman, ζ alt sınırının altındaki değerlerden etkilenir. İlk-26 ACT ve PR'de yalnız büyük zenginleşmeyi yakalar. Bu bir MCR-C kanıtı değildir.")
A("")
open(ROOT + "/RESULTS_AmiE.md", "w", encoding="utf-8").write("\n".join(M) + "\n")
print("TAMAM", label, passed, {k: round(v, 5) for k, v in adj.items()})
