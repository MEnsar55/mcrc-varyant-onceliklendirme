"""C bileseni: duman testi degerlendirmesi (KRITERLER_C_2026-12-08.md bolum 3-4). Etiket kullanmaz.
Bilinen iyilestirici/olu varyantlarin ddG degerleri BURADA tek tek yazdirilmaz ve kullanilmaz."""
import json, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
C = "D:/ISEF2/Plan/Plan_v9/C"
ssm = pd.read_csv(f"{C}/thermompnn_8J2B_ssm.csv")
met = json.load(open(f"{C}/smoke_run_metrics.json"))
mp = pd.read_csv(f"{C}/mapping_8J2B_A9WIU3.csv")
cs = pd.read_csv("D:/ISEF2/mcrc_v9/thermompnn/work/control_sets.csv")
res = {}
ident = ssm[ssm.wt == ssm.mt]
res["identity_rows"] = len(ident); res["identity_abs_max"] = float(ident.ddG_pred.abs().max())
ssm = ssm[ssm.wt != ssm.mt].copy()
n_struct = len(mp)
res["n_resolved_res"] = n_struct
res["n_rows_nonidentity"] = len(ssm)
res["coverage_finite"] = float(np.isfinite(ssm.ddG_pred).sum() / (n_struct * 19))
res["mapping_match"] = float(mp.match.mean())
# wt letter check from tool output vs mapping
chk = ssm.drop_duplicates("position").merge(mp[["position", "struct_aa"]], on="position", how="left")
res["tool_wt_equals_struct_aa"] = float((chk.wt == chk.struct_aa).mean())
d = ssm.merge(cs, on=["position", "mt"], how="inner")
stats = {}
for k in ["K1", "K2", "K3", "K4"]:
    x = d.loc[d.ctrl == k, "ddG_pred"].values
    stats[k] = dict(n=int(len(x)), median=float(np.median(x)), mean=float(x.mean()), q25=float(np.percentile(x, 25)), q75=float(np.percentile(x, 75)),
                    frac_pos=float((x > 0).mean()))
res["controls"] = stats
k1 = d.loc[d.ctrl == "K1", "ddG_pred"].values; k4 = d.loc[d.ctrl == "K4", "ddG_pred"].values
p = mannwhitneyu(k1, k4, alternative="greater").pvalue
res["K1_minus_K4_median"] = float(np.median(k1) - np.median(k4)); res["mwu_p_K1_gt_K4"] = float(p)
# kriterler
a = res["coverage_finite"] >= 0.95
b = res["mapping_match"] >= 0.99
c = (stats["K1"]["n"] >= 20 and stats["K2"]["n"] >= 20 and stats["K1"]["median"] >= 1.0 and stats["K2"]["median"] >= 1.0
     and stats["K1"]["frac_pos"] >= 0.85 and stats["K2"]["frac_pos"] >= 0.85 and stats["K3"]["median"] > 0)
dd = (res["K1_minus_K4_median"] >= 1.0) and (p < 1e-3)
e = (met["peak_working_set_gb"] < 8) and (met["gpu_peak_alloc_gb"] < 8) and (met["wall_total_s"] < 15 * 60)
f = stats["K1"]["median"] > 0
res["criteria"] = dict(a_run_coverage=bool(a), b_mapping=bool(b), c_sign_magnitude=bool(c), d_discrimination=bool(dd), e_resources=bool(e), f_sign_convention=bool(f))
res["label"] = "GECTI" if all(res["criteria"].values()) else ("ISARET TERS" if not f else "KALDI-CALISTI")
res["metrics"] = met
# betimsel
v = pd.read_csv("D:/ISEF2/mcrc_repo/results/mcrc_run/variants.csv", usecols=["variant", "position", "wt", "mt", "rank_zs_rank"])
m = v.merge(ssm[["position", "mt", "ddG_pred"]], on=["position", "mt"], how="left")
N = len(m); has = m.ddG_pred.notna()
res["desc"] = dict(n_variants=N, n_with_ddg=int(has.sum()), n_na=int((~has).sum()),
                   ddg_median=float(m.ddG_pred.median()), ddg_p05=float(m.ddG_pred.quantile(.05)), ddg_p95=float(m.ddG_pred.quantile(.95)),
                   ddg_min=float(m.ddG_pred.min()), ddg_max=float(m.ddG_pred.max()))
top26 = m[m.rank_zs_rank <= 26]; top100 = m[m.rank_zs_rank <= 100]; band = m[m.rank_zs_rank <= 0.2 * N]
for thr in (3.0, 1.5):
    fl = m.ddG_pred > thr
    res["desc"][f"veto_{thr}"] = dict(all_n=int(fl.sum()), all_frac=float(fl.mean()),
        top26_n=int((top26.ddG_pred > thr).sum()), top100_n=int((top100.ddG_pred > thr).sum()),
        band20_n=int((band.ddG_pred > thr).sum()), band20_frac=float((band.ddG_pred > thr).mean()), band20_size=int(len(band)))
res["desc"]["usability_flag_3.0_gt40pct"] = bool((m.ddG_pred > 3.0).mean() > 0.40)
res["desc"]["usability_flag_1.5_gt60pct"] = bool((m.ddG_pred > 1.5).mean() > 0.60)
ok = m.dropna(subset=["ddG_pred"])
res["desc"]["spearman_ddg_vs_rank_zs_rank"] = float(spearmanr(ok.ddG_pred, ok.rank_zs_rank)[0])
# rsa karsilastirmasi icin
res["desc"]["top26_ddg_median"] = float(top26.ddG_pred.median())
json.dump(res, open(f"{C}/smoke_result.json", "w"), indent=1)
print(json.dumps(res, indent=1))
# vetolu tablo (yalniz konum, mt, ddG; tum varyantlar icin) dosyasi
m[["variant", "position", "wt", "mt", "rank_zs_rank", "ddG_pred"]].rename(columns={"ddG_pred": "ddg_tilde"}).assign(
    ddg_flag_3p0=lambda x: (x.ddg_tilde > 3.0), ddg_flag_1p5=lambda x: (x.ddg_tilde > 1.5)).to_csv(f"{C}/ddg_tilde_12730_variants.csv", index=False)
