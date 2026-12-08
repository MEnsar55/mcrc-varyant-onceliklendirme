"""T1 doğrulaması: structmodel.llr_for_variants ile A9WIU3 AlphaFold yapısı için 12.730 MCR-C tekli varyantının mpnn_llr değerlerini hesaplar ve
  (1) mcrc_scale/audit11/mcrc_mpnn_scores.csv (sütun mpnn_cond_n0.0),
  (2) mcrc_scale/out/mcrc/liste_zs4_tum.csv (sütun mpnn_llr; sira_zs4 / skor_zs4 de yeniden üretilir)
ile karşılaştırır (maks mutlak fark, ortalama fark, Spearman). Sonuç tools/validation_mpnn.json dosyasına yazılır. GPU kullanır (~1 dk).
Kullanım: python tools/validate_mpnn_reference.py"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from mcrc_tool import structmodel, _paths  # noqa: F401  (yolları ve sys.path'i kurar)
from mcrc.structure import load_af, map_positions

PDB = r"D:\ISEF2\mcrc_scale\data\af\A9WIU3.pdb"
REF = r"D:\ISEF2\mcrc_scale\audit11\mcrc_mpnn_scores.csv"
ZS4 = r"D:\ISEF2\mcrc_scale\out\mcrc\liste_zs4_tum.csv"
STORE = r"D:\ISEF2\mcrc_scale\out\mcrc\store_mcrc.pkl"

ok, why = structmodel.availability()
if not ok:
    sys.exit("ProteinMPNN kullanılamıyor: " + why)
t0 = time.time()
aa, _, _ = load_af(PDB); mp = map_positions(aa, aa)
ref = pd.read_csv(REF)
llr = structmodel.llr_for_variants(PDB, mp, ref["konum"].values, ref["wt"].values, ref["mutant"].values)
res = {"n_variants": int(len(llr)), "seconds": round(time.time() - t0, 1), "structure": PDB, "weights": _paths.MPNN_WEIGHTS}
d = np.abs(llr - ref["mpnn_cond_n0.0"].values)
res["vs_audit11_mpnn_cond_n0.0"] = dict(max_abs_diff=float(d.max()), mean_abs_diff=float(d.mean()), spearman=float(spearmanr(llr, ref["mpnn_cond_n0.0"].values)[0]))
z4 = pd.read_csv(ZS4).set_index("variant")
m = pd.Series(llr, index=ref["variant"]).reindex(z4.index)
d2 = np.abs(m - z4["mpnn_llr"])
res["vs_liste_zs4_tum_mpnn_llr"] = dict(n=int(d2.notna().sum()), max_abs_diff=float(d2.max()), mean_abs_diff=float(d2.mean()), spearman=float(spearmanr(m, z4["mpnn_llr"])[0]))
store = pd.read_pickle(STORE).set_index("variant").loc[z4.index]
df = pd.DataFrame({"sap_llr": store["sap_llr"].values, "esm2_llr": store["esm2_llr"].values, "esm1v_llr": store["esm1v_llr"].values, "mpnn_llr": m.values}, index=z4.index)
score, rank = structmodel.zs4_columns(df)
res["zs4_vs_liste_zs4_tum"] = dict(skor_zs4_identical=bool(np.array_equal(score, z4["skor_zs4"].values)), sira_zs4_identical=bool(np.array_equal(rank, z4["sira_zs4"].values)),
                                   spearman_rank=float(spearmanr(rank, z4["sira_zs4"].values)[0]))
print(json.dumps(res, indent=1, ensure_ascii=False))
json.dump(res, open(os.path.join(HERE, "validation_mpnn.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
