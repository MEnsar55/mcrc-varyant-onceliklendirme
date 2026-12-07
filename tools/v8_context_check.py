"""V8: MCR-C skorları alan (550-1219, 670 aa) ve geniş pencere (300-1219, 920 aa) bağlamıyla aynı mı? Aynı özellik işlevleri (araç)."""
import sys, os, json, tempfile
sys.path.insert(0, r"D:\ISEF2\mcrc_tool")
import numpy as np, pandas as pd, pickle
from scipy.stats import spearmanr, rankdata
from mcrc_tool import features
wd = tempfile.mkdtemp(prefix="v8_", dir=r"D:\ISEF2\mcrc_tool\cache")
df, meta = features.build_variant_table({"uniprot": "A9WIU3", "region": [300, 1219], "structure": {"source": "alphafold"}}, wd)
st = pickle.load(open(r"D:\ISEF2\mcrc_scale\out\mcrc\store_mcrc.pkl", "rb"))
m = df.merge(st[["variant", "esm2_llr", "esm1v_llr", "sap_llr", "plddt"]], on="variant", suffixes=("_w", "_d"))
print("ortak varyant:", len(m)); out = {}
for c in ("esm2_llr", "esm1v_llr", "sap_llr"):
    out[c] = float(spearmanr(m[c + "_w"], m[c + "_d"])[0]); print(c, "Spearman alan vs pencere:", round(out[c], 4))
zw = rankdata(m.esm2_llr_w) + rankdata(m.esm1v_llr_w) + rankdata(m.sap_llr_w); zd = rankdata(m.esm2_llr_d) + rankdata(m.esm1v_llr_d) + rankdata(m.sap_llr_d)
out["zs_rank"] = float(spearmanr(zw, zd)[0]); print("zs_rank Spearman:", round(out["zs_rank"], 4))
for k in (20, 50, 200):
    a = set(m.variant[np.argsort(-zw)[:k]]); b = set(m.variant[np.argsort(-zd)[:k]]); out[f"top{k}_overlap"] = len(a & b); print(f"ilk-{k} örtüşme:", len(a & b))
imp = ["N940S", "N940V", "K1106R", "K1106W", "S1114R"]
rw = rankdata(-zw); rd = rankdata(-zd); idx = {v: i for i, v in enumerate(m.variant)}
out["known_improver_ranks_domain_vs_window"] = {v: [float(rd[idx[v]]), float(rw[idx[v]])] for v in imp}; print(out["known_improver_ranks_domain_vs_window"])
json.dump(out, open(r"D:\ISEF2\mcrc_scale\audit9\V8_context.json", "w"), indent=1)
