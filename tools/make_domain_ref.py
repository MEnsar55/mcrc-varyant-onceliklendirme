"""Alan kayması uyarısı için eğitim dağılımı özeti (EnzyArena kcat ve kcat/Km satırları): her özellik için p5, medyan, p95."""
import json, pickle, sys
sys.path.insert(0, r"D:\ISEF2\mcrc_scale\src")
import numpy as np
ea = pickle.load(open(r"D:\ISEF2\mcrc_scale\out\store_ea.pkl", "rb")); ea = ea[ea.endpoint.isin(["kcat", "kcat/Km"])]
ref = {}
for c in ["esm2_llr", "esm1v_llr", "sap_llr", "esm2_entropy", "plddt", "neigh10", "loglen"]:
    v = ea[c].values; ref[c] = dict(p5=float(np.percentile(v, 5)), p50=float(np.median(v)), p95=float(np.percentile(v, 95)))
ref["_n_rows"] = int(len(ea)); ref["_source"] = "EnzyArena kcat ve kcat/Km satırları (store_ea.pkl)"
json.dump(ref, open(r"D:\ISEF2\mcrc_tool\models\domain_ref.json", "w"), indent=1); print(ref)
