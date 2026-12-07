"""Uçtan uca (gerçek çekirdek, GPU): küçük bir MCR-C bölgesiyle API -> iş -> sonuç -> mühür -> sentetik ölçüm -> karşılaştırma. Pytest dışında çalıştırılır:
   python tests/e2e_real.py   (≈ 2-3 dk)"""
import sys, os, io, json, time, tempfile
sys.path.insert(0, r"D:\ISEF2\mcrc_tool")
import numpy as np, pandas as pd
from mcrc_tool.api import create_app
jobs = tempfile.mkdtemp(prefix="e2e_jobs_", dir=r"D:\ISEF2\mcrc_tool\cache")
app = create_app(jobs); c = app.test_client()
spec = {"name": "E2E MCR-C 900-1000", "uniprot": "A9WIU3", "region": [900, 1000], "structure": {"source": "alphafold"}, "target": "activity",
        "arms": {"zs_rank": 6, "stab": 6, "random": 4}, "safety_filter_angstrom": 5.0, "controls": {"pos": ["N940V"], "neg": []}, "seed": 1}
r = c.post("/api/jobs", json=spec); assert r.status_code in (200, 201, 202), r.get_json(); jid = r.get_json()["job_id"]; print("job", jid)
for _ in range(400):
    st = c.get(f"/api/jobs/{jid}").get_json(); s = st.get("status", st)
    if s["state"] in ("done", "error"): break
    time.sleep(2)
print("durum", s); assert s["state"] == "done", s
v = c.get(f"/api/jobs/{jid}/variants?limit=5&sort=rank_zs_rank").get_json(); print("variants", v.get("total"), [x["variant"] for x in v["rows"][:5]])
sel = c.get(f"/api/jobs/{jid}/selection").get_json(); print("seçim", len(sel.get("rows", sel)))
w = c.get(f"/api/jobs/{jid}").get_json()["warnings"]; print("uyarı kodları", [x["code"] for x in w])
sl = c.post(f"/api/jobs/{jid}/seal"); print("mühür", sl.status_code); assert sl.status_code == 200
assert c.post(f"/api/jobs/{jid}/seal").status_code == 409
for ext in ("md", "html"):
    rr = c.get(f"/api/jobs/{jid}/report.{ext}"); assert rr.status_code == 200 and len(rr.data) > 200
# sentetik ölçüm: seçilen listedeki varyantlar + WT (iki replikat) -> karşılaştırma
rows = sel.get("rows", sel); rng = np.random.default_rng(0)
lines = ["variant,value,replicate,batch,arm,control"]
for b in ("b1",):
    for rep in (1, 2): lines.append(f"WT,{1.5 + rng.normal(0, .05):.3f},{rep},{b},,wt")
    for x in rows:
        for rep in (1, 2): lines.append(f"{x['variant']},{rng.uniform(0.2, 3.0):.3f},{rep},{b},{x['arm']},{'pos' if x['arm'] == 'control_pos' else ''}")
r = c.post(f"/api/jobs/{jid}/measurements", data={"file": (io.BytesIO("\n".join(lines).encode("utf-8")), "olcum.csv")}, content_type="multipart/form-data")
print("ölçüm yükleme", r.status_code, str(r.get_json())[:200]); assert r.status_code in (200, 201), r.get_json()
cmp_ = c.get(f"/api/jobs/{jid}/comparison").get_json(); print("karşılaştırma anahtarları", list(cmp_.keys())[:10]); print("interpret_blocked", cmp_.get("interpret_blocked"), cmp_.get("block_reasons"))
print("E2E TAMAM")
