"""C bileseni: 8J2B zincir A -> PDB (yalniz protein), A9WIU3 numara esleme raporu, RSA, kontrol kumeleri.
Etiket kullanmaz; ddG gormeden calisir. Calistirma: python -I prep_structure.py
"""
import json, sys, warnings
import pandas as pd, numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.DSSP import residue_max_acc
from Bio.SeqUtils import seq1

CIF = "D:/ISEF2/mcrc_scale/data/mcrc/struct/8J2B/8J2B.cif"
VAR = "D:/ISEF2/mcrc_repo/results/mcrc_run/variants.csv"
OUT = "D:/ISEF2/mcrc_v9/thermompnn/work"
REP = "D:/ISEF2/Plan/Plan_v9/C"

s = MMCIFParser(QUIET=True).get_structure("8J2B", CIF)
chA = s[0]["A"]
class Sel(Select):
    def accept_residue(self, r):
        return r.id[0] == " "
    def accept_chain(self, c):
        return c.id == "A"
    def accept_atom(self, a):
        return (a.get_altloc() in (" ", "A"))
io = PDBIO(); io.set_structure(s); io.save(f"{OUT}/8J2B_A.pdb", Sel())

res = [r for r in chA if r.id[0] == " "]
ins = [r.id for r in res if r.id[2] != " "]
print("n_res", len(res), "first", res[0].id[1], "last", res[-1].id[1], "insertion_codes", len(ins))

# esleme: yapi harfi vs variants.csv wt
v = pd.read_csv(VAR, usecols=["variant","position","wt","mt","rank_zs_rank","rsa"])
wt_by_pos = v.drop_duplicates("position").set_index("position")["wt"].to_dict()
rows = []
for r in res:
    pos = r.id[1]
    sl = seq1(r.get_resname())
    rows.append(dict(position=pos, struct_aa=sl, a9wiu3_wt=wt_by_pos.get(pos), match=(wt_by_pos.get(pos) == sl)))
mp = pd.DataFrame(rows)
mp.to_csv(f"{REP}/mapping_8J2B_A9WIU3.csv", index=False)
print("match", int(mp.match.sum()), "/", len(mp), "mismatch positions:", mp.loc[~mp.match, "position"].tolist())
allpos = sorted(wt_by_pos)
resolved = set(mp.position)
missing = [p for p in range(res[0].id[1], res[-1].id[1] + 1) if p not in resolved]
print("gaps inside range (unresolved):", missing)
print("variants.csv positions", allpos[0], allpos[-1], "without structure:", [p for p in allpos if p not in resolved][:30])

# RSA
sr = ShrakeRupley(probe_radius=1.4, n_points=960)
mod = s[0]
# yalniz zincir A protein atomlari
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
import copy
st2 = Structure("x"); m2 = Model(0); c2 = Chain("A")
for r in res:
    c2.add(copy.deepcopy(r))
m2.add(c2); st2.add(m2)
sr.compute(st2, level="R")
rsa = {}
for r in st2[0]["A"]:
    mx = residue_max_acc["Wilke"].get(r.get_resname())
    rsa[r.id[1]] = r.sasa / mx if mx else np.nan
mp["rsa_calc"] = mp.position.map(rsa)
mp["rsa_variants_csv"] = mp.position.map(v.drop_duplicates("position").set_index("position")["rsa"])
from scipy.stats import spearmanr
ok = mp.dropna(subset=["rsa_calc", "rsa_variants_csv"])
print("RSA calc vs variants.csv rsa Spearman:", spearmanr(ok.rsa_calc, ok.rsa_variants_csv)[0], "n", len(ok))
mp.to_csv(f"{REP}/mapping_8J2B_A9WIU3.csv", index=False)

# kontrol kumeleri (konum + mt)
rows = []
for p, wt in zip(mp.position, mp.struct_aa):
    rr = rsa[p]
    for mt in "ACDEFGHIKLMNPQRSTVWY":
        if mt == wt: continue
        k = []
        if rr < 0.10 and wt in "AVILMFW" and mt in "DEKR": k.append("K1")
        if rr < 0.10 and wt != "P" and mt == "P": k.append("K2")
        if rr < 0.10 and wt != "G" and mt == "G": k.append("K3")
        if rr >= 0.50 and wt not in "GP" and mt in "DEKRNQST": k.append("K4")
        for kk in k: rows.append(dict(position=p, wt=wt, mt=mt, ctrl=kk, rsa=rr))
cs = pd.DataFrame(rows); cs.to_csv(f"{OUT}/control_sets.csv", index=False)
print(cs.groupby("ctrl").agg(n=("mt", "size"), n_pos=("position", "nunique")))
