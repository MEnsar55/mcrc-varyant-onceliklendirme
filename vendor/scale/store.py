"""Özellik deposu: EnzyArena ve ProteinGym panelleri için AYNI özellik işlevleri (ESM-2, ESM-1v, SaProt,
yapı bağlamı, basit fizikokimya). Çıktı: uzun biçimli DataFrame (her satır bir varyant)."""
import ast, csv, json, os, subprocess, re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from Bio.PDB import PDBParser
from .common import AA, AF_DIR, BROWSER_UA
from mcrc.features import KD, VOL, CHG, VAR_RE, _B62  # noqa: F401  (aynı tablolar)
from mcrc.structure import load_af, map_positions

AA_IDX = {a: i for i, a in enumerate(AA)}


def fetch_af(uniprot):
    """AlphaFold DB PDB dosyasını indir (tarayıcı kimliği şart). Başarısızsa None."""
    os.makedirs(AF_DIR, exist_ok=True)   # depo kopyasında klasör yoktur; indirme bunsuz sessizce başarısız olurdu
    out = os.path.join(AF_DIR, f"{uniprot}.pdb")
    if os.path.exists(out) and os.path.getsize(out) > 5000:
        return out
    try:
        r = subprocess.run(["curl", "-s", "-m", "30", "-A", BROWSER_UA, f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"],
                           capture_output=True, text=True, timeout=45)
        url = json.loads(r.stdout)[0]["pdbUrl"]
        subprocess.run(["curl", "-s", "-m", "90", "-A", BROWSER_UA, "-o", out, url], timeout=120)
        if os.path.exists(out) and open(out, "rb").read(2) == b"\x1f\x8b":  # bazı yanıtlar gzip gelir
            import gzip
            raw = gzip.open(out, "rb").read(); open(out, "wb").write(raw)
        return out if os.path.exists(out) and os.path.getsize(out) > 5000 else None
    except Exception:
        return None


def load_struct(path):
    """aa, 3Di, pLDDT, 10 Å komşu sayısı (CA)."""
    aa, di, pl = load_af(path)
    s = PDBParser(QUIET=True).get_structure("x", path)
    ch = list(s[0])[0]
    xyz = np.array([r["CA"].coord for r in ch.get_residues() if "CA" in r])
    neigh = cKDTree(xyz).query_ball_point(xyz, 10.0, return_length=True) - 1
    return dict(aa=aa, di=di, pl=pl, neigh=np.asarray(neigh, float))


def _lp_feats(lp, wt, mt):
    w, m = AA_IDX[wt], AA_IDX[mt]
    pr = np.exp(lp); pr = pr / pr.sum()
    others = [i for i in range(20) if i != w]
    return (lp[m] - lp[w], lp[w], lp[m], float(-(pr * np.log(pr + 1e-12)).sum()), float(np.mean(lp[others] - lp[w])))


FEATURE_GROUPS = {
    "G_sub": ["blosum62", "d_hydro", "abs_d_hydro", "d_vol", "abs_d_vol", "d_chg", "abs_d_chg", "mut_is_pro", "wt_is_gly"]
             + [f"wt_{a}" for a in AA] + [f"mt_{a}" for a in AA],
    "G_esm2": [f"esm2_{k}" for k in ["llr", "logp_wt", "logp_mut", "entropy", "posmean"]],
    "G_esm1v": [f"esm1v_{k}" for k in ["llr", "logp_wt", "logp_mut", "entropy", "posmean"]],
    "G_sap": [f"sap_{k}" for k in ["llr", "logp_wt", "logp_mut", "entropy", "posmean"]],
    "G_ctx": ["relpos", "plddt", "neigh10", "loglen"],
}


def variant_features(seq, variants, lp2, lp1, lps, struct, mp):
    """seq: panel dizisi (numaralar bununla). lp2/lp1: {konum: lp}; lps: {yapı konumu: lp}; mp: panel->yapı konumu.
    Dönüş: (DataFrame, geçerli maske)."""
    rows, ok = [], []
    for v in variants:
        m = VAR_RE.match(v)
        if not m:
            ok.append(False); rows.append(None); continue
        wt, pos, mt = m.group(1), int(m.group(2)), m.group(3)
        sp = mp.get(pos) if mp else None
        good = (1 <= pos <= len(seq) and seq[pos - 1] == wt and pos in lp2 and pos in lp1
                and sp is not None and struct["aa"][sp - 1] == wt and sp in lps)
        if not good:
            ok.append(False); rows.append(None); continue
        d = dict(blosum62=float(_B62[wt][mt]), d_hydro=KD[mt] - KD[wt], abs_d_hydro=abs(KD[mt] - KD[wt]),
                 d_vol=VOL[mt] - VOL[wt], abs_d_vol=abs(VOL[mt] - VOL[wt]), d_chg=CHG[mt] - CHG[wt],
                 abs_d_chg=abs(CHG[mt] - CHG[wt]), mut_is_pro=float(mt == "P"), wt_is_gly=float(wt == "G"))
        for a in AA:
            d[f"wt_{a}"] = float(wt == a); d[f"mt_{a}"] = float(mt == a)
        for name, lp in (("esm2", lp2[pos]), ("esm1v", lp1[pos]), ("sap", lps[sp])):
            for k, x in zip(["llr", "logp_wt", "logp_mut", "entropy", "posmean"], _lp_feats(lp, wt, mt)):
                d[f"{name}_{k}"] = x
        d.update(relpos=pos / len(seq), plddt=float(struct["pl"][sp - 1]), neigh10=float(struct["neigh"][sp - 1]), loglen=float(np.log(len(seq))))
        d.update(variant=v, pos=pos, wt=wt, mt=mt)
        rows.append(d); ok.append(True)
    df = pd.DataFrame([r for r in rows if r is not None])
    return df, np.array(ok)
