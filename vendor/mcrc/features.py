"""Varyant özellikleri (v0). Eğitim panelleri ve MCR-C için AYNI kod kullanılır.

Girdi: dizi, varyant listesi ("N940V" gibi, numara dizinin kendi numarası) ve
ESM-2 maskeli log-olasılıkları (konum x 20). Çıktı: sabit sütun sırasıyla özellik matrisi.
"""
import re
import numpy as np
from Bio.Align import substitution_matrices

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA)}
VAR_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")

_B62 = substitution_matrices.load("BLOSUM62")
# Kyte-Doolittle hidropati, yan zincir hacmi (A^3, Zamyatnin), yük (pH 7)
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
VOL = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4, G=60.1, H=153.2, I=166.7,
           L=166.7, K=168.6, M=162.9, F=189.9, P=112.7, S=89.0, T=116.1, W=227.8, Y=193.6, V=140.0)
CHG = {a: 0.0 for a in AA}
CHG.update(K=1.0, R=1.0, D=-1.0, E=-1.0)

FEATURE_NAMES = ["esm_llr", "esm_logp_wt", "esm_logp_mut", "esm_entropy",
                 "blosum62", "abs_d_hydropathy", "abs_d_volume", "abs_d_charge",
                 "mut_is_pro", "wt_is_gly"]


def parse_variant(v):
    m = VAR_RE.match(v)
    if not m:
        return None
    return m.group(1), int(m.group(2)), m.group(3)


def featurize(seq, variants, lp_by_pos, offset=0):
    """seq: tam dizi. variants: 'N940V' listesi (dizinin kendi numarasıyla).
    lp_by_pos: {konum(1-tabanlı, dizi numarası): np.array(20) log-olasılık}.
    offset: dizi dilim başlangıcı - 1 (yalnızca doğrulama için; numaralar yine tam dizi numarasıdır).
    Dönüş: (X, geçerli_maske). Geçerli değilse (WT uyuşmuyor, konum yok) maske False.
    """
    X = np.full((len(variants), len(FEATURE_NAMES)), np.nan, dtype=np.float64)
    ok = np.zeros(len(variants), dtype=bool)
    for i, v in enumerate(variants):
        p = parse_variant(v)
        if p is None:
            continue
        wt, pos, mt = p
        if pos < 1 or pos > len(seq) or seq[pos - 1] != wt or pos not in lp_by_pos:
            continue
        lp = lp_by_pos[pos]
        pr = np.exp(lp)
        pr = pr / pr.sum()
        ent = float(-(pr * np.log(pr + 1e-12)).sum())
        X[i] = [lp[AA_IDX[mt]] - lp[AA_IDX[wt]], lp[AA_IDX[wt]], lp[AA_IDX[mt]], ent,
                float(_B62[wt][mt]), abs(KD[mt] - KD[wt]), abs(VOL[mt] - VOL[wt]),
                abs(CHG[mt] - CHG[wt]), float(mt == "P"), float(wt == "G")]
        ok[i] = True
    return X, ok
