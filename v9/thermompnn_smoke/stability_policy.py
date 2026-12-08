"""C bileseni: assaya bagli kararlilik politikasi (KRITERLER_C_2026-12-08.md bolum 1). Yalniz arac; liste mühürlemez.
Girdi: DataFrame [variant, position, rank_zs_rank (1=en iyi), ddg_tilde (NaN olabilir)], case in {'L','V','H','DEFAULT'},
smoke_passed: bool. Skora/siraya kararlilik EKLENMEZ.
"""
import numpy as np, pandas as pd

VETO = {"L": 3.0, "V": 3.0, "H": 1.5}
BLOCK = 10
MAX_STAB_SLOTS = 4
BAND = 0.20

def apply_policy(df, case, smoke_passed):
    d = df.sort_values("rank_zs_rank").reset_index(drop=True).copy()
    case = case.upper()
    if case not in ("L", "V", "H", "DEFAULT"):
        raise ValueError(case)
    eff = "L" if case == "DEFAULT" else case
    thr = VETO[eff]
    d["ddg_flag"] = d.ddg_tilde > thr           # NaN -> False (vetolanmaz)
    # DEFAULT: duman testi gectiyse +3 etkin, gecmediyse danisman. L/V/H: yalniz duman testi gectiyse etkin (gecmediyse danisman).
    d["veto_active"] = bool(smoke_passed)
    d["vetoed"] = d.ddg_flag & d.veto_active
    d["block"] = (d.index // BLOCK)             # zs_rank bloklari sabit (veto ve ddG'den bagimsiz)
    d["order_key"] = d.rank_zs_rank.astype(float)
    if case == "H" and smoke_passed:
        key = d.ddg_tilde.fillna(0.0)
        d = d.assign(_k=key)
        d = d.sort_values(["block", "_k", "rank_zs_rank"], kind="mergesort").drop(columns="_k")
    out = d[~d.vetoed].reset_index(drop=True)
    stab = pd.DataFrame(columns=d.columns)
    if case == "H" and smoke_passed:
        N = len(df); band = d[(d.rank_zs_rank <= BAND * N) & (~d.vetoed)]
        stab = band.assign(_k=band.ddg_tilde.fillna(0.0)).sort_values(["_k", "rank_zs_rank"], kind="mergesort").head(MAX_STAB_SLOTS).drop(columns="_k")
    return out, stab, d
