import sys; sys.path.insert(0, "D:/ISEF2/mcrc_v9/thermompnn")
import numpy as np, pandas as pd
from stability_policy import apply_policy
rng = np.random.default_rng(0)
N = 200
df = pd.DataFrame(dict(variant=[f"v{i}" for i in range(N)], position=np.arange(N), rank_zs_rank=np.arange(1, N+1).astype(float), ddg_tilde=rng.normal(1, 1.5, N)))
df.loc[5, "ddg_tilde"] = np.nan; df.loc[7, "ddg_tilde"] = 3.5; df.loc[12, "ddg_tilde"] = 2.0
# DEFAULT, smoke gecmedi: veto danisman, siralama degismez, hic eleme yok
o, s, d = apply_policy(df, "DEFAULT", False)
assert len(o) == N and (o.rank_zs_rank.values == np.arange(1, N+1)).all() and len(s) == 0
assert d.ddg_flag.sum() == (df.ddg_tilde > 3.0).sum()
# DEFAULT, gecti: +3 etkin, siralama (kalanlar) ayni
o, s, d = apply_policy(df, "DEFAULT", True)
assert len(o) == N - (df.ddg_tilde > 3.0).sum() and (np.diff(o.rank_zs_rank.values) > 0).all() and len(s) == 0
assert 8 not in o.rank_zs_rank.values  # v7 (rank 8) ddg 3.5 vetolu
# L ile V ayni
o1, _, _ = apply_policy(df, "L", True); o2, _, _ = apply_policy(df, "V", True)
assert (o1.variant.values == o2.variant.values).all()
# H: blok uyeligi sabit, blok ici ddG artan, veto +1.5, <=4 stab yuvasi ust %20 bandindan
o, s, d = apply_policy(df, "H", True)
assert (df.ddg_tilde > 1.5).sum() == d.vetoed.sum()
for b, g in o.groupby("block"):
    assert set(g.rank_zs_rank.astype(int)) <= set(range(b*10+1, b*10+11))
    k = g.ddg_tilde.fillna(0).values
    assert (np.diff(k) >= 0).all()
assert len(s) <= 4 and (s.rank_zs_rank <= 0.2*N).all() and (~s.vetoed).all()
# H, duman testi gecmedi: tie-break yok, stab yuvasi yok
o, s, d = apply_policy(df, "H", False)
assert (o.rank_zs_rank.values == np.arange(1, N+1)).all() and len(s) == 0
# NaN vetolanmaz
o, s, d = apply_policy(df, "H", True); assert d.loc[d.variant == "v5", "vetoed"].item() is False or not d.loc[d.variant == "v5", "vetoed"].item()
print("test_stability_policy: HEPSI GECTI")
