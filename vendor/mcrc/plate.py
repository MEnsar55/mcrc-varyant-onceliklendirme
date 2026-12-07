"""Plaka okuyucu analizi: A340 zaman serisi -> NADPH tüketim hızı -> boş vektör çıkarılmış net hız
-> WT'ye oran (bootstrap %95 GA). Gerçek örnek dosya gelince yalnızca `read_long` uyarlanır."""
import numpy as np
import pandas as pd

EPS_NADPH_340 = 6220.0  # M^-1 cm^-1


def read_long(df):
    """Beklenen sütunlar: construct, well, time_s, a340. (Gerçek dosya biçimi gelince burası değişir.)"""
    need = {"construct", "well", "time_s", "a340"}
    assert need <= set(df.columns), f"eksik sütun: {need - set(df.columns)}"
    return df


def well_rate(t, a, window=(60.0, 300.0), path_cm=0.55, min_r2=0.90):
    """Sabit pencerede doğrusal uyum. Yalnızca NEGATİF eğim kabul (NADPH tükenir).
    Dönüş: dict(rate_uM_min, r2, ok, reason)."""
    t, a = np.asarray(t, float), np.asarray(a, float)
    m = (t >= window[0]) & (t <= window[1])
    if m.sum() < 5:
        return dict(rate_uM_min=np.nan, r2=np.nan, ok=False, reason="pencerede <5 nokta")
    x, y = t[m], a[m]
    slope, icpt = np.polyfit(x, y, 1)
    res = y - (slope * x + icpt)
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (res ** 2).sum() / ss_tot if ss_tot > 0 else 0.0
    rate = (-slope * 60.0) / (EPS_NADPH_340 * path_cm) * 1e6  # µM/dk
    if slope >= 0:
        return dict(rate_uM_min=rate, r2=r2, ok=False, reason="eğim pozitif/sıfır (tüketim yok)")
    if r2 < min_r2:
        return dict(rate_uM_min=rate, r2=r2, ok=False, reason=f"R2<{min_r2}")
    return dict(rate_uM_min=rate, r2=r2, ok=True, reason="")


def construct_rates(df, **kw):
    df = read_long(df)
    rows = []
    for (c, w), g in df.groupby(["construct", "well"]):
        g = g.sort_values("time_s")
        rows.append(dict(construct=c, well=w, **well_rate(g["time_s"], g["a340"], **kw)))
    return pd.DataFrame(rows)


def ratio_to_wt(rates, wt="WT", empty="EV", n_boot=5000, seed=0):
    """Net hız = ortalama(yapı) - ortalama(boş vektör). Oran = net(yapı)/net(WT). Replikat yeniden örnekleme."""
    rng = np.random.default_rng(seed)
    good = rates[rates["ok"] | (rates["construct"] == empty)]  # boş vektör yatay olabilir
    get = lambda c: good.loc[good["construct"] == c, "rate_uM_min"].to_numpy()
    ev, w = get(empty), get(wt)
    out = []
    for c in sorted(set(rates["construct"]) - {empty}):
        x = get(c)
        if len(x) < 2 or len(w) < 2 or len(ev) < 2:
            out.append(dict(construct=c, net=np.nan, ratio=np.nan, lo=np.nan, hi=np.nan, n=len(x)))
            continue
        net = x.mean() - ev.mean()
        wnet = w.mean() - ev.mean()
        bs = []
        for _ in range(n_boot):
            e_ = rng.choice(ev, len(ev)).mean()
            bw = rng.choice(w, len(w)).mean() - e_
            bx = rng.choice(x, len(x)).mean() - e_
            if bw > 0:
                bs.append(bx / bw)
        lo, hi = (np.percentile(bs, [2.5, 97.5]) if len(bs) > 100 else (np.nan, np.nan))
        out.append(dict(construct=c, net=net, ratio=net / wnet if wnet > 0 else np.nan, lo=lo, hi=hi, n=len(x)))
    return pd.DataFrame(out)
