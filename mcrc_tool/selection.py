"""İlk tur listesi: kollar (zs_rank, activity, stab), rastgele orta/alt sıra örneği ve kontroller. Süzgeçler: dışlanan konum/varyant, güvenlik süzgeci."""
import warnings

import numpy as np, pandas as pd

ARM_ORDER = ["zs_rank", "activity", "stab"]


class SelectionWarning(UserWarning):
    """Kontrol/dışlama adı varyant tablosunda yok (sessizce atlanmaz; v0.2.1)."""


class SelectionError(ValueError):
    """strict_names açıkken kontrol/dışlama adı varyant tablosunda yok."""


def name_warnings(df, spec):
    """Kontrol (pos/neg) ve exclude_variants adlarından varyant tablosunda OLMAYANLAR için uyarı sözlükleri (boş liste: sorun yok).
    Kodlar: CONTROL_NOT_IN_TABLE (critical; liste, ıslak lab kontrol düzeneğini eksik bırakır), EXCLUDE_VARIANT_NOT_IN_TABLE (warn; round2 ile aynı kod).
    Ad karşılaştırması round2 gibi büyük/küçük harfe duyarsızdır."""
    known = set(df["variant"].astype(str).str.upper())
    out = []
    ctl = (spec or {}).get("controls") or {}
    miss = [(kind, v) for kind in ("pos", "neg") for v in (ctl.get(kind) or []) if str(v).strip().upper() not in known]
    if miss:
        shown = ", ".join(f"{v} ({'pozitif' if k == 'pos' else 'ölü'})" for k, v in miss[:20]) + (f" ... (+{len(miss) - 20})" if len(miss) > 20 else "")
        out.append(dict(code="CONTROL_NOT_IN_TABLE", level="critical",
                        message=f"{len(miss)} kontrol adı varyant tablosunda yok ve listeye EKLENMEDİ: {shown}. Ad yazımını ve numaralandırmayı kontrol edin; "
                                "kontrolsüz liste ıslak lab karar kuralını (kontroller çalışmazsa yorum yok) karşılamaz."))
    ex = sorted({str(v).strip().upper() for v in ((spec or {}).get("exclude_variants") or [])} - known)
    if ex:
        shown = ", ".join(ex[:20]) + (f" ... (+{len(ex) - 20})" if len(ex) > 20 else "")
        out.append(dict(code="EXCLUDE_VARIANT_NOT_IN_TABLE", level="warn",
                        message=f"exclude_variants içindeki {len(ex)} ad varyant tablosunda yok ve dışlama için kullanılamadı: {shown}."))
    return out


def eligible_mask(df, spec):
    """Adaylar: dışlamalar ve güvenlik süzgeci uygulanmış. Dönüş: (maske, bayrak dict)."""
    ok = np.ones(len(df), bool); flags = {}
    ex_pos = set(int(p) for p in spec.get("exclude_positions") or []); ex_var = set(spec.get("exclude_variants") or [])
    if ex_pos: ok &= ~df["pos_full"].isin(ex_pos).values
    if ex_var: ok &= ~df["variant"].isin(ex_var).values
    ang = spec.get("safety_filter_angstrom")
    has_site = bool(((df["m_has_act"] == 1) | (df["m_has_bind"] == 1)).any())
    near = np.zeros(len(df), bool)
    if ang and has_site:
        near = (df["m_d_site"].values <= float(ang)); ok &= ~near
    flags["near_site"] = near
    return ok, flags


def select_variants(df, spec):
    """df: skor/sıra sütunlu varyant tablosu. Dönüş: seçilen liste DataFrame (sonuç.attrs["warnings"]: ad uyarıları).
    Tabloda olmayan kontrol/dışlama adları SESSİZCE atlanmaz: SelectionWarning verilir ve attrs["warnings"]'a yazılır;
    spec["strict_names"] doğruysa SelectionError fırlatılır. Seçilen satırlar eskisiyle aynıdır."""
    nw = name_warnings(df, spec)
    if nw and spec.get("strict_names"):
        raise SelectionError(" ".join(w["message"] for w in nw))
    for w in nw:
        warnings.warn(w["message"], SelectionWarning, stacklevel=2)
    ok, _ = eligible_mask(df, spec); arms = dict(spec.get("arms") or {}); chosen, rows = set(), []
    for arm in ARM_ORDER:
        n = int(arms.get(arm, 0) or 0); col = f"rank_{arm}"
        if n <= 0 or col not in df or df[col].isna().all(): continue
        cand = df[ok].sort_values(col, kind="stable"); o = 0
        for _, r in cand.iterrows():
            if r["variant"] in chosen: continue
            o += 1; chosen.add(r["variant"])
            rows.append(dict(arm=arm, order=o, variant=r["variant"], position=int(r["pos_full"]), rank_in_arm=float(r[col]),
                             reason=f"{arm} sırası {r[col]:.0f}"))
            if o >= n: break
    n_rand = int(arms.get("random", 0) or 0)
    if n_rand > 0:
        rng = np.random.default_rng(int(spec.get("seed", 0)))
        pool = df[ok & ~df["variant"].isin(chosen) & (df["rank_zs_rank"] > df["rank_zs_rank"].median())]
        pick = pool.sample(n=min(n_rand, len(pool)), random_state=int(rng.integers(0, 2**31 - 1)))
        for o, (_, r) in enumerate(pick.iterrows(), 1):
            chosen.add(r["variant"]); rows.append(dict(arm="random", order=o, variant=r["variant"], position=int(r["pos_full"]), rank_in_arm=float(r["rank_zs_rank"]),
                                                       reason="hazır skor sırasının alt yarısından rastgele (sıra uyumu ölçümü için)"))
    ctrl = spec.get("controls") or {}
    for kind, arm, why in (("pos", "control_pos", "pozitif kontrol (literatürde iyileştirici)"), ("neg", "control_neg", "ölü/negatif kontrol")):
        for o, v in enumerate(ctrl.get(kind, []), 1):
            if v in set(df["variant"]):
                r = df[df["variant"] == v].iloc[0]
                rows.append(dict(arm=arm, order=o, variant=v, position=int(r["pos_full"]), rank_in_arm=float(r["rank_zs_rank"]), reason=why))
    out = pd.DataFrame(rows, columns=["arm", "order", "variant", "position", "rank_in_arm", "reason"])
    out.attrs["warnings"] = nw
    return out
