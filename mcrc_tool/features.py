"""Bir enzim için tüm tekli varyantların özellik tablosu (ölçek çalışmasıyla aynı işlevler): ESM-2, ESM-1v, SaProt, ikame, yapı bağlamı ve G_mech.
Tek giriş noktası: build_variant_table(spec, workdir, progress=callable)."""
import os, re, json, shutil, urllib.request
import numpy as np, pandas as pd
from . import _paths, definitions, mech, structmodel
from scale.store import fetch_af, load_struct, variant_features
from scale.common import ESM1V, SAPROT
from mcrc.esm_score import load_model, masked_logprobs
from mcrc.structure import saprot_logprobs, map_positions, load_af
from Bio.PDB import PDBParser, PDBIO, Select

AA = definitions.AA
MAX_ESM = 1022


class ToolError(Exception):
    """Kullanıcıya gösterilecek anlaşılır hata."""


def fetch_uniprot_sequence(acc):
    rec = mech.uniprot_record(acc)
    if rec is None: raise ToolError(f"UniProt kaydı bulunamadı: {acc}")
    return rec["sequence"]["value"]


def resolve_sequence(spec):
    """(tam dizi, erişim no veya None)."""
    acc = (spec.get("uniprot") or "").strip() or None
    seq = (spec.get("sequence") or "").strip().upper().replace("\n", "").replace(" ", "")
    if seq.startswith(">"): seq = "".join(l for l in seq.splitlines() if not l.startswith(">"))
    if not seq and acc: seq = fetch_uniprot_sequence(acc)
    if not seq: raise ToolError("Dizi veya UniProt numarası gerekli.")
    bad = set(seq) - set(AA)
    if bad: raise ToolError(f"Dizide standart olmayan harfler var: {sorted(bad)}")
    return seq, acc


def get_structure(spec, acc, seq, workdir):
    """Tam dizi için yapı dosyası (tam boy). Dönüş: (yol, kaynak metni)."""
    st = spec.get("structure") or {}
    if st.get("source") == "upload":
        p = st.get("path")
        if not p or not os.path.exists(p): raise ToolError("Yüklenen yapı dosyası bulunamadı.")
        return p, "yüklenen yapı"
    if not acc: raise ToolError("AlphaFold yapısı için UniProt numarası gerekli (veya yapı dosyası yükleyin).")
    p = fetch_af(acc)
    if p is None: raise ToolError(f"AlphaFold DB'den {acc} için yapı indirilemedi.")
    return p, "AlphaFold DB (tam boy)"


def build_variant_table(spec, workdir, progress=lambda pct, msg: None):
    """Dönüş: (DataFrame, meta dict). DataFrame sütunları: ölçek çalışmasındaki F4 + G_mech + variant, pos_full, wt, mt."""
    seq, acc = resolve_sequence(spec); L = len(seq)
    reg = spec.get("region") or [1, L]; s, e = int(reg[0]), int(reg[1])
    if not (1 <= s < e <= L): raise ToolError(f"Bölge geçersiz: {reg} (dizi uzunluğu {L}).")
    dom = seq[s - 1:e]
    if len(dom) > MAX_ESM: raise ToolError(f"Bölge {len(dom)} kalıntı; ESM sınırı {MAX_ESM}. Daha kısa bir bölge seçin.")
    progress(5, "yapı hazırlanıyor")
    path, src_txt = get_structure(spec, acc, seq, workdir)
    aa_full, _, _ = load_af(path); mp_full = map_positions(seq, aa_full)
    if mp_full is None: raise ToolError("Yapı dizisi verilen diziyle eşleşmiyor (kimlik < %95).")
    keep = [mp_full.get(p) for p in range(s, e + 1)]
    if any(k is None for k in keep): raise ToolError("Seçilen bölgenin bir kısmı yapıda yok.")
    dom_pdb = os.path.join(workdir, "domain_structure.pdb"); _slice_pdb(path, keep, dom_pdb)
    st = load_struct(dom_pdb)
    if st["aa"] != dom: raise ToolError("Bölge yapısının dizisi, bölge dizisiyle eşleşmiyor.")
    mp_dom = {i: i for i in range(1, len(dom) + 1)}
    variants = [f"{dom[p - 1]}{p}{a}" for p in range(1, len(dom) + 1) for a in AA if a != dom[p - 1]]
    need = list(range(1, len(dom) + 1))
    progress(10, "ESM-2 skorları")
    tok, model = load_model(); lp2 = masked_logprobs(dom, need, tok, model); _free(model)
    progress(35, "ESM-1v skorları")
    tok, model = load_model(name=ESM1V); lp1 = masked_logprobs(dom, need, tok, model); _free(model)
    progress(55, "SaProt skorları")
    lps = _saprot(st, need)
    progress(75, "özellikler")
    df, ok = variant_features(dom, variants, lp2, lp1, lps, st, mp_dom)
    if not ok.all(): raise ToolError("Bazı varyantların özelliği hesaplanamadı.")
    df["pos_full"] = df.pos + s - 1
    df["variant_domain"] = df.variant; df["variant"] = [f"{w}{p}{m}" for w, p, m in zip(df.wt, df.pos_full, df.mt)]
    # İsteğe bağlı ek kanıt: ProteinMPNN LLR (evidence.mpnn). Başarısızlık işi düşürmez; durum meta["mpnn"] içinde ve uyarı olarak görünür.
    mpnn_info = _mpnn_evidence(spec, df, path, mp_full, progress)
    # G_mech: tam boy yapıdan, dizi numarasıyla
    act, bind, has_rec = set(), set(), False
    if acc:
        try: act, bind, has_rec = mech.uniprot_annotation(acc)
        except RuntimeError: has_rec = False
    site = spec.get("site") or {}
    user_act = {mp_full[p] for p in site.get("active", []) if p in mp_full}; user_bind = {mp_full[p] for p in site.get("binding", []) if p in mp_full}
    if acc and not (aa_full == seq):  # AF numarası = UniProt numarası varsayımı yalnız birebir dizi eşleşmesinde güvenli
        act, bind = {mp_full[p] for p in act if p in mp_full}, {mp_full[p] for p in bind if p in mp_full}
    act |= user_act; bind |= user_bind
    pf = mech.pos_features(path, act, bind)
    cols, okm = mech.variant_rows(pf, mp_full, df.pos_full.values, df.wt.values, df.mt.values)
    for c in mech.MECH_COLS: df[c] = cols[c]
    df.loc[~okm, mech.MECH_COLS] = 0.0
    meta = dict(accession=acc, full_length=L, region=[s, e], domain_length=len(dom), structure_source=src_txt, n_variants=len(df),
                n_site_residues=len(act) + len(bind), user_site_given=bool(user_act or user_bind), uniprot_record_found=has_rec, mean_plddt=float(st["pl"].mean()), mpnn=mpnn_info)
    progress(80, "özellikler hazır")
    return df, meta


def _mpnn_evidence(spec, df, path, mp_full, progress):
    """evidence.mpnn açıksa df'e 'mpnn_llr' sütunu ekler. Dönüş: durum sözlüğü (status: not_requested | ok | unavailable | error)."""
    if not ((spec.get("evidence") or {}).get("mpnn")):
        return dict(requested=False, status="not_requested", message="")
    ok, why = structmodel.availability()
    if not ok:
        return dict(requested=True, status="unavailable", message=why)
    try:
        progress(77, "ProteinMPNN (ek kanıt)")
        df["mpnn_llr"] = structmodel.llr_for_variants(path, mp_full, df["pos_full"].values, df["wt"].values, df["mt"].values,
                                                     progress=lambda m: progress(78, m))
        structmodel.free()
        return dict(requested=True, status="ok", message=structmodel.LABEL, weights=_paths.MPNN_WEIGHTS)
    except Exception as e:  # noqa: BLE001 - ek kanıt başarısız olursa ana sonuç yine üretilir
        structmodel.free()
        return dict(requested=True, status="error", message=f"{type(e).__name__}: {e}")


def _slice_pdb(src, idx_keep, out_path):
    """CA'lı kalıntı sırası (1 tabanlı) idx_keep olan kalıntıları 1..n yeniden numaralayıp yazar (basit ve açık sürüm)."""
    s = PDBParser(QUIET=True).get_structure("x", src); ch = list(s[0])[0]
    res = [r for r in ch.get_residues() if "CA" in r]
    chosen = [res[i - 1] for i in idx_keep]
    for k, r in enumerate(res): r.id = (r.id[0], 200000 + k, " ")     # çakışmasız geçici numara
    for k, r in enumerate(chosen): r.id = (r.id[0], k + 1, " ")
    chosen_ids = {id(r) for r in chosen}

    class Sel(Select):
        def accept_residue(self, r): return id(r) in chosen_ids
    io = PDBIO(); io.set_structure(s); io.save(out_path, Sel())


def _saprot(st, need):
    import torch
    from transformers import AutoTokenizer, EsmForMaskedLM
    tk = AutoTokenizer.from_pretrained(SAPROT); sm = EsmForMaskedLM.from_pretrained(SAPROT, dtype=torch.float16).to("cuda").eval()
    lps = saprot_logprobs(st["aa"], st["di"], st["pl"], need, tk, sm); _free(sm); return lps


def _free(model):
    import torch
    del model; torch.cuda.empty_cache()
