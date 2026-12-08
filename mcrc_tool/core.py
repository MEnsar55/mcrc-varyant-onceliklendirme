"""Çekirdek: iş oluştur, çalıştır, mühürle, sonuçları oku (SPEC.md 'Çekirdek (core) Python arayüzü')."""
import os, json, uuid, datetime, traceback
import numpy as np, pandas as pd
from . import _paths, features, models, checks, selection, seal, report, numbering, definitions

DEFAULTS = dict(name="İsimsiz iş", sequence=None, uniprot=None, region=None, structure={"source": "alphafold", "path": None}, site={"active": [], "binding": []},
                target="activity", k=2, arms={"zs_rank": 8, "activity": 0, "stab": 0, "random": 0}, exclude_positions=[], exclude_variants=[],
                safety_filter_angstrom=None, controls={"pos": [], "neg": []}, evidence={"mpnn": False}, seed=0)
EVIDENCE_COLS = ["mpnn_llr", "zs4_score", "zs4_rank"]   # yalnız evidence.mpnn açık ve başarılıysa variants.csv'ye eklenir (ek kanıt)
VARIANT_COLS = ["variant", "position", "wt", "mt", "plddt", "rsa", "d_site", "skor_zs_rank", "rank_zs_rank", "skor_activity", "rank_activity", "skor_stab", "rank_stab", "flags"]


def _jdir(job_id, jobs_dir):
    if not (job_id and all(c in "0123456789abcdef" for c in job_id) and len(job_id) == 32): raise ValueError("Geçersiz iş kimliği.")
    return os.path.join(jobs_dir, job_id)


def _status(jd, state, progress, message):
    json.dump(dict(state=state, progress=progress, message=message, updated=datetime.datetime.now().isoformat(timespec="seconds")), open(os.path.join(jd, "status.json"), "w", encoding="utf-8"), ensure_ascii=False)


def create_job(spec, jobs_dir):
    s = {**DEFAULTS, **{k: v for k, v in (spec or {}).items() if v is not None}}
    if not s.get("sequence") and not s.get("uniprot"): raise ValueError("Dizi veya UniProt numarası gerekli.")
    ev = s.get("evidence")
    if not isinstance(ev, dict) or set(ev) - {"mpnn"}:
        raise ValueError("'evidence' bir nesne olmalı ve yalnız 'mpnn' (true/false) içerebilir.")
    if not isinstance(ev.get("mpnn", False), bool):
        raise ValueError("'evidence.mpnn' true veya false olmalı.")
    s["evidence"] = {"mpnn": bool(ev.get("mpnn", False))}
    if s["target"] not in ("activity", "stability"): raise ValueError("Hedef özellik 'activity' veya 'stability' olmalı.")
    job_id = uuid.uuid4().hex; jd = os.path.join(jobs_dir, job_id); os.makedirs(jd)
    s["created"] = datetime.datetime.now().isoformat(timespec="seconds")
    json.dump(s, open(os.path.join(jd, "job.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False); _status(jd, "queued", 0, "sırada")
    return job_id


def run_job(job_id, jobs_dir):
    jd = _jdir(job_id, jobs_dir); spec = json.load(open(os.path.join(jd, "job.json"), encoding="utf-8"))
    try:
        _status(jd, "running", 1, "başladı")
        try:   # numaralandırma kapısı: kontrol/dışlama adlarının WT harfi dizide uyuşmalı (pahalı hesaptan önce)
            seq0, _acc0 = features.resolve_sequence(spec)
        except Exception:   # dizi çözülemezse (ör. UniProt'a ulaşılamadı) asıl hata tablo kurulurken gösterilir
            seq0 = None
        if seq0:
            try:
                numbering.check_spec_names(spec, seq0)
            except numbering.NumberingError as e:
                raise features.ToolError(str(e))
        df, meta = features.build_variant_table(spec, jd, progress=lambda p, m: _status(jd, "running", p, m))
        _status(jd, "running", 85, "skorlar")
        df, minfo = models.score_table(df)
        # varsayılan kolları, hedef özelliğe göre: stability ise stab kolu da açılır
        if spec["target"] == "stability" and not (spec.get("arms") or {}).get("stab"):
            spec["arms"] = {**spec["arms"], "stab": max(8, spec.get("k", 2))}
        ok, flags = selection.eligible_mask(df, spec)
        df["flags"] = ""
        df.loc[flags["near_site"], "flags"] += "NEAR_SITE;"
        df.loc[df["plddt"] < definitions.PLDDT_LOW, "flags"] += "LOW_PLDDT;"
        s0, e0 = meta["region"]; df.loc[(df.pos_full < s0 + 10) | (df.pos_full > e0 - 10), "flags"] += "BOUNDARY;"
        df.loc[~ok, "flags"] += "EXCLUDED;"
        out = df.assign(position=df["pos_full"], rsa=df["m_rsa"], d_site=df["m_d_site"])
        cols = VARIANT_COLS + [c for c in EVIDENCE_COLS if c in out.columns]
        out[cols].sort_values("rank_zs_rank").to_csv(os.path.join(jd, "variants.csv"), index=False)
        sel = selection.select_variants(df, spec); sel.to_csv(os.path.join(jd, "selection.csv"), index=False)
        json.dump(checks.run_checks(spec, df, meta, minfo) + list(sel.attrs.get("warnings", [])), open(os.path.join(jd, "warnings.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        json.dump({**meta, "models": minfo["models"]}, open(os.path.join(jd, "meta.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=str)
        report.write_reports(jd); _status(jd, "done", 100, "tamamlandı")
    except Exception as e:  # kullanıcıya anlaşılır hata, ayrıntı dosyada
        open(os.path.join(jd, "error.log"), "w", encoding="utf-8").write(traceback.format_exc())
        _status(jd, "error", 100, str(e) if isinstance(e, features.ToolError) else f"Beklenmeyen hata: {e}")


def seal_job(job_id, jobs_dir):
    jd = _jdir(job_id, jobs_dir); st = json.load(open(os.path.join(jd, "status.json"), encoding="utf-8"))
    if st["state"] != "done": raise RuntimeError("Yalnız tamamlanmış iş mühürlenebilir.")
    s = seal.seal_dir(jd); report.write_reports(jd); return s


def load_results(job_id, jobs_dir):
    jd = _jdir(job_id, jobs_dir); rd = lambda n: json.load(open(os.path.join(jd, n), encoding="utf-8")) if os.path.exists(os.path.join(jd, n)) else None
    sel = pd.read_csv(os.path.join(jd, "selection.csv")).to_dict("records") if os.path.exists(os.path.join(jd, "selection.csv")) else []
    return dict(job=rd("job.json"), status=rd("status.json"), warnings=rd("warnings.json") or [], selection=sel, meta=rd("meta.json"), seal=rd("SEAL.json"))
