"""Sahte (mock) çekirdek: arayüzü ve API'yi gerçek çekirdek olmadan geliştirmek/test etmek için.

mcrc_tool.core ile AYNI dört işlevi sunar:
    create_job(spec, jobs_dir) -> job_id
    run_job(job_id, jobs_dir)  -> None   (dosyaları yazar, status.json'u günceller)
    seal_job(job_id, jobs_dir) -> dict   (SEAL.json içeriği)
    load_results(job_id, jobs_dir) -> dict

Üretilen her şey SAHTE VERİDİR. job.json "notes" alanında ve raporda
'SAHTE VERİ (mock)' yazar; böylece sahte çıktı gerçek sonuçla karıştırılamaz.
Dosya yerleşimi SPEC.md'deki 'İş dizini yerleşimi' ile aynıdır.
"""
import csv
import datetime
import hashlib
import html
import json
import os
import random
import time
import uuid

from . import __version__ as _REAL_VERSION

TOOL_VERSION = "mock-" + _REAL_VERSION        # mühürdeki tool_version: gerçek sürümle tutarlı ("mock-0.2.0")
MOCK_NOTE = ("SAHTE VERİ (mock): Bu dosyalar gerçek bir hesaplamadan gelmez; "
             "yalnızca arayüz geliştirme ve test içindir. Bilimsel sonuç olarak kullanılamaz.")
FIXED_WARNING = "Bu skor aktivite artışını garanti etmez; ilk tur ölçümüyle sınanmalıdır."

STEP_DELAY = 0.05          # saniye; ilerleme çubuğu görülebilsin diye küçük bekleme
FAKE_LENGTH = 60           # sahte dizi uzunluğu
FAKE_VARIANT_COUNT = 200   # sahte varyant sayısı
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

VARIANT_COLUMNS = ["variant", "position", "wt", "mt", "plddt", "rsa", "d_site",
                   "skor_zs_rank", "rank_zs_rank", "skor_activity", "rank_activity",
                   "skor_stab", "rank_stab", "flags"]
EVIDENCE_COLUMNS = ["mpnn_llr", "zs4_score", "zs4_rank"]   # yalnız evidence.mpnn açıkken (SAHTE değerler)
SELECTION_COLUMNS = ["arm", "order", "variant", "position", "rank_in_arm", "reason"]
SEALED_FILES = ["job.json", "variants.csv", "selection.csv", "warnings.json",
                "report.md", "report.html"]
DEFAULT_ARMS = {"zs_rank": 10, "activity": 10, "stab": 5, "random": 5}


# ---------------------------------------------------------------- yardımcılar
def _now_iso():
    """Yerel saat, saniye hassasiyetinde ISO metni."""
    return datetime.datetime.now().isoformat(timespec="seconds")


def _job_path(jobs_dir, job_id, name=""):
    return os.path.join(jobs_dir, job_id, name)


def _write_json(path, data):
    """JSON'u önce geçici dosyaya yazıp yerine koyar (okuyan yarım dosya görmesin)."""
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
    for _ in range(10):  # Windows'ta okuyucu dosyayı tutuyorsa kısa süre bekle
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            time.sleep(0.02)
    os.replace(tmp, path)


def _read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def _write_status(jobs_dir, job_id, state, progress, message):
    _write_json(_job_path(jobs_dir, job_id, "status.json"),
                {"state": state, "progress": progress, "message": message})


def _read_csv(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _write_csv(path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def _sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(65536), b""):
            digest.update(block)
    return digest.hexdigest()


# ---------------------------------------------------------------- iş tanımı
def _int_list(value, field):
    """Tamsayı listesi bekler (yoksa boş liste)."""
    if value in (None, ""):
        return []
    if not isinstance(value, list):
        raise ValueError(f"'{field}' bir tamsayı listesi olmalı.")
    try:
        return [int(x) for x in value]
    except (TypeError, ValueError):
        raise ValueError(f"'{field}' yalnız tamsayı içermeli.")


def normalize_spec(spec):
    """Gelen iş tanımına varsayılanları uygular ve doğrular (ValueError, Türkçe mesaj)."""
    if not isinstance(spec, dict):
        raise ValueError("İş tanımı bir nesne (sözlük) olmalı.")
    name = str(spec.get("name") or "").strip()
    if not name:
        raise ValueError("İş adı ('name') gerekli.")
    sequence = (spec.get("sequence") or "").strip().upper() or None
    uniprot = (spec.get("uniprot") or "").strip() or None
    if not sequence and not uniprot:
        raise ValueError("Dizi ('sequence') veya UniProt kimliği ('uniprot') gerekli.")
    target = spec.get("target") or "activity"
    if target not in ("activity", "stability"):
        raise ValueError("'target' yalnız 'activity' veya 'stability' olabilir.")
    arms = dict(DEFAULT_ARMS)
    arms.update(spec.get("arms") or {})
    for arm, count in arms.items():
        if not isinstance(count, int) or count < 0:
            raise ValueError(f"Kol sayısı '{arm}' negatif olmayan tamsayı olmalı.")
    k = spec.get("k", sum(arms.values()))
    if not isinstance(k, int) or k < 1:
        raise ValueError("'k' pozitif tamsayı olmalı.")
    site = spec.get("site") or {}
    # Gerçek çekirdekle (core.create_job) AYNI doğrulama: yalnız None varsayılana düşer; [], "", 0, false vb. 400 (ValueError) verir.
    ev = spec.get("evidence")
    if ev is None:
        ev = {"mpnn": False}
    if not isinstance(ev, dict) or set(ev) - {"mpnn"}:
        raise ValueError("'evidence' bir nesne olmalı ve yalnız 'mpnn' (true/false) içerebilir.")
    if not isinstance(ev.get("mpnn", False), bool):
        raise ValueError("'evidence.mpnn' true veya false olmalı.")
    return {
        "evidence": {"mpnn": bool(ev.get("mpnn", False))},
        "name": name, "sequence": sequence, "uniprot": uniprot,
        "region": spec.get("region"),
        "structure": spec.get("structure") or {"source": "alphafold", "path": None},
        "site": {"active": _int_list(site.get("active"), "site.active"),
                 "binding": _int_list(site.get("binding"), "site.binding")},
        "target": target, "k": k, "arms": arms,
        "exclude_positions": _int_list(spec.get("exclude_positions"), "exclude_positions"),
        "exclude_variants": [str(v) for v in (spec.get("exclude_variants") or [])],
        "safety_filter_angstrom": spec.get("safety_filter_angstrom"),
        "seed": int(spec.get("seed") or 0),
    }


# ---------------------------------------------------------------- 1) create_job
def create_job(spec, jobs_dir):
    """İş dizinini ve job.json/status.json dosyalarını yazar; job_id döndürür."""
    job = normalize_spec(spec)
    job_id = uuid.uuid4().hex
    os.makedirs(_job_path(jobs_dir, job_id))
    job["job_id"] = job_id
    job["created_at"] = _now_iso()
    job["notes"] = MOCK_NOTE
    job["mock"] = True
    _write_json(_job_path(jobs_dir, job_id, "job.json"), job)
    _write_status(jobs_dir, job_id, "queued", 0, "Sıraya alındı (sahte veri).")
    return job_id


# ---------------------------------------------------------------- sahte veri üretimi
def fake_sequence(rng):
    """60 kalıntılık rastgele sahte dizi."""
    return "".join(rng.choice(AMINO_ACIDS) for _ in range(FAKE_LENGTH))


def rank_column(rows, score_key, rank_key):
    """Büyük skor = iyi: skoru boş olmayan satırlara 1'den başlayan sıra yazar."""
    scored = [r for r in rows if r[score_key] != ""]
    scored.sort(key=lambda r: -r[score_key])
    for i, row in enumerate(scored, start=1):
        row[rank_key] = i


def fake_variants(job, rng):
    """200 sahte tekli varyant satırı (SPEC'teki variants.csv sütunlarıyla)."""
    sequence = fake_sequence(rng)
    pairs = [(pos, aa) for pos in range(1, FAKE_LENGTH + 1) for aa in AMINO_ACIDS
             if aa != sequence[pos - 1]]
    rng.shuffle(pairs)
    active = job["site"]["active"] or [30]
    rows = []
    for pos, mt in pairs:
        wt = sequence[pos - 1]
        variant = f"{wt}{pos}{mt}"
        if pos in job["exclude_positions"] or variant in job["exclude_variants"]:
            continue
        zs = rng.gauss(0, 1)
        rows.append({
            "variant": variant, "position": pos, "wt": wt, "mt": mt,
            "plddt": round(min(98, max(40, rng.gauss(85, 10))), 1),
            "rsa": round(rng.random(), 3),
            "d_site": round(min(abs(pos - a) for a in active) * 1.5 + rng.random() * 3, 1),
            "skor_zs_rank": round(zs, 4),
            "skor_activity": round(0.6 * zs + rng.gauss(0, 0.8), 4),
            "skor_stab": round(-0.3 * zs + rng.gauss(0, 1), 4) if rng.random() > 0.05 else "",
            "rank_zs_rank": "", "rank_activity": "", "rank_stab": "", "flags": "",
        })
        if len(rows) == FAKE_VARIANT_COUNT:
            break
    for score, rank in (("skor_zs_rank", "rank_zs_rank"), ("skor_activity", "rank_activity"),
                        ("skor_stab", "rank_stab")):
        rank_column(rows, score, rank)
    if (job.get("evidence") or {}).get("mpnn"):   # SAHTE ek kanıt sütunları
        for row in rows:
            row["mpnn_llr"] = round(rng.gauss(0, 1.5), 4)
            row["zs4_score"] = round(row["skor_zs_rank"] + 0.5 * row["mpnn_llr"], 4)
        rank_column(rows, "zs4_score", "zs4_rank")
    for row in rows:
        flags = []
        if row["plddt"] < 70:
            flags.append("LOW_PLDDT")
        if row["position"] <= 10 or row["position"] > FAKE_LENGTH - 10:
            flags.append("BOUNDARY_REGION")
        row["flags"] = ";".join(flags)
    return rows


def pick_selection(job, rows, rng):
    """Kolları ayrık olacak şekilde seçer: her kol kendi sırasından, sonra rastgele ve kontroller."""
    chosen = set()
    selection = []

    def add(arm, row, rank_in_arm, reason):
        chosen.add(row["variant"])
        selection.append({"arm": arm, "order": len(selection) + 1, "variant": row["variant"],
                          "position": row["position"], "rank_in_arm": rank_in_arm,
                          "reason": reason + " [SAHTE VERİ]"})

    for arm in ("zs_rank", "activity", "stab"):
        rank_key = "rank_" + arm
        candidates = sorted((r for r in rows if r[rank_key] != "" and r["variant"] not in chosen),
                            key=lambda r: r[rank_key])
        for row in candidates[:job["arms"].get(arm, 0)]:
            add(arm, row, row[rank_key], f"{arm} sırasında {row[rank_key]}. (sahte skor)")
    rest = [r for r in rows if r["variant"] not in chosen]
    for row in rng.sample(rest, min(job["arms"].get("random", 0), len(rest))):
        add("random", row, "", "rastgele kontrol kolu")
    rest = [r for r in rows if r["variant"] not in chosen]
    if rest:
        add("control_pos", min(rest, key=lambda r: r["rank_zs_rank"] or 10 ** 6), "",
            "pozitif kontrol adayı (sahte)")
        rest = [r for r in rest if r["variant"] not in chosen]
    if rest:
        add("control_neg", min(rest, key=lambda r: r["d_site"]), "",
            "ölü kontrol adayı: aktif bölgeye yakın (sahte)")
    return selection


def fake_warnings(job):
    """İki sabit sahte uyarı; kararlılık hedefinde ek olarak bir kritik uyarı."""
    warnings = [
        {"code": "SUBSTRATE_NOT_MODELED", "level": "warn",
         "message": "Substrat modellenmedi; skorlar substrata özgü etkiyi yakalamaz. (sahte veri)"},
        {"code": "LOW_PLDDT", "level": "info",
         "message": "Bazı kalıntılarda pLDDT < 70; yapı tabanlı özellikler güvenilmez olabilir. (sahte veri)"},
    ]
    if (job.get("evidence") or {}).get("mpnn"):
        warnings.append({"code": "ZS4_EVIDENCE_ONLY", "level": "info",
                         "message": "ProteinMPNN/ZS4 sütunları ek kanıttır; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı. (sahte veri)"})
    if job["target"] == "stability":
        warnings.append({"code": "UNVALIDATED_TARGET", "level": "critical",
                         "message": "Kararlılık kolu aktivite için doğrulanmadı. (sahte veri)"})
    return warnings


def make_report_md(job, rows, selection, warnings):
    """Markdown raporu; en başta sahte veri uyarısı ve sabit uyarı bandı."""
    lines = [f"# Rapor: {job['name']}", "", f"> **{MOCK_NOTE}**", "", f"> {FIXED_WARNING}", "",
             f"- Toplam varyant: {len(rows)}", f"- Seçilen: {len(selection)}",
             f"- Hedef: {job['target']}", f"- Tohum (seed): {job['seed']}", "", "## Uyarılar", ""]
    lines += [f"- [{w['level']}] {w['code']}: {w['message']}" for w in warnings]
    lines += ["", "## Seçilen liste (SAHTE VERİ)", "", "| sıra | kol | varyant |", "|---|---|---|"]
    lines += [f"| {s['order']} | {s['arm']} | {s['variant']} |" for s in selection]
    return "\n".join(lines) + "\n"


def make_report_html(job, selection, warnings):
    """Basit HTML raporu (tüm metinler kaçışlanır)."""
    esc = html.escape
    items = "".join(f"<li>[{esc(w['level'])}] {esc(w['code'])}: {esc(w['message'])}</li>" for w in warnings)
    body = "".join(f"<tr><td>{s['order']}</td><td>{esc(s['arm'])}</td><td>{esc(s['variant'])}</td></tr>"
                   for s in selection)
    return ("<!doctype html><html lang='tr'><head><meta charset='utf-8'>"
            f"<title>Rapor: {esc(job['name'])}</title></head><body>"
            f"<h1>Rapor: {esc(job['name'])}</h1><p><strong>{esc(MOCK_NOTE)}</strong></p>"
            f"<p>{esc(FIXED_WARNING)}</p><h2>Uyarılar</h2><ul>{items}</ul>"
            "<h2>Seçilen liste (SAHTE VERİ)</h2><table border='1'><tr><th>sıra</th><th>kol</th>"
            f"<th>varyant</th></tr>{body}</table></body></html>")


# ---------------------------------------------------------------- 2) run_job
def run_job(job_id, jobs_dir):
    """Sahte hesaplamayı birkaç adımda yapar ve tüm çıktı dosyalarını yazar."""
    try:
        job = _read_json(_job_path(jobs_dir, job_id, "job.json"))
        rng = random.Random(job["seed"])
        _write_status(jobs_dir, job_id, "running", 10, "Girdi doğrulanıyor (sahte veri).")
        time.sleep(STEP_DELAY)
        rows = fake_variants(job, rng)
        extra = EVIDENCE_COLUMNS if (job.get("evidence") or {}).get("mpnn") else []
        _write_csv(_job_path(jobs_dir, job_id, "variants.csv"), VARIANT_COLUMNS + extra, rows)
        _write_status(jobs_dir, job_id, "running", 40, "Varyantlar ve skorlar üretildi (sahte veri).")
        time.sleep(STEP_DELAY)
        selection = pick_selection(job, rows, rng)
        _write_csv(_job_path(jobs_dir, job_id, "selection.csv"), SELECTION_COLUMNS, selection)
        _write_status(jobs_dir, job_id, "running", 70, "Liste seçildi (sahte veri).")
        time.sleep(STEP_DELAY)
        warnings = fake_warnings(job)
        _write_json(_job_path(jobs_dir, job_id, "warnings.json"), warnings)
        with open(_job_path(jobs_dir, job_id, "report.md"), "w", encoding="utf-8") as f:
            f.write(make_report_md(job, rows, selection, warnings))
        with open(_job_path(jobs_dir, job_id, "report.html"), "w", encoding="utf-8") as f:
            f.write(make_report_html(job, selection, warnings))
        time.sleep(STEP_DELAY)
        _write_status(jobs_dir, job_id, "done", 100, "Tamamlandı (SAHTE VERİ - mock).")
    except Exception as err:  # durum dosyasına hatayı yaz, sonra yeniden fırlat
        _write_status(jobs_dir, job_id, "error", 0, f"Sahte çalıştırma hatası: {err}")
        raise


# ---------------------------------------------------------------- 3) seal_job
def seal_job(job_id, jobs_dir):
    """Listeyi mühürler: dosyaların gerçek sha256 değerlerini SEAL.json'a yazar.

    job_sha256 = "ad:sha256" satırlarının (ada göre sıralı) birleşiminin sha256'sı.
    Durum 'done' değilse ValueError, zaten mühürlüyse FileExistsError fırlatır.
    """
    status = _read_json(_job_path(jobs_dir, job_id, "status.json"))
    if status.get("state") != "done":
        raise ValueError("Yalnız tamamlanmış iş mühürlenebilir.")
    files = {}
    for name in SEALED_FILES:
        path = _job_path(jobs_dir, job_id, name)
        if os.path.isfile(path):
            files[name] = _sha256_file(path)
    listing = "\n".join(f"{name}:{files[name]}" for name in sorted(files))
    seal = {"sealed_at": _now_iso(), "tool_version": TOOL_VERSION, "files": files,
            "job_sha256": hashlib.sha256(listing.encode("utf-8")).hexdigest()}
    with open(_job_path(jobs_dir, job_id, "SEAL.json"), "x", encoding="utf-8") as f:  # 'x': ikinci kez yazılamaz
        json.dump(seal, f, ensure_ascii=False, indent=2)
    return seal


# ---------------------------------------------------------------- 4) load_results
def load_results(job_id, jobs_dir):
    """İş dizinindeki tüm sonuçları tek sözlükte toplar (olmayan dosya için None)."""
    def maybe(name, reader):
        path = _job_path(jobs_dir, job_id, name)
        return reader(path) if os.path.isfile(path) else None

    return {
        "job": maybe("job.json", _read_json),
        "status": maybe("status.json", _read_json),
        "warnings": maybe("warnings.json", _read_json) or [],
        "variants": maybe("variants.csv", _read_csv) or [],
        "selection": maybe("selection.csv", _read_csv) or [],
        "seal": maybe("SEAL.json", _read_json),
    }
