"""Mühür: iş dosyalarının SHA-256 özeti, zaman damgası ve araç sürümü. Ölçümden ÖNCE alınır; sonradan değişiklik doğrulamada görünür."""
import os, json, hashlib, datetime
from . import __version__

SEALED_FILES = ["job.json", "variants.csv", "selection.csv", "warnings.json"]


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""): h.update(chunk)
    return h.hexdigest()


def code_hash():
    """Paket kaynak dosyalarının özeti (hangi kodla üretildiği)."""
    root = os.path.dirname(os.path.abspath(__file__)); h = hashlib.sha256()
    for fn in sorted(f for f in os.listdir(root) if f.endswith(".py")):
        h.update(fn.encode()); h.update(open(os.path.join(root, fn), "rb").read())
    return h.hexdigest()


def seal_dir(job_dir):
    sp = os.path.join(job_dir, "SEAL.json")
    if os.path.exists(sp): raise FileExistsError("Bu iş zaten mühürlü.")
    files = {}
    for fn in SEALED_FILES:
        p = os.path.join(job_dir, fn)
        if not os.path.exists(p): raise FileNotFoundError(f"Mühürlenecek dosya yok: {fn}")
        files[fn] = _sha(p)
    job_sha = hashlib.sha256("".join(f"{k}:{files[k]}" for k in sorted(files)).encode()).hexdigest()
    seal = dict(sealed_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), tool_version=__version__, code_sha256=code_hash(), files=files, job_sha256=job_sha)
    json.dump(seal, open(sp, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    return seal


def verify_dir(job_dir):
    """Mühür hâlâ geçerli mi? Dönüş: (bool, değişen dosyalar)."""
    seal = json.load(open(os.path.join(job_dir, "SEAL.json"), encoding="utf-8")); bad = []
    for fn, h in seal["files"].items():
        p = os.path.join(job_dir, fn)
        if not os.path.exists(p) or _sha(p) != h: bad.append(fn)
    return (not bad), bad
