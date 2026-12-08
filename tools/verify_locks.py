"""Kilit dosyalarının bütünlüğünü denetler.

Depodaki her '*.sha256' dosyasının ilk satırı '<64 hane SHA-256> *<dosya adı>' (veya iki boşlukla) biçimindedir.
Bu betik, adı geçen dosyayı aynı klasörde bulur, baytlarının SHA-256 özetini hesaplar ve kayıtlı değerle karşılaştırır.
Biri uyuşmazsa çıkış kodu 1'dir. Kullanım:  python tools/verify_locks.py [depo_kökü]

Önemli: bu denetim kilit dosyasının commit'ten sonra değiştirilmediğini gösterir; kilidin sonuçlardan ÖNCE yazıldığını
tek başına kanıtlamaz (commit tarihleri sahte olabilir). Önceliği gösteren en güçlü kayıt, kilit commit'inin
sonuçlardan önce GitHub'a gönderilmesidir (tag 'lock/...'); bağımsız zaman damgası (OSF/Zenodo) ayrıca alınmalıdır.
"""
import hashlib, os, re, sys

ROOT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP = {".git", "__pycache__", "node_modules"}
HEX = re.compile(r"^[0-9a-fA-F]{64}$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    n_ok = n_bad = n_skip = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in SKIP]
        for fn in sorted(filenames):
            if not fn.endswith(".sha256"):
                continue
            sp = os.path.join(dirpath, fn)
            first = open(sp, encoding="utf-8", errors="replace").readline().strip()
            m = re.match(r"^([0-9a-fA-F]{64})\s+\*?(.+)$", first)
            if not m:
                print(f"ATLANDI  {os.path.relpath(sp, ROOT)}: biçim tanınmadı"); n_skip += 1; continue
            want, name = m.group(1).lower(), m.group(2).strip()
            target = os.path.join(dirpath, name)
            rel = os.path.relpath(target, ROOT)
            if not os.path.exists(target):
                print(f"EKSIK    {rel}: kilit dosyası bulunamadı"); n_bad += 1; continue
            got = sha256(target)
            if got == want:
                print(f"TAMAM    {rel}"); n_ok += 1
            else:
                print(f"BOZUK    {rel}: kayıtlı {want[:12]}..., hesaplanan {got[:12]}..."); n_bad += 1
    print(f"\nÖzet: {n_ok} tamam, {n_bad} bozuk/eksik, {n_skip} atlandı")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
