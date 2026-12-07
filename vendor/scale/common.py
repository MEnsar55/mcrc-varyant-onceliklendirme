"""Ortak sabitler ve yol tanımları. Depo içinde göreli; ortam değişkenleriyle değiştirilebilir."""
import sys, os
_VENDOR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _VENDOR not in sys.path:
    sys.path.insert(0, _VENDOR)  # mcrc.esm_score / mcrc.structure / mcrc.features
ROOT = os.environ.get("MCRC_WORK_ROOT", os.path.join(os.path.dirname(_VENDOR), "work"))
OUT = os.path.join(ROOT, "out")
LOGS = os.path.join(ROOT, "logs")
AF_DIR = os.path.join(ROOT, "data", "af")
EA_CSV = os.environ.get("MCRC_EA_CSV", "")            # yalnız eğitim betikleri için (depoda yok)
CLUSTER_PKL = os.environ.get("MCRC_CLUSTER_PKL", "")  # yalnız eğitim betikleri için (depoda yok)
# NOT: ESM-2, vendor/mcrc/esm_score.py içindeki MODEL ile yüklenir (facebook/esm2_t33_650M_UR50D).
# Eski sürümde burada kullanılmayan ve yanlış adlı bir ESM2 sabiti vardı; kaldırıldı.
ESM1V = os.environ.get("MCRC_ESM1V", "facebook/esm1v_t33_650M_UR90S_1")   # HF adı veya yerel klasör
SAPROT = os.environ.get("MCRC_SAPROT", "westlake-repl/SaProt_650M_AF2")   # HF adı veya yerel klasör (sürüm adı doğrulanmadı; README)
BROWSER_UA = "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/124 Safari/537.36"
AA = "ACDEFGHIKLMNPQRSTVWY"
