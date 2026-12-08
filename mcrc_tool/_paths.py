"""Ortak yol ayarları. Depo kökünden göreli çalışır; her yol ortam değişkeniyle değiştirilebilir.
Araç, vendor/ altındaki `scale` ve `mcrc` modüllerini ve models/ altındaki eğitilmiş model dosyasını kullanır."""
import sys, os

TOOL_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # depo kökü
SCALE_ROOT = os.environ.get("MCRC_SCALE_ROOT", os.path.join(TOOL_ROOT, "vendor"))
MODELS_DIR = os.path.join(TOOL_ROOT, "models")
CACHE_DIR = os.environ.get("MCRC_CACHE_DIR", os.path.join(TOOL_ROOT, "cache"))
JOBS_DIR = os.environ.get("MCRC_JOBS_DIR", os.path.join(TOOL_ROOT, "jobs"))
VENDOR = os.path.join(TOOL_ROOT, "vendor")
if VENDOR not in sys.path:
    sys.path.insert(0, VENDOR)      # scale.* ve mcrc.* modülleri
for d in (MODELS_DIR, CACHE_DIR, JOBS_DIR):
    os.makedirs(d, exist_ok=True)

# ProteinMPNN (isteğe bağlı ek kanıt, evidence.mpnn): resmi depo klasörü ve ağırlık adı ortam değişkeniyle ayarlanır.
# Klasör veya ağırlık dosyası yoksa özellik sessizce devre dışı kalır (structmodel.availability() nedenini söyler).
MPNN_REPO = os.environ.get("MCRC_MPNN_REPO", os.path.join(TOOL_ROOT, "third_party", "ProteinMPNN"))
MPNN_WEIGHTS = os.environ.get("MCRC_MPNN_WEIGHTS", "v_48_020")

# gpucb (DENEYSEL ikinci tur stratejisi): ESM-2 650M PCA(16) gömme dosyası (npz; anahtarlar 'variants' ve 'Z').
# Başka enzim için tools/make_embeddings.py ile üretilir. Dosya yoksa gpucb net bir hata verir (409 GOMME_YOK).
EMBED_PATH = os.environ.get("MCRC_EMBED_PATH", os.path.join(TOOL_ROOT, "results", "embed", "mcrc_pca16.npz"))
