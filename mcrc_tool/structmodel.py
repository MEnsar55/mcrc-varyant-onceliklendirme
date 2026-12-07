"""ZS4 için isteğe bağlı ek kanıt: resmi ProteinMPNN (dauparas/ProteinMPNN, ağırlık v_48_020) ile tekli ikame LLR'si.

  mpnn_llr(varyant) = log p(mt | omurga + zincirin geri kalanı) - log p(wt | ...)
  Mod: model.conditional_probs (= protein_mpnn_run.py --conditional_probs_only 1), konum başına, i en son kodlanır,
  yabanıl tip dizi bağlam olarak verilir; omurga gürültüsü 0, tohum 0; randn girdisi sabit (=1) -> deterministik.
  Çağrı, mcrc_scale/audit11/scripts/mpnn_core.py ile aynıdır (aynı depo, aynı ağırlık, aynı çağrı).

ZS4 = SaProt + ESM-2 + ESM-1v + ProteinMPNN panel içi sıra toplamı (zs4_score); zs4_rank: 1 = en iyi.

ÖNEMLİ SINIR: Bu bir EK KANIT sütunudur. Varsayılan sıralamayı (skor_zs_rank) ve seçimi DEĞİŞTİRMEZ.
Benchmark'ta ProteinMPNN eklenmiş ZS4 yalnız ProteinGym'de (ağırlıkla kararlılık deneylerinde) hazır skoru geçti;
aktivite deneylerinde ve EnzyArena'da gösterilemedi. Yapı tabanlıdır; yapı kalitesine (pLDDT) duyarlıdır.

Yol/ağırlık yoksa özellik sessizce devre dışıdır: availability() (bool, neden) döndürür, hiçbir hata fırlatılmaz.
"""
import hashlib
import logging
import os
import sys
import warnings
import numpy as np

from . import _paths

log = logging.getLogger("mcrc_tool.structmodel")

AAS = "ACDEFGHIKLMNPQRSTVWY"
ALPHA = "ACDEFGHIKLMNPQRSTVWYX"
LABEL = "ek kanıt; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı"
_state = {"mod": None, "models": {}}

# Güvenli yükleme (torch.load weights_only=True) başarısız olursa SESSİZCE pickle'a düşülmez. Klasik (pickle) yükleme yalnız dosyanın
# SHA-256'sı aşağıdaki bilinen değerlerden biriyle eşleşirse yapılır (rastgele pickle = rastgele kod çalıştırma). Eşleşmezse hata.
# v_48_020.pt: resmi ProteinMPNN deposu (dauparas/ProteinMPNN, vanilla_model_weights); bu makinede
# D:/ISEF2/mcrc_scale/audit11/dl_mpnn/repo/vanilla_model_weights/v_48_020.pt dosyasından hesaplandı (sha256sum).
KNOWN_PICKLE_SHA256 = {
    "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd": "v_48_020.pt",
}


class WeightsError(RuntimeError):
    """Ağırlık dosyası güvenli biçimde yüklenemedi ve bilinen-özet izni yok."""


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_checkpoint(path, device="cpu"):
    """Ağırlık dosyasını yükler. Önce weights_only=True. Başarısızsa: dosyanın SHA-256'sı KNOWN_PICKLE_SHA256 içindeyse
    weights_only=False'a (pickle) izin verilir; değilse WeightsError. Her geri düşüşte uyarı günlüğü yazılır.
    MCRC_MPNN_REPO başka klasöre yönlendirilmiş olsa da denetim aynıdır (özet dosya içeriğine bakar, yola değil)."""
    import torch
    try:
        return torch.load(path, map_location=device, weights_only=True)
    except Exception as e:  # noqa: BLE001
        first = f"{type(e).__name__}: {str(e)[:200]}"
    digest = file_sha256(path)
    known = KNOWN_PICKLE_SHA256.get(digest)
    if known is None:
        log.warning("ProteinMPNN ağırlığı weights_only=True ile yüklenemedi (%s) ve SHA-256 (%s) bilinen değerlerle eşleşmiyor: pickle yüklemesi REDDEDİLDİ (%s).",
                    first, digest, path)
        raise WeightsError(f"Ağırlık dosyası güvenli biçimde yüklenemedi ve SHA-256'sı ({digest}) bilinen değerlerle eşleşmiyor; "
                           f"güvenlik nedeniyle pickle ile yüklenmedi: {path}")
    log.warning("ProteinMPNN ağırlığı weights_only=True ile yüklenemedi (%s); SHA-256 bilinen %s ile eşleşti, weights_only=False (pickle) ile yükleniyor: %s.",
                first, known, path)
    return torch.load(path, map_location=device, weights_only=False)


def weights_path():
    return os.path.join(_paths.MPNN_REPO, "vanilla_model_weights", _paths.MPNN_WEIGHTS + ".pt")


def availability():
    """(kullanılabilir mi, neden). Yalnız dosya varlığına bakar; torch/depo içe aktarılmaz."""
    repo = _paths.MPNN_REPO
    if not os.path.isdir(repo):
        return False, f"ProteinMPNN deposu bulunamadı: {repo} (MCRC_MPNN_REPO ortam değişkeniyle ayarlanır)."
    if not os.path.isfile(os.path.join(repo, "protein_mpnn_utils.py")):
        return False, f"ProteinMPNN deposunda protein_mpnn_utils.py yok: {repo}."
    if not os.path.isfile(weights_path()):
        return False, f"ProteinMPNN ağırlık dosyası bulunamadı: {weights_path()} (MCRC_MPNN_WEIGHTS ile ad ayarlanır)."
    return True, "ProteinMPNN kullanılabilir."


def _import():
    """Resmi depodan işlevleri tembel içe aktarır (depo klasörü sys.path'e eklenir)."""
    if _state["mod"] is None:
        if _paths.MPNN_REPO not in sys.path:
            sys.path.insert(0, _paths.MPNN_REPO)
        import protein_mpnn_utils as m  # noqa: WPS433
        _state["mod"] = m
    return _state["mod"]


def _device():
    import torch
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def _get_model(backbone_noise=0.0):
    key = (_paths.MPNN_WEIGHTS, backbone_noise)
    if key not in _state["models"]:
        import torch
        m = _import(); dev = _device()
        ck = load_checkpoint(weights_path(), dev)    # önce weights_only=True; pickle yalnız bilinen SHA-256 ile (load_checkpoint)
        model = m.ProteinMPNN(ca_only=False, num_letters=21, node_features=128, edge_features=128, hidden_dim=128,
                              num_encoder_layers=3, num_decoder_layers=3, augment_eps=backbone_noise, k_neighbors=ck["num_edges"])
        model.to(dev); model.load_state_dict(ck["model_state_dict"]); model.eval()
        _state["models"][key] = model
    return _state["models"][key]


def free():
    """Modeli bellekten bırakır (ESM/SaProt'tan sonra GPU belleği için)."""
    _state["models"].clear()
    try:
        import torch
        torch.cuda.empty_cache()
    except Exception:  # noqa: BLE001
        pass


def position_logprobs(pdb_path, positions, chain="A", backbone_noise=0.0, seed=0):
    """positions: yapıdaki 1 tabanlı kalıntı sırası (PDB sırası). Dönüş: ({sıra: 20 log-olasılık (AAS sırası)}, yapı dizisi)."""
    import copy
    import torch
    m = _import(); dev = _device()
    pd_list = m.parse_PDB(pdb_path, ca_only=False)
    ds = m.StructureDatasetPDB(pd_list, truncate=None, max_length=200000)
    prot = ds[0]; seq = prot["seq_chain_" + chain]
    cid = {prot["name"]: ([chain], [])}
    out = m.tied_featurize([copy.deepcopy(prot)], dev, cid, None, None, None, None, None, ca_only=False)
    X, S, mask, chain_M, cea = out[0], out[1], out[2], out[4], out[5]
    chain_M_pos, residue_idx = out[10], out[12]
    torch.manual_seed(seed)
    model = _get_model(backbone_noise)
    sel = torch.zeros_like(chain_M)
    for p in positions:
        sel[0, p - 1] = 1.0
    cm = chain_M * chain_M_pos * sel
    with torch.no_grad():
        randn = torch.ones(chain_M.shape, device=dev)
        lp = model.conditional_probs(X, S, mask, cm, residue_idx, cea, randn, False)
    lp = lp[0].float().cpu().numpy()
    idx = [ALPHA.index(a) for a in AAS]
    return {p: lp[p - 1, idx] for p in positions}, seq


def llr_for_variants(pdb_path, seq_to_struct, positions, wt, mt, progress=None):
    """Tekli ikame LLR'leri. seq_to_struct: {dizi konumu: yapı sırası}; positions/wt/mt: aynı uzunlukta diziler (dizi konumu, WT harfi, mutant harfi).
    Dönüş: np.ndarray (varyant sayısı). Yapıdaki WT harfi verilenle uyuşmazsa ValueError (sessiz yanlış üretmez)."""
    uniq = sorted(set(int(p) for p in positions))
    missing = [p for p in uniq if p not in seq_to_struct]
    if missing:
        raise ValueError(f"{len(missing)} konum yapıda yok (örn. {missing[:5]}).")
    struct_pos = [int(seq_to_struct[p]) for p in uniq]
    if progress: progress("ProteinMPNN: konum başına koşullu olasılıklar")
    lps, sseq = position_logprobs(pdb_path, struct_pos)
    wt_of = {}
    for p, w in zip(positions, wt):
        wt_of[int(p)] = w
    for p in uniq:
        if sseq[int(seq_to_struct[p]) - 1] != wt_of[p]:
            raise ValueError(f"Yapıdaki kalıntı verilen diziyle uyuşmuyor (konum {p}: yapı {sseq[int(seq_to_struct[p]) - 1]}, dizi {wt_of[p]}).")
    out = np.empty(len(positions), dtype=float)
    for i, (p, w, x) in enumerate(zip(positions, wt, mt)):
        lp = lps[int(seq_to_struct[int(p)])]
        out[i] = float(lp[AAS.index(x)] - lp[AAS.index(w)])
    return out


ZS4_COMPONENTS = ("sap_llr", "esm2_llr", "esm1v_llr", "mpnn_llr")


def zs4_columns(df):
    """df: sap_llr, esm2_llr, esm1v_llr, mpnn_llr sütunlu. Dönüş: (zs4_score, zs4_rank) dizileri (1 = en iyi).
    NaN-farkında: dört bileşenin HEPSİ tanımlı olan satırlar geçerlidir; sıralama yalnız geçerli satırlar içinde (panel içi) yapılır.
    En az bir bileşeni NaN olan satırlarda zs4_score ve zs4_rank NaN'dır (bir bileşendeki tek NaN artık tüm sütunu NaN yapmaz).
    NaN satır varsa UserWarning ve günlük uyarısı verilir (sayı ile)."""
    from scipy.stats import rankdata
    ok = np.ones(len(df), bool)
    for c in ZS4_COMPONENTS:
        ok &= df[c].notna().values
    score = np.full(len(df), np.nan); rank = np.full(len(df), np.nan)
    n_bad = int((~ok).sum())
    if n_bad:
        per = {c: int(df[c].isna().sum()) for c in ZS4_COMPONENTS if df[c].isna().any()}
        msg = (f"ZS4: {n_bad}/{len(df)} satırda en az bir bileşen NaN ({per}); bu satırlarda zs4_score ve zs4_rank NaN, "
               f"sıralama yalnız {int(ok.sum())} geçerli satır içinde yapıldı.")
        log.warning(msg)
        warnings.warn(msg, UserWarning, stacklevel=2)
    if ok.sum() == 0:
        return score, rank
    g = df[ok]
    s = sum(rankdata(g[c].values) for c in ZS4_COMPONENTS)
    score[ok] = s; rank[ok] = rankdata(-s, method="average")
    return score, rank
