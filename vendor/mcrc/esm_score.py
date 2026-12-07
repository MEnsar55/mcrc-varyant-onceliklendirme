"""ESM-2 maskeli marjinal skorlar. Yalnızca istenen konumlar maskelenir (aynı kod hem eğitim
panelleri hem MCR-C için)."""
import os
import numpy as np

HF_CACHE = os.environ.get("MCRC_HF_CACHE") or None   # None: varsayılan HF önbelleği
MODEL = "facebook/esm2_t33_650M_UR50D"
AA = "ACDEFGHIKLMNPQRSTVWY"


def load_model(device="cuda", name=MODEL):
    import torch
    from transformers import AutoTokenizer, EsmForMaskedLM
    tok = AutoTokenizer.from_pretrained(name, cache_dir=HF_CACHE)
    dt = torch.float16 if device == "cuda" else torch.float32
    model = EsmForMaskedLM.from_pretrained(name, cache_dir=HF_CACHE, torch_dtype=dt).to(device).eval()
    return tok, model


def masked_logprobs(seq, positions, tok, model, device="cuda", batch=16, max_len=1022):
    """seq: dizi (<= max_len). positions: 1-tabanlı konumlar.
    Dönüş: {konum: np.array(20) log-softmax (AA sırası ACDEFGHIKLMNPQRSTVWY)}."""
    import torch
    assert len(seq) <= max_len, f"dizi çok uzun: {len(seq)}"
    ids = tok(seq, return_tensors="pt")["input_ids"].to(device)
    aid = [tok.convert_tokens_to_ids(a) for a in AA]
    out = {}
    positions = sorted(set(positions))
    with torch.no_grad():
        for s in range(0, len(positions), batch):
            chunk = positions[s:s + batch]
            x = ids.repeat(len(chunk), 1)
            for r, pos in enumerate(chunk):
                x[r, pos] = tok.mask_token_id  # <cls> ofseti: konum p -> indeks p
            lg = model(input_ids=x).logits.float()
            for r, pos in enumerate(chunk):
                out[pos] = torch.log_softmax(lg[r, pos], -1)[aid].cpu().numpy()
    return out
