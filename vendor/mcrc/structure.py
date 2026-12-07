"""Yapı bilgisi: AlphaFold DB modelinden 3Di dizisi (mini3di) + pLDDT, SaProt maskeli marjinal skoru.
SaProt jetonu = amino asit (büyük harf) + 3Di durumu (küçük harf); düşük pLDDT'de durum '#'."""
import numpy as np
import mini3di
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio.Align import PairwiseAligner

AA = "ACDEFGHIKLMNPQRSTVWY"
_ENC = mini3di.Encoder()


def load_af(path):
    """AlphaFold PDB -> (aa_dizisi, 3Di_dizisi(büyük), pLDDT dizisi). Yalnızca CA'sı olan kalıntılar."""
    s = PDBParser(QUIET=True).get_structure("x", path)
    ch = list(s[0])[0]
    res = [r for r in ch.get_residues() if "CA" in r]
    aa = "".join(index_to_one(three_to_index(r.get_resname())) for r in res)
    di = _ENC.build_sequence(_ENC.encode_chain(ch))
    pl = np.array([r["CA"].get_bfactor() for r in res])
    assert len(aa) == len(di) == len(pl)
    return aa, di, pl


def map_positions(wt_seq, struct_seq, min_identity=0.95):
    """Panel dizisi -> yapı dizisi konum eşlemesi (1-tabanlı). Kimlik düşükse None."""
    if wt_seq == struct_seq:
        return {i: i for i in range(1, len(wt_seq) + 1)}
    al = PairwiseAligner(); al.mode = "global"; al.match_score = 1; al.mismatch_score = -1
    al.open_gap_score = -2; al.extend_gap_score = -0.5
    aln = al.align(wt_seq, struct_seq)[0]
    m, ident = {}, 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        for k in range(e1 - s1):
            m[int(s1) + k + 1] = int(s2) + k + 1
            ident += wt_seq[s1 + k] == struct_seq[s2 + k]
    return m if ident / len(wt_seq) >= min_identity else None


def saprot_logprobs(aa, di, plddt, positions, tok, model, device="cuda", cut=70.0, batch=16):
    """aa/di/plddt: yapı numaralı diziler. positions: 1-tabanlı. Dönüş: {konum: log-olasılık(20)}."""
    import torch
    dl = [d.lower() if p >= cut else "#" for d, p in zip(di, plddt)]
    ids = tok.convert_tokens_to_ids(["<cls>"] + [a + d for a, d in zip(aa, dl)] + ["<eos>"])
    assert tok.unk_token_id not in ids, "bilinmeyen SaProt jetonu"
    base = torch.tensor([ids], device=device)
    out = {}
    pos = sorted(set(positions))
    with torch.no_grad():
        for s in range(0, len(pos), batch):
            ch = pos[s:s + batch]
            x = base.repeat(len(ch), 1)
            for r, p in enumerate(ch):
                x[r, p] = tok.convert_tokens_to_ids("#" + dl[p - 1])
            lg = model(input_ids=x).logits.float()
            for r, p in enumerate(ch):
                cand = tok.convert_tokens_to_ids([a + dl[p - 1] for a in AA])
                out[p] = torch.log_softmax(lg[r, p], -1)[cand].cpu().numpy()
    return out
