"""gpucb için gömme dosyası üretir: bir enzim alanının TÜM tekli ikame varyantlarının ESM-2 650M gömmesi + etiketsiz PCA(16).

Uyarlama kaynağı: D:\\ISEF2\\mcrc_scale\\v7\\s9_mcrc_embed.py (MCR-C, A9WIU3 550-1219). Gömme ve PCA kodu AYNEN v7/s4_embed.py'den gelir
(load_esm, embed_seqs, pca16_unlabeled: son katman, kalıntı başına ortalama havuzlama, özel belirteçler hariç; PCA yalnız etiketsiz gömmelerden,
sonra sütun standardizasyonu). Etiket kullanılmaz. Çıktı npz anahtarları: variants (ör. "F754E": WT + konum + mutant; konum UniProt numaralandırması)
ve Z (n, 16 float32). Varyant adı biçimi, mcrc_tool'un variants.csv 'variant' sütunuyla aynıdır (bölge başlangıcı dahil gerçek konum numarası).

AĞIRDIR (GPU gerekir; MCR-C alanı: 12.730 varyant, ölçülen ≈ 940 s, RTX 4070 Laptop 8 GB). Testlerde ÇALIŞTIRILMAZ; yalnız --dry-run
(GPU yok, dizi/varyant adları ve özetleri) testlerde kullanılır.

Kullanım:
  python tools/make_embeddings.py --uniprot A9WIU3 --region 550 1219 --out D:\\...\\mcrc_pca16.npz
  python tools/make_embeddings.py --sequence MKT... --region 1 300 --out gomme.npz
  python tools/make_embeddings.py --uniprot A9WIU3 --region 550 1219 --dry-run          (GPU'suz: ad sayısı ve alan özeti)
Mevcut çıktı dosyasının üzerine yazmaz (--force ile yazar). Alan uzunluğu <= 1000 olmalıdır (tek geçiş, kayan pencere yok).
"""
import argparse
import hashlib
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

AA = "ACDEFGHIKLMNPQRSTVWY"
MAX_LEN = 1000
SCALE_V7 = r"D:\ISEF2\mcrc_scale\v7"


class EmbedError(ValueError):
    pass


def domain_sequence(full_seq, start, end):
    """full_seq'in [start, end] (1 tabanlı, uçlar dahil) alanı."""
    if not (1 <= start < end <= len(full_seq)):
        raise EmbedError(f"Bölge geçersiz: [{start}, {end}], dizi uzunluğu {len(full_seq)}.")
    dom = full_seq[start - 1:end]
    if len(dom) > MAX_LEN:
        raise EmbedError(f"Alan {len(dom)} kalıntı; en çok {MAX_LEN} (tek geçiş, kayan pencere yok).")
    bad = sorted(set(dom) - set(AA))
    if bad:
        raise EmbedError(f"Alanda standart olmayan kalıntı(lar): {bad}.")
    return dom


def build_variants(dom, start):
    """Alandaki tüm tekli ikameler (konum-öncelikli, AA sırası; s9_mcrc_embed.py ile aynı sıra). Dönüş: (adlar, varyant dizileri)."""
    names, seqs = [], []
    for i, wt in enumerate(dom):
        for mt in AA:
            if mt == wt:
                continue
            names.append(f"{wt}{start + i}{mt}")
            seqs.append(dom[:i] + mt + dom[i + 1:])
    return names, seqs


def get_full_sequence(args):
    if args.sequence:
        return args.sequence.strip().upper(), "sequence"
    if args.uniprot:
        from mcrc_tool import features    # önbellekli UniProt kaydı (cache/uniprot_<ACC>.json); yoksa ağdan alır
        return features.fetch_uniprot_sequence(args.uniprot.strip()), "uniprot:" + args.uniprot.strip()
    raise EmbedError("--uniprot veya --sequence gerekli.")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--uniprot")
    ap.add_argument("--sequence")
    ap.add_argument("--region", nargs=2, type=int, metavar=("BASLA", "BITIS"), help="1 tabanlı, uçlar dahil; verilmezse tüm dizi")
    ap.add_argument("--out", help="çıktı .npz yolu (--dry-run dışında zorunlu)")
    ap.add_argument("--force", action="store_true", help="var olan çıktı dosyasının üzerine yaz")
    ap.add_argument("--dry-run", action="store_true", help="GPU kullanma; yalnız varyant adlarını ve özetini yaz")
    a = ap.parse_args(argv)
    try:
        full, src = get_full_sequence(a)
        s, e = a.region if a.region else (1, len(full))
        dom = domain_sequence(full, s, e)
        names, seqs = build_variants(dom, s)
    except EmbedError as err:
        print("HATA:", err)
        return 1
    rep = dict(source=src, region=[s, e], dom_len=len(dom), n=len(names), sha_dom=hashlib.sha256(dom.encode()).hexdigest(),
               variants_sha256=hashlib.sha256("\n".join(names).encode()).hexdigest())
    if a.dry_run:
        print(json.dumps(rep, indent=1))
        return 0
    if not a.out:
        print("HATA: --out gerekli.")
        return 1
    if os.path.exists(a.out) and not a.force:
        print(f"HATA: {a.out} zaten var; üzerine yazmak için --force.")
        return 1
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    t0 = time.time()
    import numpy as np
    if SCALE_V7 not in sys.path:
        sys.path.insert(0, SCALE_V7)
    import s4_embed as E       # v7.2 gömme kodu (DEĞİŞTİRİLMEDİ; yalnız içe aktarılır)
    tok, model = E.load_esm()
    raw = E.embed_seqs(seqs, tok, model)
    Z = E.pca16_unlabeled(raw)
    np.savez(a.out, variants=np.array(names), Z=Z)
    rep.update(seconds=round(time.time() - t0), pca_dim=int(Z.shape[1]), model=E.MODEL)
    json.dump(rep, open(a.out + ".report.json", "w", encoding="utf-8"), indent=1)
    print("ok", len(names), Z.shape, rep["seconds"], "s ->", a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
