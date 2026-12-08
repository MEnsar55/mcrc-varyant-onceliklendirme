"""Uyarı sistemi: her çalıştırmada kullanıcıya sınırları açıkça gösterir. Kodlar SPEC.md ile aynıdır.
Düzey: info | warn | critical. Uyarılar warnings.json'a yazılır ve raporda yer alır."""
import json, os
import numpy as np
from . import _paths, structmodel, definitions

SMALL_VALIDATION_TEXT = ("Doğrulama kanıtı sınırlıdır: MCR-C'de yayınlanmış veri 5 iyileştiren (3 konum, tek laboratuvar) ve 7 tekli ölü varyanttan ibarettir; "
                         "benchmark'ta hazır skor şansın üstündedir, öğrenen katmanın katkısı gösterilememiştir. Sonuçlar ilk tur ölçümüyle sınanmalıdır.")


def _w(code, level, message):
    return {"code": code, "level": level, "message": message}


def run_checks(spec, df, meta, model_info):
    out = []
    ref_path = os.path.join(_paths.MODELS_DIR, "domain_ref.json")
    if os.path.exists(ref_path):
        ref = json.load(open(ref_path, encoding="utf-8")); off = []
        for c in ("esm2_llr", "esm2_entropy", "plddt", "loglen"):
            v = float(np.median(df[c].values))
            if v < ref[c]["p5"] or v > ref[c]["p95"]: off.append(f"{c} (medyan {v:.2f}; eğitim aralığı {ref[c]['p5']:.2f}–{ref[c]['p95']:.2f})")
        if len(off) >= 2:
            out.append(_w("OUT_OF_DOMAIN", "warn", "Bu enzimin özellik dağılımı eğitim enzimlerinin dışında: " + "; ".join(off) + ". Öğrenen modeller burada kalibre olmayabilir; hazır skor daha güvenlidir."))
    if meta["n_site_residues"] == 0:
        out.append(_w("NO_SITE_ANNOTATION", "warn", "Aktif bölge veya bağlanma bölgesi bilgisi yok: mekanizma özellikleri etkisizdir ve güvenlik süzgeci uygulanamaz. Kalıntı listesi girmeniz önerilir."))
    low = float((df["plddt"] < definitions.PLDDT_LOW).mean())
    if low > 0.05:
        out.append(_w("LOW_PLDDT", "warn", f"Varyantların %{100 * low:.1f}'i yapı güveninin düşük olduğu (pLDDT < 70) konumlarda; bu konumların skorları daha az güvenilirdir."))
    if meta["full_length"] > 1022:
        out.append(_w("LONG_SEQUENCE", "info", f"Tam dizi {meta['full_length']} kalıntı (ESM sınırı 1022); yalnızca {meta['region'][0]}–{meta['region'][1]} bölgesi puanlandı, bağlam kesilmiştir."))
    s, e = meta["region"]; edge = int(((df["pos_full"] < s + 10) | (df["pos_full"] > e - 10)).sum())
    if edge:
        out.append(_w("BOUNDARY_REGION", "info", f"{edge} varyant bölgenin ilk/son 10 kalıntısında; sınır etkisi ve yapı belirsizliği nedeniyle önerilmeden önce kontrol edilmelidir."))
    if spec.get("target") == "stability" or (spec.get("arms") or {}).get("stab", 0) > 0:
        out.append(_w("UNVALIDATED_TARGET", "warn", "Kararlılık kolu kararlılık deneylerinde hazır skoru geçti (benchmark) ama aktivite deneylerinde geçmedi; aktivite için kanıtlanmamış bir hipotez koludur."))
    if (spec.get("arms") or {}).get("activity", 0) > 0 and not model_info["models"].get("activity"):
        out.append(_w("ARM_UNAVAILABLE", "warn", "İstenen 'activity' kolu için eğitilmiş model dosyası yok; bu kol atlandı."))
    if spec.get("safety_filter_angstrom") and meta["n_site_residues"] == 0:
        out.append(_w("SAFETY_FILTER_UNAVAILABLE", "warn", "Güvenlik süzgeci istendi ama aktif bölge bilgisi olmadığından uygulanamadı."))
    out.append(_w("SUBSTRATE_NOT_MODELED", "info", "Substrat/kofaktör kimyası modellenmez; yalnızca girilen/anotlanan kalıntılara uzaklık ve elektrostatik bağlam hesaplanır."))
    out.append(_w("SMALL_VALIDATION", "warn", SMALL_VALIDATION_TEXT))
    out.append(_w("PLM_LEAKAGE_POSSIBLE", "info", "Dil modelleri ön eğitimde bu enzim ailesini görmüş olabilir; yayınlanmış varyantlarla uyum bu nedenle kanıt sayılmaz."))
    out.append(_w("ESM1V_SINGLE_MODEL", "info", "ESM-1v için tek kontrol noktası (seed 1) kullanıldı; yayınlardaki 5'li topluluk değildir."))
    out.append(_w("SAPROT_STRUCTURE_SOURCE", "info", "SaProt için yapı kaynağı: " + meta["structure_source"] + "; ProteinGym her hedefin kendi AF2 modelini kullanır, bu fark bazı küçük alanlarda skoru değiştirebilir."))
    mp = (meta or {}).get("mpnn") or {}
    if mp.get("status") == "ok":
        out.append(_w("ZS4_EVIDENCE_ONLY", "info", "ProteinMPNN sütunları (mpnn_llr, zs4_score, zs4_rank) " + structmodel.LABEL + ". Benchmark'ta ZS4 yalnız ProteinGym'de (ağırlıkla kararlılık) "
                      "hazır skoru geçti; aktivitede ve EnzyArena'da gösterilemedi. Varsayılan sıralama ve seçim hazır skordur, değişmedi."))
        if model_info.get("zs4_nan_rows"):
            out.append(_w("ZS4_NAN_ROWS", "warn", f"{model_info['zs4_nan_rows']} satırda ZS4 bileşenlerinden en az biri NaN: bu satırlarda zs4_score ve zs4_rank boştur; "
                          "ZS4 sıralaması yalnız geçerli satırlar içinde alındı."))
        if float((df["plddt"] < definitions.PLDDT_LOW).mean()) > 0.05:
            out.append(_w("ZS4_LOW_PLDDT", "warn", "ProteinMPNN yapı tabanlıdır; yapı güveni düşük (pLDDT < 70) konumlarda mpnn_llr daha az güvenilirdir."))
    elif mp.get("status") in ("unavailable", "error"):
        code = "MPNN_UNAVAILABLE" if mp["status"] == "unavailable" else "MPNN_FAILED"
        out.append(_w(code, "warn", "ProteinMPNN ek kanıtı istendi ama üretilemedi; mpnn_llr, zs4_score ve zs4_rank sütunları yok. Hazır skor sonuçları etkilenmedi. Neden: " + str(mp.get("message"))))
    return out
