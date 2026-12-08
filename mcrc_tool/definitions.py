"""Tek tanım dosyası (v0.2.1): "iyileştirici" ve eşik/sınır tanımları burada TEK yerde durur; kod buradan okur.

Kaynak belge: ıslak lab paketi karar kuralı (ölçümden önce yazılı) ve protokol v7/v8 tanımları. Bu dosyadaki sayılar
benchmark/protokol dosyalarını DEĞİŞTİRMEZ; yalnız araçtaki kopyaları tek yere toplar. Tutarsızlık testi: tests/test_v021_s6.py
(kodda gömülü 1.5/0.2/70 sabiti kalmaması, arayüz varsayılanı, lab paketi metniyle sayıların eşleşmesi).

İyileştirici: aynı seri içinde WT'ye oran >= IMPROVER_RATIO (marj: ölçüm gürültüsü için). Oran, aynı batch'in WT ortalamasına göredir.
"""

# --- iyileştirici ve kontrol kuralları (lab paketi: "Karar kuralı")
IMPROVER_RATIO = 1.5            # "WT'den iyi": oran >= 1,5 (aynı seride)
POS_CONTROL_THRESHOLD = IMPROVER_RATIO   # pozitif kontrol eşiği (lab paketi: >= 1,5xWT); compare(threshold=...) verilirse o kullanılır
NEG_CONTROL_MAX = 0.2           # ölü kontrol: <= 0,2xWT; aksi hâlde sonuçlar yorumlanmaz
# Pozitif kontrol kuralı. "any" (VARSAYILAN, lab paketi): pozitif kontrollerin EN AZ BİRİ eşiği geçmeli; hiçbiri geçmezse yorumlanmaz.
# "all" (v0.2.0'daki eski kod davranışı): HER pozitif kontrol eşiği geçmeli; biri bile altındaysa yorumlanmaz (daha katı).
POS_CONTROL_RULES = ("any", "all")
POS_CONTROL_RULE = "any"

# --- karşılaştırma uyarı sınırları
MIN_N = 10                      # ölçülen varyant sayısı bunun altındaysa N_SMALL
MIN_POSITIONS = 3               # farklı konum sayısı bunun altındaysa FEW_POSITIONS

# --- etiket ve yapı güveni
LABEL_CLIP = 2.0                # clip(log2(oran), -2, 2): protokol v7.3 (gpucb) ve v7 HOT2 (round2) aynı kırpma
PLDDT_LOW = 70.0                # pLDDT < 70: düşük yapı güveni (SaProt maskesi, LOW_PLDDT bayrağı, exclude_low_plddt)

# --- amino asit alfabesi
AA = "ACDEFGHIKLMNPQRSTVWY"


def is_improver(ratio, threshold=IMPROVER_RATIO):
    """Tek 'iyileştirici' tanımı: oran >= eşik (varsayılan IMPROVER_RATIO)."""
    return ratio >= threshold
