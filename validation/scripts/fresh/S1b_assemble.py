"""FRESH adim 1b: tam varyant tablolarindan skor tablolari (CPU; ETIKET DOSYALARI ACILMAZ, etiket-skor istatistigi YOK).
Cikti: scores/SHP2_FL_scores.csv, SHP2_PTP_scores.csv, TEV_Sal25_scores_DAHILI.csv; work/*_LLR_etiketsiz.csv."""
import os, sys, json, hashlib
import numpy as np, pandas as pd
from scipy.stats import rankdata
sys.dont_write_bytecode = True
F = 'D:/ISEF2/Plan/Plan_v10/fresh/'; W = F + 'work/'; E = F + 'etiket/'
os.environ.update(MCRC_WORK_ROOT=F + 'scores/work/mcrc_root', MCRC_CACHE_DIR=F + 'scores/work/cache', MCRC_JOBS_DIR=F + 'scores/work/jobs')
sys.path.insert(0, 'D:/ISEF2/mcrc_repo')
from mcrc_tool import models
from Bio.Align import substitution_matrices
B62 = substitution_matrices.load('BLOSUM62')
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def rdlist(name):
    d = pd.read_csv(E + name); assert list(d.columns) == ['variant', 'position', 'wt', 'mt']; return d   # YALNIZ etiketsiz listeler
seqU = ''.join(l.strip() for l in open('D:/ISEF2/Plan/Plan_v10/newenz/_seen_check/Q06124.fasta') if not l.startswith('>'))
tev = ''.join(l.strip() for l in open('D:/ISEF2/Plan/Plan_v10/newenz/TEV_GROQseq/WT_from_dataset.fasta') if not l.startswith('>')).rstrip('*')[:221]
COLS = ['variant', 'position', 'wt', 'mt', 'sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt', 'blosum62']

def load_full(name, seq, off):
    df = pd.read_csv(name).rename(columns={'pos_full': 'position_tool'})
    n = len(df); assert df.variant.is_unique
    # numaralama ve WT harf denetimi
    assert all(seq[p - 1] == w for p, w in zip(df.position_tool, df.wt)), 'WT letter mismatch'
    b = [float(B62[w][t]) for w, t in zip(df.wt, df.mt)]
    nb = int((np.array(b) != df.blosum62.values).sum()); log(name.split('/')[-1], 'rows', n, 'BLOSUM62 Bio vs tool mismatches', nb)
    assert nb == 0
    d = df[['variant', 'position_tool', 'wt', 'mt', 'sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt']].rename(columns={'position_tool': 'position'}).copy()
    d['blosum62'] = b
    assert d[['sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt']].notna().all().all() and np.isfinite(d[['sap_llr', 'esm2_llr', 'esm1v_llr']].values).all()
    return d

def pool(full, lst, tag):
    m = lst.merge(full, on='variant', how='left', suffixes=('', '_t'))
    assert len(m) == len(lst) and m.sap_llr.notna().all(), f'{tag}: pool variants missing from table'
    assert (m.position == m.position_t).all() and (m.wt == m.wt_t).all() and (m.mt == m.mt_t).all()
    m = m[COLS].reset_index(drop=True)
    z = models.zs_rank_score(m); chk = rankdata(m.sap_llr) + rankdata(m.esm2_llr) + rankdata(m.esm1v_llr)
    assert np.allclose(z, chk)
    m['zs_rank'] = z
    for c, nm in [('sap_llr', 'rank_sap'), ('esm2_llr', 'rank_esm2'), ('esm1v_llr', 'rank_esm1v'), ('blosum62', 'rank_blosum62')]:
        m[nm] = rankdata(m[c].values)           # pool ici ortalama sira, buyuk = iyi (tum modeller icin LLR yuksek = iyi; BLOSUM62 yuksek = iyi)
    n = len(m)
    corr = [round(float(np.corrcoef(m.zs_rank, m[c])[0, 1]), 3) for c in ['rank_sap', 'rank_esm2', 'rank_esm1v']]
    log(f'{tag}: n={n} positions={m.position.nunique()} zs_rank min/max {m.zs_rank.min()}/{m.zs_rank.max()} (3..{3*n}) | duplicate-score rows {n - m.zs_rank.nunique()} | corr(zs_rank, sap/esm2/esm1v rank) {corr} | mean plddt {m.plddt.mean():.2f} | NaN {int(m.isna().sum().sum())}')
    return m

def write(df, path):
    df.to_csv(path, index=False, lineterminator='\n'); return sha(path)

res = {}
# ---- SHP2 FL
fl = load_full(W + 'SHP2_FL_full_variant_table.csv', seqU, 0)
assert len(fl) == 593 * 19 and fl.position.nunique() == 593
fl[COLS].to_csv(W + 'SHP2_FL_LLR_etiketsiz.csv', index=False, lineterminator='\n')
res['work/SHP2_FL_LLR_etiketsiz.csv'] = sha(W + 'SHP2_FL_LLR_etiketsiz.csv')
sfl = pool(fl, rdlist('SHP2_FL_varyant_listesi.csv'), 'SHP2_FL'); assert len(sfl) == 10899
log('SHP2_FL mean plddt over all 593 positions', round(fl.drop_duplicates('position').plddt.mean(), 2))
res['scores/SHP2_FL_scores.csv'] = write(sfl, F + 'scores/SHP2_FL_scores.csv')
# ---- SHP2 PTP (kendi havuzu, FL baglami LLR birincil; izole LLR ek sutun)
ptp_l = rdlist('SHP2_PTP_varyant_listesi.csv'); assert len(ptp_l) == 5282
sp = pool(fl, ptp_l, 'SHP2_PTP_FLctx')
if os.path.exists(W + 'SHP2_PTPiso_full_variant_table.csv'):
    iso = load_full(W + 'SHP2_PTPiso_full_variant_table.csv', seqU, 0); assert len(iso) == 289 * 19
    iso[COLS].to_csv(W + 'SHP2_PTPiso_LLR_etiketsiz.csv', index=False, lineterminator='\n')
    res['work/SHP2_PTPiso_LLR_etiketsiz.csv'] = sha(W + 'SHP2_PTPiso_LLR_etiketsiz.csv')
    si = pool(iso, ptp_l, 'SHP2_PTP_iso').rename(columns={c: 'iso_' + c for c in COLS[4:]} | {'zs_rank': 'iso_zs_rank', 'rank_sap': 'iso_rank_sap', 'rank_esm2': 'iso_rank_esm2', 'rank_esm1v': 'iso_rank_esm1v', 'rank_blosum62': 'iso_rank_blosum62'})
    assert (si.variant.values == sp.variant.values).all()
    sp = pd.concat([sp, si.drop(columns=['variant', 'position', 'wt', 'mt', 'iso_blosum62', 'iso_rank_blosum62'])], axis=1)
res['scores/SHP2_PTP_scores.csv'] = write(sp, F + 'scores/SHP2_PTP_scores.csv')
# ---- TEV
tv = load_full(W + 'TEV_full_variant_table_DAHILI.csv', tev, 0)
assert len(tv) == 221 * 19 and tv.position.nunique() == 221
tv[COLS].to_csv(W + 'TEV_LLR_etiketsiz_DAHILI.csv', index=False, lineterminator='\n')
res['work/TEV_LLR_etiketsiz_DAHILI.csv'] = sha(W + 'TEV_LLR_etiketsiz_DAHILI.csv')
st = pool(tv, rdlist('TEV_varyant_listesi_1_221.csv'), 'TEV'); assert len(st) == 3664
log('TEV WT letter at 219:', tev[218], '| plddt (fake) all >= 70:', bool((tv.plddt >= 70).all()))
res['scores/TEV_Sal25_scores_DAHILI.csv'] = write(st, F + 'scores/TEV_Sal25_scores_DAHILI.csv')
json.dump(res, open(W + 'S1b_summary.json', 'w'), indent=1)
open(W + 'S1b_assemble.log', 'w', encoding='utf-8').write('\n'.join(LOG))
log(json.dumps(res, indent=1))
