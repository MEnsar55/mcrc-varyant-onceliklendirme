"""AmiE adim 1 (yalniz skorlama). Etiket-skor istatistigi HESAPLANMAZ.
Kilit: KRITERLER_AmiE_2026-12-08.md (sha256 8fccb8b3...). Dondurulmus kod: D:/ISEF2/mcrc_repo (85a0cd7), degistirilmez.
Asamalar: (0) SHA ve dizi denetimi, (1) GPU kilidi altinda build_variant_table (bolge [1,346], ofset 0), (2) birlesim kumesi icin
etiketsiz LLR tablosu, (3) her substrat icin kendi olculmus kumesinde zs_rank / tek-model sirasi ve BLOSUM62, skor CSV'leri."""
import os, sys, time, json, shutil, subprocess, hashlib, ctypes, ctypes.wintypes as wt_
D = 'D:/ISEF2/Plan/Dis_Dogrulama/AmiE/'
LOCK = 'D:/ISEF2/_scratch/gpu_valid.lock'
REPO = 'D:/ISEF2/mcrc_repo'
WORK = D + 'work/'
sys.path.insert(0, REPO); os.chdir(REPO)
import numpy as np, pandas as pd
from scipy.stats import rankdata

T0 = time.time()
LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()

def peak_ws_gb():
    class PMC(ctypes.Structure):
        _fields_ = [('cb', wt_.DWORD), ('PageFaultCount', wt_.DWORD), ('PeakWorkingSetSize', ctypes.c_size_t), ('WorkingSetSize', ctypes.c_size_t),
                    ('QuotaPeakPagedPoolUsage', ctypes.c_size_t), ('QuotaPagedPoolUsage', ctypes.c_size_t), ('QuotaPeakNonPagedPoolUsage', ctypes.c_size_t),
                    ('QuotaNonPagedPoolUsage', ctypes.c_size_t), ('PagefileUsage', ctypes.c_size_t), ('PeakPagefileUsage', ctypes.c_size_t)]
    pm = PMC(); pm.cb = ctypes.sizeof(pm)
    k = ctypes.windll.kernel32; k.GetCurrentProcess.restype = ctypes.c_void_p
    ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(k.GetCurrentProcess()), ctypes.byref(pm), pm.cb)
    return pm.PeakWorkingSetSize / 1e9, pm.PeakPagefileUsage / 1e9

def free_vm_gb():
    r = subprocess.run(['powershell', '-NoProfile', '-Command', '(Get-CimInstance Win32_OperatingSystem).FreeVirtualMemory/1MB'], capture_output=True, text=True)
    return float(r.stdout.strip().replace(',', '.'))

def acquire():
    while True:
        try:
            os.mkdir(LOCK); return
        except FileExistsError:
            age = (time.time() - os.path.getmtime(LOCK)) / 60
            if age > 90:
                log('stale lock, removing', age); shutil.rmtree(LOCK, ignore_errors=True); continue
            log('lock held, waiting 30 s'); time.sleep(30)

# ---- (0) kilit ve girdi denetimi
crit_sha = sha(D + 'KRITERLER_AmiE_2026-12-08.md')
assert crit_sha == '8fccb8b3f5c6fc1450bb4580feb1dd761f21ef4c8936250de7ae91f1d84a37ef', crit_sha
log('criteria sha256 OK', crit_sha)
UP = ''.join(open(D + 'data_ref/P11436.fasta').read().split('\n')[1:]).strip()
assert len(UP) == 346
lab = pd.read_csv(D + 'AmiE_labels_long.csv')
assert len(lab) == 18808 and lab.variant.nunique() == 6416
cnt = lab.groupby('substrate').size().to_dict(); log('label rows', cnt)
assert cnt == {'ACT': 6289, 'IB': 6228, 'PR': 6291}
# WT harfleri UniProt ile (341/341, ofset 0)
wtpos = lab.drop_duplicates('variant')[['position', 'wt']].drop_duplicates()
assert wtpos.position.nunique() == 341 and all(UP[p - 1] == w for p, w in zip(wtpos.position, wtpos.wt))
log('WT letters vs UniProt P11436 (offset 0): 341/341 positions OK')
uni = lab.drop_duplicates('variant')[['variant', 'position', 'wt', 'mt']].reset_index(drop=True)
assert len(uni) == 6416

# ---- (1) LLR hesabi (bir kez, birlesim kumesi icin; tum 346x19 degisim hesaplanir, birlesim alt kumesi alinir)
FULL = WORK + 'AmiE_full_variant_table.csv'
meta = {}
if not os.path.exists(FULL):
    from mcrc_tool import features
    seq = UP
    spec = {"sequence": seq, "uniprot": "P11436", "region": [1, 346], "structure": {"source": "alphafold", "path": None}, "site": {"active": [], "binding": []}}
    for attempt in range(1, 6):
        for t in range(8):
            fv = free_vm_gb(); log('free VM GB', round(fv, 2))
            if fv >= 9: break
            time.sleep(240)
        else:
            raise RuntimeError('free virtual memory < 9 GB after waiting')
        acquire()
        try:
            t1 = time.time()
            try:
                df, meta = features.build_variant_table(spec, WORK, progress=lambda pc, m: log('progress', pc, m))
                log('built', len(df), 'rows in', round(time.time() - t1, 1), 's')
                break
            except Exception as e:
                msg = f'{type(e).__name__}: {e}'
                log('build failed attempt', attempt, msg)
                host = ('1455' in msg) or ('out of memory' in msg.lower())
                if not host or attempt >= 5: raise
        finally:
            shutil.rmtree(LOCK, ignore_errors=True)
        log('host-memory problem, waiting 240 s before retry'); time.sleep(240)
    df.to_csv(FULL, index=False)
    json.dump(meta, open(WORK + 'AmiE_meta.json', 'w'), default=str, indent=1)
else:
    log('full variant table exists, reusing', FULL)
    df = pd.read_csv(FULL)
    meta = json.load(open(WORK + 'AmiE_meta.json')) if os.path.exists(WORK + 'AmiE_meta.json') else {}
log('meta', meta)

# ---- (2) birlesim kumesi, etiketsiz LLR tablosu
df = df.rename(columns={'pos_full': 'position_tool'})
assert df.variant.is_unique and len(df) == 346 * 19
m = uni.merge(df[['variant', 'position_tool', 'wt', 'mt', 'sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt', 'blosum62']], on='variant', how='left', suffixes=('', '_t'))
assert len(m) == 6416 and m[['sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt']].notna().all().all()
assert (m.position == m.position_tool).all() and (m.wt == m.wt_t).all() and (m.mt == m.mt_t).all()
from Bio.Align import substitution_matrices
B62 = substitution_matrices.load('BLOSUM62')
m['blosum62_bio'] = [float(B62[w][t]) for w, t in zip(m.wt, m.mt)]
nb = int((m.blosum62_bio != m.blosum62).sum()); log('BLOSUM62 Bio vs tool column mismatches:', nb)
llr = m[['variant', 'position', 'wt', 'mt', 'sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt']].copy()
llr['blosum62'] = m.blosum62_bio
llr.to_csv(WORK + 'AmiE_LLR_labelfree.csv', index=False, lineterminator='\n')
log('label-free LLR table', len(llr), 'rows; columns', list(llr.columns))

# ---- (3) substrat basina skorlar (kendi olculmus kume icinde sira)
from mcrc_tool import models
out = {}
for s in ['ACT', 'PR', 'IB']:
    g = lab[lab.substrate == s].copy()
    g = g.merge(llr.drop(columns=['position', 'wt', 'mt']), on='variant', how='left')
    assert g[['sap_llr', 'esm2_llr', 'esm1v_llr', 'plddt', 'blosum62']].notna().all().all()
    g = g.reset_index(drop=True)
    g['zs_rank'] = models.zs_rank_score(g)
    # kontrol: elle ayni formul
    chk = rankdata(g.sap_llr) + rankdata(g.esm2_llr) + rankdata(g.esm1v_llr)
    assert np.allclose(chk, g.zs_rank)
    # etiket bayraklarini bagimsiz yeniden uret ve tablodakiyle esitle (esikler kilitte sabit)
    z, z1, z2 = g.zeta, g.zeta_rep1, g.zeta_rep2
    gp = (z > 0.15).astype(int); g0 = (z > 0).astype(int); g2 = (z > 0.30).astype(int); gr = ((z > 0.15) & (z1 > 0.15) & (z2 > 0.15)).astype(int)
    assert (gp == g.imp_primary).all() and (g0 == g.imp_gt0).all() and (g2 == g.imp_gt030).all() and (gr == g.imp_gt015_both_reps).all()
    o = pd.DataFrame({'variant': g.variant, 'position': g.position, 'wt': g.wt, 'mt': g.mt, 'zeta': g.zeta, 'zeta_rep1': g.zeta_rep1, 'zeta_rep2': g.zeta_rep2,
                      'good_primary': gp, 'good_D0': g0, 'good_D2': g2, 'good_DR': gr, 'unsel_reads': g.unsel_reads,
                      'sap_llr': g.sap_llr, 'esm2_llr': g.esm2_llr, 'esm1v_llr': g.esm1v_llr, 'plddt': g.plddt, 'blosum62': g.blosum62,
                      'zs_rank': g.zs_rank, 'U': g.terminal, 'E': g.enzyarena_own, 'O': g.reliable_reads})
    path = D + f'scores/AmiE_scores_{s}.csv'
    o.to_csv(path, index=False, lineterminator='\n')
    out[s] = (path, o)
    nties = int(len(o) - o.zs_rank.nunique())
    log(f'{s}: rows {len(o)} positions {o.position.nunique()} | zs_rank min/max {o.zs_rank.min()}/{o.zs_rank.max()} (expected range 3..{3*len(o)}) | duplicate-score rows {nties} | '
        f'flags sum U={int(o.U.sum())} E={int(o.E.sum())} O={int(o.O.sum())} | NaN cells {int(o.drop(columns=["unsel_reads"]).isna().sum().sum())}')
    # sira saglik: zs_rank 3 modelin sira toplami; her tek-model sirasi ile zs_rank arasindaki korelasyon etiket icermez
    log(f'{s}: rank-sum sanity: corr(zs_rank, rank sap/esm2/esm1v) =',
        [round(float(np.corrcoef(o.zs_rank, rankdata(o[c]))[0, 1]), 3) for c in ['sap_llr', 'esm2_llr', 'esm1v_llr']])
    # sayim denetimi (etiket-skor degil)
    log(f'{s}: counts K_primary={int(o.good_primary.sum())} D0={int(o.good_D0.sum())} D2={int(o.good_D2.sum())} DR={int(o.good_DR.sum())}')

res = {s: sha(p) for s, (p, _) in out.items()}
res['AmiE_LLR_labelfree.csv'] = sha(WORK + 'AmiE_LLR_labelfree.csv')
res['AmiE_full_variant_table.csv'] = sha(FULL)
wsg, pfg = peak_ws_gb()
res.update(runtime_s=round(time.time() - T0, 1), peak_working_set_gb=round(wsg, 2), peak_pagefile_gb=round(pfg, 2), criteria_sha=crit_sha)
log('SHA/summary', json.dumps(res, indent=1))
json.dump(res, open(WORK + 'S1_summary.json', 'w'), indent=1)
open(WORK + 'S1_score.log', 'w', encoding='utf-8').write('\n'.join(LOG))
