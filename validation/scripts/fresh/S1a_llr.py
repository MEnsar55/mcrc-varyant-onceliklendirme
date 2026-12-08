"""FRESH adim 1a: ham LLR (yalniz skorlama, GPU fp16, dondurulmus kod). Etiket dosyalari ACILMAZ.
Kullanim: python S1a_llr.py {shp2fl|tev|ptpiso}. Kilit: KRITERLER_FRESH_2026-12-08.md (sha256 5c100c3d...)."""
import os, sys, time, json, shutil, subprocess, hashlib, ctypes, ctypes.wintypes as wt_
TASK = sys.argv[1]
F = 'D:/ISEF2/Plan/Plan_v10/fresh/'
WORK = F + 'work/'
SW = F + 'scores/work/'
for d in ('mcrc_root/data/af', 'cache', 'jobs', 'run_' + TASK):
    os.makedirs(SW + d, exist_ok=True)
os.environ.update(MCRC_WORK_ROOT=SW + 'mcrc_root', MCRC_CACHE_DIR=SW + 'cache', MCRC_JOBS_DIR=SW + 'jobs',
                  MCRC_ESM1V='D:/ISEF2/_scratch/feas_esm/esm1v_local', MCRC_SAPROT='D:/ISEF2/_scratch/feas_esm/saprot_local',
                  MCRC_HF_CACHE='D:\\ISEF2\\_scratch\\feas_esm\\hf', HF_HUB_OFFLINE='1', TRANSFORMERS_OFFLINE='1',
                  TEMP='D:\\ISEF2\\_scratch\\tmp', TMP='D:\\ISEF2\\_scratch\\tmp', PYTHONDONTWRITEBYTECODE='1')
LOCK = 'D:/ISEF2/_scratch/gpu_valid.lock'
REPO = 'D:/ISEF2/mcrc_repo'
sys.dont_write_bytecode = True
sys.path.insert(0, REPO); os.chdir(REPO)
import numpy as np, pandas as pd
T0 = time.time(); LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()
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

# ---- girdi denetimi
assert sha(F + 'KRITERLER_FRESH_2026-12-08.md') == '5c100c3df7b3f485e086f323030f217730aa1daf961f7f641e54583e132050d5'
assert sha(REPO.replace('mcrc_repo', 'mcrc_v10') + '/sim_h4.py') == '63858377d469e982fb85301ffac0aa88842c12ca38de456de286adc07d7415b8'
AFSHA = 'e9a415cf3a3c2c40c253e2b97d81f022d6c9f4d3ec31959a33fdb4131a32debc'
USHA = 'edf4658b4f4a69df27c1f133844d5e72a55ba58285965f3db5b610e4772bd123'
TSHA = 'e3a4e868211ee5e8851a78131ecd1c3a581a55027a6978231302328a077f3062'
log('task', TASK, 'locks OK')
from mcrc_tool import features
from mcrc.structure import map_positions, load_af

def seq_fasta(p): return ''.join(l.strip() for l in open(p) if not l.startswith('>')).rstrip('*')
if TASK in ('shp2fl', 'ptpiso'):
    assert sha(F + 'yapi/AF_Q06124/AF-Q06124-F1-model.pdb') == AFSHA and sha(F + 'yapi/UNIPROT_Q06124/Q06124.json') == USHA
    shutil.copy(F + 'yapi/AF_Q06124/AF-Q06124-F1-model.pdb', SW + 'mcrc_root/data/af/Q06124.pdb')
    shutil.copy(F + 'yapi/UNIPROT_Q06124/Q06124.json', SW + 'cache/uniprot_Q06124.json')
    assert sha(SW + 'mcrc_root/data/af/Q06124.pdb') == AFSHA and sha(SW + 'cache/uniprot_Q06124.json') == USHA
    seq = seq_fasta('D:/ISEF2/Plan/Plan_v10/newenz/_seen_check/Q06124.fasta'); assert len(seq) == 593
    region = [1, 593] if TASK == 'shp2fl' else [243, 531]
    spec = {"sequence": seq, "uniprot": "Q06124", "region": region, "structure": {"source": "alphafold", "path": None}, "site": {"active": [], "binding": []}}
    expect_n = (region[1] - region[0] + 1) * 19
else:
    assert sha(F + 'yapi/TEV_1LVM_A_sahte_plddt.pdb') == TSHA
    seq = seq_fasta('D:/ISEF2/Plan/Plan_v10/newenz/TEV_GROQseq/WT_from_dataset.fasta'); assert len(seq) == 236
    seq221 = seq[:221]; region = [1, 221]
    spec = {"sequence": seq221, "uniprot": None, "region": region, "structure": {"source": "upload", "path": F + 'yapi/TEV_1LVM_A_sahte_plddt.pdb'}, "site": {"active": [], "binding": []}}
    expect_n = 221 * 19
    _orig = features.load_struct
    def load_struct_parent(path):
        st = _orig(path)
        if st['aa'] != seq221:
            assert len(st['aa']) == len(seq221)
            nd = [i + 1 for i, (a, b) in enumerate(zip(st['aa'], seq221)) if a != b]
            log('replacing', len(nd), 'structure residue letters by data-WT letters at positions', nd, '; n_plddt>=70', int((st['pl'] >= 70).sum()), '/', len(st['pl']))
            st['aa'] = seq221
        return st
    features.load_struct = load_struct_parent

# model oncesi yapi adimlarinin hizli denetimi (CPU)
path, src = features.get_structure(spec, spec['uniprot'], spec['sequence'], SW)
aa_full, _, _ = load_af(path); mp = map_positions(spec['sequence'], aa_full)
assert mp is not None; log('structure', src, 'n_res', len(aa_full), 'map ok', all(mp.get(p) for p in range(region[0], region[1] + 1)))

import torch
log('torch', torch.__version__, 'cuda', torch.cuda.is_available(), torch.cuda.get_device_name(0) if torch.cuda.is_available() else '')
import transformers; log('transformers', transformers.__version__)
assert torch.cuda.is_available()

RUN = SW + 'run_' + TASK
df = meta = None
for attempt in range(1, 6):
    for t in range(8):
        fv = free_vm_gb(); log('free VM GB', round(fv, 2))
        if fv >= 9: break
        time.sleep(240)
    else:
        raise RuntimeError('free virtual memory < 9 GB after waiting')
    acquire()
    ok = False
    try:
        t1 = time.time()
        try:
            df, meta = features.build_variant_table(spec, RUN, progress=lambda pc, m: log('progress', pc, m))
            log('built', len(df), 'rows in', round(time.time() - t1, 1), 's'); ok = True
        except Exception as e:
            msg = f'{type(e).__name__}: {e}'
            log('build failed attempt', attempt, msg)
            host = ('1455' in msg) or ('out of memory' in msg.lower())
            if not host or attempt >= 5: raise
    finally:
        shutil.rmtree(LOCK, ignore_errors=True)
    if ok: break
    log('host-memory problem, waiting 240 s before retry'); time.sleep(240)
assert len(df) == expect_n, (len(df), expect_n)
out = {'shp2fl': 'SHP2_FL', 'tev': 'TEV', 'ptpiso': 'SHP2_PTPiso'}[TASK]
if TASK == 'tev': FULL = WORK + 'TEV_full_variant_table_DAHILI.csv'
else: FULL = WORK + out + '_full_variant_table.csv'
df.to_csv(FULL, index=False, lineterminator='\n')
wsg, pfg = peak_ws_gb()
info = dict(task=TASK, meta=meta, runtime_s=round(time.time() - T0, 1), peak_working_set_gb=round(wsg, 2), peak_pagefile_gb=round(pfg, 2),
            device='cuda fp16 (frozen default; ESM-2/ESM-1v via load_model fp16, SaProt fp16)', torch=torch.__version__, transformers=transformers.__version__,
            gpu=torch.cuda.get_device_name(0), full_table=FULL, full_table_sha256=sha(FULL), n_rows=len(df), attempts=attempt)
json.dump(info, open(WORK + f'S1a_{TASK}_info.json', 'w'), default=str, indent=1)
open(WORK + f'S1a_{TASK}.log', 'w', encoding='utf-8').write('\n'.join(LOG))
log('DONE', json.dumps(info, default=str))
