"""C bileseni: ThermoMPNN duman testi, yalniz 8J2B zincir A. GPU kilidi altinda. Etiket kullanmaz.
python -I run_smoke.py  (cwd serbest; yollar mutlak)
"""
import os, sys, time, json, subprocess, shutil, ctypes, ctypes.wintypes as wt
T0 = time.perf_counter()
HERE = "D:/ISEF2/mcrc_v9/thermompnn"
EXT = f"{HERE}/ext"
for p in [f"{HERE}/stubs", f"{HERE}/deps", f"{EXT}/analysis", EXT]:
    sys.path.insert(0, p)
LOCK = "D:/ISEF2/_scratch/gpu_valid.lock"
OUTCSV = "D:/ISEF2/Plan/Plan_v9/C/thermompnn_8J2B_ssm.csv"
METR = "D:/ISEF2/Plan/Plan_v9/C/smoke_run_metrics.json"
PDB = f"{HERE}/work/8J2B_A.pdb"

def free_vm_gb():
    out = subprocess.run(["powershell", "-NoProfile", "-Command",
        "(Get-CimInstance Win32_OperatingSystem).FreeVirtualMemory/1MB"], capture_output=True, text=True).stdout.strip()
    return float(out.replace(",", "."))

def peak_ws_gb():
    class PMC(ctypes.Structure):
        _fields_ = [("cb", wt.DWORD), ("PageFaultCount", wt.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t), ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t)]
    pmc = PMC(); pmc.cb = ctypes.sizeof(PMC)
    k32 = ctypes.WinDLL("kernel32", use_last_error=True); ps = ctypes.WinDLL("psapi", use_last_error=True)
    k32.GetCurrentProcess.restype = wt.HANDLE
    ps.GetProcessMemoryInfo.argtypes = [wt.HANDLE, ctypes.POINTER(PMC), wt.DWORD]
    ps.GetProcessMemoryInfo.restype = wt.BOOL
    h = k32.GetCurrentProcess()
    ok = ps.GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb)
    if not ok: raise OSError(ctypes.get_last_error())
    return pmc.PeakWorkingSetSize / 1e9, pmc.PeakPagefileUsage / 1e9

def acquire():
    while True:
        try:
            os.mkdir(LOCK); open(f"{LOCK}/owner.txt", "w").write(f"C smoke {time.time()}"); return
        except FileExistsError:
            try:
                age = time.time() - os.path.getmtime(LOCK)
            except OSError:
                age = 0
            if age > 90 * 60:
                shutil.rmtree(LOCK, ignore_errors=True); continue
            print("lock mevcut, 30 s bekleniyor", flush=True); time.sleep(30)

def inference():
    import torch, pandas as pd
    from omegaconf import OmegaConf
    from protein_mpnn_utils import alt_parse_PDB
    from datasets import Mutation
    from thermompnn_benchmarking import get_trained_model
    from SSM import get_ssm_mutations
    config = {"training": {"num_workers": 8, "learn_rate": 0.001, "epochs": 100, "lr_schedule": True},
              "model": {"hidden_dims": [64, 32], "subtract_mut": True, "num_final_layers": 2,
                        "freeze_weights": True, "load_pretrained": True, "lightattn": True, "lr_schedule": True}}
    cfg = OmegaConf.load(f"{EXT}/local.yaml")
    merged = OmegaConf.merge(cfg, OmegaConf.create(config))
    merged.platform.thermompnn_dir = EXT
    t_load = time.perf_counter()
    model = get_trained_model(model_name=f"{EXT}/models/thermoMPNN_default.pt", config=merged, override_custom=True)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = model.eval().to(dev)
    t_loaded = time.perf_counter()
    mut_pdb = alt_parse_PDB(PDB, "A")
    seq = mut_pdb[0]["seq"]
    ml = get_ssm_mutations(mut_pdb[0])
    muts = []
    for m in ml:
        if m is None: muts.append(None); continue
        m = m.strip()
        muts.append(Mutation(position=int(m[1:-1]), wildtype=m[0], mutation=m[-1], ddG=None, pdb=mut_pdb[0]["name"]))
    if torch.cuda.is_available(): torch.cuda.reset_peak_memory_stats()
    t_inf = time.perf_counter()
    with torch.no_grad():
        pred, _ = model(mut_pdb, muts)
    if torch.cuda.is_available(): torch.cuda.synchronize()
    t_done = time.perf_counter()
    rows = []
    for mu, out in zip(muts, pred):
        if mu is None: continue
        rows.append(dict(index=mu.position, wt=mu.wildtype, mt=mu.mutation, ddG_pred=out["ddG"].detach().cpu().item()))
    df = pd.DataFrame(rows)
    df["position"] = df["index"] + 562   # seq indeksi -> A9WIU3/PDB auth numarasi (ilk cozulmus kalinti 562; bosluklar '-' ile doldurulur)
    df.to_csv(OUTCSV, index=False)
    info = dict(seq_len=len(seq), n_gap=seq.count("-"), n_rows=len(df), device=str(dev),
                gpu_name=torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
                gpu_peak_alloc_gb=torch.cuda.max_memory_allocated() / 1e9 if torch.cuda.is_available() else None,
                gpu_peak_reserved_gb=torch.cuda.max_memory_reserved() / 1e9 if torch.cuda.is_available() else None,
                t_model_load_s=t_loaded - t_load, t_inference_s=t_done - t_inf,
                torch=torch.__version__)
    return info

if __name__ == "__main__":
    fv = free_vm_gb(); print("bos sanal bellek GB", fv, flush=True)
    if fv < 9:
        print("bos sanal bellek < 9 GB; beklenip tekrar denenecek"); sys.exit(2)
    acquire()
    try:
        info = inference()
        ws, pf = peak_ws_gb()
        info.update(peak_working_set_gb=ws, peak_pagefile_gb=pf, wall_total_s=time.perf_counter() - T0, free_vm_gb_before=fv)
        json.dump(info, open(METR, "w"), indent=1)
        print(json.dumps(info, indent=1))
    finally:
        shutil.rmtree(LOCK, ignore_errors=True)
