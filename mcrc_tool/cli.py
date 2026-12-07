"""Komut satırı: python -m mcrc_tool.cli <komut> ...
  example OUT.json            MCR-C örnek iş tanımı yazar (ekip kararları bekleyen alanlar işaretlidir)
  run SPEC.json [--jobs DIR]  işi oluşturur ve çalıştırır, iş kimliğini yazar
  seal JOB_ID [--jobs DIR]    listeyi mühürler
  verify JOB_ID [--jobs DIR]  mührün hâlâ geçerli olduğunu doğrular
  compare JOB_ID MEAS.csv     ölçümleri içe alır ve karşılaştırır (compare modülü gerekir)
  design [--n1 8 --n2 6 --p1 0.3 --p2 0.15 --alpha 0.05 --target-power 0.8]   tasarım hesaplayıcısı (JSON yazar)
  round2 JOB_ID [--strategy static|hot|gpucb] [--n 8] [--max-per-position N] [--experimental] [--embedding GOMME.npz] [--seed 0] [--jobs DIR]
                              ikinci tur listesi (round2.json/csv). hot ve gpucb DENEYSELDİR: --experimental gerekir. gpucb: ham ölçüm (>= 2 varyant)
                              ve ESM-2 PCA(16) gömme dosyası (varsayılan MCRC_EMBED_PATH) gerekir; kanıt durumu uyarısı her çıktıda yazılır."""
import sys, json, os
from . import _paths, core, seal

EXAMPLE = {
    "name": "ÖRNEK: MCR-C (A9WIU3) — ekip kararları bekleyen alanlar işaretli", "uniprot": "A9WIU3", "region": [550, 1219], "structure": {"source": "alphafold", "path": None},
    "site": {"active": [579, 719, 731, 734, 737, 741, 773, 779], "binding": []}, "target": "activity", "k": 2,
    "arms": {"zs_rank": 8, "activity": 0, "stab": 8, "random": 6}, "exclude_positions": [], "exclude_variants": [],
    "safety_filter_angstrom": 5.0, "controls": {"pos": ["N940V", "K1106R", "S1114R"], "neg": ["R773A"]}, "seed": 0,
    "_kaynak_site": "katalitik kalıntılar: bağımsız doğrulanmış yapısal tanım (mcrc_scale/data/mcrc/struct/mcrc_site_definition_verified.json; G579, S719, Y731, R734, Y737, K741, R773, E779); UniProt A9WIU3 aktif bölge açıklaması içermez",
    "_karar_bekleyen": ["kol sayıları", "güvenlik süzgeci (Å)", "550–560 sınır bölgesi dışlansın mı", "pozitif/negatif kontrol listesi", "WT'den iyi marjı (≥ 1,5×)"]}


def _jobs(argv):
    return argv[argv.index("--jobs") + 1] if "--jobs" in argv else _paths.JOBS_DIR


def main(argv=None):
    a = list(sys.argv[1:] if argv is None else argv)
    if not a or a[0] in ("-h", "--help"): print(__doc__); return 0
    cmd = a[0]; jd = _jobs(a)
    if cmd == "example": json.dump(EXAMPLE, open(a[1], "w", encoding="utf-8"), indent=1, ensure_ascii=False); print("yazıldı", a[1]); return 0
    if cmd == "run":
        spec = json.load(open(a[1], encoding="utf-8")); jid = core.create_job(spec, jd); core.run_job(jid, jd)
        st = json.load(open(os.path.join(jd, jid, "status.json"), encoding="utf-8")); print(jid, st["state"], st["message"]); return 0 if st["state"] == "done" else 1
    if cmd == "seal": print(json.dumps(core.seal_job(a[1], jd), indent=1, ensure_ascii=False)); return 0
    if cmd == "verify":
        ok, bad = seal.verify_dir(os.path.join(jd, a[1])); print("mühür geçerli" if ok else f"MÜHÜR BOZUK: {bad}"); return 0 if ok else 2
    if cmd == "compare":
        import pandas as pd
        from . import measurements, compare
        jdir = os.path.join(jd, a[1]); scores = pd.read_csv(os.path.join(jdir, "variants.csv")); meas = measurements.to_ratio(measurements.load_measurements(a[2]))
        res = compare.compare(scores, meas); json.dump(res, open(os.path.join(jdir, "comparison.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float); print("comparison.json yazıldı"); return 0
    if cmd == "design":
        from . import design
        names = {"--n1": "n1", "--n2": "n2", "--p1": "p1", "--p2": "p2", "--alpha": "alpha", "--target-power": "target_power", "--n-select": "n_select"}
        from . import validate
        inp = {}
        try:
            for flag, key in names.items():
                if flag in a:
                    if a.index(flag) + 1 >= len(a): raise validate.InputError(f"{flag} için değer yok.")
                    txt = a[a.index(flag) + 1]
                    inp[key] = validate.as_float(txt, key, text=True) if key in ("p1", "p2", "alpha", "target_power") else validate.as_int(txt, key, text=True)
            print(json.dumps(design.calculate(inp), indent=1, ensure_ascii=False)); return 0
        except validate.InputError as e: print("HATA:", e); return 1
    if cmd == "round2":
        from . import round2
        from . import validate
        def opt(flag, cast, default):
            return cast(a[a.index(flag) + 1]) if flag in a else default
        try:
            res = round2.run_for_job(os.path.join(jd, a[1]), strategy=opt("--strategy", str, "static"),
                                     n=opt("--n", lambda t: validate.as_int(t, "n", text=True), 8), experimental="--experimental" in a,
                                     max_per_position=opt("--max-per-position", lambda t: validate.as_int(t, "max_per_position", text=True), None),
                                     embedding=opt("--embedding", str, None), seed=opt("--seed", lambda t: validate.as_int(t, "seed", text=True), 0))
        except (round2.Round2Error, validate.InputError) as e: print("HATA:", e); return 1
        for w in res["warnings"]: print(f"[{w['level']}] {w['code']}: {w['message']}")
        for r in res["rows"]: print(r["order"], r["variant"], r["reason"])
        print("round2.json ve round2.csv yazıldı"); return 0
    print("bilinmeyen komut"); print(__doc__); return 1


if __name__ == "__main__":
    sys.exit(main())
