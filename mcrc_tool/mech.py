"""G_mech özellikleri (protokol v6.0): aktif bölge/bağlanma bölgesi uzaklığı, çözücüye açıklık (RSA), yük değişimi, perdelenmiş Coulomb.
Tanımlar protocol_amendments_v6_0.md ile birebir aynıdır; parametreler (10 Å perde, 12 Å yarıçap, 40 Å doldurma) değiştirilmez."""
import os, json, math, time, urllib.request, urllib.error
import numpy as np
from . import _paths
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree

CHG = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0}
MAXASA = dict(A=129, R=274, N=195, D=193, C=167, E=223, Q=225, G=104, H=224, I=197, L=201, K=236, M=224, F=240, P=159, S=155, T=172, W=285, Y=263, V=174)
ACT_T = {"Active site"}; BIND_T = {"Binding site", "Metal binding"}
FILL, LAM, RMAX = 40.0, 10.0, 12.0
MECH_COLS = ["m_d_act", "m_d_bind", "m_d_site", "m_has_act", "m_has_bind", "m_rsa", "m_dq", "m_esp_site", "m_esp_local"]
UA = "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/124 Safari/537.36"


def _http(url, tries=5):
    """(metin, durum): 'ok' | 'notfound' | 'fail'. Geçici hata önbelleğe yazılmaz."""
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=40) as r:
                return r.read().decode("utf-8"), "ok"
        except urllib.error.HTTPError as e:
            if e.code in (400, 404, 410): return None, "notfound"
            time.sleep(2 ** (k + 1))
        except Exception:
            time.sleep(2 ** (k + 1))
    return None, "fail"


def uniprot_record(acc):
    """UniProt JSON kaydı (önbellekli). Dönüş: dict veya None (kalıcı yok). Geçici hatada RuntimeError."""
    f = os.path.join(_paths.CACHE_DIR, f"uniprot_{acc}.json")
    if os.path.exists(f):
        d = json.load(open(f, encoding="utf-8")); return None if d.get("_missing") else d
    txt, st = _http(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    if st == "fail": raise RuntimeError("UniProt'a ulaşılamadı: " + acc)
    d = json.loads(txt) if st == "ok" else {"_missing": True}
    json.dump(d, open(f, "w", encoding="utf-8")); return None if d.get("_missing") else d


def uniprot_annotation(acc):
    """-> (aktif bölge konumları, bağlanma konumları, kayıt var mı)."""
    d = uniprot_record(acc)
    if d is None: return set(), set(), False
    act, bind = set(), set()
    for ft in d.get("features", []):
        t = ft.get("type")
        if t not in ACT_T | BIND_T: continue
        loc = ft.get("location", {}); s, e = loc.get("start", {}).get("value"), loc.get("end", {}).get("value")
        if not isinstance(s, int) or not isinstance(e, int) or e - s > 30: continue
        (act if t in ACT_T else bind).update(range(s, e + 1))
    return act, bind, True


def _one(three):
    from Bio.PDB.Polypeptide import three_to_index, index_to_one
    try: return index_to_one(three_to_index(three))
    except Exception: return "X"


def pos_features(path, act, bind):
    """Yapı dosyasından konum (1..L, CA'lı kalıntı sırası) düzeyi özellikler. act/bind: yapı sırası numaraları."""
    s = PDBParser(QUIET=True).get_structure("x", path); ShrakeRupley().compute(s, level="R")
    ch = list(s[0])[0]; res = [r for r in ch.get_residues() if "CA" in r]
    xyz = np.array([r["CA"].coord for r in res]); aa = np.array([_one(r.get_resname()) for r in res]); L = len(res)
    rsa = np.array([min(1.0, r.sasa / MAXASA.get(a, 200.0)) for r, a in zip(res, aa)])
    q = np.array([CHG.get(a, 0.0) for a in aa]); tree = cKDTree(xyz); phi = np.zeros(L)
    for i, nb in enumerate(tree.query_ball_point(xyz, RMAX)):
        nb = [j for j in nb if j != i and q[j] != 0]
        if nb:
            r = np.linalg.norm(xyz[nb] - xyz[i], axis=1)
            phi[i] = float(np.sum(q[nb] * np.exp(-r / LAM) / np.maximum(r, 3.0)))

    def dist(S):
        idx = [p - 1 for p in S if 1 <= p <= L]
        if not idx: return np.full(L, FILL), 0
        d, _ = cKDTree(xyz[idx]).query(xyz); return np.minimum(d, FILL), 1
    d_act, h_act = dist(act); d_bind, h_bind = dist(bind)
    return dict(aa="".join(aa), rsa=rsa, phi=phi, d_act=d_act, d_bind=d_bind, has_act=h_act, has_bind=h_bind, L=L)


def variant_rows(pf, mp, pos, wt, mt):
    """Varyant satırları için G_mech. pos: dizi numarası; mp: dizi -> yapı konumu. Dönüş: (dict sütun->dizi, geçerli maske)."""
    n = len(pos); out = {c: np.full(n, np.nan) for c in MECH_COLS}; ok = np.zeros(n, bool)
    for i, (p, w, m) in enumerate(zip(pos, wt, mt)):
        sp = mp.get(int(p))
        if sp is None or sp > pf["L"]: continue
        j = sp - 1; ok[i] = True
        dq = CHG.get(m, 0.0) - CHG.get(w, 0.0); dsite = min(pf["d_act"][j], pf["d_bind"][j]); has = pf["has_act"] or pf["has_bind"]
        out["m_d_act"][i] = pf["d_act"][j]; out["m_d_bind"][i] = pf["d_bind"][j]; out["m_d_site"][i] = dsite
        out["m_has_act"][i] = pf["has_act"]; out["m_has_bind"][i] = pf["has_bind"]; out["m_rsa"][i] = pf["rsa"][j]; out["m_dq"][i] = dq
        out["m_esp_site"][i] = dq * math.exp(-dsite / LAM) / max(dsite, 3.0) if has else 0.0
        out["m_esp_local"][i] = dq * pf["phi"][j]
    return out, ok
