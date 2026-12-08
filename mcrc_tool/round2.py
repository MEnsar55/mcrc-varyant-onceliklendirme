"""İkinci tur listesi: ilk tur ölçümleri (measurements.to_ratio çıktısı) ve karşılaştırma sonucu (compare.compare) ışığında
sonraki tur varyant listesi. Ölçülenler ve güvenlik süzgeci/dışlamalar listeden çıkarılır.

Stratejiler
  static (VARSAYILAN, muhafazakâr): hazır skor (skor_zs_rank / rank_zs_rank) sırası, konum başına en çok N varyant (varsayılan 2).
      Ölçümler yalnız ölçülenleri dışlamak için kullanılır; sıralama ölçümden etkilenmez.
  gpucb (YALNIZ DENEYSEL, experimental=True ile): ESM-2 650M PCA(16) gömmeleri üzerinde GP-UCB (gpucb.py; protokol v7.2 ve v7.3).
      Etiket = HAM ölçüm (measurements.load_measurements 'value'; kontrol satırları etiket sayılmaz), yalnız ölçülmüş küme üzerinden
      standardize edilip ±2'ye kırpılır. En az 2 ölçülmüş varyant gerekir. Ölçülenler, güvenlik süzgeci/dışlamalar ve (verilmişse) konum sınırı dışlanır.
      KANIT DURUMU: gpucb.EVIDENCE_TEXT (yalnız ProteinGym kararlılık deneylerinde kazanç; aktivitede ve EnzyArena'da gösterilemedi).
  hot (YALNIZ DENEYSEL, experimental=True ile): konum yayılımı, v7/s2_closedloop.py'deki HOT2 kuralının aynısı:
      z0 = panelde z-puanlanmış hazır skor; her aday için ölçülmüş varyantların kırpılmış etiketi
      r_j = clip(log2(oran_j), -2, 2) ve ağırlık W_ij = 1 (aynı konum) + 0,5 (1-2 kalıntı uzaklıkta, farklı konum);
      bonus_i = sum_j(W_ij r_j) / sum_j(W_ij) (toplam ağırlık 0 ise 0); skor = z0 + bonus.
      BENCHMARK'TA KANITLANMADI: kapalı döngü uyarlaması (HOT/HOT2/BAY/COMB) EnzyArena ve ProteinGym simülasyonlarında hazır skoru geçemedi.
      Kontrol denetimi başarısızsa (interpret_blocked) hot reddedilir.

Bu modül ölçüm yapmaz, mühürlemez; yalnız yeni bir liste önerir (list_sha256 ile kaydedilebilir).
"""
import hashlib
import json

import numpy as np
import pandas as pd

from . import definitions, gpucb, numbering, validate

STRATEGIES = ("static", "hot", "gpucb")
EXPERIMENTAL_STRATEGIES = ("hot", "gpucb")
DEFAULT_N = 8
DEFAULT_MAX_PER_POSITION_STATIC = 2
HOT_CLIP = definitions.LABEL_CLIP   # v7/s2_closedloop.py: np.clip(rl, -2, 2); gpucb.LABEL_CLIP ile aynı tanım (definitions.py)
HOT_NEIGHBOR_WEIGHT = 0.5  # HOT2: 1-2 kalıntı uzaklıktaki farklı konumlar
HOT_NEIGHBOR_DIST = 2
HOT_WARNING = ("Bu strateji (hot / konum yayılımı) DENEYSELDİR ve benchmark'ta kanıtlanmadı: kapalı döngü uyarlaması "
               "EnzyArena ve ProteinGym simülasyonlarında hazır skoru geçemedi. Varsayılan ve muhafazakâr seçim 'static' (hazır skor sırası) stratejisidir.")
EXCLUDE_FLAGS = ("EXCLUDED",)          # core.run_job: dışlanan konum/varyant ve güvenlik süzgeci bu bayrağı alır


class Round2Error(ValueError):
    """Kullanıcıya gösterilecek anlaşılır hata. status/code: API'nin döndüreceği HTTP durumu ve kısa kod."""

    def __init__(self, message, status=400, code="GECERSIZ_PARAMETRE"):
        super().__init__(message)
        self.status = status
        self.code = code


def _zscore(a):
    a = np.asarray(a, float)
    sd = a.std()
    return (a - a.mean()) / sd if sd > 0 else np.zeros_like(a)


def _flags(row):
    return set(x for x in str(row if isinstance(row, str) else "").split(";") if x)


def hot2_scores(z0, positions, measured_idx, measured_labels):
    """HOT2 kuralı (v7/s2_closedloop.py score() ile aynı). Dönüş: (skor, bonus). Ölçülmüş yoksa bonus 0."""
    z0 = np.asarray(z0, float); pos = np.asarray(positions, float)
    if len(measured_idx) == 0:
        return z0.copy(), np.zeros(len(z0))
    D = np.abs(pos[:, None] - pos[np.asarray(measured_idx)][None, :])
    W = (D == 0).astype(float) + HOT_NEIGHBOR_WEIGHT * ((D > 0) & (D <= HOT_NEIGHBOR_DIST))
    sw = W.sum(1)
    rp = np.asarray(measured_labels, float)
    bonus = np.where(sw > 0, (W * rp[None, :]).sum(1) / np.maximum(sw, 1e-12), 0.0)
    return z0 + bonus, bonus


def _load_variants(variants):
    if not isinstance(variants, pd.DataFrame):
        variants = pd.read_csv(variants)
    need = ["variant", "position", "rank_zs_rank", "skor_zs_rank"]
    miss = [c for c in need if c not in variants.columns]
    if miss:
        raise Round2Error(f"Varyant tablosunda eksik sütun(lar): {', '.join(miss)}.")
    v = variants.copy().reset_index(drop=True)
    if "flags" not in v.columns:
        v["flags"] = ""
    v["flags"] = v["flags"].fillna("").astype(str)
    if "plddt" not in v.columns:
        v["plddt"] = np.nan
    return v


def _as_seq(x):
    """Liste benzeri girdi (None -> boş; küme/numpy dizisi -> liste). Tek bir metin liste SAYILMAZ (karakterlere bölünmez)."""
    if x is None:
        return []
    if isinstance(x, (set, frozenset)):
        return sorted(x, key=str)
    if hasattr(x, "tolist") and not isinstance(x, (str, bytes)):
        return x.tolist()
    return x


def _gpucb_raw(raw):
    """Ham ölçüm tablosunu doğrular: variant ve value zorunlu; control yoksa boş. Boş tablo geçerlidir (en az 2 ölçüm denetimi sonra yapılır)."""
    if not isinstance(raw, pd.DataFrame):
        raise Round2Error("Ham ölçümler bir tablo (DataFrame) olmalı (measurements.load_measurements çıktısı).", 400, "OLCUM_GECERSIZ")
    if len(raw) == 0:
        return pd.DataFrame({"variant": pd.Series(dtype=str), "value": pd.Series(dtype=float), "control": pd.Series(dtype=str)})
    miss = [c for c in ("variant", "value") if c not in raw.columns]
    if miss:
        raise Round2Error(f"Ham ölçüm tablosunda eksik sütun(lar): {', '.join(miss)} (measurements.load_measurements çıktısı verin).", 400, "OLCUM_GECERSIZ")
    out = raw.copy()
    if "control" not in out.columns:
        out["control"] = ""
    out["control"] = out["control"].fillna("").astype(str)
    return out


def _gpucb_embedding(v, embedding):
    """Gömme dosyasını yükler ve varyant tablosuyla uyumunu denetler (yanlış enzim koruması: tablonun >= %90'ı dosyada olmalı)."""
    try:
        emb = gpucb.load_embedding(embedding)
    except gpucb.GpucbError as e:
        raise Round2Error(str(e), e.status, e.code)
    cov = float(v["variant"].isin(emb["index"]).mean()) if len(v) else 0.0
    if cov < gpucb.MIN_COVERAGE:
        raise Round2Error(f"Gömme dosyası bu işin varyant tablosuyla uyuşmuyor: tablodaki varyantların yalnız %{100 * cov:.1f}'i dosyada var "
                          f"(en az %{100 * gpucb.MIN_COVERAGE:.0f} gerekir). Dosya başka bir enzime/numaralandırmaya ait olabilir: {emb['path']}. " + gpucb.EMBED_HELP,
                          409, "GOMME_UYUMSUZ")
    return emb


def _gpucb_candidates(v, elig, raw, emb, seed):
    """gpucb adaylarını skora göre sıralar. Panel = gömmesi ve hazır skoru olan tüm varyantlar (ad sırasıyla; z0 ve uzunluk ölçeği panelden).
    Etiket = yalnız ölçülmüş (kontrol olmayan) varyantların HAM değeri (replikat ortalaması). Dönüş: (adaylar DataFrame, bilgi sözlüğü)."""
    for c in ("variant", "value", "control"):
        if c not in raw.columns:
            raise Round2Error(f"Ham ölçüm tablosunda '{c}' sütunu yok (measurements.load_measurements çıktısı verin).", 400, "OLCUM_GECERSIZ")
    rows_all = raw[~raw["control"].isin(["wt", "empty"])]
    ctl = rows_all[rows_all["control"] != ""]
    lab = rows_all[rows_all["control"] == ""].copy()
    lab["value"] = pd.to_numeric(lab["value"], errors="coerce")
    if len(lab) and not np.isfinite(lab["value"].values.astype(float)).all():
        raise Round2Error("Ham ölçümlerde sonlu olmayan değer var (NaN/Infinity); gpucb etiketleri sonlu sayı olmalı.", 400, "OLCUM_GECERSIZ")
    y_by_var = lab.groupby("variant")["value"].mean()
    n_batches = int(lab["batch"].nunique()) if "batch" in lab.columns and len(lab) else 1
    ok = v["variant"].isin(emb["index"]) & np.isfinite(v["skor_zs_rank"].astype(float))
    panel = v[ok].sort_values("variant", kind="stable")
    if panel["variant"].duplicated().any():
        raise Round2Error("Varyant tablosunda yinelenen varyant adı var; gpucb için her varyant bir kez bulunmalı.", 400, "GECERSIZ_PARAMETRE")
    pos_of = {name: i for i, name in enumerate(panel["variant"])}
    meas_names = [nm for nm in y_by_var.index if nm in pos_of]
    dropped = int(len(y_by_var) - len(meas_names))
    if len(meas_names) < gpucb.MIN_LABELS:
        raise Round2Error(f"gpucb için en az {gpucb.MIN_LABELS} ölçülmüş varyant gerekir (kontrol satırları etiket sayılmaz; gömmesi ve hazır skoru olan, tabloda yer alan); "
                          f"bulunan: {len(meas_names)} (ölçülen {len(y_by_var)}, tablo/gömme dışında kalan {dropped}).", 409, "OLCUM_YETERSIZ")
    meas_idx = np.array([pos_of[nm] for nm in meas_names], dtype=int)
    meas_y = y_by_var.loc[meas_names].values.astype(float)
    z0 = gpucb.zscore(panel["skor_zs_rank"].values.astype(float))
    E = emb["Z"][[emb["index"][nm] for nm in panel["variant"]]]
    el = elig.loc[panel.index].values
    try:
        order, sc, res = gpucb.rank_candidates(z0, E, meas_idx, meas_y, eligible=el, tiebreak=gpucb.tiebreak_jitter(len(panel), seed))
    except gpucb.GpucbError as e:
        raise Round2Error(str(e), e.status, e.code)
    cand = panel.iloc[order].copy()
    cand["_score"] = res["score"][order]
    cand["_mu"] = res["mu"][order]
    cand["_sd"] = res["sd"][order]
    cand["_z0"] = z0[order]
    cand["_bonus"] = cand["_score"] - cand["_z0"]
    info = dict(n_labels=int(len(meas_idx)), n_panel=int(len(panel)), ell=res["ell"], ell_subsampled=bool(res["ell_subsampled"]),
                embedding_path=emb["path"], embedding_sha256=emb["sha256"], embedding_dim=emb["dim"], label_dropped=dropped,
                controls_not_used=int(ctl["variant"].nunique()), n_batches=n_batches, labels_flat=bool(np.std(meas_y) == 0),
                hyperparameters=dict(mean_weight=gpucb.MEAN_W, kernel="rbf", length_scale="E içi ikili uzaklık medyanı", signal_var=gpucb.SIGNAL,
                                     noise_var=gpucb.NOISE, beta=gpucb.BETA, label_clip=gpucb.LABEL_CLIP),
                evidence=gpucb.EVIDENCE_TEXT)
    return cand, info


def _gpucb_warnings(info, excluded):
    w = [dict(code="GPUCB_EXPERIMENTAL", level="critical", message=gpucb.WARNING_TEXT),
         dict(code="GPUCB_LABELS", level="info", message=f"Etiket = ham ölçüm değeri ('value'; replikatlar ortalandı), yalnız ölçülmüş {info['n_labels']} varyant üzerinden "
                                                        "standardize edilip ±2'ye kırpıldı; yüksek değerin iyi olduğu varsayılır (düşük-iyi bir ölçüm ise işareti çevirip yükleyin). "
                                                        "Gömmeler etiketsiz PCA(16); hiperparametreler protokolde sabit (ayar yok).")]
    if info["n_batches"] > 1:
        w.append(dict(code="BATCH_RAW_MIXED", level="warn", message=f"Etiket satırları {info['n_batches']} farklı batch'ten geliyor; ham değerler batch'ler arasında normalize EDİLMEZ "
                                                                   "(doğrulama tek bir ham ölçek varsayar). Batch etkisi sıralamayı bozabilir."))
    if info["label_dropped"]:
        w.append(dict(code="GPUCB_LABELS_DROPPED", level="warn", message=f"{info['label_dropped']} ölçülmüş varyant etiket olarak kullanılamadı (tabloda, gömmede veya hazır skorda yok)."))
    if info["controls_not_used"]:
        w.append(dict(code="GPUCB_CONTROLS_NOT_USED", level="info", message=f"{info['controls_not_used']} pozitif/negatif kontrol varyantı etiket olarak kullanılmadı (ölçek kontrolüdür, protokolde etiket değildir); yine de adaylardan dışlandı."))
    if info["labels_flat"]:
        w.append(dict(code="GPUCB_FLAT_LABELS", level="warn", message="Ölçülen değerlerin hepsi aynı (sd = 0): etiketler 0 kabul edildi; skor yalnız hazır skor ve keşif terimine dayanır."))
    if excluded.get("no_embedding"):
        w.append(dict(code="NO_EMBEDDING", level="warn", message=f"{excluded['no_embedding']} varyantın gömmesi gömme dosyasında yok; aday olarak dışlandı."))
    if info["ell_subsampled"]:
        w.append(dict(code="ELL_SUBSAMPLED", level="info", message=f"Aday sayısı {gpucb.ELL_EXACT_MAX} üstünde: uzunluk ölçeği (ikili uzaklık medyanı) bellek için sabit tohumlu {gpucb.ELL_EXACT_MAX} satırlık altkümeden hesaplandı "
                                                                  "(doğrulama havuzları <= 1000'di; tam hesap yalnız bellek nedeniyle yapılmadı)."))
    return w


def next_round(variants, measured, strategy="static", n=DEFAULT_N, max_per_position=None, experimental=False,
               exclude_positions=(), exclude_variants=(), exclude_low_plddt=False, comparison=None,
               raw_measurements=None, embedding=None, seed=0):
    """İkinci tur listesi.
    variants: variants.csv (DataFrame veya yol). measured: measurements.to_ratio çıktısı (variant, ratio, control, ...).
    comparison: compare.compare çıktısı (isteğe bağlı; interpret_blocked denetimi için).
    gpucb için ek girdiler: raw_measurements = measurements.load_measurements çıktısı (HAM 'value'; zorunlu), embedding = gömme npz yolu
    (None: _paths.EMBED_PATH / MCRC_EMBED_PATH), seed = yalnız tam eşit skorların bozulması için (varsayılan 0).
    Dönüş: JSON'a uygun sözlük (rows, excluded, warnings, params, list_sha256, ...)."""
    if strategy not in STRATEGIES:
        raise Round2Error(f"Bilinmeyen strateji '{strategy}'. Geçerli: {', '.join(STRATEGIES)}.")
    # Sessiz dönüştürme yok: n ve max_per_position tamsayı olmalı (3.7, 7.5, true, "5" -> hata); bayraklar true/false olmalı.
    try:
        n = validate.as_int(n, "n", 1, 500)
        if max_per_position is not None:
            max_per_position = validate.as_int(max_per_position, "max_per_position", 1, 100000)
        experimental = validate.as_bool(experimental, "experimental")
        exclude_low_plddt = validate.as_bool(exclude_low_plddt, "exclude_low_plddt")
        exclude_positions = validate.as_int_list(_as_seq(exclude_positions), "exclude_positions", 1, 10 ** 7, 100000)
        exclude_variants = validate.as_str_list(_as_seq(exclude_variants), "exclude_variants", 100000)
        seed = validate.as_int(seed, "seed", 0, 2 ** 31 - 1)
    except validate.InputError as err:
        raise Round2Error(str(err), 400, "GECERSIZ_PARAMETRE")
    if strategy in EXPERIMENTAL_STRATEGIES and not experimental:
        raise Round2Error(f"'{strategy}' stratejisi yalnız deneysel bayrağıyla (experimental=true) kullanılabilir; benchmark'ta kanıtlanmadı"
                          + (" (kanıt durumu: " + gpucb.EVIDENCE_TEXT + ")" if strategy == "gpucb" else "") + ". Varsayılan strateji 'static'tir.",
                          400, "DENEYSEL_GEREKLI")
    blocked = bool(comparison and comparison.get("interpret_blocked"))
    if strategy in EXPERIMENTAL_STRATEGIES and blocked:
        raise Round2Error(f"Kontrol denetimi başarısız (interpret_blocked): ölçümler yorumlanamaz, bu yüzden ölçüme dayanan '{strategy}' stratejisi reddedildi. "
                          "'static' stratejisi kullanılabilir (ölçümleri yalnız dışlama için kullanır).", 409, "YORUMLANAMAZ")
    if strategy == "gpucb":
        if raw_measurements is None:
            raise Round2Error("gpucb için ham ölçümler gerekir (measurements.load_measurements çıktısı; 'raw_measurements').", 409, "OLCUM_YOK")
        raw_measurements = _gpucb_raw(raw_measurements)

    v = _load_variants(variants)
    for c in ("rank_zs_rank", "skor_zs_rank", "position"):
        v[c] = pd.to_numeric(v[c], errors="coerce")
    names = set(v["variant"])

    # ölçülenler
    if strategy == "gpucb":     # ölçülenler HAM ölçüm tablosundan (WT'ye oran gerekmez)
        meas = raw_measurements[["variant", "control"]].drop_duplicates().assign(ratio=np.nan)
    else:
        meas = pd.DataFrame(columns=["variant", "ratio", "control"]) if measured is None else measured.copy()
    if len(meas) == 0:
        meas = pd.DataFrame({"variant": pd.Series(dtype=str), "ratio": pd.Series(dtype=float), "control": pd.Series(dtype=str)})
    if "ratio" not in meas.columns:
        raise Round2Error("Ölçüm tablosunda 'ratio' sütunu yok (measurements.to_ratio çıktısı verin).")
    if "control" not in meas.columns:
        meas["control"] = ""
    meas = meas[~meas["control"].isin(["wt", "empty"])]
    meas_in = meas[meas["variant"].isin(names)]
    n_not_in_table = int((~meas["variant"].isin(names)).sum())
    measured_set = set(meas_in["variant"])

    # uygunluk
    flags = v["flags"].map(_flags)
    is_excl_flag = flags.map(lambda f: bool(f & set(EXCLUDE_FLAGS)))
    near_site = flags.map(lambda f: "NEAR_SITE" in f)
    ex_pos = set(exclude_positions)
    ex_var = set(str(x).strip().upper() for x in exclude_variants)
    wt_map = numbering.wt_map_from_table(v)
    try:   # numaralandırma kapısı: dışlama adının WT harfi tablodaki konumla uyuşmalı (yanlış numaralandırma sessizce başka kalıntıyı dışlamaz)
        numbering.check_names(sorted(ex_var), wt_map, context="exclude_variants")
    except numbering.NumberingError as err:
        raise Round2Error(str(err), 400, err.code)
    unknown_ex_var = sorted(ex_var - set(v["variant"].str.upper()))      # tabloda olmayan ad: sessizce yutulmaz, uyarı verilir
    plddt = pd.to_numeric(v["plddt"], errors="coerce")
    plddt_nan = plddt.isna()
    low = (plddt < definitions.PLDDT_LOW) if exclude_low_plddt else pd.Series(False, index=v.index)
    nan_excl = (plddt_nan if exclude_low_plddt else pd.Series(False, index=v.index))   # pLDDT'si NaN olan satırlar exclude_low_plddt açıkken DIŞLANIR (belgeli)
    reasons = pd.Series("", index=v.index)
    reasons[v["variant"].isin(measured_set)] = "measured"
    reasons[(reasons == "") & near_site] = "safety_filter"
    reasons[(reasons == "") & is_excl_flag] = "excluded_in_job"
    reasons[(reasons == "") & (v["position"].isin(ex_pos) | v["variant"].str.upper().isin(ex_var))] = "excluded_by_user"
    reasons[(reasons == "") & low] = "low_plddt"
    reasons[(reasons == "") & nan_excl] = "plddt_missing"
    reasons[(reasons == "") & v["rank_zs_rank"].isna()] = "no_score"
    emb = None
    if strategy == "gpucb":
        emb = _gpucb_embedding(v, embedding)
        in_emb = v["variant"].isin(emb["index"])
        reasons[(reasons == "") & ~in_emb] = "no_embedding"
        reasons[(reasons == "") & ~np.isfinite(v["skor_zs_rank"].astype(float))] = "no_score"
    elig = reasons == ""
    excluded = {k: int((reasons == k).sum()) for k in ("measured", "safety_filter", "excluded_in_job", "excluded_by_user", "low_plddt", "plddt_missing", "no_score")}
    if strategy == "gpucb":
        excluded["no_embedding"] = int((reasons == "no_embedding").sum())
    gp_info = None

    if strategy == "gpucb":
        cap = max_per_position   # None = sınırsız (v7 simülasyonunda konum sınırı yoktu)
        cand, gp_info = _gpucb_candidates(v, elig, raw_measurements, emb, seed)
    elif strategy == "static":
        cap = DEFAULT_MAX_PER_POSITION_STATIC if max_per_position is None else max_per_position
        key = v["rank_zs_rank"].values
        bonus = np.zeros(len(v)); score = v["skor_zs_rank"].values.astype(float)
        sort_desc = False
    else:
        cap = max_per_position   # None = sınırsız (benchmark'taki HOT2 kuralı sınırsızdı)
        z0 = _zscore(v["skor_zs_rank"].values.astype(float))
        idx = [i for i, name in enumerate(v["variant"]) if name in measured_set]
        ratio_by_var = meas_in.groupby("variant")["ratio"].mean()
        labels = [float(np.clip(np.log2(max(ratio_by_var[v["variant"].iloc[i]], 1e-12)), -HOT_CLIP, HOT_CLIP)) for i in idx]
        score, bonus = hot2_scores(z0, v["position"].values, idx, labels)
        key = score
        sort_desc = True

    if strategy != "gpucb":
        cand = v[elig].copy()
        cand["_key"] = np.asarray(key)[elig.values]
        cand["_score"] = np.asarray(score)[elig.values]
        cand["_bonus"] = np.asarray(bonus)[elig.values]
        cand = cand.sort_values(["_key", "variant"], ascending=[not sort_desc, True], kind="stable")
    rows, per_pos, skipped_cap = [], {}, 0
    for _, r in cand.iterrows():
        p = int(r["position"])
        if cap is not None and per_pos.get(p, 0) >= cap:
            skipped_cap += 1
            continue
        per_pos[p] = per_pos.get(p, 0) + 1
        o = len(rows) + 1
        if strategy == "static":
            reason = f"hazır skor sırası {r['rank_zs_rank']:.0f}"
        elif strategy == "gpucb":
            reason = (f"DENEYSEL gpucb: UCB {r['_score']:.2f} = sonsal ortalama {r['_mu']:.2f} + sonsal sd {r['_sd']:.2f} (hazır skor z0 {r['_z0']:.2f}); "
                      f"hazır skor sırası {r['rank_zs_rank']:.0f}")
        else:
            reason = f"DENEYSEL hot: z0 {r['_score'] - r['_bonus']:.2f} + konum bonusu {r['_bonus']:.2f}; hazır skor sırası {r['rank_zs_rank']:.0f}"
        rows.append(dict(arm="round2_" + strategy, order=o, variant=r["variant"], position=p, rank_in_arm=float(r["rank_zs_rank"]),
                         score=float(r["_score"]), bonus=float(r["_bonus"]), reason=reason))
        if len(rows) >= n:
            break

    warnings = []
    if strategy == "hot":
        warnings.append(dict(code="HOT_EXPERIMENTAL", level="critical", message=HOT_WARNING))
    elif strategy == "gpucb":
        warnings.extend(_gpucb_warnings(gp_info, excluded))
    else:
        warnings.append(dict(code="STATIC_BASELINE", level="info", message="Hazır skor sırası (varsayılan); ölçümler yalnız ölçülenleri dışlamak için kullanıldı, sıralamayı değiştirmedi. "
                                                                           "Benchmark'ta öğrenen katmanlar ve kapalı döngü uyarlaması hazır skoru geçmedi."))
    if blocked:
        warnings.append(dict(code="CONTROLS_FAILED", level="critical", message="Kontrol denetimi başarısız (interpret_blocked): ilk tur ölçümleri yorumlanamaz; "
                                                                                 "bu liste yalnız hazır skor sırasına ve ölçülenlerin dışlanmasına dayanır."))
    if len(rows) < n:
        warnings.append(dict(code="FEWER_THAN_REQUESTED", level="warn", message=f"İstenen {n} varyanttan yalnız {len(rows)} uygun aday bulundu "
                                                                               f"(uygun aday {int(elig.sum())}; konum sınırı nedeniyle atlanan {skipped_cap})."))
    if unknown_ex_var:
        shown = ", ".join(unknown_ex_var[:20]) + (f" ... (+{len(unknown_ex_var) - 20})" if len(unknown_ex_var) > 20 else "")
        warnings.append(dict(code="EXCLUDE_VARIANT_NOT_IN_TABLE", level="warn", message=f"exclude_variants içindeki {len(unknown_ex_var)} ad varyant tablosunda yok ve dışlama için kullanılamadı: {shown}."))
    if exclude_low_plddt and excluded["plddt_missing"]:
        warnings.append(dict(code="PLDDT_MISSING_EXCLUDED", level="warn", message=f"exclude_low_plddt açık: pLDDT değeri NaN (eksik) olan {excluded['plddt_missing']} varyant da dışlandı "
                                                                              "(yapı güveni bilinmeyen satır güvenilir sayılmaz)."))
    meas_numbering = numbering.check_names(sorted(set(meas["variant"].astype(str))), wt_map, context="ölçüm adları", raise_error=False)
    if meas_numbering["mismatches"]:
        warnings.append(dict(code="MEASURED_NUMBERING_MISMATCH", level="critical",
                             message=numbering._message("ölçüm adları ve varyant tablosu", meas_numbering["mismatches"], meas_numbering["shift"])
                                     + " Bu ölçümler tablodaki varyantlarla eşleşmedi; dışlama için kullanılamadı."))
    if n_not_in_table:
        warnings.append(dict(code="MEASURED_NOT_IN_TABLE", level="info", message=f"{n_not_in_table} ölçüm satırı varyant tablosunda yok (kontrol veya başka numaralandırma olabilir); dışlama için kullanılamadı."))
    if strategy == "hot" and not measured_set:
        warnings.append(dict(code="HOT_NO_MEASUREMENTS", level="warn", message="Ölçülmüş varyant yok; hot stratejisi hazır skor sırasına eşdeğer."))
    n_hits = None
    if comparison:
        n_hits = comparison.get("n_hits")
        if n_hits == 0:
            warnings.append(dict(code="NO_HITS_ROUND1", level="warn", message="İlk turda eşiği geçen varyant yok; ikinci turun hangi stratejiyle iyileşeceğine dair ölçüm bilgisi yok."))
    digest = hashlib.sha256(("\n".join(r["variant"] for r in rows) + f"|{strategy}").encode("utf-8")).hexdigest()
    res = dict(strategy=strategy, experimental=bool(experimental), params=dict(n=n, max_per_position=cap, exclude_low_plddt=bool(exclude_low_plddt),
               exclude_positions=sorted(ex_pos), exclude_variants=sorted(ex_var)),
               n_measured_used=len(measured_set), n_eligible=int(elig.sum()), excluded=excluded, skipped_by_position_cap=skipped_cap,
               n_hits_round1=n_hits, interpret_blocked=blocked, rows=rows, warnings=warnings, list_sha256=digest,
               note="Bu liste önerisidir; ölçümden ve karardan ekip sorumludur. Mühürlemek için listeyi ayrıca kaydedin (list_sha256).")
    if gp_info is not None:
        res["params"]["seed"] = int(seed)
        res["gpucb"] = {k: gp_info[k] for k in ("n_labels", "n_panel", "ell", "ell_subsampled", "embedding_path", "embedding_sha256", "embedding_dim",
                                                "label_dropped", "controls_not_used", "n_batches", "labels_flat", "hyperparameters", "evidence")}
    return res


def to_csv(result, path):
    cols = ["arm", "order", "variant", "position", "rank_in_arm", "score", "bonus", "reason"]
    pd.DataFrame(result["rows"], columns=cols).to_csv(path, index=False)


def run_for_job(job_dir, strategy="static", n=DEFAULT_N, max_per_position=None, experimental=False, exclude_positions=(),
                exclude_variants=(), exclude_low_plddt=False, write=True, embedding=None, seed=0):
    """İş dizininden okur (variants.csv, measurements.csv, comparison.json), sonucu round2.json ve round2.csv olarak YENİ dosyalara yazar
    (mühürlü dosyalara dokunmaz). Ölçüm yoksa Round2Error. embedding/seed yalnız gpucb içindir (gömme npz yolu; None: MCRC_EMBED_PATH)."""
    import os
    from . import measurements
    vp = os.path.join(job_dir, "variants.csv"); mp = os.path.join(job_dir, "measurements.csv")
    if not os.path.isfile(vp):
        raise Round2Error("Önce iş tamamlanmalı: variants.csv yok.", 409, "SONUC_YOK")
    if not os.path.isfile(mp):
        raise Round2Error("İkinci tur için önce ilk tur ölçümleri yüklenmeli (measurements.csv yok).", 409, "OLCUM_YOK")
    try:
        raw = measurements.load_measurements(mp)
        meas = measurements.to_ratio(raw)
    except (ValueError, KeyError) as e:
        raise Round2Error(f"Kayıtlı ölçümler işlenemedi: {e}", 400, "OLCUM_GECERSIZ")
    cp = os.path.join(job_dir, "comparison.json")
    cmp_ = json.load(open(cp, encoding="utf-8")) if os.path.isfile(cp) else None
    res = next_round(vp, meas, strategy=strategy, n=n, max_per_position=max_per_position, experimental=experimental,
                     exclude_positions=exclude_positions, exclude_variants=exclude_variants, exclude_low_plddt=exclude_low_plddt, comparison=cmp_,
                     raw_measurements=raw, embedding=embedding, seed=seed)
    if write:
        json.dump(res, open(os.path.join(job_dir, "round2.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        to_csv(res, os.path.join(job_dir, "round2.csv"))
    return res
