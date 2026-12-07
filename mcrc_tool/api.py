"""mcrc_tool REST API (Flask). Ayrıntılar SPEC.md 'REST API' bölümünde.

Bu katman yalnız şunları kullanır:
  * çekirdeğin dört işlevi: create_job, run_job, seal_job, load_results
  * iş dizinindeki dosyalar (job.json, status.json, variants.csv, ...)
  * ölçüm/karşılaştırma/plaka modülleri (mcrc_tool.measurements, .compare, .plate), ihtiyaç anında içe aktarılır.

create_app(jobs_dir, core=None): core verilmezse mcrc_tool.core tembel (lazy) içe aktarılır;
verilirse (ör. core_mock) o nesne kullanılır.

Hatalar her zaman JSON'dur: {"error": "Türkçe mesaj", "code": "KISA_KOD"}.
"""
import csv
import importlib
import json
import math
import os
import re
import tempfile
import threading
import time
from datetime import datetime
from urllib.parse import urlparse

from flask import Flask, jsonify, request, send_from_directory
from werkzeug.exceptions import HTTPException

from . import definitions, validate
from .validate import InputError

STATIC_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "static")
MAX_UPLOAD_BYTES = 10 * 1024 * 1024  # 10 MB
DEFAULT_THRESHOLD = definitions.IMPROVER_RATIO   # "WT'den iyi" eşiği (tek tanım: definitions.py)

# İş kimliği: yalnız onaltılık (hex) ya da UUID biçimi. Böylece ".." veya "/" geçemez.
HEX_ID = re.compile(r"^[0-9a-f]{8,64}$", re.IGNORECASE)
UUID_ID = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$", re.IGNORECASE)

# /download/<ad> için beyaz liste: bunun dışındaki hiçbir ad servis edilmez.
ALLOWED_DOWNLOADS = ("job.json", "status.json", "variants.csv", "selection.csv", "warnings.json",
                     "SEAL.json", "report.md", "report.html", "report.pdf",
                     "measurements.csv", "comparison.json", "round2.json", "round2.csv")
REPORT_TYPES = {"md": "text/markdown; charset=utf-8",
                "html": "text/html; charset=utf-8",
                "pdf": "application/pdf"}

# CSV sütunlarından metin kalanlar; diğerleri sayıya çevrilir (boş -> None).
TEXT_COLUMNS = {"variant", "wt", "mt", "flags", "arm", "reason"}
MEASUREMENT_COLUMNS = ["variant", "value", "replicate", "batch", "arm", "control"]
MAX_PAGE_SIZE = 500


class ApiError(Exception):
    """Kullanıcıya JSON hata olarak dönecek hata (durum kodu + Türkçe mesaj)."""

    def __init__(self, status, message, code="HATA"):
        super().__init__(message)
        self.status = status
        self.message = message
        self.code = code


# ---------------------------------------------------------------- küçük dosya yardımcıları
def read_json(path, default=None):
    """JSON dosyasını okur; yoksa/bozuksa default. Yazan taraf aynı anda değiştiriyorsa bir kez yeniden dener."""
    for attempt in range(2):
        try:
            with open(path, encoding="utf-8") as f:
                return json.load(f)
        except FileNotFoundError:
            return default
        except (json.JSONDecodeError, PermissionError):
            time.sleep(0.05)
    return default


def write_json_atomic(path, data):
    """Önce geçici dosyaya yazar, sonra yerine koyar."""
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
    for _ in range(10):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:  # Windows: okuyucu dosyayı tutuyor olabilir
            time.sleep(0.02)
    os.replace(tmp, path)


def to_number(text):
    """Metni tamsayıya, olmazsa ondalığa çevirir; olmazsa metin olarak bırakır. Sonsuz/NaN -> None."""
    try:
        return int(text)
    except ValueError:
        pass
    try:
        value = float(text)
    except ValueError:
        return text
    return value if math.isfinite(value) else None


def convert_cell(column, text):
    """CSV hücresini JSON değerine çevirir (boş hücre -> None)."""
    if text is None or text == "":
        return None
    if column in TEXT_COLUMNS:
        return text
    return to_number(text)


def read_csv_rows(path):
    """CSV'yi (sütun listesi, satır sözlükleri listesi) olarak okur; hücreler çevrilmiştir."""
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        columns = list(reader.fieldnames or [])
        rows = [{c: convert_cell(c, row.get(c)) for c in columns} for row in reader]
    return columns, rows


def clean_for_json(value):
    """numpy/pandas değerlerini ve NaN/inf'i JSON'a uygun hale getirir (NaN -> None)."""
    if isinstance(value, dict):
        return {str(k): clean_for_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [clean_for_json(v) for v in value]
    if hasattr(value, "to_dict") and hasattr(value, "columns"):  # pandas DataFrame
        return clean_for_json(value.to_dict(orient="records"))
    if hasattr(value, "tolist"):  # numpy dizisi veya sayısı
        return clean_for_json(value.tolist())
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if value is None or isinstance(value, (str, int, bool)):
        return value
    return str(value)


def int_arg(args, name, default, minimum, maximum=None):
    """Sorgu/form parametresini (metin) tamsayı olarak okur; hatalıysa 400 (ortak doğrulayıcı; yuvarlama yok)."""
    text = args.get(name)
    if text in (None, ""):
        return default
    return validate.as_int(text, name, minimum, maximum, text=True)


def float_arg(source, name, default, minimum, maximum, text=True):
    """Alanı sonlu ondalık sayı olarak okur; hatalıysa 400. text=True: form/sorgu (metin ayrıştırılır); text=False: JSON gövdesi
    (metin, bool ve null sayı sayılmaz; NaN/sonsuz reddedilir)."""
    value = source.get(name)
    if value is None or (text and value == ""):
        return default
    return validate.as_float(value, name, minimum, maximum, text=text)


def read_request_json():
    """İstek gövdesi JSON ise ayrıştırır (NaN/Infinity/1e999 -> 400 GECERSIZ_JSON); gövde yok ya da JSON içerik türünde değilse None."""
    raw = request.get_data()
    if not raw or not request.is_json:
        return None
    return validate.loads_strict(raw)


# ---------------------------------------------------------------- uygulama bağlamı
class AppContext:
    """İş dizini, çekirdek ve çalışan işlerin kaydı."""

    def __init__(self, jobs_dir, core):
        self.jobs_dir = os.path.abspath(jobs_dir)
        self._core = core
        self._active = set()           # bu süreçte çalışan iş kimlikleri
        self._lock = threading.Lock()
        self.seal_lock = threading.Lock()

    # -- çekirdek ---------------------------------------------------------
    def core(self):
        """Çekirdek nesnesi; verilmediyse mcrc_tool.core'u ilk kullanımda içe aktarır."""
        if self._core is None:
            try:
                self._core = importlib.import_module("mcrc_tool.core")
            except ImportError as err:
                raise ApiError(503, f"Çekirdek modülü (mcrc_tool.core) yüklenemedi: {err}", "CEKIRDEK_YOK")
        return self._core

    # -- yollar -----------------------------------------------------------
    def check_job_id(self, job_id):
        """Kimlik biçimini doğrular (hex/UUID); aksi halde 400."""
        if not (isinstance(job_id, str) and (HEX_ID.match(job_id) or UUID_ID.match(job_id))):
            raise ApiError(400, "Geçersiz iş kimliği.", "GECERSIZ_ID")
        return job_id

    def job_dir(self, job_id):
        """İş dizininin yolu; kimlik geçersizse 400, dizin yoksa 404."""
        self.check_job_id(job_id)
        path = os.path.join(self.jobs_dir, job_id)
        if os.path.dirname(os.path.realpath(path)) != os.path.realpath(self.jobs_dir) or not os.path.isdir(path):
            raise ApiError(404, "İş bulunamadı.", "IS_YOK")
        return path

    # -- arka plan çalıştırma --------------------------------------------
    def is_active(self, job_id):
        with self._lock:
            return job_id in self._active

    def start_background(self, job_id):
        """run_job'u ayrı bir iş parçacığında başlatır."""
        with self._lock:
            self._active.add(job_id)
        thread = threading.Thread(target=self._run, args=(job_id,), daemon=True, name=f"job-{job_id[:8]}")
        thread.start()

    def _run(self, job_id):
        """İş parçacığı gövdesi: hata olursa status.json'a 'error' yazar."""
        try:
            self.core().run_job(job_id, self.jobs_dir)
            status = read_json(os.path.join(self.jobs_dir, job_id, "status.json"), {})
            if status.get("state") not in ("done", "error"):
                self._write_error(job_id, "Çalıştırma, iş tamamlanmadan sona erdi.")
        except Exception as err:  # noqa: BLE001 - her hata kullanıcıya durum olarak gösterilir
            self._write_error(job_id, f"Çalıştırma hatası: {err}")
        finally:
            with self._lock:
                self._active.discard(job_id)

    def _write_error(self, job_id, message):
        path = os.path.join(self.jobs_dir, job_id, "status.json")
        write_json_atomic(path, {"state": "error", "progress": 0, "message": message})

    # -- okuma ------------------------------------------------------------
    def read_status(self, job_id):
        """status.json içeriği. 'running/queued' ama bu süreçte çalışan yoksa (uygulama yeniden
        başlatılmış) iş yarım kalmıştır: 'error' olarak bildirilir (dosya değiştirilmez)."""
        status = read_json(os.path.join(self.jobs_dir, job_id, "status.json"))
        if not isinstance(status, dict):
            status = {"state": "queued", "progress": 0, "message": "Durum dosyası henüz yok."}
        if status.get("state") in ("queued", "running") and not self.is_active(job_id):
            return {"state": "error", "progress": status.get("progress", 0),
                    "message": "İş yarım kaldı (uygulama yeniden başlatılmış olabilir). Yeni bir iş oluşturun."}
        return status

    def analysis_modules(self):
        """(measurements, compare) modüllerini ihtiyaç anında içe aktarır; yoksa 501."""
        return self.import_optional("mcrc_tool.measurements"), self.import_optional("mcrc_tool.compare")

    def import_optional(self, name):
        """Başka kişi tarafından yazılan modülü içe aktarır; henüz yoksa 501 verir."""
        try:
            return importlib.import_module(name)
        except ImportError as err:
            raise ApiError(501, f"Gerekli modül ({name}) henüz kurulu değil: {err}", "MODUL_YOK")


# ---------------------------------------------------------------- iş listesi/özet
def job_created_at(job_dir, job):
    """job.json'daki oluşturulma zamanı; yoksa dosyanın değişme zamanı."""
    for key in ("created_at", "created"):   # mock "created_at", gerçek çekirdek "created" yazar
        if job and job.get(key):
            return job[key]
    try:
        stamp = os.path.getmtime(os.path.join(job_dir, "job.json"))
        return datetime.fromtimestamp(stamp).isoformat(timespec="seconds")
    except OSError:
        return None


def count_csv_rows(path):
    """CSV'deki veri satırı sayısı (dosya yoksa None)."""
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8", newline="") as f:
        return max(sum(1 for _ in csv.reader(f)) - 1, 0)


def build_summary(job_dir):
    """Kısa özet: varyant sayısı, seçilen sayısı, kol bazında sayılar, mevcut dosyalar."""
    arms = {}
    selection_path = os.path.join(job_dir, "selection.csv")
    if os.path.isfile(selection_path):
        for row in read_csv_rows(selection_path)[1]:
            arms[row.get("arm")] = arms.get(row.get("arm"), 0) + 1
    return {
        "n_variants": count_csv_rows(os.path.join(job_dir, "variants.csv")),
        "n_selected": count_csv_rows(selection_path),
        "arms": arms,
        "files": [name for name in ALLOWED_DOWNLOADS if os.path.isfile(os.path.join(job_dir, name))],
    }


def is_mock(job):
    """job.json notlarında 'SAHTE VERİ' geçiyorsa True (arayüz uyarı göstersin)."""
    return bool(job and "SAHTE VERİ" in str(job.get("notes") or ""))


# ---------------------------------------------------------------- varyant sorgusu
def selected_arm_map(job_dir):
    """variant -> seçildiği kolların listesi (selection.csv yoksa boş)."""
    path = os.path.join(job_dir, "selection.csv")
    mapping = {}
    if os.path.isfile(path):
        for row in read_csv_rows(path)[1]:
            mapping.setdefault(row.get("variant"), []).append(row.get("arm"))
    return mapping


def matches_query(row, text):
    """Arama: varyant adında alt metin (büyük/küçük harf duyarsız) veya konum eşitliği."""
    text = text.strip().lower()
    if not text:
        return True
    if text in str(row.get("variant") or "").lower():
        return True
    return text.isdigit() and row.get("position") == int(text)


def passes_max_rank(row, columns, max_rank, rank_col):
    """Seçilen sıra sütununda (verilmediyse herhangi birinde) sıra <= max_rank mı?"""
    rank_columns = [rank_col] if rank_col else [c for c in columns if c.startswith("rank_")]
    values = [row.get(c) for c in rank_columns if isinstance(row.get(c), (int, float))]
    return any(v <= max_rank for v in values)


def sort_rows(rows, column, descending):
    """Sütuna göre kararlı sıralama; boş değerler her zaman sonda."""
    present = [r for r in rows if r.get(column) is not None]
    missing = [r for r in rows if r.get(column) is None]
    present.sort(key=lambda r: r[column], reverse=descending)
    return present + missing


def query_variants(job_dir, args):
    """GET /variants mantığı: filtre, sıralama, sayfalama. Sözlük döndürür."""
    path = os.path.join(job_dir, "variants.csv")
    if not os.path.isfile(path):
        raise ApiError(409, "Varyant tablosu henüz hazır değil.", "SONUC_YOK")
    columns, rows = read_csv_rows(path)
    arm_map = selected_arm_map(job_dir)
    for row in rows:
        row["selected_arms"] = arm_map.get(row.get("variant"), [])
    total_all = len(rows)

    rank_col = args.get("rank_col") or None
    if rank_col and rank_col not in columns:
        raise ApiError(400, f"Bilinmeyen sıra sütunu: {rank_col}", "GECERSIZ_PARAMETRE")
    if args.get("q"):
        rows = [r for r in rows if matches_query(r, args["q"])]
    if args.get("max_rank"):
        max_rank = int_arg(args, "max_rank", None, 1)
        rows = [r for r in rows if passes_max_rank(r, columns, max_rank, rank_col)]
    if args.get("only_selected", "").lower() in ("1", "true", "yes", "evet"):
        rows = [r for r in rows if r["selected_arms"]]

    sort = args.get("sort") or None
    descending = args.get("desc", "").lower() in ("1", "true", "yes", "evet")
    if sort:
        if sort not in columns:
            raise ApiError(400, f"Bilinmeyen sıralama sütunu: {sort}", "GECERSIZ_PARAMETRE")
        rows = sort_rows(rows, sort, descending)

    limit = int_arg(args, "limit", 50, 1, MAX_PAGE_SIZE)
    offset = int_arg(args, "offset", 0, 0)
    return {"total": len(rows), "total_all": total_all, "limit": limit, "offset": offset,
            "sort": sort, "desc": descending, "columns": columns,
            "rows": rows[offset:offset + limit]}


# ---------------------------------------------------------------- ölçüm içe alma
def check_measurement_row(row):
    """JSON ölçüm satırı: variant metin; value sonlu sayı (metin/bool/NaN/sonsuz değil); replicate boş veya tamsayı; batch/arm/control boş veya metin."""
    try:
        validate.as_str(row["variant"], "variant", 200, allow_empty=False)
        validate.as_float(row["value"], "value")
        if row.get("replicate") is not None:
            validate.as_int(row["replicate"], "replicate", 0, 10 ** 6)
        for key in ("batch", "arm", "control"):
            if row.get(key) is not None:
                validate.as_str(row[key], key, 200)
    except InputError as err:
        raise ApiError(400, f"Ölçüm satırı geçersiz: {err}", "OLCUM_GECERSIZ")


def read_measurement_input(job_dir):
    """İstekten ölçümleri alıp job_dir içinde geçici bir CSV'ye yazar; (yol, eşik) döndürür.

    Kaynak: multipart 'file' (.csv) VEYA JSON gövde ({"rows": [...]} ya da doğrudan satır listesi).
    """
    tmp_path = os.path.join(job_dir, "measurements.tmp.csv")
    threshold = DEFAULT_THRESHOLD
    if "file" in request.files:
        upload = request.files["file"]
        if not (upload.filename or "").lower().endswith(".csv"):
            raise ApiError(400, "Ölçüm dosyası .csv olmalı.", "GECERSIZ_DOSYA")
        upload.save(tmp_path)
        threshold = float_arg(request.form, "threshold", DEFAULT_THRESHOLD, 0.0001, 1000)
        return tmp_path, threshold
    body = read_request_json()
    rows = body.get("rows") if isinstance(body, dict) else body
    if isinstance(body, dict):
        threshold = float_arg(body, "threshold", DEFAULT_THRESHOLD, 0.0001, 1000, text=False)
    if not isinstance(rows, list) or not rows:
        raise ApiError(400, "Ölçüm için 'file' (CSV) alanı veya JSON satır listesi gerekli.", "OLCUM_YOK")
    with open(tmp_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=MEASUREMENT_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            if not isinstance(row, dict) or "variant" not in row or "value" not in row:
                raise ApiError(400, "Her ölçüm satırında en az 'variant' ve 'value' olmalı.", "OLCUM_GECERSIZ")
            check_measurement_row(row)
            writer.writerow(row)
    return tmp_path, threshold


def read_pos_control_rule():
    """İstek 'pos_control_rule' (form alanı, sorgu veya JSON) ile pozitif kontrol kuralını seçebilir: "any" (varsayılan, lab paketi) | "all" (v0.2.0 davranışı).
    Verilmemişse None (compare varsayılanı kullanılır); geçersizse 400."""
    value = request.form.get("pos_control_rule")
    if value is None:
        value = request.args.get("pos_control_rule")
    if value is None and not request.files:
        body = read_request_json()
        value = body.get("pos_control_rule") if isinstance(body, dict) else None
    if value is None or value == "":
        return None
    if value not in definitions.POS_CONTROL_RULES:
        raise ApiError(400, f"'pos_control_rule' {definitions.POS_CONTROL_RULES} değerlerinden biri olmalı (verilen: {value!r}).", "GECERSIZ_PARAMETRE")
    return value


def wants_evidence():
    """İstek 'include_evidence' (form alanı, sorgu veya JSON) ile ek kanıt sütunlarının (zs4) karşılaştırmaya girmesini istiyor mu?"""
    value = request.form.get("include_evidence")
    if value is None:
        value = request.args.get("include_evidence")
    if value is None and not request.files:
        body = read_request_json()
        value = body.get("include_evidence") if isinstance(body, dict) else None
        if value is not None:
            return validate.as_bool(value, "include_evidence")
    return str(value).lower() in ("1", "true", "yes", "evet")


def run_comparison(ctx, job_id, job_dir):
    """POST /measurements gövdesi: içe al, WT'ye oranla, karşılaştır, dosyalara yaz."""
    variants_path = os.path.join(job_dir, "variants.csv")
    if not os.path.isfile(variants_path):
        raise ApiError(409, "Önce iş tamamlanmalı: variants.csv yok.", "SONUC_YOK")
    measurements, compare = ctx.analysis_modules()
    import pandas as pd
    tmp_path, threshold = read_measurement_input(job_dir)
    try:
        try:
            frame = measurements.load_measurements(tmp_path)
            ratio = measurements.to_ratio(frame)
            scores = pd.read_csv(variants_path)
            if wants_evidence() and "zs4_score" in scores.columns:   # ek kanıt: ZS4 sıralaması betimsel karşılaştırmaya 'zs4_ek_kanit' kolu olarak girer
                scores["skor_zs4_ek_kanit"] = scores["zs4_score"]
            rule = read_pos_control_rule()
            extra = {} if rule is None else {"pos_rule": rule}     # verilmezse compare varsayılanı (sahte/eski compare imzaları bozulmaz)
            result = compare.compare(scores, ratio, threshold=threshold, **extra)
        except (ValueError, KeyError) as err:
            raise ApiError(400, f"Ölçümler işlenemedi: {err}", "OLCUM_GECERSIZ")
        os.replace(tmp_path, os.path.join(job_dir, "measurements.csv"))
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
    result = clean_for_json(result)
    write_json_atomic(os.path.join(job_dir, "comparison.json"), result)
    sealed = os.path.isfile(os.path.join(job_dir, "SEAL.json"))
    return {"ok": True, "n_rows": int(len(frame)), "sealed": sealed, "comparison": result}


# ---------------------------------------------------------------- rotalar
def register_job_routes(app, ctx):
    """İş oluşturma/listeleme/durum/varyant/seçim/mühür/rapor/indirme uçları."""

    @app.post("/api/jobs")
    def create_job():
        spec = read_request_json()
        if not isinstance(spec, dict):
            raise ApiError(400, "İş tanımı geçerli bir JSON nesnesi olmalı.", "GECERSIZ_JSON")
        validate.validate_job_spec(spec)
        try:
            job_id = ctx.core().create_job(spec, ctx.jobs_dir)
        except (ValueError, KeyError, TypeError) as err:
            raise ApiError(400, f"İş tanımı geçersiz: {err}", "GECERSIZ_IS_TANIMI")
        ctx.check_job_id(job_id)
        ctx.start_background(job_id)
        return jsonify({"job_id": job_id}), 201

    @app.get("/api/jobs")
    def list_jobs():
        items = []
        for name in os.listdir(ctx.jobs_dir):
            path = os.path.join(ctx.jobs_dir, name)
            if not (HEX_ID.match(name) or UUID_ID.match(name)) or not os.path.isdir(path):
                continue
            job = read_json(os.path.join(path, "job.json"), {})
            items.append({"job_id": name, "name": job.get("name", name),
                          "state": ctx.read_status(name).get("state"),
                          "created_at": job_created_at(path, job),
                          "sealed": os.path.isfile(os.path.join(path, "SEAL.json")),
                          "mock": is_mock(job)})
        items.sort(key=lambda item: item["created_at"] or "", reverse=True)
        return jsonify({"jobs": items})

    @app.get("/api/jobs/<job_id>")
    def get_job(job_id):
        path = ctx.job_dir(job_id)
        job = read_json(os.path.join(path, "job.json"), {})
        seal = read_json(os.path.join(path, "SEAL.json"))
        return jsonify({"job_id": job_id, "status": ctx.read_status(job_id), "job": job,
                        "warnings": read_json(os.path.join(path, "warnings.json"), []),
                        "summary": build_summary(path), "sealed": seal is not None,
                        "seal": seal, "mock": is_mock(job)})

    @app.get("/api/jobs/<job_id>/variants")
    def get_variants(job_id):
        return jsonify(query_variants(ctx.job_dir(job_id), request.args))

    @app.get("/api/jobs/<job_id>/selection")
    def get_selection(job_id):
        path = os.path.join(ctx.job_dir(job_id), "selection.csv")
        if not os.path.isfile(path):
            raise ApiError(409, "Seçilen liste henüz hazır değil.", "SONUC_YOK")
        columns, rows = read_csv_rows(path)
        return jsonify({"columns": columns, "rows": rows, "total": len(rows)})

    @app.post("/api/jobs/<job_id>/seal")
    def seal_job(job_id):
        path = ctx.job_dir(job_id)
        with ctx.seal_lock:  # iki istek aynı anda gelse bile yalnız biri mühürler
            if ctx.read_status(job_id).get("state") != "done":
                raise ApiError(409, "Yalnız tamamlanmış (done) iş mühürlenebilir.", "DURUM_UYGUN_DEGIL")
            if os.path.exists(os.path.join(path, "SEAL.json")):
                raise ApiError(409, "Bu iş zaten mühürlü; ikinci kez mühürlenemez.", "ZATEN_MUHURLU")
            try:
                seal = ctx.core().seal_job(job_id, ctx.jobs_dir)
            except (FileExistsError, ValueError, RuntimeError) as err:
                raise ApiError(409, f"Mühürlenemedi: {err}", "MUHUR_HATASI")
        return jsonify(clean_for_json(seal))

    @app.get("/api/jobs/<job_id>/report.<ext>")
    def get_report(job_id, ext):
        path = ctx.job_dir(job_id)
        if ext not in REPORT_TYPES:
            raise ApiError(404, "Rapor türü yok (md, html veya pdf).", "RAPOR_TURU_YOK")
        if not os.path.isfile(os.path.join(path, f"report.{ext}")):
            raise ApiError(404, f"report.{ext} bu iş için üretilmemiş.", "RAPOR_YOK")
        response = send_from_directory(path, f"report.{ext}", mimetype=REPORT_TYPES[ext],
                                       as_attachment=request.args.get("indir") == "1")
        if ext == "html":  # rapor içinde betik çalışmasın
            response.headers["Content-Security-Policy"] = "script-src 'none'"
        return response

    @app.get("/api/jobs/<job_id>/download/<name>")
    def download(job_id, name):
        path = ctx.job_dir(job_id)
        if name not in ALLOWED_DOWNLOADS:
            raise ApiError(404, "Bu dosya indirilemez.", "DOSYA_IZINLI_DEGIL")
        if not os.path.isfile(os.path.join(path, name)):
            raise ApiError(404, "Dosya bu iş için üretilmemiş.", "DOSYA_YOK")
        return send_from_directory(path, name, as_attachment=True)


def register_lab_routes(app, ctx):
    """Islak lab: ölçüm yükleme, karşılaştırma sonucu, plaka analizi."""

    @app.post("/api/jobs/<job_id>/measurements")
    def post_measurements(job_id):
        return jsonify(run_comparison(ctx, job_id, ctx.job_dir(job_id)))

    @app.get("/api/jobs/<job_id>/comparison")
    def get_comparison(job_id):
        path = os.path.join(ctx.job_dir(job_id), "comparison.json")
        result = read_json(path)
        if result is None:
            raise ApiError(404, "Bu iş için henüz karşılaştırma yapılmadı.", "KARSILASTIRMA_YOK")
        return jsonify(result)

    @app.post("/api/plate/analyze")
    def plate_analyze():
        upload = request.files.get("file")
        if upload is None:
            raise ApiError(400, "Plaka dosyası ('file') gerekli.", "DOSYA_YOK")
        suffix = os.path.splitext(upload.filename or "")[1].lower()
        if suffix not in (".csv", ".xlsx"):
            raise ApiError(400, "Plaka dosyası .csv veya .xlsx olmalı.", "GECERSIZ_DOSYA")
        form = request.form
        options = {
            "wt": form.get("wt") or "WT",
            "empty": (form.get("empty") or None) if "empty" in form else "EV",  # boş bırakılırsa EV çıkarma yok
            "window": (float_arg(form, "window_start", 60, 0, 1e6), float_arg(form, "window_end", 300, 0, 1e6)),
            "path_cm": float_arg(form, "path_cm", 0.55, 0.01, 10),
            "min_r2": float_arg(form, "min_r2", 0.90, 0, 1),
            "n_boot": int_arg(form, "n_boot", 2000, 100, 20000),
            "seed": int_arg(form, "seed", 0, 0),
        }
        if options["window"][0] >= options["window"][1]:
            raise ApiError(400, "Pencere başlangıcı bitişinden küçük olmalı.", "GECERSIZ_PARAMETRE")
        plate = ctx.import_optional("mcrc_tool.plate")
        handle, tmp_path = tempfile.mkstemp(suffix=suffix)  # geçici dizin create_app'te iş dizinine taşınır
        os.close(handle)
        try:
            upload.save(tmp_path)
            try:
                table = plate.read_plate(tmp_path)
                result = plate.analyze_plate(table, **options)
            except (ValueError, KeyError, AssertionError) as err:
                raise ApiError(400, f"Plaka dosyası işlenemedi: {err}", "PLAKA_GECERSIZ")
        finally:
            os.remove(tmp_path)
        rows = clean_for_json(result)
        return jsonify({"rows": rows, "n": len(rows), "empty_vector": clean_for_json(result.attrs.get("empty_vector")),
                        "wt_net": clean_for_json(result.attrs.get("wt_net"))})


def json_body():
    """İstek gövdesini JSON nesnesi olarak okur (boşsa {}); nesne değilse 400."""
    if not request.get_data():
        return {}
    body = read_request_json()
    if not isinstance(body, dict):
        raise ApiError(400, "İstek gövdesi geçerli bir JSON nesnesi olmalı.", "GECERSIZ_JSON")
    return body


def register_extra_routes(app, ctx):
    """Yetenekler, tasarım hesaplayıcısı, ikinci tur ve şema uçları."""

    @app.get("/api/capabilities")
    def capabilities():
        from . import __version__, structmodel, gpucb
        emb_ok, emb_reason = gpucb.embedding_status()
        mock = getattr(ctx._core, "MOCK_NOTE", None) is not None
        if mock:
            mpnn = {"available": True, "reason": "SAHTE VERİ (mock): ek kanıt sütunları sahte değerlerle üretilir."}
        else:
            ok, reason = structmodel.availability()
            mpnn = {"available": bool(ok), "reason": reason}
        mpnn["label"] = structmodel.LABEL
        return jsonify({"version": __version__, "mock": mock, "evidence": {"mpnn": mpnn},
                        "round2": {"strategies": ["static", "hot", "gpucb"], "default": "static", "hot_requires_experimental": True,
                                   "hot_warning": "Bu strateji DENEYSELDİR ve benchmark'ta kanıtlanmadı.",
                                   "experimental_strategies": ["hot", "gpucb"],
                                   "gpucb": {"requires_experimental": True, "min_measurements": gpucb.MIN_LABELS, "evidence": gpucb.EVIDENCE_TEXT,
                                             "warning": gpucb.WARNING_TEXT, "embedding_available": emb_ok, "embedding_reason": emb_reason}},
                        "design": {"not_comparable_text": "!!!!!!!! kollar kıyaslanamaz"}})

    @app.get("/api/design/defaults")
    def design_defaults():
        design = ctx.import_optional("mcrc_tool.design")
        d = {k: (list(v) if isinstance(v, tuple) else v) for k, v in design.DEFAULTS.items()}
        return jsonify({"defaults": d, "warning_text": design.NOT_COMPARABLE,
                        "limits": {"max_arm_n": design.MAX_ARM_N, "max_n_max": design.MAX_N_MAX, "max_n_max_two_sided": design.MAX_N_MAX_TWO_SIDED},
                        "note": "Varsayılanlar Plan/MCR-C_Ogrenen_Katman_Analizi güç tablosundan alınmıştır; veriden öğrenilmiş değil, kullanıcı varsayımı olarak değiştirilmelidir."})

    @app.post("/api/design/calc")
    def design_calc():
        design = ctx.import_optional("mcrc_tool.design")
        body = json_body()
        try:
            return jsonify(clean_for_json(design.calculate(body)))
        except design.DesignError as err:
            raise ApiError(400, str(err), "GECERSIZ_PARAMETRE")

    def round2_args(body):
        allowed = {"strategy", "n", "max_per_position", "experimental", "exclude_positions", "exclude_variants", "exclude_low_plddt", "seed"}
        unknown = sorted(set(body) - allowed)
        if unknown:
            raise ApiError(400, f"Bilinmeyen alan(lar): {', '.join(unknown)}. Geçerli: {', '.join(sorted(allowed))}.", "GECERSIZ_PARAMETRE")
        for k in ("experimental", "exclude_low_plddt"):
            if k in body:
                validate.as_bool(body[k], k)
        for k in ("exclude_positions", "exclude_variants"):
            if k in body and not isinstance(body[k], list):
                raise ApiError(400, f"'{k}' bir liste olmalı.", "GECERSIZ_PARAMETRE")
        ex_pos = validate.as_int_list(body.get("exclude_positions", []), "exclude_positions", 1, 10 ** 7, 100000)
        ex_var = validate.as_str_list(body.get("exclude_variants", []), "exclude_variants", 100000)
        if body.get("strategy") is not None:
            validate.as_str(body["strategy"], "strategy", 32)
        n = validate.as_int(body["n"], "n", 1, 500) if "n" in body else 8
        mpp = body.get("max_per_position")
        if mpp is not None:
            mpp = validate.as_int(mpp, "max_per_position", 1, 100000)
        seed = validate.as_int(body["seed"], "seed", 0, 2 ** 31 - 1) if "seed" in body else 0
        return dict(strategy=body.get("strategy", "static"), n=n, max_per_position=mpp,
                    experimental=body.get("experimental", False), exclude_positions=ex_pos,
                    exclude_variants=ex_var, exclude_low_plddt=body.get("exclude_low_plddt", False), seed=seed)

    @app.post("/api/jobs/<job_id>/round2")
    def post_round2(job_id):
        path = ctx.job_dir(job_id)
        r2 = ctx.import_optional("mcrc_tool.round2")
        args = round2_args(json_body())
        if not isinstance(args["strategy"], str) or args["strategy"] not in r2.STRATEGIES:
            raise ApiError(400, f"Bilinmeyen strateji {args['strategy']!r}. Geçerli: {', '.join(r2.STRATEGIES)}.", "GECERSIZ_PARAMETRE")
        try:
            result = r2.run_for_job(path, **args)
        except r2.Round2Error as err:
            raise ApiError(err.status, str(err), err.code)
        return jsonify(clean_for_json(result))

    @app.get("/api/jobs/<job_id>/round2")
    def get_round2(job_id):
        result = read_json(os.path.join(ctx.job_dir(job_id), "round2.json"))
        if result is None:
            raise ApiError(404, "Bu iş için henüz ikinci tur listesi üretilmedi.", "IKINCI_TUR_YOK")
        return jsonify(result)

    @app.get("/api/schema")
    def schema():
        from . import schemas
        return jsonify({"endpoints": schemas.ENDPOINTS, "error": schemas.ERROR})


def register_static_routes(app):
    """Arayüz: / ve /static/... (yalnız static/ klasörü)."""

    @app.get("/")
    def index():
        return send_from_directory(STATIC_DIR, "index.html")


def register_hooks(app):
    """Güvenlik başlıkları, Origin denetimi ve JSON hata yanıtları."""

    @app.before_request
    def check_origin():
        """Tarayıcıdan başka bir siteden gelen yazma isteklerini reddeder (Origin ana makineyle uyuşmalı)."""
        origin = request.headers.get("Origin")
        if request.method in ("POST", "PUT", "DELETE") and origin and urlparse(origin).netloc != request.host:
            raise ApiError(403, "İsteğin kaynağı (Origin) geçersiz.", "KAYNAK_GECERSIZ")

    @app.after_request
    def add_headers(response):
        response.headers.setdefault("X-Content-Type-Options", "nosniff")
        if request.path.startswith("/api/"):
            response.headers["Cache-Control"] = "no-store"
        elif request.path == "/" or request.path.startswith("/static/"):
            response.headers.setdefault(
                "Content-Security-Policy",
                "default-src 'self'; img-src 'self' data:; object-src 'none'; frame-ancestors 'self'")
        return response

    @app.errorhandler(ApiError)
    def handle_api_error(err):
        return jsonify({"error": err.message, "code": err.code}), err.status

    @app.errorhandler(InputError)
    def handle_input_error(err):
        """Ortak doğrulayıcı hataları (NaN, Infinity, 1e999, bool, metin-sayı, tamsayı olmayan değer ...): 400 + {error, code}."""
        return jsonify({"error": str(err), "code": err.code}), 400

    @app.errorhandler(400)
    def handle_400(_err):
        return jsonify({"error": "Geçersiz istek.", "code": "GECERSIZ_ISTEK"}), 400

    @app.errorhandler(404)
    def handle_404(_err):
        return jsonify({"error": "Bulunamadı.", "code": "BULUNAMADI"}), 404

    @app.errorhandler(405)
    def handle_405(_err):
        return jsonify({"error": "Bu uçta bu yöntem desteklenmiyor.", "code": "YONTEM_YOK"}), 405

    @app.errorhandler(413)
    def handle_413(_err):
        mb = MAX_UPLOAD_BYTES // (1024 * 1024)
        return jsonify({"error": f"Yüklenen veri çok büyük (üst sınır {mb} MB).", "code": "COK_BUYUK"}), 413

    @app.errorhandler(500)
    def handle_500(_err):
        return jsonify({"error": "Sunucuda beklenmeyen bir hata oluştu.", "code": "SUNUCU_HATASI"}), 500

    @app.errorhandler(HTTPException)
    def handle_http(err):
        """Diğer HTTP hataları (415, 408, ...) da JSON ve Türkçe olsun."""
        known = {401: "Yetkisiz istek.", 403: "Bu işlem için izin yok.", 408: "İstek zaman aşımına uğradı.",
                 415: "Desteklenmeyen içerik türü (JSON veya form verisi gönderin).", 422: "İstek işlenemedi.", 429: "Çok fazla istek."}
        return jsonify({"error": known.get(err.code, "İstek başarısız."), "code": "HTTP_" + str(err.code)}), err.code

    @app.errorhandler(Exception)
    def handle_unexpected(err):
        """Beklenmeyen her hata: kullanıcıya anlaşılır JSON, ayrıntı sunucu günlüğüne (yığın izi arayüze sızmaz)."""
        app.logger.exception("Beklenmeyen hata: %s %s", request.method, request.path)
        return jsonify({"error": "Sunucuda beklenmeyen bir hata oluştu; ayrıntı sunucu günlüğündedir.", "code": "SUNUCU_HATASI"}), 500


def create_app(jobs_dir, core=None):
    """Flask uygulamasını kurar. core: create_job/run_job/seal_job/load_results sunan nesne (yoksa mcrc_tool.core)."""
    ctx = AppContext(jobs_dir, core)
    os.makedirs(ctx.jobs_dir, exist_ok=True)
    # Yükleme geçici dosyaları sistem diskine değil iş dizinine yazılsın (proje yalnız D: kullanır).
    temp_dir = os.path.join(ctx.jobs_dir, "_tmp")
    os.makedirs(temp_dir, exist_ok=True)
    tempfile.tempdir = temp_dir

    app = Flask(__name__, static_folder=STATIC_DIR, static_url_path="/static")
    app.config["MAX_CONTENT_LENGTH"] = MAX_UPLOAD_BYTES
    app.config["SEND_FILE_MAX_AGE_DEFAULT"] = 0  # tasarımcı değişikliği hemen görsün
    app.json.ensure_ascii = False
    app.extensions["mcrc_ctx"] = ctx
    register_hooks(app)
    register_job_routes(app, ctx)
    register_lab_routes(app, ctx)
    register_extra_routes(app, ctx)
    register_static_routes(app)
    return app
