"""REST API ve arayüz testleri (Flask test istemcisi + core_mock).

Çalıştırma:  D:\\ISEF2\\_scratch\\feas_esm\\venv\\Scripts\\python.exe -m pytest tests\\test_api.py -q
Geçici iş dizinleri D: diskinde tests\\_work\\ altında açılır ve test sonunda silinir.
Ölçüm/karşılaştırma/plaka modülleri başka kişi tarafından yazıldığı için çoğu testte sahte (fake)
modüllerle sınanır; gerçek modüller içe aktarılabiliyorsa ayrıca gerçekleriyle de sınanır.
"""
import hashlib
import io
import json
import os
import re
import shutil
import sys
import tempfile
import threading
import time
import uuid
from collections import Counter
from types import SimpleNamespace

import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from mcrc_tool import api, core_mock  # noqa: E402

WORK_ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_work")
STATIC_DIR = os.path.join(ROOT, "static")
BANNER = "Bu skor aktivite artışını garanti etmez; ilk tur ölçümüyle sınanmalıdır."

SPEC = {
    "name": "Test işi",
    "sequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV",
    "target": "activity",
    "k": 20,
    "arms": {"zs_rank": 3, "activity": 2, "stab": 2, "random": 1},
    "site": {"active": [30], "binding": [28]},
    "seed": 7,
}


# ---------------------------------------------------------------- yardımcılar ve fixture'lar
@pytest.fixture
def jobs_dir(monkeypatch):
    """D: diskinde geçici iş dizini; bitince silinir, tempfile ayarı geri alınır."""
    path = os.path.join(WORK_ROOT, uuid.uuid4().hex[:12])
    os.makedirs(path)
    old_tempdir = tempfile.tempdir
    monkeypatch.setattr(core_mock, "STEP_DELAY", 0.01)
    yield path
    tempfile.tempdir = old_tempdir
    shutil.rmtree(path, ignore_errors=True)


@pytest.fixture
def client(jobs_dir):
    return api.create_app(jobs_dir, core=core_mock).test_client()


def create_job(client, **changes):
    """İş oluşturur (POST /api/jobs), job_id döndürür."""
    spec = {**SPEC, **changes}
    response = client.post("/api/jobs", json=spec)
    assert response.status_code == 201, response.get_data(as_text=True)
    return response.get_json()["job_id"]


def wait_for_state(client, job_id, wanted=("done", "error"), timeout=15):
    """Durum yoklaması (arayüzün yaptığı gibi) istenen duruma gelene kadar."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        data = client.get(f"/api/jobs/{job_id}").get_json()
        if data["status"]["state"] in wanted:
            return data
        time.sleep(0.02)
    raise AssertionError("İş zaman aşımına uğradı: " + json.dumps(data["status"]))


@pytest.fixture
def done_job(client):
    job_id = create_job(client)
    wait_for_state(client, job_id)
    return job_id


class BlockingCore:
    """run_job'u bir olay (event) gelene kadar bekleten çekirdek: 'çalışıyor' durumunu sınamak için."""

    def __init__(self):
        self.release = threading.Event()

    def create_job(self, spec, jobs_dir):
        return core_mock.create_job(spec, jobs_dir)

    def run_job(self, job_id, jobs_dir):
        self.release.wait(10)
        core_mock.run_job(job_id, jobs_dir)

    def seal_job(self, job_id, jobs_dir):
        return core_mock.seal_job(job_id, jobs_dir)

    def load_results(self, job_id, jobs_dir):
        return core_mock.load_results(job_id, jobs_dir)


class FailingCore(BlockingCore):
    """run_job hata fırlatan çekirdek."""

    def run_job(self, job_id, jobs_dir):
        raise RuntimeError("deneme hatası")


@pytest.fixture
def fake_modules(monkeypatch):
    """measurements/compare/plate yerine basit sahteler; çağrıları kaydeder."""
    calls = {}

    def load_measurements(path):
        frame = pd.read_csv(path)
        if "value" not in frame.columns:
            raise ValueError("'value' sütunu yok")
        return frame

    def to_ratio(frame):
        out = frame.copy()
        out["ratio"] = out["value"]
        return out

    def compare(scores, meas, threshold=1.5, **kwargs):
        calls["score_columns"] = [c for c in scores.columns if c.startswith("skor_")]
        calls["n_meas"] = len(meas)
        calls["threshold"] = threshold
        return {"threshold": threshold, "n_measured": len(meas), "interpret_blocked": False,
                "block_reasons": [], "warnings": [],
                "arms": {"zs_rank": {"n": len(meas), "spearman": {"rho": float("nan"), "ci_variant": [None, None]},
                                     "auc": 0.5, "top_k": []}}}

    def read_plate(path):
        return pd.read_csv(path)

    def analyze_plate(frame, **options):
        calls["plate_options"] = options
        return pd.DataFrame({"construct": ["V1"], "ratio": [0.5], "lo": [float("nan")], "hi": [0.7], "n": [3]})

    modules = {
        "mcrc_tool.measurements": SimpleNamespace(load_measurements=load_measurements, to_ratio=to_ratio),
        "mcrc_tool.compare": SimpleNamespace(compare=compare),
        "mcrc_tool.plate": SimpleNamespace(read_plate=read_plate, analyze_plate=analyze_plate),
    }
    monkeypatch.setattr(api.AppContext, "import_optional", lambda self, name: modules[name])
    return calls


def upload(client, url, text, filename="olcum.csv", **fields):
    """multipart dosya yükler."""
    data = {"file": (io.BytesIO(text.encode("utf-8") if isinstance(text, str) else text), filename), **fields}
    return client.post(url, data=data, content_type="multipart/form-data")


CSV_OK = ("variant,value,replicate,batch,arm,control\n"
          "WT,1.0,1,1,,wt\nPOS1,2.0,1,1,,pos\nNEG1,0.05,1,1,,neg\nA2C,1.7,1,1,zs_rank,\nG5D,0.8,1,1,zs_rank,\n")


# ---------------------------------------------------------------- arayüz dosyaları
def test_index_served_with_exact_banner(client):
    response = client.get("/")
    assert response.status_code == 200
    html = response.get_data(as_text=True)
    assert BANNER in html
    assert "Content-Security-Policy" in response.headers


def test_banner_matches_spec_file():
    """index.html'deki bant metni SPEC.md'dekiyle aynı olmalı."""
    spec_text = open(os.path.join(ROOT, "SPEC.md"), encoding="utf-8").read()
    assert BANNER in spec_text
    assert BANNER in open(os.path.join(STATIC_DIR, "index.html"), encoding="utf-8").read()


def test_static_files_served(client):
    for name, kind in (("app.js", "javascript"), ("style.css", "css")):
        response = client.get("/static/" + name)
        assert response.status_code == 200
        assert kind in response.content_type


def test_no_external_resources_in_static_files():
    """Çevrimdışı çalışma: static dosyalarında dış adres (CDN, web yazı tipi) olmamalı."""
    for name in os.listdir(STATIC_DIR):
        path = os.path.join(STATIC_DIR, name)
        if os.path.isfile(path) and name.rsplit(".", 1)[-1] in ("html", "js", "css"):
            assert not re.search(r"https?://|//cdn|@import", open(path, encoding="utf-8").read()), name


def test_js_element_ids_exist_in_html():
    """app.js'in kullandığı her $("id") index.html'de bulunmalı (tasarımcı bir id'yi silerse test uyarır)."""
    js = open(os.path.join(STATIC_DIR, "app.js"), encoding="utf-8").read()
    html = open(os.path.join(STATIC_DIR, "index.html"), encoding="utf-8").read()
    used = set(re.findall(r'\$\("([A-Za-z0-9_-]+)"\)', js))
    used |= {f"sekme-{t}" for t in ("girdi", "durum", "sonuc", "muhur", "lab", "tasarim", "tur2")}
    used |= {f"panel-{t}" for t in ("girdi", "durum", "sonuc", "muhur", "lab", "tasarim", "tur2")}
    present = set(re.findall(r'\bid="([^"]+)"', html))
    assert not (used - present), f"index.html'de eksik id: {sorted(used - present)}"


def test_run_ui_mock_serves_root_and_jobs(jobs_dir):
    """run_ui.build_app(use_mock=True): / ve /api/jobs yanıt verir."""
    import run_ui
    client = run_ui.build_app(use_mock=True, jobs_dir=jobs_dir).test_client()
    assert client.get("/").status_code == 200
    response = client.get("/api/jobs")
    assert response.status_code == 200 and response.get_json() == {"jobs": []}


# ---------------------------------------------------------------- iş oluşturma ve durum
def test_create_job_and_poll_to_done(client):
    job_id = create_job(client)
    assert re.fullmatch(r"[0-9a-f]{32}", job_id)
    data = wait_for_state(client, job_id)
    assert data["status"]["state"] == "done"
    assert data["status"]["progress"] == 100
    assert data["job"]["name"] == "Test işi"
    assert data["summary"]["n_variants"] == core_mock.FAKE_VARIANT_COUNT
    assert "variants.csv" in data["summary"]["files"]
    assert data["sealed"] is False and data["seal"] is None
    assert len(data["warnings"]) >= 2
    assert {w["level"] for w in data["warnings"]} <= {"info", "warn", "critical"}


def test_progress_is_observable_while_running(jobs_dir):
    core = BlockingCore()
    client = api.create_app(jobs_dir, core=core).test_client()
    try:
        job_id = create_job(client)
        data = client.get(f"/api/jobs/{job_id}").get_json()
        assert data["status"]["state"] in ("queued", "running")
        assert client.get(f"/api/jobs/{job_id}/variants").status_code == 409  # sonuç henüz yok
    finally:
        core.release.set()
    assert wait_for_state(client, job_id)["status"]["state"] == "done"


def test_mock_output_is_labelled_as_fake(client, done_job, jobs_dir):
    job = json.load(open(os.path.join(jobs_dir, done_job, "job.json"), encoding="utf-8"))
    assert "SAHTE VERİ (mock)" in job["notes"]
    assert "SAHTE VERİ (mock)" in client.get(f"/api/jobs/{done_job}/report.md").get_data(as_text=True)
    assert "SAHTE VERİ (mock)" in client.get(f"/api/jobs/{done_job}/report.html").get_data(as_text=True)
    assert client.get(f"/api/jobs/{done_job}").get_json()["mock"] is True


def test_job_list(client, done_job):
    jobs = client.get("/api/jobs").get_json()["jobs"]
    assert [j["job_id"] for j in jobs] == [done_job]
    entry = jobs[0]
    assert entry["name"] == "Test işi" and entry["state"] == "done" and entry["sealed"] is False
    assert entry["created_at"]


def test_several_jobs_run_concurrently(client):
    ids = [create_job(client, name=f"iş {i}", seed=i) for i in range(4)]
    for job_id in ids:
        assert wait_for_state(client, job_id)["status"]["state"] == "done"
    assert len(client.get("/api/jobs").get_json()["jobs"]) == 4


@pytest.mark.parametrize("body", [None, [1, 2], "metin"])
def test_create_job_rejects_non_object_json(client, body):
    response = client.post("/api/jobs", json=body)
    assert response.status_code == 400
    assert "JSON" in response.get_json()["error"]


def test_create_job_rejects_text_body(client):
    response = client.post("/api/jobs", data="bu json değil", content_type="text/plain")
    assert response.status_code == 400


def test_create_job_validation_error_is_turkish_400(client):
    response = client.post("/api/jobs", json={"name": "x"})  # dizi ve uniprot yok
    assert response.status_code == 400
    assert "gerekli" in response.get_json()["error"]
    response = client.post("/api/jobs", json={**SPEC, "target": "baska"})
    assert response.status_code == 400


def test_core_error_becomes_error_state(jobs_dir):
    client = api.create_app(jobs_dir, core=FailingCore()).test_client()
    job_id = create_job(client)
    data = wait_for_state(client, job_id)
    assert data["status"]["state"] == "error"
    assert "deneme hatası" in data["status"]["message"]
    assert client.post(f"/api/jobs/{job_id}/seal").status_code == 409


def test_orphaned_running_job_is_reported_as_error(client, jobs_dir):
    """Uygulama yeniden başlatılmış gibi: durum 'queued' ama çalışan iş parçacığı yok."""
    job_id = core_mock.create_job(dict(SPEC), jobs_dir)
    data = client.get(f"/api/jobs/{job_id}").get_json()
    assert data["status"]["state"] == "error"
    assert "yarım" in data["status"]["message"]


def test_default_core_is_imported_lazily(jobs_dir, monkeypatch):
    """core=None iken mcrc_tool.core ilk kullanımda içe aktarılır; yoksa 503 JSON hatası."""
    def missing(name):
        raise ImportError("yok")
    monkeypatch.setattr(api.importlib, "import_module", missing)
    client = api.create_app(jobs_dir).test_client()  # içe aktarma burada yapılmamalı
    response = client.post("/api/jobs", json=SPEC)
    assert response.status_code == 503
    assert "mcrc_tool.core" in response.get_json()["error"]
    monkeypatch.setattr(api.importlib, "import_module", lambda name: core_mock)
    assert client.post("/api/jobs", json=SPEC).status_code == 201


# ---------------------------------------------------------------- varyant sorgusu
def get_variants(client, job_id, **params):
    response = client.get(f"/api/jobs/{job_id}/variants", query_string=params)
    assert response.status_code == 200, response.get_data(as_text=True)
    return response.get_json()


def test_variants_pagination(client, done_job):
    first = get_variants(client, done_job, limit=10)
    assert first["total"] == 200 and len(first["rows"]) == 10 and first["offset"] == 0
    last = get_variants(client, done_job, limit=10, offset=195)
    assert len(last["rows"]) == 5
    pages = [get_variants(client, done_job, limit=50, offset=o)["rows"] for o in (0, 50, 100, 150)]
    names = [r["variant"] for page in pages for r in page]
    assert len(names) == 200 and len(set(names)) == 200
    assert get_variants(client, done_job, offset=500)["rows"] == []


@pytest.mark.parametrize("params", [{"limit": 0}, {"limit": 100000}, {"limit": "abc"}, {"offset": -1},
                                    {"max_rank": "x"}, {"sort": "yok_sutun"}, {"rank_col": "yok"}])
def test_variants_bad_parameters_are_400(client, done_job, params):
    response = client.get(f"/api/jobs/{done_job}/variants", query_string=params)
    assert response.status_code == 400
    assert response.get_json()["error"]


def test_variants_row_fields_and_types(client, done_job):
    row = get_variants(client, done_job, limit=1)["rows"][0]
    for column in core_mock.VARIANT_COLUMNS:
        assert column in row
    assert isinstance(row["position"], int) and isinstance(row["plddt"], float)
    assert isinstance(row["variant"], str) and isinstance(row["selected_arms"], list)


def test_variants_sorting(client, done_job):
    rows = get_variants(client, done_job, sort="rank_zs_rank", limit=200)["rows"]
    ranks = [r["rank_zs_rank"] for r in rows]
    assert ranks == sorted(ranks) and ranks[0] == 1
    rows = get_variants(client, done_job, sort="skor_zs_rank", desc=1, limit=200)["rows"]
    scores = [r["skor_zs_rank"] for r in rows]
    assert scores == sorted(scores, reverse=True)
    # boş değerler (skor_stab bazı satırlarda boş olabilir) her iki yönde de sonda kalır
    for desc in (0, 1):
        values = [r["skor_stab"] for r in get_variants(client, done_job, sort="skor_stab", desc=desc, limit=200)["rows"]]
        seen_none = False
        for value in values:
            seen_none = seen_none or value is None
            assert not (seen_none and value is not None)


def test_variants_search_and_rank_filter(client, done_job):
    everything = get_variants(client, done_job, limit=200)["rows"]
    target = everything[0]["variant"]
    found = get_variants(client, done_job, q=target.lower())["rows"]       # büyük/küçük harf duyarsız
    assert target in [r["variant"] for r in found]
    position = everything[0]["position"]
    by_position = get_variants(client, done_job, q=str(position), limit=200)["rows"]
    assert by_position and all(r["position"] == position or str(position) in r["variant"] for r in by_position)
    assert get_variants(client, done_job, q="ZZZ")["total"] == 0

    top = get_variants(client, done_job, max_rank=5, rank_col="rank_zs_rank", limit=200)
    assert top["total"] == 5 and all(r["rank_zs_rank"] <= 5 for r in top["rows"])
    any_arm = get_variants(client, done_job, max_rank=3, limit=200)
    assert 5 <= any_arm["total"] <= 9   # üç sıra sütunu x en fazla 3 varyant


def test_variants_filters_combine_with_sort_and_paging(client, done_job):
    data = get_variants(client, done_job, max_rank=40, rank_col="rank_zs_rank", sort="rank_zs_rank", limit=10, offset=10)
    assert data["total"] == 40
    assert [r["rank_zs_rank"] for r in data["rows"]] == list(range(11, 21))


# ---------------------------------------------------------------- seçilen liste
def test_selection_arms_and_highlighting(client, done_job):
    data = client.get(f"/api/jobs/{done_job}/selection").get_json()
    counts = Counter(r["arm"] for r in data["rows"])
    assert counts["zs_rank"] == 3 and counts["activity"] == 2 and counts["stab"] == 2 and counts["random"] == 1
    assert counts["control_pos"] == 1 and counts["control_neg"] == 1
    assert data["total"] == len(data["rows"]) == sum(counts.values())
    assert [r["order"] for r in data["rows"]] == list(range(1, data["total"] + 1))
    assert data["columns"] == core_mock.SELECTION_COLUMNS
    selected = {r["variant"] for r in data["rows"]}
    only = get_variants(client, done_job, only_selected=1, limit=200)
    assert only["total"] == len(selected)
    assert all(r["selected_arms"] for r in only["rows"])
    everything = get_variants(client, done_job, limit=200)["rows"]
    assert {r["variant"] for r in everything if r["selected_arms"]} == selected


def test_selection_respects_exclusions(client):
    job_id = create_job(client, exclude_positions=[1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
    wait_for_state(client, job_id)
    rows = get_variants(client, job_id, limit=200)["rows"]
    assert rows and all(r["position"] > 10 for r in rows)


# ---------------------------------------------------------------- mühür
def test_seal_flow_and_second_call_409(client, done_job, jobs_dir):
    response = client.post(f"/api/jobs/{done_job}/seal")
    assert response.status_code == 200
    seal = response.get_json()
    assert set(seal) >= {"sealed_at", "tool_version", "files", "job_sha256"}
    for name, digest in seal["files"].items():   # SEAL'deki sha256 değerleri dosyalarla uyuşmalı
        with open(os.path.join(jobs_dir, done_job, name), "rb") as f:
            assert hashlib.sha256(f.read()).hexdigest() == digest
    assert {"variants.csv", "selection.csv", "job.json"} <= set(seal["files"])

    second = client.post(f"/api/jobs/{done_job}/seal")
    assert second.status_code == 409
    assert "mühürlü" in second.get_json()["error"]

    data = client.get(f"/api/jobs/{done_job}").get_json()
    assert data["sealed"] is True and data["seal"]["job_sha256"] == seal["job_sha256"]
    assert client.get("/api/jobs").get_json()["jobs"][0]["sealed"] is True
    download = client.get(f"/api/jobs/{done_job}/download/SEAL.json")
    assert download.status_code == 200 and json.loads(download.data) == seal


def test_seal_not_allowed_before_done(jobs_dir):
    core = BlockingCore()
    client = api.create_app(jobs_dir, core=core).test_client()
    try:
        job_id = create_job(client)
        response = client.post(f"/api/jobs/{job_id}/seal")
        assert response.status_code == 409
        assert "tamamlanmış" in response.get_json()["error"]
    finally:
        core.release.set()
    wait_for_state(client, job_id)
    assert client.post(f"/api/jobs/{job_id}/seal").status_code == 200


def test_concurrent_seal_only_one_wins(jobs_dir):
    app = api.create_app(jobs_dir, core=core_mock)
    job_id = create_job(app.test_client())
    wait_for_state(app.test_client(), job_id)
    codes = []

    def seal_once():
        codes.append(app.test_client().post(f"/api/jobs/{job_id}/seal").status_code)

    threads = [threading.Thread(target=seal_once) for _ in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert sorted(codes) == [200] + [409] * 5


# ---------------------------------------------------------------- rapor ve indirme
def test_report_endpoints(client, done_job):
    md = client.get(f"/api/jobs/{done_job}/report.md")
    assert md.status_code == 200 and "text/markdown" in md.content_type
    assert BANNER in md.get_data(as_text=True)
    html = client.get(f"/api/jobs/{done_job}/report.html")
    assert html.status_code == 200 and "text/html" in html.content_type
    assert "script-src 'none'" in html.headers["Content-Security-Policy"]
    pdf = client.get(f"/api/jobs/{done_job}/report.pdf")
    assert pdf.status_code == 404 and "report.pdf" in pdf.get_json()["error"]
    assert client.get(f"/api/jobs/{done_job}/report.exe").status_code == 404
    attachment = client.get(f"/api/jobs/{done_job}/report.md?indir=1")
    assert "attachment" in attachment.headers["Content-Disposition"]


def test_download_whitelist(client, done_job, jobs_dir):
    for name in ("job.json", "variants.csv", "selection.csv", "warnings.json", "status.json", "report.md"):
        response = client.get(f"/api/jobs/{done_job}/download/{name}")
        assert response.status_code == 200, name
        assert "attachment" in response.headers["Content-Disposition"]
    secret = os.path.join(jobs_dir, done_job, "secret.txt")
    with open(secret, "w", encoding="utf-8") as f:
        f.write("gizli")
    for name in ("secret.txt", "error.log", "report.txt", "SEAL.json.tmp", "measurements.csv", "comparison.json"):
        response = client.get(f"/api/jobs/{done_job}/download/{name}")
        assert response.status_code == 404, name
        assert response.get_json()["error"]


@pytest.mark.parametrize("name", ["..%2F..%2FSPEC.md", "..%5C..%5CSPEC.md", "%2e%2e%2fSPEC.md", "../SPEC.md",
                                  "....//SPEC.md", "variants.csv%00.png", "C%3A%5CWindows%5Cwin.ini", "/etc/passwd"])
def test_download_path_traversal_rejected(client, done_job, name):
    response = client.get(f"/api/jobs/{done_job}/download/{name}")
    assert response.status_code in (400, 404)
    assert b"[SPEC" not in response.data and b"mcrc_tool \xc5\x9fartnamesi" not in response.data


# ---------------------------------------------------------------- iş kimliği doğrulama
BAD_IDS = ["..", "%2e%2e", "not-a-hex-id", "abc", "..%2F..%2FSPEC.md", "..%5Csecret", "g" * 32, "a" * 65,
           "12345678-1234-1234-1234-12345678901z"]


@pytest.mark.parametrize("bad_id", BAD_IDS)
@pytest.mark.parametrize("method,suffix", [("get", ""), ("get", "/variants"), ("get", "/selection"),
                                           ("post", "/seal"), ("get", "/report.md"), ("get", "/download/job.json"),
                                           ("get", "/comparison"), ("post", "/measurements")])
def test_invalid_job_id_rejected(client, bad_id, method, suffix):
    response = getattr(client, method)(f"/api/jobs/{bad_id}{suffix}")
    assert response.status_code in (400, 404)
    assert response.is_json and response.get_json()["error"]


def test_valid_looking_but_missing_job_is_404(client):
    for job_id in ("0" * 32, str(uuid.uuid4())):
        response = client.get(f"/api/jobs/{job_id}")
        assert response.status_code == 404
        assert response.get_json()["error"] == "İş bulunamadı."


def test_api_errors_are_json(client):
    response = client.get("/api/yok-boyle-bir-uc")
    assert response.status_code == 404 and response.is_json
    response = client.put("/api/jobs")
    assert response.status_code == 405 and response.is_json


def test_cross_origin_post_rejected(client):
    response = client.post("/api/jobs", json=SPEC, headers={"Origin": "http://evil.example"})
    assert response.status_code == 403
    same = client.post("/api/jobs", json=SPEC, headers={"Origin": "http://localhost"})
    assert same.status_code == 201


# ---------------------------------------------------------------- ölçüm yükleme (sahte modüllerle)
def test_measurements_csv_upload_compares_and_saves(client, done_job, jobs_dir, fake_modules):
    assert client.get(f"/api/jobs/{done_job}/comparison").status_code == 404   # henüz yok
    response = upload(client, f"/api/jobs/{done_job}/measurements", CSV_OK, threshold="1.2")
    assert response.status_code == 200, response.get_data(as_text=True)
    body = response.get_json()
    assert body["ok"] is True and body["n_rows"] == 5 and body["sealed"] is False
    assert body["comparison"]["threshold"] == 1.2 and fake_modules["threshold"] == 1.2
    assert body["comparison"]["arms"]["zs_rank"]["spearman"]["rho"] is None   # NaN -> null
    assert "skor_zs_rank" in fake_modules["score_columns"]
    folder = os.path.join(jobs_dir, done_job)
    assert os.path.isfile(os.path.join(folder, "measurements.csv"))
    assert os.path.isfile(os.path.join(folder, "comparison.json"))
    assert not os.path.exists(os.path.join(folder, "measurements.tmp.csv"))
    again = client.get(f"/api/jobs/{done_job}/comparison")
    assert again.status_code == 200 and again.get_json() == body["comparison"]
    assert client.get(f"/api/jobs/{done_job}/download/measurements.csv").status_code == 200
    assert client.get(f"/api/jobs/{done_job}/download/comparison.json").status_code == 200


def test_measurements_after_seal_reports_sealed(client, done_job, fake_modules):
    client.post(f"/api/jobs/{done_job}/seal")
    body = upload(client, f"/api/jobs/{done_job}/measurements", CSV_OK).get_json()
    assert body["sealed"] is True


def test_measurements_json_rows(client, done_job, fake_modules):
    rows = [{"variant": "WT", "value": 1.0, "control": "wt"}, {"variant": "A2C", "value": 1.7, "extra": "yok sayılır"}]
    response = client.post(f"/api/jobs/{done_job}/measurements", json={"rows": rows, "threshold": 1.4})
    assert response.status_code == 200
    assert response.get_json()["n_rows"] == 2 and fake_modules["threshold"] == 1.4
    assert client.post(f"/api/jobs/{done_job}/measurements", json=rows).status_code == 200  # düz liste de olur


@pytest.mark.parametrize("body", [{"rows": []}, {"rows": [{"variant": "A2C"}]}, {"rows": ["x"]}, {"yok": 1}, [], None])
def test_measurements_json_bad_input_400(client, done_job, fake_modules, body):
    response = client.post(f"/api/jobs/{done_job}/measurements", json=body)
    assert response.status_code == 400 and response.get_json()["error"]


def test_measurements_bad_file_400_and_no_leftovers(client, done_job, jobs_dir, fake_modules):
    response = upload(client, f"/api/jobs/{done_job}/measurements", "a,b\n1,2\n")    # 'value' sütunu yok
    assert response.status_code == 400
    assert "Ölçümler işlenemedi" in response.get_json()["error"]
    folder = os.path.join(jobs_dir, done_job)
    assert not os.path.exists(os.path.join(folder, "measurements.csv"))
    assert not os.path.exists(os.path.join(folder, "measurements.tmp.csv"))
    assert not os.path.exists(os.path.join(folder, "comparison.json"))


def test_measurements_wrong_extension_and_missing_file(client, done_job, fake_modules):
    assert upload(client, f"/api/jobs/{done_job}/measurements", CSV_OK, filename="olcum.exe").status_code == 400
    assert upload(client, f"/api/jobs/{done_job}/measurements", CSV_OK, filename="../../x.txt").status_code == 400
    response = client.post(f"/api/jobs/{done_job}/measurements", data={}, content_type="multipart/form-data")
    assert response.status_code == 400
    response = upload(client, f"/api/jobs/{done_job}/measurements", CSV_OK, threshold="-3")
    assert response.status_code == 400


def test_measurements_need_finished_job(jobs_dir, fake_modules):
    core = BlockingCore()
    client = api.create_app(jobs_dir, core=core).test_client()
    try:
        job_id = create_job(client)
        assert upload(client, f"/api/jobs/{job_id}/measurements", CSV_OK).status_code == 409
    finally:
        core.release.set()
        wait_for_state(client, job_id)


def test_missing_analysis_module_gives_501(client, done_job, monkeypatch):
    def refuse(self, name):
        raise api.ApiError(501, "modül yok", "MODUL_YOK")
    monkeypatch.setattr(api.AppContext, "import_optional", refuse)
    assert upload(client, f"/api/jobs/{done_job}/measurements", CSV_OK).status_code == 501


def test_oversized_upload_rejected(client, done_job, fake_modules):
    big = b"variant,value\n" + b"A1B,1.0\n" * (1_500_000)            # ~12 MB
    assert len(big) > api.MAX_UPLOAD_BYTES
    response = upload(client, f"/api/jobs/{done_job}/measurements", big)
    assert response.status_code == 413
    assert "10 MB" in response.get_json()["error"]
    plate = upload(client, "/api/plate/analyze", big, filename="plaka.csv")
    assert plate.status_code == 413
    huge_json = client.post(f"/api/jobs/{done_job}/measurements", data=big, content_type="application/json")
    assert huge_json.status_code == 413


def test_upload_just_below_limit_is_accepted(client, done_job, fake_modules):
    filler = "A1B,1.0,1,1,,\n"
    text = "variant,value,replicate,batch,arm,control\nWT,1.0,1,1,,wt\n"
    text += filler * ((api.MAX_UPLOAD_BYTES - 200_000) // len(filler))
    assert upload(client, f"/api/jobs/{done_job}/measurements", text).status_code == 200


# ---------------------------------------------------------------- plaka analizi (sahte modüllerle)
PLATE_CSV = "construct,well,time_s,a340\nWT,A1,0,1.0\nWT,A1,60,0.9\n"


def test_plate_analyze_passes_options_and_cleans_nan(client, fake_modules):
    response = upload(client, "/api/plate/analyze", PLATE_CSV, filename="plaka.csv",
                      wt="WT", empty="EV", window_start="30", window_end="200", path_cm="0.6", min_r2="0.8",
                      n_boot="500", seed="3")
    assert response.status_code == 200, response.get_data(as_text=True)
    body = response.get_json()
    assert body["n"] == 1 and body["rows"][0]["construct"] == "V1"
    assert body["rows"][0]["lo"] is None and body["rows"][0]["hi"] == 0.7        # NaN -> null
    options = fake_modules["plate_options"]
    assert options == {"wt": "WT", "empty": "EV", "window": (30.0, 200.0), "path_cm": 0.6, "min_r2": 0.8,
                       "n_boot": 500, "seed": 3}


def test_plate_analyze_defaults_and_blank_empty(client, fake_modules):
    assert upload(client, "/api/plate/analyze", PLATE_CSV, filename="p.csv").status_code == 200
    assert fake_modules["plate_options"]["empty"] == "EV" and fake_modules["plate_options"]["window"] == (60.0, 300.0)
    assert upload(client, "/api/plate/analyze", PLATE_CSV, filename="p.csv", empty="").status_code == 200
    assert fake_modules["plate_options"]["empty"] is None      # boş bırakılırsa boş vektör çıkarma yok


@pytest.mark.parametrize("fields", [{"min_r2": "5"}, {"n_boot": "5"}, {"n_boot": "x"}, {"path_cm": "0"},
                                    {"window_start": "300", "window_end": "60"}])
def test_plate_analyze_bad_parameters_400(client, fake_modules, fields):
    assert upload(client, "/api/plate/analyze", PLATE_CSV, filename="p.csv", **fields).status_code == 400


def test_plate_analyze_bad_files(client, fake_modules):
    assert client.post("/api/plate/analyze", data={}, content_type="multipart/form-data").status_code == 400
    assert upload(client, "/api/plate/analyze", PLATE_CSV, filename="p.txt").status_code == 400


def test_plate_temp_files_cleaned(client, fake_modules, jobs_dir):
    upload(client, "/api/plate/analyze", PLATE_CSV, filename="p.csv")
    leftovers = [n for n in os.listdir(os.path.join(jobs_dir, "_tmp")) if n.endswith(".csv")]
    assert leftovers == []


# ---------------------------------------------------------------- gerçek modüllerle (varsa)
def synthetic_measurements(client, job_id, pos_value=2.0, neg_value=0.05):
    """Seçilen listeden ölçüm CSV'si üretir (bilinen cevap: ratio, skor sırasından bağımsız sabit desen)."""
    rows = client.get(f"/api/jobs/{job_id}/selection").get_json()["rows"]
    lines = ["variant,value,replicate,batch,arm,control", "WT,1.0,1,1,,wt", "WT,1.0,2,1,,wt",
             f"POS1,{pos_value},1,1,,pos", f"NEG1,{neg_value},1,1,,neg"]
    for i, row in enumerate(r for r in rows if r["arm"] in ("zs_rank", "activity", "stab", "random")):
        lines.append(f"{row['variant']},{0.5 + 0.2 * i:.2f},1,1,{row['arm']},")
    return "\n".join(lines) + "\n"


def test_real_compare_end_to_end(client, jobs_dir):
    pytest.importorskip("mcrc_tool.compare")
    pytest.importorskip("mcrc_tool.measurements")
    job_id = create_job(client, arms={"zs_rank": 4, "activity": 4, "stab": 4, "random": 2})
    wait_for_state(client, job_id)
    client.post(f"/api/jobs/{job_id}/seal")
    response = upload(client, f"/api/jobs/{job_id}/measurements", synthetic_measurements(client, job_id))
    assert response.status_code == 200, response.get_data(as_text=True)
    comparison = response.get_json()["comparison"]
    assert comparison["interpret_blocked"] is False
    assert {"zs_rank", "activity", "stab"} <= set(comparison["arms"])
    arm = comparison["arms"]["zs_rank"]
    assert -1 <= arm["spearman"]["rho"] <= 1 and 0 <= arm["auc"] <= 1
    assert [t["k"] for t in arm["top_k"]] == [1, 2, 3, 5]
    json.dumps(comparison, allow_nan=False)   # NaN kalmamış olmalı (geçerli JSON)
    assert client.get(f"/api/jobs/{job_id}/comparison").get_json() == comparison


def test_real_compare_blocks_when_positive_control_fails(client):
    pytest.importorskip("mcrc_tool.compare")
    pytest.importorskip("mcrc_tool.measurements")
    job_id = create_job(client, arms={"zs_rank": 4, "activity": 4, "stab": 4, "random": 2})
    wait_for_state(client, job_id)
    text = synthetic_measurements(client, job_id, pos_value=0.5)    # pozitif kontrol eşiğin altında
    comparison = upload(client, f"/api/jobs/{job_id}/measurements", text).get_json()["comparison"]
    assert comparison["interpret_blocked"] is True and comparison["block_reasons"]


def test_real_compare_missing_wt_gives_400(client):
    pytest.importorskip("mcrc_tool.measurements")
    pytest.importorskip("mcrc_tool.compare")
    job_id = create_job(client)
    wait_for_state(client, job_id)
    response = upload(client, f"/api/jobs/{job_id}/measurements", "variant,value\nA2C,1.0\n")
    assert response.status_code == 400 and "WT" in response.get_json()["error"]


def test_real_plate_analysis(client):
    pytest.importorskip("mcrc_tool.plate")
    lines = ["construct,well,time_s,a340"]
    slopes = {"WT": -0.0010, "V1": -0.0005, "EV": 0.0}
    for construct, slope in slopes.items():
        for well in ("A", "B", "C"):
            for t in range(0, 301, 20):
                a340 = 1.0 + slope * t + (0.0001 if construct == "EV" and well == "B" else 0)
                lines.append(f"{construct},{well}-{construct},{t},{a340:.5f}")
    response = upload(client, "/api/plate/analyze", "\n".join(lines) + "\n", filename="plaka.csv", n_boot="200")
    assert response.status_code == 200, response.get_data(as_text=True)
    rows = {r["construct"]: r for r in response.get_json()["rows"]}
    assert rows["WT"]["ratio"] == 1.0
    assert rows["V1"]["ratio"] == pytest.approx(0.5, abs=0.05)
    json.dumps(response.get_json(), allow_nan=False)


# ---------------------------------------------------------------- küçük birim testleri
def test_clean_for_json_handles_nan_numpy_and_dataframes():
    import numpy as np
    cleaned = api.clean_for_json({1: float("nan"), "a": np.float64(2.5), "b": np.array([1, float("inf")]),
                                  "c": (np.int64(3),), "d": pd.DataFrame({"x": [1.0, float("nan")]})})
    assert cleaned == {"1": None, "a": 2.5, "b": [1.0, None], "c": [3], "d": [{"x": 1.0}, {"x": None}]}
    json.dumps(cleaned, allow_nan=False)


def test_job_id_validation_rules():
    ctx = api.AppContext(WORK_ROOT, core_mock)
    for good in ("a" * 8, "0123456789abcdef" * 2, str(uuid.uuid4())):
        assert ctx.check_job_id(good) == good
    for bad in ("", "..", "a/b", "a\\b", "abc", "ABC$%", None, 123, "x" * 32):
        with pytest.raises(api.ApiError) as err:
            ctx.check_job_id(bad)
        assert err.value.status == 400
