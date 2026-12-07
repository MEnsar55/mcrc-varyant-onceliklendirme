"""Yeni uçlar (yetenekler, tasarım hesaplayıcısı, ikinci tur, şema) ve TÜM REST uçlarının şema doğrulaması + anlaşılır hata iletileri.
Çalıştırma: D:\\ISEF2\\_scratch\\feas_esm\\venv\\Scripts\\python.exe -m pytest tests\\test_api_extra.py -q"""
import hashlib
import json
import os

import pytest

from mcrc_tool import api, core_mock, schemas
# test_api.py'deki yardımcılar ve fixture'lar (jobs_dir, client, done_job, fake_modules) yeniden kullanılır
from test_api import (SPEC, client, create_job, done_job, fake_modules, jobs_dir, synthetic_measurements, upload,  # noqa: F401
                      wait_for_state)

pytest.importorskip("mcrc_tool.compare")
pytest.importorskip("mcrc_tool.measurements")


def assert_valid(instance, schema):
    errors = schemas.validate(instance, schema)
    assert not errors, errors


def assert_error(response, status, code=None):
    assert response.status_code == status, response.get_data(as_text=True)
    body = response.get_json()
    assert_valid(body, schemas.ERROR)
    assert "Traceback" not in body["error"] and body["error"].strip()
    if code:
        assert body["code"] == code
    return body


def endpoint(key):
    return schemas.ENDPOINTS[key]


# ---------------------------------------------------------------- şema doğrulayıcı
def test_validator_basics():
    s = {"type": "object", "required": ["a"], "properties": {"a": {"type": "integer", "minimum": 1}, "b": {"type": ["string", "null"]},
                                                              "c": {"type": "array", "items": {"type": "number"}}}, "additionalProperties": False}
    assert schemas.validate({"a": 1, "b": None, "c": [1, 2.5]}, s) == []
    assert schemas.validate({"a": 0}, s)                      # minimum
    assert schemas.validate({}, s)                            # zorunlu
    assert schemas.validate({"a": True}, s)                   # bool tamsayı sayılmaz
    assert schemas.validate({"a": 1, "x": 1}, s)              # fazladan alan
    assert schemas.validate({"a": 1, "c": [1, "x"]}, s)       # öğe türü
    assert schemas.validate("x", {"type": "string", "enum": ["y"]})


def test_every_api_route_has_a_schema(client):
    """app.url_map'teki her /api yolu schemas.ENDPOINTS içinde tanımlı olmalı (yeni uç eklenip şemasız bırakılamaz)."""
    seen = set()
    for rule in client.application.url_map.iter_rules():
        if not rule.rule.startswith("/api/"):
            continue
        path = rule.rule.replace("<job_id>", "<id>").replace("report.<ext>", "report.<md|html|pdf>")
        for method in rule.methods - {"HEAD", "OPTIONS"}:
            seen.add(f"{method} {path}")
    missing = sorted(k for k in seen if k not in schemas.ENDPOINTS)
    assert not missing, f"şeması olmayan uç(lar): {missing}"
    extra = sorted(k for k in schemas.ENDPOINTS if k != "ERROR" and k not in seen)
    assert not extra, f"şemada olup uygulamada olmayan uç(lar): {extra}"


def test_schema_endpoint_serves_all_schemas(client):
    body = client.get("/api/schema").get_json()
    assert_valid(body, endpoint("GET /api/schema")["response"])
    assert set(body["endpoints"]) == set(schemas.ENDPOINTS)


# ---------------------------------------------------------------- tüm uçların gerçek yanıtı şemaya uyar
def test_all_job_endpoints_match_schema(client, done_job, jobs_dir):
    r = client.post("/api/jobs", json=SPEC)
    assert r.status_code == endpoint("POST /api/jobs")["status"]
    assert_valid(r.get_json(), endpoint("POST /api/jobs")["response"])
    wait_for_state(client, r.get_json()["job_id"])                     # arka plan iş parçacığı bitmeden geçici dizin silinmesin
    assert_valid(client.get("/api/jobs").get_json(), endpoint("GET /api/jobs")["response"])
    assert_valid(client.get(f"/api/jobs/{done_job}").get_json(), endpoint("GET /api/jobs/<id>")["response"])
    v = client.get(f"/api/jobs/{done_job}/variants?limit=5")
    assert_valid(v.get_json(), endpoint("GET /api/jobs/<id>/variants")["response"])
    assert_valid(client.get(f"/api/jobs/{done_job}/selection").get_json(), endpoint("GET /api/jobs/<id>/selection")["response"])
    seal = client.post(f"/api/jobs/{done_job}/seal")
    assert_valid(seal.get_json(), endpoint("POST /api/jobs/<id>/seal")["response"])
    for ext, ctype in (("md", "text/markdown"), ("html", "text/html")):
        rr = client.get(f"/api/jobs/{done_job}/report.{ext}")
        assert rr.status_code == 200 and rr.content_type.startswith(ctype)
    assert client.get(f"/api/jobs/{done_job}/download/job.json").status_code == 200


def test_measurements_comparison_plate_match_schema(client, done_job):
    m = upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job))
    assert m.status_code == 200, m.get_data(as_text=True)
    assert_valid(m.get_json(), endpoint("POST /api/jobs/<id>/measurements")["response"])
    assert_valid(client.get(f"/api/jobs/{done_job}/comparison").get_json(), endpoint("GET /api/jobs/<id>/comparison")["response"])
    plate = ("construct,well,time_s,a340\n" + "\n".join(f"{c},{w},{t},{1.0 + s * t}" for c, w, s in (("WT", "A1", -0.001), ("EV", "A2", 0.0), ("V1", "A3", -0.0005))
                                                         for t in range(0, 400, 20)))
    p = upload(client, "/api/plate/analyze", plate, filename="p.csv")
    if p.status_code == 200:
        assert_valid(p.get_json(), endpoint("POST /api/plate/analyze")["response"])
    else:                                                      # gerçek plaka modülü bu sentetik dosyayı reddedebilir: ileti anlaşılır olmalı
        assert_error(p, 400)


def test_capabilities_design_schema_endpoints(client):
    caps = client.get("/api/capabilities").get_json()
    assert_valid(caps, endpoint("GET /api/capabilities")["response"])
    assert caps["mock"] is True and caps["evidence"]["mpnn"]["available"] is True
    assert "kanıtlanmadı" in caps["evidence"]["mpnn"]["label"]
    d = client.get("/api/design/defaults").get_json()
    assert_valid(d, endpoint("GET /api/design/defaults")["response"])
    assert d["defaults"]["n1"] == 8 and d["defaults"]["n2"] == 6 and d["warning_text"].startswith("!!!!!!!!")


def test_capabilities_real_core_reports_unavailable_reason(jobs_dir, monkeypatch):
    from mcrc_tool import _paths
    monkeypatch.setattr(_paths, "MPNN_REPO", os.path.join(jobs_dir, "yok_klasor"))
    caps = api.create_app(jobs_dir).test_client().get("/api/capabilities").get_json()      # gerçek çekirdek (core=None): sahte değil
    assert caps["mock"] is False and caps["evidence"]["mpnn"]["available"] is False
    assert "bulunamadı" in caps["evidence"]["mpnn"]["reason"]


# ---------------------------------------------------------------- tasarım hesaplayıcısı ucu
def test_design_calc_defaults_and_warning(client):
    r = client.post("/api/design/calc", json={})
    assert r.status_code == 200
    body = r.get_json()
    assert_valid(body, endpoint("POST /api/design/calc")["response"])
    assert body["power"]["power"] == pytest.approx(0.0224, abs=5e-4)
    assert any(w["code"] == "NOT_COMPARABLE" and w["message"].startswith("!!!!!!!! kollar kıyaslanamaz") for w in body["warnings"])
    assert "n1" in body["defaults_used"]
    assert client.post("/api/design/calc").status_code == 200           # gövdesiz çağrı da varsayılanlarla çalışır


def test_design_calc_user_assumptions(client):
    r = client.post("/api/design/calc", json={"n1": 26, "n2": 26, "p1": 0.5, "p2": 0.15, "n_max": 60})
    body = r.get_json()
    assert r.status_code == 200 and body["power"]["power"] == pytest.approx(0.8122, abs=5e-4)
    assert "NOT_COMPARABLE" not in {w["code"] for w in body["warnings"]}
    assert body["required_n"]["n1"] == 26


@pytest.mark.parametrize("body,fragment", [({"p1": 2}, "p1"), ({"n1": 0}, "n1"), ({"bilinmeyen": 1}, "Bilinmeyen"), ({"alternative": "x"}, "alternative"),
                                           ({"p_good": "a"}, "p_good"), ({"alpha": 0}, "alpha")])
def test_design_calc_bad_input_is_400_with_message(client, body, fragment):
    err = assert_error(client.post("/api/design/calc", json=body), 400, "GECERSIZ_PARAMETRE")
    assert fragment in err["error"]


def test_design_calc_non_object_and_text_body(client):
    assert_error(client.post("/api/design/calc", json=[1, 2]), 400, "GECERSIZ_JSON")
    assert_error(client.post("/api/design/calc", data="merhaba", content_type="text/plain"), 400, "GECERSIZ_JSON")


# ---------------------------------------------------------------- ikinci tur ucu
def test_round2_requires_measurements_first(client, done_job):
    assert_error(client.post(f"/api/jobs/{done_job}/round2", json={}), 409, "OLCUM_YOK")
    assert_error(client.get(f"/api/jobs/{done_job}/round2"), 404, "IKINCI_TUR_YOK")


def test_round2_static_default_end_to_end_and_sealed_files_untouched(client, done_job, jobs_dir):
    client.post(f"/api/jobs/{done_job}/seal")
    jd = os.path.join(jobs_dir, done_job)
    sealed = json.load(open(os.path.join(jd, "SEAL.json"), encoding="utf-8"))["files"]
    up = upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job))
    assert up.status_code == 200
    measured = {l.split(",")[0] for l in open(os.path.join(jd, "measurements.csv"), encoding="utf-8").read().splitlines()[1:]}
    r = client.post(f"/api/jobs/{done_job}/round2", json={"n": 6})
    assert r.status_code == 200, r.get_data(as_text=True)
    body = r.get_json()
    assert_valid(body, endpoint("POST /api/jobs/<id>/round2")["response"])
    assert body["strategy"] == "static" and body["experimental"] is False and len(body["rows"]) == 6
    assert not measured & {x["variant"] for x in body["rows"]}
    assert client.get(f"/api/jobs/{done_job}/round2").get_json() == body
    assert client.get(f"/api/jobs/{done_job}/download/round2.csv").status_code == 200
    assert client.get(f"/api/jobs/{done_job}/download/round2.json").status_code == 200
    for name, digest in sealed.items():                                    # mühürlü dosyalar bayt bayt aynı
        assert hashlib.sha256(open(os.path.join(jd, name), "rb").read()).hexdigest() == digest


def test_round2_hot_requires_experimental_flag_and_warns(client, done_job):
    upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job))
    assert_error(client.post(f"/api/jobs/{done_job}/round2", json={"strategy": "hot"}), 400, "DENEYSEL_GEREKLI")
    r = client.post(f"/api/jobs/{done_job}/round2", json={"strategy": "hot", "experimental": True, "n": 4})
    assert r.status_code == 200, r.get_data(as_text=True)
    body = r.get_json()
    assert_valid(body, endpoint("POST /api/jobs/<id>/round2")["response"])
    assert any(w["code"] == "HOT_EXPERIMENTAL" and "kanıtlanmadı" in w["message"] for w in body["warnings"])


def test_round2_hot_refused_when_controls_failed(client, done_job):
    upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job, pos_value=0.5))   # pozitif kontrol başarısız
    assert_error(client.post(f"/api/jobs/{done_job}/round2", json={"strategy": "hot", "experimental": True}), 409, "YORUMLANAMAZ")
    ok = client.post(f"/api/jobs/{done_job}/round2", json={})
    assert ok.status_code == 200 and any(w["code"] == "CONTROLS_FAILED" for w in ok.get_json()["warnings"])


@pytest.mark.parametrize("body", [{"strateji": "x"}, {"strategy": "bay"}, {"n": 0}, {"n": "a"}, {"experimental": "evet"}, {"exclude_positions": "1"},
                                  {"exclude_positions": ["a"]}, {"max_per_position": 0}, [1]])
def test_round2_bad_input_is_400(client, done_job, body):
    upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job))
    assert_error(client.post(f"/api/jobs/{done_job}/round2", json=body), 400)


def test_round2_bad_job_id_and_missing_job(client):
    assert_error(client.post("/api/jobs/../round2", json={}), 400, "GECERSIZ_ID")
    assert_error(client.post("/api/jobs/zzzz/round2", json={}), 400, "GECERSIZ_ID")
    assert_error(client.post("/api/jobs/" + "a" * 32 + "/round2", json={}), 404, "IS_YOK")


# ---------------------------------------------------------------- ek kanıt (evidence) ucu boyunca
def test_job_with_evidence_has_columns_label_and_comparison_arm_is_opt_in(client, jobs_dir):
    job_id = create_job(client, evidence={"mpnn": True})
    wait_for_state(client, job_id)
    v = client.get(f"/api/jobs/{job_id}/variants?limit=3&sort=zs4_rank").get_json()
    assert {"mpnn_llr", "zs4_score", "zs4_rank"} <= set(v["columns"])
    assert_valid(v, endpoint("GET /api/jobs/<id>/variants")["response"])
    text = synthetic_measurements(client, job_id)
    plain = upload(client, f"/api/jobs/{job_id}/measurements", text).get_json()["comparison"]
    assert "zs4_ek_kanit" not in plain["arms"]                                    # varsayılan: karşılaştırmada ek kanıt kolu yok
    with_ev = upload(client, f"/api/jobs/{job_id}/measurements", text, include_evidence="1").get_json()["comparison"]
    assert "zs4_ek_kanit" in with_ev["arms"] and "zs_rank" in with_ev["arms"]


def test_job_without_evidence_has_no_evidence_columns(client, done_job):
    v = client.get(f"/api/jobs/{done_job}/variants?limit=1").get_json()
    assert not {"mpnn_llr", "zs4_score", "zs4_rank"} & set(v["columns"])


def test_bad_evidence_spec_is_400(client):
    assert_error(client.post("/api/jobs", json={**SPEC, "evidence": {"mpnn": "evet"}}), 400, "GECERSIZ_IS_TANIMI")
    assert_error(client.post("/api/jobs", json={**SPEC, "evidence": {"baska": True}}), 400, "GECERSIZ_IS_TANIMI")
    assert_error(client.post("/api/jobs", json={**SPEC, "evidence": [1]}), 400, "GECERSIZ_IS_TANIMI")


# ---------------------------------------------------------------- anlaşılır hata iletileri (T5)
def test_unexpected_server_error_is_json_without_traceback(client, done_job, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("gizli iç ayrıntı C:\\yol\\dosya.py")
    monkeypatch.setattr(api, "build_summary", boom)
    body = assert_error(client.get(f"/api/jobs/{done_job}"), 500, "SUNUCU_HATASI")
    assert "gizli" not in body["error"] and "dosya.py" not in body["error"]


@pytest.mark.parametrize("method,url", [("GET", "/api/yok"), ("PUT", "/api/jobs"), ("DELETE", "/api/jobs"), ("POST", "/api/capabilities"), ("PATCH", "/api/design/calc")])
def test_unknown_routes_and_methods_are_json_errors(client, method, url):
    r = client.open(url, method=method)
    assert r.status_code in (404, 405)
    assert_valid(r.get_json(), schemas.ERROR)


def test_malformed_json_bodies_give_clear_400(client):
    for url in ("/api/jobs", "/api/design/calc"):
        r = client.post(url, data="{bozuk", content_type="application/json")
        assert r.status_code == 400 and r.get_json()["error"]


def test_error_messages_are_turkish_and_actionable(client, done_job):
    msgs = [client.post("/api/jobs/" + "b" * 32 + "/seal").get_json()["error"],
            client.get(f"/api/jobs/{done_job}/report.pdf").get_json()["error"],
            client.get(f"/api/jobs/{done_job}/comparison").get_json()["error"],
            client.get(f"/api/jobs/{done_job}/variants?sort=yok").get_json()["error"]]
    assert all(m and len(m) > 10 for m in msgs), msgs
    assert not any("Traceback" in m or "Error" in m for m in msgs), msgs


# ---------------------------------------------------------------- arayüz belgeleri: yeni id'ler README_TASARIM.md'de listeli
def test_design_readme_documents_every_new_html_id():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(root, "static", "index.html"), encoding="utf-8").read()
    readme = open(os.path.join(root, "static", "README_TASARIM.md"), encoding="utf-8").read()
    section = readme[readme.index("## Yeni işlevler ve yeni id'ler"):]
    import re
    ids = set(re.findall(r'\bid="([^"]+)"', html))
    new_prefixes = ("t-", "tasarim-", "r2-", "kanit-", "g-kanit", "o-ek-kanit", "ek-kanit", "form-tasarim", "form-tur2", "btn-tasarim", "btn-tur2", "sekme-tasarim", "sekme-tur2", "panel-tasarim", "panel-tur2")
    new_ids = {i for i in ids if i.startswith(new_prefixes)}
    assert len(new_ids) > 30
    missing = sorted(i for i in new_ids if f"`{i}`" not in section)
    assert not missing, f"README_TASARIM.md'de belgelenmemiş yeni id'ler: {missing}"


def test_banner_and_warning_labels_kept_in_html():
    html = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "static", "index.html"), encoding="utf-8").read()
    assert 'id="uyari-bandi"' in html and "Bu skor aktivite artışını garanti etmez; ilk tur ölçümüyle sınanmalıdır." in html
    for needle in ("aktivitede kanıtlanmadı", "benchmark'ta kanıtlanmadı", "veriden öğrenilmemiş"):
        assert needle in html, needle
