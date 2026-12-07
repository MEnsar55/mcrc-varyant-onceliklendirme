"""Ortak girdi doğrulayıcı (mcrc_tool.validate) ve HER REST ucu için geçersiz sayı girişi testleri.

Geçersiz sayı girişi = JSON NaN / Infinity / -Infinity, 1e999 (taşan), bool, metin-sayı ("5"), tamsayı alanda ondalık, liste/nesne.
Beklenen: hiçbir uçta 500 yok; 400 + {error (Türkçe), code}; yığın izi sızmaz.
Çalıştırma: python -m pytest tests\\test_input_validation.py -q
"""
import io
import json
import math
import os

import pytest

from mcrc_tool import api, core, core_mock, validate
from test_api import SPEC, client, create_job, done_job, fake_modules, jobs_dir, synthetic_measurements, upload, wait_for_state  # noqa: F401

# JSON metni olarak gönderilen (Python json.dumps üretemez: NaN/Infinity/1e999 ham metin) geçersiz SAYI değerleri
NUM_BAD = ["NaN", "Infinity", "-Infinity", "1e999", "-1e999", "true", "false", '"5"', '"0.3"', '"abc"', "[]", "{}", "[1]"]
INT_BAD = NUM_BAD + ["3.7", "7.5", "0.5"]
UNIQ_JSON_BAD = ["NaN", "Infinity", "-Infinity", "1e999"]


def post_raw(client, url, raw):
    return client.post(url, data=raw, content_type="application/json")


def assert_400(response, fragment=None):
    assert response.status_code == 400, response.get_data(as_text=True)[:300]
    body = response.get_json()
    assert set(body) >= {"error", "code"} and body["error"].strip() and body["code"].strip()
    assert "Traceback" not in body["error"] and "Error(" not in body["error"]
    if fragment:
        assert fragment in body["error"]
    return body


# ---------------------------------------------------------------- doğrulayıcı birim testleri
@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf"), 1e999, True, False, "5", None, [1], {}, 10 ** 400])
def test_as_float_rejects(bad):
    with pytest.raises(validate.InputError):
        validate.as_float(bad, "x")


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), True, "5", None, 3.7, 7.5, -0.5, [1], {}, 1e999])
def test_as_int_rejects(bad):
    with pytest.raises(validate.InputError):
        validate.as_int(bad, "x")


def test_as_int_huge_integer_is_range_checked():
    with pytest.raises(validate.InputError):
        validate.as_int(10 ** 400, "x", 1, 2000)


def test_as_int_and_float_accept_valid_values_without_silent_rounding():
    assert validate.as_int(8, "n") == 8 and validate.as_int(8.0, "n") == 8 and validate.as_int("12", "n", text=True) == 12
    assert validate.as_float(0.3, "p") == 0.3 and validate.as_float(1, "p") == 1.0 and validate.as_float("0.25", "p", text=True) == 0.25
    for t in ("3.7", "nan", "inf", "1e999", "true", "", " "):
        with pytest.raises(validate.InputError):
            validate.as_int(t, "n", text=True)
    for t in ("nan", "inf", "1e999", "true", "abc", ""):
        with pytest.raises(validate.InputError):
            validate.as_float(t, "p", text=True)
    with pytest.raises(validate.InputError):
        validate.as_int(0, "n", 1, 5)
    with pytest.raises(validate.InputError):
        validate.as_int(6, "n", 1, 5)


def test_as_bool_str_lists():
    assert validate.as_bool(True, "b") is True
    for bad in (1, 0, "true", None, [], "evet"):
        with pytest.raises(validate.InputError):
            validate.as_bool(bad, "b")
    with pytest.raises(validate.InputError):
        validate.as_str(5, "s")
    with pytest.raises(validate.InputError):
        validate.as_int_list("12", "l")
    with pytest.raises(validate.InputError):
        validate.as_int_list([1, 2.5], "l")
    assert validate.as_int_list([1, 2, 3.0], "l") == [1, 2, 3]


@pytest.mark.parametrize("raw", ["NaN", "Infinity", "-Infinity", "1e999", '{"a": NaN}', '{"a": [1, Infinity]}', '{"a": 1e999}', "{bozuk", ""])
def test_loads_strict_rejects_nonfinite_and_broken_json(raw):
    with pytest.raises(validate.InputError) as e:
        validate.loads_strict(raw)
    assert e.value.code == "GECERSIZ_JSON"


def test_loads_strict_accepts_normal_json():
    assert validate.loads_strict('{"a": [1, 2.5, "x", null, true], "b": 1e5}') == {"a": [1, 2.5, "x", None, True], "b": 100000.0}


# ---------------------------------------------------------------- POST /api/design/calc
DESIGN_INTS = ["n1", "n2", "n_max", "n_select"]
DESIGN_PROBS = ["p1", "p2", "alpha", "target_power", "target_prob"]


@pytest.mark.parametrize("field", DESIGN_INTS)
@pytest.mark.parametrize("bad", INT_BAD)
def test_design_calc_invalid_integers_are_400(client, field, bad):
    assert_400(post_raw(client, "/api/design/calc", '{"%s": %s}' % (field, bad)))


@pytest.mark.parametrize("field", DESIGN_PROBS)
@pytest.mark.parametrize("bad", NUM_BAD + ["1.5", "-0.1"])
def test_design_calc_invalid_probabilities_are_400(client, field, bad):
    assert_400(post_raw(client, "/api/design/calc", '{"%s": %s}' % (field, bad)))


@pytest.mark.parametrize("bad", NUM_BAD)
def test_design_calc_invalid_p_good_items_are_400(client, bad):
    assert_400(post_raw(client, "/api/design/calc", '{"p_good": [0.1, %s]}' % bad))


@pytest.mark.parametrize("bad", ["5", "true", "null", "[]", '"less"', "1e999"])
def test_design_calc_invalid_alternative_is_400(client, bad):
    r = post_raw(client, "/api/design/calc", '{"alternative": %s}' % bad)
    if bad == "null":                     # null = varsayılan (belgeli; defaults_used)
        assert r.status_code == 200 and "alternative" in r.get_json()["defaults_used"]
    else:
        assert_400(r)


@pytest.mark.parametrize("body,fragment", [('{"n1": 2001}', "2000"), ('{"n2": 100000}', "2000"), ('{"n_max": 401}', "400"), ('{"n_max": 100000}', "400")])
def test_design_calc_upper_limits_are_400_with_clear_message(client, body, fragment):
    assert_400(post_raw(client, "/api/design/calc", body), fragment)


def test_design_calc_valid_still_works_and_null_means_default(client):
    r = post_raw(client, "/api/design/calc", '{"n1": 12, "n2": 12.0, "p1": 0.5, "p2": 0.2, "n_max": 400}')
    assert r.status_code == 200 and r.get_json()["inputs"]["n2"] == 12
    r = post_raw(client, "/api/design/calc", '{"n1": null}')
    assert r.status_code == 200 and "n1" in r.get_json()["defaults_used"]


# ---------------------------------------------------------------- POST /api/jobs
BASE = json.dumps(SPEC)


def spec_with(field, raw):
    d = dict(SPEC)
    d.pop(field, None)
    return json.dumps(d)[:-1] + ', "%s": %s}' % (field, raw)


@pytest.mark.parametrize("field", ["k", "seed", "safety_filter_angstrom"])
@pytest.mark.parametrize("bad", NUM_BAD)
def test_create_job_invalid_scalar_numbers_are_400(client, field, bad):
    assert_400(post_raw(client, "/api/jobs", spec_with(field, bad)))


@pytest.mark.parametrize("bad", ["3.7", "0", "-1"])
def test_create_job_invalid_k_and_seed_values(client, bad):
    assert_400(post_raw(client, "/api/jobs", spec_with("k", bad)))


@pytest.mark.parametrize("field,tmpl", [("arms", '{"zs_rank": %s}'), ("site", '{"active": [%s]}'), ("site", '{"binding": [%s]}'),
                                        ("exclude_positions", "[%s]"), ("region", "[%s, 700]")])
@pytest.mark.parametrize("bad", INT_BAD)
def test_create_job_invalid_nested_numbers_are_400(client, field, tmpl, bad):
    assert_400(post_raw(client, "/api/jobs", spec_with(field, tmpl % bad)))


@pytest.mark.parametrize("bad", ["[]", '""', "0", "false", "true", '"evet"', '{"mpnn": 1}', '{"mpnn": "yes"}', '{"mpnn": [] }', '{"baska": true}', "[1]"])
def test_create_job_invalid_evidence_is_400(client, bad):
    assert_400(post_raw(client, "/api/jobs", spec_with("evidence", bad)))


@pytest.mark.parametrize("bad", ["NaN", "Infinity", "1e999"])
def test_create_job_nonfinite_anywhere_in_body_is_400(client, bad):
    assert_400(post_raw(client, "/api/jobs", spec_with("kendi_notum", bad)))


def test_create_job_valid_still_works(client):
    ids = []
    for raw in (spec_with("evidence", '{"mpnn": false}'), spec_with("evidence", "null"), spec_with("seed", "3"), spec_with("safety_filter_angstrom", "5.0")):
        r = post_raw(client, "/api/jobs", raw)
        assert r.status_code == 201, r.get_data(as_text=True)
        ids.append(r.get_json()["job_id"])
    for job_id in ids:                      # arka plan iş parçacıkları test sonunda dizin silinmeden bitsin
        wait_for_state(client, job_id)


@pytest.mark.parametrize("module", [core_mock, core])
@pytest.mark.parametrize("bad", [[], "", 0, False, "evet", [1], {"mpnn": 1}, {"mpnn": None}, {"baska": True}])
def test_mock_and_real_core_reject_the_same_bad_evidence(module, bad, tmp_path):
    """core_mock.create_job, gerçek çekirdekle AYNI doğrulamaya sahip olmalı (evidence=[] -> hata)."""
    jobs = str(tmp_path)
    with pytest.raises(ValueError):
        module.create_job({**SPEC, "evidence": bad}, jobs)


@pytest.mark.parametrize("module", [core_mock, core])
@pytest.mark.parametrize("ok", [None, {}, {"mpnn": True}, {"mpnn": False}])
def test_mock_and_real_core_accept_the_same_good_evidence(module, ok, tmp_path):
    jid = module.create_job({**SPEC, "evidence": ok}, str(tmp_path))
    assert len(jid) == 32


def test_api_with_mock_core_rejects_empty_list_evidence(client):
    assert client.post("/api/jobs", json={**SPEC, "evidence": []}).status_code == 400


# ---------------------------------------------------------------- POST /api/jobs/<id>/round2
@pytest.fixture
def measured_job(client, done_job):
    assert upload(client, f"/api/jobs/{done_job}/measurements", synthetic_measurements(client, done_job)).status_code == 200
    return done_job


@pytest.mark.parametrize("field", ["n", "max_per_position"])
@pytest.mark.parametrize("bad", INT_BAD + ["null"])
def test_round2_invalid_integers_are_400(client, measured_job, field, bad):
    if field == "max_per_position" and bad == "null":
        pytest.skip("null = varsayılan (sınır yok)")
    assert_400(post_raw(client, f"/api/jobs/{measured_job}/round2", '{"%s": %s}' % (field, bad)))


@pytest.mark.parametrize("bad", ["3.7", "true", "7.5", '"8"', "NaN", "1e999", "0", "501"])
def test_round2_n_is_never_silently_converted(client, measured_job, bad):
    assert_400(post_raw(client, f"/api/jobs/{measured_job}/round2", '{"n": %s}' % bad))
    assert client.get(f"/api/jobs/{measured_job}/round2").status_code == 404           # hiçbir şey yazılmadı


@pytest.mark.parametrize("bad", ["3.7", "true", '"7"', "NaN", "Infinity", "1e999", "null", "[]", "{}", "[1.5]", "[true]", '["1"]', "[NaN]", "[1e999]"])
def test_round2_exclude_positions_must_be_integers(client, measured_job, bad):
    raw = '{"exclude_positions": %s}' % (bad if bad.startswith("[") and bad != "[]" else bad)
    if bad == "[]":
        assert post_raw(client, f"/api/jobs/{measured_job}/round2", raw).status_code == 200
    else:
        assert_400(post_raw(client, f"/api/jobs/{measured_job}/round2", raw))


@pytest.mark.parametrize("field", ["experimental", "exclude_low_plddt"])
@pytest.mark.parametrize("bad", ["1", "0", '"true"', '"evet"', "null", "NaN", "[]", "3.7"])
def test_round2_flags_must_be_booleans(client, measured_job, field, bad):
    assert_400(post_raw(client, f"/api/jobs/{measured_job}/round2", '{"%s": %s}' % (field, bad)))


@pytest.mark.parametrize("bad", ["1", "true", "null", "[]", '"bay"', "NaN"])
def test_round2_invalid_strategy_is_400_even_without_measurements(client, done_job, bad):
    assert_400(post_raw(client, f"/api/jobs/{done_job}/round2", '{"strategy": %s}' % bad))


@pytest.mark.parametrize("raw", ["NaN", '{"n": NaN}', '{"n": Infinity}'])
def test_round2_nonfinite_json_is_400(client, measured_job, raw):
    assert_400(post_raw(client, f"/api/jobs/{measured_job}/round2", raw))


# ---------------------------------------------------------------- POST /api/jobs/<id>/measurements
@pytest.mark.parametrize("bad", NUM_BAD + ["null"])
def test_measurements_json_invalid_value_is_400(client, done_job, bad):
    raw = '{"rows": [{"variant": "WT", "value": 1, "control": "wt"}, {"variant": "A2C", "value": %s}]}' % bad
    assert_400(post_raw(client, f"/api/jobs/{done_job}/measurements", raw))


@pytest.mark.parametrize("bad", NUM_BAD)
def test_measurements_json_invalid_threshold_is_400(client, done_job, bad):
    raw = '{"threshold": %s, "rows": [{"variant": "WT", "value": 1, "control": "wt"}, {"variant": "A2C", "value": 2}]}' % bad
    assert_400(post_raw(client, f"/api/jobs/{done_job}/measurements", raw))


@pytest.mark.parametrize("bad", ["3.7", "NaN", "true", '"1"', "[]", "1e999"])
def test_measurements_json_invalid_replicate_is_400(client, done_job, bad):
    raw = '{"rows": [{"variant": "WT", "value": 1, "control": "wt"}, {"variant": "A2C", "value": 2, "replicate": %s}]}' % bad
    assert_400(post_raw(client, f"/api/jobs/{done_job}/measurements", raw))


@pytest.mark.parametrize("bad", ["1", "0", '"true"', "NaN", "[]"])
def test_measurements_json_include_evidence_must_be_boolean(client, done_job, bad):
    raw = '{"include_evidence": %s, "rows": [{"variant": "WT", "value": 1, "control": "wt"}, {"variant": "A2C", "value": 2}]}' % bad
    assert_400(post_raw(client, f"/api/jobs/{done_job}/measurements", raw))


@pytest.mark.parametrize("bad", ["nan", "NaN", "inf", "-inf", "Infinity", "1e999", "-1e999", "true", "abc", "", "1e400"])
def test_measurements_csv_invalid_values_are_400_with_real_modules(client, done_job, bad):
    """Gerçek ölçüm modülü: inf/Infinity artık reddedilir (önceden 200 dönüyordu)."""
    pytest.importorskip("mcrc_tool.measurements"); pytest.importorskip("mcrc_tool.compare")
    csv = "variant,value,replicate,batch,arm,control\nWT,1,1,b,,wt\nWT,1.1,2,b,,wt\nA2C,%s,1,b,zs_rank,\n" % bad
    assert_400(upload(client, f"/api/jobs/{done_job}/measurements", csv))
    folder = os.path.join(client.application.extensions["mcrc_ctx"].jobs_dir, done_job)
    assert not os.path.exists(os.path.join(folder, "measurements.csv")) and not os.path.exists(os.path.join(folder, "measurements.tmp.csv"))


@pytest.mark.parametrize("bad", ["nan", "inf", "-inf", "1e999", "true", "abc", " ", "-3", "0"])
def test_measurements_csv_form_threshold_invalid_is_400(client, done_job, fake_modules, bad):
    assert_400(upload(client, f"/api/jobs/{done_job}/measurements", "variant,value\nWT,1\nA2C,2\n", threshold=bad))


# ---------------------------------------------------------------- POST /api/plate/analyze (form alanları)
PLATE = "construct,well,time_s,a340\nWT,A1,0,1\nWT,A1,60,0.9\n"


@pytest.mark.parametrize("field", ["window_start", "window_end", "path_cm", "min_r2", "n_boot", "seed"])
@pytest.mark.parametrize("bad", ["nan", "NaN", "inf", "-inf", "Infinity", "1e999", "-1e999", "true", "abc", "3.7e", "1e400"])
def test_plate_analyze_invalid_numbers_are_400(client, fake_modules, field, bad):
    assert_400(upload(client, "/api/plate/analyze", PLATE, filename="p.csv", **{field: bad}))


@pytest.mark.parametrize("field", ["n_boot", "seed"])
@pytest.mark.parametrize("bad", ["3.7", "2000.5"])
def test_plate_analyze_integer_fields_do_not_round(client, fake_modules, field, bad):
    assert_400(upload(client, "/api/plate/analyze", PLATE, filename="p.csv", **{field: bad}))


# ---------------------------------------------------------------- GET sorguları
@pytest.mark.parametrize("name", ["limit", "offset", "max_rank"])
@pytest.mark.parametrize("bad", ["nan", "NaN", "inf", "-inf", "Infinity", "1e999", "true", "abc", "3.7", "1e3", "-1"])
def test_variants_query_integers_invalid_are_400(client, done_job, name, bad):
    assert_400(client.get(f"/api/jobs/{done_job}/variants", query_string={name: bad}))


# ---------------------------------------------------------------- hiçbir uç 500 vermez (genel tarama)
def test_no_endpoint_returns_500_for_nonfinite_json(client, done_job):
    urls = ["/api/jobs", "/api/design/calc", f"/api/jobs/{done_job}/round2", f"/api/jobs/{done_job}/measurements"]
    for url in urls:
        for raw in ["NaN", "Infinity", "-Infinity", "1e999", '{"x": NaN}', '{"x": [Infinity]}', '{"x": 1e999}', '{"n1": NaN}', '{"k": Infinity}']:
            r = post_raw(client, url, raw)
            assert r.status_code < 500, (url, raw, r.get_data(as_text=True)[:200])
            body = r.get_json()
            assert body and "error" in body and "code" in body, (url, raw)
