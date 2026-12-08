"""Sürüm tutarlılığı: __version__ = "0.2.1"; /api/capabilities, SEAL.json tool_version, README/SPEC/README_TASARIM aynı sürümü söyler."""
import json
import os
import re

import pytest

import mcrc_tool
from mcrc_tool import api, core_mock, seal
from test_api import client, done_job, jobs_dir  # noqa: F401

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPECTED = "0.2.1"


def read(*parts):
    return open(os.path.join(ROOT, *parts), encoding="utf-8").read()


def test_version_constant():
    assert mcrc_tool.__version__ == EXPECTED
    assert re.fullmatch(r"\d+\.\d+\.\d+", mcrc_tool.__version__)


def test_capabilities_reports_the_same_version(client):
    assert client.get("/api/capabilities").get_json()["version"] == EXPECTED


def test_real_seal_writes_tool_version(tmp_path):
    for name in seal.SEALED_FILES:
        (tmp_path / name).write_text("x", encoding="utf-8")
    s = seal.seal_dir(str(tmp_path))
    assert s["tool_version"] == EXPECTED
    assert json.load(open(tmp_path / "SEAL.json", encoding="utf-8"))["tool_version"] == EXPECTED


def test_mock_seal_via_api_carries_the_version(client, done_job):
    s = client.post(f"/api/jobs/{done_job}/seal").get_json()
    assert s["tool_version"] == "mock-" + EXPECTED and s["tool_version"].endswith(EXPECTED)
    assert core_mock.TOOL_VERSION == "mock-" + EXPECTED


@pytest.mark.parametrize("path,head_lines", [(os.path.join("docs", "ARAC_README.md"), 1), ("SPEC.md", 1), (os.path.join("static", "README_TASARIM.md"), 40)])
def test_docs_state_the_current_version(path, head_lines):
    head = "\n".join(read(path).splitlines()[:head_lines])
    assert EXPECTED in head or f"v{EXPECTED}" in head, f"{path}: başlıkta {EXPECTED} yok"


def test_docs_do_not_mention_old_version_strings():
    for path in (os.path.join("docs", "ARAC_README.md"), "SPEC.md", os.path.join("static", "README_TASARIM.md")):
        text = read(path)
        assert "0.1.0" not in text, path
        for m in re.finditer(r"\bv0\.2\b(?!\.)", text):                      # eksik yama sürümü ("v0.2") kalmasın
            pytest.fail(f"{path}: 'v0.2' yerine 'v0.2.0' yazın (konum {m.start()})")


def test_no_control_characters_from_bad_backslash_escapes_in_docs():
    """Önceki sürümde Windows yollarındaki \a, \v, \r kaçışları belgeye kontrol karakteri olarak girmişti."""
    for path in (os.path.join("docs", "ARAC_README.md"), "SPEC.md", os.path.join("static", "README_TASARIM.md")):
        text = read(path)
        bad = [hex(ord(c)) for c in text if ord(c) < 32 and c not in "\n\r\t"]
        assert not bad, f"{path}: kontrol karakteri {bad}"
