"""pytest ayarı: `mcrc_tool` paketini proje kökünden içe aktarılabilir yapar."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


# --- yavaş testler (GPU/uzun hesap): varsayılan olarak atlanır; `--runslow` veya MCRC_SLOW=1 ile çalışır ---
import os
import pytest


def pytest_addoption(parser):
    parser.addoption("--runslow", action="store_true", default=False, help="@pytest.mark.slow testlerini de çalıştır (GPU gerekir)")


def pytest_configure(config):
    # tmp_path dizinleri sistem diskine (C:) değil D: altına yazılsın (proje yalnız D: kullanır)
    if not config.option.basetemp:
        config.option.basetemp = ROOT / "tests" / "_work" / "pytest_tmp"
    config.addinivalue_line("markers", "slow: yavaş/GPU gerektiren test; --runslow veya MCRC_SLOW=1 ile çalışır")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--runslow") or os.environ.get("MCRC_SLOW") == "1":
        return
    skip = pytest.mark.skip(reason="yavaş test: --runslow veya MCRC_SLOW=1 ile çalıştırın")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip)
