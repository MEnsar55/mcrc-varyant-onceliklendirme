"""Arayüzü başlatır: http://127.0.0.1:5000

Kullanım:
    python run_ui.py            # gerçek çekirdek (mcrc_tool.core)
    python run_ui.py --mock     # SAHTE VERİ üreten core_mock (arayüz denemesi için)

İş dizini: D:\\ISEF2\\mcrc_tool\\jobs (--jobs-dir ile değiştirilebilir).
Sunucu yalnız yerel makineye (127.0.0.1) bağlanır; dış ağa açılmaz.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from mcrc_tool.api import create_app  # noqa: E402

DEFAULT_JOBS_DIR = os.path.join(HERE, "jobs")


def build_app(use_mock=False, jobs_dir=DEFAULT_JOBS_DIR):
    """Flask uygulamasını döndürür (use_mock=True ise sahte çekirdekle)."""
    core = None
    if use_mock:
        from mcrc_tool import core_mock
        core = core_mock
    return create_app(jobs_dir, core=core)


def main():
    parser = argparse.ArgumentParser(description="mcrc_tool arayüzü")
    parser.add_argument("--mock", action="store_true", help="sahte veri üreten çekirdeği kullan")
    parser.add_argument("--port", type=int, default=5000)
    parser.add_argument("--jobs-dir", default=DEFAULT_JOBS_DIR)
    args = parser.parse_args()
    app = build_app(use_mock=args.mock, jobs_dir=args.jobs_dir)
    if args.mock:
        print("UYARI: --mock açık; üretilen her şey SAHTE VERİDİR.")
    print(f"Arayüz: http://127.0.0.1:{args.port}   (durdurmak için Ctrl+C)")
    app.run(host="127.0.0.1", port=args.port, debug=False, threaded=True)


if __name__ == "__main__":
    main()
