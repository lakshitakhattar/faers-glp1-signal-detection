"""Rebuild everything from raw FAERS files with one command:  python run_all.py
Use --skip-download to work only with files already in data/ASCII."""
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STEPS = ["01_download.py", "02_load.py", "03_clean.py", "04_signals.py", "05_report.py"]

if __name__ == "__main__":
    steps = STEPS[1:] if "--skip-download" in sys.argv else STEPS
    for s in steps:
        t = time.time()
        print(f"\n=== {s} ===", flush=True)
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / s)], cwd=ROOT)
        if r.returncode != 0:
            sys.exit(f"{s} failed (exit {r.returncode})")
        print(f"--- {s} done in {time.time() - t:.0f}s", flush=True)
    print("\n=== tests ===", flush=True)
    sys.exit(subprocess.run([sys.executable, "-m", "pytest", "-q", "tests"], cwd=ROOT).returncode)
