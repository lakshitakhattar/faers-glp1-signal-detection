"""Phase 2 (literature NLP) end to end:  python run_phase2.py [--retrain] [--refetch]

Needs Phase 1's faers.duckdb (for the FAERS PT vocabulary). Model training on CPU takes about
2 hours; trained models in models/ are reused unless --retrain is given.
For GPU training use notebooks/train_colab.ipynb."""
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
NLP = ROOT / "scripts" / "nlp"


def run(script, *args):
    t = time.time()
    print(f"\n=== {script} {' '.join(args)} ===", flush=True)
    r = subprocess.run([sys.executable, str(NLP / script), *args], cwd=ROOT)
    if r.returncode:
        sys.exit(f"{script} failed (exit {r.returncode})")
    print(f"--- done in {time.time() - t:.0f}s", flush=True)


if __name__ == "__main__":
    run("10_prepare_ade.py")
    run("11_baselines.py")
    for task in ("ner", "cls"):
        if "--retrain" in sys.argv or not (ROOT / "models" / task / "config.json").exists():
            run("12_train.py", "--task", task)
    if "--refetch" in sys.argv or not (ROOT / "data" / "pubmed" / "glp1_abstracts.jsonl").exists():
        run("13_fetch_pubmed.py")
    run("14_extract_pairs.py")
    run("15_normalize_ae.py")
    run("16_summarize.py")
    # Phase 3: triangulation with FAERS signals and US labels, then the memo PDF
    for s in ("17_triangulate.py", "18_memo_pdf.py"):
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / s)], cwd=ROOT)
        if r.returncode:
            sys.exit(r.returncode)
    sys.exit(subprocess.run([sys.executable, "-m", "pytest", "-q", "tests"], cwd=ROOT).returncode)
