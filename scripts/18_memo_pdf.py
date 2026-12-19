"""Export reports/signal_assessment_memo.md to PDF (markdown -> HTML -> headless Chrome/Edge)."""
import re
import shutil
import subprocess
from pathlib import Path

import markdown

ROOT = Path(__file__).resolve().parents[1]
MD = ROOT / "reports" / "signal_assessment_memo.md"
HTML = ROOT / "reports" / "signal_assessment_memo.html"
PDF = ROOT / "reports" / "signal_assessment_memo.pdf"
CSS = """
@page { size: Letter; margin: 0.6in 0.65in; }
body { font-family: "Segoe UI", Arial, sans-serif; font-size: 9.6pt; line-height: 1.38; color: #191919; }
h1 { font-size: 16pt; margin: 0 0 6px; } h2 { font-size: 12pt; margin: 14px 0 4px; border-bottom: 1px solid #ccc; }
h3 { font-size: 10.5pt; margin: 10px 0 4px; } p, ul { margin: 4px 0; }
table { border-collapse: collapse; width: 100%; margin: 6px 0; font-size: 8.6pt; page-break-inside: avoid; }
th, td { border: 1px solid #d0d0d0; padding: 3px 5px; vertical-align: top; text-align: left; }
th { background: #f2f2f2; } img { width: 92%; display: block; margin: 0 auto; page-break-inside: avoid; } hr { border: 0; border-top: 1px solid #ccc; }
code { font-size: 8.6pt; }
"""
CANDIDATES = [r"C:\Program Files\Google\Chrome\Application\chrome.exe",
              r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
              "chrome", "google-chrome", "chromium", "msedge"]


def loosen_lists(text):
    """Python-Markdown needs a blank line before a list; GitHub does not. Add one."""
    out, prev = [], ""
    for line in text.splitlines():
        is_item = bool(re.match(r"\s*(?:[-*]|\d+\.)\s", line))
        prev_item = bool(re.match(r"\s*(?:[-*]|\d+\.)\s", prev)) or prev.startswith("  ")
        if is_item and prev.strip() and not prev_item:
            out.append("")
        out.append(line)
        prev = line
    return "\n".join(out)


def main():
    body = markdown.markdown(loosen_lists(MD.read_text(encoding="utf-8")), extensions=["tables"])
    HTML.write_text(f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{CSS}</style>"
                    f"</head><body>{body}</body></html>", encoding="utf-8")
    exe = next((c for c in CANDIDATES if Path(c).exists() or shutil.which(c)), None)
    if exe is None:
        print("No Chrome/Edge found; open", HTML, "and print to PDF.")
        return
    subprocess.run([exe, "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={PDF}", HTML.as_uri()], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=120)
    print("wrote", PDF)


if __name__ == "__main__":
    main()
