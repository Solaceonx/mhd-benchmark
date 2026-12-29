"""Check the paper and site plots with Poppler's pdffonts."""
from pathlib import Path
import re
import subprocess

root = Path(__file__).resolve().parents[1]
paper = set()
for stem in ("main", "supplement"):
    source = (root / f"manuscript/{stem}.tex").read_text()
    paper.update(re.findall(r"\\includegraphics(?:\[.*?\])?\{([^}]+\.pdf)\}", source))
assert paper, "No manuscript plots found"
site = root / "progress/media/main-figures"
for name in sorted(paper | {p.name for p in site.glob("*.pdf")}):
    pdf = root / "paper_figures" / name
    if name in paper:
        assert pdf.read_bytes() == (site / name).read_bytes(), f"Stale website plot {name}"
    fonts = subprocess.check_output(["pdffonts", str(site / name)], text=True)
    assert "STIXGeneral" in fonts and "DejaVuSans" not in fonts, (name, fonts)
print(f"Verified {len(paper)} manuscript plots and {len(list(site.glob('*.pdf')))} website PDFs.")
