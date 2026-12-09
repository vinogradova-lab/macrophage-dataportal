"""Inline site/ into one self-contained HTML file, for sharing by email or opening from Downloads.
The download files are not included; the Bulk download table says so in that copy.

    python3 scripts/build_single_file.py [output path, default dist/macrophage_portal.html]
"""
import base64
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SITE = REPO / "site"


def main(out: Path) -> None:
    html = (SITE / "index.html").read_text()

    def css(m):
        return "<style>\n" + (SITE / m.group(1)).read_text() + "</style>"

    def js(m):
        # a literal "</script>" inside the data would end the block early
        return "<script>\n" + (SITE / m.group(1)).read_text().replace("</script>", "<\\/script>") + "</script>"

    def img(m):
        data = base64.b64encode((SITE / m.group(1)).read_bytes()).decode()
        return f'src="data:image/png;base64,{data}"'

    html = re.sub(r'<link rel="stylesheet" href="([^"]+)">', css, html)
    html = re.sub(r'<script src="([^"]+)"></script>', js, html)
    html = re.sub(r'src="(assets/[^"]+\.png)"', img, html)
    # the tab icon travels with the file; the home-screen icon is for the hosted site only
    html = re.sub(r'(<link rel="icon"[^>]*) href="(assets/[^"]+\.png)"',
                  lambda m: m.group(1) + ' href="data:image/png;base64,' + base64.b64encode((SITE / m.group(2)).read_bytes()).decode() + '"', html)
    html = re.sub(r'<link rel="apple-touch-icon"[^>]*>\n', '', html)
    # one file cannot carry site/downloads/, so the page shows where the files are instead of dead links
    assert "<body>" in html
    html = html.replace("<body>", "<body data-single-file>", 1)
    assert 'src="assets/' not in html and 'href="assets/' not in html and "<script src=" not in html, "something was not inlined"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html)
    print(f"{out} ({out.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main(Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 else REPO / "dist/macrophage_portal.html")
