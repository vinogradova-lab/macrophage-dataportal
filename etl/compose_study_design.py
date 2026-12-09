"""Re-lay manuscript Fig. 1a as one wide row for the portal banner.

    donor and PBMCs -> monocytes -> macrophages -> eight conditions -> assays

Every cell, agonist box, label and assay pill is clipped unchanged from the figure's Illustrator
file, which opens as a vector PDF. Only the connecting lines, arrows and the brace are redrawn,
because the original connects the pieces top to bottom.

Writes
    site/assets/study_design.png   the schematic
    site/data/study_design.js      STUDY_DESIGN = {W, H, zones}: one polygon per condition, in
                                   schematic points, which app.js turns into the clickable zones
    site/assets/favicon.png        the TLR7 macrophage on a transparent background, for the browser tab
    site/assets/apple-touch-icon.png   the same cell on white, for a phone's home screen

Run with a Python that has PyMuPDF (the macrophage-2026 conda env does not):
    python3 etl/compose_study_design.py [path/to/Figure 1.ai] [pixels per point, default 5]

Source coordinates below are points on the Illustrator artboard (468 x 493 pt). If panel a is
edited in Illustrator, re-check them: render the panel with a grid and read the positions off.
"""
import json
import sys
from pathlib import Path

import pymupdf

REPO = Path(__file__).resolve().parents[1]
DEFAULT_SOURCE = Path(
    "/Users/henrysanford/Dropbox @RU Dropbox/Vinogradova Laboratory/Macrophage project/Manuscript 1/"
    "02_Figures/6-figure format_EV/Figure 1_RNAseq, TMT-exp/Figure 1_20260922.ai"
)
OUT_PNG = REPO / "site/assets/study_design.png"
OUT_JS = REPO / "site/data/study_design.js"
OUT_ICON = REPO / "site/assets/favicon.png"
OUT_TOUCH = REPO / "site/assets/apple-touch-icon.png"

W, H = 501.5, 68.0          # canvas, in points
INK = (0.137, 0.122, 0.125)  # the figure's line colour
LW = 0.4                     # redrawn line width, matched by eye to the figure's connectors
CY = 31.0                    # centre line of the donor -> monocyte -> macrophage chain


# The TLR7 macrophage in panel a: a square around the cell, between the arrow above it and its label below.
# The square's top corners catch the edges of the two neighbouring agonist boxes, which are blanked.
ICON_CELL = pymupdf.Rect(107.9, 89.3, 131.1, 112.5)
ICON_BOX_CORNERS = [pymupdf.Rect(107.9, 89.3, 109.9, 90.8), pymupdf.Rect(129.2, 89.3, 131.1, 90.8)]


def icons(src) -> None:
    """Browser-tab icon (96 px, transparent) and home-screen icon (180 px, white, with a margin)."""
    def render(side, margin, alpha):
        # the cell on a page of its own, so the picture is exactly `side` pixels whatever the clip rounds to
        doc = pymupdf.open()
        page = doc.new_page(width=ICON_CELL.width + 2 * margin, height=ICON_CELL.height + 2 * margin)
        page.show_pdf_page(pymupdf.Rect(margin, margin, margin + ICON_CELL.width, margin + ICON_CELL.height), src, 0, clip=ICON_CELL)
        k = side / page.rect.width
        pm = page.get_pixmap(matrix=pymupdf.Matrix(k, k), alpha=alpha)
        assert (pm.width, pm.height) == (side, side), (pm.width, pm.height)
        for r in ICON_BOX_CORNERS:
            shift = (margin - ICON_CELL.x0, margin - ICON_CELL.y0)
            # set_rect, not clear_with: clear_with leaves the alpha channel opaque
            pm.set_rect((pymupdf.Rect(r.x0 + shift[0], r.y0 + shift[1], r.x1 + shift[0], r.y1 + shift[1]) * pymupdf.Matrix(k, k)).irect,
                        (0, 0, 0, 0) if alpha else (255, 255, 255))
        return pm

    render(96, 0, True).save(OUT_ICON)
    render(180, ICON_CELL.width * 0.11, False).save(OUT_TOUCH)
    print(f"{OUT_ICON.relative_to(REPO)} ({OUT_ICON.stat().st_size / 1e3:.0f} kB), {OUT_TOUCH.relative_to(REPO)} ({OUT_TOUCH.stat().st_size / 1e3:.0f} kB)")


def main(source: Path, scale: float) -> None:
    src = pymupdf.open(source, filetype="pdf")
    doc = pymupdf.open()
    page = doc.new_page(width=W, height=H)

    def put(x, y, sx0, sy0, sx1, sy1):
        """Place the source rectangle (sx0, sy0, sx1, sy1) with its top-left corner at (x, y)."""
        page.show_pdf_page(pymupdf.Rect(x, y, x + sx1 - sx0, y + sy1 - sy0), src, 0, clip=pymupdf.Rect(sx0, sy0, sx1, sy1))

    def centered(cx, y, sx0, sy0, sx1, sy1):
        put(cx - (sx1 - sx0) / 2, y, sx0, sy0, sx1, sy1)

    def line(pts, arrow=False):
        sh = page.new_shape()
        sh.draw_polyline(pts)
        sh.finish(color=INK, width=LW, closePath=False, lineJoin=0)
        sh.commit()
        if arrow:  # filled head at the end of a rightward segment
            x, y = pts[-1]
            sh = page.new_shape()
            sh.draw_polyline([(x + 0.2, y), (x - 2.7, y - 1.05), (x - 2.7, y + 1.05)])
            sh.finish(color=None, fill=INK, closePath=True)
            sh.commit()

    # donor and PBMCs with their label, as one piece; the circle's centre lands at (44.0, CY)
    put(0.5, CY - 20.5, 21.0, 8.5, 84.25, 61.5)
    page.draw_rect(pymupdf.Rect(63.5, CY - 4.9, 64.3, CY - 2.7), color=None, fill=(1, 1, 1))  # stub of the original curved arrow
    line([(65.2, CY), (74.2, CY)], arrow=True)

    # monocytes, then M-CSF, then macrophages; each label sits under its cell
    mono = 87.5
    centered(mono, CY - 11.75, 95.4, 4.5, 119.0, 28.1)
    centered(mono, CY + 13.2, 121.4, 10.4, 154.0, 21.2)
    line([(mono + 13.0, CY), (mono + 32.5, CY)], arrow=True)
    centered(mono + 22.6, CY - 11.6, 110.4, 27.0, 128.6, 37.3)   # "mCSF" above the arrow
    mac = mono + 45.5
    centered(mac, CY - 11.75, 95.4, 37.6, 119.0, 61.35)
    centered(mac, CY + 13.2, 121.4, 43.7, 161.5, 54.7)

    # the eight conditions, as one piece with the horizontal line that feeds them on top
    sx0, sy0, sx1, sy1 = 4.8, 67.2, 209.7, 130.15
    dx = mac + 22.5 - sx0      # source -> canvas offsets of this block
    dy = 3.0 - sy0
    put(sx0 + dx, sy0 + dy, sx0, sy0, sx1, sy1)
    feed_y, riser_x = 67.4 + dy, mac + 18.5
    line([(mac + 12.6, CY), (riser_x, CY), (riser_x, feed_y), (20.3 + dx, feed_y)])

    # brace and arrow to the assays
    bx, top, bottom, mid, r = sx1 + dx + 2.0, 6.0, 64.5, 35.0, 2.6
    sh = page.new_shape()
    sh.draw_curve((bx, top), (bx + r, top), (bx + r, top + r))
    sh.draw_line((bx + r, top + r), (bx + r, mid - r))
    sh.draw_curve((bx + r, mid - r), (bx + r, mid), (bx + 2 * r, mid))
    sh.draw_curve((bx + 2 * r, mid), (bx + r, mid), (bx + r, mid + r))
    sh.draw_line((bx + r, mid + r), (bx + r, bottom - r))
    sh.draw_curve((bx + r, bottom - r), (bx + r, bottom), (bx, bottom))
    sh.finish(color=INK, width=LW, closePath=False)
    sh.commit()
    line([(bx + 2 * r, mid), (bx + 2 * r + 5.5, mid)], arrow=True)

    # assays: three run on every condition; two on M0 and TLR4 only
    ax, pill_h, gap = bx + 2 * r + 8.0, 9.7, 2.9
    y0 = mid - (3 * pill_h + 2 * gap) / 2
    for k, (a, b) in enumerate([(17.0, 74.8), (77.6, 141.9), (144.6, 197.2)]):
        put(ax, y0 + k * (pill_h + gap), a, 142.0, b, 151.7)
    ax2 = ax + 64.3 + 4.5
    put(ax2 + 1.0, y0 - 0.3, 38.2, 153.5, 75.7, 163.3)            # "M0 and TLR4"
    for k, (a, b) in enumerate([(76.6, 132.4), (135.1, 175.7)], 1):
        put(ax2, y0 + k * (pill_h + gap), a, 153.1, b, 162.9)

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    page.get_pixmap(matrix=pymupdf.Matrix(scale, scale), alpha=False).save(OUT_PNG)

    # Clickable zones: the agonist box on top of the column over the cell and its label. The two rows of
    # conditions are staggered, so each zone is a polygon that stays clear of its neighbours.
    centres = {"M0": 20.25, "TLR1-2": 44.65, "TLR3": 69.95, "TLR4": 94.75, "TLR7": 119.55, "TLR8": 144.4, "TLR9": 169.25, "STING": 194.05}
    zones = {}
    for k, (cond, x) in enumerate(centres.items()):
        x += dx
        if k % 2 == 0:  # upper row: box, then a narrow stem past the lower row's boxes, then the cell
            y = [v + dy for v in (69.2, 79.0, 91.2, 120.6)]
            pts = [(x - 15.2, y[0]), (x + 15.2, y[0]), (x + 15.2, y[1]), (x + 9, y[1]), (x + 9, y[2]), (x + 12.2, y[2]),
                   (x + 12.2, y[3]), (x - 12.2, y[3]), (x - 12.2, y[2]), (x - 9, y[2]), (x - 9, y[1]), (x - 15.2, y[1])]
        else:           # lower row: box, then the cell
            y = [v + dy for v in (81.2, 91.0, 130.2)]
            pts = [(x - 15.2, y[0]), (x + 15.2, y[0]), (x + 15.2, y[1]), (x + 12.2, y[1]), (x + 12.2, y[2]),
                   (x - 12.2, y[2]), (x - 12.2, y[1]), (x - 15.2, y[1])]
        zones[cond] = [[round(px, 2), round(py, 2)] for px, py in pts]
    OUT_JS.parent.mkdir(parents=True, exist_ok=True)
    OUT_JS.write_text("// Generated by etl/compose_study_design.py. Do not edit.\n"
                      "const STUDY_DESIGN = " + json.dumps({"W": W, "H": H, "zones": zones}) + ";\n")
    print(f"{OUT_PNG.relative_to(REPO)} ({OUT_PNG.stat().st_size / 1e3:.0f} kB), {OUT_JS.relative_to(REPO)}")
    icons(src)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_SOURCE, float(sys.argv[2]) if len(sys.argv) > 2 else 5)
