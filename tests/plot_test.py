"""Check that the plots show the published numbers, stay legible, and zoom as they should, in headless Chrome.

    python3 tests/plot_test.py            # everything
    python3 tests/plot_test.py accuracy   # or: legibility, zoom

Accuracy reads values back off the drawn page, as a reader would: the pixel position of every bar, whisker and
point is converted with the axis's own tick labels and grid lines, and compared with the CSVs in site/downloads/,
which are written straight from the parquet. Nothing in that path goes through the data bundle or the chart code.
"""
import csv
import math
import os
import re
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

from browser import Browser

REPO = Path(__file__).resolve().parents[1]
CSVS = REPO / "site/downloads"
COND = ["TLR1-2", "TLR3", "TLR4", "TLR7", "TLR8", "TLR9", "STING"]
COLS = {"TLR1-2": "#EC2427", "TLR3": "#F58420", "TLR4": "#FFCC31", "TLR7": "#4869B2", "TLR8": "#5CBED7", "TLR9": "#237D41", "STING": "#742D16"}
UP, DOWN, SAME, NS, EXPR = "#EE6363", "#5CACEE", "#D3D3D3", "#E0E0E0", "#54A868"
P05, CUT = -math.log10(0.05), math.log2(1.5)
CARD = {"wp": "#charts .card:nth-child(1) .plot", "rna": "#charts .card:nth-child(2) .plot", "rc": "#charts .card:nth-child(3) .plot", "ph": "#charts .card:nth-child(4) .plot"}
VOL, CROSS = "#vol-body", "#cross-body"
# missing modalities, many sites, many changed cysteines, examples on the page
PROTEINS = ["STAT4", "NFKB2", "MX1", "TBCK", "IRF7", "C12orf4", "AHNAK", "MCM3AP", "PFKFB3"]

fails, count = [], Counter()


def check(name, ok, detail=""):
    count["checks"] += 1
    if not ok:
        fails.append(f"{name}{': ' + str(detail) if detail != '' else ''}")


# ------------------------------------------------------------------ the published numbers
def num(s):
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def rows(name):
    with open(CSVS / name, newline="") as f:
        yield from csv.DictReader(f)


class Published:
    """The CSVs, keyed as the page keys them; a later row replaces an earlier one, as in etl/build_bundle.py."""

    def __init__(self):
        self.wp, self.wp_rep, self.rna, self.rna_rep = {}, defaultdict(list), {}, defaultdict(list)
        self.rc, self.rc_wp, self.ph, self.ph_rep = {}, {}, {}, defaultdict(list)
        self.sym = {}
        for r in rows("whole_proteome.csv"):
            self.sym[r["uniprot"]] = r["protein"]
            self.wp[r["protein"], r["condition"]] = (num(r["log2_fc"]), num(r["neg_log10_p"]), r["regulation"])
        for r in rows("whole_proteome_replicates.csv"):
            self.wp_rep[r["protein"], r["condition"]].append(num(r["log2_fc"]))
        self.proteins = {p for p, _ in self.wp}
        # points come from the gene their bar comes from; with no bar, from the symbol's gene in the other conditions
        gene_at, gene_of, reps = {}, {}, defaultdict(list)
        for r in rows("rna.csv"):
            if r["gene_symbol"] in self.proteins:
                gene_at[r["gene_symbol"], r["condition"]] = gene_of[r["gene_symbol"]] = r["gene_id"]
                padj = num(r["padj"])
                self.rna[r["gene_symbol"], r["condition"]] = (num(r["log2_fc"]), num(r["lfc_se"]), None if padj is None else -math.log10(max(padj, 1e-300)))
        for r in rows("rna_replicates.csv"):
            reps[r["gene_id"], r["condition"]].append(num(r["log2_fc"]))
        for s, e in gene_of.items():
            for c in COND:
                self.rna_rep[s, c] = reps[gene_at.get((s, c), e), c]
        # symbols with a stimulus DESeq2 gives no estimate for, and symbols with two genes
        self.rna_gaps = sorted(s for s in gene_of if 0 < sum((s, c) in gene_at for c in COND) < 7)
        self.two_genes = sorted(s for s in gene_of if len({gene_at.get((s, c), gene_of[s]) for c in COND}) > 1)
        for r in rows("reactivity.csv"):
            self.rc[r["protein"], r["condition"], r["residue"]] = (num(r["rc_log2_fc"]), r["direction"])
            if num(r["protein_log2_fc"]) is not None:
                self.rc_wp[r["protein"], r["condition"]] = num(r["protein_log2_fc"])
        for r in rows("phospho.csv"):
            self.ph[r["protein"], r["residue"]] = (num(r["log2_fc"]), num(r["neg_log10_p"]), r["regulation"])
        for r in rows("phospho_replicates.csv"):
            self.ph_rep[r["protein"], r["residue"]].append(num(r["log2_fc"]))


# ------------------------------------------------------------------ reading a drawn plot
READER = r"""
window.settle = async () => { for (let k = 0; k < 3; k++) { await Promise.all($$('.js-plotly-plot').map((e) => e._ready)); await new Promise((r) => setTimeout(r, 15)); } };
window.read = (sel) => {
  const el = document.querySelector(sel), at = (n) => { const r = n.getBoundingClientRect(); return { x: (r.left + r.right) / 2, y: (r.top + r.bottom) / 2, l: r.left, r: r.right, t: r.top, b: r.bottom }; };
  const hex = (c) => { const m = c.match(/[\d.]+/g).map(Number); return '#' + m.slice(0, 3).map((v) => v.toString(16).padStart(2, '0')).join('').toUpperCase(); };
  // the geometry of a shape without its outline
  const geo = (n) => { const b = n.getBBox(), m = n.getScreenCTM(); return { l: b.x * m.a + m.e, r: (b.x + b.width) * m.a + m.e, t: b.y * m.d + m.f, b: (b.y + b.height) * m.d + m.f }; };
  const value = (t) => parseFloat(t.replace('−', '-'));
  // [pixel, value] of each grid line, from the tick label beside it
  const scale = (a) => {
    const grid = $$(`.${a}grid`, el).map((n) => geo(n)).map((g) => (a === 'x' ? g.l : g.t));
    return $$(`.${a}tick text`, el).map((t) => { const c = at(t)[a], p = grid.find((q) => Math.abs(q - c) < 4); return p === undefined ? null : [p, value(t.textContent)]; }).filter(Boolean);
  };
  const panel = at($('.nsewdrag', el));
  const pts = $$('.scatterlayer path.point', el).map((n) => { const m = n.getScreenCTM(), s = getComputedStyle(n), d = n.__data__, g = geo(n);
    return { x: m.e, y: m.f, w: g.r - g.l, fill: hex(s.fill), trace: d.trace ? d.trace.name : n.closest('.trace').__data__[0].trace.name, i: d.i }; });
  return { xs: scale('x'), ys: scale('y'), panel, pts,
    cats: $$('.xtick text', el).map((t) => [at(t).x, t.textContent]),
    // a class with no bars has an empty one, for its legend entry
    bars: $$('.barlayer .point path', el).map((n) => Object.assign(geo(n), { fill: hex(getComputedStyle(n).fill) })).filter((r) => r.r - r.l > 1),
    errs: $$('.errorbar path.yerror', el).map((n) => geo(n)),
    hlines: $$('.shapelayer path', el).map((n) => geo(n)),
    notes: $$('.annotation', el).filter((n) => $('rect.bg', n)).map((n) => Object.assign(at(n), { text: n.textContent, bg: hex(getComputedStyle($('rect.bg', n)).fill) })) };
};
window.tipOf = (sel, trace, i) => document.querySelector(sel).data.find((t) => t.name === trace).hovertext[i];
"""


class Page:
    def __init__(self, b):
        self.b = b

    def open(self):
        self.b.open(REPO / "site/index.html")
        self.b.js(READER)
        self.b.js("settle()")

    def show(self, sym):
        self.b.js(f"(async () => {{ showProtein('{sym}'); await settle(); }})()")

    def plots(self, cond, ds):
        self.b.js(f"(async () => {{ setDataset('{ds}'); pickStimulus('{cond}'); await settle(); }})()")

    def read(self, sel):
        return self.b.js(f"read('{sel}')")

    def has(self, sel):
        return self.b.js(f"!!document.querySelector('{sel} .main-svg')")


def line(pairs):
    """Pixel -> value, from the two outermost ticks; every other tick must agree with them."""
    (p0, v0), (p1, v1) = pairs[0], pairs[-1]
    k = (v1 - v0) / (p1 - p0)
    for p, v in pairs:
        check("ticks are evenly placed", abs(v0 + (p - p0) * k - v) <= abs(k) * 1.01, (p, v))
    return (lambda px: v0 + (px - p0) * k), abs(k)


def column(d, x):
    return min(d["cats"], key=lambda c: abs(c[0] - x))


def same(name, got, want, tol):
    """The same numbers, in any order."""
    got, want = sorted(got), sorted(want)
    check(name + " count", len(got) == len(want), f"{len(got)} drawn, {len(want)} published")
    bad = [(round(g, 3), w) for g, w in zip(got, want) if abs(g - w) > tol]
    check(name, not bad, bad[:3])
    count["values"] += len(want)


def sem(v):
    m = sum(v) / len(v)
    return math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1) / len(v)) if len(v) > 1 else None


# ------------------------------------------------------------------ accuracy
def check_bars(d, name, want, colors, order=None):
    """want: {column label: (value, half whisker or None, [replicates])}"""
    Y, unit = line(d["ys"])
    tol = unit + 0.006   # one pixel, plus the bundle's rounding to 0.01
    if order is None:
        bar = {column(d, (b["l"] + b["r"]) / 2)[1]: b for b in d["bars"]}
        err = {column(d, (e["l"] + e["r"]) / 2)[1]: e for e in d["errs"]}
        pts = defaultdict(list)
        for p in d["pts"]:
            pts[column(d, p["x"])[1]].append(p)
    else:   # too many columns to label: by position, left to right
        step = (d["panel"]["r"] - d["panel"]["l"]) / len(order)
        col = lambda x: order[min(len(order) - 1, max(0, int((x - d["panel"]["l"]) / step)))]
        bar, err = {col((b["l"] + b["r"]) / 2): b for b in d["bars"]}, {col((e["l"] + e["r"]) / 2): e for e in d["errs"]}
        pts = defaultdict(list)
        for p in d["pts"]:
            pts[col(p["x"])].append(p)
    zero = min((h for h in d["hlines"]), key=lambda h: abs(Y(h["t"])))["t"]
    check(name + " zero line", abs(Y(zero)) <= tol, Y(zero))
    for c, (v, half, reps) in want.items():
        b = bar.get(c)
        check(f"{name} {c} bar is drawn", (b is not None) == (v is not None))
        if b and v is not None:
            top, bottom = Y(b["t"]), Y(b["b"])
            end, base = (top, bottom) if v >= 0 else (bottom, top)
            check(f"{name} {c} bar height", abs(end - v) <= tol and abs(base) <= tol, (end, v))
            check(f"{name} {c} bar colour", b["fill"] == colors[c].upper(), b["fill"])
            count["values"] += 1
            if half is not None:
                e = err.get(c)
                check(f"{name} {c} whisker", e is not None and abs(Y(e["t"]) - v - half) <= 2 * tol and abs(v - Y(e["b"]) - half) <= 2 * tol, (e and (Y(e["t"]), Y(e["b"])), v, half))
        if reps is not None:
            same(f"{name} {c} points", [Y(p["y"]) for p in pts[c]], [r for r in reps if r is not None], tol)
        check(f"{name} {c} point colours", all(p["fill"] == colors[c].upper() for p in pts[c]))
        if b:
            check(f"{name} {c} points are over their bar", all(b["l"] - 1 <= p["x"] <= b["r"] + 1 for p in pts[c]))


def check_protein(page, pub, sym):
    count["proteins"] += 1
    for kind in CARD:
        has = {"wp": sym in pub.proteins, "rna": any(pub.rna.get((sym, c), (None,))[0] is not None for c in COND), "rc": any(k[0] == sym for k in pub.rc_keys.get(sym, [])), "ph": bool(pub.ph_keys.get(sym, []))}[kind]
        check(f"{sym} {kind} panel is present", page.has(CARD[kind]) == has)
        if not has or not page.has(CARD[kind]):
            continue
        d = page.read(CARD[kind])
        if kind == "wp":
            want = {}
            for c in COND:
                reps = [r for r in pub.wp_rep[sym, c] if r is not None]
                want[c] = (pub.wp.get((sym, c), (None,))[0], sem(reps) if len(reps) > 1 else None, reps)
            check_bars(d, f"{sym} proteome", want, COLS)
        elif kind == "rna":
            want = {c: (*pub.rna.get((sym, c), (None, None))[:2], pub.rna_rep[sym, c]) for c in COND}
            check_bars(d, f"{sym} RNA", want, COLS)
        elif kind == "rc":
            Y, unit = line(d["ys"])
            seen = defaultdict(list)
            for p in d["pts"]:
                seen[column(d, p["x"])[1], p["fill"]].append(Y(p["y"]))
                check(f"{sym} reactivity has no jitter", abs(column(d, p["x"])[0] - p["x"]) < 1.5)
            for c in [c for c in COND if c != "TLR9"]:
                sites = [pub.rc[k] for k in pub.rc_keys.get(sym, []) if k[1] == c]
                for way, fill in (("Higher", UP), ("Lower", DOWN), ("unchanged", SAME)):
                    same(f"{sym} reactivity {c} {way}", seen[c, fill], [v for v, w in sites if v is not None and (w if w in ("Higher", "Lower") else "unchanged") == way], unit + 0.006)
                wp = pub.rc_wp.get((sym, c))
                # a triangle's anchor is its centre
                same(f"{sym} reactivity {c} expression", seen[c, EXPR], [] if wp is None else [wp], unit + 0.006)
        else:
            sites = sorted(pub.ph_keys.get(sym, []), key=lambda r: int("".join(ch if ch.isdigit() else " " for ch in r).split()[0]))
            want, colors = {}, {}
            for r in sites:
                v, p, _ = pub.ph[sym, r]
                reps = [x for x in pub.ph_rep[sym, r] if x is not None]
                want[r] = (v, sem(reps) if len(reps) > 1 else None, reps)
                # the page calls a site from values rounded to 0.01
                sig = v is not None and p is not None and round(p, 2) > P05 and abs(round(v, 2)) >= 1
                colors[r] = (UP if v > 0 else DOWN) if sig else SAME
            pos = [int("".join(ch if ch.isdigit() else " " for ch in r).split()[0]) for r in sites]
            if len(set(pos)) == len(pos):
                check_bars(d, f"{sym} phospho", want, colors, sites)
                labels = [c[1] for c in d["cats"]]
                full = [r if len(r) <= 14 else r[:13] + "…" for r in sites]
                step = (d["panel"]["r"] - d["panel"]["l"]) / len(sites)
                check(f"{sym} site names sit under their site", all(full[int((x - d["panel"]["l"]) / step)] == t for x, t in d["cats"]), labels[:5])


def check_dataset_plots(page, pub, cond, ds):
    """Every point of the volcano and of the RNA-vs-protein plot, against the CSVs."""
    page.plots(cond, ds)
    d = page.read(VOL)
    X, ux = line(d["xs"])
    Y, uy = line(d["ys"])
    src = {p: ((*pub.wp[p, cond][:2], pub.wp[p, cond][2]) if ds == "wp" else (pub.rna[p, cond][0], pub.rna[p, cond][2], "")) for p in pub.proteins if (p, cond) in (pub.wp if ds == "wp" else pub.rna)}
    src = {p: v for p, v in src.items() if v[0] is not None and v[1] is not None}
    names = page.b.js(f"Object.fromEntries(document.querySelector('{VOL}').data.map((t) => [t.name, t.hovertext.map((h) => h.match(/<b>(.*?)<\\/b>/)[1])]))")
    check(f"{ds} {cond} volcano draws every {ds} value", len(d["pts"]) == len(src), (len(d["pts"]), len(src)))
    # the RNA axes stop short of a few genes, which are drawn at the limit
    top = max(Y(p["y"]) for p in d["pts"])
    side = max(abs(X(p["x"])) for p in d["pts"])
    if ds == "wp":
        check(f"{cond} proteome volcano is not cut", abs(top - max(v[1] for v in src.values())) < uy + 0.01 and abs(side - max(abs(v[0]) for v in src.values())) < ux + 0.01)
    bad, up, down = [], 0, 0
    for p in d["pts"]:
        s = names[p["trace"]][p["i"]]
        x, y, reg = src[s]
        if ds == "wp":
            cls = {"Significant Up": UP, "Significant Down": DOWN}.get(reg, NS)
        else:
            cls = NS if round(y, 2) <= P05 or abs(round(x, 2)) < 1 else UP if x > 0 else DOWN
        up, down = up + (cls == UP), down + (cls == DOWN)
        wx, wy = (x, y) if ds == "wp" else (max(-side, min(side, x)), min(top, y))
        if abs(X(p["x"]) - wx) > ux + 0.006 or abs(Y(p["y"]) - wy) > uy + 0.006 or p["fill"] != cls:
            bad.append((s, round(X(p["x"]), 2), round(wx, 2), round(Y(p["y"]), 2), round(wy, 2), p["fill"], cls))
    check(f"{ds} {cond} volcano points", not bad, (len(bad), bad[:3]))
    count["values"] += 2 * len(d["pts"])
    check(f"{ds} {cond} volcano counts", {(n["text"], n["bg"]) for n in d["notes"]} == {(str(down), DOWN), (str(up), UP)}, ([(n["text"], n["bg"]) for n in d["notes"]], down, up))
    cut = CUT if ds == "wp" else 1
    vl = sorted(X(h["l"]) for h in d["hlines"] if h["r"] - h["l"] < 1)
    hl = [Y(h["t"]) for h in d["hlines"] if h["b"] - h["t"] < 1]
    check(f"{ds} {cond} cutoff lines", len(vl) == 2 and abs(vl[0] + cut) <= ux and abs(vl[1] - cut) <= ux and len(hl) == 1 and abs(hl[0] - P05) <= uy, (vl, hl))
    if ds == "rna":
        return
    # RNA vs protein
    d = page.read(CROSS)
    X, ux = line(d["xs"])
    Y, uy = line(d["ys"])
    both = {p: (pub.wp[p, cond][0], pub.rna[p, cond][0]) for p in pub.proteins if pub.wp.get((p, cond), (None,))[0] is not None and pub.rna.get((p, cond), (None,))[0] is not None}
    names = page.b.js(f"Object.fromEntries(document.querySelector('{CROSS}').data.map((t) => [t.name, t.hovertext.map((h) => h.match(/<b>(.*?)<\\/b>/)[1])]))")
    check(f"{cond} RNA vs protein draws every gene", len(d["pts"]) == len(both), (len(d["pts"]), len(both)))
    LIGHT, DARK, TEAL, VIOLET, YELLOW = "#D3D3D3", "#666666", "#21918C", "#440154", "#BADE28"
    bad, tally = [], Counter()
    for p in d["pts"]:
        w, r = both[names[p["trace"]][p["i"]]]
        rw, rr = round(w, 2), round(r, 2)
        aw, ar = abs(rw), abs(rr)
        cls = YELLOW if ar <= CUT <= aw else VIOLET if aw <= CUT <= ar else (TEAL if rw * rr < 0 else DARK) if aw >= CUT and ar >= CUT else LIGHT
        # 0.585 is the cutoff to the precision of the CSV: either side is right, so the drawn one is taken
        if min(abs(abs(w) - CUT), abs(abs(r) - CUT)) < 1e-4:
            cls = p["fill"]
            count["points on the 1.5-fold cutoff"] += 1
        if cls != LIGHT:
            tally[cls, (rr < 0) if cls == VIOLET else (rw < 0)] += 1
        if abs(X(p["x"]) - w) > ux + 0.006 or abs(Y(p["y"]) - r) > uy + 0.006 or p["fill"] != cls:
            bad.append((names[p["trace"]][p["i"]], X(p["x"]), w, Y(p["y"]), r, p["fill"], cls))
    check(f"{cond} RNA vs protein points", not bad, (len(bad), bad[:3]))
    count["values"] += 2 * len(d["pts"])
    boxes = Counter((n["bg"], n["text"]) for n in d["notes"] if "R" not in n["text"] and n["text"] != "0")
    check(f"{cond} region counts", boxes == Counter((c, str(n)) for (c, _), n in tally.items()), (boxes, tally))
    n = len(both)
    mx, my = sum(v[0] for v in both.values()) / n, sum(v[1] for v in both.values()) / n
    sxy, sxx, syy = (sum((v[0] - mx) * (v[1] - my) for v in both.values()), sum((v[0] - mx) ** 2 for v in both.values()), sum((v[1] - my) ** 2 for v in both.values()))
    r = next(float(q["text"].split("=")[1]) for q in d["notes"] if "R" in q["text"])
    check(f"{cond} Pearson R", abs(r - sxy / math.sqrt(sxx * syy)) < 0.0075, (r, sxy / math.sqrt(sxx * syy)))
    wide = d["panel"]["r"] - d["panel"]["l"]
    fit = next(h for h in d["hlines"] if 5 < h["r"] - h["l"] < wide - 5)   # the cutoff lines span the panel
    slope = (Y(fit["t"]) - Y(fit["b"])) / (X(fit["r"]) - X(fit["l"]))
    check(f"{cond} fit slope", abs(abs(slope) - abs(sxy / sxx)) < 0.04, (slope, sxy / sxx))


def accuracy(b, pub):
    page = Page(b)
    page.open()
    # fixed cases, then every 150th protein, then the extremes of each table
    extremes = [max(pub.wp, key=lambda k: abs(pub.wp[k][0] or 0))[0], max(pub.rna, key=lambda k: abs(pub.rna[k][0] or 0))[0], max(pub.rc, key=lambda k: abs(pub.rc[k][0] or 0))[0],
                max(pub.ph, key=lambda k: abs(pub.ph[k][0] or 0))[0], max(pub.ph_keys, key=lambda s: len(pub.ph_keys[s])), max(pub.rc_keys, key=lambda s: len(pub.rc_keys[s]))]
    for sym in dict.fromkeys(PROTEINS + extremes + pub.two_genes + ["APOBEC3A", "CPSF1", "VARS2", "HLA-F"] + pub.rna_gaps[::12] + sorted(pub.proteins)[::150]):
        page.show(sym)
        check_protein(page, pub, sym)
    b.js("showProtein(null)")   # no picked protein, whose highlight is a second point
    for c in COND:
        for ds in ("wp", "rna"):
            check_dataset_plots(page, pub, c, ds)
    check("no script error", not b.js("document.documentElement.dataset.err"))


# ------------------------------------------------------------------ legibility
LEGIBLE = r"""
window.legible = (sel) => {
  const el = document.querySelector(sel); if (!el || !el.querySelector('.main-svg')) return [];
  const bad = [], box = el.getBoundingClientRect(), panel = $('.nsewdrag', el).getBoundingClientRect();
  const item = (kind) => (n) => { const r = n.getBoundingClientRect(); return { kind, text: n.textContent, l: r.left, r: r.right, t: r.top, b: r.bottom, size: parseFloat(getComputedStyle(n).fontSize) }; };
  const all = (q, kind) => $$(q, el).filter((n) => n.textContent.trim() && getComputedStyle(n).display !== 'none').map(item(kind));
  const frame = [].concat(all('.xtick text', 'x label'), all('.ytick text', 'y label'), all('.xtitle', 'x title'), all('.ytitle', 'y title'), all('.legendtext', 'legend'));
  // a name whose point is outside a zoomed panel is clipped away with it
  const inside = (t) => (t.l + t.r) / 2 > panel.left && (t.l + t.r) / 2 < panel.right && (t.t + t.b) / 2 > panel.top && (t.t + t.b) / 2 < panel.bottom;
  const res = all('.textpoint text', 'name').filter(inside), notes = all('.annotation-text', 'count');
  const hit = (a, b, s = 1) => a.l < b.r - s && b.l < a.r - s && a.t < b.b - s && b.t < a.b - s;
  frame.concat(res, notes).forEach((t) => {
    if (t.l < box.left - 1 || t.r > box.right + 1 || t.t < box.top - 1 || t.b > box.bottom + 1) bad.push(`${t.kind} "${t.text}" is cut off`);
    if (t.size < 11) bad.push(`${t.kind} "${t.text}" is ${t.size} px`);
  });
  // vertical extents of glyph boxes are generous, so neighbours may share 2 px
  frame.forEach((a, i) => frame.slice(i + 1).forEach((b) => { if (hit(a, b, 2)) bad.push(`${a.kind} "${a.text}" overlaps ${b.kind} "${b.text}"`); }));
  frame.forEach((a) => { if (hit(a, { l: panel.left, r: panel.right, t: panel.top, b: panel.bottom }, 2)) bad.push(`${a.kind} "${a.text}" is over the data`); });
  res.forEach((a, i) => {
    if (a.l < panel.left - 12 || a.r > panel.right + 12 || a.t < panel.top - 3 || a.b > panel.bottom + 3) bad.push(`name "${a.text}" leaves the panel`);
    res.slice(i + 1).forEach((b) => { if (hit(a, b, 2)) bad.push(`name "${a.text}" overlaps "${b.text}"`); });
    notes.forEach((b) => { if (hit(a, b, 2)) bad.push(`name "${a.text}" overlaps count ${b.text}`); });
  });
  if (el._fullData.some((t) => t.name === 'residuesHigher')) {
    const pts = $$('.scatterlayer path.point', el).map((n) => { const r = n.getBoundingClientRect(); return { x: (r.left + r.right) / 2, y: (r.top + r.bottom) / 2 }; });
    res.forEach((a) => pts.forEach((p) => { if (Math.abs(p.x - (a.l + a.r) / 2) < 3 && Math.abs(p.y - (a.t + a.b) / 2) < 8.5) bad.push(`name "${a.text}" sits on a point`); }));
  }
  notes.forEach((a, i) => notes.slice(i + 1).forEach((b) => { if (hit(a, b)) bad.push(`count ${a.text} overlaps ${b.text}`); }));
  // a grid line at the same value must not hide a cutoff or zero line
  const grid = $$('.gridlayer path', el);
  if ($$('.shapelayer path', el).some((s) => grid.some((g) => s.compareDocumentPosition(g) & Node.DOCUMENT_POSITION_FOLLOWING))) bad.push('the grid is drawn over a cutoff line');
  // the toolbar shows on hover and must not cover anything then
  const bar = $('.modebar', el).getBoundingClientRect();
  frame.concat(res, notes).forEach((a) => { if (hit(a, { l: bar.left, r: bar.right, t: bar.top, b: bar.bottom })) bad.push(`the toolbar covers ${a.kind} "${a.text}"`); });
  if (!bar.width || bar.left < box.left || bar.right > box.right + 1 || bar.top < box.top - 1) bad.push('the toolbar is cut off');
  if (panel.width < 100 || panel.height < 120) bad.push(`panel is only ${panel.width} x ${panel.height}`);
  return bad;
};
"""


def legibility(b, pub):
    page = Page(b)
    longest = sorted(pub.ph_keys, key=lambda s: max(len(r) for r in pub.ph_keys[s]))[-3:]
    changed = Counter(k[0] for k, v in pub.rc.items() if v[1] in ("Higher", "Lower"))
    many = [s for s, _ in changed.most_common(8)] + sorted(pub.ph_keys, key=lambda s: len(pub.ph_keys[s]))[-6:]
    by_sites = {len(v): s for s, v in pub.ph_keys.items()}
    syms = list(dict.fromkeys(PROTEINS + longest + many + [by_sites[n] for n in sorted(by_sites)] + sorted(pub.proteins)[::120]))
    for width in (1440, 1000, 700, 390):
        b.resize(width, 1000)
        page.open()
        b.js(LEGIBLE)
        for sym in syms:
            page.show(sym)
            count["residue names"] += b.js("$$('#charts .textpoint text').filter((t) => t.textContent).length")
            for sel in [*CARD.values(), VOL, CROSS]:
                for problem in b.js(f"legible('{sel}')"):
                    check(f"{width}px {sym} {sel}", False, problem)
                count["checks"] += 1
            count["views"] += 1
        for c in COND:
            for ds in ("wp", "rna"):
                page.plots(c, ds)
                for sel in (VOL, CROSS):
                    check(f"{width}px {c} {ds} {sel}", not b.js(f"legible('{sel}')"), b.js(f"legible('{sel}')"))
    check("residue names are drawn", count["residue names"] > 100, count["residue names"])
    b.resize(1440, 1000)


# ------------------------------------------------------------------ zoom and hover, with a real mouse
def zoom(b, pub):
    page = Page(b)
    b.resize(1300, 1000)
    page.open()
    b.js(LEGIBLE)
    page.show("NFKB2")
    rng = lambda sel: b.js(f"(() => {{ const l = document.querySelector('{sel}')._fullLayout; return [...l.xaxis.range, ...l.yaxis.range]; }})()")
    near = lambda a, c, t=0.02: all(abs(p - q) <= t * max(abs(a[i // 2 * 2 + 1] - a[i // 2 * 2]), 1e-9) for i, (p, q) in enumerate(zip(a, c)))

    def center(sel):
        b.js(f"document.querySelector('{sel}').scrollIntoView({{block: 'center', behavior: 'instant'}})")
        time.sleep(0.05)
        r = b.js(f"(() => {{ const r = document.querySelector('{sel} .nsewdrag').getBoundingClientRect(); return [r.left, r.top, r.width, r.height]; }})()")
        return r

    def settle(wait=0.35):
        time.sleep(wait)   # past the double-click window, so two actions are never taken for one
        b.js("settle()")

    def button(sel, title):
        center(sel)
        x, y = b.js(f"(() => {{ const r = document.querySelector('{sel} .modebar-btn[data-title=\"{title}\"]').getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; }})()")
        b.click(x, y)
        settle()

    for sel in [*CARD.values(), VOL, CROSS]:
        l, t, w, h = center(sel)
        home = rng(sel)
        titles = b.js(f"[...document.querySelectorAll('{sel} .modebar-btn')].map((n) => n.dataset.title)")
        check(f"{sel} toolbar is the T cell portal's", titles == ["Download plot", "Zoom", "Pan", "Zoom in", "Zoom out", "Autoscale", "Reset axes"], titles)
        # a box
        b.drag(l + w * 0.3, t + h * 0.2, l + w * 0.7, t + h * 0.7)
        settle()
        wx, wy = home[1] - home[0], home[3] - home[2]
        want = [home[0] + 0.3 * wx, home[0] + 0.7 * wx, home[2] + 0.3 * wy, home[2] + 0.8 * wy]
        check(f"{sel} drag zooms to the box", near(want, rng(sel)), (want, rng(sel)))
        check(f"{sel} is legible zoomed in", not b.js(f"legible('{sel}')"), b.js(f"legible('{sel}')"))
        check(f"{sel} ticks follow the zoom", all(want[2] - 0.02 * wy <= v <= want[3] + 0.02 * wy for _, v in page.read(sel)["ys"]))
        check(f"{sel} a drag does not change the protein", b.js("state.protein") == "NFKB2")
        # a resize keeps the zoom
        if sel in (CARD["rc"], VOL):
            b.resize(1150, 1000)
            settle()
            check(f"{sel} keeps its zoom when resized", near(want, rng(sel)), (want, rng(sel)))
            b.resize(1300, 1000)
            settle()
            l, t, w, h = center(sel)
        b.click(l + w * 0.5, t + h * 0.02, times=2)
        settle()
        check(f"{sel} double-click goes back", near(home, rng(sel), 1e-6), (home, rng(sel)))
        b.click(l + w * 0.5, t + h * 0.02, times=2)
        settle()
        check(f"{sel} double-click when zoomed out changes nothing", near(home, rng(sel), 1e-6), (home, rng(sel)))
        # one axis at a time
        b.drag(l + w * 0.2, t + h * 0.5, l + w * 0.6, t + h * 0.5 + 2)
        settle()
        r = rng(sel)
        check(f"{sel} a level drag zooms x only", near([home[0] + 0.2 * wx, home[0] + 0.6 * wx, *home[2:]], r), r)
        button(sel, "Reset axes")
        check(f"{sel} reset", near(home, rng(sel), 1e-6))
        button(sel, "Zoom in")
        check(f"{sel} zoom in halves both axes", near([home[0] + wx / 4, home[1] - wx / 4, home[2] + wy / 4, home[3] - wy / 4], rng(sel)), rng(sel))
        button(sel, "Autoscale")
        check(f"{sel} autoscale", near(home, rng(sel), 1e-6), rng(sel))
        button(sel, "Zoom out")
        check(f"{sel} zoom out doubles both axes", near([home[0] - wx / 2, home[1] + wx / 2, home[2] - wy / 2, home[3] + wy / 2], rng(sel)), rng(sel))
        button(sel, "Reset axes")
        button(sel, "Pan")
        l, t, w, h = center(sel)
        b.drag(l + w * 0.5, t + h * 0.5, l + w * 0.7, t + h * 0.6)
        settle()
        check(f"{sel} pan", near([home[0] - 0.2 * wx, home[1] - 0.2 * wx, home[2] + 0.1 * wy, home[3] + 0.1 * wy], rng(sel)), rng(sel))
        button(sel, "Zoom")
        button(sel, "Reset axes")
        l, t, w, h = center(sel)
        b.drag(l - 10, t + h * 0.5, l - 10, t + h * 0.7)   # along the y axis
        settle()
        check(f"{sel} dragging an axis moves it", near([*home[:2], home[2] + 0.2 * wy, home[3] + 0.2 * wy], rng(sel)), rng(sel))
        button(sel, "Reset axes")

    # numbers stay right after zooming: the same readings, from the zoomed ticks
    for kind, sel in CARD.items():
        l, t, w, h = center(sel)
        before = page.read(sel)
        Y0, u0 = line(before["ys"])
        b.drag(l + w * 0.4, t + h * 0.1, l + w * 0.41, t + h * 0.6)
        settle()
        after = page.read(sel)
        Y1, u1 = line(after["ys"])
        same(f"{kind} points read the same zoomed in", [Y1(p["y"]) for p in after["pts"]], [Y0(p["y"]) for p in before["pts"]], u0 + u1)
        button(sel, "Reset axes")

    # hover
    def hover(sel, x, y):
        b.move(5, 5)
        b.move(x - 2, y)
        b.move(x, y)
        time.sleep(0.25)
        return b.js(f"[...document.querySelectorAll('{sel} .hoverlayer .hovertext')].map((n) => n.textContent).join('|')")

    fmt = lambda v: f"{v:.2f}".replace("-", "−")
    center(CARD["wp"])
    d = page.read(CARD["wp"])
    for bar in d["bars"]:
        c = column(d, (bar["l"] + bar["r"]) / 2)[1]
        text = hover(CARD["wp"], bar["l"] + 4, bar["b"] - 4)
        check(f"hover on the {c} bar", c in text and fmt(pub.wp["NFKB2", c][0]) in text, text)
    center(VOL)
    d = page.read(VOL)
    mark = next(p for p in d["pts"] if p["trace"] == "mark")
    text = hover(VOL, mark["x"], mark["y"])
    check("hover on the picked protein", "NFKB2" in text and fmt(pub.wp["NFKB2", "TLR4"][0]) in text, text)

    # many phosphosites: zooming in names them
    page.show("AHNAK")
    sel = CARD["ph"]
    l, t, w, h = center(sel)
    n0 = len(page.read(sel)["cats"])
    b.drag(l + w * 0.4, t + h * 0.5, l + w * 0.5, t + h * 0.5)
    settle()
    d = page.read(sel)
    check("zooming in names every phosphosite in view", 8 <= len(d["cats"]) <= 16 and len(d["cats"]) >= len({round(x["l"]) for x in d["bars"] if d["panel"]["l"] < (x["l"] + x["r"]) / 2 < d["panel"]["r"]}) - 1, (n0, len(d["cats"])))
    check("and they are legible", not b.js(f"legible('{sel}')"), b.js(f"legible('{sel}')"))

    # a click on a point opens that protein and not another
    page.show("NFKB2")
    center(VOL)
    d = page.read(VOL)
    p = max((q for q in d["pts"] if q["trace"] == "class2"), key=lambda q: q["x"] - q["y"])
    name = b.js(f"tipOf('{VOL}', 'class2', {p['i']}).match(/<b>(.*?)</)[1]")
    b.move(p["x"] - 1, p["y"])
    b.click(p["x"], p["y"])
    time.sleep(0.8)
    b.js("settle()")
    check("a click on a volcano point opens it", b.js("state.protein") == name, (b.js("state.protein"), name))
    heads = b.js("$$('#charts .chart-title').map((n) => n.textContent)")
    check("every protein panel names the protein", len(heads) == 4 and all(t.endswith("— " + name) for t in heads), heads)
    check("both dataset-wide plots name it", b.js("['#vol-body', '#cross-body'].every((q) => { const t = $(q + ' .textpoint text'); return t && t.textContent === state.protein; })"))

    # both halves of a double-click land on a point, and only the zoom changes; also with a slow hand or a slow computer
    slowest = 1 if os.environ.get("CI") else 6   # the CI runner is slow as it is
    for sel, gap, slow in ((VOL, 0.1, 1), (CROSS, 0.1, 1), (VOL, 0.25, 1), (CROSS, 0.1, slowest)):
        page.show("NFKB2")
        l, t, w, h = center(sel)
        home = rng(sel)
        b.drag(l + w * 0.3, t + h * 0.3, l + w * 0.7, t + h * 0.8)
        settle()
        p = min((q for q in page.read(sel)["pts"] if q["trace"] != "mark"), key=lambda q: math.hypot(q["x"] - l - w / 2, q["y"] - t - h / 2))
        check(f"{sel} is zoomed before the double-click", not near(home, rng(sel)))
        check(f"{sel} the pointer is on a point", hover(sel, p["x"], p["y"]))
        b.send("Emulation.setCPUThrottlingRate", rate=slow)
        for k in (1, 2):
            b.mouse("mousePressed", p["x"], p["y"], button="left", buttons=1, clickCount=k)
            b.mouse("mouseReleased", p["x"], p["y"], button="left", clickCount=k)
            time.sleep(gap)
        time.sleep(0.5 * slow)
        b.send("Emulation.setCPUThrottlingRate", rate=1)
        time.sleep(0.8)
        b.js("settle()")
        check(f"{sel} double-click on a point only zooms out", b.js("state.protein") == "NFKB2" and near(home, rng(sel), 1e-6), (b.js("state.protein"), rng(sel)))

        # blank space 14 px from the nearest point opens nothing and shows no tooltip
        pts = page.read(sel)["pts"]
        spots = ((l + w * i / 60, t + h * j / 60) for i in range(8, 53) for j in range(8, 53))
        x, y = min(spots, key=lambda s: abs(14 - min(math.hypot(q["x"] - s[0], q["y"] - s[1]) for q in pts)))
        text = hover(sel, x, y)
        b.click(x, y)
        time.sleep(0.8)
        check(f"{sel} a click on blank space opens nothing", b.js("state.protein") == "NFKB2" and not text, (b.js("state.protein"), text))

    # the camera saves an SVG of the plot as shown
    with tempfile.TemporaryDirectory() as tmp:
        session, b.session = b.session, None
        b.send("Browser.setDownloadBehavior", behavior="allow", downloadPath=tmp)
        b.session = session
        page.show("NFKB2")
        for sel, name in ((CARD["rc"], "NFKB2_reactivity.svg"), (VOL, "volcano_whole_proteome_TLR4.svg")):
            size = b.js(f"(() => {{ const s = document.querySelector('{sel} .main-svg'); return [+s.getAttribute('width'), +s.getAttribute('height')]; }})()")
            n = len(page.read(sel)["pts"])
            button(sel, "Download plot")
            time.sleep(1.5)
            f = Path(tmp) / name
            svg = f.read_text() if f.exists() else ""
            check(f"{name} is saved", svg.startswith("<svg"), list(Path(tmp).iterdir()))
            drawn = len(re.findall(r'<path class="point[ "]', svg))
            check(f"{name} keeps its size", f'width="{size[0]:g}"' in svg and f'height="{size[1]:g}"' in svg, svg[:200])
            check(f"{name} has every point, as vectors", drawn == n and "<image " not in svg, (drawn, n, svg.count("<image ")))
    check("no script error", not b.js("document.documentElement.dataset.err"), b.js("document.documentElement.dataset.err"))


# ------------------------------------------------------------------ a phone
def touch(b, pub):
    page = Page(b)
    b.resize(390, 800, touch=True)
    page.open()
    page.show("NFKB2")
    check("the emulated phone is a touch screen", b.js("matchMedia('(pointer: coarse)').matches"))
    rng = lambda sel: b.js(f"(() => {{ const l = document.querySelector('{sel}')._fullLayout; return [...l.xaxis.range, ...l.yaxis.range]; }})()")
    for sel in [*CARD.values(), VOL, CROSS]:
        for where, dx in (("the plot", 0.5), ("its y axis", None)):
            b.js(f"document.querySelector('{sel}').scrollIntoView({{block: 'center', behavior: 'instant'}})")
            time.sleep(0.2)
            l, t, w, h = b.js(f"(() => {{ const r = document.querySelector('{sel} .nsewdrag').getBoundingClientRect(); return [r.left, r.top, r.width, r.height]; }})()")
            home, y0 = rng(sel), b.js("scrollY")
            x = l + w * dx if dx else l - 12
            b.swipe(x, t + h * 0.4, x, t + h * 0.4 + 120)
            time.sleep(0.6)
            check(f"{sel} a swipe on {where} scrolls the page", y0 - b.js("scrollY") > 60, (y0, b.js("scrollY")))
            check(f"{sel} a swipe on {where} does not zoom", rng(sel) == home, (home, rng(sel)))
        check(f"{sel} toolbar is shown", b.js(f"getComputedStyle(document.querySelector('{sel} .modebar-group')).opacity > 0 && document.querySelector('{sel} .modebar').getBoundingClientRect().width > 0"))
        home = rng(sel)
        b.js(f"document.querySelector('{sel} .modebar-btn[data-title=\"Zoom in\"]').dispatchEvent(new MouseEvent('click', {{bubbles: true}}))")
        time.sleep(0.4)
        check(f"{sel} the toolbar zooms", rng(sel) != home)


def main():
    pub = Published()
    pub.rc_keys, pub.ph_keys = defaultdict(list), defaultdict(list)
    for k in pub.rc:
        pub.rc_keys[k[0]].append(k)
    for s, r in pub.ph:
        pub.ph_keys[s].append(r)
    # looking up a protein without an entry must not add one
    pub.rc_keys.default_factory = pub.ph_keys.default_factory = None
    parts = {"accuracy": accuracy, "legibility": legibility, "zoom": zoom, "touch": touch}
    for name in sys.argv[1:] or parts:
        n, start = len(fails), time.time()
        with Browser(1440, 1000) as b:
            parts[name](b, pub)
        print(f"{name}: {'PASS' if len(fails) == n else f'{len(fails) - n} FAILED'} ({time.time() - start:.0f} s)")
        for f in fails[n:n + 25]:
            print("  -", f[:400])
    print(dict(count))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
