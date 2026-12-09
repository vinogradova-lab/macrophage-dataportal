"""Click through the portal in headless Chrome and fail on any script error or broken invariant.

    python3 tests/smoke_test.py

The test appends a script to a copy of the single-file build, so it exercises exactly what ships.
Each check below names the regression it guards against.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MAC_CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"


def find_chrome():
    """$CHROME if set, else Chrome on macOS, else whatever Chrome or Chromium is on PATH (the CI runner)."""
    candidates = [os.environ.get("CHROME"), MAC_CHROME] + [shutil.which(n) for n in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser")]
    for c in candidates:
        if c and Path(c).exists():
            return c
    sys.exit("No Chrome found: set CHROME to the browser binary.")


# Chrome cannot start its sandbox on a GitHub runner; the page under test is this repo's own local file
CHROME_FLAGS = ["--headless=new", "--disable-gpu"] + (["--no-sandbox"] if os.environ.get("CI") else [])

CHECKS = r"""
const fail = [];
const check = (name, ok) => { if (!ok) fail.push(name); };
const top = (sel) => $(sel).getBoundingClientRect().top;

// home view: no protein, the two dataset-wide plots on one line, downloads last, no tabs
check('home shows no protein', $('#protein-view').hidden && state.protein === null && location.hash === '');
check('home draws one volcano and one RNA-vs-protein plot', $$('#vol-body svg').length === 1 && $$('#cross-body svg').length === 1);
check('the two plots are on one line', Math.abs(top('#vol-body') - top('#cross-body')) < 2);
check('downloads are the last section', $('main > section:last-child').id === 'downloads');
check('every download is listed with its size', DOWNLOADS.length === 10 && $$('#file-list tr').length === 11 && DOWNLOADS.every((f) => f.bytes > 1000));
check('the single-file copy offers no dead download links', $$('#file-list a').length === 0 && $$('#file-list td.soon').length === 10);
check('there are no tabs', $$('.tab').length === 0);
check('stimulus starts on TLR4, in the drop-down and the schematic', $('#comparison').options.length === 7 && $('#comparison').value === 'TLR4' && $('#study-design .hot.on').dataset.cond === 'TLR4');
check('eight count boxes in the RNA-vs-protein plot', $('#cross-body svg').querySelectorAll('rect[rx="3"]').length === 8);

// proteins with a missing modality must still render (IRF7: no proteome reps; C12orf4: no RNA; AHNAK: 122 phosphosites)
for (const s of ['IRF7', 'C12orf4', 'AHNAK', 'TBCK', 'STAT4']) showProtein(s);
check('picking a protein shows its view above the plots', !$('#protein-view').hidden && $$('#charts .card').length === 4 && top('#protein-view') < top('#explore'));
check('protein panels are captioned', $$('#charts .cap').length === 4);

// UniProt function is clamped with a working toggle, not cut off
check('fn is clamped', $('#fn').classList.contains('clamp'));
check('fn toggle is offered', !$('#fn-more').hidden);
const clamped = $('#fn').clientHeight; $('#fn-more').click();
check('fn expands', $('#fn').clientHeight > clamped && $('#fn-more').textContent === 'Show less');

// both datasets render for a stimulus with no reactivity data; there is no phosphoproteome volcano
pickStimulus('TLR9');
for (const ds of DATASETS) { setDataset(ds); renderVolcano(); check(ds + ' volcano follows the stimulus', $('#vol-title').textContent.includes('TLR9') && $('#vol-body circle')); }
check('the volcano offers proteome and transcriptome only', $$('#ds-seg button').map((b) => b.dataset.ds).join() === 'wp,rna');
location.hash = '#ds=ph'; applyHash(); check('an old phospho-volcano address falls back to the proteome', state.ds === 'wp' && location.hash === '');
pickStimulus('TLR9');
setDataset('rna'); renderVolcano(); check('a plot with no hits says so', !$('#vol-none').hidden);
setDataset('wp'); renderVolcano(); check('and stops saying so when there are hits', $('#vol-none').hidden);
check('RNA volcano axis is trimmed', extent('rna', ['TLR4', 'STING']).ym < 80);

// the schematic picks the stimulus for the two plots; nothing can be hidden
check('eight zones, seven clickable', $$('#study-design .hot').length === 8 && $$('#study-design .hot[data-cond]').length === 7);
$('#study-design .hot[data-cond=TLR3]').click();
check('clicking a condition shows it in both plots', state.comp === 'TLR3' && $('#vol-title').textContent.includes('TLR3') && $('#cross-title').textContent.includes('TLR3'));
check('exactly one condition is marked', $$('#study-design .hot.on').map((z) => z.dataset.cond).join() === 'TLR3' && $('#comparison').value === 'TLR3');
$('#study-design .hot[data-cond=TLR3]').click();
check('clicking it again changes nothing', state.comp === 'TLR3');
$('#comparison').value = 'STING'; $('#comparison').dispatchEvent(new Event('change'));
check('the drop-down and the schematic agree', state.comp === 'STING' && $('#study-design .hot.on').dataset.cond === 'STING');
check('protein panels show all seven stimuli whatever is picked', $('#charts svg').querySelectorAll('rect[data-tip]').length === 7);
check('zones are keyboard buttons', $$('#study-design .hot[data-cond]').every((z) => z.tabIndex === 0 && z.getAttribute('role') === 'button'));
check('no hide or show-all controls', !$('.show-all') && !$('#stim-btn') && !$('.hot.off'));

// every per-protein panel has a solid zero line, at least one device pixel wide
showProtein('STAT4');
check('zero line in all four protein panels', $$('#charts svg').length === 4 && $$('#charts svg').every((s) => s.querySelectorAll('line.zero').length === 1 && +s.querySelector('line.zero').getAttribute('stroke-width') >= 1));
check('plots have a grid and no panel box', $$('main svg').length >= 6 && $$('main svg').every((s) => s.querySelectorAll('g.grid line').length >= 3 && !s.querySelector('rect[fill="none"]')));
check('plot text is 13 px', $$('main svg').every((s) => s.getAttribute('font-size') === '13'));

// the address follows the view, and a pasted address restores it
openProtein('TBCK'); check('protein is written to the address', decodeURIComponent(location.hash).startsWith('#p=TBCK'));
location.hash = '#p=MX1&c=TLR3&ds=rna'; applyHash();
check('an address restores protein, stimulus and dataset', state.protein === 'MX1' && state.comp === 'TLR3' && state.ds === 'rna');
location.hash = ''; applyHash();
check('an empty address is the home view', state.protein === null && $('#protein-view').hidden && state.ds === 'wp' && state.comp === 'TLR4');

// search: placeholder stays visible, and a miss says so
check('search box starts empty', $('#search').value === '');
$('#search').value = 'CD14x'; $('#search').dispatchEvent(new Event('input'));
check('search reports no match', !$('#suggestions').hidden && !!$('#suggestions .no-match'));
$('#search').value = 'STAT'; $('#search').dispatchEvent(new Event('input'));
check('search lists matches', $$('#suggestions li[data-k]').length > 1);
$('#search').value = ''; $('#search').dispatchEvent(new Event('input'));
check('no placeholder links', $$('a[href="#"]').length === 0);
check('manuscript links to bioRxiv', !!$('.top-links a[href^="https://www.biorxiv.org/content/"]'));

// an example opens the protein, Close returns to the home view
$('.try button').click();
check('an example opens the protein', state.protein === 'STAT4' && !$('#protein-view').hidden);
$('#protein-close').click();
check('close returns to the home view', state.protein === null && $('#protein-view').hidden);

// RNA replicate points must scatter around the DESeq2 bar (they once sat at a +-6.35 storage cap)
const g = D.gene('STAT4');
g.rna.fc.forEach((bar, j) => {
  const mean = g.rna.reps[j].reduce((a, b) => a + b, 0) / g.rna.reps[j].length;
  check('STAT4 RNA replicates match the bar for ' + D.cond[j], Math.abs(mean - bar) < 0.5);
});
let capped = 0;
for (const s of D.sym) { const q = D.gene(s); if (q.rna) q.rna.reps.forEach((r) => r.forEach((v) => { if (Math.abs(Math.abs(v) - 6.35) < 1e-6) capped++; })); }
check('no replicate values piled up at 6.35', capped < 20);

// the phosphorylation panel shows the replicate channels around each site's bar
showProtein('NFKB2');
const phG = D.gene('NFKB2'), phCard = '#charts .card:nth-child(4) ';
const phN = phG.ph.reduce((a, s) => a + s.reps.filter(isFinite).length, 0);
check('phosphosites carry replicate values', phG.ph.length > 0 && phG.ph.every((s) => s.reps.length === 12) && phN >= 6 * phG.ph.length);
check('phospho panel draws a bar per site and every replicate point', $$(phCard + 'rect[data-tip]').length === phG.ph.filter((s) => isFinite(s.fc)).length && $$(phCard + 'circle.rep').length === phN);
phG.ph.forEach((s) => { const v = s.reps.filter(isFinite), mean = v.reduce((a, b) => a + b, 0) / v.length; if (isFinite(s.fc)) check('NFKB2 ' + s.res + ' replicates sit around the bar', Math.abs(mean - s.fc) < 0.5); });

// the picked protein's label in the volcano and the scatter: regular weight, coloured like its point
showProtein('NFKB2');
check('plot labels match their point and are not bold', ['#vol-body', '#cross-body'].every((q) => { const t = $(q + ' text.mark'); return t && !t.getAttribute('font-weight') && t.getAttribute('stroke') === '#fff' && t.getAttribute('fill') === t.previousElementSibling.getAttribute('fill'); }));

// residue labels in the reactivity panel sit above or below their column, never on a point or on each other
let resLabels = 0;
for (const sym of ['NFKB2', 'TBCK', 'MCM3AP', 'PFKFB3', 'IRF7']) {
  if (!D.gene(sym).rc) continue;
  showProtein(sym);
  const card = '#charts .card:nth-child(3) ', pts = $$(card + 'circle[data-tip]').map((c) => ({ x: +c.getAttribute('cx'), y: +c.getAttribute('cy') }));
  const labs = $$(card + 'text.res').map((t) => ({ x: +t.getAttribute('x'), y: +t.getAttribute('y') }));
  const plotH = +$(card + 'svg').getAttribute('height');
  resLabels += labs.length;
  check(sym + ' residue labels are centred on a column', labs.every((l) => pts.some((p) => Math.abs(p.x - l.x) < 0.1)));
  check(sym + ' residue labels do not sit on a point', labs.every((l) => pts.every((p) => Math.abs(p.x - l.x) > 0.1 || Math.abs(p.y - l.y) >= 9.9)));
  check(sym + ' residue labels do not overlap', labs.every((l, i) => labs.every((m, j) => i === j || Math.abs(l.x - m.x) > 0.1 || Math.abs(l.y - m.y) >= 9.9)));
  check(sym + ' residue labels stay inside the plot', labs.every((l) => l.y > -2 && l.y < plotH));
}
check('some residue labels were drawn', resLabels > 10);

// a protein with a single phosphosite gets a bar of ordinary width, not one that fills the panel
showProtein('STAT4');
check('a lone phosphosite bar is not stretched', D.gene('STAT4').ph.length === 1 && +$(phCard + 'rect[data-tip]').getAttribute('width') <= 56);

// the reactivity panel is not jittered: every cysteine of a stimulus shares one x position
showProtein('TBCK');
// data points carry a tooltip; the legend's circles do not
const xs = new Set($$('#charts .card:nth-child(3) circle[data-tip]').map((c) => (+c.getAttribute('cx')).toFixed(1)));
check('reactivity points are not jittered', xs.size > 0 && xs.size <= D.rcCond.length);

document.documentElement.dataset.result = fail.length ? 'FAIL: ' + fail.join('; ') : 'PASS';
"""


def check_download_files() -> list:
    """Every file the page lists must exist with the size it states, and the zip must hold them all."""
    listed = json.loads((REPO / "site/data/downloads.js").read_text().removeprefix("const DOWNLOADS = ").rstrip().rstrip(";"))
    folder, bad = REPO / "site/downloads", []
    for f in listed:
        path = folder / f["file"]
        if not path.exists() or path.stat().st_size != f["bytes"]:
            bad.append(f"download missing or stale: {f['file']}")
    csvs = {f["file"] for f in listed if f["file"].endswith(".csv")}
    zips = [f["file"] for f in listed if f["file"].endswith(".zip")]
    if len(zips) != 1 or not (folder / zips[0]).exists() or set(zipfile.ZipFile(folder / zips[0]).namelist()) != csvs | {"README.txt"}:
        bad.append("the zip does not hold every CSV and the README")
    if not (folder / "README.txt").exists():
        bad.append("downloads/README.txt is missing")
    return bad


def main() -> int:
    bad = check_download_files()
    # the page's icons must be the files it links to
    page = (REPO / "site/index.html").read_text()
    for icon in ("assets/favicon.png", "assets/apple-touch-icon.png"):
        if f'href="{icon}"' not in page or not (REPO / "site" / icon).exists():
            bad.append(f"icon missing or not linked: {icon}")
    if bad:
        print("FAIL: " + "; ".join(bad) + " (run etl/build_downloads.py; icons come from etl/compose_study_design.py)")
        return 1
    with tempfile.TemporaryDirectory() as tmp:
        built = Path(tmp) / "portal.html"
        subprocess.run([sys.executable, str(REPO / "scripts/build_single_file.py"), str(built)], check=True, capture_output=True)
        html = built.read_text()
        i = html.rindex("</script>")
        guarded = "\ntry {" + CHECKS + "} catch (e) { document.documentElement.dataset.err = 'TEST: ' + e.message; }\n"
        built.write_text(html[:i] + guarded + html[i:])
        dom = subprocess.run(
            [find_chrome(), *CHROME_FLAGS, "--window-size=1440,1000", "--virtual-time-budget=6000", "--dump-dom", f"file://{built}"],
            capture_output=True, text=True, timeout=90,
        ).stdout
    tag = re.search(r"<html[^>]*>", dom)
    tag = tag.group(0) if tag else ""
    err = re.search(r'data-err="([^"]*)"', tag)
    result = re.search(r'data-result="([^"]*)"', tag)
    if err:
        print("SCRIPT ERROR:", err.group(1))
        return 1
    if not result:
        print("no result: the page did not finish running")
        return 1
    print(result.group(1))
    return 0 if result.group(1) == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
