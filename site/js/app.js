/* Page logic for the single-view portal: the study-design schematic picks the stimulus for the
   dataset-wide plots, a protein view appears once a protein is picked, and the view is kept in the URL.
   Data access and chart drawing live in charts.js; BUNDLE, DOWNLOADS and STUDY_DESIGN come from data/. */

// the dataset-wide volcano; phosphorylation is shown per protein only
const DATASETS = ['wp', 'rna'];
const DEFAULT_COMP = 'TLR4';
// protein: null on the home view. comp: the one stimulus the volcano and RNA-vs-protein plots show.
const state = { protein: null, ds: 'wp', comp: DEFAULT_COMP };
const swatch = (color) => `<i class="swatch" style="background:${color}"></i>`;
let PROTEIN = null;

/* ---------------- address: the view is kept in the URL so it can be bookmarked and shared ---------------- */
// #p=TBCK&c=TLR3&ds=rna
// p protein (absent on the home view), c stimulus (absent for TLR4), ds volcano dataset (absent for the whole proteome)
function hashOf() {
  const q = [];
  if (state.protein) q.push('p=' + encodeURIComponent(state.protein));
  if (state.comp !== DEFAULT_COMP) q.push('c=' + state.comp);
  if (state.ds !== 'wp') q.push('ds=' + state.ds);
  return q.length ? '#' + q.join('&') : '';
}
const sameHash = (a, b) => decodeURIComponent(a.replace(/^#/, '')) === decodeURIComponent(b.replace(/^#/, ''));
// push = a step the Back button should return to (opening or closing a protein); otherwise the entry is replaced
function syncHash(push) {
  const next = hashOf(); if (sameHash(location.hash, next)) return;
  if (push) { location.hash = next; return; }
  try { history.replaceState(null, '', next || location.pathname + location.search); } catch (e) { location.hash = next; }
}
function applyHash() {
  const raw = location.hash.replace(/^#/, '');
  if (sameHash(raw, hashOf())) return;
  const q = {};
  raw.split('&').forEach((kv) => { const i = kv.indexOf('='); if (i > 0) q[kv.slice(0, i)] = decodeURIComponent(kv.slice(i + 1)); });
  state.comp = D.cond.includes(q.c) ? q.c : DEFAULT_COMP;
  setDataset(DATASETS.includes(q.ds) ? q.ds : 'wp');
  setProtein(q.p && D.known(q.p) ? q.p : null);
  drawStimulus();
  render();
  syncHash(false);
}

/* ---------------- stimulus: click a condition in the schematic ---------------- */
// One zone per condition, positioned from the polygons compose_study_design.py wrote (in schematic points).
// Clicking one (or Enter / Space on it) shows that stimulus in the volcano and the RNA-vs-protein plot.
function mountStudyDesign(box) {
  const { W, H, zones } = STUDY_DESIGN;
  Object.entries(zones).forEach(([c, pts]) => {
    const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
    const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
    const s = document.createElement('span'); s.className = 'hot';
    s.style.cssText = `left:${x0 / W * 100}%;top:${y0 / H * 100}%;width:${(x1 - x0) / W * 100}%;height:${(y1 - y0) / H * 100}%;` +
      `clip-path:polygon(${pts.map(([x, y]) => `${(x - x0) / (x1 - x0) * 100}% ${(y - y0) / (y1 - y0) * 100}%`).join(', ')})`;
    if (c === 'M0') s.dataset.tip = '<b>M0</b><br>no agonist<br>the reference for every comparison';
    else {
      s.dataset.cond = c; s.tabIndex = 0; s.setAttribute('role', 'button'); s.setAttribute('aria-label', `Show ${c} (${AGONIST[c]}) in the plots`);
      s.style.setProperty('--c', COLS[c]);
      s.dataset.tip = `<b>${c}</b><br>${AGONIST[c]}<br>Click to show it in the plots`;
    }
    box.appendChild(s);
  });
  const zone = (e) => e.target.closest('.hot[data-cond]');
  box.addEventListener('click', (e) => { const s = zone(e); if (s) pickStimulus(s.dataset.cond, true); });
  box.addEventListener('keydown', (e) => {
    const s = zone(e); if (!s || (e.key !== 'Enter' && e.key !== ' ')) return;
    e.preventDefault(); pickStimulus(s.dataset.cond, true);
  });
}
// the schematic and the drop-down beside the plots show the same stimulus
function drawStimulus() {
  $$('.hot[data-cond]').forEach((s) => { const on = s.dataset.cond === state.comp; s.classList.toggle('on', on); s.setAttribute('aria-pressed', on); });
  $('#comparison').value = state.comp;
}
// reveal = bring the plots into view when they are below the fold (a click on the schematic with a protein open)
function pickStimulus(c, reveal) {
  state.comp = c; drawStimulus(); renderVolcano(); renderCross(); syncHash(false);
  const ex = $('#explore');
  if (reveal && ex.getBoundingClientRect().top > window.innerHeight - 120) ex.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

function render() { if (PROTEIN) renderProtein(); renderVolcano(); renderCross(); }

/* ------------------------------ one protein ------------------------------ */
// sym = null clears the protein and hides its section (the home view)
function setProtein(sym) {
  state.protein = sym; PROTEIN = sym ? D.gene(sym) : null;
  $('#protein-view').hidden = !sym;
  if (!sym) return;
  const g = PROTEIN;
  $('#protein-head').innerHTML = `<h2>${esc(sym)}</h2>` + (g.desc ? `<p class="protein-desc">${esc(g.desc)}</p>` : '') +
    (g.uni ? `<p class="muted">UniProt <a href="https://www.uniprot.org/uniprotkb/${g.uni}" target="_blank" rel="noopener noreferrer">${g.uni}</a></p>` : '') +
    (g.fn ? `<p class="fn clamp" id="fn">${esc(g.fn)}</p><button class="linkbtn" id="fn-more" hidden>Show more</button>` : '');
}
function showProtein(sym, sync = true) { setProtein(sym); render(); if (sync) syncHash(true); }
// from the search box, an example, or a point in a plot: show the protein and bring it into view
function openProtein(sym) { showProtein(sym); $('#protein-view').scrollIntoView({ behavior: 'smooth', block: 'start' }); }
// UniProt function text: two lines, with a toggle when there is more
function fnMore() {
  const p = $('#fn'), b = $('#fn-more'); if (!p) return;
  if (p.classList.contains('clamp')) b.hidden = p.scrollHeight <= p.clientHeight + 1;
  b.onclick = () => { b.textContent = p.classList.toggle('clamp') ? 'Show more' : 'Show less'; };
}
// what each panel draws, shown under it
const PANEL_NOTE = {
  wp: 'Bar: fold change across 3 donors. Points: TMT channels. Error bar: SEM of the points. Dashed lines: the 1.5-fold cutoff.',
  rna: 'Bar: DESeq2 fold change; error bar: its standard error. Points: the 3 donors, from normalised counts against the mean M0. Points without a bar: the published table (Data S1) has no fold change there, mostly because DESeq2’s estimate was for a duplicate copy of the gene on an alternate contig. Dashed lines: the 1.5-fold cutoff.',
  rc: 'Circle: one cysteine; triangle: the protein’s expression change. Higher or Lower marks a cysteine whose reactivity differs from the protein’s other cysteines and from its expression following the manuscript’s criteria. Hover a point for the residue.',
  ph: 'Bar: one phosphosite, normalised to protein expression. Points: TMT channels. Error bar: SEM of the points. Higher or Lower: beyond 2-fold (dashed lines) with p < 0.05. Measured for TLR4 only.',
};
// the per-protein panels always show every stimulus
function renderProtein() {
  fnMore();
  const g = PROTEIN;
  const panels = [
    ['Whole proteome', g.wp, (el) => wpBars(el, g), `No whole-proteome data for ${esc(g.sym)}.`, PANEL_NOTE.wp, 'whole_proteome'],
    ['Bulk RNA-seq', g.rna, (el) => rnaBars(el, g), `No RNA-seq data for ${esc(g.sym)}.`, PANEL_NOTE.rna, 'rna'],
    ['Cysteine reactivity', g.rc, (el) => rcChart(el, g), `No cysteine-reactivity data for ${esc(g.sym)}.`, PANEL_NOTE.rc, 'reactivity'],
    ['Phosphorylation (TLR4 vs M0)', g.ph, (el) => phChart(el, g), `No phosphosite data for ${esc(g.sym)}.`, PANEL_NOTE.ph, 'phospho'],
  ];
  const box = $('#charts'); box.innerHTML = '';
  panels.forEach(([title, has, drawPanel, msg, note, file]) => {
    const card = document.createElement('div'); card.className = 'card';
    card.innerHTML = `<h3 class="chart-title">${title} — ${esc(g.sym)}</h3>` + (has ? `<div class="plot"></div><p class="cap">${note}</p>` : `<p class="no-data">${msg}</p>`);
    box.appendChild(card); if (!has) return;
    const plot = $('.plot', card); plot.dataset.file = `${g.sym}_${file}`; drawPanel(plot);
  });
}

/* ---------------- dataset-wide plots: volcano and RNA vs protein, side by side, one stimulus ---------------- */
const VOL_NOTE = {
  wp: 'Each point is a protein. Dashed lines: p = 0.05 and the 1.5-fold cutoff. Click a point to open the protein.',
  rna: 'Each point is a gene whose protein was also quantified. Dashed lines: p = 0.05 (DESeq2, unadjusted) and the 1.5-fold cutoff. ' +
    'The axes stop at the 99.5th percentile of significance and the 99.9th of fold change; genes beyond are drawn at the limit, and their tooltips give the true values.',
};
const VOL_UNIT = { wp: 'protein', rna: 'gene' };
// side of the two square plots, in px: compact enough that both, with captions, fit one screen
const PLOT_SIDE = 360;
const plotTitle = (what, c) => `${what} <span class="vs">${swatch(COLS[c])}${c} vs M0</span>`;
function setDataset(ds) { state.ds = ds; $$('#ds-seg button').forEach((b) => b.classList.toggle('on', b.dataset.ds === ds)); }
function renderVolcano() {
  const c = state.comp, el = $('#vol-body');
  $('#vol-title').innerHTML = plotTitle('Volcano', c);
  $('#vol-note').textContent = VOL_NOTE[state.ds];
  el.dataset.file = `volcano_${state.ds === 'wp' ? 'whole_proteome' : 'rna'}_${c}`;
  const r = volcanoChart(el, { ds: state.ds, cond: c, mark: state.protein, onPick: openProtein, maxSide: PLOT_SIDE });
  // a plot with nothing past the cutoffs says so, instead of looking broken (RNA-seq for TLR9)
  $('#vol-none').hidden = !!(r.up || r.down);
  $('#vol-none').textContent = `No ${VOL_UNIT[state.ds]} passes both cutoffs for this stimulus.`;
}
function renderCross() {
  $('#cross-title').innerHTML = plotTitle('RNA vs protein', state.comp);
  $('#cross-body').dataset.file = `rna_vs_protein_${state.comp}`;
  crossChart($('#cross-body'), { cond: state.comp, mark: state.protein, onPick: openProtein, maxSide: PLOT_SIDE });
}

/* ------------------------------ start ------------------------------ */
$$('.try button').forEach((b) => { b.onclick = () => openProtein(b.dataset.gene); });
$('#protein-close').onclick = () => showProtein(null);
$('#comparison').innerHTML = D.cond.map((c) => `<option value="${c}">${c} vs M0</option>`).join('');
$('#comparison').onchange = (e) => pickStimulus(e.target.value, false);
$('#ds-seg').onclick = (e) => {
  const b = e.target.closest('button'); if (!b) return;
  setDataset(b.dataset.ds); renderVolcano(); syncHash(false);
};
// Bulk download: the files build_downloads.py wrote, listed in data/downloads.js. The single-file copy of the
// page (scripts/build_single_file.py marks <body>) has no files beside it, so it points to the hosted portal.
const singleFile = document.body.dataset.singleFile !== undefined;
const fileSize = (b) => (b >= 1e6 ? (b / 1e6).toFixed(1) + ' MB' : Math.max(1, Math.round(b / 1e3)) + ' kB');
$('#files-intro').innerHTML = 'Processed data as CSV, and the summary tables as one Excel workbook. Fold changes are log₂ of stimulus over M0. ' +
  (singleFile ? 'The files are served by the hosted portal; this single-file copy does not carry them.'
    : 'Every column is described in the <a href="downloads/README.txt">README</a>.');
$('#file-list').innerHTML = '<tr><th>Table</th><th>Contents</th><th class="num">Rows</th><th class="num">Size</th><th>Download</th></tr>' +
  DOWNLOADS.map((f) => `<tr><td>${f.label}</td><td>${f.note}</td><td class="num">${f.rows ? f.rows.toLocaleString() : ''}</td><td class="num">${fileSize(f.bytes)}</td>` +
    (singleFile ? '<td class="soon">on the hosted portal</td>' : `<td><a href="downloads/${f.file}" download>${f.file.split('.').pop().toUpperCase()}</a></td>`) + '</tr>').join('');
mountSearch($('#search'), $('#suggestions'), openProtein);
mountStudyDesign($('#study-design'));
drawStimulus();
render();
applyHash();
window.addEventListener('hashchange', applyHash);
