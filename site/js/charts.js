'use strict';
/* ------------------------------------------------------------------ *
 * The plots, drawn with Plotly (vendor/plotly-basic.min.js, the release the T cell portal uses), so
 * zooming, panning and the toolbar are the same on both portals.
 * Colours, point outlines and bar widths are ported from
 * macrophage_figure_setting.R (print: 0.25 pt lines, drawn at K px per pt).
 * The frame follows the T cell portal: no panel box or tick marks, a light
 * grid at the ticks, grey guide lines, 13 px text with 14 px axis titles.
 * ------------------------------------------------------------------ */
const K = 2;
const STYLE = {
  font: 'Arial, Helvetica, sans-serif',
  fs: 13,               // tick labels and legends: the T cell portal's plot font size
  fsTitle: 14,          // axis titles
  ink: '#111',          // text
  grid: '#EBF0F8',      // grid lines at the ticks (Plotly's plotly_white, as in the T cell portal)
  zero: '#666',         // zero line
  guide: '#bbb',        // dashed cutoff lines
  lw: 0.25 * K,         // LINE_WIDTH = 0.25/2 mm, about 0.25 pt
  pt: 0.35 * K,         // POINT_STROKE = 0.25
  ptThin: 0.18 * K,     // volcano points use POINT_STROKE / 2
  barW: 0.75,           // BARPLOT_WIDTH
  cut: Math.log2(1.5),  // FC_CUTOFF
};
// Crisp-edged lines thinner than one device pixel can vanish entirely on a 1x display, depending on
// where they fall, so axis ticks, guides and bar outlines are never drawn thinner than one device pixel.
const hair = () => Math.max(STYLE.lw, 1 / (window.devicePixelRatio || 1));
const COLS = { 'M0': '#AAAAAA', 'TLR1-2': '#EC2427', 'TLR3': '#F58420', 'TLR4': '#FFCC31',
  'TLR7': '#4869B2', 'TLR8': '#5CBED7', 'TLR9': '#237D41', 'STING': '#742D16' };
const SIG_UP = '#EE6363', SIG_DOWN = '#5CACEE', UNCH = '#D3D3D3', NS = '#E0E0E0', EXPR = '#54A868';
const AGONIST = { 'TLR1-2': 'CU-T12-09, 10 µM', 'TLR3': 'Poly(I:C), 20 µg/mL', 'TLR4': 'LPS, 100 ng/mL',
  'TLR7': 'Imiquimod, 10 µg/mL', 'TLR8': 'CL075, 0.5 µg/mL', 'TLR9': 'CpG ODN 2006, 5 µg/mL',
  'STING': 'cGAMP, 10 µg/mL' };
const P05 = -Math.log10(0.05);
/* ------------------------------ data ------------------------------ */
const D = (() => {
  const B = BUNDLE, nC = B.cond.length, nR = B.rcCond.length;
  const raw = (s) => { const b = atob(s), u = new Uint8Array(b.length); for (let i = 0; i < b.length; i++) u[i] = b.charCodeAt(i); return u; };
  const f16 = (s) => { const a = new Int16Array(raw(s).buffer), o = new Float32Array(a.length); for (let i = 0; i < a.length; i++) o[i] = a[i] === -32768 ? NaN : a[i] / 100; return o; };
  const f8 = (s) => { const a = new Int8Array(raw(s).buffer), o = new Float32Array(a.length); for (let i = 0; i < a.length; i++) o[i] = a[i] === -128 ? NaN : a[i] / 20; return o; };
  const wpFc = f16(B.wpFc), wpLp = f16(B.wpLp), wpReg = new Int8Array(raw(B.wpReg).buffer), wpRep = f16(B.wpRep);
  const rnaFc = f16(B.rnaFc), rnaSe = f16(B.rnaSe), rnaLp = f16(B.rnaLp), rnaRep = f16(B.rnaRep);
  const rcV = f16(B.rcV), rcWp = f16(B.rcWp), phFc = f16(B.phFc), phLp = f16(B.phLp), phRep = f16(B.phRep);
  const n = B.sym.length, nWr = B.wpRepLabels.length, nRr = B.rnaRepLabels.length, nPr = B.phRepLabels.length;
  const symIdx = new Map(B.sym.map((s, i) => [s, i]));
  const rcIdx = new Map(B.rcSym.map((s, i) => [s, i]));
  const phBy = new Map();
  B.phGene.forEach((g, k) => { const s = B.phSym[g]; if (!phBy.has(s)) phBy.set(s, []); phBy.get(s).push(k); });
  const regCls = (r) => (r === 5 ? 2 : r === 4 ? 1 : 0);
  const sigCls = (fc, lp, cut) => (lp > P05 && fc >= cut ? 2 : lp > P05 && fc <= -cut ? 1 : 0);
  const hasRna = (i) => { for (let j = 0; j < nC; j++) if (isFinite(rnaFc[i * nC + j])) return true; return false; };
  const allSyms = B.sym.concat(B.rcSym.filter((s) => !symIdx.has(s)), B.phSym.filter((s) => !symIdx.has(s) && !rcIdx.has(s)));
  const allSet = new Set(allSyms);
  const mods = (s) => { const i = symIdx.get(s), m = []; if (i !== undefined) { m.push('proteome'); if (hasRna(i)) m.push('RNA'); } if (rcIdx.has(s)) m.push('reactivity'); if (phBy.has(s)) m.push('phospho'); return m; };

  function gene(sym) {
    const i = symIdx.get(sym);
    const g = { sym, i, uni: null, desc: '', sets: [], fn: B.fn[sym] || null, wp: null, rna: null, rc: null, ph: null };
    if (i !== undefined) {
      g.uni = B.uni[i]; g.desc = B.desc[i];
      g.sets = B.sets.filter((_, b) => (B.setmask[i] >> b) & 1);
      const wp = { fc: [], lp: [], cls: [], reps: [] }, rna = { fc: [], se: [], lp: [], cls: [], reps: [] };
      for (let j = 0; j < nC; j++) {
        const o = i * nC + j;
        wp.fc.push(wpFc[o]); wp.lp.push(wpLp[o]); wp.cls.push(regCls(wpReg[o]));
        wp.reps.push(Array.from(wpRep.subarray(o * nWr, o * nWr + nWr)));
        rna.fc.push(rnaFc[o]); rna.se.push(rnaSe[o]); rna.lp.push(rnaLp[o]); rna.cls.push(sigCls(rnaFc[o], rnaLp[o], 1));
        rna.reps.push(Array.from(rnaRep.subarray(o * nRr, o * nRr + nRr)));
      }
      g.wp = wp; if (hasRna(i)) g.rna = rna;
    }
    const r = rcIdx.get(sym);
    if (r !== undefined) {
      const res = [];
      for (let k = B.rcStart[r]; k < B.rcStart[r + 1]; k++) {
        const v = [], d = [];
        for (let j = 0; j < nR; j++) { v.push(rcV[k * nR + j]); d.push(+B.rcDir[k * nR + j]); }
        res.push({ res: B.rcRes[k], v, d });
      }
      g.rc = { res, wp: Array.from(rcWp.subarray(r * nR, r * nR + nR)) };
      if (!g.uni) g.desc = '';
    }
    const p = phBy.get(sym);
    if (p) {
      const pos = (s) => +((s.match(/\d+/) || [0])[0]);
      g.ph = p.map((k) => ({ res: B.phRes[k], fc: phFc[k], lp: phLp[k], cls: sigCls(phFc[k], phLp[k], 1), reps: Array.from(phRep.subarray(k * nPr, k * nPr + nPr)) }))
        .sort((a, b) => pos(a.res) - pos(b.res));
    }
    return g;
  }

  function search(q, limit = 8) {
    q = q.trim().toUpperCase(); if (!q) return [];
    const exact = [], pre = [], sub = [], acc = [], dsc = [];
    for (const s of allSyms) {
      const u = s.toUpperCase(), i = symIdx.get(s);
      if (u === q) exact.push(s); else if (u.startsWith(q)) pre.push(s); else if (q.length > 1 && u.includes(q)) sub.push(s);
      else if (i !== undefined && B.uni[i].toUpperCase().startsWith(q)) acc.push(s);
      else if (i !== undefined && q.length > 2 && B.desc[i].toUpperCase().includes(q)) dsc.push(s);
    }
    pre.sort((a, b) => a.length - b.length || a.localeCompare(b));
    return exact.concat(pre, sub, acc, dsc).slice(0, limit).map((s) => {
      const i = symIdx.get(s);
      return { sym: s, uni: i !== undefined ? B.uni[i] : '', desc: i !== undefined ? B.desc[i] : '', mods: mods(s) };
    });
  }

  // dataset-wide scatter data: ds = 'wp' | 'rna'
  function volcano(ds, cond) {
    const j = B.cond.indexOf(cond), x = new Float32Array(n), y = new Float32Array(n), cls = new Int8Array(n);
    for (let i = 0; i < n; i++) {
      const o = i * nC + j;
      if (ds === 'wp') { x[i] = wpFc[o]; y[i] = wpLp[o]; cls[i] = regCls(wpReg[o]); }
      else { x[i] = rnaFc[o]; y[i] = rnaLp[o]; cls[i] = sigCls(rnaFc[o], rnaLp[o], 1); }
    }
    return { n, x, y, cls, cut: ds === 'wp' ? STYLE.cut : 1, symOf: (i) => B.sym[i], label: (i) => B.sym[i] };
  }

  // RNA vs protein, one stimulus, as whole_proteome/wp_funcs.py classes it (first match wins):
  // 1 protein only, 2 RNA only, 3 opposite directions, 4 same direction, 0 neither, -1 missing
  function cross(cond) {
    const j = B.cond.indexOf(cond), x = new Float32Array(n), y = new Float32Array(n), cls = new Int8Array(n), c = STYLE.cut;
    for (let i = 0; i < n; i++) {
      const w = wpFc[i * nC + j], r = rnaFc[i * nC + j]; x[i] = w; y[i] = r;
      if (!isFinite(w) || !isFinite(r)) { cls[i] = -1; continue; }
      const aw = Math.abs(w), ar = Math.abs(r);
      cls[i] = ar <= c && aw >= c ? 1 : aw <= c && ar >= c ? 2 : aw >= c && ar >= c ? (w * r < 0 ? 3 : 4) : 0;
    }
    return { n, x, y, cls, symOf: (i) => B.sym[i], label: (i) => B.sym[i] };
  }

  function counts(ds) {
    return B.cond.map((c) => {
      if (ds === 'rc') {
        const j = B.rcCond.indexOf(c); if (j < 0) return { cond: c, up: null, down: null };
        let up = 0, down = 0;
        for (let k = j; k < B.rcDir.length; k += nR) { if (B.rcDir[k] === '1') up++; else if (B.rcDir[k] === '2') down++; }
        return { cond: c, up, down };
      }
      const v = volcano(ds, c); let up = 0, down = 0;
      for (let i = 0; i < v.n; i++) { if (v.cls[i] === 2) up++; else if (v.cls[i] === 1) down++; }
      return { cond: c, up, down };
    });
  }

  // Pearson r of whole-proteome log2FC between stimuli
  function corr() {
    return B.cond.map((_, a) => B.cond.map((__, b) => {
      let sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0, m = 0;
      for (let i = 0; i < n; i++) { const x = wpFc[i * nC + a], y = wpFc[i * nC + b]; if (isFinite(x) && isFinite(y)) { sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y; m++; } }
      return (sxy - sx * sy / m) / Math.sqrt((sxx - sx * sx / m) * (syy - sy * sy / m));
    }));
  }


  return { B, n, nC, cond: B.cond, rcCond: B.rcCond, sets: B.sets, sym: B.sym, setmask: B.setmask, wpFc, wpReg, rnaFc, rnaLp,
    regCls, sigCls, gene, search, volcano, cross, counts, corr, symIdx, hasRna, known: (sym) => allSet.has(sym) };
})();

/* ----------------------------- helpers ---------------------------- */
const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => Array.from(r.querySelectorAll(s));
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const fmt = (v, d = 2) => (isFinite(v) ? v.toFixed(d).replace('-', '−') : 'n/a');
const fmtP = (lp) => (isFinite(lp) ? (Math.pow(10, -lp) < 0.001 ? Math.pow(10, -lp).toExponential(1) : Math.pow(10, -lp).toFixed(3)) : 'n/a');
/* tooltip of the study-design schematic: any element with data-tip. The plots use Plotly's. */
const tipEl = document.createElement('div');
tipEl.className = 'tip'; tipEl.hidden = true;
document.addEventListener('DOMContentLoaded', () => document.body.appendChild(tipEl));
document.addEventListener('mousemove', (e) => {
  const t = e.target.closest ? e.target.closest('[data-tip]') : null, html = t && t.dataset.tip;
  if (!html) { tipEl.hidden = true; return; }
  tipEl.innerHTML = html; tipEl.hidden = false;
  const w = tipEl.offsetWidth, x = e.clientX + 14 + w > window.innerWidth ? e.clientX - w - 10 : e.clientX + 14;
  tipEl.style.left = x + 'px'; tipEl.style.top = (e.clientY + 12) + 'px';
});

/* --------------------------- drawing ------------------------------ */
// The controls are Plotly's own, as on the T cell portal: drag to zoom, drag an axis to move or stretch it,
// double-click to go back, and a toolbar on hover. No logo, no selection tools, and the camera saves an SVG.
// On a touch screen a swipe over a plot scrolls the page, so there the toolbar is always shown and dragging does
// nothing until Zoom or Pan is picked in it.
const TOUCH = matchMedia('(pointer: coarse)').matches;
const PLOT_OPTS = { displaylogo: false, modeBarButtonsToRemove: ['lasso2d', 'select2d'], displayModeBar: TOUCH ? true : 'hover',
  doubleClickDelay: 500 };   // the usual system setting; Plotly's 300 ms takes an unhurried double-click for two clicks
// room above the panel for the toolbar, so it never covers a count or the legend
const TOOLBAR = 24;

// build(W) returns { data, layout, follow }, for a container W px wide. follow(el), if given, refits labels
// placed in pixels; it runs after the first draw, a zoom and a resize. A new chart starts zoomed out, and a resize
// keeps the zoom (uirevision). el.dataset.file names the downloaded SVG. el._ready settles once the chart is drawn.
function draw(el, build) {
  const width = () => Math.max(200, el.clientWidth || 420);
  const refit = () => (el._follow ? el._follow(el) : null);
  const render = (fresh) => {
    const f = build(width()); el._follow = f.follow;
    const opts = Object.assign({ toImageButtonOptions: { format: 'svg', filename: el.dataset.file || 'plot' } }, PLOT_OPTS);
    const done = Plotly[fresh ? 'newPlot' : 'react'](el, f.data, f.layout, opts).then(refit);
    el._ready = done;
    if (fresh) el.on('plotly_relayout', () => { el._ready = Promise.resolve(refit()); });
    return done;
  };
  el._render = render; render(true);
  if (!el._ro) {
    let w = el.clientWidth;
    el._ro = new ResizeObserver(() => { if (el.clientWidth && Math.abs(el.clientWidth - w) > 18) { w = el.clientWidth; requestAnimationFrame(() => el._render(false)); } });
    el._ro.observe(el);
  }
}
// "log_{2}(TLR4/M0)" -> the same with a subscript
const rich = (s) => s.replace(/_\{([^}]*)\}/g, '<sub>$1</sub>');
const alpha = (hex, a) => `rgba(${[1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16)).join(',')},${a})`;
const TIP = '%{hovertext}<extra></extra>';
// white edge around text that sits on data
const HALO = [[-1, -1], [1, -1], [-1, 1], [1, 1], [0, -1.5], [0, 1.5], [-1.5, 0], [1.5, 0]].map(([x, y]) => `${x}px ${y}px 0 #fff`).join(', ');

// The ranges are given as the exact result of autoranging, so the plot opens on them and double-click,
// "Autoscale" and "Reset axes" all return to them.
// Without a title standoff Plotly moves the title clear of the tick labels, which get wider when zoomed in.
const axis = (range, title, { standoff, ...more } = {}) => Object.assign({
  autorange: true, autorangeoptions: { minallowed: range[0], maxallowed: range[1] },
  gridcolor: STYLE.grid, gridwidth: 1, zeroline: false, showline: false, ticks: '', tickfont: { size: STYLE.fs },
  title: { text: rich(title), font: { size: STYLE.fsTitle }, standoff },
}, more);
// n categories at 0, 1, 2...; names = [[position, text]]
const catAxis = (n, names, title, rot) => axis([-0.5, n - 0.5], title,
  { ...belowPanel, showgrid: false, tickmode: 'array', tickvals: names.map((t) => t[0]), ticktext: names.map((t) => t[1]), tickangle: rot ? -90 : 0 });
// the labels below the panel keep clear of the lowest label beside it
const belowPanel = { ticklabelstandoff: 4, standoff: 8 };
const frame = (W, H, { t = 12, ...m }, o) => Object.assign({
  width: W, height: H + TOOLBAR, margin: Object.assign({ l: 64, r: 16, t: t + TOOLBAR, b: 50 }, m), uirevision: 'keep', dragmode: TOUCH ? false : 'zoom',
  font: { family: STYLE.font, size: STYLE.fs, color: STYLE.ink }, paper_bgcolor: '#fff', plot_bgcolor: '#fff',
  hovermode: 'closest', showlegend: false, barmode: 'overlay',
  hoverlabel: { bgcolor: '#fff', bordercolor: '#000', align: 'left', font: { family: STYLE.font, size: 12, color: '#000' } },
}, o);
// a line across the panel at v: dashed for a cutoff, solid for zero
const guide = (dir, v, solid) => Object.assign({ type: 'line', line: { color: solid ? STYLE.zero : STYLE.guide, width: 1, dash: solid ? 'solid' : '6px,4px' } },
  dir === 'h' ? { xref: 'paper', x0: 0, x1: 1, yref: 'y', y0: v, y1: v } : { yref: 'paper', y0: 0, y1: 1, xref: 'x', x0: v, x1: v });
// The same over the grid but under the points. Plotly has that layer only for shapes in data coordinates, so the
// line runs far past both ends of the axis instead of being tied to the panel.
const under = (line) => Object.assign(line, { layer: 'between', xref: 'x', x0: -100, x1: 100 });
const outline = (width) => ({ color: '#000', width });
const errorBars = (err, cap) => ({ type: 'data', array: err.map((e) => (isFinite(e) ? e : null)), color: '#000', thickness: STYLE.lw, width: cap });

// height of a horizontal legend above a plot W px wide: one row if it fits, else columns as wide as the longest entry
const legHeight = (W, names) => {
  const w = names.map((t) => 48 + t.length * 6.9), cols = Math.max(1, Math.floor((W - 80) / Math.max(...w)));
  return 14 + 20 * (w.reduce((a, b) => a + b, 0) <= W - 80 ? 1 : Math.ceil(names.length / cols));
};
const LEGEND = { orientation: 'h', x: 0, xanchor: 'left', y: 1, yanchor: 'bottom', font: { size: STYLE.fs }, traceorder: 'normal' };
const RC_NAMES = ['Higher', 'Lower', 'Unchanged', 'Protein expression'];

// category labels turn vertical when a band is too narrow for "TLR1-2" at 13 px
const narrow = (W, n) => (W - 80) / n < 50;
// the drawn length in px and the range of an axis, as zoomed
const seen = (el, a) => { const ax = el._fullLayout[a + 'axis']; return { len: ax._length, lo: ax.range[0], hi: ax.range[1] }; };

/* --------------------------- bar chart ---------------------------- */
// o: cats, vals, colors, reps[][], repLabels, err[], ylab, xlab, cut, h, extra(k)
function barChart(el, o) {
  const n = o.cats.length, cut = o.cut || 0, all = [0, cut, -cut], w = STYLE.barW;
  o.vals.forEach((v, k) => { if (isFinite(v)) { all.push(v); if (o.err && isFinite(o.err[k])) all.push(v + o.err[k], v - o.err[k]); } });
  (o.reps || []).forEach((r) => r.forEach((v) => { if (isFinite(v)) all.push(v); }));
  let lo = Math.min(...all), hi = Math.max(...all); const pad = (hi - lo) * 0.08 || 0.1; lo -= pad; hi += pad;
  // a missing value has no bar at all: Plotly would draw an empty one at zero, which reads as no change
  const bars = o.vals.map((_, k) => k).filter((k) => isFinite(o.vals[k])), pts = [];
  (o.reps || []).forEach((reps, k) => reps.forEach((r, q) => {
    if (isFinite(r)) pts.push({ x: k + (reps.length > 1 ? (q / (reps.length - 1) - 0.5) * w * 0.62 : 0), y: r, k, tip: `${o.cats[k]} · ${o.repLabels ? o.repLabels[q] : 'rep ' + (q + 1)}<br>log<sub>2</sub>FC = ${fmt(r)}` });
  }));
  draw(el, (W) => {
    const rot = narrow(W, n);
    return {
      data: [
        { type: 'bar', name: 'bars', x: bars, y: pick(o.vals, bars), width: w,
          marker: { color: bars.map((k) => alpha(o.colors[k], 0.7)), line: outline(hair()) }, error_y: o.err ? errorBars(pick(o.err, bars), 4) : undefined,
          hovertext: bars.map((k) => `<b>${o.cats[k]}</b><br>log<sub>2</sub>FC = ${fmt(o.vals[k])}` + (o.extra ? '<br>' + o.extra(k) : '')), hovertemplate: TIP },
        { type: 'scatter', mode: 'markers', name: 'replicates', x: pts.map((p) => p.x), y: pts.map((p) => p.y),
          marker: { size: 6, opacity: 1, color: pts.map((p) => o.colors[p.k]), line: outline(STYLE.pt) }, hovertext: pts.map((p) => p.tip), hovertemplate: TIP },
      ],
      layout: frame(W, (o.h || 300) + (rot ? 30 : 0), rot ? { b: 82 } : {}, {
        xaxis: catAxis(n, o.cats.map((c, k) => [k, c]), o.xlab, rot), yaxis: axis([lo, hi], o.ylab),
        shapes: [guide('h', 0, true)].concat(cut ? [guide('h', cut), guide('h', -cut)] : []),
      }),
    };
  });
}

/* ------------------------ scatter / volcano ----------------------- */
// A square plot of every protein, one trace per class so the classes keep their drawing order.
// o: x, y, cls, pal[{fill, op, r, stroke}], order, xr, yr, cap, xlab, ylab, vlines, hlines, maxSide,
//    tip(i), onClick(i), marks[{i,label}], boxes[{x, y, n, fill}], corners[{side:'l'|'r', n, fill}], fit, note
function scatter(el, o) {
  // points beyond the cap are drawn at it; their tooltips give the true values
  const at = (i) => (o.cap ? [Math.max(-o.cap.x, Math.min(o.cap.x, o.x[i])), Math.min(o.cap.y, o.y[i])] : [o.x[i], o.y[i]]);
  const trace = (name, ids, marker, more) => {
    const xy = ids.map(at);
    return Object.assign({ type: 'scatter', mode: 'markers', name, x: xy.map((p) => p[0]), y: xy.map((p) => p[1]), marker, customdata: ids, hovertext: ids.map(o.tip), hovertemplate: TIP }, more);
  };
  const groups = o.pal.map(() => []);
  for (let i = 0; i < o.x.length; i++) if (o.cls[i] >= 0 && isFinite(o.x[i]) && isFinite(o.y[i])) groups[o.cls[i]].push(i);
  const data = (o.order || o.pal.map((_, q) => q)).filter((k) => groups[k].length).map((k) => {
    const p = o.pal[k];
    return trace('class' + k, groups[k], { size: 2 * (p.r || 2.3), color: p.fill, opacity: p.op, line: p.stroke === false ? { width: 0 } : outline(STYLE.ptThin) });
  });
  // the picked protein: a larger point and its name in the colour of the point, in regular weight, over a white edge
  const marks = (o.marks || []).filter((m) => isFinite(o.x[m.i]) && isFinite(o.y[m.i])), markAt = data.length;
  if (marks.length) {
    const col = marks.map((m) => (o.pal[o.cls[m.i]] || {}).fill || '#fff');
    data.push(trace('mark', marks.map((m) => m.i), { size: 10, opacity: 1, color: col, line: outline(1.2) },
      { mode: 'markers+text', text: marks.map((m) => m.label), textposition: 'top right', textfont: { size: STYLE.fs, color: col, shadow: HALO } }));
  }
  // the name goes to whichever side of its point has room
  const follow = (gd) => {
    if (!marks.length) return null;
    const X = seen(gd, 'x'), Y = seen(gd, 'y');
    const pos = marks.map((m) => { const [x, y] = at(m.i); return ((Y.hi - y) / (Y.hi - Y.lo) * Y.len < 22 ? 'bottom ' : 'top ') + ((x - X.lo) / (X.hi - X.lo) < 0.7 ? 'right' : 'left'); });
    return Plotly.restyle(gd, { textposition: [pos] }, [markAt]);
  };
  draw(el, (W) => {
    const side = Math.min(W - 80, o.maxSide), l = 64 + (W - 80 - side) / 2, [x0, x1] = o.xr, [y0, y1] = o.yr;
    const label = (text, more) => Object.assign({ text, showarrow: false, font: { size: STYLE.fs, color: '#fff' }, borderpad: 3 }, more);
    // count boxes centred on a data position, kept inside the panel; they move with the region they count when zoomed
    const inside = (v, a, b, half) => { const d = half / side * (b - a); return Math.max(a + d, Math.min(b - d, v)); };
    const notes = (o.boxes || []).map((b) => label(String(b.n), { name: 'box', xref: 'x', yref: 'y', bgcolor: b.fill,
      x: inside(b.x, x0, x1, String(b.n).length * 3.8 + 8), y: inside(b.y, y0, y1, 14) }));
    // counts in the top corners stay there
    (o.corners || []).forEach((c) => notes.push(label(`<b>${c.n}</b>`, { name: 'count', xref: 'paper', yref: 'paper', x: c.side === 'r' ? 1 : 0, xanchor: c.side === 'r' ? 'right' : 'left',
      y: 1, yanchor: 'top', xshift: c.side === 'r' ? -6 : 6, yshift: -6, bgcolor: c.fill, bordercolor: '#000', borderwidth: STYLE.lw })));
    if (o.note) notes.push(label(o.note.text, { name: 'note', xref: 'paper', yref: 'paper', xanchor: 'left', x: (o.note.x - x0) / (x1 - x0), y: (o.note.y - y0) / (y1 - y0), font: { size: STYLE.fs, color: o.note.color } }));
    const shapes = (o.vlines || []).map((v) => guide('v', v)).concat((o.hlines || []).map((v) => guide('h', v)));
    if (o.fit) shapes.push({ type: 'line', name: 'fit', xref: 'x', yref: 'y', x0: o.fit.x0, y0: o.fit.y0, x1: o.fit.x1, y1: o.fit.y1, line: { color: o.fit.color, width: STYLE.lw * 4 } });
    return { data, follow, layout: frame(W, side + 62, { l, r: W - l - side }, { hoverdistance: 5, xaxis: axis(o.xr, o.xlab, belowPanel), yaxis: axis(o.yr, o.ylab), shapes, annotations: notes }) };
  });
  // A click opens the protein named in the tooltip (hoverdistance keeps that to points under the pointer). It waits a
  // moment, since the first half of a double-click, which zooms out, is also a click: a second press calls it off,
  // and opens nothing itself. Presses are told apart by their own time stamps, which hold on a slow computer too.
  if (o.onClick) {
    el.on('plotly_click', (e) => {
      const p = e.points && e.points[0]; clearTimeout(el._opening);
      if (p && p.customdata != null && !el._second) el._opening = setTimeout(() => o.onClick(p.customdata), 320);
    });
    if (!el._press) {
      el._press = (e) => { clearTimeout(el._opening); el._second = e.timeStamp - el._pressed < PLOT_OPTS.doubleClickDelay; el._pressed = e.timeStamp; };
      el.addEventListener('mousedown', el._press, true);
    }
  }
}
const VPAL = [{ fill: NS, op: 0.4 }, { fill: SIG_DOWN, op: 0.9 }, { fill: SIG_UP, op: 0.9 }, { fill: '#F58420', op: 0.9 }, { fill: EXPR, op: 0.95, r: 2.8 }];

// Axis extent over several comparisons, for shared axes. kind: 'wp' | 'rna'.
// RNA-seq has a handful of genes near -log10(padj) = 300 that would flatten everything else, so its axes stop
// at the 99.5th percentile of significance and the 99.9th of |fold change| (cap: true tells the chart to draw
// the genes beyond at the limit).
function extent(kind, conds) {
  const xs = [], ys = [];
  conds.forEach((c) => { const v = D.volcano(kind, c); for (let i = 0; i < v.n; i++) { const x = Math.abs(v.x[i]), y = v.y[i]; if (isFinite(x) && isFinite(y)) { xs.push(x); ys.push(y); } } });
  const q = (a, f) => { a.sort((u, w) => u - w); return a.length ? a[Math.min(a.length - 1, Math.floor(f * a.length))] : 0; };
  if (kind === 'rna') return { xm: Math.max(2, q(xs, 0.999)), ym: Math.max(5, q(ys, 0.995)), cap: true };
  return { xm: q(xs, 1), ym: q(ys, 1) };
}
// whole-dataset volcano. o: ds, cond, mark (symbol), setBit (highlight a gene set), onPick(sym), maxSide
function volcanoChart(el, o) {
  const v = D.volcano(o.ds, o.cond), ext = o.xm ? o : extent(o.ds, [o.cond]), xm = ext.xm, ym = ext.ym; let cls = v.cls, up = 0, down = 0;
  for (let i = 0; i < v.n; i++) { if (cls[i] === 2) up++; else if (cls[i] === 1) down++; }
  if (o.setBit != null) { cls = Int8Array.from(cls); for (let i = 0; i < v.n; i++) if ((D.setmask[i] >> o.setBit) & 1 && cls[i] > 0) cls[i] = 4; }
  const marks = [];
  if (o.mark) for (let i = 0; i < v.n; i++) if (v.symOf(i) === o.mark && isFinite(v.x[i])) marks.push({ i, label: v.label(i) });
  const what = { wp: 'protein expression', rna: 'mRNA' }[o.ds];
  scatter(el, {
    x: v.x, y: v.y, cls, pal: VPAL, order: [0, 1, 2, 4], maxSide: o.maxSide || 520,
    xr: [-xm * 1.08, xm * 1.08], yr: [0, ym * 1.1], cap: ext.cap ? { x: xm, y: ym } : null,
    xlab: `${what}, log_{2}(${o.cond}/M0)`, ylab: o.ds === 'rna' ? '−log_{10}(adjusted p-value)' : '−log_{10}(p-value)',
    vlines: [-v.cut, v.cut], hlines: [P05], marks: marks.slice(0, 12),
    corners: [{ side: 'l', n: down, fill: SIG_DOWN }, { side: 'r', n: up, fill: SIG_UP }],
    tip: (i) => `<b>${esc(v.label(i))}</b><br>log<sub>2</sub>FC = ${fmt(v.x[i])}<br>${o.ds === 'rna' ? 'padj' : 'p'} = ${fmtP(v.y[i])}`,
    onClick: o.onPick ? (i) => o.onPick(v.symOf(i)) : null,
  });
  return { up, down, v };
}

// RNA vs protein for one stimulus, after create_wp_rna_corr_plot in whole_proteome/wp_visualization.Rmd:
// protein on x, RNA on y, points at alpha 0.2 without outline, lm line, Pearson R, eight counts at the edges
const CROSS_COLS = { light: '#D3D3D3', dark: '#666666', teal: '#21918c', violet: '#440154', yellow: '#bade28' };
const CPAL = [CROSS_COLS.light, CROSS_COLS.yellow, CROSS_COLS.violet, CROSS_COLS.teal, CROSS_COLS.dark].map((fill) => ({ fill, op: 0.2, stroke: false }));
// axis limits as the R function sets them: x symmetric, y from its own minimum to its own maximum, all times 1.2
function crossExtent(conds) {
  let xm = 0, y0 = 0, y1 = 0;
  conds.forEach((c) => { const v = D.cross(c); for (let i = 0; i < v.n; i++) { if (v.cls[i] < 0) continue; xm = Math.max(xm, Math.abs(v.x[i])); y0 = Math.min(y0, v.y[i]); y1 = Math.max(y1, v.y[i]); } });
  return { xl: xm * 1.2, y0: y0 * 1.2, y1: y1 * 1.2 };
}
function crossChart(el, o) {
  const v = D.cross(o.cond), ext = o.xl ? o : crossExtent([o.cond]), xl = ext.xl, y0 = ext.y0, y1 = ext.y1;
  const q = { yl: 0, yr: 0, tl: 0, tr: 0, dl: 0, dr: 0, vd: 0, vu: 0 };
  let sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0, m = 0, xmin = Infinity, xmax = -Infinity;
  for (let i = 0; i < v.n; i++) {
    const k = v.cls[i]; if (k < 0) continue; const x = v.x[i], y = v.y[i];
    if (k === 1) q[x < 0 ? 'yl' : 'yr']++; else if (k === 3) q[x < 0 ? 'tl' : 'tr']++; else if (k === 4) q[x < 0 ? 'dl' : 'dr']++; else if (k === 2) q[y < 0 ? 'vd' : 'vu']++;
    sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y; m++; if (x < xmin) xmin = x; if (x > xmax) xmax = x;
  }
  const cxy = sxy - sx * sy / m, cxx = sxx - sx * sx / m, cyy = syy - sy * sy / m, slope = cxy / cxx, icpt = (sy - slope * sx) / m, r = cxy / Math.sqrt(cxx * cyy);
  const bx = xl * 0.915, top = y1 * 0.98, bot = y0 * 0.98, C = CROSS_COLS;
  const marks = []; if (o.mark && D.symIdx.has(o.mark) && v.cls[D.symIdx.get(o.mark)] >= 0) marks.push({ i: D.symIdx.get(o.mark), label: o.mark });
  scatter(el, {
    x: v.x, y: v.y, cls: v.cls, pal: CPAL, order: [0, 4, 2, 1, 3], maxSide: o.maxSide || 520,
    xr: [-xl, xl], yr: [y0, y1],
    xlab: `protein expression, log_{2}(${o.cond}/M0)`, ylab: `RNA expression, log_{2}(${o.cond}/M0)`,
    vlines: [-STYLE.cut, STYLE.cut], hlines: [-STYLE.cut, STYLE.cut], marks,
    fit: { x0: xmin, y0: icpt + slope * xmin, x1: xmax, y1: icpt + slope * xmax, color: C.dark },
    boxes: [
      { x: -bx, y: 0, n: q.yl, fill: C.yellow }, { x: bx, y: 0, n: q.yr, fill: C.yellow },
      { x: -bx, y: top, n: q.tl, fill: C.teal }, { x: bx, y: bot, n: q.tr, fill: C.teal },
      { x: -bx, y: bot, n: q.dl, fill: C.dark }, { x: bx, y: top, n: q.dr, fill: C.dark },
      { x: 0, y: bot, n: q.vd, fill: C.violet }, { x: 0, y: top, n: q.vu, fill: C.violet },
    ],
    note: { x: -xl * 0.95, y: y1 * 0.67, text: '<i>R</i> = ' + r.toFixed(2), color: C.dark },
    tip: (i) => `<b>${esc(v.label(i))}</b><br>protein log<sub>2</sub>FC = ${fmt(v.x[i])}<br>RNA log<sub>2</sub>FC = ${fmt(v.y[i])}`,
    onClick: o.onPick ? (i) => o.onPick(v.symOf(i)) : null,
  });
  return { q, r };
}

/* ------------------------ per-gene panels ------------------------- */
const sem = (a) => { const v = a.filter(isFinite); if (v.length < 2) return NaN; const mu = v.reduce((s, x) => s + x, 0) / v.length; return Math.sqrt(v.reduce((s, x) => s + (x - mu) * (x - mu), 0) / (v.length - 1) / v.length); };
const pick = (arr, idx) => idx.map((k) => arr[k]);
// conds: optional subset of stimuli to draw (defaults to all seven)
function wpBars(el, g, o = {}) {
  const idx = (o.conds || D.cond).map((c) => D.cond.indexOf(c));
  barChart(el, Object.assign({ cats: pick(D.cond, idx), vals: pick(g.wp.fc, idx), colors: pick(D.cond, idx).map((c) => COLS[c]),
    reps: pick(g.wp.reps, idx), repLabels: D.B.wpRepLabels, err: pick(g.wp.reps, idx).map(sem), cut: STYLE.cut,
    ylab: 'protein expression, log_{2}(stimulus/M0)', xlab: 'stimulus (vs M0)', extra: (k) => 'p = ' + fmtP(g.wp.lp[idx[k]]) }, o));
}
function rnaBars(el, g, o = {}) {
  const idx = (o.conds || D.cond).map((c) => D.cond.indexOf(c));
  barChart(el, Object.assign({ cats: pick(D.cond, idx), vals: pick(g.rna.fc, idx), colors: pick(D.cond, idx).map((c) => COLS[c]),
    reps: pick(g.rna.reps, idx), repLabels: D.B.rnaRepLabels, err: pick(g.rna.se, idx), cut: 1,
    ylab: 'mRNA, log_{2}(stimulus/M0)', xlab: 'stimulus (vs M0)', extra: (k) => 'padj = ' + fmtP(g.rna.lp[idx[k]]) }, o));
}
// cysteine reactivity: one dot per cysteine per stimulus, triangle = protein expression
function rcChart(el, g, o = {}) {
  const conds = (o.conds || D.rcCond).filter((c) => D.rcCond.includes(c)), idx = conds.map((c) => D.rcCond.indexOf(c));
  const all = [1.15, -1.15], STEP = 12, FILL = [SIG_UP, SIG_DOWN, UNCH];
  g.rc.res.forEach((r) => idx.forEach((j) => { if (isFinite(r.v[j])) all.push(r.v[j]); }));
  idx.forEach((j) => { if (isFinite(g.rc.wp[j])) all.push(g.rc.wp[j]); });
  const lo0 = Math.min(...all), hi0 = Math.max(...all), pad = (hi0 - lo0) * 0.1;
  // Residue labels follow the T cell portal: above a cysteine with higher reactivity, below one with lower.
  // Unlike there, a label never lands on a point: it steps past the column's other cysteines, so the names of a
  // tight group stack beyond it in the same top-to-bottom order as the points. Up to four each way, largest
  // first; more as zooming in makes room.
  const changed = (j, d, a, b, max) => g.rc.res.filter((r) => r.d[j] === d && r.v[j] >= a && r.v[j] <= b).sort((p, q) => Math.abs(q.v[j]) - Math.abs(p.v[j])).slice(0, max);
  const column = (j) => g.rc.res.map((r) => r.v[j]).concat(g.rc.wp[j]).filter(isFinite);
  const labels = (gd) => {
    const X = seen(gd, 'x'), Y = seen(gd, 'y'), px = (v) => (Y.hi - v) / (Y.hi - Y.lo) * Y.len;
    const maxChars = Math.max(4, Math.floor((X.len / (X.hi - X.lo) - 6) / 6.2)), max = Math.max(4, Math.round(4 * (gd._home[1] - gd._home[0]) / (Y.hi - Y.lo)));
    const short = (t) => (t.length > maxChars ? t.slice(0, maxChars - 1) + '…' : t);
    const out = [{ x: [], y: [], text: [] }, { x: [], y: [], text: [] }];
    idx.forEach((j, k) => {
      // everything the text must not sit on: the column's cysteines, its expression triangle, labels already placed
      const taken = column(j).map(px);
      [[1, -1], [2, 1]].forEach(([d, dir], t) => {
        let prev = null;
        changed(j, d, Y.lo, Y.hi, max).map((r) => ({ cy: px(r.v[j]), t: r.res })).sort((p, q) => dir * (p.cy - q.cy)).forEach((l) => {
          let y = l.cy + dir * 10.5;
          if (prev != null) y = dir < 0 ? Math.min(y, prev - STEP) : Math.max(y, prev + STEP);
          for (let moved = true; moved;) { moved = false; for (const q of taken) if (Math.abs(y - q) < 10) { y = q + dir * 10.5; moved = true; } }
          prev = y; taken.push(y);
          if (y < 5 || y > Y.len - 5) return;   // no room left in the panel: the tooltip names it
          out[t].x.push(k); out[t].y.push(Y.hi - y / Y.len * (Y.hi - Y.lo)); out[t].text.push(short(l.t));
        });
      });
    });
    const some = (a) => (a.length ? a : [null]);
    return Plotly.restyle(gd, { x: out.map((q) => some(q.x)), y: out.map((q) => some(q.y)), text: out.map((q) => some(q.text)) }, [4, 5]);
  };
  const points = (d, name, q) => {
    const p = []; idx.forEach((j, k) => g.rc.res.forEach((r) => { if (r.d[j] === d && isFinite(r.v[j])) p.push({ x: k, y: r.v[j], tip: `<b>${esc(g.sym)} ${esc(r.res)}</b> · ${conds[k]}<br>reactivity log<sub>2</sub>FC = ${fmt(r.v[j])}<br>${['unchanged', 'higher reactivity', 'lower reactivity'][d]}` }); }));
    // an empty class keeps its place in the legend
    if (!p.length) p.push({ x: null, y: null, tip: '' });
    return { type: 'scatter', mode: 'markers', name, legendgroup: name, showlegend: true, legendrank: q, x: p.map((v) => v.x), y: p.map((v) => v.y),
      marker: { size: 6.6, opacity: 0.9, color: FILL[q], line: outline(STYLE.pt) }, hovertext: p.map((v) => v.tip), hovertemplate: TIP };
  };
  // as in the repo's rc_dotplot: no jitter. Cysteines and the expression triangle share the stimulus position.
  const wpK = idx.map((_, k) => k).filter((k) => isFinite(g.rc.wp[idx[k]]));
  const data = [points(0, 'Unchanged', 2), points(2, 'Lower', 1), points(1, 'Higher', 0),
    { type: 'scatter', mode: 'markers', name: 'Protein expression', showlegend: true, legendrank: 3, x: wpK.length ? wpK : [null], y: wpK.length ? wpK.map((k) => g.rc.wp[idx[k]]) : [null],
      marker: { symbol: 'triangle-up', size: 10, opacity: 0.9, color: EXPR, line: outline(STYLE.pt) },
      hovertext: wpK.map((k) => `<b>${esc(g.sym)}</b> protein expression · ${conds[k]}<br>log<sub>2</sub>FC = ${fmt(g.rc.wp[idx[k]])}`), hovertemplate: TIP }]
    .concat(['Higher', 'Lower'].map((c, q) => ({ type: 'scatter', mode: 'text', name: 'residues' + c, legendgroup: c, showlegend: false, x: [null], y: [null], text: [''], textposition: 'middle center',
      textfont: { size: 11, color: FILL[q], shadow: HALO }, hoverinfo: 'skip' })));
  draw(el, (W) => {
    const rot = narrow(W, conds.length), t = legHeight(W, RC_NAMES), b = rot ? 82 : 50, H = (o.h || 300) + (rot ? 30 : 0) + t - 34, ih = H - t - b;
    let lo = lo0 - pad, hi = hi0 + pad;
    // the axis leaves room for the tallest stack above each column's highest point and below its lowest
    for (let pass = 0; pass < 2; pass++) idx.forEach((j) => {
      const v = column(j), room = (d) => { const m = changed(j, d, -Infinity, Infinity, 4).length; return m ? Math.min(0.4, (m * STEP + 8) / ih) : 0; }, up = room(1), dn = room(2);
      if (up) hi = Math.max(hi, (Math.max(...v) - up * lo) / (1 - up));
      if (dn) lo = Math.min(lo, (Math.min(...v) - dn * hi) / (1 - dn));
    });
    el._home = [lo, hi];
    return { data, follow: labels, layout: frame(W, H, { t, b }, {
      showlegend: true, legend: LEGEND, xaxis: catAxis(conds.length, conds.map((c, k) => [k, c]), 'stimulus (vs M0)', rot), yaxis: axis([lo, hi], 'cysteine reactivity, log_{2}(stimulus/M0)'),
      shapes: [guide('h', 0, true), guide('h', 1), guide('h', -1)].map(under) }) };
  });
}
// phosphosites, TLR4 vs M0, one bar per site in sequence order
function phChart(el, g, o = {}) {
  const sites = g.ph, n = sites.length, all = [1.15, -1.15], labels = D.B.phRepLabels, errs = sites.map((s) => sem(s.reps));
  sites.forEach((s, k) => {
    if (isFinite(s.fc)) { all.push(s.fc); if (isFinite(errs[k])) all.push(s.fc + errs[k], s.fc - errs[k]); }
    s.reps.forEach((r) => { if (isFinite(r)) all.push(r); });
  });
  let lo = Math.min(...all), hi = Math.max(...all); const pad = (hi - lo) * 0.08; lo -= pad; hi += pad;
  const rot = n > 5, MAXC = 14, name = sites.map((s) => (s.res.length > MAXC ? s.res.slice(0, MAXC - 1) + '…' : s.res));
  // Every site is named when the names fit, bw px apart. Otherwise only the significant ones are, strongest
  // first, skipping any that would collide; zooming in names the rest.
  const names = (bw, a, b) => {
    const ks = sites.map((_, k) => k).filter((k) => k >= a && k <= b);
    if (!rot || bw >= 15) return ks.map((k) => [k, name[k]]);
    const used = [];
    ks.filter((k) => sites[k].cls).sort((p, q) => Math.abs(sites[q].fc) - Math.abs(sites[p].fc)).forEach((k) => { if (used.every((u) => Math.abs(u - k) * bw >= 15)) used.push(k); });
    return used.sort((p, q) => p - q).map((k) => [k, name[k]]);
  };
  const follow = (gd) => {
    const X = seen(gd, 'x'), t = names(X.len / (X.hi - X.lo), X.lo, X.hi), text = t.map((q) => q[1]);
    if (text.join() === gd.layout.xaxis.ticktext.join()) return null;
    return Plotly.relayout(gd, { 'xaxis.tickvals': t.map((q) => q[0]), 'xaxis.ticktext': text });
  };
  draw(el, (W) => {
    // a bar per site with its SEM and the replicate channels, as the proteome panel draws a stimulus;
    // the channels keep a fixed left-to-right order (donor by donor), they are not jittered
    // a protein with one or two sites keeps bars about as wide as the seven-stimulus panels draw them
    const bw = (W - 80) / n, w = Math.min(STYLE.barW, 56 / bw), FILL = [UNCH, SIG_DOWN, SIG_UP];
    const size = 2 * (n > 40 ? 1.4 : n > 12 ? 2 : 3), data = [];
    [[2, 'Higher'], [1, 'Lower'], [0, 'Unchanged']].forEach(([cls, label]) => {
      const ks = sites.map((_, k) => k).filter((k) => sites[k].cls === cls), bars = ks.filter((k) => isFinite(sites[k].fc)), pts = [];
      ks.forEach((k) => sites[k].reps.forEach((r, q) => {
        if (isFinite(r)) pts.push({ x: k + (q / (sites[k].reps.length - 1) - 0.5) * w * 0.62, y: r, tip: `${esc(g.sym)} ${esc(sites[k].res)} · ${labels[q]}<br>log<sub>2</sub>(TLR4/M0) = ${fmt(r)}` });
      }));
      data.push({ type: 'bar', name: label, legendgroup: label, showlegend: true, width: w, x: bars.length ? bars : [null], y: bars.length ? bars.map((k) => sites[k].fc) : [null],
        marker: { color: alpha(FILL[cls], 0.7), line: outline(hair()) }, error_y: errorBars(bars.map((k) => errs[k]), Math.min(4, Math.max(2, bw * w) * 0.35)),
        hovertext: bars.map((k) => `<b>${esc(g.sym)} ${esc(sites[k].res)}</b><br>log<sub>2</sub>(TLR4/M0) = ${fmt(sites[k].fc)}<br>p = ${fmtP(sites[k].lp)}`), hovertemplate: TIP });
      data.push({ type: 'scatter', mode: 'markers', name: 'replicates', legendgroup: label, showlegend: false, x: pts.map((p) => p.x), y: pts.map((p) => p.y),
        marker: { size, opacity: 1, color: FILL[cls], line: outline(STYLE.pt) }, hovertext: pts.map((p) => p.tip), hovertemplate: TIP });
    });
    // long site names take room below the axis, so the plot grows to keep the bars readable
    const longest = Math.max(4, ...name.map((t) => t.length)), t = legHeight(W, RC_NAMES.slice(0, 3)), b = rot ? 34 + longest * 7 : 50;
    return { data, follow, layout: frame(W, Math.max(o.h || 300, t + b + 160), { t, b }, {
      showlegend: true, legend: LEGEND, xaxis: catAxis(n, names(bw, 0, n), 'phosphosite', rot), yaxis: axis([lo, hi], 'phosphorylation, log_{2}(TLR4/M0)'),
      shapes: [guide('h', 0, true), guide('h', 1), guide('h', -1)] }) };
  });
}

/* --------------------------- search box --------------------------- */
function mountSearch(input, list, onPick) {
  let items = [], act = -1;
  const render = () => {
    const q = input.value.trim();
    list.innerHTML = items.length
      ? items.map((it, k) => `<li class="suggestion${k === act ? ' active' : ''}" data-k="${k}"><span class="s-symbol">${esc(it.sym)}</span><span class="s-desc">${esc(it.desc)}</span><span class="s-badges">${it.mods.join(' · ')}</span></li>`).join('')
      : `<li class="no-match">No protein matches “${esc(q)}”. Try a gene symbol such as STAT4, or a UniProt accession.</li>`;
    list.hidden = !q;
  };
  const choose = (it) => { input.value = ''; items = []; list.hidden = true; input.blur(); onPick(it.sym); };
  input.addEventListener('input', () => { items = D.search(input.value); act = items.length ? 0 : -1; render(); });
  input.addEventListener('focus', () => { input.select(); if (input.value.trim()) list.hidden = false; });
  input.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowDown') { act = Math.min(items.length - 1, act + 1); render(); e.preventDefault(); }
    else if (e.key === 'ArrowUp') { act = Math.max(0, act - 1); render(); e.preventDefault(); }
    else if (e.key === 'Enter' && items[act]) choose(items[act]);
    else if (e.key === 'Escape') list.hidden = true;
  });
  list.addEventListener('mousedown', (e) => { const li = e.target.closest('li[data-k]'); if (li) { e.preventDefault(); choose(items[+li.dataset.k]); } });
  input.addEventListener('blur', () => setTimeout(() => { list.hidden = true; }, 150));
}
