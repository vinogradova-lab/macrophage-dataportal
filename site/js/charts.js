'use strict';
/* ------------------------------------------------------------------ *
 * Figure style. Colours, point outlines and bar widths are ported from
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

  // dataset-wide scatter data: ds = 'wp' | 'rna' | 'ph'
  function volcano(ds, cond) {
    if (ds === 'ph') {
      const m = phFc.length, cls = new Int8Array(m);
      for (let i = 0; i < m; i++) cls[i] = sigCls(phFc[i], phLp[i], 1);
      return { n: m, x: phFc, y: phLp, cls, cut: 1, symOf: (i) => B.phSym[B.phGene[i]], label: (i) => B.phSym[B.phGene[i]] + ' ' + B.phRes[i] };
    }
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
      if (ds === 'ph' && c !== 'TLR4') return { cond: c, up: null, down: null };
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
const SVGNS = 'http://www.w3.org/2000/svg';
function h(tag, attrs, parent, text) {
  const e = document.createElementNS(SVGNS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text != null) e.textContent = text;
  if (parent) parent.appendChild(e);
  return e;
}
// "log_{2}(TLR4/M0)" -> text with a subscript; dy offsets work in every browser
function rich(el, str) {
  let up = false;
  str.split(/(_\{[^}]*\})/).forEach((p) => {
    if (!p) return;
    const sub = p.startsWith('_{'), t = h('tspan', {}, el, sub ? p.slice(2, -1) : p);
    if (sub) { t.setAttribute('dy', 3); t.setAttribute('font-size', '70%'); up = true; }
    else if (up) { t.setAttribute('dy', -3); up = false; }
  });
}
function niceTicks(lo, hi, nt = 5) {
  const step0 = (hi - lo || 1) / nt, mag = Math.pow(10, Math.floor(Math.log10(step0))), nm = step0 / mag;
  const step = (nm < 1.5 ? 1 : nm < 3 ? 2 : nm < 7 ? 5 : 10) * mag, out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}
const tickLabel = (v) => String(+v.toFixed(2)).replace('-', '−');
/* tooltip: any element with data-tip, or a data-i point inside an svg that set _tip */
const tipEl = document.createElement('div');
tipEl.className = 'tip'; tipEl.hidden = true;
document.addEventListener('DOMContentLoaded', () => document.body.appendChild(tipEl));
document.addEventListener('mousemove', (e) => {
  const t = e.target.closest ? e.target.closest('[data-tip],[data-i]') : null;
  let html = null;
  if (t) {
    if (t.dataset.tip) html = t.dataset.tip;
    else { const s = t.closest('svg'); if (s && s._tip) html = s._tip(+t.dataset.i); }
  }
  if (!html) { tipEl.hidden = true; return; }
  tipEl.innerHTML = html; tipEl.hidden = false;
  const w = tipEl.offsetWidth, x = e.clientX + 14 + w > window.innerWidth ? e.clientX - w - 10 : e.clientX + 14;
  tipEl.style.left = x + 'px'; tipEl.style.top = (e.clientY + 12) + 'px';
});

// run fn now and again whenever the container's width changes
function draw(el, fn) {
  el._draw = fn; fn();
  if (!el._ro) {
    let w = el.clientWidth;
    el._ro = new ResizeObserver(() => { if (el.clientWidth && Math.abs(el.clientWidth - w) > 18) { w = el.clientWidth; el._draw(); } });
    el._ro.observe(el);
  }
}

/* --------------------------- chart frame -------------------------- */
function base(el, o) {
  const W = Math.max(200, o.w || el.clientWidth || 420);
  const m = Object.assign({ l: 64, r: 16, t: 12, b: 50 }, o.m);
  let iw = W - m.l - m.r, ih, left = m.l;
  if (o.square) { const side = Math.min(iw, o.maxSide || 1e9); left = m.l + (iw - side) / 2; iw = side; ih = side; }
  else ih = (o.h || 300) - m.t - m.b;
  const H = ih + m.t + m.b;
  el.innerHTML = '';
  const svg = h('svg', { xmlns: SVGNS, width: W, height: H, viewBox: `0 0 ${W} ${H}`, 'font-family': STYLE.font, 'font-size': STYLE.fs, fill: STYLE.ink, role: 'img' }, el);
  svg.style.display = 'block';
  const g = h('g', { transform: `translate(${left},${m.t})` }, svg);
  // grid lines sit under the data; there is no panel box and no tick marks
  const ax = h('g', { 'shape-rendering': 'crispEdges', stroke: STYLE.grid, 'stroke-width': 1, fill: 'none', class: 'grid' }, g);
  const plot = h('g', {}, g);
  const [x0, x1] = o.x || [0, 1], [y0, y1] = o.y;
  const X = (v) => (v - x0) / (x1 - x0) * iw, Y = (v) => ih - (v - y0) / (y1 - y0) * ih;
  (o.yTicks || niceTicks(y0, y1, o.ny || 5)).forEach((v) => {
    const y = Y(v); h('line', { x1: 0, x2: iw, y1: y, y2: y }, ax);
    h('text', { x: -8, y, dy: '0.35em', 'text-anchor': 'end' }, g, tickLabel(v));
  });
  if (o.cats) {
    o.cats.forEach((c, k) => {
      if (c === '') return;
      const x = (k + 0.5) / o.cats.length * iw;
      if (o.rot) h('text', { transform: `translate(${x + 4.5},${ih + 8}) rotate(-90)`, 'text-anchor': 'end' }, g, c);
      else h('text', { x, y: ih + 20, 'text-anchor': 'middle' }, g, c);
    });
  } else if (o.x) {
    niceTicks(x0, x1, o.nx || 5).forEach((v) => {
      const x = X(v); h('line', { x1: x, x2: x, y1: 0, y2: ih }, ax);
      h('text', { x, y: ih + 20, 'text-anchor': 'middle' }, g, tickLabel(v));
    });
  }
  if (o.xlab) rich(h('text', { x: iw / 2, y: ih + m.b - 8, 'text-anchor': 'middle', 'font-size': STYLE.fsTitle }, g), o.xlab);
  if (o.ylab) {
    const half = o.ylab.replace(/[_{}]/g, '').length * 6.9 / 2, cy = Math.max(ih / 2, half - m.t + 2);
    rich(h('text', { transform: `translate(${-m.l + 15},${cy}) rotate(-90)`, 'text-anchor': 'middle', 'font-size': STYLE.fsTitle }, g), o.ylab);
  }
  if (o.title) h('text', { x: iw / 2, y: -8, 'text-anchor': 'middle' }, g, o.title);
  const guide = (dir, v, dashed = true) => h('line', Object.assign(dir === 'h' ? { x1: 0, x2: iw, y1: Y(v), y2: Y(v) } : { x1: X(v), x2: X(v), y1: 0, y2: ih },
    { stroke: dashed ? STYLE.guide : STYLE.zero, 'stroke-width': 1, 'shape-rendering': 'crispEdges' }, dashed ? { 'stroke-dasharray': '6 4' } : { class: 'zero' }), plot);
  return { svg, g, plot, X, Y, iw, ih, W, H, guide };
}

/* legend drawn in the top margin; wraps to two rows in narrow panels. items = [{label, fill, shape}] */
const legW = (it) => 26 + it.label.length * 6.9;
const legRows = (el, items) => (items.reduce((s, it) => s + legW(it), 0) - 12 > Math.max(200, el.clientWidth || 420) - 80 ? 2 : 1);
function legendRow(c, items, rows = 1) {
  let x = 0, y = rows === 2 ? -35 : -17;
  items.forEach((it) => {
    if (rows === 2 && x > 0 && x + legW(it) - 12 > c.iw) { x = 0; y += 18; }
    if (it.shape === 'tri') h('path', { d: `M${x + 4},${y - 4.5} l4.5,8 h-9 z`, fill: it.fill, stroke: '#000', 'stroke-width': STYLE.pt }, c.g);
    else h('circle', { cx: x + 4, cy: y, r: 3.5, fill: it.fill, stroke: '#000', 'stroke-width': STYLE.pt }, c.g);
    h('text', { x: x + 13, y, dy: '0.35em' }, c.g, it.label);
    x += legW(it);
  });
}
const RC_LEGEND = [{ label: 'Higher', fill: SIG_UP }, { label: 'Lower', fill: SIG_DOWN }, { label: 'Unchanged', fill: UNCH }, { label: 'Protein expression', fill: EXPR, shape: 'tri' }];

// category labels turn vertical when a band is too narrow for "TLR1-2" at 13 px
const narrow = (el, n) => (Math.max(200, el.clientWidth || 420) - 80) / n < 50;
/* --------------------------- bar chart ---------------------------- */
// o: cats, vals, colors, reps[][], repLabels, err[], ylab, xlab, cut, h, unit
function barChart(el, o) {
  draw(el, () => {
    const n = o.cats.length, cut = o.cut || 0, all = [0, cut, -cut];
    o.vals.forEach((v, k) => { if (isFinite(v)) { all.push(v); if (o.err && isFinite(o.err[k])) all.push(v + o.err[k], v - o.err[k]); } });
    (o.reps || []).forEach((r) => r.forEach((v) => { if (isFinite(v)) all.push(v); }));
    let lo = Math.min(...all), hi = Math.max(...all); const pad = (hi - lo) * 0.08 || 0.1; lo -= pad; hi += pad;
    const rot = narrow(el, n);
    const c = base(el, { h: (o.h || 300) + (rot ? 30 : 0), y: [lo, hi], cats: o.cats, rot, xlab: o.xlab, ylab: o.ylab, m: Object.assign(rot ? { b: 82 } : {}, o.m), title: o.title });
    const bw = c.iw / n, w = bw * STYLE.barW;
    for (let k = 0; k < n; k++) {
      const v = o.vals[k], col = o.colors[k], cx = (k + 0.5) * bw;
      if (isFinite(v)) {
        const tipTxt = `<b>${o.cats[k]}</b><br>log<sub>2</sub>FC = ${fmt(v)}` + (o.extra ? '<br>' + o.extra(k) : '');
        h('rect', { x: cx - w / 2, y: c.Y(Math.max(v, 0)), width: w, height: Math.abs(c.Y(v) - c.Y(0)), fill: col, 'fill-opacity': 0.7,
          stroke: '#000', 'stroke-width': hair(), 'shape-rendering': 'crispEdges', 'data-tip': tipTxt }, c.plot);
        if (o.err && isFinite(o.err[k])) {
          const a = c.Y(v + o.err[k]), b = c.Y(v - o.err[k]);
          h('path', { d: `M${cx},${a}V${b}M${cx - 4},${a}h8M${cx - 4},${b}h8`, stroke: '#000', 'stroke-width': STYLE.lw, fill: 'none' }, c.plot);
        }
      }
      const reps = o.reps ? o.reps[k] : [];
      reps.forEach((r, q) => {
        if (!isFinite(r)) return;
        const jx = reps.length > 1 ? (q / (reps.length - 1) - 0.5) * w * 0.62 : 0;
        h('circle', { cx: cx + jx, cy: c.Y(r), r: 3, fill: col, stroke: '#000', 'stroke-width': STYLE.pt,
          'data-tip': `${o.cats[k]} · ${o.repLabels ? o.repLabels[q] : 'rep ' + (q + 1)}<br>log<sub>2</sub>FC = ${fmt(r)}` }, c.plot);
      });
    }
    c.guide('h', 0, false);
    if (cut) { c.guide('h', cut); c.guide('h', -cut); }
  });
}

/* ------------------------ scatter / volcano ----------------------- */
// o: x, y, cls, pal[{fill, op, r}], order, xr, yr, xlab, ylab, vlines, hlines, square, maxSide, h, tip(i), onClick(i),
//    marks[{i,label}], counts[{side:'l'|'r', n, fill}], diag
function scatter(el, o) {
  draw(el, () => {
    const c = base(el, { square: o.square, maxSide: o.maxSide, h: o.h, x: o.xr, y: o.yr, xlab: o.xlab, ylab: o.ylab, m: o.m, title: o.title });
    const [x0, x1] = o.xr, [y0, y1] = o.yr; let s = '';
    for (const k of (o.order || o.pal.map((_, q) => q))) {
      const p = o.pal[k];
      s += `<g fill="${p.fill}" fill-opacity="${p.op}" ` + (p.stroke === false ? 'stroke="none">' : `stroke="#000" stroke-opacity="${p.op}" stroke-width="${STYLE.ptThin}">`);
      for (let i = 0; i < o.x.length; i++) {
        let x = o.x[i], y = o.y[i];
        if (o.cap) { x = Math.max(-o.cap.x, Math.min(o.cap.x, x)); y = Math.min(o.cap.y, y); }
        if (o.cls[i] !== k || !(x >= x0 && x <= x1 && y >= y0 && y <= y1)) continue;
        s += `<circle data-i="${i}" cx="${c.X(x).toFixed(1)}" cy="${c.Y(y).toFixed(1)}" r="${p.r || 2.3}"/>`;
      }
      s += '</g>';
    }
    c.plot.innerHTML = s;
    (o.vlines || []).forEach((v) => c.guide('v', v));
    (o.hlines || []).forEach((v) => c.guide('h', v));
    if (o.fit) h('line', { x1: c.X(o.fit.x0), y1: c.Y(o.fit.y0), x2: c.X(o.fit.x1), y2: c.Y(o.fit.y1), stroke: o.fit.color, 'stroke-width': STYLE.lw * 4 }, c.g);
    // count boxes centred on a data position, kept inside the panel
    (o.boxes || []).forEach((b) => {
      const txt = String(b.n), w = txt.length * 7.6 + 10, x = Math.max(3, Math.min(c.iw - w - 3, c.X(b.x) - w / 2)), y = Math.max(3, Math.min(c.ih - 23, c.Y(b.y) - 10));
      h('rect', { x, y, width: w, height: 20, rx: 3, fill: b.fill }, c.g);
      h('text', { x: x + w / 2, y: y + 10, dy: '0.35em', 'text-anchor': 'middle', fill: '#fff' }, c.g, txt);
    });
    if (o.note) { const t = h('text', { x: c.X(o.note.x), y: c.Y(o.note.y), dy: '0.35em', fill: o.note.color }, c.g); h('tspan', { 'font-style': 'italic' }, t, o.note.it); h('tspan', {}, t, o.note.text); }
    (o.counts || []).forEach((ct, q) => {
      const txt = String(ct.n), w = txt.length * 8 + 10, row = ct.row || 0;
      const x = ct.side === 'r' ? c.iw - w - 6 : 6, y = 6 + row * 24;
      h('rect', { x, y, width: w, height: 20, rx: 2, fill: ct.fill, stroke: '#000', 'stroke-width': STYLE.lw }, c.g);
      h('text', { x: x + w / 2, y: y + 10, dy: '0.35em', 'text-anchor': 'middle', fill: '#fff', 'font-weight': 700 }, c.g, txt);
    });
    (o.marks || []).forEach((mk) => {
      let x = o.x[mk.i], y = o.y[mk.i]; if (!isFinite(x) || !isFinite(y)) return;
      if (o.cap) { x = Math.max(-o.cap.x, Math.min(o.cap.x, x)); y = Math.min(o.cap.y, y); }
      const px = c.X(Math.max(x0, Math.min(x1, x))), py = c.Y(Math.max(y0, Math.min(y1, y)));
      // the label takes the colour of its point, in regular weight, over a white outline
      const col = (o.pal[o.cls[mk.i]] || {}).fill || '#fff';
      h('circle', { cx: px, cy: py, r: 5, fill: col, stroke: '#000', 'stroke-width': 1.2, 'data-i': mk.i }, c.g);
      const right = px < c.iw * 0.7;
      h('text', { class: 'mark', x: px + (right ? 9 : -9), y: py - 7, 'text-anchor': right ? 'start' : 'end', fill: col,
        stroke: '#fff', 'stroke-width': 3, 'paint-order': 'stroke', 'stroke-linejoin': 'round' }, c.g, mk.label);
    });
    c.svg._tip = o.tip;
    if (o.onClick) { c.svg.style.cursor = 'pointer'; c.svg.addEventListener('click', (e) => { const t = e.target.closest('[data-i]'); if (t) o.onClick(+t.dataset.i); }); }
  });
}
const VPAL = [{ fill: NS, op: 0.4 }, { fill: SIG_DOWN, op: 0.9 }, { fill: SIG_UP, op: 0.9 }, { fill: '#F58420', op: 0.9 }, { fill: EXPR, op: 0.95, r: 2.8 }];

// Axis extent over several comparisons, for shared axes. kind: 'wp' | 'rna' | 'ph'.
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
  if (o.ds !== 'ph' && o.setBit != null) { cls = Int8Array.from(cls); for (let i = 0; i < v.n; i++) if ((D.setmask[i] >> o.setBit) & 1 && cls[i] > 0) cls[i] = 4; }
  const marks = [];
  if (o.mark) for (let i = 0; i < v.n; i++) if (v.symOf(i) === o.mark && isFinite(v.x[i])) marks.push({ i, label: v.label(i) });
  const what = { wp: 'protein expression', rna: 'mRNA', ph: 'phosphorylation' }[o.ds];
  scatter(el, {
    x: v.x, y: v.y, cls, pal: VPAL, order: [0, 1, 2, 4], square: true, maxSide: o.maxSide || 520, m: o.m,
    xr: [-xm * 1.08, xm * 1.08], yr: [0, ym * 1.1], cap: ext.cap ? { x: xm, y: ym } : null,
    xlab: `${what}, log_{2}(${o.cond}/M0)`, ylab: o.ds === 'rna' ? '−log_{10}(adjusted p-value)' : '−log_{10}(p-value)',
    vlines: [-v.cut, v.cut], hlines: [P05], marks: marks.slice(0, 12),
    counts: [{ side: 'l', n: down, fill: SIG_DOWN }, { side: 'r', n: up, fill: SIG_UP }],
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
    x: v.x, y: v.y, cls: v.cls, pal: CPAL, order: [0, 4, 2, 1, 3], square: true, maxSide: o.maxSide || 520, m: o.m,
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
    note: { x: -xl * 0.95, y: y1 * 0.67, it: 'R', text: ' = ' + r.toFixed(2), color: C.dark },
    tip: (i) => `<b>${v.label(i)}</b><br>protein log<sub>2</sub>FC = ${fmt(v.x[i])}<br>RNA log<sub>2</sub>FC = ${fmt(v.y[i])}`,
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
  draw(el, () => {
    const conds = (o.conds || D.rcCond).filter((c) => D.rcCond.includes(c)), idx = conds.map((c) => D.rcCond.indexOf(c));
    const all = [1.15, -1.15];
    g.rc.res.forEach((r) => idx.forEach((j) => { if (isFinite(r.v[j])) all.push(r.v[j]); }));
    idx.forEach((j) => { if (isFinite(g.rc.wp[j])) all.push(g.rc.wp[j]); });
    let lo = Math.min(...all), hi = Math.max(...all); const pad = (hi - lo) * 0.1; lo -= pad; hi += pad;
    const rot = narrow(el, conds.length), lr = legRows(el, RC_LEGEND), mt = lr === 2 ? 52 : 34, mb = rot ? 82 : 50, H = (o.h || 300) + (rot ? 30 : 0);
    // Residue labels follow the T cell portal: above a cysteine with higher reactivity, below one with lower.
    // Unlike there, a label never lands on a point: it steps past the column's other cysteines, so the names of a
    // tight group stack beyond it in the same top-to-bottom order as the points. Up to four each way, largest first.
    const STEP = 12, bwEst = (Math.max(200, el.clientWidth || 420) - 80) / conds.length, maxChars = Math.max(4, Math.floor((bwEst - 6) / 6.2));
    const short = (t) => (t.length > maxChars ? t.slice(0, maxChars - 1) + '…' : t);
    const named = idx.map((j) => {
      const pickDir = (d) => g.rc.res.filter((r) => r.d[j] === d && isFinite(r.v[j])).sort((p, q) => Math.abs(q.v[j]) - Math.abs(p.v[j])).slice(0, 4);
      const vals = g.rc.res.map((r) => r.v[j]).filter(isFinite).concat(isFinite(g.rc.wp[j]) ? [g.rc.wp[j]] : []);
      return { up: pickDir(1), down: pickDir(2), top: Math.max(...vals), bot: Math.min(...vals) };
    });
    // the axis leaves room for the tallest stack above each column's highest point and below its lowest
    for (let pass = 0; pass < 2; pass++) named.forEach((n) => {
      const fu = Math.min(0.4, (n.up.length * STEP + 8) / (H - mt - mb)), fd = Math.min(0.4, (n.down.length * STEP + 8) / (H - mt - mb));
      if (n.up.length) hi = Math.max(hi, (n.top - fu * lo) / (1 - fu));
      if (n.down.length) lo = Math.min(lo, (n.bot - fd * hi) / (1 - fd));
    });
    const c = base(el, { h: H, y: [lo, hi], cats: conds, rot, xlab: 'stimulus (vs M0)', ylab: 'cysteine reactivity, log_{2}(stimulus/M0)', m: Object.assign({ t: mt }, rot ? { b: mb } : {}, o.m) });
    const bw = c.iw / conds.length, FILL = [UNCH, SIG_UP, SIG_DOWN];
    c.guide('h', 0, false); c.guide('h', 1); c.guide('h', -1);
    // as in the repo's rc_dotplot: no jitter. Cysteines and the expression triangle share the stimulus position.
    [0, 2, 1].forEach((pass) => idx.forEach((j, k) => {
      const cx = (k + 0.5) * bw;
      g.rc.res.forEach((r) => {
        if (r.d[j] !== pass || !isFinite(r.v[j])) return;
        h('circle', { cx, cy: c.Y(r.v[j]), r: 3.3, fill: FILL[pass], 'fill-opacity': 0.9, stroke: '#000', 'stroke-width': STYLE.pt,
          'data-tip': `<b>${g.sym} ${r.res}</b> · ${conds[k]}<br>reactivity log<sub>2</sub>FC = ${fmt(r.v[j])}<br>${['unchanged', 'higher reactivity', 'lower reactivity'][pass]}` }, c.plot);
      });
    }));
    named.forEach((n, k) => {
      const j = idx[k], cx = (k + 0.5) * bw;
      // everything the text must not sit on: the column's cysteines, its expression triangle, labels already placed
      const taken = g.rc.res.filter((r) => isFinite(r.v[j])).map((r) => c.Y(r.v[j]));
      if (isFinite(g.rc.wp[j])) taken.push(c.Y(g.rc.wp[j]));
      const place = (list, dir, fill) => {
        let prev = null;
        list.map((r) => ({ cy: c.Y(r.v[j]), t: r.res })).sort((p, q) => dir * (p.cy - q.cy)).forEach((l) => {
          let y = l.cy + dir * 10.5;
          if (prev != null) y = dir < 0 ? Math.min(y, prev - STEP) : Math.max(y, prev + STEP);
          for (let moved = true; moved;) { moved = false; for (const t of taken) if (Math.abs(y - t) < 10) { y = t + dir * 10.5; moved = true; } }
          prev = y; taken.push(y);
          h('text', { class: 'res', x: cx, y, dy: '0.35em', 'text-anchor': 'middle', 'font-size': 11, fill, stroke: '#fff', 'stroke-width': 2.5, 'paint-order': 'stroke' }, c.plot, short(l.t));
        });
      };
      place(n.up, -1, SIG_UP); place(n.down, 1, SIG_DOWN);
    });
    idx.forEach((j, k) => {
      if (!isFinite(g.rc.wp[j])) return;
      const cx = (k + 0.5) * bw, cy = c.Y(g.rc.wp[j]);
      h('path', { d: `M${cx},${cy - 5} l5,9 h-10 z`, fill: EXPR, 'fill-opacity': 0.9, stroke: '#000', 'stroke-width': STYLE.pt,
        'data-tip': `<b>${g.sym}</b> protein expression · ${conds[k]}<br>log<sub>2</sub>FC = ${fmt(g.rc.wp[j])}` }, c.plot);
    });
    legendRow(c, RC_LEGEND, lr);
  });
}
// phosphosites, TLR4 vs M0, one bar per site in sequence order
function phChart(el, g, o = {}) {
  draw(el, () => {
    const sites = g.ph, n = sites.length, all = [1.15, -1.15], labels = D.B.phRepLabels;
    const errs = sites.map((s) => sem(s.reps));
    sites.forEach((s, k) => {
      if (isFinite(s.fc)) { all.push(s.fc); if (isFinite(errs[k])) all.push(s.fc + errs[k], s.fc - errs[k]); }
      s.reps.forEach((r) => { if (isFinite(r)) all.push(r); });
    });
    let lo = Math.min(...all), hi = Math.max(...all); const pad = (hi - lo) * 0.08; lo -= pad; hi += pad;
    // past 22 sites only the significant ones are named, strongest first, skipping any that would collide
    const rot = n > 5, bw0 = (Math.max(200, el.clientWidth || 420) - 80) / n, used = [];
    let cats = sites.map((s) => s.res);
    if (n > 22) {
      cats = sites.map(() => '');
      sites.map((s, k) => ({ s, k })).filter((q) => q.s.cls).sort((a, b) => Math.abs(b.s.fc) - Math.abs(a.s.fc)).forEach((q) => {
        const x = q.k * bw0; if (used.every((u) => Math.abs(u - x) >= 15)) { used.push(x); cats[q.k] = q.s.res; }
      });
    }
    const longest = Math.max(4, ...cats.map((t) => t.length));
    const c = base(el, { h: o.h || 300, y: [lo, hi], cats, rot, xlab: 'phosphosite', ylab: 'phosphorylation, log_{2}(TLR4/M0)',
      m: Object.assign({ t: 34, b: rot ? Math.min(130, 34 + longest * 7) : 50 }, o.m) });
    // a bar per site with its SEM and the replicate channels, as the proteome panel draws a stimulus;
    // the channels keep a fixed left-to-right order (donor by donor), they are not jittered
    // a protein with one or two sites keeps bars about as wide as the seven-stimulus panels draw them
    const bw = c.iw / n, w = Math.max(2, Math.min(56, bw * STYLE.barW)), FILL = [UNCH, SIG_DOWN, SIG_UP];
    const pr = n > 40 ? 1.4 : n > 12 ? 2 : 3, cap = Math.min(4, w * 0.35);
    sites.forEach((s, k) => {
      const cx = (k + 0.5) * bw, col = FILL[s.cls];
      if (isFinite(s.fc)) {
        h('rect', { x: cx - w / 2, y: c.Y(Math.max(s.fc, 0)), width: w, height: Math.abs(c.Y(s.fc) - c.Y(0)), fill: col, 'fill-opacity': 0.7,
          stroke: '#000', 'stroke-width': hair(), 'shape-rendering': 'crispEdges',
          'data-tip': `<b>${g.sym} ${esc(s.res)}</b><br>log<sub>2</sub>(TLR4/M0) = ${fmt(s.fc)}<br>p = ${fmtP(s.lp)}` }, c.plot);
        if (isFinite(errs[k])) {
          const a = c.Y(s.fc + errs[k]), b = c.Y(s.fc - errs[k]);
          h('path', { d: `M${cx},${a}V${b}M${cx - cap},${a}h${2 * cap}M${cx - cap},${b}h${2 * cap}`, stroke: '#000', 'stroke-width': STYLE.lw, fill: 'none' }, c.plot);
        }
      }
      s.reps.forEach((r, q) => {
        if (!isFinite(r)) return;
        h('circle', { class: 'rep', cx: cx + (q / (s.reps.length - 1) - 0.5) * w * 0.62, cy: c.Y(r), r: pr, fill: col, stroke: '#000', 'stroke-width': STYLE.pt,
          'data-tip': `${g.sym} ${esc(s.res)} · ${labels[q]}<br>log<sub>2</sub>(TLR4/M0) = ${fmt(r)}` }, c.plot);
      });
    });
    c.guide('h', 0, false); c.guide('h', 1); c.guide('h', -1);
    legendRow(c, RC_LEGEND.slice(0, 3), 1);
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
