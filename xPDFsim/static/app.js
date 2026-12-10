import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const $ = (id) => document.getElementById(id);
// opened structures; every entry keeps its CIF text, structure and calculated histograms
const S = {
  entries: [], active: null, conv: 'G', rad: 'xray', sigma: 0.1, bmode: 'constant', d1: 0, d2: 0, qb: 0, bc: [0, 0, 0], showHist: false, ff: true, term: false, qmax: 25, hl: null, hlWidth: 0.1, hlMin: 0.1, hlRod: 0.2, hlGlow: 1, hlCount: Infinity, hlDim: 0.38, hlGroup: 0.03, dragMode: 'zoom', seen: new Set(),
  hiddenBy: { xray: new Set(), neutron: new Set(), electron: new Set() },
  showRef: false, xr: null, sc: [1, 1, 1],
};
// the version of xPDFsim, written into the page by the server or the static build (version.stamp_version)
S.version = document.documentElement.dataset.version;
if (S.version) $('version').textContent = `v${S.version}`;
// curves hidden in the plot, kept separately for X-rays, neutrons and electrons
Object.defineProperty(S, 'hidden', { get: () => S.hiddenBy[S.rad] });
let nextId = 1;
const PALETTE = ['#4e79a7', '#f28e2b', '#e15759', '#76b7b2', '#59a14f', '#edc948', '#b07aa1',
  '#ff9da7', '#9c755f', '#bab0ac', '#86bcb6', '#d37295', '#fabfd2', '#8cd17d', '#499894', '#f1ce63'];
const INK = '#1d2330';
const OUT_STEP = 0.02;          // Å, grid of the broadened curves (as in the command line tool)
const MIN_BAR_PX = 4;           // minimum width of a histogram bar on screen
// histogram bars are translucent so that overlapping bars stay visible; the total, drawn behind
// its partials, is lighter (light grey)
const barOpacity = (c) => (c.total ? 0.22 : 0.55);

// Real-space functions of Peterson, Olds, McDonnell & Page, J. Appl. Cryst. 54, 317 (2021), Table 4,
// with the corrigendum by Peterson & Keen, J. Appl. Cryst. 54, 1542 (2021). All are derived from the
// weighted radial distribution function R(r); ⟨b⟩² is the value at Q = 0, in barn for X-rays (b = Z·rₑ)
// and neutrons, in Å² for electrons (b = f_e(0) in Å; 1 Å² = 10⁸ barn). Every function except N(r) is linear in R(r): X(r) = a(r)·R(r) + c(r)·W, where
// W = 1 for the total and the Faber–Ziman weight of the pair for a partial (Appendices A1 and F).
// 'lim' gives the low-r and high-r limits of Table 4.
const PI4 = 4 * Math.PI;
const CONV = {
  R: {
    name: 'R(r)', file: 'R_r', unit: 'Å⁻¹', legend: 'left',
    terms: () => [1, 0], lim: (r, rho) => [0, PI4 * rho * r * r],
    formula: '<var>R</var>(<var>r</var>) = 1/<var>N</var> Σ<sub>μν</sub> <var>b</var><sub>μ</sub><var>b</var><sub>ν</sub>/⟨<var>b</var>⟩² δ(<var>r</var> − <var>r</var><sub>μν</sub>)', eq: 'eq. 15',
    note: 'weighted radial distribution function',
  },
  rho: {
    name: 'ρ(r)', file: 'rho_r', unit: 'Å⁻³', legend: 'right',
    terms: (r) => [1 / (PI4 * r * r), 0], lim: (r, rho) => [0, rho], inv2: true,
    formula: '<var>ρ</var>(<var>r</var>) = <var>R</var>(<var>r</var>) / 4π<var>r</var>²', eq: 'eq. 16', note: 'density function',
  },
  g: {
    name: 'g(r)', file: 'g_r', unit: '', legend: 'right',
    terms: (r, rho) => [1 / (PI4 * rho * r * r), 0], lim: () => [0, 1], inv2: true,
    formula: '<var>g</var>(<var>r</var>) = <var>ρ</var>(<var>r</var>)/<var>ρ</var>₀ = <var>R</var>(<var>r</var>) / 4π<var>ρ</var>₀<var>r</var>²', eq: 'eq. 22', note: 'pair distribution function (recommended)',
  },
  GK: {
    name: 'G_K(r)', file: 'GK_r', unit: 'barn', legend: 'right',
    terms: (r, rho, b2) => [b2 / (PI4 * rho * r * r), -b2], lim: (r, rho, b2) => [-b2, 0], inv2: true,
    formula: '<var>G</var><sub>K</sub>(<var>r</var>) = ⟨<var>b</var>⟩² [<var>g</var>(<var>r</var>) − 1]', eq: 'eq. 26', note: 'total radial distribution function (Keen 2001)',
  },
  G: {
    name: 'G(r)', file: 'G_r', unit: 'Å⁻²', legend: 'right',
    terms: (r, rho) => [1 / r, -PI4 * rho * r], lim: (r, rho) => [-PI4 * rho * r, 0],
    formula: '<var>G</var>(<var>r</var>) = 4π<var>r</var> [<var>ρ</var>(<var>r</var>) − <var>ρ</var>₀] = <var>R</var>(<var>r</var>)/<var>r</var> − 4π<var>ρ</var>₀<var>r</var>', eq: 'eq. 19', note: 'reduced pair distribution function (recommended)',
  },
  D: {
    name: 'D(r)', file: 'D_r', unit: 'barn Å⁻²', legend: 'right',
    terms: (r, rho, b2) => [b2 / r, -PI4 * rho * b2 * r], lim: (r, rho, b2) => [-PI4 * rho * b2 * r, 0],
    formula: '<var>D</var>(<var>r</var>) = ⟨<var>b</var>⟩² <var>G</var>(<var>r</var>)', eq: 'eq. 28', note: 'differential correlation function',
  },
  T: {
    name: 'T(r)', file: 'T_r', unit: 'barn Å⁻²', legend: 'left',
    terms: (r, rho, b2) => [b2 / r, 0], lim: (r, rho, b2) => [0, PI4 * rho * b2 * r],
    formula: '<var>T</var>(<var>r</var>) = ⟨<var>b</var>⟩² <var>R</var>(<var>r</var>)/<var>r</var> = ⟨<var>b</var>⟩² [<var>G</var>(<var>r</var>) + 4π<var>ρ</var>₀<var>r</var>]', eq: 'eqs. 29, 32', note: 'total correlation function',
  },
  N: {
    name: 'N(r)', file: 'N_r', unit: '', legend: 'left', totalOnly: true,
    lim: (r, rho) => [0, (PI4 / 3) * rho * r ** 3],
    formula: '<var>N</var>(<var>r</var>) = ∫₀<sup><var>r</var></sup> RDF(<var>r</var>′) d<var>r</var>′', eq: 'eq. 31', note: 'coordination number (unweighted, total only)',
  },
};
// function names such as 'G_K(r)' with italic variables (<var>) and the subscript, for HTML and SVG
const nameParts = (n) => n.match(/^(.)(?:_(\w))?\((.)\)$/);
const nameHtml = (n) => {
  const [, f, sub, v] = nameParts(n);
  return `<var>${f}</var>${sub ? `<sub>${sub}</sub>` : ''}(<var>${v}</var>)`;
};
const nameSvg = (n) => {
  const [, f, sub, v] = nameParts(n);
  const it = (x) => `<tspan font-style="italic">${x}</tspan>`;
  return `${it(f)}${sub ? `<tspan baseline-shift="sub" font-size="75%">${sub}</tspan>` : ''}(${it(v)})`;
};

// ------------------------------------------------------------------ API
// the static build (xPDFsim-gui --build-static) has no server: Python runs in the browser (local.js)
const STATIC_BUILD = document.documentElement.dataset.mode === 'static';
let local = null;
async function api(path, body) {
  if (STATIC_BUILD) {
    local ??= import('./local.js').then((m) => m.start());
    const j = await (await local)(path, body);
    if (j.error) throw new Error(j.error);
    return j;
  }
  const r = await fetch(path, {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body),
  });
  const j = await r.json();
  if (j.error) throw new Error(j.error);
  return j;
}
function fail(e) { console.error(e); alert(e.message || e); }
// every text that comes from a structure file or the server is escaped before it is put into HTML
const ESC = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;', '`': '&#96;' };
const esc = (v) => String(v).replace(/[&<>"'`]/g, (c) => ESC[c]);

// ------------------------------------------------------------------ loading
function calcSettings() { return { r_max: +$('rMax').value, dr: +$('binWidth').value }; }

async function openFiles(files) {
  for (const f of files) {
    try { await loadText(f.name, await f.text()); } catch (e) { fail(e); }
  }
}

// name: shown for files with a single structure (default: the file name without extension)
async function loadText(file, text, name = file.replace(/\.cif$/i, '')) {
  const placeholder = { id: nextId++, file, name, loading: true };
  S.entries.push(placeholder);
  renderEntries();
  try {
    const r = await api('/api/load', { text, ...calcSettings() });
    if (r.version) { S.version = r.version; S.citation = r.citation; }
    const added = r.structures.map((s) => ({
      id: nextId++, file, text, block: s.block, blockName: s.name, name: r.structures.length > 1 ? s.name : name,
      st: s.structure, pdf: s.pdf, warnings: r.warnings, deut: s.pdf.neutron.d_natural ?? D_NATURAL,
    }));
    S.entries.splice(S.entries.indexOf(placeholder), 1, ...added);
    activate(added[0]);
    return added[0];
  } catch (e) {
    S.entries.splice(S.entries.indexOf(placeholder), 1);
    renderEntries();
    throw e;
  }
}

function activate(entry) {
  S.active = entry;
  S.xr = null;
  S.hl = null;
  $('readout').hidden = true;
  if (entry) {
    $('rMax').value = entry.pdf.r_max;
    $('binWidth').value = entry.pdf.dr;
    // every structure keeps its own supercell; a new one shows one unit cell
    entry.sc = entry.sc || [1, 1, 1];
    S.sc = entry.sc;
  }
  $('deut').value = entry ? entry.deut : D_NATURAL;
  showSupercell();
  // element pairs with hydrogen are hidden at first for X-rays, where H scatters weakly; for
  // neutrons, where H scatters strongly, they are shown
  if (entry) Object.keys(entry.pdf.partials).forEach((l) => {
    if (S.seen.has(l)) return;
    S.seen.add(l);
    if (l.split('-').some((el) => el === 'H' || el === 'D')) { S.hiddenBy.xray.add(l); S.hiddenBy.electron.add(l); }
  });
  renderEntries();
  renderStructInfo();
  renderCalcInfo();
  buildScene();
  frameCamera();
  renderCurveList();
  updatePdf(false);
}

function closeEntry(entry) {
  const k = S.entries.indexOf(entry);
  S.entries.splice(k, 1);
  if (S.active === entry) activate(S.entries[Math.min(k, S.entries.length - 1)] || null);
  else renderEntries();
}

function renderEntries() {
  const list = $('structList');
  list.hidden = !S.entries.length;
  list.replaceChildren(...S.entries.map((e) => {
    const item = document.createElement('div');
    item.className = `sitem${e === S.active ? ' active' : ''}${e.loading ? ' loading' : ''}`;
    item.innerHTML = `<button class="pick" title="${esc(e.file)}"><span class="mark${e.loading || e.calculating ? ' running' : ''}"></span>
      <span class="nm">${esc(e.name)}</span><span class="file">${esc(e.file)}</span></button>
      <button class="x" title="close">×</button>`;
    if (!e.loading) {
      item.querySelector('.pick').onclick = () => { if (e !== S.active) activate(e); };
      item.querySelector('.x').onclick = () => closeEntry(e);
    }
    return item;
  }));
}

// Hermann–Mauguin symbol as it is typeset: letters in italics, screw axes with a subscript
// ('21' → 2₁), rotoinversions with an overbar ('-3' → 3̄); full monoclinic symbols are shortened
// ('P 1 21/c 1' → P2₁/c). CIF symbols separate the parts by spaces; a compact symbol (e.g. 'Pbca',
// 'P2_1/c', 'Fm-3m') is split after the lattice letter.
function spaceGroupHtml(symbol) {
  if (!symbol) return '–';
  let tokens = symbol.trim().split(/\s+/);
  if (tokens.length === 1) {
    const m = symbol.trim().match(/^([A-Za-z])(.*)$/);
    if (!m) return esc(symbol);
    tokens = [m[1], ...(m[2].match(/-?\d(?:_\d)?(?:\/[a-z])?|[a-z](?:\/[a-z])?|:\S+/g) || [])];
  }
  const [lattice, ...rest] = tokens;
  const origin = rest.filter((t) => t.startsWith(':'));          // origin choice, e.g. ':2'
  let axes = rest.filter((t) => !t.startsWith(':'));
  if (axes.length === 3 && axes.filter((t) => t === '1').length === 2) axes = axes.filter((t) => t !== '1');
  const part = (p) => {
    const m = p.match(/^(-?)(\d)_?(\d)?$/);
    if (!m) return `<var>${esc(p)}</var>`;
    return `${m[1] ? `<span class="bar">${m[2]}</span>` : m[2]}${m[3] ? `<sub>${m[3]}</sub>` : ''}`;
  };
  const axis = (t) => t.split('/').map(part).join('/');
  return `<var>${esc(lattice)}</var>${axes.map(axis).join('')}${origin.length ? ` <span class="muted">${esc(origin.join(' '))}</span>` : ''}`;
}

function renderStructInfo() {
  const e = S.active;
  $('warnings').innerHTML = e ? e.warnings.map((w) => `<div class="warn">${esc(w)}</div>`).join('') : '';
  if (!e) { $('structInfo').innerHTML = 'Load a CIF file to start.'; $('structInfo').className = 'muted'; return; }
  const st = e.st, f = (v, n) => v.toFixed(n);
  const formula = esc(st.formula).replace(/(\d+(\.\d+)?)/g, '<sub>$1</sub>');
  $('structInfo').className = '';
  $('structInfo').innerHTML = `<div class="kv">
    <span>formula</span><span>${formula}</span>
    <span>space group</span><span>${spaceGroupHtml(st.space_group)}</span>
    <span>a, b, c</span><span class="num">${st.abc.map((v) => f(v, 3)).join(', ')} Å</span>
    <span>α, β, γ</span><span class="num">${st.angles.map((v) => f(v, 2)).join(', ')}°</span>
    <span>volume</span><span class="num">${f(st.volume, 1)} Å³</span>
    <span>sites</span><span class="num">${st.atoms.length} in the cell${st.ordered ? '' : ', <b>disordered</b>'}</span>
    <span>displacement</span><span>${(() => {
      const { parts, missing } = adpText(st.adp);
      if (!st.adp.none) return `${parts.join(', ')} (all sites)`;
      if (st.adp.none === st.adp.sites) return '<b>no displacement parameters</b> (constant σ)';
      return `${parts.join(', ')}; <b>none for ${missing}</b>`;
    })()}</span>
    ${e.source ? `<span>source</span><span>COD ${esc(e.source.cod)}; ${esc(e.source.reference)}
      (<a href="https://doi.org/${encodeURI(e.source.doi)}" target="_blank" rel="noopener">doi</a>)${e.source.note ? `; ${esc(e.source.note)}` : ''}</span>` : ''}
  </div>`;
}

// ------------------------------------------------------------------ calculation
function calcChanged() {
  const e = S.active;
  if (!e) return false;
  const { r_max, dr } = calcSettings();
  return r_max !== e.pdf.r_max || dr !== e.pdf.dr;
}
function renderCalcInfo() {
  const e = S.active;
  $('calc').disabled = !e || e.calculating || !calcChanged();
  $('calc').textContent = e && calcChanged() ? 'Recalculate PDF' : 'Calculate PDF';
  $('progress').hidden = !(e && e.calculating);
  if (!e) { $('calcInfo').textContent = ''; return; }
  const p = e.pdf;
  $('calcInfo').innerHTML = `Calculated up to ${p.r_max} Å with ${p.dr} Å bins in ${p.seconds} s on the unit cell
    (${+p.n_atoms.toFixed(3)} atoms); ρ₀ = ${p.rho.toFixed(5)} Å⁻³.${calcChanged() ? '<br><b>The settings above differ: recalculate to apply them.</b>' : ''}`;
}
['rMax', 'binWidth'].forEach((id) => { $(id).oninput = renderCalcInfo; });

$('calc').onclick = async () => {
  const e = S.active;
  if (!e) return;
  e.calculating = true;
  renderCalcInfo(); renderEntries();
  try {
    const { pdf } = await api('/api/pdf', { text: e.text, block: e.block, ...calcSettings() });
    e.pdf = pdf;
    e.dist = e.Rtot = e.pairCache = null;
    if (e === S.active) {
      if (S.xr && S.xr[1] > pdf.r_max) S.xr = null;
      if (S.hl && S.hl.r > pdf.r_max) S.hl = null;
      updatePdf(false);
      updateHighlight();
    }
  } catch (err) { fail(err); } finally {
    e.calculating = false;
    renderEntries();
    if (e === S.active) renderCalcInfo();
  }
};

// ------------------------------------------------------------------ PDF maths
// histograms -> chosen convention -> broadened curves on the display grid (and the histograms themselves)
// weights of the chosen radiation. The histograms are calculated with X-ray weights; a neutron
// partial is the X-ray one times the ratio of the bb factors (b_i b_j / <b>^2) of the pair.
// The neutron weights are calculated here, as b of H depends on the deuteration of the structure
// (percentage of D among the H atoms): linear from natural H (with its natural D content) to D.
const D_NATURAL = 0.015;
const hasHydrogen = (e) => !!(e && e.pdf.neutron.fraction && e.pdf.neutron.fraction.H > 0);
// Electrons: b = f_e(0) = 2 Σ aᵢ of the form factor of Lobato & Van Dyck, in Å, so ⟨b⟩² is in Å²
// (10⁸ barn): in barn, D(r), G_K(r) and T(r) of electrons would be of the order of 10⁹.
// The functions in barn are then given in Å² instead.
const unitOf = (conv, rad) => (rad === 'electron' ? conv.unit.replace('barn', 'Å²') : conv.unit);
function radiationWeights(entry, rad) {
  const pdf = entry.pdf;
  if (rad === 'electron') return electronWeights(pdf);
  if (rad !== 'neutron') return { weights: pdf.weights, mean_b2: pdf.mean_b2, scale: () => 1 };
  const n = pdf.neutron;
  if (n.error) return { error: n.error };
  const b = { ...n.b };
  if ('H' in b) b.H = n.b.H + (entry.deut - n.d_natural) / (100 - n.d_natural) * (n.b_D - n.b.H);
  const meanB = Object.entries(n.fraction).reduce((sum, [el, c]) => sum + c * b[el], 0);
  if (Math.abs(meanB) < 1e-6) return { error: 'The average neutron scattering length of the structure is zero at this deuteration, so the normalised functions are not defined.' };
  const weights = {};
  Object.keys(pdf.weights).forEach((l) => {
    const [e1, e2] = l.split('-');
    const bb = b[e1] * b[e2] / (meanB * meanB);
    weights[l] = { bb, W: (e1 === e2 ? 1 : 2) * n.fraction[e1] * n.fraction[e2] * bb };
  });
  return { weights, mean_b2: meanB * meanB / 100, meanB, bH: b.H || 0, scale: (l) => weights[l].bb / pdf.weights[l].bb };
}
function electronWeights(pdf) {
  const E = pdf.electron;
  if (E.error) return { error: E.error };
  const b = Object.fromEntries(Object.entries(E.f).map(([el, [a]]) => [el, 2 * a.reduce((s, x) => s + x, 0)]));
  const meanB = Object.entries(E.fraction).reduce((sum, [el, c]) => sum + c * b[el], 0);
  const weights = {};
  Object.keys(pdf.weights).forEach((l) => {
    const [e1, e2] = l.split('-');
    const bb = b[e1] * b[e2] / (meanB * meanB);
    weights[l] = { bb, W: (e1 === e2 ? 1 : 2) * E.fraction[e1] * E.fraction[e2] * bb };
  });
  return { weights, mean_b2: meanB * meanB, meanB, scale: (l) => weights[l].bb / pdf.weights[l].bb };
}
function transform(entry, conv, rad) {
  const pdf = entry.pdf, n = pdf.n, rho = pdf.rho;
  const r = Float64Array.from({ length: n }, (_, k) => pdf.r0 + k * pdf.dr);
  const labels = Object.keys(pdf.partials);
  if (CONV[conv].totalOnly) {
    // N(r): integral of the unweighted RDF(r) (eq. 14) up to the bin centres
    const rdf = new Float64Array(n);
    labels.forEach((l) => pdf.partials[l].forEach((y, k) => { rdf[k] += y / pdf.weights[l].bb; }));
    let sum = 0;
    const N = rdf.map((y) => { sum += y; return (sum - y / 2) * pdf.dr; });
    return { r, curves: [{ label: 'total', color: INK, total: true, y: N }] };
  }
  const { weights, mean_b2, scale } = radiationWeights(entry, rad);
  const partials = Object.fromEntries(labels.map((l) => [l, Float64Array.from(pdf.partials[l], (y) => y * scale(l))]));
  const total = new Float64Array(n);
  labels.forEach((l) => partials[l].forEach((y, k) => { total[k] += y; }));
  const terms = Array.from(r, (x) => CONV[conv].terms(x, rho, mean_b2));
  const apply = (y, W) => Float64Array.from(y, (v, k) => terms[k][0] * v + terms[k][1] * W);
  // W is kept for broadening, which leaves the smooth term c(r)·W unchanged
  const curves = labels.map((l, i) => ({ label: l, color: PALETTE[i % PALETTE.length], W: weights[l].W, y: apply(partials[l], weights[l].W) }));
  curves.push({ label: 'total', color: INK, total: true, W: 1, y: apply(total, 1) });
  return { r, curves };
}

// ------------------------------------------------------------------ widths of the pairs
// With displacement parameters (ADPs) in the CIF, every pair has its own width: σ² = msd·c(r), with the
// mean-square displacement msd = u·Uᵢ·u + u·Uⱼ·u of both sites along the pair (uncorrelated motion)
// and c(r) = 1 − δ₁/r − δ₂/r² + Q_broad²r² (correlated motion of near neighbours, noise at high Q;
// PDFgui and diffpy.srreal, JeongPeakWidth). Sites without ADPs count with U = σ²/2, so that a pair
// of two of them has the width σ. The server sends the histograms split into cells of similar msd
// (pdf.gen_R_r(cells=True)); without ADPs, every bin is one cell of two sites without them.
const QBROAD_MAX = 0.05, SIGMA_MIN = 0.02;    // 1/Å (server.QBROAD_MAX), Å (pdf.SIGMA_MIN, the output grid)
const widthFactor = (r) => (r > 0 ? Math.max(1 - S.d1 / r - S.d2 / (r * r) + (S.qb * r) ** 2, 0) : 0);
// The pairs up to 3 bonds apart (nb = 1, 2, 3; bonds as in the viewer) move together: their msd is
// multiplied by 1 − ρ_nb (pdf.bond_factor()).
const bondFactor = (nb) => (nb ? 1 - (S.bc[nb - 1] || 0) : 1);
const peakWidth = (m, k, r, nb = 0) => Math.sqrt(Math.max((m + k * S.sigma * S.sigma / 2) * bondFactor(nb) * widthFactor(r), SIGMA_MIN * SIGMA_MIN));
const hasAdp = (entry) => !!(entry && entry.pdf.cells && (entry.pdf.adp ?? true));
const useAdp = (entry) => S.bmode === 'adp' && hasAdp(entry);
const bonded = () => S.bc.some((v) => v > 0);
const widthMode = (entry) => !S.showHist && (useAdp(entry) || bonded() || S.d1 !== 0 || S.d2 !== 0 || S.qb !== 0);
// the cells of the server (bin, msd, sites without displacement parameters, bonds); with the constant
// σ every pair counts as two sites without displacement parameters
const constCells = new WeakMap();
function pairCells(entry) {
  const pdf = entry.pdf;
  if (useAdp(entry)) return pdf.cells;
  let c = constCells.get(pdf);
  if (!c) {
    c = pdf.cells
      ? Object.fromEntries(Object.entries(pdf.cells).map(([l, cl]) => [l, { ...cl, m: cl.b.map(() => 0), k: cl.b.map(() => 2) }]))
      : Object.fromEntries(Object.entries(pdf.partials).map(([l, y]) => {
        const b = [], w = [];
        y.forEach((v, k) => { if (v !== 0) { b.push(k); w.push(v); } });
        return [l, { b, m: b.map(() => 0), k: b.map(() => 2), w }];
      }));
    constCells.set(pdf, c);
  }
  return c;
}
// largest msd of the cells (for the reach of the Gaussians)
const mMax = (entry) => Object.values(pairCells(entry)).reduce((a, c) => c.m.reduce((b, v) => Math.max(b, v), a), 0);
// sum of the Gaussians of one pair's cells on the grid i·h (i < n); factor(r) multiplies the area of a
// cell at r; odd: every peak at r also gives a negative one at −r (G(r) extended to r < 0)
function broadenCells(pdf, c, n, h, factor, odd) {
  const out = new Float64Array(n), root = Math.sqrt(2 * Math.PI);
  const add = (r, a, s) => {
    const i0 = Math.max(0, Math.ceil((r - 6 * s) / h)), i1 = Math.min(n - 1, Math.floor((r + 6 * s) / h));
    const inv = 1 / (2 * s * s), amp = a / (s * root);
    for (let i = i0; i <= i1; i++) { const d = i * h - r; out[i] += amp * Math.exp(-d * d * inv); }
  };
  for (let q = 0; q < c.b.length; q++) {
    const r = pdf.r0 + c.b[q] * pdf.dr, a = c.w[q] * pdf.dr * factor(r);
    if (!a) continue;
    const s = peakWidth(c.m[q], c.k[q], r, c.nb ? c.nb[q] : 0);
    add(r, a, s);
    if (odd && r < 6 * s) add(-r, -a, s);
  }
  return out;
}

function broaden(r0, dr, y, xs, sigma) {
  // sum of Gaussians centred at every bin (truncated at 6σ, where they are < 1e-7 of their peak)
  const out = new Float64Array(xs.length);
  const norm = dr / (sigma * Math.sqrt(2 * Math.PI)), inv = 1 / (2 * sigma * sigma), w = 6 * sigma;
  for (let i = 0; i < xs.length; i++) {
    const x = xs[i];
    const k0 = Math.max(0, Math.ceil((x - w - r0) / dr)), k1 = Math.min(y.length - 1, Math.floor((x + w - r0) / dr));
    let s = 0;
    for (let k = k0; k <= k1; k++) { const d = x - (r0 + k * dr); s += y[k] * Math.exp(-d * d * inv); }
    out[i] = s * norm;
  }
  return out;
}

// ------------------------------------------------------------------ reciprocal space
// X-ray and electron form factors f(Q) (default) and termination ripples at Q max (as pdf.q_broaden() of the
// command line tool). The peaks of G(r) of every partial, extended to r < 0 as an odd function, are
// multiplied in reciprocal space with h(Q)·exp(−σ²Q²/2) up to Q max, where h(Q) is the Q dependence
// of the pair weight relative to Q = 0: [fᵢfⱼ/⟨f⟩²]/[fᵢ(0)fⱼ(0)/⟨f(0)⟩²] (method of Masson & Thomas,
// J. Appl. Cryst. 46, 461 (2013), eqs. 4, 10, 11, where f(0) = Z; the fits give f(0) only to 0.04).
// The form factors are those of Waasmaier & Kirfel (X-rays) and Lobato & Van Dyck (electrons). Without termination, h(Q) stays at h(Q max) beyond Q max (pdf.q_broaden():
// continuing it periodically, eq. 15a of Masson & Thomas, adds combs of ghosts to narrow peaks). The histogram layer keeps the weights at Q = 0.
const Q_MAX_FIT = 24 * Math.PI;           // Å⁻¹, range of the form factors (sinθ/λ ≤ 6 Å⁻¹)
// X-rays and electrons have form factors; elements without them (beyond Cf or Lr) use f(0)
const useFormFactors = (entry, rad) => S.ff && rad !== 'neutron' && !entry.pdf[rad].error;
const qMode = (entry, rad, conv) => !CONV[conv].totalOnly && (S.term || useFormFactors(entry, rad));
// in-place radix-2 FFT of (re, im); the inverse lacks the factor 1/n
function fft(re, im, inverse) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (inverse ? 2 : -2) * Math.PI / len, half = len >> 1;
    const cs = new Float64Array(half), sn = new Float64Array(half);
    for (let k = 0; k < half; k++) { cs[k] = Math.cos(ang * k); sn[k] = Math.sin(ang * k); }
    for (let i = 0; i < n; i += len) {
      for (let k = 0; k < half; k++) {
        const a = i + k, b = a + half;
        const tr = re[b] * cs[k] - im[b] * sn[k], ti = re[b] * sn[k] + im[b] * cs[k];
        re[b] = re[a] - tr; im[b] = im[a] - ti; re[a] += tr; im[a] += ti;
      }
    }
  }
}
// Fourier transforms of the odd-extended G(r) peaks (R(r)/r) of the X-ray partials on a grid of dr/2
// (the bin centres are odd multiples of it), 4 times as long as the histograms so that wrapped-around
// tails stay small; kept per calculated PDF, as they depend on nothing else
const qCache = new WeakMap();
function peakSpectra(pdf) {
  let c = qCache.get(pdf);
  if (c) return c;
  const tau = pdf.dr / 2, n = pdf.n;
  const idx = Array.from({ length: n }, (_, k) => Math.round((pdf.r0 + k * pdf.dr) / tau));
  let size = 2;
  while (size < 4 * (idx[n - 1] + 1)) size <<= 1;
  const spectra = {};
  Object.entries(pdf.partials).forEach(([l, y]) => {
    const re = new Float64Array(size), im = new Float64Array(size);
    for (let k = 0; k < n; k++) {
      const v = y[k] / (pdf.r0 + k * pdf.dr) * pdf.dr;
      re[idx[k]] = v; re[size - idx[k]] = -v;
    }
    fft(re, im, false);
    spectra[l] = { re, im };
  });
  c = { tau, size, spectra };
  qCache.set(pdf, c);
  return c;
}
// X-rays: f(Q) of Waasmaier & Kirfel (1995): Σ aᵢ exp(−bᵢs²) + c with s = Q/4π
function formFactor([a, b, c], q) {
  const s2 = (q / PI4) ** 2;
  let f = c;
  for (let i = 0; i < 5; i++) f += a[i] * Math.exp(-b[i] * s2);
  return f;
}
// electrons: f_e(Q) of Lobato & Van Dyck (2014): Σ aᵢ (2 + bᵢg²)/(1 + bᵢg²)² with g = Q/2π
function electronFormFactor([a, b], q) {
  const g2 = (q / (2 * Math.PI)) ** 2;
  let f = 0;
  for (let i = 0; i < 5; i++) { const t = 1 + b[i] * g2; f += a[i] * (1 + t) / (t * t); }
  return f;
}
// h(Q) of every pair on the values Q (pdf.form_factor_ratios())
function formFactorRatios(pdf, Q, rad) {
  const X = pdf[rad], els = Object.keys(X.fraction), ff = rad === 'electron' ? electronFormFactor : formFactor;
  const f = Object.fromEntries(els.map((el) => [el, Float64Array.from(Q, (q) => ff(X.f[el], q))]));
  // f(0) instead of Z (the fits deviate from Z by up to 0.04), so that h(0) = 1 exactly
  const f0 = Object.fromEntries(els.map((el) => [el, ff(X.f[el], 0)]));
  const meanZ = els.reduce((sum, el) => sum + X.fraction[el] * f0[el], 0);
  const meanF = Float64Array.from(Q, (_, k) => els.reduce((sum, el) => sum + X.fraction[el] * f[el][k], 0));
  return Object.fromEntries(Object.keys(pdf.partials).map((l) => {
    const [e1, e2] = l.split('-'), zz = f0[e1] * f0[e2];
    return [l, Float64Array.from(Q, (_, k) => f[e1][k] * f[e2][k] / zz * (meanZ / meanF[k]) ** 2)];
  }));
}
// means of h(Q) over [0, Q max]: the factors of the pair weights in the highlighted shares
// (a(0)/W of Masson & Thomas, eq. 19), null without form factors
function meanRatios(entry, rad) {
  if (!useFormFactors(entry, rad)) return null;
  const n = 2001, Q = Float64Array.from({ length: n }, (_, k) => k * S.qmax / (n - 1));
  const h = formFactorRatios(entry.pdf, Q, rad);
  return Object.fromEntries(Object.entries(h).map(([l, y]) => [l, (y.reduce((a, v) => a + v, 0) - (y[0] + y[n - 1]) / 2) / (n - 1)]));
}
// With widths per pair (widthMode), the G(r) peaks are broadened in real space first (odd in r) and
// then transformed; h(Q) and the cut at Q max act on them as on the Gaussians (pdf.q_broaden_widths()).
// Kept per calculated PDF for the current widths.
const wCache = new WeakMap();
function widthSpectra(entry) {
  const pdf = entry.pdf, key = `${useAdp(entry)}/${S.sigma}/${S.bc}/${S.d1}/${S.d2}/${S.qb}`;
  let c = wCache.get(pdf);
  if (c && c.key === key) return c;
  const cells = pairCells(entry), tau = pdf.dr / 2;
  const rEnd = pdf.r0 + (pdf.n - 1) * pdf.dr;
  const n = Math.ceil((rEnd + 6 * Math.sqrt((mMax(entry) + S.sigma * S.sigma) * Math.max(1, widthFactor(rEnd)))) / tau) + 1;
  let size = 2;
  while (size < 4 * n) size <<= 1;
  const spectra = {};
  Object.entries(cells).forEach(([l, cl]) => {
    const f = broadenCells(pdf, cl, n, tau, (r) => 1 / r, true);
    const re = new Float64Array(size), im = new Float64Array(size);
    for (let k = 0; k < n; k++) { re[k] = f[k]; if (k) re[size - k] = -f[k]; }
    fft(re, im, false);
    spectra[l] = { re, im };
  });
  c = { key, tau, size, spectra, density: true };
  wCache.set(pdf, c);
  return c;
}
// broadened G(r) peaks of the partials (with the weights of the radiation) on the grid x
function qBroaden(entry, rad, x) {
  const pdf = entry.pdf, wm = widthMode(entry);
  const { tau, size, spectra } = wm ? widthSpectra(entry) : peakSpectra(pdf), half = size / 2;
  const { scale } = radiationWeights(entry, rad);
  const qmax = S.qmax, sigma = wm ? 0 : S.sigma;
  const Q = Float64Array.from({ length: half + 1 }, (_, k) => 2 * Math.PI * k / (size * tau));
  // h(Q) only on [0, Q max]: cut off there, or constant beyond
  const folded = Q.map((q) => Math.min(q, qmax));
  // the spectra of the widths are of densities, those of the peaks of areas (per bin)
  const base = Q.map((q) => (S.term && q > qmax ? 0 : Math.exp(-0.5 * (sigma * q) ** 2) / (wm ? 1 : tau) / size));
  const h = useFormFactors(entry, rad) ? formFactorRatios(pdf, folded, rad) : null;
  const out = {};
  Object.keys(pdf.partials).forEach((l) => {
    const { re: sre, im: sim } = spectra[l], f = scale(l), hl = h && h[l];
    const re = new Float64Array(size), im = new Float64Array(size);
    for (let k = 0; k < size; k++) {
      const q = k <= half ? k : size - k;
      const H = base[q] * (hl ? hl[q] : 1) * f;
      re[k] = sre[k] * H; im[k] = sim[k] * H;
    }
    fft(re, im, true);
    out[l] = x.map((v) => { const j = v / tau, j0 = Math.floor(j), t = j - j0; return re[j0] * (1 - t) + re[j0 + 1] * t; });
  });
  return out;
}

function computeCurves(entry, conv, rad) {
  const pdf = entry.pdf;
  const { r, curves } = transform(entry, conv, rad);
  // both layers are always calculated, so the 'show' choice only changes what is drawn
  const n = r.findIndex((v) => v > pdf.r_max);
  const hx = r.slice(0, n < 0 ? r.length : n);
  const hist = curves.map((c) => ({ ...c, y: c.y.slice(0, hx.length) }));
  const x = Float64Array.from({ length: Math.round(pdf.r_max / OUT_STEP) + 1 }, (_, i) => i * OUT_STEP);
  // only the peaks are broadened: the smooth term c(r)·W (e.g. −4πρ₀r of G(r)) would be bent
  // where the Gaussians are cut off, at r = 0 and at the end of the histograms
  const mean_b2 = radiationWeights(entry, rad).mean_b2;
  const terms = CONV[conv].terms;
  const base = (v, c) => (terms ? terms(v, pdf.rho, mean_b2)[1] * c.W : 0);
  let broad;
  const qm = qMode(entry, rad, conv);
  if (qm) {
    // reciprocal space: peaks of G(r), converted with m(r) = a(r)·r; they are odd in r, so at r = 0
    // only the functions with a(r) ~ 1/r² have a finite limit (taken from the next point)
    const peaks = qBroaden(entry, rad, x), labels = Object.keys(peaks);
    const m = (v) => terms(v, pdf.rho, mean_b2)[0] * v;
    const sumOf = (i) => labels.reduce((sum, l) => sum + peaks[l][i], 0);
    broad = curves.map((c) => {
      const s = (i) => (c.total ? sumOf(i) : peaks[c.label][i]);
      const y = Float64Array.from(x, (v, i) => (i === 0 ? (CONV[conv].inv2 ? m(x[1]) * s(1) : 0) : m(v) * s(i)) + base(v, c));
      return { ...c, y };
    });
  } else if (widthMode(entry)) {
    // a width per pair: every cell is broadened with its own Gaussian (pdf.width_broaden())
    const cells = pairCells(entry), { scale } = radiationWeights(entry, rad);
    if (CONV[conv].totalOnly) {
      // N(r): integral of the broadened unweighted RDF(r)
      const rdf = new Float64Array(x.length);
      Object.entries(cells).forEach(([l, cl]) => {
        broadenCells(pdf, cl, x.length, OUT_STEP, () => 1 / pdf.weights[l].bb, false).forEach((v, i) => { rdf[i] += v; });
      });
      let sum = 0;
      const N = Float64Array.from(rdf, (v, i) => (i ? (sum += (v + rdf[i - 1]) / 2 * OUT_STEP) : 0));
      broad = curves.map((c) => ({ ...c, y: N }));
    } else {
      const a = (v) => terms(v, pdf.rho, mean_b2)[0];
      const peaks = Object.fromEntries(Object.entries(cells).map(([l, cl]) => {
        const f = scale(l);
        return [l, broadenCells(pdf, cl, x.length, OUT_STEP, (v) => a(v) * f, false)];
      }));
      broad = curves.map((c) => {
        const y = c.total ? new Float64Array(x.length) : peaks[c.label];
        if (c.total) Object.values(peaks).forEach((p) => p.forEach((v, i) => { y[i] += v; }));
        return { ...c, y: Float64Array.from(y, (v, i) => v + base(x[i], c)) };
      });
    }
  } else {
    broad = curves.map((c) => {
      const peaks = Float64Array.from(c.y, (v, k) => v - base(r[k], c));
      return { ...c, y: broaden(pdf.r0, pdf.dr, peaks, x, S.sigma).map((v, i) => v + base(x[i], c)) };
    });
  }
  // low-r and high-r limits (Table 4), drawn as dashed asymptotes
  const lims = Array.from(x, (v) => CONV[conv].lim(v, pdf.rho, mean_b2));
  const refs = [0, 1].map((k) => Float64Array.from(lims, (l) => l[k]));
  const q = qm ? { ff: useFormFactors(entry, rad), term: S.term, qmax: S.qmax } : null;
  const w = { adp: useAdp(entry), bc: bonded() ? [...S.bc] : null, d1: S.d1, d2: S.d2, qb: S.qb };
  return { conv, rad, x, curves: broad, hx, hist, dr: pdf.dr, refs, rMax: pdf.r_max, q, w };
}

// ------------------------------------------------------------------ chart
let shown = null;          // data on screen (possibly an interpolated tween frame)
let current = null;        // target data of the current settings
let tween = null;
let plot = null;           // geometry of the last drawn chart (for mouse interaction)

function updatePdf(animate) {
  const e = S.active;
  // neutron functions need tabulated scattering lengths for all elements and ⟨b⟩ ≠ 0
  ['neutron', 'electron'].forEach((rad) => {
    const err = e && radiationWeights(e, rad).error;
    document.querySelectorAll(`[data-rad="${rad}"]`).forEach((b) => { b.disabled = !!err; b.title = err || ''; });
    if (err && S.rad === rad) S.rad = 'xray';
  });
  const cv = CONV[S.conv];
  // the form factors come from one source, the exact treatment of their Q dependence from Masson & Thomas
  const fqNote = (src) => `form factors of ${src}; Q dependence of the pair weights included exactly up to <var>Q</var><sub>max</sub> = ${S.qmax} Å⁻¹ (method of Masson &amp; Thomas 2013)`;
  const radNote = S.rad === 'electron'
    ? (e && useFormFactors(e, 'electron') && !CONV[S.conv].totalOnly
      ? `electron: <var>b</var> = <var>f</var><sub>e</sub>(<var>Q</var>), ${fqNote('Lobato &amp; Van Dyck 2014')}; kinematical; ⟨<var>b</var>⟩² = ${radiationWeights(e, 'electron').mean_b2.toPrecision(4)} Å² at <var>Q</var> = 0 (non-relativistic)`
      : `electron: <var>b</var> = <var>f</var><sub>e</sub>(0) of Lobato &amp; Van Dyck 2014; kinematical${e ? `; ⟨<var>b</var>⟩² = ${radiationWeights(e, 'electron').mean_b2.toPrecision(4)} Å² (non-relativistic)` : ''}`)
      + (S.term && !CONV[S.conv].totalOnly ? `; termination ripples at <var>Q</var><sub>max</sub> = ${S.qmax} Å⁻¹` : '')
    : S.rad === 'neutron'
    ? `neutron: <var>b</var> = coherent scattering length${hasHydrogen(e) ? ` (H with ${e.deut} % D)` : ''}${e ? `, ⟨<var>b</var>⟩² = ${radiationWeights(e, 'neutron').mean_b2.toPrecision(4)} barn` : ''}`
    : (e && useFormFactors(e, 'xray') && !CONV[S.conv].totalOnly
      ? `X-ray: <var>b</var> = <var>r</var><sub>e</sub>·<var>f</var>(<var>Q</var>), ${fqNote('Waasmaier &amp; Kirfel 1995')}; ⟨<var>b</var>⟩² = ${e.pdf.mean_b2.toPrecision(4)} barn at <var>Q</var> = 0`
      : `X-ray: <var>b</var> = <var>Z</var>·<var>r</var><sub>e</sub> (<var>Q</var> = 0)${e ? `, ⟨<var>b</var>⟩² = ${e.pdf.mean_b2.toPrecision(4)} barn` : ''}`)
    + (S.term && !CONV[S.conv].totalOnly ? `; termination ripples at <var>Q</var><sub>max</sub> = ${S.qmax} Å⁻¹` : '');
  $('formula').innerHTML = `${cv.formula}<br><span class="note">${cv.note}; ${cv.eq}${cv.unit ? `; unit: ${unitOf(cv, S.rad)}` : ''}<br>${radNote}</span>`;
  document.querySelectorAll('[data-conv]').forEach((b) => b.classList.toggle('on', b.dataset.conv === S.conv && b.dataset.rad === S.rad));
  $('pdfTitle').innerHTML = e ? `${{ xray: 'X-ray', neutron: 'Neutron', electron: 'Electron' }[S.rad]} ${nameHtml(cv.name)} of ${esc(e.name)}` : 'Pair distribution function';
  renderCurveList();
  if (!e) {
    current = shown = null; tween = null;
    $('chart').innerHTML = '<p class="muted empty">The PDF of the loaded structure appears here.</p>';
    updateControlStates();
    return;
  }
  const next = computeCurves(e, S.conv, S.rad);
  if (animate && shown && shown.x.length === next.x.length && shown.hx.length === next.hx.length) {
    tween = { from: shown, to: next, t0: performance.now() };
  } else {
    tween = null;
    shown = next;
    drawChart(shown);
  }
  current = next;
  syncRange();
  updateControlStates();                  // after `current` is set: the plot controls depend on it
}

// smooth transition between conventions: curves morph, appearing/vanishing curves fade
const TWEEN_MS = 380;
function tweenFrame(now) {
  if (tween) {
    const t = Math.min(1, (now - tween.t0) / TWEEN_MS);
    const s = t < 0.5 ? 2 * t * t : 1 - (-2 * t + 2) ** 2 / 2;
    const { from, to } = tween;
    const lerp = (a, b) => a.map((v, i) => v + (b[i] - v) * s);
    const morph = (fromCurves, toCurves) => {
      const fromBy = new Map(fromCurves.map((c) => [c.label, c]));
      const toLabels = new Set(toCurves.map((c) => c.label));
      const out = toCurves.map((c) => {
        const f = fromBy.get(c.label);
        return f ? { ...c, y: lerp(f.y, c.y), alpha: 1 } : { ...c, alpha: s };
      });
      fromCurves.forEach((c) => { if (!toLabels.has(c.label)) out.push({ ...c, alpha: 1 - s }); });
      return out;
    };
    const yr0 = yRange(from), yr1 = yRange(to);
    shown = { ...to, curves: morph(from.curves, to.curves), hist: morph(from.hist, to.hist), refs: to.refs.map((y, k) => lerp(from.refs[k], y)), yr: [yr0[0] + (yr1[0] - yr0[0]) * s, yr0[1] + (yr1[1] - yr0[1]) * s] };
    drawChart(shown);
    if (t >= 1) { tween = null; shown = to; drawChart(shown); }
  }
  requestAnimationFrame(tweenFrame);
}
requestAnimationFrame(tweenFrame);

function xRange(data) { return S.xr || [0, data.rMax]; }
function visible(c) { return !S.hidden.has(c.label); }
// the layer on screen: the broadened function or the histogram (never both)
function mainLayer(data) {
  return S.showHist ? { x: data.hx, curves: data.hist } : { x: data.x, curves: data.curves };
}
function yRange(data) {
  const [x0, x1] = xRange(data);
  let lo = Infinity, hi = -Infinity;
  const scan = (xs, y) => xs.forEach((x, i) => { if (x >= x0 && x <= x1) { lo = Math.min(lo, y[i]); hi = Math.max(hi, y[i]); } });
  const layer = mainLayer(data);
  layer.curves.filter(visible).forEach((c) => scan(layer.x, c.y));
  if (S.showRef) data.refs.forEach((y) => scan(data.x, y));
  if (!isFinite(lo)) { lo = 0; hi = 1; }
  lo = Math.min(lo, 0); hi = Math.max(hi, 0);
  if (hi - lo < 1e-9) { hi += 1; }
  const pad = 0.05 * (hi - lo);
  return [lo - (lo < 0 ? pad : 0), hi + pad];
}

function niceTicks(lo, hi, n) {
  const raw = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(raw)), f = raw / mag;
  const step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag;
  const ticks = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-6; v += step) ticks.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  return { ticks, fmt: (v) => v.toFixed(dec) };
}

function drawChart(data) {
  const box = $('chart');
  const W = box.clientWidth, H = box.clientHeight;
  if (W < 50 || H < 50) return;
  const ml = 64, mr = 16, mt = 14, mb = 42;
  const [x0, x1] = xRange(data), [y0, y1] = data.yr || yRange(data);
  const X = (v) => ml + ((v - x0) / (x1 - x0)) * (W - ml - mr);
  const Y = (v) => mt + ((y1 - v) / (y1 - y0)) * (H - mt - mb);
  plot = { ml, mr, mt, mb, W, H, x0, x1, X, Y };
  const font = 'font-family="-apple-system, BlinkMacSystemFont, Segoe UI, Roboto, sans-serif"';
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" ${font} font-size="12">`;
  svg += `<rect width="${W}" height="${H}" fill="#ffffff"/>`;
  svg += `<defs><clipPath id="clip"><rect x="${ml}" y="${mt}" width="${W - ml - mr}" height="${H - mt - mb}"/></clipPath></defs>`;
  // grid and tick labels
  const xt = niceTicks(x0, x1, Math.max(3, Math.floor((W - ml - mr) / 80)));
  const yt = niceTicks(y0, y1, Math.max(3, Math.floor((H - mt - mb) / 45)));
  xt.ticks.forEach((v) => {
    svg += `<line x1="${X(v)}" x2="${X(v)}" y1="${mt}" y2="${H - mb}" stroke="#eef0f3"/>`;
    svg += `<text x="${X(v)}" y="${H - mb + 16}" text-anchor="middle" fill="#6b7385">${xt.fmt(v)}</text>`;
  });
  yt.ticks.forEach((v) => {
    svg += `<line x1="${ml}" x2="${W - mr}" y1="${Y(v)}" y2="${Y(v)}" stroke="#eef0f3"/>`;
    svg += `<text x="${ml - 6}" y="${Y(v) + 4}" text-anchor="end" fill="#6b7385">${yt.fmt(v)}</text>`;
  });
  if (y0 < 0 && y1 > 0) svg += `<line x1="${ml}" x2="${W - mr}" y1="${Y(0)}" y2="${Y(0)}" stroke="#b9c0cc"/>`;
  svg += `<rect x="${ml}" y="${mt}" width="${W - ml - mr}" height="${H - mt - mb}" fill="none" stroke="#c9ced8"/>`;
  // axis labels
  const conv = CONV[data.conv];
  svg += `<text x="${(ml + W - mr) / 2}" y="${H - 8}" text-anchor="middle" fill="${INK}" font-size="13"><tspan font-style="italic">r</tspan> (Å)</text>`;
  const yl = `${nameSvg(conv.name)}${conv.unit ? ` (${unitOf(conv, data.rad)})` : ''}`;
  svg += `<text transform="translate(16 ${(mt + H - mb) / 2}) rotate(-90)" text-anchor="middle" fill="${INK}" font-size="13">${yl}</text>`;
  // curves: only the points inside the visible range (plus one on each side)
  const visibleRange = (xs) => {
    const i0 = Math.max(0, xs.findIndex((v) => v >= x0) - 1);
    const i1 = xs.findIndex((v) => v > x1);
    return [i0, i1 < 0 ? xs.length - 1 : i1];
  };
  const path = (xs, y) => {
    const [i0, i1] = visibleRange(xs);
    let d = '';
    for (let i = i0; i <= i1; i++) d += `${i === i0 ? 'M' : 'L'}${X(xs[i]).toFixed(1)} ${Y(y[i]).toFixed(1)}`;
    return d;
  };
  // histogram: one filled bar per bin, at least MIN_BAR_PX wide so that narrow bins stay visible
  const bars = (xs, y) => {
    const [i0, i1] = visibleRange(xs), y0 = Y(0);
    const half = Math.max(X(data.dr) - X(0), MIN_BAR_PX) / 2;
    let d = '';
    for (let i = i0; i <= i1; i++) {
      const top = Y(y[i]);
      if (Math.abs(top - y0) < 0.25) continue;
      const cx = X(xs[i]);
      d += `M${(cx - half).toFixed(1)} ${y0.toFixed(1)}V${top.toFixed(1)}H${(cx + half).toFixed(1)}V${y0.toFixed(1)}Z`;
    }
    return d || 'M0 0';
  };
  const opacity = (c) => (c.alpha == null ? 1 : c.alpha).toFixed(3);
  const partialsFirst = (curves) => [...curves].sort((a, b) => (a.total ? 1 : 0) - (b.total ? 1 : 0)).filter(visible);
  svg += `<g clip-path="url(#clip)" fill="none" stroke-linejoin="round">`;
  // region under the mouse, and the region whose distances are highlighted in the viewer
  svg += `<rect id="region" x="0" y="${mt}" width="0" height="${H - mt - mb}" fill="#2f6fdb" fill-opacity="0.09" stroke="#2f6fdb" stroke-opacity="0.4" stroke-dasharray="2 3" visibility="hidden"/>`;
  svg += `<rect id="hlRegion" x="0" y="${mt}" width="0" height="${H - mt - mb}" fill="#e69f00" fill-opacity="0.16" stroke="#e69f00" stroke-opacity="0.8" visibility="hidden"/>`;
  if (S.showRef) data.refs.forEach((y) => { svg += `<path d="${path(data.x, y)}" stroke="#d55e00" stroke-width="1.2" stroke-dasharray="5 4"/>`; });
  if (S.showHist) {
    // the total behind its partials, all translucent so that overlapping bars stay visible
    [...data.hist].filter(visible).sort((a, b) => (b.total ? 1 : 0) - (a.total ? 1 : 0)).forEach((c) => {
      svg += `<path d="${bars(data.hx, c.y)}" fill="${c.color}" fill-opacity="${barOpacity(c)}" stroke="none" opacity="${opacity(c)}"/>`;
    });
  } else {
    partialsFirst(data.curves).forEach((c) => {
      svg += `<path d="${path(data.x, c.y)}" stroke="${c.color}" stroke-width="${c.total ? 2 : 1.5}" opacity="${opacity(c)}"/>`;
    });
  }
  svg += `<line id="xhair" x1="0" x2="0" y1="${mt}" y2="${H - mb}" stroke="#4a5263" stroke-dasharray="3 3" visibility="hidden"/>`;
  svg += `<rect id="zoomBox" x="0" y="${mt}" width="0" height="${H - mt - mb}" fill="rgba(47,111,219,.12)" stroke="#2f6fdb" visibility="hidden"/>`;
  svg += '</g>';
  // legend: click an entry to hide/show its curve (hidden curves are drawn faded in the legend)
  const items = data.curves.filter((c) => c.alpha == null || c.alpha > 0.5)
    .sort((a, b) => (b.total ? 1 : 0) - (a.total ? 1 : 0));
  if (items.length) {
    const lw = 34 + Math.max(...items.map((c) => c.label.length)) * 7.2, lh = 18;
    const lx = conv.legend === 'left' ? ml + 10 : W - mr - lw - 10, ly = mt + 8;
    svg += `<rect x="${lx}" y="${ly}" width="${lw}" height="${items.length * lh + 8}" rx="6" fill="#ffffff" fill-opacity=".9" stroke="#e2e5ea"/>`;
    items.forEach((c, k) => {
      const yy = ly + 4 + k * lh + lh / 2, op = visible(c) ? 1 : 0.35;
      svg += `<g class="lg" data-label="${esc(c.label)}" opacity="${op}"><rect x="${lx + 2}" y="${yy - lh / 2}" width="${lw - 4}" height="${lh}" fill="transparent"/>`;
      // histogram: a filled swatch like the bars (the total's bars are a light grey fill)
      svg += S.showHist
        ? `<rect x="${lx + 8}" y="${yy - 5}" width="18" height="10" rx="1.5" fill="${c.color}" fill-opacity="${barOpacity(c)}"/>`
        : `<line x1="${lx + 8}" x2="${lx + 26}" y1="${yy}" y2="${yy}" stroke="${c.color}" stroke-width="${c.total ? 2.5 : 2}"/>`;
      svg += `<text x="${lx + 32}" y="${yy + 4}" fill="${INK}">${c.label === 'total' ? nameSvg(conv.name) : esc(c.label)}</text></g>`;
    });
  }
  svg += '</svg>';
  box.innerHTML = svg;
  drawHlRegion();
}

function redraw() {
  // an animation that is overdue (e.g. paused in a background tab) is finished here
  if (tween && performance.now() - tween.t0 > TWEEN_MS) tween = null;
  if (current && !tween) { shown = current; drawChart(shown); }
}
new ResizeObserver(() => { if (shown) drawChart(shown); }).observe($('chart'));

// ---------- mouse: hover readout, drag zoom, wheel zoom, double-click reset, legend clicks
const chart = $('chart');
const invX = (px) => plot.x0 + ((px - plot.ml) / (plot.W - plot.ml - plot.mr)) * (plot.x1 - plot.x0);
const inPlot = (px, py) => plot && px >= plot.ml && px <= plot.W - plot.mr && py >= plot.mt && py <= plot.H - plot.mb;
let dragFrom = null;
function localXY(ev) { const b = chart.getBoundingClientRect(); return [ev.clientX - b.left, ev.clientY - b.top]; }

// dragging across the plot zooms into the dragged r range (zoom mode, the default) or moves the
// visible range (pan mode); a click without dragging highlights distances in both modes
let panStart = null;
function setDragMode(mode) {
  S.dragMode = mode;
  $('modeZoom').classList.toggle('on', mode === 'zoom');
  $('modePan').classList.toggle('on', mode === 'pan');
  chart.classList.toggle('pan', mode === 'pan');
}
$('modeZoom').onclick = () => setDragMode('zoom');
$('modePan').onclick = () => setDragMode('pan');
chart.addEventListener('mousedown', (ev) => {
  const [px, py] = localXY(ev);
  if (ev.button !== 0 || !inPlot(px, py) || ev.target.closest('.lg')) return;
  ev.preventDefault();
  dragFrom = px;
  const range = xRange(current);
  panStart = { range, perPx: (range[1] - range[0]) / (plot.W - plot.ml - plot.mr) };
  if (S.dragMode === 'pan') chart.classList.add('dragging');
});
window.addEventListener('mousemove', (ev) => {
  if (!plot || !current) return;
  const [px, py] = localXY(ev);
  if (dragFrom != null && S.dragMode === 'pan') {
    // move the range with the mouse, within 0 … r max
    const width = panStart.range[1] - panStart.range[0];
    let a = panStart.range[0] - (px - dragFrom) * panStart.perPx;
    a = Math.max(0, Math.min(current.rMax - width, a));
    if (S.xr) setXRange([a, a + width]);
  } else if (dragFrom != null) {
    const zb = chart.querySelector('#zoomBox');
    const a = Math.max(plot.ml, Math.min(dragFrom, px)), b = Math.min(plot.W - plot.mr, Math.max(dragFrom, px));
    zb.setAttribute('x', a); zb.setAttribute('width', b - a); zb.setAttribute('visibility', 'visible');
  }
  showReadout(px, py);
});
window.addEventListener('mouseup', (ev) => {
  if (dragFrom == null) return;
  const [px, py] = localXY(ev);
  const from = dragFrom;
  dragFrom = null;
  chart.classList.remove('dragging');
  if (Math.abs(px - from) > 5) {
    if (S.dragMode !== 'pan') {
      const a = invX(Math.min(px, from)), b = invX(Math.max(px, from));
      setXRange([Math.max(0, a), Math.min(current.rMax, b)]);
    }
  } else if (inPlot(px, py)) clickHighlight(px, py);
  const zb = chart.querySelector('#zoomBox');
  if (zb) zb.setAttribute('visibility', 'hidden');
});
chart.addEventListener('dblclick', () => setXRange(null));
chart.addEventListener('wheel', (ev) => {
  const [px, py] = localXY(ev);
  if (!current || !inPlot(px, py)) return;
  ev.preventDefault();
  const c = invX(px), f = Math.exp(ev.deltaY * 0.002);
  const [x0, x1] = xRange(current);
  let a = c - (c - x0) * f, b = c + (x1 - c) * f;
  if (b - a < 0.2) return;
  if (a < 0) { b -= a; a = 0; }
  if (b > current.rMax) { a -= b - current.rMax; b = current.rMax; }
  setXRange([Math.max(0, a), b]);
}, { passive: false });
chart.addEventListener('click', (ev) => {
  const g = ev.target.closest('.lg');
  if (g) toggleCurve(g.dataset.label);
});
chart.addEventListener('mouseleave', () => hideReadout());
document.addEventListener('keydown', (ev) => { if (ev.key === 'Escape' && S.hl) clearHighlight(); });

function nearestIndex(xs, r) {
  const i = Math.round((r - xs[0]) / (xs[1] - xs[0]));
  return Math.max(0, Math.min(xs.length - 1, i));
}
function hideReadout() {
  $('readout').hidden = true;
  ['#xhair', '#region'].forEach((id) => { const el = chart.querySelector(id); if (el) el.setAttribute('visibility', 'hidden'); });
}
function setBand(el, a, b) {
  const ra = Math.max(plot.X(a), plot.ml), rb = Math.min(plot.X(b), plot.W - plot.mr);
  el.setAttribute('x', ra); el.setAttribute('width', Math.max(rb - ra, 1));
  el.setAttribute('visibility', rb > ra - 1 ? 'visible' : 'hidden');
}
function inHighlight(r) {
  if (!S.hl) return false;
  const [a, b] = evalRegion(S.hl.r);
  return r >= a && r <= b;
}
// hovering is cheap: values of the curves, the region under the mouse and a hint; the
// distances are only evaluated (and drawn in the viewer) when the user clicks
function showReadout(px, py) {
  if (!inPlot(px, py) || dragFrom != null || tween) { hideReadout(); return; }
  const ro = $('readout'), xh = chart.querySelector('#xhair'), rg = chart.querySelector('#region');
  const d = mainLayer(shown), i = nearestIndex(d.x, invX(px)), x = d.x[i];
  const [a, b] = evalRegion(x);
  const xp = plot.X(x);
  xh.setAttribute('x1', xp); xh.setAttribute('x2', xp); xh.setAttribute('visibility', 'visible');
  setBand(rg, a, b);
  const fmt = (v) => (Math.abs(v) >= 1000 ? v.toFixed(0) : Math.abs(v) >= 1 ? v.toFixed(3) : v.toPrecision(3));
  const rows = d.curves.filter(visible).sort((p, q) => (q.total ? 1 : 0) - (p.total ? 1 : 0))
    .map((c) => `<div><i style="background:${c.color === INK ? '#f3f5f8' : c.color}"></i>${c.total ? nameHtml(CONV[shown.conv].name) : esc(c.label)}: <b>${fmt(c.y[i])}</b></div>`);
  const what = S.showHist ? ' (histogram bin)' : '';
  const hint = inHighlight(x) ? 'left-click: remove the highlighting'
    : `left-click: highlight distances in ${a.toFixed(2)}–${b.toFixed(2)} Å`;
  ro.innerHTML = `<div><i style="background:transparent"></i><b><var>r</var> = ${x.toFixed(3)} Å</b>${what}</div>${rows.join('')}<div class="hint">${hint}</div>`;
  ro.hidden = false;
  const box = $('pdfWrap').getBoundingClientRect(), cb = chart.getBoundingClientRect();
  const w = ro.offsetWidth, h = ro.offsetHeight;
  let left = xp + 16;
  if (left + w > cb.width - 8) left = xp - w - 16;
  left = Math.max(4, Math.min(left, cb.width - w - 4));
  const top = Math.min(Math.max(py - h / 2, 4), cb.height - h - 4) + (cb.top - box.top);
  ro.style.left = `${left}px`; ro.style.top = `${top}px`;
}
// A click highlights the distances of the region at that r, and the highlighting stays while the
// structure is turned; a click into the highlighted region (or Esc) removes it.
function clickHighlight(px, py) {
  const d = mainLayer(shown), r = d.x[nearestIndex(d.x, invX(px))];
  if (inHighlight(r)) clearHighlight();
  else { S.hl = { r }; updateHighlight(); }
  showReadout(px, py);
}
function clearHighlight() {
  S.hl = null;
  drawHlRegion();
  highlightDistances([]);
}
function drawHlRegion() {
  updateControlStates();
  const el = chart.querySelector('#hlRegion');
  if (!el) return;
  if (!S.hl || !S.active) { el.setAttribute('visibility', 'hidden'); return; }
  setBand(el, ...evalRegion(S.hl.r));
}

function setXRange(xr) {
  S.xr = xr && xr[1] - xr[0] > 0.05 ? xr : null;
  syncRange();
  redraw();
  updateControlStates();
}
function syncRange() {
  if (!current) { $('rFrom').value = ''; $('rTo').value = ''; return; }
  const [a, b] = xRange(current);
  $('rFrom').value = +a.toFixed(2); $('rTo').value = +b.toFixed(2);
  $('rFrom').max = $('rTo').max = current.rMax;
}
$('rFrom').onchange = $('rTo').onchange = () => {
  if (!current) return;
  const a = Math.max(0, +$('rFrom').value), b = Math.min(current.rMax, +$('rTo').value);
  setXRange(b > a ? [a, b] : null);
};
$('resetZoom').onclick = () => setXRange(null);
// the boxes of the PDF options open and close by their headings; the buttons in a heading do not toggle them
document.addEventListener('click', (ev) => { if (ev.target.closest('details.sub > summary button')) ev.preventDefault(); }, true);

// ------------------------------------------------------------------ PDF options
document.querySelectorAll('[data-conv]').forEach((b) => {
  b.onclick = () => {
    if (S.conv === b.dataset.conv && S.rad === b.dataset.rad) return;
    const radChanged = S.rad !== b.dataset.rad;
    S.conv = b.dataset.conv; S.rad = b.dataset.rad;
    updatePdf(true);
    if (radChanged && S.hl) updateHighlight();    // the shares depend on the scattering lengths
  };
});
// the server calculates the histograms beyond r max by the reach (6σ) of the broadest peak, for SIGMA_MAX,
// QBROAD_MAX and the displacement parameters (server.reach()), so broadening near r max includes the
// peaks beyond it
const SIGMA_MAX = 0.4;
function setSigma(v) {
  if (!(v > 0)) return;
  v = Math.min(v, SIGMA_MAX);
  S.sigma = v;
  $('sigma').value = v; $('sigmaRange').value = v;
  updatePdf(false);
  if (S.hl) updateHighlight();
}
// deuteration of the active structure (neutrons), applied instantly
$('deut').onchange = () => {
  const e = S.active, v = +$('deut').value;
  if (!e) return;
  if ($('deut').value === '' || !(v >= 0 && v <= 100)) { $('deut').value = e.deut; return; }
  e.deut = v;
  updatePdf(S.rad === 'neutron');
  if (S.hl && S.rad === 'neutron') updateHighlight();
};
// form factors, termination ripples and Q max, applied instantly
// (S.ff changes only with the radio buttons: they show the constant f = Z, without changing S.ff,
// for structures with elements without form factors)
function setQ() {
  S.term = $('termination').checked;
  const v = +$('qmax').value;
  if ($('qmax').value !== '' && v > 0 && v <= Q_MAX_FIT) S.qmax = v; else $('qmax').value = S.qmax;
  updatePdf(false);
  if (S.hl) updateHighlight();
}
['formFactors', 'constantF'].forEach((id) => { $(id).onchange = () => { S.ff = $('formFactors').checked; setQ(); }; });
$('termination').onchange = setQ;
$('qmax').onchange = setQ;
// widths: from the displacement parameters or constant σ; δ₁, δ₂, Q_broad (applied instantly)
['bAdp', 'bConst'].forEach((id) => { $(id).onchange = () => { S.bmode = $('bAdp').checked ? 'adp' : 'constant'; setWidths(); }; });
const WIDTH_INPUTS = { delta1: ['d1', 5], delta2: ['d2', 20], qbroad: ['qb', QBROAD_MAX] };
const BOND_INPUTS = ['bc1', 'bc2', 'bc3'];
// the correlations as in the file names of the command line tool (trailing zeros left out)
const bcText = (bc) => { const v = [...bc]; while (v.length && !v[v.length - 1]) v.pop(); return v.join('-'); };
function setWidths() {
  Object.entries(WIDTH_INPUTS).forEach(([id, [key, max]]) => {
    const v = +$(id).value;
    if ($(id).value !== '' && v >= 0 && v <= max) S[key] = v; else $(id).value = S[key];
  });
  BOND_INPUTS.forEach((id, n) => {
    const v = +$(id).value;
    if ($(id).value !== '' && v >= 0 && v < 1) S.bc[n] = v; else $(id).value = S.bc[n];
  });
  updatePdf(false);
  if (S.hl) updateHighlight();
}
[...Object.keys(WIDTH_INPUTS), ...BOND_INPUTS].forEach((id) => { $(id).onchange = setWidths; });
$('sigmaRange').oninput = () => setSigma(+$('sigmaRange').value);
$('sigma').onchange = () => setSigma(+$('sigma').value);
// broadened function and histogram are exclusive (two radio buttons)
function setLayer(hist) {
  S.showHist = hist;
  $('histogram').checked = hist;
  $('showBroad').checked = !hist;
  redraw();
  if (S.hl) updateHighlight();
}
$('showBroad').onchange = () => setLayer(false);
$('histogram').onchange = () => setLayer(true);

function toggleCurve(label) {
  if (S.hidden.has(label)) S.hidden.delete(label); else S.hidden.add(label);
  renderCurveList();
  redraw();
  if (S.hl) updateHighlight();
}
function partialLabels() { return S.active ? Object.keys(S.active.pdf.partials) : []; }
$('curvesAll').onclick = () => { S.hidden.clear(); renderCurveList(); redraw(); if (S.hl) updateHighlight(); };
$('curvesNone').onclick = () => { partialLabels().forEach((l) => S.hidden.add(l)); renderCurveList(); redraw(); if (S.hl) updateHighlight(); };
// highlighting options: half-width of the region and minimum share of the R(r) area
$('hlWidth').onchange = () => {
  const v = +$('hlWidth').value;
  if (v > 0) S.hlWidth = v; else $('hlWidth').value = S.hlWidth;
  redraw();
  if (S.hl) updateHighlight();
};
$('hlGroupW').onchange = () => {
  const v = +$('hlGroupW').value;
  if (v >= 0 && v <= 1) S.hlGroup = v; else $('hlGroupW').value = S.hlGroup;
  if (S.hl) updateHighlight();
};
$('hlMin').onchange = () => {
  const v = +$('hlMin').value;
  if (v >= 0 && v <= 100) S.hlMin = v / 100; else $('hlMin').value = S.hlMin * 100;
  if (S.hl) updateHighlight();
};
$('hlClear').onclick = () => clearHighlight();
// appearance of the highlighting: rod thickness and visibility of the other atoms
function showHlLook() {
  $('hlRodVal').textContent = `${S.hlRod.toFixed(2)} Å`;
  $('hlDimVal').textContent = S.hlDim > 0 ? `${Math.round(S.hlDim * 100)} %` : 'hidden';
  $('hlGlowVal').textContent = `${S.hlGlow.toFixed(2)}×`;
  $('hlCountVal').textContent = Number.isFinite(S.hlCount) ? `${S.hlCount} pair${S.hlCount > 1 ? 's' : ''}` : 'all';
}
$('hlRod').oninput = () => {
  S.hlRod = +$('hlRod').value;
  showHlLook();
  if (S.hl) { hlKey = ''; updateHighlight(); }
};
$('hlDim').oninput = () => { S.hlDim = +$('hlDim').value; showHlLook(); applyDim(); };
// steps of the 'shown per distance' slider (pairs drawn per highlighted distance). Only the steps
// below the largest number of pairs of the highlighted distances (hlMaxPairs) are used, so that every
// position of the slider changes the picture; its right end is all of them.
const HL_COUNTS = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24, 30, 40, 50, 60, 80, 100, 120, 150, 200, 250, 300, 400, 500, 600, 800, 1000, 1500, 2000, 3000, 5000];
let hlMaxPairs = 0;
const hlSteps = () => (hlMaxPairs > 0 ? HL_COUNTS.filter((n) => n < hlMaxPairs) : HL_COUNTS);
function syncCountSlider() {
  const steps = hlSteps(), el = $('hlCount');
  el.max = steps.length;
  // the largest step not above the chosen number (the chosen number is always one of the steps)
  el.value = Number.isFinite(S.hlCount) ? Math.max(0, steps.filter((n) => n <= S.hlCount).length - 1) : steps.length;
  showHlLook();
}
// shared by the materials of the highlighted rods: below 1 darker, above 1 glowing in their own colour
const hlGlowUniform = { value: 1 };
// rod intensity: a factor on the brightness of the highlighted pairs, applied in the shader
$('hlGlow').oninput = () => { S.hlGlow = +$('hlGlow').value; showHlLook(); hlGlowUniform.value = S.hlGlow; requestRender(); };
// pairs drawn per highlighted distance: the slider steps through hlSteps(), its right end is all
$('hlCount').oninput = () => {
  const i = +$('hlCount').value, steps = hlSteps();
  S.hlCount = i >= steps.length ? Infinity : steps[i];
  showHlLook();
  if (S.hl) { hlKey = ''; updateHighlight(); }
};
syncCountSlider();

function renderCurveList() {
  const list = $('curveList');
  if (!S.active) { list.className = 'muted'; list.textContent = '–'; updateControlStates(); return; }
  list.className = '';
  const conv = CONV[S.conv];
  const row = (checked, swatch, name, onchange, { off = false, title = '' } = {}) => {
    const lab = document.createElement('label');
    lab.className = `${checked ? '' : 'unticked'}${off ? ' off' : ''}`;
    lab.title = title;
    lab.innerHTML = `<input type="checkbox" ${checked ? 'checked' : ''} ${off ? 'disabled' : ''}>${swatch}<span>${name}</span>`;
    lab.querySelector('input').onchange = onchange;
    return lab;
  };
  const sw = (color, cls = '') => `<i class="sw ${cls}" style="background:${color}"></i>`;
  const partialTitle = conv.totalOnly ? `${conv.name} is not weighted by scattering lengths and is shown as total only` : '';
  list.replaceChildren(
    row(!S.hidden.has('total'), sw(INK, 'total'), `${nameHtml(conv.name)} (total)`, () => toggleCurve('total')),
    ...partialLabels().map((l, i) => row(!S.hidden.has(l), sw(PALETTE[i % PALETTE.length]), esc(l), () => toggleCurve(l),
      { off: !!conv.totalOnly, title: partialTitle })),
    row(S.showRef, '<i class="sw dash"></i>', 'asymptotes', () => { S.showRef = !S.showRef; renderCurveList(); redraw(); },
      { title: 'The low-r and high-r limits of the selected function (Peterson et al. 2021, Table 4), drawn as dashed lines, e.g. G(r) → −4πρ₀r below the first peak and → 0 at high r. Useful to check the normalisation.' }));
  updateControlStates();
}

// ------------------------------------------------------------------ export
function baseName() {
  const e = S.active;
  const file = e.file.replace(/\.cif$/i, '');
  return (e.name === file ? file : `${file}_${e.name}`).replace(/[^\w.-]+/g, '_');
}
function fileKey() {
  const e = S.active, deut = current.rad === 'neutron' && hasHydrogen(e) && e.deut !== D_NATURAL ? `_D${e.deut}` : '';
  // as the command line tool: X-rays with f(Q) up to Q max (default) or the constant f = Z
  const broad = !S.showHist && !CONV[current.conv].totalOnly, q = current.q;
  const fz = broad && current.rad !== 'neutron' && !(q && q.ff) ? '_constf' : '';
  const qs = broad && q ? `${q.term ? '_term' : ''}_Qmax${q.qmax}` : '';
  // widths from the displacement parameters, and their r dependence
  const w = current.w, ws = S.showHist ? '' : `${w.adp ? '_adp' : ''}${w.bc ? `_bc${bcText(w.bc)}` : ''}${w.d1 ? `_d1${w.d1}` : ''}${w.d2 ? `_d2${w.d2}` : ''}${w.qb ? `_qb${w.qb}` : ''}`;
  return `${CONV[current.conv].file}${current.rad === 'xray' ? '' : `_${current.rad}`}${deut}${fz}${ws}${qs}`;
}
// ------------------------------------------------------------------ methods section
// A methods paragraph for a paper with every parameter of the PDF on screen, the references in
// the order cited, and the equivalent command line.
const REFS = {
  peterson: 'Peterson, P. F., Olds, D., McDonnell, M. T. & Page, K. Illustrated formalisms for total scattering data: a guide for new practitioners. J. Appl. Cryst. 54, 317–332 (2021). https://doi.org/10.1107/S1600576720015630',
  petersonKeen: 'Peterson, P. F. & Keen, D. A. Illustrated formalisms for total scattering data: a guide for new practitioners. Corrigendum and addendum. J. Appl. Cryst. 54, 1542–1545 (2021). https://doi.org/10.1107/S1600576721007664',
  wk: 'Waasmaier, D. & Kirfel, A. New analytical scattering-factor functions for free atoms and ions. Acta Cryst. A51, 416–431 (1995). https://doi.org/10.1107/S0108767394013292',
  lvd: 'Lobato, I. & Van Dyck, D. An accurate parameterization for scattering factors, electron densities and electrostatic potentials for neutral atoms that obey all physical constraints. Acta Cryst. A70, 636–649 (2014). https://doi.org/10.1107/S205327331401643X',
  mt: 'Masson, O. & Thomas, P. Exact and explicit expression of the atomic pair distribution function as obtained from X-ray total scattering experiments. J. Appl. Cryst. 46, 461–465 (2013). https://doi.org/10.1107/S0021889812051357',
  sears: 'Sears, V. F. Neutron scattering lengths and cross sections. Neutron News 3(3), 26–37 (1992). https://doi.org/10.1080/10448639208218770',
  trueblood: 'Trueblood, K. N. et al. Atomic displacement parameter nomenclature. Acta Cryst. A52, 770–781 (1996). https://doi.org/10.1107/S0108767396005697',
  jeong03: 'Jeong, I.-K., Heffner, R. H., Graf, M. J. & Billinge, S. J. L. Lattice dynamics and correlated atomic motion from the atomic pair distribution function. Phys. Rev. B 67, 104301 (2003). https://doi.org/10.1103/PhysRevB.67.104301',
  jeong99: 'Jeong, I.-K., Proffen, Th., Mohiuddin-Jacobs, F. & Billinge, S. J. L. Measuring correlated atomic motion using X-ray diffraction. J. Phys. Chem. A 103, 921–924 (1999). https://doi.org/10.1021/jp9836978',
  farrow: 'Farrow, C. L. et al. PDFfit2 and PDFgui: computer programs for studying nanostructure in crystals. J. Phys.: Condens. Matter 19, 335219 (2007). https://doi.org/10.1088/0953-8984/19/33/335219',
  cordero: 'Cordero, B. et al. Covalent radii revisited. Dalton Trans. 2832–2838 (2008). https://doi.org/10.1039/B801115J',
};
const FUNCTION_TEXT = {
  G: 'reduced pair distribution function G(r)',
  g: 'pair distribution function g(r)',
  D: 'differential correlation function D(r)',
  GK: 'total radial distribution function G_K(r)',
  R: 'radial distribution function R(r)',
  rho: 'density function ρ(r)',
  T: 'total correlation function T(r)',
  N: 'running coordination number N(r)',
};
function methodsText() {
  const e = S.active, pdf = e.pdf, st = e.st, cv = CONV[current.conv], rad = current.rad;
  const version = S.version || 'unknown', cit = S.citation || { authors: 'Weiß, J.-B.', title: 'xPDFsim', publisher: 'Zenodo', doi: '10.5281/zenodo.17313574', url: 'https://github.com/JBWeiss-chem/xPDFsim' };
  const refs = [], cite = (...keys) => `[${keys.map((k) => { if (!refs.includes(k)) refs.push(k); return refs.indexOf(k) + 1; }).join(', ')}]`;
  const num = (v, d = 4) => String(+(+v).toFixed(d));
  const radName = { xray: 'X-ray', neutron: 'neutron', electron: 'electron' }[rad];
  const totalOnly = !!cv.totalOnly, broad = !S.showHist, q = current.q, w = current.w;
  const out = [], software = cite('xpdfsim');      // the software is reference 1
  // the compound is a placeholder: its name, structure and reference are the author's to give
  out.push(`The ${totalOnly ? '' : `${radName} `}${FUNCTION_TEXT[current.conv]} of [compound] was simulated with xPDFsim v${version} ${software}.${st.ordered ? '' : ' Partial occupancies were taken into account by weighting every pair with the occupancies of both sites.'}`);
  out.push(`The distances between all pairs of atoms up to ${num(pdf.r_max)} Å (and beyond, as far as the broadened peaks reach) were sorted into histograms with a bin width of ${num(pdf.dr)} Å, one per element pair, and converted into ${cv.name} following the definitions of Peterson et al. ${cite('peterson', 'petersonKeen')}.`);
  // weights
  if (totalOnly) {
    out.push('N(r) counts the atoms around an average atom and is not weighted by scattering lengths.');
  } else if (rad === 'neutron') {
    const d = hasHydrogen(e) ? (e.deut === D_NATURAL ? ' (hydrogen with the natural abundance of deuterium)' : ` (${num(e.deut, 3)} % D among the hydrogen atoms)`) : '';
    out.push(`The element pairs were weighted with the Faber–Ziman weights of the coherent neutron scattering lengths ${cite('sears')}${d}.`);
  } else {
    const ff = broad && q && q.ff, src = rad === 'xray' ? cite('wk') : cite('lvd');
    const fname = rad === 'xray' ? 'X-ray atomic form factors of Waasmaier and Kirfel' : 'electron form factors of Lobato and Van Dyck (neutral atoms, kinematical approximation)';
    if (ff) {
      out.push(`The element pairs were weighted with the Faber–Ziman weights of the ${fname} ${src}; the Q dependence of the weights was included exactly up to Q_max = ${num(q.qmax, 2)} Å⁻¹ with the method of Masson and Thomas ${cite('mt')}${q.term ? '' : ', and the weights were kept at their values at Q_max beyond it'}.`);
    } else {
      out.push(`The element pairs were weighted with the Faber–Ziman weights of the ${rad === 'xray' ? 'X-ray scattering factors at Q = 0 (f = Z)' : `electron form factors at Q = 0 of Lobato and Van Dyck ${src}`}, independent of Q.`);
    }
  }
  // widths
  if (!broad) {
    out.push(`The function is given as the unbroadened histogram, i.e. averaged over bins of ${num(pdf.dr)} Å.`);
  } else {
    if (w.adp) {
      const a = st.adp;
      out.push(`Every atom pair contributed a Gaussian peak whose variance was calculated from the atomic displacement parameters of the CIF ${cite('trueblood')} as the mean-square displacement of both atoms along the interatomic vector u, σ² = uᵀ(U_i + U_j)u, i.e. for uncorrelated motion ${cite('jeong03')}${a.none ? `; atoms without displacement parameters (${a.missing.join(', ')}${a.n_missing_labels > a.missing.length ? ', …' : ''}) were assigned U_iso = σ₀²/2 with σ₀ = ${num(S.sigma)} Å` : ''}.`);
    } else {
      out.push(`Every atom pair contributed a Gaussian peak with a standard deviation of σ = ${num(S.sigma)} Å.`);
    }
    if (w.bc) {
      const rho = w.bc.map((v) => num(v, 3));
      out.push(`The correlated motion of bonded atoms was taken into account by multiplying the variance of the pairs one, two and three bonds apart by (1 − ρ_n), with ρ₁ = ${rho[0]}, ρ₂ = ${rho[1]} and ρ₃ = ${rho[2]} ${cite('jeong03')}; atoms were considered bonded when closer than the sum of their covalent radii ${cite('cordero')} plus 0.45 Å (without metal–metal bonds in structures with nonmetals), and the number of bonds between two atoms is that of the shortest path through the bond network.`);
    }
    if (w.d1 || w.d2 || w.qb) {
      const terms = [w.d1 && `δ₁ = ${num(w.d1)} Å`, w.d2 && `δ₂ = ${num(w.d2)} Å²`, w.qb && `Q_broad = ${num(w.qb)} Å⁻¹`].filter(Boolean);
      const zero = zeroWidthRadius() > 0 && deltaNote(e) ? `; where this factor would make the width zero (pairs closer than ${num(zeroWidthRadius(), 2)} Å), the width was set to ${SIGMA_MIN} Å` : '';
      out.push(`The variances were multiplied by the r-dependent factor 1 − δ₁/r − δ₂/r² + Q_broad²r² ${cite('jeong99', 'farrow')}, with ${terms.join(', ')}${zero}.`);
    }
    if (!totalOnly && q && q.term) out.push(`Termination ripples were included by ending the Fourier transform at Q_max = ${num(q.qmax, 2)} Å⁻¹.`);
    out.push(`The broadened function was evaluated on a grid of ${OUT_STEP} Å up to r = ${num(pdf.r_max)} Å${cv.unit ? ` (unit: ${unitOf(cv, rad)})` : ''}.`);
  }
  const refText = refs.map((k, i) => `[${i + 1}] ${k === 'xpdfsim'
    ? `${cit.authors} ${cit.title} v${version}. ${cit.publisher}. https://doi.org/${cit.doi}`
    : REFS[k]}`);
  // the equivalent command line
  // the examples are the COD files <number>.cif; names with spaces etc. in quotes
  const file = e.source ? `${e.source.cod}.cif` : e.file, quoted = /^[\w.+\-\/]+$/.test(file) ? file : `"${file.replace(/(["\\$`])/g, '\\$1')}"`;
  const args = [quoted, '-p', cv.file, rad !== 'xray' && `--radiation ${rad}`, `-r ${num(pdf.r_max)}`, num(pdf.dr) !== '0.01' && `-b ${num(pdf.dr)}`,
    S.showHist ? '--histogram' : `-s ${num(S.sigma)}`, broad && w.adp && '--broadening adp', broad && w.bc && `--bond-corr ${bcText(w.bc.map((v) => +num(v, 3))).split('-').join(' ')}`,
    broad && w.d1 && `--delta1 ${num(w.d1)}`, broad && w.d2 && `--delta2 ${num(w.d2)}`, broad && w.qb && `--qbroad ${num(w.qb)}`,
    broad && !totalOnly && rad !== 'neutron' && !(q && q.ff) && '--form-factors constant', q && S.term && '--termination', q && `--qmax ${num(S.qmax, 2)}`,
    rad === 'neutron' && hasHydrogen(e) && e.deut !== D_NATURAL && `--deuteration ${num(e.deut, 3)}`].filter(Boolean);
  const blockNote = e.block > 0 ? ' (it reads the first data block of the file; this structure is another one)' : '';
  return [
    `Methods text generated by xPDFsim v${version} on ${new Date().toISOString().slice(0, 10)}. Check it and adapt it to your paper before use.`,
    '',
    // the citations go behind the punctuation that follows them: 'Kirfel [4];' → 'Kirfel;[4]' ('et al. [2].' → 'et al.[2]')
    out.join(' ').replace(/(\.?) (\[\d+(?:, \d+)*\])([.,;:])/g, (m, dot, ref, p) => (dot && p === '.' ? `.${ref}` : `${dot}${p}${ref}`)),
    '',
    'References',
    ...refText,
    '',
    `The same calculation with the command line tool${blockNote}:`,
    `xPDFsim ${args.join(' ')}`,
    '',
  ].join('\n');
}
$('methods').onclick = () => {
  if (!current || !S.active) return;
  download(new Blob([methodsText()], { type: 'text/plain;charset=utf-8' }), `${baseName()}_${fileKey()}_methods.txt`);
};
function download(blob, name) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
$('exportCsv').onclick = () => {
  if (!current) return;
  // the curves on screen: the broadened function or the histogram, only those selected (not hidden)
  const { x: xs } = mainLayer(current), curves = mainLayer(current).curves.filter(visible);
  if (!curves.length) { alert('No curve is selected: tick at least one curve under Curves or in the plot legend.'); return; }
  const header = ['radii', ...curves.map((c) => c.label)].join(',');
  const lines = Array.from(xs, (x, i) => [+x.toFixed(6), ...curves.map((c) => +c.y[i].toPrecision(7))].join(','));
  download(new Blob([`${header}\n${lines.join('\n')}\n`], { type: 'text/csv' }), `${baseName()}_${fileKey()}.csv`);
};
function chartSvgText() {
  const svg = $('chart').querySelector('svg').cloneNode(true);
  svg.querySelectorAll('#xhair, #zoomBox, #region, #hlRegion').forEach((el) => el.remove());
  return new XMLSerializer().serializeToString(svg);
}
$('exportSvg').onclick = () => {
  if (!current) return;
  download(new Blob([chartSvgText()], { type: 'image/svg+xml' }), `${baseName()}_${fileKey()}.svg`);
};
$('exportPng').onclick = () => {
  if (!current) return;
  const img = new Image(), scale = 3;
  img.onload = () => {
    const cv = document.createElement('canvas');
    cv.width = plot.W * scale; cv.height = plot.H * scale;
    const g = cv.getContext('2d');
    g.scale(scale, scale); g.drawImage(img, 0, 0, plot.W, plot.H);
    cv.toBlob((b) => download(b, `${baseName()}_${fileKey()}.png`));
  };
  img.src = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(chartSvgText())}`;
};

// ------------------------------------------------------------------ splitter between viewer and PDF
$('splitter').addEventListener('pointerdown', (ev) => {
  const center = $('center'), sp = $('splitter');
  sp.setPointerCapture(ev.pointerId); sp.classList.add('drag');
  const move = (e) => {
    const b = center.getBoundingClientRect();
    const h = Math.min(b.height - 120, Math.max(160, b.bottom - e.clientY));
    center.style.setProperty('--pdf-h', `${h}px`);
  };
  const up = () => { sp.classList.remove('drag'); sp.removeEventListener('pointermove', move); sp.removeEventListener('pointerup', up); };
  sp.addEventListener('pointermove', move); sp.addEventListener('pointerup', up);
});

// ------------------------------------------------------------------ three.js viewer
const viewer = $('viewer');
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
viewer.appendChild(renderer.domElement);
// the scene is drawn only when something has changed, so an idle viewer costs no GPU time
let needsRender = true;
const requestRender = () => { needsRender = true; };
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(30, 1, 0.1, 50000);
camera.position.set(30, 25, 40);
const controls = new OrbitControls(camera, renderer.domElement);
controls.addEventListener('change', requestRender);
scene.add(new THREE.AmbientLight(0xffffff, 0.55));
const keyLight = new THREE.DirectionalLight(0xffffff, 1.6);
keyLight.position.set(5, 8, 10);
camera.add(keyLight);
scene.add(camera);
const root = new THREE.Group();
scene.add(root);

new ResizeObserver(() => {
  const w = viewer.clientWidth, h = viewer.clientHeight;
  renderer.setSize(w, h);
  camera.aspect = w / Math.max(h, 1);
  updateViewOffset();
}).observe(viewer);

// The legends and the compass sit in a column at the right edge of the viewer; the picture is
// shifted left by half the width of that column (camera view offset), so the structure is centred
// in the free area. Picking with the mouse uses the same projection and stays correct.
const COMPASS_SIZE = 110;
function updateViewOffset() {
  const w = viewer.clientWidth, h = Math.max(viewer.clientHeight, 1);
  // left by half the width of the right column (compass, highlighting legend), down by half the
  // height of the toolbar, so the structure is centred in the free area
  let column = 0;
  if (S.active) {
    column = COMPASS_SIZE + 12;
    if (!$('hlLegend').hidden && $('hlLegend').innerHTML) column = Math.max(column, $('hlLegend').offsetWidth + 16);
  }
  const shiftX = Math.min(column / 2, w / 4), shiftY = $('toolbar').offsetHeight / 2;
  camera.setViewOffset(w, h, shiftX, -shiftY, w, h);
  requestRender();
}

// crystallographic axis compass (bottom right), drawn in a colour that contrasts with the background
const axScene = new THREE.Scene();
const axCam = new THREE.OrthographicCamera(-1.45, 1.45, 1.45, -1.45, -10, 10);
const axArrows = [0, 1, 2].map(() => {
  const arr = new THREE.ArrowHelper(new THREE.Vector3(1, 0, 0), new THREE.Vector3(), 1, '#ffffff', 0.3, 0.17);
  axScene.add(arr);
  return arr;
});
function labelTexture(text, col) {
  const cv = document.createElement('canvas'); cv.width = cv.height = 128;
  const g = cv.getContext('2d');
  g.font = 'italic bold 92px Georgia, "Times New Roman", serif'; g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillStyle = col; g.fillText(text, 64, 70);
  return new THREE.CanvasTexture(cv);
}
const axLabels = ['a', 'b', 'c'].map(() => {
  const sp = new THREE.Sprite(new THREE.SpriteMaterial({ depthTest: false }));
  sp.scale.set(0.62, 0.62, 1);
  axScene.add(sp);
  return sp;
});
function setBackground() {
  const white = $('whiteBg').checked, ink = white ? '#000000' : '#ffffff';
  scene.background = new THREE.Color(white ? '#ffffff' : '#11151d');
  $('viewerWrap').style.background = white ? '#ffffff' : 'var(--viewer)';
  axArrows.forEach((a) => a.setColor(ink));
  axLabels.forEach((sp, i) => { sp.material.map?.dispose(); sp.material.map = labelTexture('abc'[i], ink); sp.material.needsUpdate = true; });
  cellLines.forEach((l) => l.material.color.set(CELL_COLORS[white ? 'white' : 'dark']));
  requestRender();
}
function renderCompass() {
  const size = COMPASS_SIZE, w = viewer.clientWidth;
  axCam.position.copy(camera.position).sub(controls.target).normalize().multiplyScalar(5);
  axCam.up.copy(camera.up);
  axCam.lookAt(0, 0, 0);
  renderer.autoClear = false;
  renderer.clearDepth();
  renderer.setScissorTest(true);
  renderer.setScissor(w - size - 6, 6, size, size);
  renderer.setViewport(w - size - 6, 6, size, size);
  renderer.render(axScene, axCam);
  renderer.setScissorTest(false);
  renderer.setViewport(0, 0, w, viewer.clientHeight);
  renderer.autoClear = true;
}

const sphereGeo = new THREE.SphereGeometry(1, 20, 14);
const cylGeo = new THREE.CylinderGeometry(1, 1, 1, 10, 1);
const solidMat = new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0.05 });
// bonds to partly occupied sites are translucent
const partialMat = new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0.05, transparent: true, opacity: 0.45, depthWrite: false });
// Atoms: the occupancy of a site is shown like a pie chart. The sphere is coloured over the angle
// around the vertical axis up to occupancy x 360°; the sphere's area is spread evenly over that
// angle, so the coloured fraction of the surface equals the occupancy. On mixed sites the second
// element follows as a slice in its own colour. The unoccupied rest is drawn in a much lighter
// version of the atom's colour.
const TAU = 6.283185307179586;
const UNOCCUPIED_LIGHTEN = 0.7;           // mix of the unoccupied slice with white
const atomMat = new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0.05 });
atomMat.onBeforeCompile = (shader) => {
  shader.vertexShader = shader.vertexShader
    .replace('#include <common>', `#include <common>
attribute float occA;
attribute float occT;
attribute vec3 colB;
varying vec3 vLocal;
varying float vOccA;
varying float vOccT;
varying vec3 vColB;`)
    .replace('#include <begin_vertex>', `#include <begin_vertex>
vLocal = position;
vOccA = occA; vOccT = occT; vColB = colB;`);
  shader.fragmentShader = shader.fragmentShader
    .replace('#include <common>', `#include <common>
varying vec3 vLocal;
varying float vOccA;
varying float vOccT;
varying vec3 vColB;`)
    .replace('#include <color_fragment>', `#include <color_fragment>
float turn = fract(atan(vLocal.z, vLocal.x) / ${TAU} + 1.0);
if (turn >= vOccT) diffuseColor.rgb = mix(diffuseColor.rgb, vec3(1.0), ${UNOCCUPIED_LIGHTEN});
else if (turn >= vOccA) diffuseColor.rgb = vColB;`);
};
let meshes = [], cellLines = [];
// edges of the original unit cell (also in supercells)
const CELL_COLORS = { dark: '#aeb7c6', white: '#3a414d' };
const MAX_ATOMS = 40000;

const vadd = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const vscale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const imgVec = (n, L) => [0, 1, 2].map((k) => n[0] * L[0][k] + n[1] * L[1][k] + n[2] * L[2][k]);
const _m = new THREE.Matrix4(), _q = new THREE.Quaternion(), _p = new THREE.Vector3(), _s = new THREE.Vector3();
const _Y = new THREE.Vector3(0, 1, 0), _d = new THREE.Vector3(), _c = new THREE.Color();

function atomRadius(a) { return a.el === 'H' ? 0.17 : 0.2 + 0.22 * a.r; }
function atomShown(a) { return a.el !== 'H' && a.el !== 'D' || $('showH').checked; }

function instanced(geo, mat, items, place) {
  if (!items.length) return null;
  const mesh = new THREE.InstancedMesh(geo, mat, items.length);
  items.forEach((it, k) => { place(it); mesh.setMatrixAt(k, _m.compose(_p, _q, _s)); mesh.setColorAt(k, _c.set(it.color)); });
  mesh.userData.items = items;
  mesh.computeBoundingSphere();
  root.add(mesh);
  meshes.push(mesh);
  return mesh;
}

function buildScene() {
  highlightDistances([]);
  meshes.forEach((m) => { root.remove(m); if (m.userData.atoms) m.geometry.dispose(); m.dispose(); });
  meshes = [];
  cellLines.forEach((l) => { root.remove(l); l.geometry.dispose(); l.material.dispose(); });
  cellLines = [];
  requestRender();
  renderLegend();
  const e = S.active;
  if (!e) return;
  const st = e.st, L = st.L;
  const imgs = [];
  for (let i = 0; i < S.sc[0]; i++) for (let j = 0; j < S.sc[1]; j++) for (let k = 0; k < S.sc[2]; k++) imgs.push([i, j, k]);
  const atoms = [], bonds = [];
  const inside = (m) => m.every((v, k) => v >= 0 && v < S.sc[k]);
  const boundary = $('boundaryAtoms').checked, showBonds = $('showBonds').checked;
  const ghosts = new Set();
  const addAtom = (s, m) => {
    const a = st.atoms[s];
    atoms.push({ s, x: vadd(a.xyz, imgVec(m, L)), color: a.color });
  };
  const halfBond = (s, ms, t, mt) => {
    const as = st.atoms[s], at = st.atoms[t];
    const xs = vadd(as.xyz, imgVec(ms, L)), xt = vadd(at.xyz, imgVec(mt, L));
    bonds.push({ a: xs, b: vscale(vadd(xs, xt), 0.5), color: as.color, partial: as.occ < 0.99 || at.occ < 0.99 });
  };
  for (const img of imgs) {
    st.atoms.forEach((a, s) => { if (atomShown(a)) addAtom(s, img); });
    // every bond is listed in both directions, so each atom inside the cells draws the half next to
    // it; a partner outside the cells is drawn as a boundary atom (once) with its half of the bond,
    // or, without boundary atoms, the bond is left out, so that no bond ends in empty space
    st.bonds.forEach(([i, j, n]) => {
      if (!atomShown(st.atoms[i]) || !atomShown(st.atoms[j])) return;
      const m = vadd(img, n);
      if (inside(m)) { if (showBonds) halfBond(i, img, j, m); return; }
      if (!boundary) return;
      const key = `${j}:${m}`;
      if (!ghosts.has(key)) { ghosts.add(key); addAtom(j, m); }
      if (showBonds) { halfBond(i, img, j, m); halfBond(j, m, i, img); }
    });
  }
  if (atoms.length > MAX_ATOMS * 1.5) {
    // boundary atoms can push a large supercell over the limit: fall back to one cell
    showSupercell(`<span class="err">${atoms.length.toLocaleString()} atoms with boundary atoms: showing one cell</span>`);
    S.sc.splice(0, 3, 1, 1, 1);
    buildScene();
    return;
  }
  const placeAtom = (it) => { const r = atomRadius(st.atoms[it.s]); _p.set(...it.x); _q.identity(); _s.set(r, r, r); };
  const placeBond = (it) => {
    _d.set(it.b[0] - it.a[0], it.b[1] - it.a[1], it.b[2] - it.a[2]);
    const len = _d.length() || 1e-6;
    _q.setFromUnitVectors(_Y, _d.multiplyScalar(1 / len));
    _p.set((it.a[0] + it.b[0]) / 2, (it.a[1] + it.b[1]) / 2, (it.a[2] + it.b[2]) / 2);
    _s.set(0.11, len, 0.11);
  };
  // atoms: one mesh with its own copy of the sphere geometry, which carries the occupancies
  const atomMesh = instanced(sphereGeo.clone(), atomMat, atoms, placeAtom);
  if (atomMesh) {
    const n = atoms.length, occA = new Float32Array(n), occT = new Float32Array(n), colB = new Float32Array(3 * n);
    atoms.forEach((it, k) => {
      const parts = st.atoms[it.s].parts || [[st.atoms[it.s].el, st.atoms[it.s].occ, it.color]];
      occA[k] = parts[0][1];
      occT[k] = Math.min(1, parts.reduce((sum, p) => sum + p[1], 0));
      _c.set(parts[1] ? parts[1][2] : parts[0][2]);
      colB.set([_c.r, _c.g, _c.b], 3 * k);
      if (occT[k] > 0.995) occT[k] = 1.01;     // fully occupied: no unoccupied slice
      if (!parts[1] && occA[k] > 0.995) occA[k] = 1.01;
    });
    atomMesh.geometry.setAttribute('occA', new THREE.InstancedBufferAttribute(occA, 1));
    atomMesh.geometry.setAttribute('occT', new THREE.InstancedBufferAttribute(occT, 1));
    atomMesh.geometry.setAttribute('colB', new THREE.InstancedBufferAttribute(colB, 3));
    atomMesh.userData.atoms = true;
  }
  instanced(cylGeo, solidMat, bonds.filter((b) => !b.partial), placeBond);
  instanced(cylGeo, partialMat, bonds.filter((b) => b.partial), placeBond);
  // unit cell box of the whole supercell
  if ($('showCell').checked) {
    const box = (n, color) => {
      const corners = [];
      for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) for (let k = 0; k < 2; k++) corners.push(imgVec([i * n[0], j * n[1], k * n[2]], L));
      const edges = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];
      const pos = new Float32Array(72);
      edges.forEach(([a, b], k) => { pos.set(corners[a], k * 6); pos.set(corners[b], k * 6 + 3); });
      const lines = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color }));
      lines.geometry.setAttribute('position', new THREE.BufferAttribute(pos, 3));
      root.add(lines);
      cellLines.push(lines);
    };
    box([1, 1, 1], CELL_COLORS[$('whiteBg').checked ? 'white' : 'dark']);
  }
  L.forEach((v, i) => {
    const d = new THREE.Vector3(...v).normalize();
    axArrows[i].setDirection(d);
    axLabels[i].position.copy(d).multiplyScalar(1.28);
  });
  if (S.hl) updateHighlight();             // the highlighting stays when the scene changes
}

function renderLegend() {
  const e = S.active;
  if (!e) { $('legend').innerHTML = ''; updateViewOffset(); return; }
  const seen = new Map();
  // every element, also those that are only the minor part of mixed sites
  e.st.atoms.forEach((a) => (a.parts || [[a.el, a.occ, a.color]]).forEach(([el, , color]) => { if (!seen.has(el)) seen.set(el, color); }));
  let html = [...seen].map(([el, c]) => `<i style="background:${c}"></i>${esc(el)}`).join('');
  if (e.st.atoms.some((a) => a.occ < 0.99 || (a.parts && a.parts.length > 1)))
    html += '<span title="Partly occupied sites: the slice in the atom\'s colour is the occupancy, the light rest is unoccupied"><i class="occ"></i>partly occupied</span>';
  $('legend').innerHTML = html;
  updateViewOffset();
}

function frameCamera(dir) {
  const e = S.active;
  if (!e) return;
  const L = e.st.L;
  const center = vscale(imgVec(S.sc, L), 0.5);
  const diag = Math.hypot(...imgVec(S.sc, L));
  const d = new THREE.Vector3(...(dir || [0.6, 0.45, 1])).normalize();
  controls.target.set(...center);
  camera.up.set(0, 1, 0);
  if (Math.abs(d.y) > 0.95) camera.up.set(0, 0, 1);
  const dist = (1.1 * diag) / (2 * Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)));
  camera.position.copy(controls.target).addScaledVector(d, dist);
  camera.near = Math.max(0.05, dist / 200); camera.far = dist + 50 * diag;
  camera.updateProjectionMatrix();
  controls.update();
  requestRender();
}
document.querySelectorAll('[data-view]').forEach((b) => {
  b.onclick = () => {
    const e = S.active;
    if (!e) return;
    const L = e.st.L, k = 'abc'.indexOf(b.dataset.view);
    // look along the lattice vector (down the axis towards the origin)
    frameCamera(L[k]);
  };
});
// ---------- supercell: a x b x c repeats, limited by the number of drawn atoms
const MAX_SC = 12;
function visibleAtomCount() { return S.active ? S.active.st.atoms.filter(atomShown).length : 0; }
function showSupercell(note) {
  ['scA', 'scB', 'scC'].forEach((id, k) => { $(id).value = S.sc[k]; });
  const n = visibleAtomCount() * S.sc[0] * S.sc[1] * S.sc[2];
  $('scInfo').innerHTML = note || (S.active ? `${n.toLocaleString()} atoms` : '');
}
function setSupercell(sc) {
  sc = sc.map((v) => Math.min(MAX_SC, Math.max(1, Math.round(v) || 1)));
  const n = visibleAtomCount() * sc[0] * sc[1] * sc[2];
  if (n > MAX_ATOMS) {
    showSupercell(`<span class="err">${sc.join('×')} = ${n.toLocaleString()} atoms (max ${MAX_ATOMS.toLocaleString()})</span>`);
    return false;
  }
  const changed = sc.some((v, k) => v !== S.sc[k]);
  S.sc.splice(0, 3, ...sc);               // the array belongs to the structure on screen
  showSupercell();
  if (changed) { buildScene(); frameCamera(); }
  return true;
}
// thickness of one cell along each lattice direction: the spacing of the lattice planes spanned
// by the other two vectors, 1/|b_k| (b: reciprocal vectors); correct for triclinic cells too
function cellThickness(L) {
  const Linv = inverse3(L);
  return [0, 1, 2].map((c) => 1 / Math.hypot(Linv[0][c], Linv[1][c], Linv[2][c]));
}
// repeats giving about the same thickness t in every direction; too many atoms: the largest
// repeat is reduced until the supercell fits
function fitSupercell(t) {
  if (!S.active) return;
  let sc = cellThickness(S.active.st.L).map((h) => Math.max(1, Math.min(MAX_SC, Math.round(t / h))));
  while (!setSupercell(sc) && sc.some((v) => v > 1)) {
    const k = sc.indexOf(Math.max(...sc));
    sc = sc.map((v, i) => (i === k ? v - 1 : v));
  }
}
['scA', 'scB', 'scC'].forEach((id) => {
  $(id).onchange = () => setSupercell(['scA', 'scB', 'scC'].map((x) => +$(x).value));
});
$('scCube').onclick = () => { if (S.active) fitSupercell(Math.max(...cellThickness(S.active.st.L))); };
$('scRmax').onclick = () => { if (S.active) fitSupercell(S.active.pdf.r_max); };
['showBonds', 'showCell', 'boundaryAtoms'].forEach((id) => { $(id).onchange = buildScene; });
$('showH').onchange = () => { buildScene(); showSupercell(); };
$('whiteBg').onchange = setBackground;
// the 'show' menu closes when clicking elsewhere
document.addEventListener('click', (ev) => { if (!ev.target.closest('#showMenu')) $('showMenu').open = false; });
$('savePng').onclick = () => {
  if (!S.active) return;
  // the picture without the shift for the legend column, i.e. with the structure centred
  camera.clearViewOffset();
  renderer.render(scene, camera);
  renderer.domElement.toBlob((b) => download(b, `${baseName()}_structure.png`));
  updateViewOffset();
};

// ---------- distances of a region of the PDF, highlighted in the viewer on click
// The server groups all atom pairs into distance types (symmetry-equivalent pairs, one
// representative each). A click ranks the types in the region by their share of the area under
// R(r) and shows those above the threshold as coloured pairs, with the rest of the structure dimmed.
// Colour-blind safe hues (Okabe & Ito), ordered from bright to dark; the colour of a distance is
// also muted towards grey the smaller its share is compared with the strongest one, so the
// dominant distances stand out
const HL_COLORS = ['#F0E442', '#56B4E9', '#E69F00', '#009E73', '#CC79A7', '#0072B2', '#D55E00', '#BBBBBB'];
const MAX_HIGHLIGHTS = HL_COLORS.length;
// at most this many distances are shown when none reaches the minimum share (dominantDistances)
const FALLBACK_MAX = 4;
const HL_MUTE_TO = '#5b6170', HL_MAX_MUTE = 0.6;
// a single distance or the range of a group
const distanceText = (t) => (t.dMax - t.dMin < 5e-4 ? t.dMin.toFixed(3) : `${t.dMin.toFixed(3)}–${t.dMax.toFixed(3)}`);
function highlightColor(rank, relative) {
  const mix = HL_MAX_MUTE * (1 - Math.min(1, Math.max(0, relative)));
  return `#${new THREE.Color(HL_COLORS[rank]).lerp(new THREE.Color(HL_MUTE_TO), mix).getHexString()}`;
}
// the distance list is fetched on the first click into a structure's plot
async function ensureDistances(e) {
  if (e.dist) return e.dist;
  if (!e.distRequest) {
    e.distRequest = api('/api/distances', { text: e.text, block: e.block, r_max: e.pdf.r_max })
      .then(({ distances }) => { e.dist = distances; return distances; })
      .finally(() => { e.distRequest = null; });
  }
  return e.distRequest;
}
// region around r: ± the half-width set in box 3; for the histogram, the bins whose centres lie
// in it (at least the bin at r)
function evalRegion(r) {
  const h = S.hlWidth, pdf = S.active.pdf;
  if (!S.showHist) return [r - h, r + h];
  const bin = (x) => Math.round((x - pdf.r0) / pdf.dr);
  const lo = Math.min(bin(r - h + 1e-9), bin(r)), hi = Math.max(bin(r + h - 1e-9), bin(r));
  return [pdf.r0 + (lo - 0.5) * pdf.dr, pdf.r0 + (hi + 0.5) * pdf.dr];
}
// error function (Abramowitz & Stegun 7.1.26, error < 1.5e-7)
function erf(x) {
  const t = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return x >= 0 ? y : -y;
}
// fraction of the (broadened, width s) contribution of a distance d that falls into [a, b]
function fractionIn(d, a, b, s = S.sigma) {
  if (S.showHist) return d >= a && d < b ? 1 : 0;
  const z = Math.SQRT2 * s;
  return 0.5 * (erf((b - d) / z) - erf((a - d) / z));
}
// The distance types in [a, b] whose share of the area under R(r) there reaches the threshold.
// R(r) is used because it is never negative, so the shares of all distances add up to 100 %
// whichever convention is plotted; the area of a type in R(r) is norm * w (see distance_types).
function dominantDistances(a, b) {
  const e = S.active, D = e && e.dist;
  if (!D) return { types: [], others: 0 };
  // total area under R(r) in the region, from the histograms
  // neutron partials can be negative (negative scattering lengths): the shares then refer to
  // the area under |R(r)| summed over the pairs, and the sign of each contribution is shown
  const pdf = e.pdf, neutron = S.rad === 'neutron', electron = S.rad === 'electron';
  // the neutron weight of a type depends on b of H: w = wn0 + wn1·b_H + wn2·b_H²
  const rw = radiationWeights(e, S.rad);
  if (rw.error || (neutron && !D.wn0) || (electron && !D.we)) return { types: [], others: 0 };
  // electrons: weights with f_e(0) instead of Z (distance_types)
  const W = neutron ? D.wn0.map((w0, k) => w0 + D.wn1[k] * rw.bH + D.wn2[k] * rw.bH * rw.bH) : electron ? D.we : D.w;
  const norm = neutron ? 2 / (pdf.n_atoms * rw.meanB * rw.meanB) : electron ? D.norm_e : D.norm;
  // with form factors, every pair weight is scaled with the mean of h(Q) over [0, Q max]
  const fq = S.showHist ? null : meanRatios(e, S.rad), fac = (l) => (fq ? fq[l] : 1);
  const key = (neutron ? `neutron/${e.deut}` : S.rad) + (fq ? `/f${S.qmax}` : '');
  e.Rtot = e.Rtot || {};
  if (!e.Rtot[key]) {
    const sum = new Float64Array(pdf.n);
    Object.entries(pdf.partials).forEach(([l, y]) => { const f = Math.abs(rw.scale(l)) * fac(l); y.forEach((v, k) => { sum[k] += v * f; }); });
    e.Rtot[key] = sum;
  }
  const Rabs = e.Rtot[key];
  // with a width per pair (widthMode), the cells and the types have their own widths
  const wm = widthMode(e), adp = useAdp(e);
  const reach = S.showHist ? 0 : wm ? 6 * Math.sqrt((mMax(e) + S.sigma * S.sigma) * Math.max(1, widthFactor(b + 6))) : 6 * S.sigma;
  let total = 0;
  if (wm) {
    Object.entries(pairCells(e)).forEach(([l, c]) => {
      const f = Math.abs(rw.scale(l)) * fac(l);
      for (let q = 0; q < c.b.length; q++) {
        const r = pdf.r0 + c.b[q] * pdf.dr;
        if (r < a - reach || r > b + reach) continue;
        total += Math.abs(c.w[q]) * f * pdf.dr * fractionIn(r, a, b, peakWidth(c.m[q], c.k[q], r, c.nb ? c.nb[q] : 0));
      }
    });
  } else {
    const k0 = Math.max(0, Math.floor((a - reach - pdf.r0) / pdf.dr)), k1 = Math.min(pdf.n - 1, Math.ceil((b + reach - pdf.r0) / pdf.dr));
    for (let k = k0; k <= k1; k++) total += Rabs[k] * pdf.dr * fractionIn(pdf.r0 + k * pdf.dr, a, b);
  }
  const nb = (k) => (D.nb ? D.nb[k] : 0);
  const typeWidth = (k) => (wm ? (adp ? peakWidth(D.m[k], D.k[k], D.d[k], nb(k)) : peakWidth(0, 2, D.d[k], nb(k))) : S.sigma);
  if (!(total > 0)) return { types: [], others: 0 };
  // types are sorted by d: start at the first one that can reach the region
  let k = 0, hi = D.d.length;
  while (k < hi) { const m = (k + hi) >> 1; if (D.d[m] < a - reach) k = m + 1; else hi = m; }
  const cand = [];
  for (; k < D.d.length && D.d[k] <= b + reach; k++) {
    const pair = [e.st.atoms[D.i[k]].el, e.st.atoms[D.j[k]].el].sort().join('-');
    if (S.hidden.has(pair)) continue;     // partials hidden in the plot are not highlighted
    const share = norm * Math.abs(W[k]) * fac(pair) * fractionIn(D.d[k], a, b, typeWidth(k)) / total;
    if (share > 1e-5) cand.push({ k, pair: pair.replace('-', '–'), d: D.d[k], share, negative: W[k] < 0 });
  }
  // Chemically nearly identical distances form one group: the same element pair (and sign) at
  // distances within S.hlGroup of the shortest one of the group. In sorted order this is one pass;
  // the fixed width of a group (instead of chaining neighbours) keeps groups short also where
  // distances are dense. Symmetry-equivalent pairs are already one type each (server).
  const groups = [];
  const byPair = new Map();
  cand.forEach((c) => {
    const key = `${c.pair}/${c.negative}`;
    if (!byPair.has(key)) byPair.set(key, []);
    byPair.get(key).push(c);
  });
  byPair.forEach((list) => {
    list.sort((p, q) => p.d - q.d);
    let g = null;
    list.forEach((c) => {
      if (!g || c.d - g.dMin > S.hlGroup + 1e-9) {
        g = { ks: [], pair: c.pair, negative: c.negative, dMin: c.d, dMax: c.d, share: 0, n: 0 };
        groups.push(g);
      }
      g.ks.push(c.k);
      g.dMax = c.d;
      g.share += c.share;
      g.n += D.n[c.k];
    });
  });
  groups.sort((p, q) => q.share - p.share);
  let strong = groups.filter((g) => g.share >= S.hlMin), below = false;
  // If no group reaches the minimum share (e.g. a broad peak of several distances that each hold a
  // small part of it), the strongest ones are shown anyway, marked as below it: those with at least
  // half the share of the strongest, at most FALLBACK_MAX, so that a click always shows something
  if (!strong.length && groups.length) {
    strong = groups.filter((g) => g.share >= groups[0].share / 2).slice(0, FALLBACK_MAX);
    below = true;
  }
  const types = strong.slice(0, MAX_HIGHLIGHTS)
    .map((g, rank) => ({ ...g, color: highlightColor(rank, g.share / strong[0].share) }));
  return { types, below, others: Math.max(0, 1 - types.reduce((sum, t) => sum + t.share, 0)), more: below ? 0 : strong.length - types.length };
}
// (re)evaluates the highlighted region, e.g. after a click or a change of σ or the options
async function updateHighlight() {
  drawHlRegion();
  const e = S.active;
  if (!e || !S.hl) { highlightDistances([]); return; }
  if (!e.dist) {
    $('hlLegend').innerHTML = '<div><span>finding the distances…</span></div>';
    $('hlLegend').style.top = `${$('toolbar').offsetTop + $('toolbar').offsetHeight + 6}px`;
    $('hlLegend').hidden = false;
    try { await ensureDistances(e); } catch (err) { fail(err); }
    if (e !== S.active || !S.hl) return;
  }
  const [a, b] = evalRegion(S.hl.r);
  const result = dominantDistances(a, b);
  highlightDistances(result.types, { a, b, ...result });
}

let hlGroup = null, hlKey = '';
const MAX_HIGHLIGHT_PAIRS = 10000;
// rod radius of the highlighted pairs (S.hlRod, Å) and opacity of the rest of the structure while
// distances are highlighted (S.hlDim, 0: hidden) are set in box 3
let dimmed = false;
function applyDim() {
  const op = dimmed ? S.hlDim : 1;
  [solidMat, atomMat].forEach((m) => {
    m.transparent = op < 1; m.opacity = op; m.depthWrite = op >= 1; m.visible = op > 0; m.needsUpdate = true;
  });
  partialMat.opacity = dimmed ? S.hlDim * 0.6 : 0.45;
  partialMat.visible = op > 0;
  partialMat.needsUpdate = true;
  requestRender();
}
function inverse3(m) {
  const [[a, b, c], [d, e, f], [g, h, i]] = m;
  const A = e * i - f * h, B = f * g - d * i, C = d * h - e * g, det = a * A + b * B + c * C;
  return [[A, c * h - b * i, b * f - c * e], [B, a * i - c * g, c * d - a * f], [C, b * g - a * h, a * e - b * d]]
    .map((row) => row.map((v) => v / det));
}
// all pairs of a distance type in the cell: same two site labels at the same distance as its
// representative (symmetry-equivalent pairs), as [i, j, cell offset of j]; cached per structure
function typePairs(e, k) {
  e.pairCache = e.pairCache || new Map();
  if (e.pairCache.has(k)) return e.pairCache.get(k);
  const st = e.st, L = st.L, D = e.dist, d = D.d[k];
  const la = st.atoms[D.i[k]].label, lb = st.atoms[D.j[k]].label;
  const A = [], B = [];
  st.atoms.forEach((a, s) => { if (a.label === la) A.push(s); if (a.label === lb) B.push(s); });
  // cell offsets needed: distance / spacing of the lattice planes, rounded up, + 1
  const Linv = inverse3(L);
  const reach = [0, 1, 2].map((c) => Math.ceil(d * Math.hypot(Linv[0][c], Linv[1][c], Linv[2][c])) + 1);
  const pairs = [];
  for (const i of A) {
    const xi = st.atoms[i].xyz;
    for (const j of B) {
      const xj = st.atoms[j].xyz;
      for (let n0 = -reach[0]; n0 <= reach[0]; n0++) for (let n1 = -reach[1]; n1 <= reach[1]; n1++) for (let n2 = -reach[2]; n2 <= reach[2]; n2++) {
        const t = imgVec([n0, n1, n2], L);
        const dist = Math.hypot(xj[0] + t[0] - xi[0], xj[1] + t[1] - xi[1], xj[2] + t[2] - xi[2]);
        if (Math.abs(dist - d) > 6e-4) continue;
        // like pairs are found from both ends: keep each once
        if (la === lb && (j < i || (j === i && n0 * 1e6 + n1 * 1e3 + n2 < 0))) continue;
        pairs.push([i, j, [n0, n1, n2]]);
      }
    }
  }
  e.pairCache.set(k, pairs);
  return pairs;
}
// draws the pairs of the given distance types in all shown cells; info: region and remainder
function highlightDistances(types, info) {
  const key = S.active && info ? `${S.active.id}:${S.rad}:${S.hlCount}:${types.map((t) => `${t.ks.join('+')}/${t.share.toFixed(4)}`).join(',')}:${info.a}:${info.b}` : '';
  if (key === hlKey) return;
  hlKey = key;
  if (hlGroup) {
    root.remove(hlGroup);
    hlGroup.children.forEach((o) => { o.material.dispose(); o.dispose?.(); });
    hlGroup = null;
  }
  const on = types.length > 0 && !!S.active;
  // dim (or hide) everything else
  dimmed = on;
  applyDim();
  $('hlLegend').hidden = !info;
  requestRender();
  if (!info) { updateViewOffset(); return; }
  // below the toolbar, which wraps to several lines in narrow windows
  $('hlLegend').style.top = `${$('toolbar').offsetTop + $('toolbar').offsetHeight + 6}px`;
  const pct = (v) => `${(100 * v).toFixed(1)} %`;
  const head = `<div class="lock">${info.a.toFixed(2)}–${info.b.toFixed(2)} Å: share of the ${S.rad === 'neutron' ? `neutron |${nameHtml('R(r)')}|` : `${S.rad === 'electron' ? 'electron' : 'X-ray'} ${nameHtml('R(r)')}`} area</div>`;
  const foot = (info.others > 0.0005 ? `<div><i style="background:transparent"></i>other distances ${pct(info.others)}${info.more ? ` (${info.more} more above ${pct(S.hlMin)})` : ''}</div>` : '')
    + '<div><span>click the highlighted region or press Esc to remove</span></div>';
  if (!on) {
    $('hlLegend').innerHTML = `${head}<div><span>no distance reaches ${pct(S.hlMin)} here</span></div>${foot}`;
    updateViewOffset();
    return;
  }
  const e = S.active, st = e.st, L = st.L;
  const imgs = [];
  for (let i = 0; i < S.sc[0]; i++) for (let j = 0; j < S.sc[1]; j++) for (let k = 0; k < S.sc[2]; k++) imgs.push([i, j, k]);
  // pairs of every type in every shown cell, starting from atoms inside the cells
  const bonds = [], ends = new Map();
  let truncated = false;
  // with a limit per distance (S.hlCount), the pairs nearest to the centre of the shown cells
  const centre = imgVec(S.sc.map((n) => n / 2), L);
  const toCentre = (p) => Math.hypot((p.a[0] + p.b[0]) / 2 - centre[0], (p.a[1] + p.b[1]) / 2 - centre[1], (p.a[2] + p.b[2]) / 2 - centre[2]);
  const lists = types.map((t) => {
    const list = [];
    for (const img of imgs) {
      for (const [i, j, n] of t.ks.flatMap((k) => typePairs(e, k))) {
        const nj = vadd(img, n);
        list.push({ i, j, img, nj, a: vadd(st.atoms[i].xyz, imgVec(img, L)), b: vadd(st.atoms[j].xyz, imgVec(nj, L)) });
      }
    }
    t.all = list.length;
    return list;
  });
  // the slider covers the numbers of pairs of these distances; a limit that no longer limits
  // anything (e.g. after clicking a peak with fewer pairs) becomes 'all'
  hlMaxPairs = Math.max(...types.map((t) => t.all));
  if (S.hlCount >= hlMaxPairs) S.hlCount = Infinity;
  syncCountSlider();
  types.forEach((t, ti) => {
    let list = lists[ti];
    if (list.length > S.hlCount) {
      list.forEach((p) => { p.dc = toCentre(p); });
      list = list.sort((p, q) => p.dc - q.dc).slice(0, S.hlCount);
    }
    t.count = 0;
    for (const p of list) {
      if (bonds.length >= MAX_HIGHLIGHT_PAIRS) { truncated = true; return; }
      bonds.push({ a: p.a, b: p.b, color: t.color });
      ends.set(`${p.i}:${p.img}`, { s: p.i, x: p.a });
      ends.set(`${p.j}:${p.nj}`, { s: p.j, x: p.b });
      t.count++;
    }
  });
  hlGroup = new THREE.Group();
  const glow = (mat, v) => { mat.emissive = new THREE.Color(0xffffff); mat.emissiveIntensity = v; return mat; };
  const rodMat = glow(new THREE.MeshStandardMaterial({ roughness: 0.4 }), 0.12);
  rodMat.onBeforeCompile = (sh) => {
    sh.uniforms.uGlow = hlGlowUniform;
    sh.fragmentShader = `uniform float uGlow;\n${sh.fragmentShader}`.replace('#include <emissivemap_fragment>', `#include <emissivemap_fragment>
      diffuseColor.rgb *= min(uGlow, 1.0);
      totalEmissiveRadiance = totalEmissiveRadiance * min(uGlow, 1.0) + vColor.rgb * 0.7 * max(uGlow - 1.0, 0.0);`);
  };
  const bondMesh = new THREE.InstancedMesh(cylGeo, rodMat, Math.max(bonds.length, 1));
  bonds.forEach((b, k) => {
    placeCylinder(_dummy, b.a, b.b, S.hlRod);
    _dummy.updateMatrix();
    bondMesh.setMatrixAt(k, _dummy.matrix);
    bondMesh.setColorAt(k, _c.set(b.color));
  });
  bondMesh.count = bonds.length;
  const atoms = [...ends.values()];
  const atomMesh = new THREE.InstancedMesh(sphereGeo, glow(new THREE.MeshStandardMaterial({ roughness: 0.4 }), 0.08), Math.max(atoms.length, 1));
  atoms.forEach((a, k) => {
    const r = atomRadius(st.atoms[a.s]) * 1.2;
    _dummy.position.set(...a.x); _dummy.quaternion.identity(); _dummy.scale.set(r, r, r);
    _dummy.updateMatrix();
    atomMesh.setMatrixAt(k, _dummy.matrix);
    atomMesh.setColorAt(k, _c.set(st.atoms[a.s].color));
  });
  atomMesh.count = atoms.length;
  [bondMesh, atomMesh].forEach((m) => { m.computeBoundingSphere(); hlGroup.add(m); });
  root.add(hlGroup);
  $('hlLegend').innerHTML = head
    + (info.below ? `<div><span>no distance reaches ${pct(S.hlMin)} here; the strongest are shown</span></div>` : '')
    + types.map((t) => `<div><i style="background:${t.color}"></i>${esc(t.pair)} <b>${distanceText(t)} Å</b>
      ${pct(t.share)}${t.negative ? ' <span class="neg">negative</span>' : ''} <span>· ${t.n} pairs per cell${t.ks.length > 1 ? `, ${t.ks.length} distances` : ''}${t.count < t.all ? `; ${t.count} of ${t.all} drawn` : ''}</span></div>`).join('')
    + (truncated ? `<div><span>only the first ${MAX_HIGHLIGHT_PAIRS} pairs are drawn</span></div>` : '') + foot;
  updateViewOffset();
}
const _dummy = new THREE.Object3D();
function placeCylinder(mesh, a, b, r) {
  _d.set(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
  const len = _d.length() || 1e-6;
  mesh.quaternion.setFromUnitVectors(_Y, _d.multiplyScalar(1 / len));
  mesh.position.set((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2);
  mesh.scale.set(r, len, r);
}

// hover: element, label and occupancy of the atom under the mouse
const ray = new THREE.Raycaster(), mouse = new THREE.Vector2();
renderer.domElement.addEventListener('pointermove', (ev) => {
  const tip = $('tooltip');
  if (ev.buttons || !S.active) { tip.hidden = true; return; }
  const b = renderer.domElement.getBoundingClientRect();
  mouse.set(((ev.clientX - b.left) / b.width) * 2 - 1, -((ev.clientY - b.top) / b.height) * 2 + 1);
  ray.setFromCamera(mouse, camera);
  const hit = ray.intersectObjects(meshes.filter((m) => m.userData.atoms))[0];
  if (!hit) { tip.hidden = true; return; }
  const a = S.active.st.atoms[hit.object.userData.items[hit.instanceId].s];
  tip.innerHTML = `<b>${esc(a.label)}</b> ${esc(a.species)}`;
  tip.hidden = false;
  // to the lower right of the cursor; flipped to the other side near the right and bottom edges
  let tx = ev.clientX - b.left + 14, ty = ev.clientY - b.top + 10;
  if (tx + tip.offsetWidth > b.width - 4) tx = ev.clientX - b.left - tip.offsetWidth - 10;
  if (ty + tip.offsetHeight > b.height - 4) ty = ev.clientY - b.top - tip.offsetHeight - 10;
  tip.style.left = `${Math.max(4, tx)}px`; tip.style.top = `${Math.max(4, ty)}px`;
});
renderer.domElement.addEventListener('pointerleave', () => { $('tooltip').hidden = true; });

function loop() {
  if (needsRender) {
    needsRender = false;
    renderer.render(scene, camera);
    if (S.active) renderCompass();
  }
  requestAnimationFrame(loop);
}
requestAnimationFrame(loop);

// ------------------------------------------------------------------ examples from the COD
const CATEGORIES = { inorganic: 'Inorganic', organic: 'Organic', hybrid: 'Hybrid (metal–organic)' };
(async () => {
  try {
    const catalog = await (await fetch('examples/catalog.json')).json();
    const sel = $('examples');
    Object.entries(CATEGORIES).forEach(([key, title]) => {
      const group = document.createElement('optgroup');
      group.label = title;
      catalog.filter((x) => x.category === key).forEach((x) => {
        const o = new Option(`${x.name} – ${x.formula}`, x.file);
        o.title = `COD ${x.cod}: ${x.reference}${x.temperature ? `, ${x.temperature} K` : ''}${x.note ? ` (${x.note})` : ''}`;
        group.append(o);
      });
      sel.append(group);
    });
    sel.onchange = async () => {
      const x = catalog.find((c) => c.file === sel.value);
      sel.value = '';
      if (!x) return;
      try {
        const text = await (await fetch(`examples/${x.file}`)).text();
        const e = await loadText(`COD ${x.cod}.cif`, text, x.name);
        if (e) { e.source = x; renderStructInfo(); }
      } catch (err) { fail(err); }
    };
  } catch (err) { console.error(err); }
})();

// ------------------------------------------------------------------ files: button and drag & drop
$('file').onchange = async () => { const files = [...$('file').files]; $('file').value = ''; await openFiles(files); };
let dragDepth = 0;
const hasFiles = (ev) => [...(ev.dataTransfer?.types || [])].includes('Files');
window.addEventListener('dragenter', (ev) => { if (hasFiles(ev)) { dragDepth++; $('dropHint').hidden = false; } });
window.addEventListener('dragleave', (ev) => { if (hasFiles(ev) && --dragDepth <= 0) { dragDepth = 0; $('dropHint').hidden = true; } });
window.addEventListener('dragover', (ev) => { if (hasFiles(ev)) ev.preventDefault(); });
window.addEventListener('drop', (ev) => {
  if (!hasFiles(ev)) return;
  ev.preventDefault();
  dragDepth = 0; $('dropHint').hidden = true;
  openFiles([...ev.dataTransfer.files]);
});

// ------------------------------------------------------------------ info icons
// a small "i" next to headings/controls; its data-tip text appears in a floating box on hover
(() => {
  const tip = document.createElement('div');
  tip.id = 'infotip'; tip.hidden = true; document.body.appendChild(tip);
  const render = (text) => {
    tip.replaceChildren(...text.split('\n').map((line) => {
      const p = document.createElement('div');
      const m = line.match(/^(Ticked|Unticked):\s*/);
      if (m) {
        const b = document.createElement('b');
        b.className = 'tick'; b.textContent = `${m[1]}:`;
        p.append(b, ` ${line.slice(m[0].length)}`);
      } else p.textContent = line;
      return p;
    }));
  };
  const show = (el) => {
    render(el.dataset.tip); tip.hidden = false;
    const W = window.innerWidth, H = window.innerHeight, m = 8;
    const r = el.getBoundingClientRect();
    // long texts (e.g. Convention) are taller than the space above or below the icon: widen the
    // box step by step until it fits, at most to the width of the window
    const room = Math.max(r.top, H - r.bottom) - 6 - m;
    tip.style.maxWidth = '';
    for (let mw = 320; tip.offsetHeight > room && mw < W - 2 * m; ) {
      mw = Math.min(W - 2 * m, mw + 120);
      tip.style.maxWidth = `${mw}px`;
    }
    if (tip.offsetHeight > room) {
      // fits neither above nor below: beside the icon, on the wider side, over the full height
      const left = r.left > W - r.right, side = (left ? r.left : W - r.right) - 6 - m;
      tip.style.maxWidth = `${Math.max(320, side)}px`;
      const w = tip.offsetWidth, h = tip.offsetHeight;
      const x = left ? r.left - 6 - w : r.right + 6;
      const y = Math.min(H - h - m, Math.max(m, r.top + r.height / 2 - h / 2));
      tip.style.left = `${Math.max(m, Math.min(W - w - m, x))}px`; tip.style.top = `${Math.max(m, y)}px`;
      return;
    }
    const w = tip.offsetWidth, h = tip.offsetHeight;
    const x = Math.min(W - w - m, Math.max(m, r.left + r.width / 2 - w / 2));
    let y = r.bottom + 6;
    if (y + h > H - m) y = r.top - h - 6;
    tip.style.left = `${Math.max(m, x)}px`; tip.style.top = `${Math.max(m, y)}px`;
  };
  document.querySelectorAll('i.info').forEach((el) => { el.tabIndex = 0; });
  document.addEventListener('mouseover', (e) => { const el = e.target.closest?.('i.info'); if (el) show(el); });
  document.addEventListener('mouseout', (e) => { if (e.target.closest?.('i.info')) tip.hidden = true; });
  document.addEventListener('focusin', (e) => { if (e.target.matches?.('i.info')) show(e.target); });
  document.addEventListener('focusout', (e) => { if (e.target.matches?.('i.info')) tip.hidden = true; });
  // icons sit inside <label>s: a click must not toggle the associated checkbox
  document.addEventListener('click', (e) => { if (e.target.closest?.('i.info')) e.preventDefault(); }, true);
})();

// ------------------------------------------------------------------ control states
// controls that cannot have any effect in the current state are greyed out and locked; a label
// is dimmed only when every control in it is locked
function setEnabled(el, on) {
  if (typeof el === 'string') el = $(el);
  if (!el) return;
  el.disabled = !on;
  const lab = el.closest('label');
  if (lab) lab.classList.toggle('off', [...lab.querySelectorAll('input, select, button')].every((c) => c.disabled));
}
// which atoms have displacement parameters (a warning if the CIF has none)
function adpText(a) {
  const parts = [a.aniso ? `${a.aniso} anisotropic` : '', a.iso ? `${a.iso} isotropic` : ''].filter(Boolean);
  const missing = a.missing.map(esc).join(', ') + (a.n_missing_labels > a.missing.length ? ', …' : '');
  return { parts, missing };
}
function renderAdpNote(e) {
  const note = $('adpNote');
  if (!e || S.showHist) { note.innerHTML = ''; return; }
  const a = e.st.adp, { missing } = adpText(a);
  if (S.bmode !== 'adp' || !a.none) { note.innerHTML = deltaNote(e); return; }
  note.innerHTML = deltaNote(e) + (a.none === a.sites
    ? '<div class="warn">The CIF contains no (valid) displacement parameters: every pair is broadened with the constant σ.</div>'
    : `<div class="warn">${a.none} of ${a.sites} sites have no displacement parameters (${missing}): they count with U = σ²/2 = ${(S.sigma * S.sigma / 2).toFixed(4)} Å².</div>`);
}
// δ₁ and δ₂ are a series in 1/r: where 1 − δ₁/r − δ₂/r² reaches 0, the widths would be zero (pdf.zero_width_radius())
function zeroWidthRadius() {
  if (!S.d1 && !S.d2) return 0;
  const hi = (S.d1 + Math.sqrt(S.d1 * S.d1 + 4 * S.d2)) / 2;
  if (!S.qb) return hi;
  for (let k = 20000; k > 0; k--) { const r = 1e-6 + (hi - 1e-6) * k / 20000; if (widthFactor(r) <= 0) return r; }
  return 0;
}
function deltaNote(e) {
  const r0 = zeroWidthRadius();
  if (!r0 || !e || !e.pdf) return '';
  let rMin = Infinity;
  Object.values(pairCells(e)).forEach((c) => { for (let i = 0; i < c.b.length; i++) if (c.w[i]) rMin = Math.min(rMin, e.pdf.r0 + c.b[i] * e.pdf.dr); });
  if (!(rMin < r0)) return '';
  return `<div class="warn">With these δ₁ and δ₂, the widths of the pairs closer than ${r0.toFixed(2)} Å (the shortest: ${rMin.toFixed(2)} Å) would be zero; they get the smallest width ${SIGMA_MIN} Å. 1 − δ₁/r − δ₂/r² should stay well above 0 at the shortest distance.</div>`;
}
function updateControlStates() {
  const e = S.active, has = !!(e && current);
  // viewer
  ['scA', 'scB', 'scC', 'scCube', 'scRmax', 'showBonds', 'boundaryAtoms', 'showCell', 'savePng'].forEach((id) => setEnabled(id, !!e));
  setEnabled('showH', !!e && e.st.atoms.some((a) => a.el === 'H' || a.el === 'D'));
  document.querySelectorAll('[data-view]').forEach((b) => setEnabled(b, !!e));
  // plot
  ['exportCsv', 'exportSvg', 'exportPng', 'modeZoom', 'modePan', 'rFrom', 'rTo', 'methods'].forEach((id) => setEnabled(id, has));
  setEnabled('resetZoom', has && !!S.xr);
  // options
  setEnabled('deut', hasHydrogen(e) && !e.pdf.neutron.error);
  $('deut').title = e && !hasHydrogen(e) ? 'The structure contains no hydrogen.' : '';
  // widths: the displacement parameters need some in the CIF; σ acts on the atoms without them
  const adpAvail = hasAdp(e), adpOn = adpAvail && S.bmode === 'adp';
  setEnabled('bAdp', !S.showHist && adpAvail);
  setEnabled('bConst', !S.showHist && !!e);
  $('bAdp').checked = adpOn;
  $('bConst').checked = !adpOn;
  $('bAdp').closest('label').title = e && !adpAvail ? 'The CIF contains no displacement parameters.' : '';
  const sigmaUsed = !adpOn || e.st.adp.none > 0;
  setEnabled('sigma', !S.showHist && sigmaUsed);
  setEnabled('sigmaRange', !S.showHist && sigmaUsed);
  ['delta1', 'delta2', 'qbroad'].forEach((id) => setEnabled(id, !S.showHist));
  BOND_INPUTS.forEach((id) => setEnabled(id, !S.showHist && !!(e && e.pdf.cells)));
  renderAdpNote(e);
  // reciprocal space: nothing acts on the histogram or N(r); the form factors only on X-rays.
  // A structure with elements without form factors uses the constant f = Z (shown as chosen).
  const withF = S.rad !== 'neutron';         // X-rays and electrons have form factors
  const ffError = e && withF && e.pdf[S.rad].error, inQ = !S.showHist && !CONV[S.conv].totalOnly, xray = withF;
  setEnabled('formFactors', inQ && xray && !ffError);
  setEnabled('constantF', inQ && xray);
  $('formFactors').checked = S.ff && !ffError;
  $('constantF').checked = !$('formFactors').checked;
  $('formFactors').closest('label').title = ffError ? `${ffError} The constant f(0) is used.` : '';
  setEnabled('termination', inQ);
  setEnabled('qmax', inQ && (S.term || (xray && S.ff && !ffError)));
  const labels = e ? partialLabels() : [], totalOnly = !!CONV[S.conv].totalOnly;
  setEnabled('curvesAll', has && [...(totalOnly ? [] : labels), 'total'].some((l) => S.hidden.has(l)));
  setEnabled('curvesNone', has && !totalOnly && labels.some((l) => !S.hidden.has(l)));
  setEnabled('hlClear', !!S.hl);
}

setBackground();
updatePdf(false);
renderCalcInfo();

// ------------------------------------------------------------------ result of the command line tool
// `xPDFsim file.cif ...` shows its result here: the file and its settings come from the server
const CLI_CONVENTIONS = { G_r: 'G', g_r: 'g', D_r: 'D', GK_r: 'GK', R_r: 'R', rho_r: 'rho', T_r: 'T', N_r: 'N' };
(async () => {
  if (STATIC_BUILD) {                      // no command line tool behind the static build; start
    local ??= import('./local.js').then((m) => m.start());   // loading Python while the user picks a file
    return;
  }
  try {
    const pre = await (await fetch('api/startup')).json();
    if (!pre.text) return;
    const st = pre.settings || {};
    if (st.r_max) $('rMax').value = st.r_max;
    if (st.dr) $('binWidth').value = st.dr;
    if (st.q_max) $('qmax').value = st.q_max;
    S.ff = st.form_factors !== false;
    $('termination').checked = !!st.termination;
    setQ();
    if (st.sigma) { $('sigma').value = st.sigma; setSigma(st.sigma); }
    S.bmode = st.broadening === 'adp' ? 'adp' : 'constant';
    $('delta1').value = st.delta1 || 0; $('delta2').value = st.delta2 || 0; $('qbroad').value = st.qbroad || 0;
    BOND_INPUTS.forEach((id, n) => { $(id).value = (st.bond_corr || [])[n] || 0; });
    setWidths();
    setLayer(!!st.histogram);
    if (CLI_CONVENTIONS[st.pdf_type]) S.conv = CLI_CONVENTIONS[st.pdf_type];
    S.rad = ['neutron', 'electron'].includes(st.radiation) ? st.radiation : 'xray';
    const first = await loadText(pre.file, pre.text);
    if (st.deuteration != null) {
      S.entries.filter((x) => x.text === first.text).forEach((x) => { x.deut = st.deuteration; });
      $('deut').value = st.deuteration;
      updatePdf(false);
    }
  } catch (err) { fail(err); }
})();
