import { LinePlot, link, legend } from './plot.js';
const d3 = window.d3;
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f = (v, n = 2) => v == null || !isFinite(v) ? '–' : (+v).toFixed(n);

const SHORT = { 'prl-P1': '1 EPP step', 'prl-P2': '2 EPP steps', 'prl-P3': '3 EPP steps',
  'reid93-budget': 'within budget', 'reid93-econ': 'economical', 'pwa93-budget': 'within budget', 'pwa93-econ': 'economical' };
const REID = { eta: 0.02514, PD: null };

const J = await fetch('data/sd.json').then(r => r.json());
const sols = J.solutions;
let cur = sols.find(s => s.id === location.hash.slice(1)) || sols.find(s => s.id === 'prl-P3');
let model = cur.target;

// ---------- picker
const groups = [...new Set(sols.map(s => s.group))];
const pick = document.getElementById('pick');
pick.innerHTML = groups.map(g => `<fieldset><legend>${esc(g)}</legend>${sols.filter(s => s.group === g)
  .map(s => `<button data-id="${esc(s.id)}">${esc(SHORT[s.id] || s.label)}</button>`).join('')}</fieldset>`).join('')
  + `<fieldset><legend>Data points shown</legend><select id="model" aria-label="Data shown">${Object.keys(J.data)
  .map(m => `<option>${esc(m)}</option>`).join('')}</select></fieldset>`;
pick.addEventListener('click', e => { const b = e.target.closest('button[data-id]'); if (b) select(b.dataset.id); });
const msel = document.getElementById('model');
msel.addEventListener('change', () => { model = msel.value; render(); });
window.addEventListener('hashchange', () => { const s = sols.find(s => s.id === location.hash.slice(1)); if (s && s !== cur) select(s.id); });

function select(id) {
  cur = sols.find(s => s.id === id); model = cur.target;
  if (location.hash.slice(1) !== id) history.replaceState(null, '', '#' + id);
  render();
}

// ---------- plots
const T = J.tdense, TD = J.tlab;
const phOpt = n => ({ x: { label: 'T_lab (MeV)', name: 'T_lab', domain: [0, 350] }, y: { label: n, unit: '°' } });
const ph = [new LinePlot(document.getElementById('ph1'), phOpt('δ (deg)')),
  new LinePlot(document.getElementById('ph2'), phOpt('δ (deg)')),
  new LinePlot(document.getElementById('ph3'), phOpt('ε (deg)'))];
link(ph);
const poOpt = (dom) => ({ x: { label: 'r (fm)', name: 'r', domain: [0, 4] }, y: { label: 'MeV', unit: 'MeV', domain: dom } });
const po = [new LinePlot(document.getElementById('po1'), poOpt([-150, 250])),
  new LinePlot(document.getElementById('po2'), poOpt([-100, 250])),
  new LinePlot(document.getElementById('po3'), poOpt([-250, 60]))];
link(po);
const dp = new LinePlot(document.getElementById('deut'), { x: { label: 'r (fm)', name: 'r', domain: [0, 15] }, y: { label: 'fm⁻¹ᐟ²' } });

legend(document.getElementById('phLegend'), [
  { name: 'pole formula (³S₁ / ³D₁ / ε₁)', color: 'var(--s)' }, { name: 'numerical solution', color: 'var(--ink)', kind: 'dot' },
  { name: 'NN-OnLine data', color: 'var(--data)', kind: 'dot' }]);
legend(document.getElementById('poLegend'), [
  { name: 'inverted potential', color: 'var(--s)' }, { name: 'before mixing (diagonal Darboux)', color: 'var(--s)', kind: 'dash' },
  { name: 'Reid93', color: 'var(--ref)', kind: 'thin' }]);
legend(document.getElementById('dLegend'), [
  { name: 'u (S state)', color: 'var(--s)' }, { name: 'w (D state)', color: 'var(--d)' }, { name: 'Reid93', color: 'var(--ref)', kind: 'dash thin' }]);

function render() {
  pick.querySelectorAll('button[data-id]').forEach(b => b.setAttribute('aria-pressed', b.dataset.id === cur.id));
  msel.value = model;
  const s = cur, dat = J.data[model];
  const every = (a, n) => a.filter((_, i) => i % n === 0);
  const cols = ['var(--s)', 'var(--d)', 'var(--mix)'];
  ['d1', 'd2', 'eps'].forEach((key, j) => {
    ph[j].set([
      { name: model, color: 'var(--data)', x: TD, y: dat[key], dots: true, r: 2.6 },
      { name: 'formula', color: cols[j], x: T, y: s.dense[key], width: 2.2 },
      { name: 'numerical', color: 'var(--ink)', x: every(TD, 3), y: every(s.num[key], 3), dots: true, r: 1.9 }]);
  });
  ['V11', 'V22', 'V12'].forEach((key, j) => {
    const c = cols[j];
    const ser = [{ name: 'Reid93', color: 'var(--ref)', x: J.r, y: J.reid.pot[key], width: 1.2 }];
    if (key !== 'V12') ser.push({ name: 'before mixing', color: c, x: J.r, y: s.pot0[key], dash: '5 4', width: 1.6 });
    ser.push({ name: 'inverted', color: c, x: J.r, y: s.pot[key], width: 2.2 });
    po[j].set(ser);
  });
  dp.set([
    { name: 'Reid93 u', color: 'var(--ref)', x: J.reid.deut.r, y: J.reid.deut.u, width: 1, dash: '4 3' },
    { name: 'Reid93 w', color: 'var(--ref)', x: J.reid.deut.r, y: J.reid.deut.w, width: 1, dash: '4 3' },
    { name: 'u', color: 'var(--s)', x: s.deut.r, y: s.deut.u, width: 2.2 },
    { name: 'w', color: 'var(--d)', x: s.deut.r, y: s.deut.w, width: 2.2 }]);

  // key figures (rms against the chosen data set, from the numerical phases)
  const rms = (a, b) => Math.sqrt(d3.mean(a.map((v, i) => (v - b[i]) ** 2)));
  const nuv = Array.isArray(s.nu) ? s.nu : [s.nu, s.nu];
  const k = [
    ['s', `rms δ(³S₁) vs ${model}`, f(rms(s.num.d1, dat.d1)) + '°'],
    ['d', `rms δ(³D₁) vs ${model}`, f(rms(s.num.d2, dat.d2), 3) + '°'],
    ['m', `rms ε₁ vs ${model}`, f(rms(s.num.eps, dat.eps)) + '°'],
    ['', 'free parameters', `${s.nfree}`, 'Reid93 uses 9'],
    ['', 'asymptotic D/S ratio η', f(s.eta, 4), 'Reid93: 0.0251'],
    ['', 'D-state probability', f(100 * s.deut.PD, 2) + '%', `Reid93: ${f(100 * J.reid.deut.PD, 2)}%`]];
  document.getElementById('kfig').innerHTML = k.map(([c, a, b, d]) => `<div class="${c}"><small>${esc(a)}</small><b>${esc(b)}</b>${d ? `<small>${esc(d)}</small>` : ''}</div>`).join('');
  document.getElementById('kfigNote').textContent =
    `${s.label}. Cores ν = (${nuv[0]}, ${nuv[1]}); deuteron binding fixed by the pole κ = ${f(s.bound_s[0], 5)} fm⁻¹ (B = ${f(s.bound_s[0] ** 2 / J.two_mu, 4)} MeV).`;

  drawPoles(s);
  document.getElementById('eppTable').innerHTML = `<table class="t" style="margin-top:8px"><thead><tr><th>EPP step</th><th>E_R (fm⁻²)</th><th>E_I (fm⁻²)</th></tr></thead><tbody>${
    s.ER.map((e, i) => `<tr><td>${i + 1}</td><td>${f(e, 4)}</td><td>${f(s.EI[i], 5)}</td></tr>`).join('')}</tbody></table>`;
  table();
}

// ---------- poles strip chart
const pe = document.getElementById('poles'); pe.classList.add('fig');
const psvg = d3.select(pe).append('svg');
new ResizeObserver(() => drawPoles(cur)).observe(pe);
function drawPoles(s) {
  const W = pe.clientWidth, H = pe.clientHeight; if (!W) return;
  psvg.attr('viewBox', `0 0 ${W} ${H}`).selectAll('*').remove();
  const m = { t: 14, b: 26, l: 54, r: 10 };
  const y = d3.scaleSymlog().constant(0.3).domain([-12, 12]).range([H - m.b, m.t]);
  const x = d3.scalePoint().domain(['³S₁', '³D₁']).range([m.l, W - m.r]).padding(0.6);
  psvg.append('rect').attr('x', m.l).attr('y', m.t).attr('width', W - m.l - m.r).attr('height', y(0) - m.t).style('fill', 'var(--panel)');
  psvg.append('g').attr('class', 'axis').attr('transform', `translate(${m.l},0)`)
    .call(d3.axisLeft(y).tickValues([-10, -3, -1, -0.3, 0, 0.3, 1, 3, 10]).tickFormat(v => v + 'i'));
  psvg.append('line').attr('x1', m.l).attr('x2', W - m.r).attr('y1', y(0)).attr('y2', y(0)).style('stroke', 'var(--ink2)');
  psvg.append('text').attr('transform', `translate(12,${(H - m.b + m.t) / 2}) rotate(-90)`).attr('text-anchor', 'middle').text('Im k (fm⁻¹)');
  [['³S₁', s.poles_s, s.funcs_s, 'var(--s)'], ['³D₁', s.poles_d, s.funcs_d, 'var(--d)']].forEach(([name, ps, fs, c]) => {
    const X = x(name);
    psvg.append('line').attr('x1', X).attr('x2', X).attr('y1', m.t).attr('y2', H - m.b).style('stroke', 'var(--rule)');
    psvg.append('text').attr('x', X).attr('y', H - 6).attr('text-anchor', 'middle').style('fill', 'var(--ink)').text(name);
    const idx = ps.map((_, i) => i).sort((a, b) => ps[a] - ps[b]);
    idx.forEach((i, j) => {
      const Y = y(ps[i]), filled = fs[i] === 'J';
      psvg.append('circle').attr('cx', X).attr('cy', Y).attr('r', 6).style('fill', filled ? c : 'var(--bg)').style('stroke', c).style('stroke-width', 2);
      const right = j % 2 === 0;
      psvg.append('text').attr('x', X + (right ? 11 : -11)).attr('y', Y + 4).attr('text-anchor', right ? 'start' : 'end').text(f(ps[i], 3));
    });
  });
}

// ---------- comparison table
function table() {
  const rms = (a, b) => Math.sqrt(d3.mean(a.map((v, i) => (v - b[i]) ** 2)));
  const nu = s => (Array.isArray(s.nu) ? s.nu : [s.nu, s.nu]).join(', ');
  const rows = [
    ['fitted to', s => s.target],
    ['cores ν (S, D)', nu],
    ['poles S / D', s => `${s.poles_s.length} / ${s.poles_d.length}`],
    ['EPP steps', s => s.ER.length],
    ['free parameters', s => s.nfree],
    ['rms δ(³S₁), deg', s => f(rms(s.num.d1, J.data[s.target].d1))],
    ['rms δ(³D₁), deg', s => f(rms(s.num.d2, J.data[s.target].d2), 3)],
    ['rms ε₁, deg', s => f(rms(s.num.eps, J.data[s.target].eps))],
    ['η', s => f(s.eta, 4)],
    ['P_D, %', s => f(100 * s.deut.PD, 2)],
    ['numerical vs formula, max deg', s => f(Math.max(s.check.low, s.check.up, s.check.eps), 4)]];
  const head = `<thead><tr><th></th>${sols.map(s => `<th style="${s.id === cur.id ? 'color:var(--ink)' : ''}">${esc(s.id.startsWith('prl') ? 'PRL ' + s.id.slice(-2) : s.target + ' ' + (s.id.endsWith('budget') ? 'budget' : 'econ'))}</th>`).join('')}</tr></thead>`;
  const body = rows.map(([n, fn]) => `<tr><td>${esc(n)}</td>${sols.map(s => `<td style="${s.id === cur.id ? 'background:var(--panel);font-weight:600' : ''}">${esc(fn(s))}</td>`).join('')}</tr>`).join('');
  document.getElementById('ptab').innerHTML = head + `<tbody>${body}</tbody>`;
}

render();
