import * as S from './susy.js';
import { LinePlot, link, legend } from './plot.js';
const d3 = window.d3;
const DEG = 180 / Math.PI;

const PRESETS = {
  deut: [[0.23154, 'J'], [-0.45146, 'J'], [0.43654, 'R'], [1.6818, 'R'], [2.3106, 'R']],
  barg: [[0.5, 'J'], [1.1, 'R']],
  virt: [[-0.0401, 'J'], [0.754, 'R']],
  core: [[1.2, 'R']],
  free: []
};
let poles = [], sel = -1, kSel = 0.6, data = null;
const R = S.grid(0.01, 30);
const KD = d3.range(0.005, 2.2001, 0.005);
const KN = d3.range(0.1, 2.2001, 0.1);

// ---------- k plane
const kp = document.getElementById('kplane');
const svg = d3.select(kp).append('svg').attr('class', '');
kp.classList.add('fig');
let ky, kx;
const KMAX = 3.2;
function kind(p) { return p.type === 'R' ? 'R' : (p.kappa > 0 ? 'B' : 'L'); }
const KIND = {
  B: { name: 'bound state  (e^{κr})', fill: 'var(--s)', stroke: 'var(--s)' },
  L: { name: 'lower half plane  (e^{κr})', fill: 'var(--muted)', stroke: 'var(--muted)' },
  R: { name: 'redundant, regular  (sinh κr)', fill: 'var(--bg)', stroke: 'var(--s)' }
};
legend(document.getElementById('klegend'), [
  { name: 'bound state, e<sup>κr</sup>', color: 'var(--s)', kind: 'dot' },
  { name: 'redundant pole, sinh κr', color: 'var(--s)', kind: 'thin' },
  { name: 'lower half plane, e<sup>κr</sup>', color: 'var(--muted)', kind: 'dot' }]);

function drawPlane() {
  const W = kp.clientWidth, H = kp.clientHeight;
  if (!W) return;
  svg.attr('viewBox', `0 0 ${W} ${H}`).selectAll('*').remove();
  const m = 26;
  ky = d3.scaleLinear().domain([-KMAX, KMAX]).range([H - m, m]);
  const half = (H - 2 * m) / 2, cx = W / 2;
  kx = d3.scaleLinear().domain([-KMAX, KMAX]).range([cx - half, cx + half]);
  svg.append('rect').attr('x', 0).attr('y', 0).attr('width', W).attr('height', ky(0))
    .style('fill', 'var(--panel)');
  svg.append('text').attr('x', 8).attr('y', 18).text('Im k > 0');
  svg.append('text').attr('x', 8).attr('y', H - 8).text('Im k < 0');
  svg.append('line').attr('x1', 0).attr('x2', W).attr('y1', ky(0)).attr('y2', ky(0)).style('stroke', 'var(--ink2)');
  svg.append('line').attr('x1', cx).attr('x2', cx).attr('y1', 4).attr('y2', H - 4).style('stroke', 'var(--ink2)');
  svg.append('text').attr('x', W - 6).attr('y', ky(0) - 6).attr('text-anchor', 'end').text('Re k');
  // physical scattering: positive real axis, highlighted
  svg.append('line').attr('x1', cx).attr('x2', Math.min(W - 4, kx(2.2))).attr('y1', ky(0)).attr('y2', ky(0))
    .style('stroke', 'var(--ink)').style('stroke-width', 3);
  svg.append('circle').attr('cx', kx(kSel)).attr('cy', ky(0)).attr('r', 4.5).style('fill', 'var(--mix)');
  for (const t of d3.range(-3, 3.01, 1)) {
    if (!t) continue;
    svg.append('line').attr('x1', cx - 4).attr('x2', cx + 4).attr('y1', ky(t)).attr('y2', ky(t)).style('stroke', 'var(--ink2)');
    svg.append('text').attr('x', cx - 8).attr('y', ky(t) + 4).attr('text-anchor', 'end').text(`${t}i`);
  }
  svg.append('text').attr('x', cx + 6).attr('y', 18).text('fm⁻¹');
  // poles
  const g = svg.append('g');
  const order = poles.map((p, i) => i).sort((a, b) => poles[a].kappa - poles[b].kappa);
  order.forEach((i, j) => {
    const p = poles[i], K = KIND[kind(p)];
    const y = ky(Math.max(-KMAX, Math.min(KMAX, p.kappa)));
    const grp = g.append('g').attr('class', 'pole').attr('tabindex', 0)
      .attr('role', 'slider').attr('aria-label', `pole ${j + 1}, ${K.name}`)
      .attr('aria-valuenow', p.kappa.toFixed(3)).attr('transform', `translate(${cx},${y})`);
    grp.append('circle').attr('r', 18).style('fill', 'transparent');
    if (i === sel) grp.append('circle').attr('r', 12).style('fill', 'none').style('stroke', 'var(--mix)').style('stroke-width', 2);
    grp.append('circle').attr('class', 'ring').attr('r', 7).style('fill', K.fill).style('stroke', K.stroke).style('stroke-width', 2.2);
    const right = j % 2 === 0;
    grp.append('text').attr('x', right ? 14 : -14).attr('y', 4).attr('text-anchor', right ? 'start' : 'end')
      .style('fill', 'var(--ink)').text(`κ = ${p.kappa.toFixed(3)}`);
    grp.on('pointerdown', ev => { sel = i; startDrag(ev, i); })
      .on('focus', () => { if (sel !== i) { sel = i; drawPlane(); setTimeout(() => focusSel(), 0); } })
      .on('keydown', ev => keyMove(ev, i));
  });
}
function focusSel() { const n = svg.selectAll('.pole').nodes(); const order = poles.map((p, i) => i).sort((a, b) => poles[a].kappa - poles[b].kappa); const j = order.indexOf(sel); if (n[j]) n[j].focus(); }
function clampK(p, v) {
  v = Math.max(-KMAX, Math.min(KMAX, v));
  if (p.type === 'R') v = Math.max(0.03, v);
  if (Math.abs(v) < 0.02) v = v < 0 ? -0.02 : 0.02;
  return +v.toFixed(4);
}
function startDrag(ev, i) {
  ev.preventDefault();
  const node = svg.node();
  node.setPointerCapture?.(ev.pointerId);
  const move = e => {
    const pt = d3.pointer(e, node);
    poles[i].kappa = clampK(poles[i], ky.invert(pt[1]));
    update(true);
  };
  const up = () => { node.removeEventListener('pointermove', move); node.removeEventListener('pointerup', up); update(false); };
  node.addEventListener('pointermove', move); node.addEventListener('pointerup', up);
  update(true);
}
function keyMove(ev, i) {
  const step = ev.shiftKey ? 0.1 : 0.01;
  if (ev.key === 'ArrowUp') poles[i].kappa = clampK(poles[i], poles[i].kappa + step);
  else if (ev.key === 'ArrowDown') poles[i].kappa = clampK(poles[i], poles[i].kappa - step);
  else if (ev.key === 'Delete' || ev.key === 'Backspace') { removeSel(); return; }
  else return;
  ev.preventDefault(); sel = i; update(false); focusSel();
}
function removeSel() { if (sel >= 0) { poles.splice(sel, 1); sel = -1; update(false); } }

// ---------- plots
const phasePlot = new LinePlot(document.getElementById('phase'), {
  x: { label: 'k (fm⁻¹)', name: 'k', domain: [0, 2.2] }, y: { label: 'δ (deg)', unit: '°' },
  onClick: x => setK(x) });
const potPlot = new LinePlot(document.getElementById('pot'), {
  x: { label: 'r (fm)', name: 'r', domain: [0, 5] }, y: { label: 'V (MeV)', unit: 'MeV' } });
const wavePlot = new LinePlot(document.getElementById('wave'), {
  x: { label: 'r (fm)', name: 'r', domain: [0, 12] }, y: { label: 'u(r)', domain: [-1.6, 1.6] } });

legend(document.getElementById('potLegend'), [
  { name: 'V(r)', color: 'var(--s)' }, { name: 'core ν(ν+1)/r²', color: 'var(--muted)', kind: 'dash thin' }]);
legend(document.getElementById('waveLegend'), [
  { name: 'u(r), normalised to sin(kr + δ)', color: 'var(--s)' }, { name: 'free wave sin kr', color: 'var(--muted)', kind: 'dash' }]);

function setK(k) {
  kSel = Math.max(0.05, Math.min(2.2, +k.toFixed(2)));
  document.getElementById('kslider').value = kSel;
  update(false);
}
document.getElementById('kslider').addEventListener('input', e => setK(+e.target.value));

function nb() { return poles.filter(p => p.type === 'J' && p.kappa > 0).length; }

function sanitize() {   // equal poles of the same type make W vanish identically
  for (let i = 0; i < poles.length; i++) for (let j = 0; j < i; j++)
    if (poles[i].type === poles[j].type && Math.abs(poles[i].kappa - poles[j].kappa) < 0.01)
      poles[i].kappa = clampK(poles[i], poles[i].kappa + 0.012);
}

let raf = 0;
function update(fast) {
  sanitize();
  drawPlane();
  if (fast) { if (!raf) raf = requestAnimationFrame(() => { raf = 0; compute(true); }); }
  else compute(false);
}

function compute(fast) {
  const nbs = nb();
  const nuv = S.coreNu(poles);
  // phase: delta(0) = n_b pi (Levinson), delta(inf) = -nu pi/2
  const ph = KD.map(k => (S.phase(k, poles) + nbs * Math.PI) * DEG);
  const P = S.potential(poles, R);
  const valid = nuv >= 0 && P.nodes === 0;
  const series = [{ name: 'pole formula', color: 'var(--s)', x: KD, y: ph, width: 2.2 }];
  if (data && document.getElementById('preset').value === 'deut') {
    series.unshift({ name: '³S₁ PWA93 (NN-OnLine)', color: 'var(--data)', x: data.k, y: data.d1, dots: true, r: 2.4 });
  }
  let numDelta = null;
  if (valid && !fast) {
    const num = KN.map(k => { const w = S.scatteringWave(R, P.V, k, P.nu); return w ? w.delta : NaN; });
    const yy = num.map((d, i) => {          // place the numerical value on the branch of the formula
      const f = ph[Math.round((KN[i] - KD[0]) / 0.005)] / DEG;
      return (d + Math.PI * Math.round((f - d) / Math.PI)) * DEG;
    });
    series.push({ name: 'numerical (Numerov)', color: 'var(--ink)', x: KN, y: yy, dots: true, r: 2.2 });
  }
  phasePlot.setMarkers([{ x: kSel, color: 'var(--mix)' }]).set(series);

  const rr = [], vv = [], cc = [];
  for (let i = 0; i < R.length && R[i] <= 5; i += (R[i] < 1 ? 1 : 2)) {
    rr.push(R[i]); vv.push(P.V[i] / S.TWO_MU); cc.push(nuv > 0 ? nuv * (nuv + 1) / R[i] ** 2 / S.TWO_MU : NaN);
  }
  const outer = vv.filter((v, i) => rr[i] > 0.25 && isFinite(v));
  const lo = Math.min(-60, 1.15 * d3.min(outer) || 0), hi = Math.max(120, 1.25 * Math.abs(lo), Math.min(600, 1.15 * (d3.max(outer.filter((v, i) => rr[i] > 0.5)) || 0)));
  potPlot.setOpt({ y: { label: 'V (MeV)', unit: 'MeV', domain: [lo, hi] } });
  potPlot.set(valid || P.nodes ? [
    { name: 'core', color: 'var(--muted)', x: rr, y: cc, dash: '4 4', width: 1.2, noHover: true },
    { name: 'V', color: 'var(--s)', x: rr, y: vv, width: 2.2 }] : []);

  // wave at kSel
  const ws = [];
  if (valid) {
    const w = S.scatteringWave(R, P.V, kSel, P.nu);
    if (w) {
      numDelta = w.delta;
      const xr = [], ur = [], fr = [];
      for (let i = 0; i < R.length && R[i] <= 12; i += 2) { xr.push(R[i]); ur.push(w.u[i]); fr.push(Math.sin(kSel * R[i])); }
      ws.push({ name: 'free', color: 'var(--muted)', x: xr, y: fr, dash: '5 4', width: 1.4 });
      ws.push({ name: 'u', color: 'var(--s)', x: xr, y: ur, width: 2.2 });
    }
  }
  wavePlot.set(ws);
  document.getElementById('kout').textContent = `${kSel.toFixed(2)} fm⁻¹ · T_lab ≈ ${(2 * kSel * kSel / S.TWO_MU).toFixed(1)} MeV`;

  // readouts
  const bound = poles.filter(p => p.type === 'J' && p.kappa > 0).map(p => -(p.kappa ** 2) / S.TWO_MU).sort((a, b) => a - b);
  const dF = (S.phase(kSel, poles) + nbs * Math.PI);
  const dN = numDelta == null ? null : numDelta + Math.PI * Math.round((dF - numDelta) / Math.PI);
  const cells = [
    ['core ν', nuv, nuv >= 0 ? `ν(ν+1) = ${nuv * (nuv + 1)}` : ''],
    ['bound states', nbs, bound.map(e => e.toFixed(3) + ' MeV').join(', ') || 'none'],
    ['δ(0) − δ(∞)', (180 * nbs + 90 * nuv) + '°', `π(n_b + ν/2)`],
    [`δ at k = ${kSel.toFixed(2)}`, (dF * DEG).toFixed(2) + '°', dN == null ? '' : `numerical ${(dN * DEG).toFixed(2)}°`],
    ['poles', poles.length, `${poles.filter(p => p.type === 'R').length} regular, ${poles.filter(p => p.type === 'J').length} exponential`]];
  document.getElementById('readout').innerHTML = cells.map(([a, b, c]) => `<div><small>${a}</small><b>${b}</b><small>${c}</small></div>`).join('');
  const st = document.getElementById('status');
  if (nuv < 0) st.innerHTML = '<span class="warn">ν &lt; 0:</span> the regular solution would not vanish at r = 0, so these poles do not describe an S-wave potential. Add a redundant pole or remove an exponential one.';
  else if (P.nodes) st.innerHTML = '<span class="warn">The Wronskian has a node:</span> the potential is singular at finite r. Move the poles apart, or change their order on the axis.';
  else st.textContent = poles.length ? 'Regular for r > 0; the numerical phase agrees with the pole formula.' : 'No poles: V = 0 and δ = 0.';
}

function loadPreset(name) {
  poles = PRESETS[name].map(([kappa, type]) => ({ kappa, type })); sel = -1; update(false);
}
document.getElementById('preset').addEventListener('change', e => loadPreset(e.target.value));
document.getElementById('addR').addEventListener('click', () => { poles.push({ kappa: 1.0, type: 'R' }); sel = poles.length - 1; update(false); });
document.getElementById('addB').addEventListener('click', () => { poles.push({ kappa: 0.3, type: 'J' }); sel = poles.length - 1; update(false); });
document.getElementById('addL').addEventListener('click', () => { poles.push({ kappa: -0.6, type: 'J' }); sel = poles.length - 1; update(false); });
document.getElementById('del').addEventListener('click', removeSel);
new ResizeObserver(() => drawPlane()).observe(kp);
link([phasePlot]);

loadPreset('deut');
fetch('data/sd.json').then(r => r.json()).then(j => {
  data = { k: j.kdata, d1: j.data.PWA93.d1 };
  legend(document.getElementById('phaseLegend'), [
    { name: 'pole formula', color: 'var(--s)' }, { name: 'numerical (Numerov)', color: 'var(--ink)', kind: 'dot' },
    { name: '³S₁ PWA93, deuteron preset only', color: 'var(--data)', kind: 'dot' }]);
  update(false);
}).catch(() => {});
legend(document.getElementById('phaseLegend'), [
  { name: 'pole formula', color: 'var(--s)' }, { name: 'numerical (Numerov)', color: 'var(--ink)', kind: 'dot' }]);
