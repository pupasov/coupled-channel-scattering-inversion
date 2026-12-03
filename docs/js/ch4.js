// Chapter 4: phase-equivalent family  J(kb) + beta J(-kb)  with a fixed redundant pole.
import * as D from './darboux.js';
import { LinePlot, legend } from './plot.js';
const $ = id => document.getElementById(id);
const R = D.grid(0.01, 30);
const KD = Float64Array.from({ length: 440 }, (_, i) => 0.005 * (i + 1));
const st = { s: 0, k1: 1.2, kb: 0.5 };
const beta = () => -1 + Math.exp(st.s);
const C = 'var(--s)', REF = 'var(--muted)', LIM = 'var(--d)';

const pV = new LinePlot($('pV'), { x: { label: 'r (fm)', name: 'r', domain: [0, 6] }, y: { label: 'V (MeV)', unit: 'MeV', domain: [-400, 300] } });
const pD = new LinePlot($('pD'), { x: { label: 'k (fm⁻¹)', name: 'k', domain: [0, 2.2] }, y: { label: 'δ (deg)', unit: '°' } });
const pB = new LinePlot($('pB'), { x: { label: 'r (fm)', name: 'r', domain: [0, 12] }, y: { label: 'u_b (fm⁻¹ᐟ²)' } });
legend($('lV'), [{ name: 'current member', color: C }, { name: 'β = 0 (Bargmann)', color: REF, kind: 'thin' }, { name: 'β = −1: no bound state, core 6/r²', color: LIM, kind: 'dash' }]);
legend($('lD'), [{ name: 'pole formula (all members)', color: C }, { name: 'numerical, current member', color: 'var(--ink)', kind: 'dot' }, { name: 'β = −1 member, numerical', color: LIM, kind: 'dot' }]);
legend($('lB'), [{ name: 'bound state, current', color: C }, { name: 'β = 0', color: REF, kind: 'thin' }]);

const sample = (P, rmax, step = 2) => { const x = [], y = []; for (let i = 0; i < R.length && R[i] <= rmax; i += step) { x.push(R[i]); y.push(P[i]); } return [x, y]; };

function run() {
  const b = beta();
  const fam = [{ type: 'R', kappa: st.k1 }, { type: 'B', kappa: st.kb, beta: b }];
  const ref = [{ type: 'R', kappa: st.k1 }, { type: 'J', kappa: st.kb }];
  const lim = [{ type: 'R', kappa: st.k1 }, { type: 'R', kappa: st.kb }];
  const P = D.potential(0, fam, R), P0 = D.potential(0, ref, R), PL = D.potential(0, lim, R);
  const toMeV = a => Array.from(a, v => v / D.TWO_MU);
  const [x, v] = sample(toMeV(P.V), 6), [, v0] = sample(toMeV(P0.V), 6), [, vl] = sample(toMeV(PL.V), 6);
  const lo = Math.min(-150, 1.1 * Math.min(...v.filter((q, i) => x[i] > 0.05)));
  pV.setOpt({ y: { label: 'V (MeV)', unit: 'MeV', domain: [Math.max(lo, -3000), 300] } });
  pV.set([{ name: 'β = −1', color: LIM, x, y: vl, dash: '6 4', width: 1.6 }, { name: 'β = 0', color: REF, x, y: v0, width: 1.2 }, { name: 'current', color: C, x, y: v, width: 2.4 }]);
  const ph = D.phaseCurve(fam, KD);
  const KN = [0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.1];
  const onBranch = (w, q) => { const f = ph[Math.round(q / 0.005) - 1]; return (w.delta + Math.PI * Math.round((f - w.delta) / Math.PI)) * D.DEG; };
  const ser = [{ name: 'formula', color: C, x: Array.from(KD), y: Array.from(ph, d => d * D.DEG), width: 2.2 }];
  if (!P.nodes) ser.push({ name: 'current', color: 'var(--ink)', dots: true, r: 2.6, x: KN, y: KN.map(q => onBranch(D.wave(R, P.V, q, 0, P.nu), q)) });
  ser.push({ name: 'β = −1', color: LIM, dots: true, r: 2, x: KN.map(q => q + 0.03), y: KN.map(q => onBranch(D.wave(R, PL.V, q + 0.03, 0, PL.nu), q + 0.03)) });
  pD.set(ser);
  const ub = D.boundState(R, P.V, st.kb, 0, P.nu), ub0 = D.boundState(R, P0.V, st.kb, 0, P0.nu);
  const [xb, yb] = sample(ub, 12, 3), [, yb0] = sample(ub0, 12, 3);
  pB.set([{ name: 'β = 0', color: REF, x: xb, y: yb0, width: 1.2 }, { name: 'current', color: C, x: xb, y: yb, width: 2.4 }]);
  const i8 = Math.round(10 / 0.01) - 1;
  const anc = ub[i8] * Math.exp(st.kb * R[i8]), anc0 = ub0[i8] * Math.exp(st.kb * R[i8]);
  $('bo').textContent = 'β = ' + (Math.abs(b) < 1e3 ? b.toFixed(3) : b.toExponential(1));
  $('out').innerHTML = [
    ['β', b > -0.999 ? b.toFixed(b < 10 ? 3 : 0) : b.toFixed(6), 'family parameter'],
    ['ANC C_b', anc.toFixed(3), `fm⁻¹ᐟ² (β = 0: ${anc0.toFixed(3)})`],
    ['bound state', (-(st.kb ** 2) / D.TWO_MU).toFixed(2) + ' MeV', 'the same for all β'],
    ['core ν', P.nu, 'β = −1 member: ν = 2']
  ].map(([t, v, s]) => `<div><small>${t}</small><b>${v}</b><small>${s}</small></div>`).join('');
}
$('s').addEventListener('input', e => { st.s = +e.target.value; run(); });
for (const id of ['k1', 'kb']) $(id).addEventListener('input', e => {
  st[id] = +e.target.value;
  if (st.kb >= st.k1 - 0.02) { st.kb = +(st.k1 - 0.02).toFixed(2); $('kb').value = st.kb; }
  $('k1o').textContent = st.k1.toFixed(2) + ' fm⁻¹'; $('kbo').textContent = st.kb.toFixed(2) + ' fm⁻¹'; run();
});
$('k1o').textContent = st.k1.toFixed(2) + ' fm⁻¹'; $('kbo').textContent = st.kb.toFixed(2) + ' fm⁻¹';
document.querySelectorAll('[data-s]').forEach(b => b.addEventListener('click', () => { st.s = +b.dataset.s; $('s').value = st.s; run(); }));
run();
