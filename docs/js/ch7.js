// Chapter 7: EPP transformations of the PRL 2011 deuteron potentials, in the browser.
import * as D from './darboux.js';
import * as E from './epp.js';
import { LinePlot, link, legend } from './plot.js';
const $ = id => document.getElementById(id);

const S = [[0.23154, 'J'], [-0.45146, 'J'], [0.43654, 'R'], [1.6818, 'R'], [2.3106, 'R']].map(([kappa, type]) => ({ kappa, type }));
const Dp = [[-0.36719, 'J'], [-0.54420, 'J'], [0.34828, 'R'], [0.71766, 'R'], [3.3758, 'R']].map(([kappa, type]) => ({ kappa, type }));
const KB = 0.23154, H = 0.005;
const J = await fetch('data/sd.json').then(r => r.json());
const KN = [0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.2, 1.45, 1.7, 1.94];
const tOf = k => { const kk = J.kdense, tt = J.tdense; let i = kk.findIndex(v => v >= k); if (i <= 0) return tt[0] * (k / kk[0]) ** 2; return tt[i - 1] + (tt[i] - tt[i - 1]) * (k - kk[i - 1]) / (kk[i] - kk[i - 1]); };
const st = { s1: Math.log10(0.1463), ei1: 6.372e-3, two: false, s2: Math.log10(2.191), ei2: 49.85e-3 };
const steps = () => { const a = [[-(10 ** st.s1), st.ei1]]; if (st.two) a.push([-(10 ** st.s2), st.ei2]); return a; };
const alphaOf = (er, ei) => er !== 0 ? Math.atan(ei / er) : -Math.sign(ei) * Math.PI / 2;
const epsF = (k, P) => P.reduce((s, [er, ei]) => s + Math.atan(ei / (er - k * k)) - alphaOf(er, ei), 0);

// V0 cache by rmax
const cache = new Map();
function V0for(rmax) {
  if (cache.has(rmax)) return cache.get(rmax);
  const r = D.grid(H, rmax), Ps = D.potential(0, S, r), Pd = D.potential(2, Dp, r);
  const v = { r, V: Array.from(r, (x, i) => [Ps.V[i], 0, 0, Pd.V[i]]) };
  cache.set(rmax, v); return v;
}

const pE = new LinePlot($('pE'), { x: { label: 'T_lab (MeV)', name: 'T_lab', domain: [0, 350] }, y: { label: 'ε₁ (deg)', unit: '°' } });
const pP = new LinePlot($('pP'), { x: { label: 'T_lab (MeV)', name: 'T_lab', domain: [0, 350] }, y: { label: 'δ (deg)', unit: '°' } });
link([pE, pP]);
const po = ['p11', 'p22', 'p12'].map((id, j) => new LinePlot($(id), { x: { label: 'r (fm)', name: 'r', domain: [0, 4] }, y: { label: 'MeV', unit: 'MeV', domain: [[-150, 250], [-100, 250], [-250, 60]][j] } }));
link(po);
legend($('lE'), [{ name: 'formula ε̄(k)', color: 'var(--mix)' }, { name: 'numerical (coupled Numerov)', color: 'var(--ink)', kind: 'dot' }, { name: 'Reid93 (NN-OnLine)', color: 'var(--data)', kind: 'dot' }]);
legend($('lP'), [{ name: '³S₁ before EPP (formula)', color: 'var(--s)' }, { name: '³D₁ before EPP (formula)', color: 'var(--d)' }, { name: 'after EPP, numerical', color: 'var(--ink)', kind: 'dot' }]);
legend($('lV'), [{ name: 'after EPP', color: 'var(--s)' }, { name: 'before (diagonal)', color: 'var(--s)', kind: 'dash' }, { name: 'Reid93', color: 'var(--ref)', kind: 'thin' }]);

let busy = 0;
function schedule() { if (!busy) busy = requestAnimationFrame(() => { busy = 0; run(); }); }
function run() {
  const P = steps();
  const imk = Math.min(...P.map(([er, ei]) => { const m = Math.hypot(er, ei); return Math.sqrt((m - er) / 2); }));
  const rmax = Math.min(80, Math.max(25, Math.ceil(14 / imk / 5) * 5));
  const { r, V: V0 } = V0for(rmax);
  let V = V0, sing = 0;
  for (const [er, ei] of P) { const o = E.eppStep(r, V, [0, 2], er, ei); V = o.V; sing += o.singular; }
  // phases
  const T = J.tdense, K = J.kdense;
  const ef = K.map(k => epsF(k, P) * D.DEG);
  const num = sing ? [] : KN.map(k => E.eigenphases(r, V, [0, 2], k));
  const TN = KN.map(tOf);
  pE.set([{ name: 'Reid93', color: 'var(--data)', x: J.tlab, y: J.data.Reid93.eps, dots: true, r: 2.4 },
    { name: 'formula', color: 'var(--mix)', x: T, y: ef, width: 2.2 },
    { name: 'numerical', color: 'var(--ink)', x: TN, y: num.map(e => e.eps * D.DEG), dots: true, r: 3 }]);
  const kd = Float64Array.from(K);
  const f1 = Array.from(D.phaseCurve(S, kd), d => d * D.DEG), f2 = Array.from(D.phaseCurve(Dp, kd), d => d * D.DEG);
  const br = (v, f) => v + 180 * Math.round((f - v) / 180);
  pP.set([{ name: '³S₁', color: 'var(--s)', x: T, y: f1, width: 2 }, { name: '³D₁', color: 'var(--d)', x: T, y: f2, width: 2 },
    { name: 'δ₁ num', color: 'var(--ink)', dots: true, r: 3, x: TN, y: num.map((e, i) => br(e.d1 * D.DEG, Array.from(D.phaseCurve(S, Float64Array.from([KN[i]])))[0] * D.DEG)) },
    { name: 'δ₂ num', color: 'var(--ink)', dots: true, r: 3, x: TN, y: num.map((e, i) => br(e.d2 * D.DEG, Array.from(D.phaseCurve(Dp, Float64Array.from([KN[i]])))[0] * D.DEG)) }]);
  // potentials (centrifugal 6/r^2 removed from V22)
  const xs = [], a = [[], [], []], b = [[], []];
  for (let i = 0; i < r.length && r[i] <= 4; i += 4) {
    xs.push(r[i]); const c = 6 / r[i] ** 2;
    a[0].push(V[i][0] / D.TWO_MU); a[1].push((V[i][3] - c) / D.TWO_MU); a[2].push(V[i][1] / D.TWO_MU);
    b[0].push(V0[i][0] / D.TWO_MU); b[1].push((V0[i][3] - c) / D.TWO_MU);
  }
  const keys = ['V11', 'V22', 'V12'], cols = ['var(--s)', 'var(--d)', 'var(--mix)'];
  po.forEach((p, j) => {
    const ser = [{ name: 'Reid93', color: 'var(--ref)', x: J.r, y: J.reid.pot[keys[j]], width: 1.1 }];
    if (j < 2) ser.push({ name: 'before', color: cols[j], x: xs, y: b[j], dash: '5 4', width: 1.5 });
    ser.push({ name: 'after', color: cols[j], x: xs, y: a[j], width: 2.3 });
    p.set(ser);
  });
  // readouts
  const eb = P.reduce((s, [er, ei]) => s + Math.atan(ei / (er + KB * KB)) - alphaOf(er, ei), 0);
  const rmsE = Math.sqrt(J.kdata.reduce((s, k, i) => s + (epsF(k, P) * D.DEG - J.data.Reid93.eps[i]) ** 2, 0) / J.kdata.length);
  const dmax = num.length ? Math.max(...num.map((e, i) => Math.abs(e.eps - epsF(KN[i], P)))) * D.DEG : NaN;
  $('out').innerHTML = [
    ['η = −tan ε̄(iκ_b)', (-Math.tan(eb)).toFixed(4), 'Reid93: 0.0251'],
    ['rms ε₁ vs Reid93', rmsE.toFixed(2) + '°', `${P.length} EPP step${P.length > 1 ? 's' : ''}, ${2 * P.length} parameters`],
    ['numerical − formula', isFinite(dmax) ? dmax.toFixed(3) + '°' : '–', 'largest |Δε|'],
    ['rotation α', P.map(([er, ei]) => (alphaOf(er, ei) * D.DEG).toFixed(2) + '°').join(', '), 'compensating']
  ].map(([t, v, s]) => `<div><small>${t}</small><b>${v}</b><small>${s}</small></div>`).join('');
  $('status').innerHTML = sing ? '<span class="warn">Singular transformation:</span> det Im(U′U⁻¹) vanishes at r &gt; 0.02 fm, so the new potential has a singularity. Change E_R or E_I.' : '';
  $('e1o').textContent = `E = ${(-(10 ** st.s1)).toFixed(4)} ${st.ei1 >= 0 ? '+' : '−'} ${Math.abs(st.ei1).toFixed(4)}i`;
  $('e2o').textContent = `E = ${(-(10 ** st.s2)).toFixed(3)} ${st.ei2 >= 0 ? '+' : '−'} ${Math.abs(st.ei2).toFixed(4)}i`;
}
const bind = (id, key) => { const el = $(id); el.value = st[key]; el.addEventListener('input', () => { st[key] = +el.value; schedule(); }); };
bind('s1', 's1'); bind('ei1', 'ei1'); bind('s2', 's2'); bind('ei2', 'ei2');
$('two').addEventListener('change', e => { st.two = e.target.checked; $('step2').style.opacity = st.two ? 1 : 0.45; schedule(); });
document.querySelectorAll('[data-p]').forEach(b => b.addEventListener('click', () => {
  const p = +b.dataset.p;
  Object.assign(st, p === 1 ? { s1: Math.log10(0.1463), ei1: 6.372e-3, two: false } : { s1: Math.log10(0.1430), ei1: 5.864e-3, two: true, s2: Math.log10(2.191), ei2: 49.85e-3 });
  for (const id of ['s1', 'ei1', 's2', 'ei2']) $(id).value = st[id];
  $('two').checked = st.two; $('step2').style.opacity = st.two ? 1 : 0.45; schedule();
}));
$('step2').style.opacity = 0.45;
run();
