// Chapter 5: l > 0, threshold conditions sum kappa^-(2j-1) = 0 and the 1/r^3 tail.
import * as D from './darboux.js';
import { PoleLab } from './polelab.js';
import { LinePlot, legend } from './plot.js';
const $ = id => document.getElementById(id);

const PRE = {
  1: [{ type: 'R', kappa: 0.7 }, { type: 'R', kappa: 2.2 }, { type: 'J', kappa: -0.45 }],
  2: [{ type: 'R', kappa: 0.6 }, { type: 'R', kappa: 1.5 }, { type: 'R', kappa: 2.4 }, { type: 'J', kappa: -0.5 }]
};
let L = 1;
const inv = (k, n) => { const z = D.cx(k); let a = { re: 1, im: 0 }; for (let i = 0; i < n; i++) { const d = z.re * z.re + z.im * z.im; a = { re: (a.re * z.re + a.im * z.im) / d, im: (a.im * z.re - a.re * z.im) / d }; } return a; };
function sums(poles, n) {      // sum over all poles (pairs twice) of kappa^-n
  let s = 0;
  for (const p of poles) { const v = inv(p.kappa, n); s += typeof p.kappa === 'number' ? v.re : 2 * v.re; }
  return s;
}
const typeFor = k => (D.cx(k).re < 0 ? 'J' : 'R');
function enforce(poles, lab) {
  for (let i = poles.length - 1; i >= 0; i--) if (poles[i].fixed) poles.splice(i, 1);
  if (!$('impose').checked) return;
  const s1 = -sums(poles, 1), s3 = -sums(poles, 3);
  const clampK = x => Math.abs(x) > 30 ? Math.sign(x) * 30 : x;
  if (L === 1) {
    const k = clampK(1 / s1);
    poles.push({ type: typeFor(k), kappa: k, fixed: true });
  } else {
    const p = (s1 ** 3 - s3) / (3 * s1), disc = s1 * s1 - 4 * p;
    if (disc >= 0) {
      for (const x of [(s1 + Math.sqrt(disc)) / 2, (s1 - Math.sqrt(disc)) / 2]) { const k = clampK(1 / x); poles.push({ type: typeFor(k), kappa: k, fixed: true }); }
    } else {
      const x = { re: s1 / 2, im: Math.sqrt(-disc) / 2 }, d = x.re * x.re + x.im * x.im;
      const k = { re: x.re / d, im: Math.abs(x.im / d) };
      poles.push({ type: typeFor(k), kappa: k, fixed: true });
    }
  }
}

const pT = new LinePlot($('pT'), { x: { label: 'log₁₀ r (fm)', name: 'log r', domain: [0, Math.log10(30)] }, y: { label: 'log₁₀ |V − l(l+1)/r²| (MeV)', domain: [-9, 3] } });
const pK = new LinePlot($('pK'), { x: { label: 'log₁₀ k (fm⁻¹)', name: 'log k', domain: [-2.3, 0] }, y: { label: 'log₁₀ |δ| (rad)', domain: [-8, 0.5] } });
legend($('lT'), [{ name: 'potential tail', color: 'var(--s)' }, { name: '∝ 1/r³', color: 'var(--d)', kind: 'dash' }]);
legend($('lK'), [{ name: '|δ(k)|', color: 'var(--s)' }, { name: '∝ k', color: 'var(--d)', kind: 'dash' }, { name: '∝ k<sup>2l+1</sup>', color: 'var(--mix)', kind: 'dash' }]);
const KL = Array.from({ length: 120 }, (_, i) => 10 ** (-2.3 + 2.3 * i / 119));

const lab = new PoleLab({
  l: L, kplane: 3.2, k0: 0.6, enforce,
  ids: { plane: 'plane', planeLegend: 'planeLegend', phase: 'pD', phaseLegend: 'lD', pot: 'pV', potLegend: 'lV', status: 'status', allow: 'allow' },
  legendKinds: ['bound', 'virt', 'red', 'res', 'cxr'],
  onCompute: (lab, res) => {
    const l = lab.l, R = res.R, P = res.P;
    const x = [], y = [];
    for (let i = 0; i < R.length; i += (R[i] < 3 ? 4 : 8)) if (R[i] >= 1) { x.push(Math.log10(R[i])); y.push(Math.log10(Math.abs((P.V[i] - l * (l + 1) / R[i] ** 2) / D.TWO_MU)) || -12); }
    const s1 = sums(lab.poles, 1);
    const ser = [{ name: 'tail', color: 'var(--s)', x, y, width: 2 }];
    const i10 = x.findIndex(v => v >= 1);
    if (i10 > 0 && !$('impose').checked) ser.push({ name: '1/r³', color: 'var(--d)', dash: '5 4', width: 1.4, noHover: true, x: [0, Math.log10(30)], y: [y[i10] + 3, y[i10] - 3 * (Math.log10(30) - 1)] });
    pT.set(ser);
    const ph = D.phaseCurve(lab.poles, Float64Array.from(KL));
    const ly = Array.from(ph, d => Math.log10(Math.abs(d - D.nBound(lab.poles) * Math.PI)) || -12);
    const lx = KL.map(Math.log10);
    pK.set([{ name: '|δ|', color: 'var(--s)', x: lx, y: ly, width: 2.2 },
      { name: '∝ k', color: 'var(--d)', dash: '5 4', width: 1.3, noHover: true, x: [lx[0], 0], y: [ly[0], ly[0] + (0 - lx[0])] },
      { name: '∝ k^(2l+1)', color: 'var(--mix)', dash: '5 4', width: 1.3, noHover: true, x: [lx[0], 0], y: [ly[0], ly[0] + (2 * l + 1) * (0 - lx[0])] }]);
    const s3 = sums(lab.poles, 3);
    $('out').innerHTML = [
      ['Σ κ⁻¹', s1.toExponential(2), 'must vanish for l ≥ 1'],
      ...(l >= 2 ? [['Σ κ⁻³', s3.toExponential(2), 'must vanish for l ≥ 2']] : []),
      ['core ν', res.nu, `l = ${l}`],
      ['low-k slope', ((ly[8] - ly[0]) / (lx[8] - lx[0])).toFixed(2), `expected ${2 * l + 1} or 1`]
    ].map(([t, v, s]) => `<div><small>${t}</small><b>${v}</b><small>${s}</small></div>`).join('');
  }
});
lab.pV.setOpt({ x: { label: 'r (fm)', name: 'r', domain: [0, 5] } });
function setL(l) { L = l; lab.l = l; document.querySelectorAll('[data-l]').forEach(b => b.setAttribute('aria-pressed', +b.dataset.l === l)); lab.setPoles(PRE[l]); }
document.querySelectorAll('[data-l]').forEach(b => b.addEventListener('click', () => setL(+b.dataset.l)));
$('impose').addEventListener('change', () => { lab.enforce(); lab.update(); });
const KS = [1.0, 1.5, 0.6, 2.2, 2.8];
$('addR').addEventListener('click', () => lab.add(KS.map(k => [{ type: 'R', kappa: k }])));
$('addV').addEventListener('click', () => lab.add([-0.4, -0.8, -1.3, -2].map(k => [{ type: 'J', kappa: k }])));
$('del').addEventListener('click', () => { if (lab.plane.sel >= 0) lab.remove(lab.plane.sel); });
setL(1);
