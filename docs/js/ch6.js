// Chapter 6: effective-range function K(k^2) = k cot(delta) and complex poles near the real axis.
import * as D from './darboux.js';
import { PoleLab } from './polelab.js';
import { LinePlot, legend } from './plot.js';
const $ = id => document.getElementById(id);

const PRESETS = {
  singlet: [{ type: 'J', kappa: -0.0401 }, { type: 'R', kappa: 0.754 }],
  triplet: [{ type: 'J', kappa: 0.2316 }, { type: 'R', kappa: 0.9 }],
  near: [{ type: 'J', kappa: -0.0401 }, { type: 'R', kappa: 0.754 }, { type: 'J', kappa: { re: -0.08, im: 1.3 } }, { type: 'R', kappa: 1.8 }, { type: 'R', kappa: 2.6 }],
  far: [{ type: 'J', kappa: -0.0401 }, { type: 'R', kappa: 0.754 }, { type: 'J', kappa: { re: -0.9, im: 1.3 } }, { type: 'R', kappa: 1.8 }, { type: 'R', kappa: 2.6 }]
};
const KS = Float64Array.from({ length: 300 }, (_, i) => 0.004 + 0.0055 * i);
const pK = new LinePlot($('pK'), { x: { label: 'k² (fm⁻²)', name: 'k²', domain: [0, 2.6] }, y: { label: 'k cot δ (fm⁻¹)' } });
const pZ = new LinePlot($('pZ'), { x: { label: 'r (fm)', name: 'r', domain: [2, 15] }, y: { label: 'V (MeV)', unit: 'MeV', includeZero: true } });
legend($('lK'), [{ name: 'K(k²) = k cot δ', color: 'var(--s)' }, { name: '−1/a + r_e k²/2', color: 'var(--d)', kind: 'dash' }]);

const lab = new PoleLab({
  l: 0, kplane: 3.2, k0: 0.5, rmaxV: 8,
  ids: { plane: 'plane', planeLegend: 'planeLegend', phase: 'pD', phaseLegend: 'lD', pot: 'pV', potLegend: 'lV', status: 'status', allow: 'allow', bound: 'pB', boundLegend: 'lB', boundNote: 'nB' },
  legendKinds: ['bound', 'virt', 'red', 'res', 'cxr'],
  onCompute: (lab, res) => {
    const ph = D.phaseCurve(lab.poles, KS);
    const K = Array.from(KS, (k, i) => k / Math.tan(ph[i]));
    const x = Array.from(KS, k => k * k);
    // a and r_e from the two lowest points (K is linear in k^2 near 0)
    const s = (K[1] - K[0]) / (x[1] - x[0]), K0 = K[0] - s * x[0];
    const a = -1 / K0, re = 2 * s;
    const y = K.map(v => (Math.abs(v) > 50 ? NaN : v));
    const fin = y.filter(isFinite), lo = Math.max(-6, Math.min(...fin)), hi = Math.min(6, Math.max(...fin));
    pK.setOpt({ y: { label: 'k cot δ (fm⁻¹)', domain: [Math.min(lo, -0.2) - 0.1, Math.max(hi, 0.2) + 0.1] } });
    pK.set([{ name: 'K', color: 'var(--s)', x, y, width: 2.2 },
      { name: 'ERE', color: 'var(--d)', dash: '5 4', width: 1.4, x: [0, 2.6], y: [K0, K0 + s * 2.6] }]);
    { const R = res.R, xs = [], vs = [];
      for (let i = 0; i < R.length && R[i] <= 15; i += 3) if (R[i] >= 2) { xs.push(R[i]); vs.push(res.P.V[i] / D.TWO_MU); }
      pZ.set(res.nu >= 0 ? [{ name: 'V', color: 'var(--s)', x: xs, y: vs, width: 2 }] : []); }
    const cx = lab.poles.filter(p => typeof p.kappa !== 'number');
    $('out').innerHTML = [
      ['scattering length a', a.toFixed(2) + ' fm', 'a = −1/K(0)'],
      ['effective range r_e', re.toFixed(2) + ' fm', 'r_e = 2 dK/dk²'],
      ['bound states', D.nBound(lab.poles), ''],
      ...cx.map(p => ['complex pair', `|Re κ| = ${Math.abs(p.kappa.re).toFixed(2)}`, `tail ≈ cos(${(2 * p.kappa.im).toFixed(2)} r)·exp(−${(2 * Math.abs(p.kappa.re)).toFixed(2)} r)`])
    ].map(([t, v, s2]) => `<div><small>${t}</small><b>${v}</b><small>${s2}</small></div>`).join('');
  }
});
$('preset').addEventListener('change', e => lab.setPoles(PRESETS[e.target.value]));
const KSR = [1.0, 1.4, 2.0, 2.6, 0.7, 3.0];
$('addC').addEventListener('click', () => {
  const c = [{ type: 'J', kappa: { re: -0.3, im: 1.2 } }];
  lab.add(KSR.flatMap(x => KSR.filter(y => y > x + 0.2).map(y => [...c, { type: 'R', kappa: x }, { type: 'R', kappa: y }])));
});
$('addR').addEventListener('click', () => lab.add(KSR.map(k => [{ type: 'R', kappa: k }])));
$('del').addEventListener('click', () => { if (lab.plane.sel >= 0) lab.remove(lab.plane.sel); });
lab.setPoles(PRESETS.near);
