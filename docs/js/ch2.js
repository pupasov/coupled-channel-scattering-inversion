// Chapter 2: S-matrix poles, resonances and the Breit-Wigner form.
import * as D from './darboux.js';
import { PoleLab } from './polelab.js';
import { LinePlot, legend } from './plot.js';
const $ = id => document.getElementById(id);

const PRESETS = {
  res: [{ type: 'J', kappa: { re: -0.07, im: 0.9 } }, { type: 'R', kappa: 1.6 }, { type: 'R', kappa: 2.6 }],
  two: [{ type: 'J', kappa: { re: -0.08, im: 0.6 } }, { type: 'J', kappa: { re: -0.2, im: 1.4 } }, { type: 'R', kappa: 1.3 }, { type: 'R', kappa: 2.0 }, { type: 'R', kappa: 2.7 }, { type: 'R', kappa: 3.2 }],
  bound: [{ type: 'J', kappa: 0.45 }, { type: 'R', kappa: 1.2 }],
  virt: [{ type: 'J', kappa: -0.1 }, { type: 'R', kappa: 1.0 }],
  red: [{ type: 'R', kappa: 1.0 }]
};
const KS = Float64Array.from({ length: 440 }, (_, i) => 0.005 * (i + 1));
const pS = new LinePlot($('pS'), { x: { label: 'k (fm⁻¹)', name: 'k', domain: [0, 2.2] }, y: { label: 'σ (b)', unit: 'b' } });
legend($('lS'), [{ name: 'σ from the poles', color: 'var(--s)' }, { name: 'Breit–Wigner of each resonance pair', color: 'var(--d)', kind: 'dash' }]);

const lab = new PoleLab({
  l: 0, kplane: 3.2, k0: 0.9, resOnly: true,
  ids: { plane: 'plane', planeLegend: 'planeLegend', phase: 'pD', phaseLegend: 'lD', pot: 'pV', potLegend: 'lV', wave: 'pU', waveLegend: 'lU', status: 'status', allow: 'allow', bound: 'pB', boundLegend: 'lB', boundNote: 'nB', k: 'k', kout: 'ko' },
  legendKinds: ['bound', 'virt', 'red', 'res'],
  onCompute: (lab, res) => {
    const ph = res.ph;
    const sig = Array.from(KS, (k, i) => 4 * Math.PI * Math.sin(ph[i]) ** 2 / (k * k) / 100);   // fm^2 -> barn
    const ser = [{ name: 'σ', color: 'var(--s)', x: Array.from(KS), y: sig, width: 2 }];
    const rows = [];
    for (const p of lab.poles) {
      if (typeof p.kappa === 'number') {
        const E = -(p.kappa ** 2) / D.TWO_MU;
        rows.push([p.type === 'R' ? 'redundant' : p.kappa > 0 ? 'bound state' : 'virtual state', p.type === 'R' ? `κ = ${p.kappa.toFixed(3)} fm⁻¹` : `E = ${E.toFixed(2)} MeV`]);
        continue;
      }
      const a = p.kappa.re, b = p.kappa.im;                 // k_pole = b + i a  (a < 0)
      const Er = b * b - a * a, G = -4 * a * b;           // fm^-2
      rows.push(['resonance', `E_r = ${(Er / D.TWO_MU).toFixed(1)} MeV, Γ = ${(G / D.TWO_MU).toFixed(1)} MeV`]);
      if (Er > 0) ser.push({ name: `BW E_r=${(Er / D.TWO_MU).toFixed(0)}`, color: 'var(--d)', dash: '5 4', width: 1.5,
        x: Array.from(KS), y: Array.from(KS, k => Math.abs(k * k - Er) < 2.5 * G ? 4 * Math.PI / (k * k) * (G * G / 4) / ((k * k - Er) ** 2 + G * G / 4) / 100 : NaN) });
    }
    const top = Math.min(40, Math.max(1, 1.1 * Math.max(...sig.filter((s, i) => KS[i] > 0.1))));
    pS.setOpt({ y: { label: 'σ (b)', unit: 'b', domain: [0, top] } });
    pS.setMarkers([{ x: lab.kSel, color: 'var(--mix)' }]).set(ser);
    $('poleList').innerHTML = rows.map(([a, b]) => `<tr><td>${a}</td><td>${b}</td></tr>`).join('') || '<tr><td>no poles</td><td></td></tr>';
  }
});

$('preset').addEventListener('change', e => lab.setPoles(PRESETS[e.target.value]));
const KSR = [1.0, 1.4, 0.7, 2.0, 2.6, 0.45, 3.0];
$('addRes').addEventListener('click', () => {
  const r = [{ type: 'J', kappa: { re: -0.15, im: 1.1 } }];
  const nu = D.coreNu(0, [...lab.poles, ...r]);
  const pairs = KSR.flatMap(x => KSR.filter(y => y > x + 0.2).map(y => [...r, { type: 'R', kappa: x }, { type: 'R', kappa: y }]));
  const singles = KSR.map(x => [...r, { type: 'R', kappa: x }]);
  lab.add(nu >= 0 ? [r, ...singles, ...pairs] : nu === -1 ? [...singles, ...pairs] : pairs);
});
$('addB').addEventListener('click', () => {
  const nu = D.coreNu(0, [...lab.poles, { type: 'J' }]);
  const kb = [0.3, 0.2, 0.5, 0.12, 0.7];
  lab.add(nu >= 0 ? kb.map(k => [{ type: 'J', kappa: k }]) : kb.flatMap(k => KSR.filter(x => x > k).map(x => [{ type: 'R', kappa: x }, { type: 'J', kappa: k }])));
});
$('addV').addEventListener('click', () => {
  const nu = D.coreNu(0, [...lab.poles, { type: 'J' }]);
  const kv = [-0.3, -0.6, -0.15, -1.0];
  lab.add(nu >= 0 ? kv.map(k => [{ type: 'J', kappa: k }]) : kv.flatMap(k => KSR.map(x => [{ type: 'R', kappa: x }, { type: 'J', kappa: k }])));
});
$('addR').addEventListener('click', () => lab.add(KSR.map(k => [{ type: 'R', kappa: k }])));
$('del').addEventListener('click', () => { if (lab.plane.sel >= 0) lab.remove(lab.plane.sel); });
lab.setPoles(PRESETS.res);
