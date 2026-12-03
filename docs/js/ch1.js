// Chapter 1: phase shift of a square well or Yukawa potential, numerically.
import * as D from './darboux.js';
import { LinePlot, link, legend } from './plot.js';
import { drawBound } from './bound.js';
const $ = id => document.getElementById(id);
const R = D.grid(0.01, 25);
const KS = Float64Array.from({ length: 150 }, (_, i) => 0.02 * (i + 1));
const st = { shape: 'well', V0: 40, a: 2.0, l: 0, k: 0.5 };

function Vmev(r) {
  if (st.shape === 'well') return r < st.a ? -st.V0 : 0;
  if (st.shape === 'yukawa') return -st.V0 * Math.exp(-r / st.a) / (r / st.a);
  return -st.V0 * Math.exp(-((r / st.a) ** 2));          // gaussian
}

const pV = new LinePlot($('pV'), { x: { label: 'r (fm)', name: 'r', domain: [0, 6] }, y: { label: 'MeV', unit: 'MeV' } });
const pD = new LinePlot($('pD'), { x: { label: 'k (fm⁻¹)', name: 'k', domain: [0, 3] }, y: { label: 'δ (deg)', unit: '°' }, onClick: k => { st.k = Math.max(0.02, +k.toFixed(2)); $('k').value = st.k; run(); } });
const pU = new LinePlot($('pU'), { x: { label: 'r (fm)', name: 'r', domain: [0, 15] }, y: { label: 'u(r)', domain: [-2.2, 2.2] } });
const pB = new LinePlot($('pB'), { x: { label: 'r (fm)', name: 'r', domain: [0, 12] }, y: { label: 'u_b (fm⁻¹ᐟ²)' } });
legend($('lV'), [{ name: 'V(r)', color: 'var(--s)' }, { name: 'V + ħ²l(l+1)/2μr²', color: 'var(--muted)', kind: 'dash' }]);
legend($('lU'), [{ name: 'u(r) → ĵ_l cos δ + n̂_l sin δ', color: 'var(--s)' }, { name: 'free wave ĵ_l(kr)', color: 'var(--muted)', kind: 'dash' }]);

function run() {
  const l = st.l, ll = l * (l + 1);
  const V = new Float64Array(R.length);
  for (let i = 0; i < R.length; i++) V[i] = D.TWO_MU * Vmev(R[i]) + ll / R[i] ** 2;
  // phase on a grid, unwrapped from high k downward (delta(inf) = 0)
  // continue to high k first (Born regime, |delta| < 90 deg), then unwrap downward
  let prev = 0;
  for (let k = 14; k > KS[KS.length - 1] + 1e-9; k -= 0.05) { let d = D.wave(R, V, k, l, l).delta; d += Math.PI * Math.round((prev - d) / Math.PI); prev = d; }
  const raw = Array.from(KS, k => D.wave(R, V, k, l, l).delta);
  const ph = new Array(KS.length);
  for (let i = KS.length - 1; i >= 0; i--) { let d = raw[i]; d += Math.PI * Math.round((prev - d) / Math.PI); ph[i] = d; prev = d; }
  // bound states = nodes of the zero-energy solution (Sturm / Levinson)
  const u0 = D.wave(R, V, 1e-4, l, l);
  let nb = 0; for (let i = 1; i < R.length; i++) if (u0.u[i] * u0.u[i - 1] < 0 && R[i] > 0.02) nb++;
  // bound-state energies: outward nodes at E count the eigenvalues below E (Sturm)
  const nodesAt = E => {
    const h = R[1] - R[0]; let u0 = R[0] ** (l + 1), u1 = R[1] ** (l + 1), c = 0;
    let fm = 1 + h * h / 12 * (E - V[0]), f0 = 1 + h * h / 12 * (E - V[1]);
    for (let i = 1; i < R.length - 1; i++) {
      const fp = 1 + h * h / 12 * (E - V[i + 1]);
      const u2 = ((12 - 10 * f0) * u1 - fm * u0) / fp;
      if (u2 * u1 < 0 && R[i] > 0.02) c++;
      u0 = u1; u1 = Math.abs(u2) > 1e100 ? u2 * 1e-100 : u2; if (Math.abs(u2) > 1e100) u0 *= 1e-100;
      fm = f0; f0 = fp;
    }
    return c;
  };
  let Vmin = 0; for (let i = 0; i < R.length; i++) if (R[i] > 0.05) Vmin = Math.min(Vmin, V[i]);
  const states = [];
  for (let n = 0; n < nb; n++) {
    let a = Vmin, b = -1e-7;
    if (nodesAt(b) <= n) break;
    for (let it = 0; it < 45; it++) { const c = (a + b) / 2; if (nodesAt(c) <= n) a = c; else b = c; }
    states.push({ kappa: Math.sqrt(-(a + b) / 2) });
  }
  drawBound(pB, $('lB'), $('nB'), R, V, states, l, l, 15);
  const rr = [], vv = [], ve = [];
  for (let i = 0; i < R.length && R[i] <= 6; i += 2) { rr.push(R[i]); vv.push(Vmev(R[i])); ve.push(Vmev(R[i]) + ll / R[i] ** 2 / D.TWO_MU); }
  const lo = Math.min(-20, -1.15 * st.V0), hi = Math.max(40, 0.8 * st.V0, -1.15 * st.V0);
  pV.setOpt({ y: { label: 'MeV', unit: 'MeV', domain: [Math.min(lo, -hi * 0.3), hi] } });
  pV.set([{ name: 'V + centrifugal', color: 'var(--muted)', x: rr, y: ve, dash: '5 4', width: 1.4 }, { name: 'V', color: 'var(--s)', x: rr, y: vv, width: 2.2 }]);
  pD.setMarkers([{ x: st.k, color: 'var(--mix)' }]).set([{ name: 'δ', color: 'var(--s)', x: Array.from(KS), y: ph.map(d => d * D.DEG), width: 2.2 }]);
  const w = D.wave(R, V, st.k, l, l);
  const xr = [], ur = [], fr = [];
  for (let i = 0; i < R.length && R[i] <= 15; i += 3) { xr.push(R[i]); ur.push(w.u[i]); fr.push(D.riccati(l, st.k * R[i])[0]); }
  pU.set([{ name: 'free', color: 'var(--muted)', x: xr, y: fr, dash: '5 4', width: 1.4 }, { name: 'u', color: 'var(--s)', x: xr, y: ur, width: 2.2 }]);
  const ik = Math.min(KS.length - 1, Math.max(0, Math.round(st.k / 0.02) - 1));
  const dk = ph[ik];
  const sig = 4 * Math.PI * (2 * l + 1) * Math.sin(dk) ** 2 / st.k ** 2 * 10;   // fm^2 -> mb
  const a = l === 0 ? -Math.tan(ph[0]) / KS[0] : null;
  $('out').innerHTML = [
    ['bound states', nb, 'nodes of u at E = 0'],
    ['δ at k → 0', (ph[0] * D.DEG).toFixed(1) + '°', `Levinson: n_b·180° = ${nb * 180}°`],
    [`δ at k = ${st.k.toFixed(2)}`, (dk * D.DEG).toFixed(2) + '°', `E = ${(st.k ** 2 / D.TWO_MU).toFixed(1)} MeV (c.m.)`],
    ['σ_l', sig.toFixed(1) + ' mb', '4π(2l+1) sin²δ / k²'],
    ...(a != null ? [['scattering length', a.toFixed(2) + ' fm', 'a = −lim δ/k']] : [])
  ].map(([t, b, s]) => `<div><small>${t}</small><b>${b}</b><small>${s}</small></div>`).join('');
}

for (const [id, key, fmt] of [['V0', 'V0', v => v + ' MeV'], ['a', 'a', v => (+v).toFixed(2) + ' fm'], ['k', 'k', v => (+v).toFixed(2) + ' fm⁻¹']]) {
  const el = $(id), out = $(id + 'o');
  const f = () => { st[key] = +el.value; out.textContent = fmt(el.value); run(); };
  el.addEventListener('input', f); out.textContent = fmt(el.value);
}
document.querySelectorAll('[data-shape]').forEach(b => b.addEventListener('click', () => {
  st.shape = b.dataset.shape; document.querySelectorAll('[data-shape]').forEach(x => x.setAttribute('aria-pressed', x === b)); run();
}));
document.querySelectorAll('[data-l]').forEach(b => b.addEventListener('click', () => {
  st.l = +b.dataset.l; document.querySelectorAll('[data-l]').forEach(x => x.setAttribute('aria-pressed', x === b)); run();
}));
run();
