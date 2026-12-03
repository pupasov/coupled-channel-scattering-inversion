// Chapter 3: a two-step Darboux chain from V0 = 0.
import * as D from './darboux.js';
import { LinePlot, legend } from './plot.js';
const $ = id => document.getElementById(id);
const R = D.grid(0.01, 30);
const KD = Float64Array.from({ length: 440 }, (_, i) => 0.005 * (i + 1));
const st = { k1: 1.2, mode: 'bound', k2: 0.5 };
const C0 = 'var(--muted)', C1 = 'var(--d)', C2 = 'var(--s)';

const pV = new LinePlot($('pV'), { x: { label: 'r (fm)', name: 'r', domain: [0, 5] }, y: { label: 'V (MeV)', unit: 'MeV', domain: [-250, 400] } });
const pD = new LinePlot($('pD'), { x: { label: 'k (fm⁻¹)', name: 'k', domain: [0, 2.2] }, y: { label: 'δ (deg)', unit: '°' } });
const pF = new LinePlot($('pF'), { x: { label: 'r (fm)', name: 'r', domain: [0, 6] }, y: { label: 'scaled', domain: [-1.2, 1.2] } });
legend($('lV'), [{ name: 'V₀ = 0', color: C0 }, { name: 'V₁ (step 1)', color: C1 }, { name: 'V₂ (step 2)', color: C2 }]);
legend($('lD'), [{ name: 'δ₀ = 0', color: C0 }, { name: 'δ₁', color: C1 }, { name: 'δ₂', color: C2 }, { name: 'δ₂ numerical', color: 'var(--ink)', kind: 'dot' }]);
legend($('lF'), [{ name: 'u₁ = sinh κ₁r', color: C1 }, { name: 'u₂ = L₁ e<sup>κ₂r</sup>', color: C2 }, { name: 'bound state 1/u₂ of V₂', color: 'var(--mix)', kind: 'dash' }]);

function run() {
  const p1 = [{ type: 'R', kappa: st.k1 }];
  const p2 = st.mode === 'none' ? null : [...p1, { type: 'J', kappa: st.mode === 'bound' ? st.k2 : -st.k2 }];
  const V1 = D.potential(0, p1, R), V2 = p2 ? D.potential(0, p2, R) : null;
  const rr = [], v1 = [], v2 = [], z = [];
  for (let i = 0; i < R.length && R[i] <= 5; i += 2) { rr.push(R[i]); z.push(0); v1.push(V1.V[i] / D.TWO_MU); if (V2) v2.push(V2.V[i] / D.TWO_MU); }
  const sv = [{ name: 'V₀', color: C0, x: rr, y: z, width: 1.4 }, { name: 'V₁', color: C1, x: rr, y: v1, width: 2 }];
  if (V2) sv.push({ name: 'V₂', color: C2, x: rr, y: v2, width: 2.4 });
  pV.set(sv);
  const k = Array.from(KD);
  const sd = [{ name: 'δ₀', color: C0, x: k, y: k.map(() => 0), width: 1.4 },
    { name: 'δ₁', color: C1, x: k, y: Array.from(D.phaseCurve(p1, KD), d => d * D.DEG), width: 2 }];
  if (p2) {
    const ph2 = D.phaseCurve(p2, KD);
    sd.push({ name: 'δ₂', color: C2, x: k, y: Array.from(ph2, d => d * D.DEG), width: 2.4 });
    if (!V2.nodes) {
      const KN = [0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.1];
      sd.push({ name: 'numerical', color: 'var(--ink)', dots: true, r: 2.4, x: KN, y: KN.map(q => { const w = D.wave(R, V2.V, q, 0, V2.nu); const f = ph2[Math.round(q / 0.005) - 1]; return (w.delta + Math.PI * Math.round((f - w.delta) / Math.PI)) * D.DEG; }) });
    }
  }
  pD.set(sd);
  // transformation functions (scaled to max |.| = 1 on [0, 6])
  const xr = [], u1 = [], u2 = [], b = [];
  const k1 = st.k1, k2 = st.mode === 'bound' ? st.k2 : -st.k2;
  for (let i = 0; i < R.length && R[i] <= 6; i += 3) {
    const r = R[i]; xr.push(r); u1.push(Math.sinh(k1 * r));
    u2.push(Math.exp(k2 * r) * (k1 / Math.tanh(k1 * r) - k2));
    b.push(1 / (Math.exp(k2 * r) * (k1 / Math.tanh(k1 * r) - k2)));
  }
  const sc = a => { const m = Math.max(...a.filter((v, i) => xr[i] > 0.3).map(Math.abs).filter(isFinite)); return a.map(v => v / m); };
  const sf = [{ name: 'u₁', color: C1, x: xr, y: sc(u1), width: 2 }];
  if (p2) sf.push({ name: 'u₂', color: C2, x: xr, y: sc(u2), width: 2.2 });
  if (p2 && st.mode === 'bound') sf.push({ name: '1/u₂', color: 'var(--mix)', x: xr, y: sc(b), width: 2, dash: '6 4' });
  pF.set(sf);
  const nb = p2 && st.mode === 'bound' ? 1 : 0;
  const nu2 = p2 ? 0 : 1;
  $('out').innerHTML = [
    ['step 1: ν', '0 → 1', 'core 2/r² appears'],
    ['step 2: ν', p2 ? '1 → 0' : '–', p2 ? 'core removed' : 'no second step'],
    ['bound states of V₂', p2 ? nb : '–', nb ? `E = ${(-(st.k2 ** 2) / D.TWO_MU).toFixed(2)} MeV` : ''],
    ['δ₂(0) − δ₂(∞)', p2 ? (180 * nb + 90 * nu2) + '°' : '–', 'π(n_b + ν/2)']
  ].map(([t, v, s]) => `<div><small>${t}</small><b>${v}</b><small>${s}</small></div>`).join('');
  $('status').innerHTML = V2 && V2.nodes ? '<span class="warn">u₂ has a node:</span> with κ₂ ≥ κ₁ the second step produces a singular potential.' : '';
}

const sl = (id, key, fmt) => { const el = $(id), o = $(id + 'o'); const f = () => { st[key] = +el.value; o.textContent = fmt(+el.value); if (key === 'k2' || key === 'k1') guard(key); run(); }; el.addEventListener('input', f); o.textContent = fmt(+el.value); };
function guard(changed) {
  // bound case: keep kappa2 < kappa1 so that u2 has no node
  if (st.mode !== 'bound' || $('allow').checked) { $('hint').textContent = ''; return; }
  if (st.k2 >= st.k1 - 0.02) {
    if (changed === 'k2') { st.k2 = +(st.k1 - 0.02).toFixed(2); $('k2').value = st.k2; $('k2o').textContent = st.k2.toFixed(2) + ' fm⁻¹'; }
    else { st.k1 = +(st.k2 + 0.02).toFixed(2); $('k1').value = st.k1; $('k1o').textContent = st.k1.toFixed(2) + ' fm⁻¹'; }
    $('hint').textContent = 'Stopped at κ₂ < κ₁: beyond it u₂ changes sign and V₂ becomes singular.';
  } else $('hint').textContent = '';
}
sl('k1', 'k1', v => v.toFixed(2) + ' fm⁻¹'); sl('k2', 'k2', v => v.toFixed(2) + ' fm⁻¹');
document.querySelectorAll('[data-mode]').forEach(b => b.addEventListener('click', () => {
  st.mode = b.dataset.mode; document.querySelectorAll('[data-mode]').forEach(x => x.setAttribute('aria-pressed', x === b));
  $('k2row').style.opacity = st.mode === 'none' ? 0.4 : 1; guard('k2'); run();
}));
$('allow').addEventListener('change', () => { guard('k2'); run(); });
run();
