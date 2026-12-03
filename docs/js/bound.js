// Bound-state wave functions panel (shared by the home page and the chapters).
import { boundState, TWO_MU } from './darboux.js';
import { legend } from './plot.js';
const COLS = ['var(--s)', 'var(--d)', 'var(--mix)', '#6250d6'];

// states: [{kappa, label?}] ; R, V: grid and potential (fm^-2, centrifugal included)
export function drawBound(plot, legendEl, emptyEl, R, V, states, l, nu, rmax = 12) {
  const ser = [], items = [];
  states.sort((a, b) => b.kappa - a.kappa).forEach((s, j) => {
    const u = boundState(R, V, s.kappa, l, nu);
    const x = [], y = [];
    const step = Math.max(1, Math.round(0.03 / (R[1] - R[0])));
    for (let i = 0; i < R.length && R[i] <= rmax; i += step) { x.push(R[i]); y.push(u[i]); }
    const E = -(s.kappa ** 2) / TWO_MU, c = COLS[j % COLS.length];
    const name = s.label || `E = ${E.toFixed(2)} MeV`;
    ser.push({ name, color: c, x, y, width: 2.2 }); items.push({ name, color: c });
  });
  plot.set(ser);
  if (legendEl) legend(legendEl, items);
  if (emptyEl) emptyEl.textContent = states.length ? 'Normalised, ∫u² dr = 1; u → C·exp(−κr) at large r.' : 'No bound states for these poles.';
}
