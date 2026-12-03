// Single-channel SUSY (Darboux / Crum-Krein) toolkit for l = 0, real poles.
// Units: fm and fm^-1, E = k^2 in fm^-2, V[MeV] = V[fm^-2] / TWO_MU.
//
// A pole of the S matrix at k = i*kappa  ->  one transformation function
//   type 'J': e^{kappa r}   (kappa < 0: virtual-like pole; kappa > 0: bound state)
//   type 'R': sinh(kappa r) (kappa > 0: regular at the origin, adds one unit of core)
// S(k) = prod (i kappa + k) / (i kappa - k),  delta(k) = -sum arctan(k / kappa)
// V(r) = -2 (ln W)'' with W the Wronskian of the functions, core nu = #R - #J.

export const TWO_MU = 0.02411318886940619;   // 2 mu / hbar^2 for n-p, (MeV fm^2)^-1 (Nijmegen masses)

// Wronskian of exponential sums as a sum over one exponential per column:
// W = sum_sigma C_sigma e^{A_sigma r}, C = prod c * Vandermonde(a).
export function wronskianTerms(poles) {
  const cols = poles.map(p => p.type === 'J'
    ? [[1, p.kappa]]
    : [[0.5, p.kappa], [-0.5, -p.kappa]]);
  let terms = [{ c: 1, as: [] }];
  for (const col of cols) {
    const next = [];
    for (const t of terms) for (const [c, a] of col) {
      let v = t.c * c;
      for (const b of t.as) v *= (a - b);
      next.push({ c: v, as: [...t.as, a] });
    }
    terms = next;
  }
  const m = new Map();       // merge equal exponents
  for (const t of terms) {
    if (t.c === 0) continue;
    const A = t.as.reduce((s, x) => s + x, 0);
    const key = A.toFixed(12);
    const o = m.get(key);
    if (o) o.c += t.c; else m.set(key, { c: t.c, A });
  }
  return [...m.values()];
}

export function coreNu(poles) {
  let n = 0;
  for (const p of poles) n += p.type === 'R' ? 1 : -1;
  return n;
}

export function phase(k, poles) {          // radians, not reduced modulo pi
  let d = 0;
  for (const p of poles) d -= Math.atan(k / p.kappa);
  return d;
}

// Potential on a grid (fm^-2). Where cancellations in W make the double-precision
// value unreliable (small r), the core nu(nu+1)/r^2 + const is continued inward.
export function potential(poles, r) {
  const nu = coreNu(poles);
  const n = r.length;
  const V = new Float64Array(n), W = new Float64Array(n), ok = new Uint8Array(n);
  if (!poles.length) return { V, W, nu, rc: 0, nodes: 0, nodeR: [] };
  const T = wronskianTerms(poles);
  const Amax = Math.max(...T.map(t => t.A));
  for (let i = 0; i < n; i++) {
    const x = r[i];
    let w0 = 0, w1 = 0, w2 = 0, s = 0;
    for (const t of T) {
      const e = t.c * Math.exp((t.A - Amax) * x);
      w0 += e; w1 += e * t.A; w2 += e * t.A * t.A; s += Math.abs(e) * (1 + t.A * t.A);
    }
    W[i] = w0;
    V[i] = -2 * (w2 / w0 - (w1 / w0) ** 2);
    ok[i] = Math.abs(w0) > 1e-8 * s ? 1 : 0;
  }
  // innermost reliable point: scan inward from the outside
  let ic = 0;
  for (let i = n - 1; i >= 0; i--) if (!ok[i]) { ic = i + 1; break; }
  const cc = nu * (nu + 1);
  if (ic > 0 && ic < n) {
    const shift = V[ic] - cc / r[ic] ** 2;
    for (let i = 0; i < ic; i++) V[i] = cc / r[i] ** 2 + shift;
  }
  const nodeR = [];
  for (let i = Math.max(ic, 1); i < n; i++) if (W[i] * W[i - 1] < 0) nodeR.push(r[i - 1] - W[i - 1] * (r[i] - r[i - 1]) / (W[i] - W[i - 1]));
  return { V, W, nu, rc: ic < n ? r[ic] : r[n - 1], nodes: nodeR.length, nodeR };
}

// Regular solution at energy k^2 by Numerov, u ~ r^{nu+1} at the origin;
// returns u normalised to u -> sin(k r + delta) and the numerical delta (mod pi).
export function scatteringWave(r, V, k, nu) {
  const n = r.length, h = r[1] - r[0];
  const u = new Float64Array(n), f = new Float64Array(n);
  for (let i = 0; i < n; i++) f[i] = 1 + h * h / 12 * (k * k - V[i]);
  const p = Math.max(nu, 0) + 1;
  u[0] = r[0] ** p; u[1] = r[1] ** p;
  for (let i = 1; i < n - 1; i++) {
    u[i + 1] = ((12 - 10 * f[i]) * u[i] - f[i - 1] * u[i - 1]) / f[i + 1];
    if (!isFinite(u[i + 1])) return null;
    if (Math.abs(u[i + 1]) > 1e200) { for (let j = 0; j <= i + 1; j++) u[j] *= 1e-200; }
  }
  const i1 = n - 41, i2 = n - 1;
  const s1 = Math.sin(k * r[i1]), s2 = Math.sin(k * r[i2]), c1 = Math.cos(k * r[i1]), c2 = Math.cos(k * r[i2]);
  const delta = Math.atan2(u[i1] * s2 - u[i2] * s1, u[i2] * c1 - u[i1] * c2);
  const A = Math.abs(Math.sin(k * r[i2] + delta)) > 0.3 ? u[i2] / Math.sin(k * r[i2] + delta)
                                                         : u[i1] / Math.sin(k * r[i1] + delta);
  for (let i = 0; i < n; i++) u[i] /= A;
  return { u, delta };
}

export function grid(h, rmax) {
  const n = Math.round(rmax / h);
  const r = new Float64Array(n);
  for (let i = 0; i < n; i++) r[i] = (i + 1) * h;
  return r;
}

export const wrapPi = d => d - Math.PI * Math.floor(d / Math.PI);           // [0, pi)
export const wrapHalf = d => d - Math.PI * Math.round(d / Math.PI);         // (-pi/2, pi/2]

// Is the potential of these poles regular for r > 0?  (core nu >= 0 and W without nodes)
const RCHK = grid(0.02, 40);
export function regularity(poles) {
  const nu = coreNu(poles);
  if (nu < 0) return { ok: false, why: 'nu', nu };
  const P = potential(poles, RCHK);
  return { ok: P.nodes === 0, why: P.nodes ? 'node' : '', nu, nodeR: P.nodeR };
}
