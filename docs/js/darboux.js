// General single-channel Darboux / Crum-Krein engine (any l, real or complex poles).
// Units: fm, fm^-1, E = k^2 (fm^-2).  V[MeV] = V[fm^-2] / TWO_MU.
//
// A pole is {kappa: number | {re, im}, type: 'J' | 'R' | 'B', beta?}.
//   J: J_l(kappa, r) = e^{kappa r} sum_m (-1)^m (l+m)!/(m!(l-m)!) (2 kappa r)^{-m}
//      (bound state for kappa > 0, decaying for Re kappa < 0)
//   R: J_l(kappa) - (-1)^l J_l(-kappa)   (regular at r = 0)
//   B: J_l(kappa) + beta J_l(-kappa)     (bound state, phase-equivalent family)
// A complex kappa stands for the pair (kappa, kappa*): it gives the two real
// columns Re f and Im f.  S(k) = prod (i kappa + k)/(i kappa - k) over all poles
// (pairs counted twice), V = l(l+1)/r^2 - 2 (ln W)''.
export const TWO_MU = 0.02411318886940619;

// ---------- complex helpers
const C = (re, im = 0) => ({ re, im });
const cadd = (a, b) => C(a.re + b.re, a.im + b.im);
const cmul = (a, b) => C(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
const cdiv = (a, b) => { const d = b.re * b.re + b.im * b.im; return C((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d); };
const cscale = (a, s) => C(a.re * s, a.im * s);
export const cx = k => typeof k === 'number' ? C(k, 0) : C(k.re, k.im || 0);
const isCx = p => typeof p.kappa !== 'number' && Math.abs(p.kappa.im || 0) > 1e-12;

function fact(n) { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; }

// terms {c (complex), p (int), a (complex)}  :  c r^p e^{a r}
function jostTerms(l, kap, scale) {
  const t = [];
  for (let m = 0; m <= l; m++) {
    let c = C((m % 2 ? -1 : 1) * fact(l + m) / (fact(m) * fact(l - m)) / 2 ** m, 0);
    for (let j = 0; j < m; j++) c = cdiv(c, kap);
    t.push({ c: cscale(c, scale), p: -m, a: kap });
  }
  return t;
}
function funcTerms(l, p) {
  const k = cx(p.kappa), mk = C(-k.re, -k.im);
  if (p.type === 'J') return jostTerms(l, k, 1);
  if (p.type === 'R') return [...jostTerms(l, k, 1), ...jostTerms(l, mk, l % 2 ? 1 : -1)];
  if (p.type === 'B') return [...jostTerms(l, k, 1), ...jostTerms(l, mk, p.beta || 0)];
  throw new Error('type');
}
function derivTerms(t) {
  const o = [];
  for (const { c, p, a } of t) {
    if (p !== 0) o.push({ c: cscale(c, p), p: p - 1, a });
    o.push({ c: cmul(c, a), p, a });
  }
  // merge equal (p, a)
  const m = new Map();
  for (const x of o) { const key = x.p + ':' + x.a.re.toFixed(13) + ':' + x.a.im.toFixed(13); const y = m.get(key); if (y) y.c = cadd(y.c, x.c); else m.set(key, { ...x, c: { ...x.c } }); }
  return [...m.values()];
}
function evalTerms(t, r, shift) {      // sum c r^p e^{(a - shift) r}
  let re = 0, im = 0;
  for (const { c, p, a } of t) {
    const e = Math.exp((a.re - shift) * r), ph = a.im * r;
    const er = e * Math.cos(ph), ei = e * Math.sin(ph);
    const rp = r ** p;
    re += rp * (c.re * er - c.im * ei); im += rp * (c.re * ei + c.im * er);
  }
  return C(re, im);
}

function det(A, n) {   // Gaussian elimination with partial pivoting (A is copied)
  const a = A.map(r => r.slice(0, n));
  let d = 1;
  for (let i = 0; i < n; i++) {
    let p = i; for (let j = i + 1; j < n; j++) if (Math.abs(a[j][i]) > Math.abs(a[p][i])) p = j;
    if (a[p][i] === 0) return 0;
    if (p !== i) { [a[p], a[i]] = [a[i], a[p]]; d = -d; }
    d *= a[i][i];
    for (let j = i + 1; j < n; j++) { const f = a[j][i] / a[i][i]; if (f) for (let k = i; k < n; k++) a[j][k] -= f * a[i][k]; }
  }
  return d;
}

export function coreNu(l, poles) {
  let n = l;
  for (const p of poles) n += (p.type === 'R' ? 1 : -1) * (isCx(p) ? 2 : 1);
  return n;
}
export function nBound(poles) {
  return poles.filter(p => !isCx(p) && (p.type === 'J' || p.type === 'B') && cx(p.kappa).re > 0).length;
}

// columns: list of {D: [term lists for derivative orders 0..M+1], part: 're'|'im', shift}
function columns(l, poles) {
  const cols = [];
  const M = poles.reduce((s, p) => s + (isCx(p) ? 2 : 1), 0);
  for (const p of poles) {
    const D = [funcTerms(l, p)];
    for (let n = 1; n <= M + 1; n++) D.push(derivTerms(D[n - 1]));
    const shift = Math.max(...D[0].map(t => t.a.re));
    cols.push({ D, part: 're', shift });
    if (isCx(p)) cols.push({ D, part: 'im', shift });
  }
  return cols;
}

export function potential(l, poles, r) {
  const n = r.length, V = new Float64Array(n), W = new Float64Array(n);
  const nu = coreNu(l, poles), ll = l * (l + 1);
  const cols = columns(l, poles), M = cols.length;
  if (!M) { for (let i = 0; i < n; i++) V[i] = ll / r[i] ** 2; return { V, W, nu, rc: 0, nodes: 0, nodeR: [] }; }
  const ok = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    const x = r[i];
    const rows = [];
    for (let d = 0; d <= M + 1; d++) rows.push(cols.map(c => { const v = evalTerms(c.D[d], x, c.shift); return c.part === 're' ? v.re : v.im; }));
    const base = rows.slice(0, M);
    const w0 = det(base, M);
    const w1 = det([...rows.slice(0, M - 1), rows[M]], M);
    let w2 = det([...rows.slice(0, M - 1), rows[M + 1]], M);
    if (M >= 2) w2 += det([...rows.slice(0, M - 2), rows[M - 1], rows[M]], M);
    // conditioning: det of the row-normalised matrix against its Hadamard bound
    const nb = base.map(row => { const m = Math.max(...row.map(Math.abs)) || 1; return row.map(v => v / m); });
    let H = 1, scale = 1;
    base.forEach(row => { scale *= Math.max(...row.map(Math.abs)) || 1; });
    for (let j = 0; j < M; j++) { let s = 0; for (let d = 0; d < M; d++) s += nb[d][j] ** 2; H *= Math.sqrt(s); }
    H *= scale;
    W[i] = w0;
    V[i] = ll / x ** 2 - 2 * (w2 / w0 - (w1 / w0) ** 2);
    ok[i] = Math.abs(w0) > 1e-9 * H && isFinite(V[i]) ? 1 : 0;
  }
  let ic = 0;
  for (let i = n - 1; i >= 0; i--) if (!ok[i]) { ic = i + 1; break; }
  const cc = nu * (nu + 1);
  if (ic > 0 && ic < n) { const s = V[ic] - cc / r[ic] ** 2; for (let i = 0; i < ic; i++) V[i] = cc / r[i] ** 2 + s; }
  const nodeR = [];
  for (let i = Math.max(ic, 1); i < n; i++) if (W[i] * W[i - 1] < 0) nodeR.push(r[i - 1] - W[i - 1] * (r[i] - r[i - 1]) / (W[i] - W[i - 1]));
  return { V, W, nu, rc: ic < n ? r[ic] : r[n - 1], nodes: nodeR.length, nodeR };
}

// Phase shift on an increasing k grid (radians), continuous, with delta(0) = n_b pi.
export function phaseCurve(poles, ks) {
  const out = new Float64Array(ks.length);
  const facs = [];
  for (const p of poles) { const k = cx(p.kappa); facs.push(k); if (isCx(p)) facs.push(C(k.re, -k.im)); }
  const prev = facs.map(() => 0);
  for (let i = 0; i < ks.length; i++) {
    let s = 0;
    facs.forEach((kap, j) => {
      const num = C(-kap.im + ks[i], kap.re), den = C(-kap.im - ks[i], kap.re);   // i kappa +- k
      let a = Math.atan2(cdiv(num, den).im, cdiv(num, den).re);
      while (a - prev[j] > Math.PI) a -= 2 * Math.PI;
      while (a - prev[j] < -Math.PI) a += 2 * Math.PI;
      prev[j] = a; s += a / 2;
    });
    out[i] = s + nBound(poles) * Math.PI;
  }
  return out;
}

// Riccati-Bessel functions  jh_l(x) -> sin(x - l pi/2),  ch_l(x) -> cos(x - l pi/2)
export function riccati(l, x) {
  let j0 = Math.sin(x), c0 = Math.cos(x);
  if (l === 0) return [j0, c0];
  let j1 = Math.sin(x) / x - Math.cos(x), c1 = Math.cos(x) / x + Math.sin(x);
  for (let m = 1; m < l; m++) { const j2 = (2 * m + 1) / x * j1 - j0, c2 = (2 * m + 1) / x * c1 - c0; j0 = j1; j1 = j2; c0 = c1; c1 = c2; }
  return [j1, c1];
}

// Regular solution at E = k^2 by Numerov, u ~ r^{nu+1};
// normalised to u -> jh_l cos(delta) + ch_l sin(delta); returns delta mod pi.
export function wave(r, V, k, l, nu) {
  const n = r.length, h = r[1] - r[0];
  const u = new Float64Array(n), f = new Float64Array(n);
  for (let i = 0; i < n; i++) f[i] = 1 + h * h / 12 * (k * k - V[i]);
  const p = Math.max(nu, 0) + 1;
  u[0] = r[0] ** p; u[1] = r[1] ** p;
  for (let i = 1; i < n - 1; i++) {
    u[i + 1] = ((12 - 10 * f[i]) * u[i] - f[i - 1] * u[i - 1]) / f[i + 1];
    if (!isFinite(u[i + 1])) return null;
    if (Math.abs(u[i + 1]) > 1e150) for (let j = 0; j <= i + 1; j++) u[j] *= 1e-150;
  }
  const i1 = n - 41, i2 = n - 1;
  const [j1, c1] = riccati(l, k * r[i1]), [j2, c2] = riccati(l, k * r[i2]);
  const delta = Math.atan2(u[i1] * j2 - u[i2] * j1, u[i2] * c1 - u[i1] * c2);
  const cd = Math.cos(delta), sd = Math.sin(delta);
  const a1 = j1 * cd + c1 * sd, a2 = j2 * cd + c2 * sd;
  const A = Math.abs(a2) > Math.abs(a1) ? u[i2] / a2 : u[i1] / a1;
  for (let i = 0; i < n; i++) u[i] /= A;
  return { u, delta };
}

// Bound state at E = -kappa^2 (kappa > 0): outward and inward Numerov matched at
// the turning region; normalised, sign positive at large r.
export function boundState(r, V, kappa, l, nu) {
  const n = r.length, h = r[1] - r[0], E = -kappa * kappa;
  const f = new Float64Array(n);
  for (let i = 0; i < n; i++) f[i] = 1 + h * h / 12 * (E - V[i]);
  const uo = new Float64Array(n), ui = new Float64Array(n);
  const p = Math.max(nu, 0) + 1;
  uo[0] = r[0] ** p; uo[1] = r[1] ** p;
  for (let i = 1; i < n - 1; i++) { uo[i + 1] = ((12 - 10 * f[i]) * uo[i] - f[i - 1] * uo[i - 1]) / f[i + 1]; if (Math.abs(uo[i + 1]) > 1e150) for (let j = 0; j <= i + 1; j++) uo[j] *= 1e-150; }
  ui[n - 1] = Math.exp(-kappa * (r[n - 1] - r[n - 2])) * 1e-30; ui[n - 2] = 1e-30;
  for (let i = n - 2; i > 0; i--) { ui[i - 1] = ((12 - 10 * f[i]) * ui[i] - f[i + 1] * ui[i + 1]) / f[i - 1]; if (Math.abs(ui[i - 1]) > 1e150) for (let j = i - 1; j < n; j++) ui[j] *= 1e-150; }
  // match where the inward solution peaks (classically allowed edge)
  let im = 1, best = 0;
  for (let i = 1; i < n - 1; i++) if (Math.abs(ui[i]) > best && r[i] < r[n - 1] * 0.7) { best = Math.abs(ui[i]); im = i; }
  const s = ui[im] / uo[im];
  const u = new Float64Array(n);
  for (let i = 0; i < n; i++) u[i] = i <= im ? uo[i] * s : ui[i];
  let N = 0; for (let i = 0; i < n; i++) N += u[i] * u[i] * h;
  N = Math.sqrt(N); const sg = u[Math.min(n - 1, im + 10)] < 0 ? -1 : 1;
  for (let i = 0; i < n; i++) u[i] *= sg / N;
  return u;
}

export function grid(h, rmax) { const n = Math.round(rmax / h); const r = new Float64Array(n); for (let i = 0; i < n; i++) r[i] = (i + 1) * h; return r; }
export const DEG = 180 / Math.PI;

// ---------- regularity: core nu >= 0 and no node of W for r > 0
const RCHK = grid(0.025, 40);
export function regularity(l, poles, r = RCHK) {
  const nu = coreNu(l, poles);
  if (nu < 0) return { ok: false, why: "nu", nu };
  const P = potential(l, poles, r);
  return { ok: P.nodes === 0 && nu >= 0, why: nu < 0 ? 'nu' : (P.nodes ? 'node' : ''), nu, nodeR: P.nodeR };
}
// Move pole i towards target kappa (number or {re,im}); in regular-only mode stop
// at the last regular point of the straight segment.  Returns {blocked, at}.
export function moveRegular(l, poles, i, target, allowSingular) {
  const old = poles[i].kappa;
  poles[i].kappa = target;
  if (allowSingular) return { blocked: false };
  if (regularity(l, poles).ok) return { blocked: false };
  poles[i].kappa = old;
  if (!regularity(l, poles).ok) { poles[i].kappa = target; return { blocked: false }; }
  const o = cx(old), t = cx(target);
  const at = s => (typeof target === 'number' && typeof old === 'number') ? o.re + s * (t.re - o.re)
    : { re: o.re + s * (t.re - o.re), im: o.im + s * (t.im - o.im) };
  let a = 0, b = 1;
  for (let it = 0; it < 14; it++) { const c = (a + b) / 2; poles[i].kappa = at(c); if (regularity(l, poles).ok) a = c; else b = c; }
  poles[i].kappa = at(a);
  return { blocked: true, at: at(b) };
}
