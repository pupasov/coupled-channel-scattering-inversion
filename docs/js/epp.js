// Eigenphase-preserving (EPP) transformation of a 2x2 potential, port of epp.py.
//   V2 = V0 - 2 W2',  W2 = -E_I {Im[U'U^-1]}^-1,  then the rotation by alpha.
// Complex 2x2 matrices are arrays [ar, ai, br, bi, cr, ci, dr, di] (row major).
const Z = () => [0, 0, 0, 0, 0, 0, 0, 0];
const mm = (A, B) => {        // complex 2x2 product
  const o = Z();
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let re = 0, im = 0;
    for (let k = 0; k < 2; k++) {
      const ar = A[4 * i + 2 * k], ai = A[4 * i + 2 * k + 1], br = B[4 * k + 2 * j], bi = B[4 * k + 2 * j + 1];
      re += ar * br - ai * bi; im += ar * bi + ai * br;
    }
    o[4 * i + 2 * j] = re; o[4 * i + 2 * j + 1] = im;
  }
  return o;
};
const madd = (A, B, s = 1) => A.map((v, i) => v + s * B[i]);
const minv = A => {           // complex inverse
  const [ar, ai, br, bi, cr, ci, dr, di] = A;
  const detr = ar * dr - ai * di - (br * cr - bi * ci), deti = ar * di + ai * dr - (br * ci + bi * cr);
  const n = detr * detr + deti * deti;
  const q = (xr, xi) => [(xr * detr + xi * deti) / n, (xi * detr - xr * deti) / n];
  return [...q(dr, di), ...q(-br, -bi), ...q(-cr, -ci), ...q(ar, ai)];
};
const real2 = M => [M[0], 0, M[1], 0, M[2], 0, M[3], 0];      // real [a,b,c,d] -> complex

function fact(n) { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; }
// e^{-kap r} sum_j c_j (kap r)^{-j} for complex kap
function jost(l, kr, ki, r) {
  let sr = 0, si = 0;
  for (let j = 0; j <= l; j++) {
    const c = fact(l + j) / (fact(j) * fact(l - j) * 2 ** j);
    // (kap r)^{-j}
    let pr = 1, pi = 0; const zr = kr * r, zi = ki * r, d = zr * zr + zi * zi;
    for (let m = 0; m < j; m++) { const t = (pr * zr + pi * zi) / d; pi = (pi * zr - pr * zi) / d; pr = t; }
    sr += c * pr; si += c * pi;
  }
  const e = Math.exp(-kr * r), er = e * Math.cos(-ki * r), ei = e * Math.sin(-ki * r);
  return [er * sr - ei * si, er * si + ei * sr];
}

// Small-r core: C = V(r_n0) r_n0^2 = O diag(lam(lam+1)) O^T  (real symmetric 2x2)
export function coreExponents(r, V, n0 = 3) {
  const s = r[n0] ** 2, a = V[n0][0] * s, b = 0.5 * (V[n0][1] + V[n0][2]) * s, d = V[n0][3] * s;
  const th = 0.5 * Math.atan2(2 * b, a - d), c = Math.cos(th), sn = Math.sin(th);
  const w1 = a * c * c + 2 * b * c * sn + d * sn * sn, w2 = a * sn * sn - 2 * b * c * sn + d * c * c;
  const lam = [w1, w2].map(w => Math.round(0.5 * (-1 + Math.sqrt(1 + 4 * Math.max(w, -0.25)))));
  return { lam, O: [c, -sn, sn, c] };      // columns are eigenvectors
}
function startMatrix(rr, lam, O) {          // O diag(rr^{lam+1}) O^T  (real)
  const p1 = rr ** (lam[0] + 1), p2 = rr ** (lam[1] + 1);
  const [a, b, c, d] = O;                  // [[a, b],[c, d]]
  return [a * a * p1 + b * b * p2, a * c * p1 + b * d * p2, c * a * p1 + d * b * p2, c * c * p1 + d * d * p2];
}

// complex matrix Numerov of psi'' = (V - E) psi, from (ia, ib) in the direction ia -> ib
function numerovC(r, V, Er, Ei, psiA, psiB, ia, ib) {
  const h = r[1] - r[0], N = r.length, f = h * h / 12;
  const T = i => [f * (V[i][0] - Er), -f * Ei, f * V[i][1], 0, f * V[i][2], 0, f * (V[i][3] - Er), -f * Ei];
  const I = [1, 0, 0, 0, 0, 0, 1, 0];
  const psi = new Array(N);
  psi[ia] = psiA; psi[ib] = psiB;
  const st = ib - ia;
  for (let n = ib; n + st >= 0 && n + st < N; n += st) {
    const Tn = T(n), Tm = T(n - st), Tp = T(n + st);
    const rhs = madd(mm(madd(madd(I, I), Tn.map(v => 10 * v)), psi[n]), mm(madd(I, Tm, -1), psi[n - st]), -1);
    psi[n + st] = mm(minv(madd(I, Tp, -1)), rhs);
  }
  return psi;
}

export function eppStep(r, V0, ls, ER, EI, rotate = true) {
  const N = r.length, h = r[1] - r[0];
  // k1 = sqrt(E1) with Im k1 > 0 ;  kap = -i k1
  const mod = Math.hypot(ER, EI), k1r0 = Math.sqrt((mod + ER) / 2), k1i0 = Math.sign(EI || 1) * Math.sqrt((mod - ER) / 2);
  let k1r = k1r0, k1i = k1i0; if (k1i < 0) { k1r = -k1r; k1i = -k1i; }
  const kr = k1i, ki = -k1r;                 // kap = -i k1
  const { lam, O } = coreExponents(r, V0);
  const Phi = numerovC(r, V0, ER, EI, real2(startMatrix(r[0], lam, O)), real2(startMatrix(r[1], lam, O)), 0, 1);
  const dec = (c, i) => jost(ls[c], kr, ki, r[i]), grow = (c, i) => jost(ls[c], -kr, -ki, r[i]);
  const colA = i => { const d0 = dec(0, i), d1 = dec(1, i); return [d0[1], -d0[0], 0, 0, 0, 0, d1[0], d1[1]]; };   // diag(-i f1, f2)
  const Dm = numerovC(r, V0, ER, EI, colA(N - 1), colA(N - 2), N - 1, N - 2);
  // matching of the regular solutions to grow/decay at rmatch
  const n = Math.max(2, N - 1 - Math.round(5 / h));
  const A = Z();
  for (let c = 0; c < 2; c++) {
    const g0 = grow(c, n), g1 = grow(c, n + 1), d0 = dec(c, n), d1 = dec(c, n + 1);
    const det = [g0[0] * d1[0] - g0[1] * d1[1] - (g1[0] * d0[0] - g1[1] * d0[1]), g0[0] * d1[1] + g0[1] * d1[0] - (g1[0] * d0[1] + g1[1] * d0[0])];
    for (let j = 0; j < 2; j++) {
      const p0 = [Phi[n][4 * c + 2 * j], Phi[n][4 * c + 2 * j + 1]], p1 = [Phi[n + 1][4 * c + 2 * j], Phi[n + 1][4 * c + 2 * j + 1]];
      const numr = p0[0] * d1[0] - p0[1] * d1[1] - (p1[0] * d0[0] - p1[1] * d0[1]), numi = p0[0] * d1[1] + p0[1] * d1[0] - (p1[0] * d0[1] + p1[1] * d0[0]);
      const dd = det[0] ** 2 + det[1] ** 2;
      A[4 * c + 2 * j] = (numr * det[0] + numi * det[1]) / dd; A[4 * c + 2 * j + 1] = (numi * det[0] - numr * det[1]) / dd;
    }
  }
  const Ai = minv(A);   // cvec = A^-1 (1, i)
  const cv = [Ai[0] + 0 - Ai[3], Ai[1] + Ai[2], Ai[4] - Ai[7], Ai[5] + Ai[6]];
  const U = new Array(N);
  for (let i = 0; i < N; i++) {
    const P = Phi[i], D2 = Dm[i];
    const c1r = P[0] * cv[0] - P[1] * cv[1] + P[2] * cv[2] - P[3] * cv[3], c1i = P[0] * cv[1] + P[1] * cv[0] + P[2] * cv[3] + P[3] * cv[2];
    const c2r = P[4] * cv[0] - P[5] * cv[1] + P[6] * cv[2] - P[7] * cv[3], c2i = P[4] * cv[1] + P[5] * cv[0] + P[6] * cv[3] + P[7] * cv[2];
    U[i] = [c1r, c1i, D2[0] + D2[2], D2[1] + D2[3], c2r, c2i, D2[4] + D2[6], D2[5] + D2[7]];
  }
  // U' by the 4th-order Numerov derivative formula
  const f6 = h * h / 6;
  const B = i => [1 - f6 * (V0[i][0] - ER), f6 * EI, -f6 * V0[i][1], 0, -f6 * V0[i][2], 0, 1 - f6 * (V0[i][3] - ER), f6 * EI];
  const V2 = new Array(N); let sing = 0, prevDet = null;
  const c = Math.cos(Math.atan2(EI, ER) * 0), al = ER !== 0 ? Math.atan(EI / ER) : Math.PI / 2 * Math.sign(EI);
  const ca = Math.cos(al), sa = Math.sin(al);
  for (let i = 0; i < N; i++) {
    const ip = Math.min(N - 1, Math.max(2, i + 1)), im = ip - 2;
    const Up = madd(mm(B(ip), U[ip]), mm(B(im), U[im]), -1).map(v => v / (2 * h));
    const Q = mm(Up, minv(U[i]));
    const Mi = [Q[1], Q[3], Q[5], Q[7]];
    const QQ = mm(Q, Q);
    const Mp = [-EI - QQ[1], -QQ[3], -QQ[5], -EI - QQ[7]];
    const dm = Mi[0] * Mi[3] - Mi[1] * Mi[2];
    const Mn = [Mi[3] / dm, -Mi[1] / dm, -Mi[2] / dm, Mi[0] / dm];
    const t = [Mn[0] * Mp[0] + Mn[1] * Mp[2], Mn[0] * Mp[1] + Mn[1] * Mp[3], Mn[2] * Mp[0] + Mn[3] * Mp[2], Mn[2] * Mp[1] + Mn[3] * Mp[3]];
    const W = [t[0] * Mn[0] + t[1] * Mn[2], t[0] * Mn[1] + t[1] * Mn[3], t[2] * Mn[0] + t[3] * Mn[2], t[2] * Mn[1] + t[3] * Mn[3]].map(v => v * EI);
    let v = [V0[i][0] - 2 * W[0], V0[i][1] - W[1] - W[2], V0[i][2] - W[1] - W[2], V0[i][3] - 2 * W[3]];
    if (rotate) {   // R v R^T with R = [[c,-s],[s,c]]
      const a = v[0], b = v[1], d = v[3];
      v = [ca * ca * a - 2 * ca * sa * b + sa * sa * d, ca * sa * (a - d) + (ca * ca - sa * sa) * b, 0, sa * sa * a + 2 * ca * sa * b + ca * ca * d];
      v[2] = v[1];
    }
    V2[i] = v;
    if (r[i] > 0.02) { if (prevDet !== null && dm * prevDet < 0) sing++; prevDet = dm; }
  }
  // inner core continuation for r < 0.02 fm
  const i0 = r.findIndex(x => x >= 0.02);
  if (i0 > 0) {
    const ce = coreExponents(r, V2, i0);
    const [a, b, cc, d] = ce.O, n1 = ce.lam[0] * (ce.lam[0] + 1), n2 = ce.lam[1] * (ce.lam[1] + 1);
    const Cc = [a * a * n1 + b * b * n2, a * cc * n1 + b * d * n2, a * cc * n1 + b * d * n2, cc * cc * n1 + d * d * n2];
    for (let i = 0; i < i0; i++) V2[i] = V2[i0].map((v, j) => v + Cc[j] * (1 / r[i] ** 2 - 1 / r[i0] ** 2));
  }
  return { V: V2, alpha: al, singular: sing };
}

// Real 2x2 Numerov; K matrix at momentum k; Blatt-Biedenharn eigenphases.
import { riccati } from './darboux.js';
export function eigenphases(r, V, ls, k) {
  const N = r.length, h = r[1] - r[0], f = h * h / 12;
  const { lam, O } = coreExponents(r, V);
  const mul = (A, B) => [A[0] * B[0] + A[1] * B[2], A[0] * B[1] + A[1] * B[3], A[2] * B[0] + A[3] * B[2], A[2] * B[1] + A[3] * B[3]];
  const inv = A => { const d = A[0] * A[3] - A[1] * A[2]; return [A[3] / d, -A[1] / d, -A[2] / d, A[0] / d]; };
  const T = i => [f * (V[i][0] - k * k), f * V[i][1], f * V[i][2], f * (V[i][3] - k * k)];
  let p0 = startMatrix(r[0], lam, O), p1 = startMatrix(r[1], lam, O);
  let Tm = T(0), Tn = T(1);
  const ia = N - 41;
  let Pa = null;
  for (let n = 1; n < N - 1; n++) {
    const Tp = T(n + 1);
    const L = [2 + 10 * Tn[0], 10 * Tn[1], 10 * Tn[2], 2 + 10 * Tn[3]], Am = [1 - Tm[0], -Tm[1], -Tm[2], 1 - Tm[3]], Ap = [1 - Tp[0], -Tp[1], -Tp[2], 1 - Tp[3]];
    const rhs = mul(L, p1).map((v, j) => v - mul(Am, p0)[j]);
    let p2 = mul(inv(Ap), rhs);
    const s = Math.max(...p2.map(Math.abs));
    if (s > 1e100) { p2 = p2.map(v => v / s); p1 = p1.map(v => v / s); if (Pa) Pa = Pa.map(v => v / s); }
    p0 = p1; p1 = p2; Tm = Tn; Tn = Tp;
    if (n + 1 === ia) Pa = p2.slice();
  }
  const Pb = p1, ra = r[ia], rb = r[N - 1];
  const Am = [0, 0, 0, 0], Bm = [0, 0, 0, 0];
  for (let c = 0; c < 2; c++) {
    const [ja, ca] = riccati(ls[c], k * ra), [jb, cb] = riccati(ls[c], k * rb);
    const d = ja * cb - jb * ca;
    for (let j = 0; j < 2; j++) { Am[2 * c + j] = (Pa[2 * c + j] * cb - Pb[2 * c + j] * ca) / d; Bm[2 * c + j] = (ja * Pb[2 * c + j] - jb * Pa[2 * c + j]) / d; }
  }
  const K = mul(Bm, inv(Am));
  const K12 = 0.5 * (K[1] + K[2]);
  const eps = 0.5 * Math.atan(2 * K12 / (K[0] - K[3]));
  const cc = Math.cos(eps) ** 2, ss = Math.sin(eps) ** 2;
  const t1 = (K[0] * cc - K[3] * ss) / (cc - ss), t2 = (K[3] * cc - K[0] * ss) / (cc - ss);
  return { d1: Math.atan(t1), d2: Math.atan(t2), eps, K };
}
