// Reusable "pole lab": k-plane + phase + potential + wave for one partial wave,
// computed from the poles by the Darboux engine.  Used by chapters 2, 5 and 6.
import * as D from './darboux.js';
import { LinePlot, legend } from './plot.js';
import { PolePlane } from './poleplane.js';
import { drawBound } from './bound.js';
const d3 = window.d3;
const $ = id => document.getElementById(id);

export const isCx = p => typeof p.kappa !== 'number';
export function kindOf(p) {
  if (isCx(p)) return D.cx(p.kappa).re < 0 ? 'res' : 'cxr';
  if (p.type === 'R') return 'red';
  return p.kappa > 0 ? 'bound' : 'virt';
}
export const KINDS = {
  bound: { name: 'bound state', fill: 'var(--s)', stroke: 'var(--s)' },
  virt: { name: 'lower-half (virtual) pole', fill: 'var(--muted)', stroke: 'var(--muted)' },
  red: { name: 'redundant pole', fill: 'var(--bg)', stroke: 'var(--s)' },
  res: { name: 'resonance pair', fill: 'var(--d)', stroke: 'var(--d)' },
  cxr: { name: 'complex redundant pair', fill: 'var(--bg)', stroke: 'var(--d)' }
};

export class PoleLab {
  constructor(cfg) {
    this.cfg = Object.assign({ l: 0, kmax: 2.2, rmaxV: 5, kplane: 3 }, cfg);
    this.l = this.cfg.l; this.poles = []; this.hint = ''; this.kSel = cfg.k0 || 0.6;
    this.rFine = D.grid(0.01, 30); this.rFast = D.grid(0.025, 30);
    this.KD = Float64Array.from({ length: Math.round(this.cfg.kmax / 0.005) }, (_, i) => 0.005 * (i + 1));
    const c = this.cfg;
    this.plane = new PolePlane($(c.ids.plane), {
      kmax: c.kplane, style: p => (p.fixed ? { fill: 'var(--bg)', stroke: 'var(--muted)', dash: '2 2' } : KINDS[kindOf(p)]),
      label: p => KINDS[kindOf(p)].name, canMove2D: p => isCx(p),
      onDrag: (i, k, done) => this.drag(i, k, done), onDelete: i => this.remove(i), marks: []
    });
    this.pD = new LinePlot($(c.ids.phase), { x: { label: 'k (fm⁻¹)', name: 'k', domain: [0, c.kmax] }, y: { label: 'δ (deg)', unit: '°' }, onClick: k => this.setK(k) });
    this.pV = new LinePlot($(c.ids.pot), { x: { label: 'r (fm)', name: 'r', domain: [0, c.rmaxV] }, y: { label: 'V (MeV)', unit: 'MeV' } });
    if (c.ids.wave) this.pU = new LinePlot($(c.ids.wave), { x: { label: 'r (fm)', name: 'r', domain: [0, 12] }, y: { label: 'u(r)', domain: [-2.5, 2.5] } });
    if (c.ids.phaseLegend) legend($(c.ids.phaseLegend), [{ name: 'pole formula', color: 'var(--s)' }, { name: 'numerical (Numerov)', color: 'var(--ink)', kind: 'dot' }]);
    if (c.ids.potLegend) legend($(c.ids.potLegend), [{ name: this.l ? 'V − l(l+1)/r² (MeV)' : 'V(r)', color: 'var(--s)' }, { name: 'core ν(ν+1)/r²' + (this.l ? ' − l(l+1)/r²' : ''), color: 'var(--muted)', kind: 'dash thin' }]);
    if (c.ids.waveLegend) legend($(c.ids.waveLegend), [{ name: 'u(r)', color: 'var(--s)' }, { name: 'free wave', color: 'var(--muted)', kind: 'dash' }]);
    if (c.ids.planeLegend) legend($(c.ids.planeLegend), (c.legendKinds || Object.keys(KINDS)).map(k => ({ name: KINDS[k].name, color: KINDS[k].stroke, kind: k === 'red' || k === 'cxr' ? 'thin' : 'dot' })));
    if (c.ids.bound) this.pB = new LinePlot($(c.ids.bound), { x: { label: 'r (fm)', name: 'r', domain: [0, 12] }, y: { label: 'u_b (fm⁻¹ᐟ²)' } });
    if (c.ids.allow) $(c.ids.allow).addEventListener('change', () => { this.hint = ''; this.update(); });
    if (c.ids.k) $(c.ids.k).addEventListener('input', e => this.setK(+e.target.value));
  }
  allow() { return this.cfg.ids.allow ? $(this.cfg.ids.allow).checked : false; }
  setPoles(p) { this.poles = p.map(q => ({ ...q, kappa: typeof q.kappa === 'number' ? q.kappa : { ...q.kappa } })); this.plane.sel = -1; this.hint = ''; this.enforce(); this.update(); }
  setK(k) { this.kSel = Math.max(0.02, Math.min(this.cfg.kmax, +(+k).toFixed(3))); if (this.cfg.ids.k) $(this.cfg.ids.k).value = this.kSel; this.update(); }
  enforce() { if (this.cfg.enforce) this.cfg.enforce(this.poles, this); }
  clamp(p, k) {
    if (typeof k !== 'number') {                 // complex pair: keep it off the real k axis
      let re = Math.max(-this.cfg.kplane, Math.min(this.cfg.kplane, k.re)), im = Math.min(this.cfg.kplane * 1.5, Math.max(0.03, Math.abs(k.im)));
      if (this.cfg.resOnly) re = Math.min(-0.01, re);
      if (Math.abs(re) < 0.01) re = re < 0 ? -0.01 : 0.01;
      return { re: +re.toFixed(4), im: +im.toFixed(4) };
    }
    k = Math.max(-this.cfg.kplane, Math.min(this.cfg.kplane, k));
    if (p.type === 'R') k = Math.max(0.03, k);
    if (Math.abs(k) < 0.015) k = k < 0 ? -0.015 : 0.015;
    return +k.toFixed(4);
  }
  drag(i, k, done) {
    const p = this.poles[i];
    if (p.fixed) return;
    const t = this.clamp(p, k);
    const free = this.poles;               // enforce constraints after each move
    const before = JSON.stringify(free);
    const old = p.kappa;
    p.kappa = t; this.enforce();
    let ok = this.allow() || D.regularity(this.l, this.poles).ok;
    if (!ok) {
      // bisect between the old and the new position
      const restore = JSON.parse(before); this.poles.splice(0, this.poles.length, ...restore);
      this.enforce();
      if (!D.regularity(this.l, this.poles).ok) { this.poles[i].kappa = t; this.enforce(); }
      else {
        const o = D.cx(old), n = D.cx(t), cplx = typeof t !== 'number';
        const at = s => cplx ? { re: o.re + s * (n.re - o.re), im: o.im + s * (n.im - o.im) } : o.re + s * (n.re - o.re);
        let a = 0, b = 1;
        for (let it = 0; it < 12; it++) { const c = (a + b) / 2; this.poles[i].kappa = at(c); this.enforce(); if (D.regularity(this.l, this.poles).ok) a = c; else b = c; }
        this.poles[i].kappa = at(a); this.enforce();
        this.plane.blockLine = at(b);
        this.hint = 'The pole stops here: moving it further would give the Wronskian a node, i.e. a potential singular at finite r.';
      }
    } else { this.plane.blockLine = null; if (!done) this.hint = ''; }
    this.update(!done);
  }
  remove(i) {
    const rest = this.poles.filter((_, j) => j !== i);
    if (!this.allow() && !D.regularity(this.l, rest).ok) { this.hint = 'Removing this pole would make the potential singular (or ν < 0). Allow singular potentials to remove it anyway.'; return this.update(); }
    this.poles = rest; this.plane.sel = -1; this.enforce(); this.update();
  }
  add(list) {        // list of alternatives (arrays of poles)
    for (const add of list) {
      const cand = [...this.poles, ...add.map(p => ({ ...p }))];
      if (this.cfg.enforce) this.cfg.enforce(cand, this);
      if (this.allow() || D.regularity(this.l, cand).ok) { this.poles = cand; this.plane.sel = this.poles.length - 1; this.hint = add.length > 1 ? 'A redundant pole was added as well, to keep the core ν ≥ 0.' : ''; this.enforce(); return this.update(); }
    }
    this.hint = 'No position for this pole keeps the potential regular. Allow singular potentials to place it anyway.'; this.update();
  }
  update(fast = false) {
    if (!fast) this.plane.blockLine = this.plane.blockLine && null;
    this.plane.opt.marks = [{ k: this.kSel, color: 'var(--mix)' }];
    this.plane.set(this.poles);
    if (fast) { if (!this.raf) this.raf = requestAnimationFrame(() => { this.raf = 0; this.compute(true); }); }
    else this.compute(false);
  }
  compute(fast) {
    const l = this.l, ll = l * (l + 1), R = fast ? this.rFast : this.rFine;
    const nu = D.coreNu(l, this.poles);
    const P = D.potential(l, this.poles, R);
    const valid = nu >= 0 && P.nodes === 0;
    const ph = D.phaseCurve(this.poles, this.KD);
    const KD = Array.from(this.KD), phd = Array.from(ph, d => d * D.DEG);
    const series = [{ name: 'pole formula', color: 'var(--s)', x: KD, y: phd, width: 2.2 }];
    const res = { P, nu, valid, ph, R, fast };
    if (valid && !fast) {
      const KN = d3.range(0.1, this.cfg.kmax + 1e-9, 0.1);
      const yy = KN.map(k => {
        const w = D.wave(R, P.V, k, l, nu); if (!w) return NaN;
        const f = ph[Math.min(ph.length - 1, Math.round(k / 0.005) - 1)];
        return (w.delta + Math.PI * Math.round((f - w.delta) / Math.PI)) * D.DEG;
      });
      series.push({ name: 'numerical (Numerov)', color: 'var(--ink)', x: KN, y: yy, dots: true, r: 2.2 });
    }
    if (this.cfg.phaseExtra) series.unshift(...this.cfg.phaseExtra(this));
    this.pD.setMarkers([{ x: this.kSel, color: 'var(--mix)' }]).set(series);
    // potential
    const rr = [], vv = [], cc = [];
    for (let i = 0; i < R.length && R[i] <= this.cfg.rmaxV; i += (R[i] < 1 || fast ? 1 : 2)) {
      rr.push(R[i]); vv.push((P.V[i] - ll / R[i] ** 2) / D.TWO_MU);
      cc.push(nu > 0 && nu !== l ? (nu * (nu + 1) - ll) / R[i] ** 2 / D.TWO_MU : NaN);
    }
    const rmin = nu > 0 ? 0.3 : 0.03;
    const outer = vv.filter((v, i) => rr[i] > rmin && isFinite(v));
    const lo = Math.min(-60, 1.15 * (d3.min(outer) || 0)), hi = Math.max(120, 1.25 * Math.abs(lo), Math.min(800, 1.15 * (d3.max(outer.filter((v, i) => rr[i] > 0.6)) || 0)));
    this.pV.setOpt({ y: { label: 'V (MeV)', unit: 'MeV', domain: [lo, hi] } });
    this.pV.setMarkers(P.nodes ? P.nodeR.filter(x => x < this.cfg.rmaxV).map(x => ({ x, color: 'var(--warn)' })) : []);
    this.pV.set(nu >= 0 ? [{ name: 'core', color: 'var(--muted)', x: rr, y: cc, dash: '4 4', width: 1.2, noHover: true }, { name: 'V', color: 'var(--s)', x: rr, y: vv, width: 2.2 }] : []);
    // wave
    if (this.pU) {
      const ws = [];
      if (valid) {
        const w = D.wave(R, P.V, this.kSel, l, nu);
        if (w) {
          res.w = w;
          const xr = [], ur = [], fr = [];
          const st = fast ? 1 : 2;
          for (let i = 0; i < R.length && R[i] <= 12; i += st) { xr.push(R[i]); ur.push(w.u[i]); fr.push(D.riccati(l, this.kSel * R[i])[0]); }
          const um = Math.max(1.6, 1.1 * Math.max(...ur.map(Math.abs)));
          this.pU.setOpt({ y: { label: 'u(r)', domain: [-um, um] } });
          ws.push({ name: 'free', color: 'var(--muted)', x: xr, y: fr, dash: '5 4', width: 1.4 }, { name: 'u', color: 'var(--s)', x: xr, y: ur, width: 2.2 });
        }
      }
      this.pU.set(ws);
    }
    if (this.pB && !fast) drawBound(this.pB, $(this.cfg.ids.boundLegend), $(this.cfg.ids.boundNote), R, P.V,
      valid ? this.poles.filter(p => typeof p.kappa === 'number' && p.type !== 'R' && p.kappa > 0).map(p => ({ kappa: p.kappa })) : [], l, nu);
    if (this.cfg.ids.kout) $(this.cfg.ids.kout).textContent = `${this.kSel.toFixed(2)} fm⁻¹ · E = ${(this.kSel ** 2 / D.TWO_MU).toFixed(1)} MeV`;
    // status
    const st = this.cfg.ids.status && $(this.cfg.ids.status);
    if (st) {
      let s;
      if (nu < 0) s = '<span class="warn">ν &lt; 0:</span> the regular solution would not vanish at r = 0; these poles do not define a potential for this partial wave.';
      else if (P.nodes) s = `<span class="warn">Singular potential:</span> the Wronskian vanishes at r ≈ ${P.nodeR.slice(0, 4).map(x => x.toFixed(2)).join(', ')} fm (red lines), where V ≈ +2/(r − r₀)².`;
      else s = 'Regular for r > 0.';
      if (this.hint) s += `<br><span class="note">${this.hint}</span>`;
      st.innerHTML = s;
    }
    if (this.cfg.onCompute) this.cfg.onCompute(this, res);
  }
}
