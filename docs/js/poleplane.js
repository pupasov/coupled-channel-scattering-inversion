// Complex k-plane widget with draggable S-matrix poles.
// A pole {kappa, type} sits at k = i kappa; a complex kappa = a + ib is shown
// with its partner: k = -b + ia and k = b + ia.
import { cx } from './darboux.js';
const d3 = window.d3;

export class PolePlane {
  // opt: {kmax, kmaxRe, onDrag(i, kappa, done), canMove2D(p), label(p), style(p) -> {fill, stroke, dash}, marks: [{k, color}]}
  constructor(el, opt) {
    this.el = el; this.opt = Object.assign({ kmax: 3, kmaxRe: null }, opt);
    this.poles = []; this.sel = -1; this.blockLine = null;
    el.classList.add('fig'); el.style.touchAction = 'none';
    this.svg = d3.select(el).append('svg');
    new ResizeObserver(() => this.draw()).observe(el);
  }
  set(poles) { this.poles = poles; this.draw(); }
  draw() {
    const el = this.el, W = el.clientWidth, H = el.clientHeight, o = this.opt;
    if (!W) return;
    const svg = this.svg.attr('viewBox', `0 0 ${W} ${H}`); svg.selectAll('*').remove();
    const m = 24, half = (H - 2 * m) / 2;
    const kmaxRe = o.kmaxRe || o.kmax * Math.min(1.6, (W - 2 * m) / (2 * half));
    const y = this.y = d3.scaleLinear().domain([-o.kmax, o.kmax]).range([H - m, m]);
    const x = this.x = d3.scaleLinear().domain([-kmaxRe, kmaxRe]).range([W / 2 - (W / 2 - m), W / 2 + (W / 2 - m)]);
    svg.append('rect').attr('width', W).attr('height', y(0)).style('fill', 'var(--panel)');
    svg.append('text').attr('x', 8).attr('y', 16).text('Im k > 0');
    svg.append('text').attr('x', 8).attr('y', H - 6).text('Im k < 0');
    svg.append('line').attr('x1', 0).attr('x2', W).attr('y1', y(0)).attr('y2', y(0)).style('stroke', 'var(--ink2)');
    svg.append('line').attr('x1', x(0)).attr('x2', x(0)).attr('y1', 4).attr('y2', H - 4).style('stroke', 'var(--ink2)');
    svg.append('line').attr('x1', x(0)).attr('x2', W - 4).attr('y1', y(0)).attr('y2', y(0)).style('stroke', 'var(--ink)').style('stroke-width', 3);
    svg.append('text').attr('x', W - 6).attr('y', y(0) - 6).attr('text-anchor', 'end').text('Re k (fm⁻¹)');
    for (const t of d3.range(-Math.floor(o.kmax), o.kmax + 0.01, 1)) if (t) {
      svg.append('line').attr('x1', x(0) - 4).attr('x2', x(0) + 4).attr('y1', y(t)).attr('y2', y(t)).style('stroke', 'var(--ink2)');
      svg.append('text').attr('x', x(0) - 8).attr('y', y(t) + 4).attr('text-anchor', 'end').text(`${t}i`);
    }
    for (const mk of (o.marks || [])) svg.append('circle').attr('cx', x(mk.k)).attr('cy', y(0)).attr('r', 4.5).style('fill', mk.color);
    if (this.blockLine) {
      const b = cx(this.blockLine);
      svg.append('circle').attr('cx', x(-b.im)).attr('cy', y(b.re)).attr('r', 11).style('fill', 'none').style('stroke', 'var(--warn)').style('stroke-width', 2).style('stroke-dasharray', '3 2');
    }
    const g = svg.append('g');
    const order = this.poles.map((_, i) => i).sort((a, b) => cx(this.poles[a].kappa).re - cx(this.poles[b].kappa).re);
    order.forEach((i, j) => {
      const p = this.poles[i], k = cx(p.kappa), st = o.style(p);
      const pts = Math.abs(k.im) > 1e-12 ? [[-Math.abs(k.im), k.re, 1], [Math.abs(k.im), k.re, -1]] : [[0, k.re, 0]];
      pts.forEach(([kr, ki, side], q) => {
        const grp = g.append('g').attr('class', 'pole').attr('tabindex', q ? -1 : 0).attr('role', 'slider')
          .attr('aria-label', (o.label ? o.label(p) : 'pole') + ` at k = ${kr.toFixed(2)} ${ki >= 0 ? '+' : '−'} ${Math.abs(ki).toFixed(2)}i`)
          .attr('transform', `translate(${x(kr)},${y(Math.max(-o.kmax, Math.min(o.kmax, ki)))})`)
          .style('cursor', p.fixed ? 'default' : (o.canMove2D && o.canMove2D(p) ? 'move' : 'ns-resize'));
        grp.append('circle').attr('r', 18).style('fill', 'transparent');
        if (i === this.sel) grp.append('circle').attr('r', 12).style('fill', 'none').style('stroke', 'var(--mix)').style('stroke-width', 2);
        grp.append('circle').attr('r', 7).style('fill', st.fill).style('stroke', st.stroke).style('stroke-width', 2.2).style('stroke-dasharray', st.dash || null);
        if (q === 0) {
          const right = side === 0 ? j % 2 === 0 : side < 0 ? false : true;
          const lab = Math.abs(k.im) > 1e-12 ? `κ = ${k.re.toFixed(2)} ± ${Math.abs(k.im).toFixed(2)}i` : `κ = ${k.re.toFixed(3)}`;
          grp.append('text').attr('x', right ? 14 : -14).attr('y', 4).attr('text-anchor', right ? 'start' : 'end').style('fill', 'var(--ink)').text(lab);
        }
        if (p.fixed) return;
        grp.on('pointerdown', ev => this.startDrag(ev, i, side))
          .on('keydown', ev => this.key(ev, i));
      });
    });
  }
  pointerToKappa(px, py, p, side) {
    let kr = this.x.invert(px), ki = this.y.invert(py);
    const two = this.opt.canMove2D && this.opt.canMove2D(p);
    if (!two) return +ki.toFixed(4);
    // kappa = a + i b with k = -b + i a (left partner) ; keep b of the dragged side's sign
    const b = side > 0 ? -kr : side < 0 ? -kr : -kr;
    return { re: +ki.toFixed(4), im: +Math.abs(b).toFixed(4) || 0.02 };
  }
  startDrag(ev, i, side) {
    ev.preventDefault(); this.sel = i;
    const node = this.svg.node(); node.setPointerCapture?.(ev.pointerId);
    const move = e => { const [px, py] = d3.pointer(e, node); this.opt.onDrag(i, this.pointerToKappa(px, py, this.poles[i], side), false); };
    const up = () => { node.removeEventListener('pointermove', move); node.removeEventListener('pointerup', up); this.blockLine = null; this.opt.onDrag(i, this.poles[i].kappa, true); };
    node.addEventListener('pointermove', move); node.addEventListener('pointerup', up);
    this.draw();
  }
  key(ev, i) {
    const p = this.poles[i], s = ev.shiftKey ? 0.1 : 0.01, k = cx(p.kappa), two = this.opt.canMove2D && this.opt.canMove2D(p);
    let t = null;
    if (ev.key === 'ArrowUp') t = two ? { re: k.re + s, im: k.im } : k.re + s;
    else if (ev.key === 'ArrowDown') t = two ? { re: k.re - s, im: k.im } : k.re - s;
    else if (two && ev.key === 'ArrowRight') t = { re: k.re, im: Math.max(0.02, k.im - s) };
    else if (two && ev.key === 'ArrowLeft') t = { re: k.re, im: k.im + s };
    else if ((ev.key === 'Delete' || ev.key === 'Backspace') && this.opt.onDelete) { ev.preventDefault(); this.opt.onDelete(i); return; }
    if (t == null) return;
    ev.preventDefault(); this.sel = i; this.opt.onDrag(i, t, true);
    const nodes = this.svg.selectAll('.pole[tabindex="0"]').nodes();
    const order = this.poles.map((_, j) => j).sort((a, b) => cx(this.poles[a].kappa).re - cx(this.poles[b].kappa).re);
    nodes[order.indexOf(i)]?.focus();
  }
}
