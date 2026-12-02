// Minimal line/dot chart on d3 (global window.d3): crosshair + tooltip,
// x-linked hover across a group of plots, resize-aware.
const d3 = window.d3;

const fmt = v => {
  if (v == null || !isFinite(v)) return '–';
  const a = Math.abs(v);
  if (a >= 1000) return v.toFixed(0);
  if (a >= 100) return v.toFixed(1);
  if (a >= 1) return v.toFixed(2);
  if (a >= 0.01) return v.toFixed(3);
  return v.toExponential(2);
};

function interp(xs, ys, x) {
  const n = xs.length;
  if (!n) return null;
  if (x < xs[0] || x > xs[n - 1]) return null;
  const i = Math.max(1, d3.bisectLeft(xs, x));
  if (i >= n) return ys[n - 1];
  const t = (x - xs[i - 1]) / (xs[i] - xs[i - 1] || 1);
  return ys[i - 1] + t * (ys[i] - ys[i - 1]);
}

export class LinePlot {
  constructor(el, opt) {
    this.el = el; this.opt = Object.assign({ m: { t: 10, r: 14, b: 40, l: 54 } }, opt);
    this.series = []; this.links = [this]; this.hx = null; this.markers = [];
    el.classList.add('fig');
    this.svg = d3.select(el).append('svg');
    this.tip = d3.select(el).append('div').attr('class', 'tip');
    this.ro = new ResizeObserver(() => this.draw());
    this.ro.observe(el);
  }
  set(series) { this.series = series; this.draw(); return this; }
  setOpt(o) { Object.assign(this.opt, o); this.draw(); return this; }
  setMarkers(m) { this.markers = m; this.draw(); return this; }
  draw() {
    const el = this.el, W = el.clientWidth, H = el.clientHeight, o = this.opt;
    if (!W || !H) return;
    const small = W < 360;
    const m = Object.assign({}, o.m, small ? { l: 46 } : {});
    const svg = this.svg.attr('viewBox', `0 0 ${W} ${H}`);
    svg.selectAll('*').remove();
    const xs = this.series.flatMap(s => s.x), ys = this.series.flatMap(s => s.y.filter(isFinite));
    const xd = o.x.domain || d3.extent(xs);
    let yd = o.y.domain;
    if (!yd) {
      const e = d3.extent(ys.length ? ys : [0, 1]); const pad = (e[1] - e[0]) * 0.06 || 1;
      yd = [e[0] - pad, e[1] + pad];
      if (o.y.includeZero) { yd[0] = Math.min(yd[0], 0); yd[1] = Math.max(yd[1], 0); }
    }
    const x = (o.x.log ? d3.scaleLog() : d3.scaleLinear()).domain(xd).range([m.l, W - m.r]);
    const y = d3.scaleLinear().domain(yd).range([H - m.b, m.t]);
    if (!o.y.domain) y.nice();
    this.x = x; this.y = y;
    const nx = small ? 4 : Math.max(3, Math.round(W / 90)), ny = Math.max(3, Math.round(H / 55));
    svg.append('g').attr('class', 'gridl').attr('transform', `translate(${m.l},0)`)
      .call(d3.axisLeft(y).ticks(ny).tickSize(-(W - m.l - m.r)).tickFormat(''));
    svg.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`).call(d3.axisBottom(x).ticks(nx, o.x.log ? '~g' : undefined).tickSizeOuter(0));
    svg.append('g').attr('class', 'axis').attr('transform', `translate(${m.l},0)`).call(d3.axisLeft(y).ticks(ny).tickSizeOuter(0));
    if (y.domain()[0] < 0 && y.domain()[1] > 0)
      svg.append('line').attr('class', 'zero').attr('x1', m.l).attr('x2', W - m.r).attr('y1', y(0)).attr('y2', y(0));
    svg.append('text').attr('x', W - m.r).attr('y', H - 6).attr('text-anchor', 'end').text(o.x.label || '');
    if (o.y.label) svg.append('text').attr('transform', `translate(12,${(H - m.b + m.t) / 2}) rotate(-90)`).attr('text-anchor', 'middle').text(o.y.label);
    const clipId = 'c' + Math.random().toString(36).slice(2);
    svg.append('clipPath').attr('id', clipId).append('rect').attr('x', m.l).attr('y', m.t).attr('width', W - m.l - m.r).attr('height', H - m.t - m.b);
    const g = svg.append('g').attr('clip-path', `url(#${clipId})`);
    for (const mk of this.markers) {
      g.append('line').attr('x1', x(mk.x)).attr('x2', x(mk.x)).attr('y1', m.t).attr('y2', H - m.b)
        .style('stroke', mk.color || 'var(--muted)').style('stroke-dasharray', '3 3').style('stroke-width', 1.2);
    }
    for (const s of this.series) {
      const pts = s.x.map((xx, i) => [xx, s.y[i]]).filter(p => isFinite(p[1]) && p[1] !== null);
      if (s.dots) {
        g.append('g').selectAll('circle').data(pts).join('circle')
          .attr('cx', p => x(p[0])).attr('cy', p => y(p[1])).attr('r', s.r || 2.6)
          .style('fill', s.color).style('opacity', s.opacity ?? 1);
      } else {
        const ln = d3.line().defined(p => isFinite(p[1]) && Math.abs(y(p[1])) < 1e5).x(p => x(p[0])).y(p => y(p[1]));
        g.append('path').attr('d', ln(pts)).style('fill', 'none').style('stroke', s.color)
          .style('stroke-width', s.width || 2).style('stroke-dasharray', s.dash || null)
          .style('stroke-linejoin', 'round').style('stroke-linecap', 'round').style('opacity', s.opacity ?? 1);
      }
    }
    this.hoverLine = svg.append('line').attr('y1', m.t).attr('y2', H - m.b).style('stroke', 'var(--ink2)').style('stroke-width', 1).style('display', 'none');
    this.hoverDots = svg.append('g');
    const self = this;
    svg.append('rect').attr('x', m.l).attr('y', 0).attr('width', W - m.l - m.r).attr('height', H - m.b)
      .style('fill', 'transparent').style('cursor', o.onClick ? 'pointer' : 'crosshair')
      .on('pointermove', function (ev) { const [px] = d3.pointer(ev); self.links.forEach(p => p.showHover(x.invert(px), p === self)); })
      .on('pointerleave', () => self.links.forEach(p => p.hideHover()))
      .on('click', function (ev) { if (o.onClick) { const [px] = d3.pointer(ev); o.onClick(x.invert(px)); } });
    if (this.hx != null) this.showHover(this.hx, false);
  }
  showHover(xv, own) {
    if (!this.x) return;
    const [a, b] = this.x.domain();
    if (xv < Math.min(a, b) || xv > Math.max(a, b)) return this.hideHover();
    const X = this.x(xv);
    this.hoverLine.attr('x1', X).attr('x2', X).style('display', null);
    this.hoverDots.selectAll('*').remove();
    const rows = [];
    for (const s of this.series) {
      if (s.noHover) continue;
      let v;
      if (s.dots) { // nearest point within 2.5% of the axis
        let best = null, bd = Infinity;
        s.x.forEach((xx, i) => { const dd = Math.abs(this.x(xx) - X); if (dd < bd) { bd = dd; best = i; } });
        v = bd < 12 ? s.y[best] : null;
      } else v = interp(s.x, s.y, xv);
      if (v == null || !isFinite(v)) continue;
      const Y = this.y(v);
      if (Y >= this.y.range()[1] - 2 && Y <= this.y.range()[0] + 2)
        this.hoverDots.append('circle').attr('cx', X).attr('cy', Y).attr('r', 4).style('fill', s.color).style('stroke', 'var(--bg)').style('stroke-width', 2);
      rows.push(`<div><span class="sw" style="background:${s.color}"></span>${s.name}: <b>${fmt(v)}</b>${this.opt.y.unit ? ' ' + this.opt.y.unit : ''}</div>`);
    }
    const W = this.el.clientWidth;
    this.tip.html(`<div style="color:var(--muted)">${this.opt.x.name || this.opt.x.label} = ${fmt(xv)}</div>${rows.join('')}`)
      .style('display', own && rows.length ? 'block' : 'none');
    if (own) {
      const tw = this.tip.node().offsetWidth;
      this.tip.style('left', (X + 14 + tw > W ? X - 14 - tw : X + 14) + 'px').style('top', '8px');
    }
  }
  hideHover() { if (this.hoverLine) { this.hoverLine.style('display', 'none'); this.hoverDots.selectAll('*').remove(); } this.tip.style('display', 'none'); }
}

export function link(plots) { for (const p of plots) p.links = plots; }

export function legend(el, items) {
  el.classList.add('legend');
  el.innerHTML = items.map(it => `<span style="color:${it.color}"><i class="${it.kind || ''}"></i><span style="color:var(--ink2)">${it.name}</span></span>`).join('');
}
