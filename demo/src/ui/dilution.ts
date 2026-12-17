// Collision probability against covariance scale k on log-log axes, with the
// maximum marked, the dilution region (k above the maximising scale) shaded,
// and a readout driven by pointer or arrow keys.

import { prob, sci } from './format';

const SVG = 'http://www.w3.org/2000/svg';

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

export interface DilutionSpec {
  k: number[];
  pc: number[];
  current: number;
  max: { k: number; pc: number } | null;
}

export class DilutionChart {
  private readonly svg: SVGSVGElement;
  private readonly tip: HTMLDivElement;
  private spec: DilutionSpec | null = null;
  private cursor: number | null = null;
  private geom = { left: 0, right: 0, top: 0, bottom: 0, x: (_k: number) => 0, y: (_p: number) => 0 };

  constructor(
    private readonly host: HTMLElement,
    private readonly live: HTMLElement,
  ) {
    this.svg = document.createElementNS(SVG, 'svg');
    this.svg.setAttribute('tabindex', '0');
    this.svg.setAttribute('role', 'group');
    this.svg.setAttribute(
      'aria-label',
      'Collision probability against covariance scale. Use the left and right arrow keys to read values.',
    );
    this.tip = document.createElement('div');
    this.tip.className = 'tip';
    this.tip.hidden = true;
    host.append(this.svg, this.tip);
    new ResizeObserver(() => this.draw()).observe(host);
    this.svg.addEventListener('pointermove', (ev) => this.onPointer(ev));
    this.svg.addEventListener('pointerleave', () => this.setCursor(null, false));
    this.svg.addEventListener('blur', () => this.setCursor(null, false));
    this.svg.addEventListener('keydown', (ev) => this.onKey(ev));
  }

  render(spec: DilutionSpec): void {
    this.spec = spec;
    this.draw();
  }

  private draw(): void {
    const spec = this.spec;
    if (!spec) return;
    const W = Math.max(320, this.host.clientWidth);
    const H = 260;
    const left = 62;
    const right = W - 14;
    const top = 12;
    const bottom = H - 36;
    const lk0 = Math.log10(spec.k[0]);
    const lk1 = Math.log10(spec.k[spec.k.length - 1]);
    const pos = spec.pc.filter((p) => p > 0);
    const pmax = Math.max(...pos, spec.max?.pc ?? 0);
    const ly1 = Math.ceil(Math.log10(pmax) + 1e-9);
    const ly0 = Math.max(ly1 - 12, Math.floor(Math.log10(Math.min(...pos))));
    const x = (k: number) => left + ((Math.log10(k) - lk0) / (lk1 - lk0)) * (right - left);
    const y = (p: number) => (p > 0 ? bottom - ((Math.log10(p) - ly0) / (ly1 - ly0)) * (bottom - top) : bottom + 1000);
    this.geom = { left, right, top, bottom, x, y };

    const svg = this.svg;
    svg.replaceChildren();
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('width', String(W));
    svg.setAttribute('height', String(H));
    const clipId = `clip-${Math.random().toString(36).slice(2)}`;
    const clip = el('clipPath', { id: clipId });
    clip.append(el('rect', { x: left, y: top, width: right - left, height: bottom - top }));
    svg.append(clip);

    if (spec.max) {
      const x0 = Math.max(left, x(spec.max.k));
      svg.append(el('rect', { x: x0, y: top, width: Math.max(0, right - x0), height: bottom - top, class: 'dilution-region' }));
      const t = el('text', { x: Math.min(right - 6, x0 + 6), y: top + 14, class: 'region-label', 'text-anchor': x0 + 6 > right - 120 ? 'end' : 'start' });
      t.textContent = 'dilution region';
      svg.append(t);
    }

    const grid = el('g', { class: 'grid' });
    const yStep = ly1 - ly0 > 8 ? 2 : 1;
    for (let d = ly0; d <= ly1; d += yStep) {
      grid.append(el('line', { x1: left, x2: right, y1: y(10 ** d), y2: y(10 ** d) }));
      const t = el('text', { x: left - 6, y: y(10 ** d) + 4, class: 'tick', 'text-anchor': 'end' });
      t.textContent = sci(10 ** d, 1).replace(/^1 × /, '');
      grid.append(t);
    }
    for (let d = Math.ceil(lk0); d <= Math.floor(lk1); d++) {
      const t = el('text', { x: x(10 ** d), y: bottom + 18, class: 'tick', 'text-anchor': 'middle' });
      t.textContent = String(10 ** d);
      grid.append(t);
      grid.append(el('line', { x1: x(10 ** d), x2: x(10 ** d), y1: bottom, y2: bottom + 4, class: 'axis' }));
    }
    grid.append(el('line', { x1: left, x2: right, y1: bottom, y2: bottom, class: 'axis' }));
    const xt = el('text', { x: (left + right) / 2, y: H - 4, class: 'axis-title', 'text-anchor': 'middle' });
    xt.textContent = 'Covariance scale k (covariance × k²)';
    grid.append(xt);
    const yt = el('text', { x: 12, y: (top + bottom) / 2, class: 'axis-title', 'text-anchor': 'middle', transform: `rotate(-90 12 ${(top + bottom) / 2})` });
    yt.textContent = 'Collision probability';
    grid.append(yt);
    svg.append(grid);

    const body = el('g', { 'clip-path': `url(#${clipId})` });
    let d = '';
    let pen = false;
    spec.k.forEach((k, i) => {
      const p = spec.pc[i];
      if (!(p > 0)) {
        pen = false;
        return;
      }
      d += `${pen ? 'L' : 'M'}${x(k).toFixed(1)},${y(p).toFixed(1)}`;
      pen = true;
    });
    body.append(el('path', { d, class: 'pc-line' }));
    body.append(el('line', { x1: x(spec.current), x2: x(spec.current), y1: top, y2: bottom, class: 'current-k' }));
    if (spec.max) body.append(el('circle', { cx: x(spec.max.k), cy: y(spec.max.pc), r: 4, class: 'max-dot' }));
    svg.append(body);
    const ct = el('text', { x: x(spec.current) + 5, y: bottom - 6, class: 'marker-label' });
    ct.textContent = `k = ${Number(spec.current.toPrecision(3))}`;
    svg.append(ct);
    svg.append(el('line', { class: 'cursor', x1: 0, x2: 0, y1: top, y2: bottom, visibility: 'hidden' }));
    this.setCursor(this.cursor, false);
  }

  private onPointer(ev: PointerEvent): void {
    const spec = this.spec;
    if (!spec) return;
    const r = this.svg.getBoundingClientRect();
    const px = ev.clientX - r.left;
    if (px < this.geom.left || px > this.geom.right) return this.setCursor(null, false);
    let best = 0;
    spec.k.forEach((k, i) => {
      if (Math.abs(this.geom.x(k) - px) < Math.abs(this.geom.x(spec.k[best]) - px)) best = i;
    });
    this.setCursor(best, false);
  }

  private onKey(ev: KeyboardEvent): void {
    const spec = this.spec;
    if (!spec) return;
    const n = spec.k.length;
    const start = this.cursor ?? Math.floor(n / 2);
    let next: number | null = null;
    if (ev.key === 'ArrowRight') next = start + (ev.shiftKey ? 10 : 1);
    else if (ev.key === 'ArrowLeft') next = start - (ev.shiftKey ? 10 : 1);
    else if (ev.key === 'Home') next = 0;
    else if (ev.key === 'End') next = n - 1;
    else if (ev.key === 'Escape') return this.setCursor(null, false);
    if (next === null) return;
    ev.preventDefault();
    this.setCursor(Math.max(0, Math.min(n - 1, next)), true);
  }

  private setCursor(i: number | null, announce: boolean): void {
    this.cursor = i;
    const line = this.svg.querySelector('line.cursor');
    const spec = this.spec;
    if (!line || !spec || i === null) {
      line?.setAttribute('visibility', 'hidden');
      this.tip.hidden = true;
      return;
    }
    const px = this.geom.x(spec.k[i]);
    line.setAttribute('x1', String(px));
    line.setAttribute('x2', String(px));
    line.setAttribute('visibility', 'visible');
    const k = Number(spec.k[i].toPrecision(3));
    this.tip.replaceChildren();
    const head = document.createElement('div');
    head.className = 'tip-head';
    head.textContent = `k = ${k}`;
    const row = document.createElement('div');
    row.className = 'tip-row';
    const b = document.createElement('b');
    b.textContent = prob(spec.pc[i]);
    const s = document.createElement('span');
    s.textContent = 'collision probability';
    row.append(b, s);
    this.tip.append(head, row);
    this.tip.hidden = false;
    const w = this.tip.offsetWidth;
    this.tip.style.left = `${px + 12 + w > this.geom.right ? px - 12 - w : px + 12}px`;
    this.tip.style.top = `${this.geom.top + 4}px`;
    if (announce) this.live.textContent = `At k ${k}, collision probability ${prob(spec.pc[i])}`;
  }
}
