// The encounter plane, in three layers: the Gaussian density of the relative
// position as a colour field (canvas), Monte Carlo samples (canvas, drawn as
// they arrive), and the geometry on top (SVG): hard-body disk at the origin,
// 1σ, 2σ and 3σ ellipses around the miss vector, axes and a scale bar.
// Principal axes: x along the larger standard deviation.

import type { Encounter } from '../model/methods';
import { length } from './format';

const SVG = 'http://www.w3.org/2000/svg';

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

/** A CSS colour as [r, g, b], resolved through the browser. */
function rgb(css: string, probe: HTMLElement): [number, number, number] {
  probe.style.color = css;
  const m = getComputedStyle(probe).color.match(/\d+(\.\d+)?/g) ?? ['0', '0', '0'];
  probe.style.color = '';
  return [Number(m[0]), Number(m[1]), Number(m[2])];
}

interface Geometry {
  W: number;
  H: number;
  X: (x: number) => number;
  Y: (y: number) => number;
  s: number;
}

export class PlaneView {
  private readonly density: HTMLCanvasElement;
  private readonly samples: HTMLCanvasElement;
  private readonly svg: SVGSVGElement;
  private g: Geometry | null = null;
  private e: Encounter | null = null;

  constructor(
    private readonly host: HTMLElement,
    describedBy: string,
  ) {
    host.classList.add('plane-box');
    this.density = document.createElement('canvas');
    this.samples = document.createElement('canvas');
    this.density.setAttribute('aria-hidden', 'true');
    this.samples.setAttribute('aria-hidden', 'true');
    this.svg = document.createElementNS(SVG, 'svg');
    this.svg.setAttribute('role', 'img');
    this.svg.setAttribute('aria-labelledby', describedBy);
    host.append(this.density, this.samples, this.svg);
    matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => this.e && this.render(this.e));
  }

  render(e: Encounter): void {
    this.e = e;
    const pad = 22;
    const minX = Math.min(-e.R, e.xm - 3.4 * e.sx);
    const maxX = Math.max(e.R, e.xm + 3.4 * e.sx);
    const minY = Math.min(-e.R, e.ym - 3.4 * e.sy);
    const maxY = Math.max(e.R, e.ym + 3.4 * e.sy);
    const spanX = (maxX - minX) * 1.05;
    const spanY = (maxY - minY) * 1.05;
    const W = 520;
    const H = Math.round(Math.min(440, Math.max(260, ((W - 2 * pad) * spanY) / spanX + 2 * pad)));
    const s = Math.min((W - 2 * pad) / spanX, (H - 2 * pad) / spanY);
    const cx = (minX + maxX) / 2;
    const cy = (minY + maxY) / 2;
    const X = (x: number) => W / 2 + (x - cx) * s;
    const Y = (y: number) => H / 2 - (y - cy) * s;
    this.g = { W, H, X, Y, s };
    this.host.style.aspectRatio = `${W} / ${H}`;
    this.drawDensity(e, cx, cy);
    this.clearSamples();
    this.drawGeometry(e);
  }

  private drawDensity(e: Encounter, cx: number, cy: number): void {
    const g = this.g!;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const cw = Math.round(g.W * dpr);
    const ch = Math.round(g.H * dpr);
    this.density.width = cw;
    this.density.height = ch;
    const ctx = this.density.getContext('2d');
    if (!ctx) return;
    const css = getComputedStyle(this.host);
    const lo = rgb(css.getPropertyValue('--plane').trim() || '#f6f8fb', this.host);
    const hi = rgb(css.getPropertyValue('--density').trim() || '#1d4ed8', this.host);
    const img = ctx.createImageData(cw, ch);
    // Pixel (i, j) centre in plane coordinates: x = cx + (i + ½)/(s·dpr) − W/(2s).
    const step = 1 / (g.s * dpr);
    const xLeft = cx - g.W / (2 * g.s);
    const yTop = cy + g.H / (2 * g.s);
    for (let j = 0; j < ch; j++) {
      const zy = (yTop - (j + 0.5) * step - e.ym) / e.sy;
      const qy = zy * zy;
      for (let i = 0; i < cw; i++) {
        const zx = (xLeft + (i + 0.5) * step - e.xm) / e.sx;
        const d = Math.exp(-0.5 * (zx * zx + qy)); // density relative to its peak
        const t = d ** 0.55; // lift the tails so the spread reads at a glance
        const k = 4 * (j * cw + i);
        img.data[k] = lo[0] + (hi[0] - lo[0]) * t;
        img.data[k + 1] = lo[1] + (hi[1] - lo[1]) * t;
        img.data[k + 2] = lo[2] + (hi[2] - lo[2]) * t;
        img.data[k + 3] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
  }

  private drawGeometry(e: Encounter): void {
    const { W, H, X, Y, s } = this.g!;
    const pad = 22;
    const svg = this.svg;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.replaceChildren();
    svg.append(el('line', { x1: pad / 2, x2: W - pad / 2, y1: Y(0), y2: Y(0), class: 'plane-axis' }));
    svg.append(el('line', { x1: X(0), x2: X(0), y1: pad / 2, y2: H - pad / 2, class: 'plane-axis' }));
    for (const k of [3, 2, 1]) {
      svg.append(
        el('ellipse', {
          cx: X(e.xm),
          cy: Y(e.ym),
          rx: Math.max(k * e.sx * s, 0.5),
          ry: Math.max(k * e.sy * s, 0.5),
          class: `sigma sigma-${k}`,
        }),
      );
      if (k * e.sx * s > 36) {
        const t = el('text', { x: X(e.xm) + k * e.sx * s - 5, y: Y(e.ym) - 5, class: 'sigma-label', 'text-anchor': 'end' });
        t.textContent = `${k}σ`;
        svg.append(t);
      }
    }
    svg.append(el('line', { x1: X(0), y1: Y(0), x2: X(e.xm), y2: Y(e.ym), class: 'miss-vector' }));
    svg.append(el('circle', { cx: X(e.xm), cy: Y(e.ym), r: 2.5, class: 'mean' }));
    const rpx = e.R * s;
    svg.append(el('circle', { cx: X(0), cy: Y(0), r: Math.max(rpx, 3.5), class: 'hardbody' }));

    const spanX = (W - 2 * pad) / s;
    const target = spanX / 4;
    const p = 10 ** Math.floor(Math.log10(target));
    const bar = [1, 2, 5, 10].map((m) => m * p).filter((v) => v <= target).pop() ?? p;
    const by = H - pad / 2 - 4;
    svg.append(el('line', { x1: pad, x2: pad + bar * s, y1: by, y2: by, class: 'scale-bar' }));
    const t = el('text', { x: pad, y: by - 5, class: 'plane-label' });
    t.textContent = length(bar);
    svg.append(t);
    const hb = el('text', { x: W - pad, y: by - 5, class: 'plane-label', 'text-anchor': 'end' });
    hb.textContent = rpx < 3.5 ? 'hard body (drawn enlarged)' : 'hard body';
    svg.append(hb);
  }

  clearSamples(): void {
    if (!this.g) return;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    this.samples.width = Math.round(this.g.W * dpr);
    this.samples.height = Math.round(this.g.H * dpr);
  }

  /** Draw a batch of samples: misses as faint dots, hits larger and in the hit colour. */
  addSamples(points: { x: number; y: number; hit: boolean }[]): void {
    const g = this.g;
    const ctx = this.samples.getContext('2d');
    if (!g || !ctx) return;
    const dpr = this.samples.width / g.W;
    const css = getComputedStyle(this.host);
    const miss = css.getPropertyValue('--sample').trim() || 'rgba(15,23,42,0.35)';
    const hit = css.getPropertyValue('--hit').trim() || '#dc2626';
    ctx.save();
    ctx.scale(dpr, dpr);
    for (const p of points) {
      const px = g.X(p.x);
      const py = g.Y(p.y);
      if (px < -2 || px > g.W + 2 || py < -2 || py > g.H + 2) continue;
      ctx.fillStyle = p.hit ? hit : miss;
      ctx.beginPath();
      ctx.arc(px, py, p.hit ? 2.6 : 0.75, 0, 2 * Math.PI);
      ctx.fill();
    }
    ctx.restore();
  }
}
