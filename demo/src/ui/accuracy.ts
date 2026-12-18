// Accuracy map: the relative error of one published method against the
// reference over miss distance and aspect ratio, both in units of the smaller
// standard deviation, at the current hard-body radius and miss direction.
// Computed a row at a time so the page stays responsive; a newer request
// cancels the one in progress.

import { encounter, pcAlfano, pcChan, pcFoster, pcStrip, type Encounter } from '../model/methods';

const SVG = 'http://www.w3.org/2000/svg';

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

export type MapMethod = 'foster' | 'chan' | 'alfano';
const METHOD: Record<MapMethod, (e: Encounter) => number> = { foster: pcFoster, chan: pcChan, alfano: pcAlfano };

export const NX = 36; // miss distance / σ_minor, 10^-1 … 10^2
export const NY = 26; // aspect ratio, 10^0 … 10^3
const X0 = -1;
const X1 = 2;
const Y0 = 0;
const Y1 = 3;

/** Relative errors on the grid, row-major from the lowest aspect ratio; NaN where the reference underflows. */
export async function errorGrid(
  method: MapMethod,
  R: number,
  angle: number,
  isCancelled: () => boolean,
): Promise<Float64Array | null> {
  const out = new Float64Array(NX * NY);
  const f = METHOD[method];
  for (let j = 0; j < NY; j++) {
    const ar = 10 ** (Y0 + ((j + 0.5) * (Y1 - Y0)) / NY);
    for (let i = 0; i < NX; i++) {
      const d = 10 ** (X0 + ((i + 0.5) * (X1 - X0)) / NX);
      const e = encounter(d * Math.cos(angle), d * Math.sin(angle), ar, 1, R);
      const ref = pcStrip(e, 1e-10);
      out[j * NX + i] = ref > 1e-300 && Number.isFinite(ref) ? Math.abs(f(e) / ref - 1) : NaN;
    }
    await new Promise((r) => setTimeout(r, 0));
    if (isCancelled()) return null;
  }
  return out;
}

// Diverging around 1%: blue (accurate) through neutral to red (inaccurate), on log10 |error|.
function colour(r: number, css: CSSStyleDeclaration): string {
  if (!Number.isFinite(r)) return css.getPropertyValue('--map-na').trim() || '#e3e8ef';
  const t = Math.max(-1, Math.min(1, (Math.log10(Math.max(r, 1e-16)) + 2) / 4)); // −6 → −1, −2 → 0, +2 → 1
  const mid = css.getPropertyValue('--map-mid').trim() || '#efefef';
  const end = css.getPropertyValue(t < 0 ? '--map-good' : '--map-bad').trim() || (t < 0 ? '#2370cd' : '#ec4647');
  const a = Math.abs(t) ** 0.8;
  return `color-mix(in oklab, ${end} ${(100 * a).toFixed(0)}%, ${mid})`;
}

export class AccuracyMap {
  private readonly svg: SVGSVGElement;
  private readonly tip: HTMLDivElement;
  private grid: Float64Array | null = null;
  private current: { d: number; ar: number } = { d: 1, ar: 1 };
  private geom = { left: 0, right: 0, top: 0, bottom: 0 };

  constructor(private readonly host: HTMLElement) {
    this.svg = document.createElementNS(SVG, 'svg');
    this.svg.setAttribute('role', 'img');
    this.tip = document.createElement('div');
    this.tip.className = 'tip';
    this.tip.hidden = true;
    host.append(this.svg, this.tip);
    new ResizeObserver(() => this.draw()).observe(host);
    this.svg.addEventListener('pointermove', (ev) => this.onPointer(ev));
    this.svg.addEventListener('pointerleave', () => (this.tip.hidden = true));
  }

  setGrid(grid: Float64Array | null): void {
    this.grid = grid;
    this.draw();
  }

  setCurrent(d: number, ar: number): void {
    this.current = { d, ar };
    this.draw();
  }

  private draw(): void {
    const W = Math.max(300, this.host.clientWidth);
    const H = Math.round(Math.min(340, Math.max(240, W * 0.62)));
    const left = 50;
    const right = W - 10;
    const top = 8;
    const bottom = H - 34;
    this.geom = { left, right, top, bottom };
    const svg = this.svg;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('width', String(W));
    svg.setAttribute('height', String(H));
    svg.replaceChildren();
    const css = getComputedStyle(this.host);
    const cw = (right - left) / NX;
    const ch = (bottom - top) / NY;
    const g = el('g');
    for (let j = 0; j < NY; j++) {
      for (let i = 0; i < NX; i++) {
        const r = this.grid ? this.grid[j * NX + i] : NaN;
        g.append(
          el('rect', {
            x: (left + i * cw).toFixed(2),
            y: (bottom - (j + 1) * ch).toFixed(2),
            width: (cw + 0.6).toFixed(2),
            height: (ch + 0.6).toFixed(2),
            style: `fill:${this.grid ? colour(r, css) : css.getPropertyValue('--plane')}`,
          }),
        );
      }
    }
    svg.append(g);
    const X = (lg: number) => left + ((lg - X0) / (X1 - X0)) * (right - left);
    const Y = (lg: number) => bottom - ((lg - Y0) / (Y1 - Y0)) * (bottom - top);
    const axes = el('g', { class: 'grid' });
    for (const [lg, lab] of [[-1, '0.1'], [0, '1'], [1, '10'], [2, '100']] as const) {
      const t = el('text', { x: X(lg), y: bottom + 15, class: 'tick', 'text-anchor': 'middle' });
      t.textContent = lab;
      axes.append(t);
    }
    for (const [lg, lab] of [[0, '1'], [1, '10'], [2, '100'], [3, '1000']] as const) {
      const t = el('text', { x: left - 6, y: Y(lg) + 4, class: 'tick', 'text-anchor': 'end' });
      t.textContent = lab;
      axes.append(t);
    }
    const xt = el('text', { x: right, y: H - 2, class: 'axis-title', 'text-anchor': 'end' });
    xt.textContent = 'miss distance (in short-axis σ)';
    const yt = el('text', { x: 10, y: top + (bottom - top) / 2, class: 'axis-title', 'text-anchor': 'middle', transform: `rotate(-90 10 ${top + (bottom - top) / 2})` });
    yt.textContent = 'aspect ratio';
    axes.append(xt, yt);
    svg.append(axes);
    // current setting
    const lx = Math.log10(this.current.d);
    const ly = Math.log10(this.current.ar);
    if (lx >= X0 && lx <= X1 && ly >= Y0 && ly <= Y1) {
      svg.append(el('circle', { cx: X(lx), cy: Y(ly), r: 6, class: 'map-here' }));
    }
    if (!this.grid) {
      const t = el('text', { x: (left + right) / 2, y: (top + bottom) / 2, class: 'axis-title', 'text-anchor': 'middle' });
      t.textContent = 'computing…';
      svg.append(t);
    }
  }

  private onPointer(ev: PointerEvent): void {
    if (!this.grid) return;
    const r = this.svg.getBoundingClientRect();
    const { left, right, top, bottom } = this.geom;
    const px = ev.clientX - r.left;
    const py = ev.clientY - r.top;
    if (px < left || px > right || py < top || py > bottom) {
      this.tip.hidden = true;
      return;
    }
    const i = Math.min(NX - 1, Math.floor(((px - left) / (right - left)) * NX));
    const j = Math.min(NY - 1, Math.floor(((bottom - py) / (bottom - top)) * NY));
    const d = 10 ** (X0 + ((i + 0.5) * (X1 - X0)) / NX);
    const ar = 10 ** (Y0 + ((j + 0.5) * (Y1 - Y0)) / NY);
    const e = this.grid[j * NX + i];
    this.tip.textContent = `miss ${d.toPrecision(2)}σ, aspect ${ar.toPrecision(2)}: ${Number.isFinite(e) ? `${(100 * e).toPrecision(2)}% error` : 'probability below 10⁻³⁰⁰'}`;
    this.tip.hidden = false;
    this.tip.style.left = `${Math.min(px + 12, right - 200)}px`;
    this.tip.style.top = `${py + 12}px`;
  }
}

/** Share of grid cells within 1%, for the text equivalent. */
export function withinOnePercent(grid: Float64Array): { ok: number; total: number } {
  let ok = 0;
  let total = 0;
  for (const r of grid) {
    if (!Number.isFinite(r)) continue;
    total++;
    if (r <= 0.01) ok++;
  }
  return { ok, total };
}
