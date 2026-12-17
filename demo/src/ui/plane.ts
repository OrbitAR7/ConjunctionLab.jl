// The encounter plane: hard-body disk at the origin, the 1σ, 2σ and 3σ
// ellipses of the relative position centred at the miss vector, and optional
// Monte Carlo samples. Principal axes: x along the larger standard deviation.

import type { Encounter } from '../model/methods';
import { length } from './format';

const SVG = 'http://www.w3.org/2000/svg';

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

export function drawPlane(svg: SVGSVGElement, e: Encounter, samples: [number, number][] = []): void {
  const pad = 22;
  // View: the 3σ ellipse and the disk, with the drawing's height following their shape.
  const minX = Math.min(-e.R, e.xm - 3 * e.sx);
  const maxX = Math.max(e.R, e.xm + 3 * e.sx);
  const minY = Math.min(-e.R, e.ym - 3 * e.sy);
  const maxY = Math.max(e.R, e.ym + 3 * e.sy);
  const spanX = (maxX - minX) * 1.08;
  const spanY = (maxY - minY) * 1.08;
  const W = 480;
  const H = Math.round(Math.min(480, Math.max(240, ((W - 2 * pad) * spanY) / spanX + 2 * pad)));
  const s = Math.min((W - 2 * pad) / spanX, (H - 2 * pad) / spanY);
  const cx = (minX + maxX) / 2;
  const cy = (minY + maxY) / 2;
  const X = (x: number) => W / 2 + (x - cx) * s;
  const Y = (y: number) => H / 2 - (y - cy) * s;
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.replaceChildren();

  svg.append(el('rect', { x: 0, y: 0, width: W, height: H, class: 'plane-bg' }));
  // principal axes through the origin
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
  }
  const g = el('g', { class: 'samples' });
  for (const [x, y] of samples) {
    const inside = x * x + y * y <= e.R * e.R;
    g.append(el('circle', { cx: X(x), cy: Y(y), r: inside ? 2.2 : 1.1, class: inside ? 'hit' : 'miss' }));
  }
  svg.append(g);
  // miss vector from the origin to the mean relative position
  svg.append(el('line', { x1: X(0), y1: Y(0), x2: X(e.xm), y2: Y(e.ym), class: 'miss-vector' }));
  svg.append(el('circle', { cx: X(e.xm), cy: Y(e.ym), r: 2.5, class: 'mean' }));
  const rpx = e.R * s;
  const drawn = Math.max(rpx, 3);
  svg.append(el('circle', { cx: X(0), cy: Y(0), r: drawn, class: 'hardbody' }));

  // scale bar
  const target = spanX / 4;
  const p = 10 ** Math.floor(Math.log10(target));
  const bar = [1, 2, 5, 10].map((m) => m * p).filter((v) => v <= target).pop() ?? p;
  const bx = pad;
  const by = H - pad / 2 - 4;
  svg.append(el('line', { x1: bx, x2: bx + bar * s, y1: by, y2: by, class: 'scale-bar' }));
  const t = el('text', { x: bx, y: by - 5, class: 'plane-label' });
  t.textContent = length(bar);
  svg.append(t);
  if (rpx < 3) {
    const n = el('text', { x: W - pad, y: by - 5, class: 'plane-label', 'text-anchor': 'end' });
    n.textContent = 'hard body drawn enlarged';
    svg.append(n);
  }
}
