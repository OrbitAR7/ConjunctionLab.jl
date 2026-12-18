// Monte Carlo convergence: the running estimate and its 95% Clopper-Pearson
// interval against the number of samples, on log-log axes, with the reference
// value as a horizontal line.

import type { Checkpoint } from '../model/stats';
import { prob } from './format';

const SVG = 'http://www.w3.org/2000/svg';

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

const SUP: Record<string, string> = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
const pow10 = (d: number) => `10${String(d).replace(/[-0-9]/g, (c) => SUP[c])}`;

export function drawFunnel(host: HTMLElement, cps: Checkpoint[], target: number, reference: number): void {
  const W = Math.max(300, host.clientWidth);
  const H = 200;
  const left = 56;
  const right = W - 12;
  const top = 10;
  const bottom = H - 30;
  const ref = reference > 0 ? reference : 1e-300;
  const ups = cps.map((c) => c.upper).filter((v) => v > 0);
  const los = cps.map((c) => c.lower).filter((v) => v > 0);
  const yHi = Math.ceil(Math.log10(Math.max(ref * 10, ...ups)));
  const yLo = Math.floor(Math.log10(Math.min(ref / 10, ...(los.length ? los : [ref / 10]))));
  const lo = Math.max(yLo, yHi - 10);
  const xHi = Math.log10(target);
  const x = (n: number) => left + (Math.log10(n) / xHi) * (right - left);
  const y = (p: number) => (p > 0 ? bottom - ((Math.log10(p) - lo) / (yHi - lo)) * (bottom - top) : bottom);
  const clampY = (v: number) => Math.min(bottom, Math.max(top, v));

  let svg = host.querySelector('svg');
  if (!svg) {
    svg = document.createElementNS(SVG, 'svg');
    svg.setAttribute('role', 'img');
    host.append(svg);
  }
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('width', String(W));
  svg.setAttribute('height', String(H));
  svg.setAttribute(
    'aria-label',
    `Monte Carlo estimate against samples; reference ${prob(reference)}; ` +
      (cps.length ? `after ${cps[cps.length - 1].n} samples the interval is ${prob(cps[cps.length - 1].lower, 3)} to ${prob(cps[cps.length - 1].upper, 3)}` : 'no samples yet'),
  );
  svg.replaceChildren();

  const grid = el('g', { class: 'grid' });
  const step = yHi - lo > 6 ? 2 : 1;
  for (let d = lo; d <= yHi; d += step) {
    grid.append(el('line', { x1: left, x2: right, y1: y(10 ** d), y2: y(10 ** d) }));
    const t = el('text', { x: left - 6, y: y(10 ** d) + 4, class: 'tick', 'text-anchor': 'end' });
    t.textContent = pow10(d);
    grid.append(t);
  }
  for (let d = 0; d <= Math.floor(xHi); d++) {
    const t = el('text', { x: x(10 ** d), y: bottom + 16, class: 'tick', 'text-anchor': 'middle' });
    t.textContent = pow10(d);
    grid.append(t);
  }
  grid.append(el('line', { x1: left, x2: right, y1: bottom, y2: bottom, class: 'axis' }));
  const xt = el('text', { x: right, y: H - 2, class: 'axis-title', 'text-anchor': 'end' });
  xt.textContent = 'samples drawn';
  grid.append(xt);
  svg.append(grid);

  if (cps.length > 1) {
    const upper = cps.map((c) => `${x(c.n).toFixed(1)},${clampY(y(c.upper)).toFixed(1)}`);
    const lower = cps.map((c) => `${x(c.n).toFixed(1)},${clampY(c.lower > 0 ? y(c.lower) : bottom).toFixed(1)}`).reverse();
    svg.append(el('polygon', { points: [...upper, ...lower].join(' '), class: 'funnel-band' }));
    let d = '';
    let pen = false;
    for (const c of cps) {
      if (c.estimate > 0) {
        d += `${pen ? 'L' : 'M'}${x(c.n).toFixed(1)},${clampY(y(c.estimate)).toFixed(1)}`;
        pen = true;
      } else pen = false;
    }
    svg.append(el('path', { d, class: 'funnel-line' }));
  }
  if (reference > 0) {
    svg.append(el('line', { x1: left, x2: right, y1: y(ref), y2: y(ref), class: 'funnel-ref' }));
    const t = el('text', { x: left + 6, y: y(ref) - 6, class: 'marker-label' });
    t.textContent = `reference ${prob(reference, 3)}`;
    svg.append(t);
  }
}
