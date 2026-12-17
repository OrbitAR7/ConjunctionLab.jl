// Short-encounter collision probability: ports of the Julia package's
// pc_strip (reference), pc_serra, pc_chan, pc_alfano, pc_foster and max_pc.
// Lengths in any one unit; the encounter is in the principal axes of the
// covariance with σx >= σy, the hard-body disk centred at the origin and the
// Gaussian centred at the miss vector (xm, ym).

import { MODEL_DATA } from './data';
import { erfNaive, gl12, intervalMass } from './normal';

export interface Encounter {
  xm: number;
  ym: number;
  sx: number;
  sy: number;
  R: number;
}

/** Order the axes so that sx >= sy (Serra et al. 2016, Eq. 5). */
export function encounter(xm: number, ym: number, sx: number, sy: number, R: number): Encounter {
  return sx >= sy ? { xm, ym, sx, sy, R } : { xm: ym, ym: xm, sx: sy, sy: sx, R };
}

export const scaled = (e: Encounter, k: number): Encounter => ({ ...e, sx: k * e.sx, sy: k * e.sy });

// ------------------------------------------------------------------ reference

const Z_WINDOW = 10;

/** Outer range in t (x = R sin t) and its split points, as outer_cuts in the Julia package. */
function outerCuts(e: Encounter): number[] {
  const { xm, ym, sx, sy, R } = e;
  const xc = Math.min(R, Math.max(-R, xm));
  const xlo = Math.max(-R, xc - Z_WINDOW * sx);
  const xhi = Math.min(R, xc + Z_WINDOW * sx);
  if (!(xlo < xhi)) return [];
  const tlo = Math.asin(xlo / R);
  const thi = Math.asin(xhi / R);
  const cuts = [tlo, thi];
  for (const hc of [Math.abs(ym), Math.abs(ym) - Z_WINDOW * sy, Math.abs(ym) + Z_WINDOW * sy]) {
    if (hc > 0 && hc < R) {
      const tc = Math.acos(hc / R);
      for (const c of [-tc, tc]) if (c > tlo && c < thi) cuts.push(c);
    }
  }
  return cuts.sort((a, b) => a - b);
}

/** Adaptive bisection with 12-point Gauss-Legendre, comparing one panel with its two halves. */
function adaptive(f: (t: number) => number, a: number, b: number, rtol: number, atol: number): number {
  let total = 0;
  const stack: [number, number, number, number][] = [[a, b, gl12(f, a, b), 0]];
  while (stack.length) {
    const [lo, hi, whole, depth] = stack.pop()!;
    const mid = (lo + hi) / 2;
    const left = gl12(f, lo, mid);
    const right = gl12(f, mid, hi);
    const both = left + right;
    if (Math.abs(both - whole) <= Math.max(rtol * Math.abs(both), atol) || depth > 50) {
      total += both;
    } else {
      stack.push([lo, mid, left, depth + 1], [mid, hi, right, depth + 1]);
    }
  }
  return total;
}

/**
 * Collision probability as an integral over x of the Gaussian mass of each
 * chord of the disk (pc_strip in the Julia package): exact inner integral,
 * x = R sin t, the outer range windowed and split where the chord mass turns
 * on, adaptive quadrature on each piece.
 */
export function pcStrip(e: Encounter, rtol = 1e-12): number {
  const { xm, ym, sx, sy, R } = e;
  const g = (t: number) => {
    const x = R * Math.sin(t);
    const h = R * Math.cos(t);
    const z = (x - xm) / sx;
    return (Math.exp(-0.5 * z * z) / (Math.sqrt(2 * Math.PI) * sx)) * intervalMass((-h - ym) / sy, (h - ym) / sy) * h;
  };
  const cuts = outerCuts(e);
  if (cuts.length < 2) return 0;
  let rough = 0;
  for (let i = 0; i + 1 < cuts.length; i++) rough += adaptive(g, cuts[i], cuts[i + 1], 1e-6, 0);
  const atol = (rtol * Math.abs(rough)) / (4 * (cuts.length - 1));
  let total = 0;
  for (let i = 0; i + 1 < cuts.length; i++) total += adaptive(g, cuts[i], cuts[i + 1], rtol / 4, atol);
  return total;
}

// ---------------------------------------------------------------------- Chan

function logFactorial(n: number): number {
  if (n < 20) {
    let s = 0;
    for (let i = 2; i <= n; i++) s += Math.log(i);
    return s;
  }
  return n * Math.log(n) - n + 0.5 * Math.log(2 * Math.PI * n) + 1 / (12 * n) - 1 / (360 * n ** 3) + 1 / (1260 * n ** 5);
}

/**
 * Chan's series (Chan 1997; Alfano 2007, Eq. 3a): exp(-v/2) Σ_m (v/2)^m/m!
 * P(Poisson(u/2) > m), u = R²/(σxσy), v = xm²/σx² + ym²/σy². Approximate
 * except for σx = σy. Tails summed from the far end, as in the Julia package.
 */
export function pcChan(e: Encounter, terms?: number): number {
  const u = (e.R * e.R) / (e.sx * e.sy);
  const v = (e.xm / e.sx) ** 2 + (e.ym / e.sy) ** 2;
  const a = v / 2;
  const b = u / 2;
  const M = terms === undefined ? Math.ceil(a + 40 * Math.sqrt(a) + 60) : terms - 1;
  const logp = (j: number) => -b + j * Math.log(b) - logFactorial(j);
  const tail = new Float64Array(M + 1);
  let t = 0;
  let j = M + 1;
  let term = Math.exp(logp(j));
  while ((term > Number.EPSILON * t && term > 0) || j <= M + 1) {
    t += term;
    j += 1;
    term *= b / j;
    if (j > M + 10000) break;
  }
  tail[M] = t;
  for (let m = M - 1; m >= 0; m--) tail[m] = tail[m + 1] + Math.exp(logp(m + 1));
  let total = 0;
  for (let m = 0; m <= M; m++) {
    const logw = a === 0 ? (m === 0 ? 0 : -Infinity) : -a + m * Math.log(a) - logFactorial(m);
    total += Math.exp(logw) * tail[m];
  }
  return total;
}

// -------------------------------------------------------------------- Alfano

/** Alfano (2007), Eq. 5b: m = int(5R / min(σx, σy, miss)), within [10, 50]. */
export function alfanoTerms(e: Encounter): number {
  const [lo, hi] = MODEL_DATA.alfano_terms_bounds;
  const d = Math.min(e.sx, e.sy, Math.hypot(e.xm, e.ym));
  if (d === 0) return hi;
  return Math.min(hi, Math.max(lo, Math.floor(Math.min((5 * e.R) / d, 1e6))));
}

/** Alfano's error-function series (Alfano 2007, Eq. 5a), Simpson's rule on 2m uniform intervals in x. */
export function pcAlfano(e: Encounter, m = alfanoTerms(e)): number {
  const { xm, ym, sx, sy, R } = e;
  const n = 2 * m;
  const dx = (2 * R) / n;
  const c = 1 / (Math.sqrt(8 * Math.PI) * sx);
  const g = (x: number) => {
    const h = Math.sqrt(Math.max(R * R - x * x, 0));
    return (
      c *
      (erfNaive((ym + h) / (sy * Math.SQRT2)) + erfNaive((-ym + h) / (sy * Math.SQRT2))) *
      Math.exp(-((x - xm) ** 2) / (2 * sx * sx))
    );
  };
  let s = g(-R) + g(R);
  for (let i = 1; i < n; i++) s += (i % 2 === 1 ? 4 : 2) * g(-R + i * dx);
  return (s * dx) / 3;
}

// -------------------------------------------------------------------- Foster

/** Foster and Estes' polar integral (Alfano 2007, Eq. 2), midpoint rule with radius step R/12 and angle step 0.5°. */
export function pcFoster(e: Encounter, nr = MODEL_DATA.foster_steps.nr, dthetaDeg = MODEL_DATA.foster_steps.dtheta_deg): number {
  const { xm, ym, sx, sy, R } = e;
  const nt = Math.round(360 / dthetaDeg);
  const dr = R / nr;
  const dt = (2 * Math.PI) / nt;
  let s = 0;
  for (let j = 1; j <= nr; j++) {
    const r = (j - 0.5) * dr;
    let acc = 0;
    for (let k = 1; k <= nt; k++) {
      const th = (k - 0.5) * dt;
      acc += Math.exp(-0.5 * (((xm - r * Math.cos(th)) / sx) ** 2 + ((ym - r * Math.sin(th)) / sy) ** 2));
    }
    s += acc * r;
  }
  return (s * dr * dt) / (2 * Math.PI * sx * sy);
}

// --------------------------------------------------------------------- Serra

export interface SerraResult {
  pc: number;
  n: number;
  /** Terms the series needs to pass its largest term; the series is not run above SERRA_MAX_TERMS. */
  peak: number;
  ran: boolean;
}

export const SERRA_MAX_TERMS = 2_000_000;

/**
 * Serra et al.'s exact series (2016, Eqs. 26-28) in double precision, with a
 * running scale factor; stops once past the largest term when new terms no
 * longer change the sum, or when the upper truncation bound (Eq. 32) is
 * below 1e-15 of the sum. Not run when it would need more than
 * SERRA_MAX_TERMS terms.
 */
export function pcSerra(e: Encounter): SerraResult {
  const { xm, ym, sx, sy, R } = e;
  const p = 1 / (2 * sy * sy);
  const phi = 1 - (sy * sy) / (sx * sx);
  const wx = (xm * xm) / (4 * sx ** 4);
  const wy = (ym * ym) / (4 * sy ** 4);
  const logA0 = -Math.log(2 * sx * sy) - 0.5 * ((xm / sx) ** 2 + (ym / sy) ** 2);
  const R2 = R * R;
  const w = wx + wy;
  const q = 1 + phi / 2 + w / p;
  const peak = 2 * p * R2 * q + 10;
  if (peak > SERRA_MAX_TERMS) return { pc: NaN, n: 0, peak, ran: false };
  const A = p * (phi / 2 + 1) + w;
  const B = p * p * (phi * phi / 2 + 1) + 2 * p * phi * wx;
  const C = p ** 3 * (phi ** 3 / 2 + 1) + 3 * p * p * phi * phi * wx;
  let c0 = R2;
  let c1 = (R2 * R2 * A) / 2;
  let c2 = (R2 ** 3 * (A * A + B)) / 12;
  let c3 = (R2 ** 4 * (A ** 3 + 3 * A * B + 2 * C)) / 144;
  const k4 = -(R2 ** 4) * p ** 3 * phi * phi * wy;
  const k3a = R2 ** 3 * p ** 3 * phi * phi;
  const k3b = R2 ** 3 * p * p * phi * 2 * wy * (phi / 2 + 1);
  const k2a = R2 * R2 * p * p * phi * (phi / 2 + 1);
  const k2b = R2 * R2 * p * (phi * (2 * wy + 1.5 * p) + w);
  const k1a = R2 * p * (2 * phi + 1);
  const k1b = R2 * (p * (phi / 2 + 1) + w);
  let logscale = logA0;
  let s = 0;
  let k = 0;
  const logBound = (n: number) =>
    logA0 + p * (phi / 2 + w / p) * R2 + (n + 1) * Math.log(p * q * R2) - Math.log(p * q) - logFactorial(n + 1);
  for (;;) {
    s += c0;
    k += 1;
    if (k > peak && c0 <= Number.EPSILON * s) break;
    if (k % 64 === 0 && logBound(k) <= Math.log(1e-15) + logscale - p * R2 + Math.log(s)) break;
    const j = k - 1;
    const cnew =
      ((k4 * c0) / ((j + 2) * (j + 3) * (j + 4) * (j + 5)) +
        ((k3a * (j + 2.5) + k3b) * c1) / ((j + 3) * (j + 4) * (j + 5)) -
        ((k2a * (2 * j + 5) + k2b) * c2) / ((j + 4) * (j + 5)) +
        ((k1a * (j + 3) + k1b) * c3) / (j + 5)) /
      (j + 4);
    c0 = c1;
    c1 = c2;
    c2 = c3;
    c3 = cnew;
    const big = Math.max(Math.abs(s), Math.abs(c0), Math.abs(c1), Math.abs(c2), Math.abs(c3));
    if (big > 1e250) {
      s /= big;
      c0 /= big;
      c1 /= big;
      c2 /= big;
      c3 /= big;
      logscale += Math.log(big);
    }
    if (k > 4 * SERRA_MAX_TERMS) throw new Error('Serra series did not converge');
  }
  return { pc: Math.exp(logscale - p * R2) * s, n: k, peak, ran: true };
}

// ----------------------------------------------------------------- dilution

/**
 * Largest probability over covariance scale k (covariance × k²), as max_pc in
 * the Julia package. Null when the miss distance is inside the hard-body
 * radius (the probability then tends to 1 as k → 0) or the maximum is at the
 * edge of [kmin, kmax].
 */
export function maxPc(e: Encounter, kmin = 1e-3, kmax = 1e3): { k: number; pc: number } | null {
  if (!(Math.hypot(e.xm, e.ym) > e.R)) return null;
  const f = (lk: number) => pcStrip(scaled(e, Math.exp(lk)));
  const n = 121;
  const lo = Math.log(kmin);
  const hi = Math.log(kmax);
  const grid = Array.from({ length: n }, (_, i) => lo + ((hi - lo) * i) / (n - 1));
  const vals = grid.map(f);
  let i = 0;
  for (let j = 1; j < n; j++) if (vals[j] > vals[i]) i = j;
  if (i === 0 || i === n - 1) return null;
  let a = grid[i - 1];
  let b = grid[i + 1];
  const g = (Math.sqrt(5) - 1) / 2;
  let c = b - g * (b - a);
  let d = a + g * (b - a);
  let fc = f(c);
  let fd = f(d);
  while (b - a > 1e-10) {
    if (fc > fd) {
      b = d;
      d = c;
      fd = fc;
      c = b - g * (b - a);
      fc = f(c);
    } else {
      a = c;
      c = d;
      fc = fd;
      d = a + g * (b - a);
      fd = f(d);
    }
  }
  const lk = (a + b) / 2;
  return { k: Math.exp(lk), pc: f(lk) };
}

/** Small-object approximation of the maximum: k² = v/2, P = R²/(e σx σy v). */
export function maxPcSmallObject(e: Encounter): { k: number; pc: number } | null {
  const v = (e.xm / e.sx) ** 2 + (e.ym / e.sy) ** 2;
  if (!(v > 0)) return null;
  return { k: Math.sqrt(v / 2), pc: (e.R * e.R) / (Math.E * e.sx * e.sy * v) };
}
