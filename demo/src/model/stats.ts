// Monte Carlo in the encounter plane and the Clopper-Pearson interval.

import type { Encounter } from './methods';

/** Small seeded generator (xoshiro128**, Blackman and Vigna 2018) for repeatable samples. */
export function rng(seed: number): () => number {
  let a = seed >>> 0 || 1;
  let b = 0x9e3779b9;
  let c = 0x243f6a88;
  let d = 0xb7e15162;
  const next = () => {
    const r = Math.imul(rotl(Math.imul(b, 5), 7), 9);
    const t = b << 9;
    c ^= a;
    d ^= b;
    b ^= c;
    a ^= d;
    c ^= t;
    d = rotl(d, 11);
    return (r >>> 0) / 4294967296;
  };
  for (let i = 0; i < 16; i++) next();
  return next;
}

const rotl = (x: number, k: number) => (x << k) | (x >>> (32 - k));

/** Standard normal pairs by the Box-Muller transform. */
export function normals(u: () => number): () => [number, number] {
  return () => {
    const r = Math.sqrt(-2 * Math.log(1 - u()));
    const t = 2 * Math.PI * u();
    return [r * Math.cos(t), r * Math.sin(t)];
  };
}

export interface MonteCarlo {
  n: number;
  hits: number;
  /** A sample of the drawn points, for display. */
  points: [number, number][];
  lower: number;
  upper: number;
}

/** One point of a running estimate: samples so far, estimate and 95% Clopper-Pearson interval. */
export interface Checkpoint {
  n: number;
  hits: number;
  estimate: number;
  lower: number;
  upper: number;
}

/**
 * Monte Carlo in the encounter plane, run in steps so that a page can draw it
 * as it goes: relative positions from N((xm, ym), diag(σx², σy²)), counted when
 * inside the hard-body disk. Checkpoints are kept on a logarithmic grid of
 * sample counts.
 */
export class MonteCarloRun {
  readonly target: number;
  n = 0;
  hits = 0;
  readonly checkpoints: Checkpoint[] = [];
  private readonly z: () => [number, number];
  private nextCheck = 10;

  constructor(
    private readonly e: Encounter,
    target: number,
    seed: number,
  ) {
    this.target = target;
    this.z = normals(rng(seed));
  }

  get done(): boolean {
    return this.n >= this.target;
  }

  /** Draw up to `count` more samples; returns them with a hit flag each. */
  step(count: number): { x: number; y: number; hit: boolean }[] {
    const out: { x: number; y: number; hit: boolean }[] = [];
    const R2 = this.e.R * this.e.R;
    const end = Math.min(this.target, this.n + count);
    while (this.n < end) {
      const [a, b] = this.z();
      const x = this.e.xm + this.e.sx * a;
      const y = this.e.ym + this.e.sy * b;
      const hit = x * x + y * y <= R2;
      if (hit) this.hits++;
      this.n++;
      out.push({ x, y, hit });
      if (this.n >= this.nextCheck || this.n === this.target) {
        this.checkpoints.push(this.checkpoint());
        this.nextCheck = Math.ceil(this.nextCheck * 1.25);
      }
    }
    return out;
  }

  checkpoint(): Checkpoint {
    const [lower, upper] = clopperPearson(this.hits, this.n);
    return { n: this.n, hits: this.hits, estimate: this.hits / this.n, lower, upper };
  }
}

/** Draw n relative positions and count those inside the hard-body disk, in one go. */
export function monteCarlo(e: Encounter, n: number, seed: number, keep = 1500): MonteCarlo {
  const run = new MonteCarloRun(e, n, seed);
  const pts = run.step(n);
  const [lower, upper] = clopperPearson(run.hits, n);
  return { n, hits: run.hits, points: pts.slice(0, keep).map((p) => [p.x, p.y]), lower, upper };
}

// ------------------------------------------------- incomplete beta and quantiles

function logGamma(x: number): number {
  // Shift up to x >= 10, then Stirling's series to 1/x^7.
  let shift = 0;
  while (x < 10) {
    shift -= Math.log(x);
    x += 1;
  }
  const x2 = x * x;
  return (
    shift + (x - 0.5) * Math.log(x) - x + 0.5 * Math.log(2 * Math.PI) +
    1 / (12 * x) - 1 / (360 * x * x2) + 1 / (1260 * x * x2 * x2) - 1 / (1680 * x * x2 * x2 * x2)
  );
}

/** Continued fraction for the incomplete beta function (DLMF 8.17.22), modified Lentz. */
function betaFraction(a: number, b: number, x: number): number {
  const tiny = 1e-300;
  let c = 1;
  let d = 1 - ((a + b) * x) / (a + 1);
  d = Math.abs(d) < tiny ? tiny : d;
  d = 1 / d;
  let f = d;
  for (let m = 1; m < 10000; m++) {
    const m2 = 2 * m;
    let num = (m * (b - m) * x) / ((a + m2 - 1) * (a + m2));
    d = 1 + num * d;
    d = Math.abs(d) < tiny ? tiny : d;
    c = 1 + num / c;
    c = Math.abs(c) < tiny ? tiny : c;
    d = 1 / d;
    f *= d * c;
    num = (-(a + m) * (a + b + m) * x) / ((a + m2) * (a + m2 + 1));
    d = 1 + num * d;
    d = Math.abs(d) < tiny ? tiny : d;
    c = 1 + num / c;
    c = Math.abs(c) < tiny ? tiny : c;
    d = 1 / d;
    const delta = d * c;
    f *= delta;
    if (Math.abs(delta - 1) < 1e-15) break;
  }
  return f;
}

/** Regularised incomplete beta function I_x(a, b). */
export function betaInc(x: number, a: number, b: number): number {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const lfront = a * Math.log(x) + b * Math.log1p(-x) - (logGamma(a) + logGamma(b) - logGamma(a + b));
  if (x < (a + 1) / (a + b + 2)) return (Math.exp(lfront) * betaFraction(a, b, x)) / a;
  return 1 - (Math.exp(lfront) * betaFraction(b, a, 1 - x)) / b;
}

/** Quantile of Beta(a, b) by bisection on I_x(a, b) (in log x for small quantiles). */
export function betaQuantile(p: number, a: number, b: number): number {
  let lo = -745;
  let hi = 0;
  for (let i = 0; i < 200; i++) {
    const mid = (lo + hi) / 2;
    if (betaInc(Math.exp(mid), a, b) < p) lo = mid;
    else hi = mid;
  }
  return Math.exp((lo + hi) / 2);
}

/** Clopper-Pearson interval for k successes in n trials. */
export function clopperPearson(k: number, n: number, alpha = 0.05): [number, number] {
  const lower = k === 0 ? 0 : betaQuantile(alpha / 2, k, n - k + 1);
  const upper = k === n ? 1 : betaQuantile(1 - alpha / 2, k + 1, n - k);
  return [lower, upper];
}
