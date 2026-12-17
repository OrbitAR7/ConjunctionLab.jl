// Error function and normal distribution helpers.
//
// erf for |x| <= 2 from its series with positive terms,
//   erf(x) = (2/√π) e^{-x²} Σ_n 2^n x^{2n+1} / (1·3·…·(2n+1))   (DLMF 7.6.2),
// and erfc for x > 2 from its continued fraction,
//   erfc(x) = (e^{-x²}/√π) / (x + (1/2)/(x + 1/(x + (3/2)/(x + …))))   (DLMF 7.9.2),
// evaluated from the back with a fixed depth. Both give about 1e-16 relative
// accuracy in the ranges where they are used.

import { MODEL_DATA } from './data';

const SQRT_PI = Math.sqrt(Math.PI);
const SQRT2 = Math.SQRT2;

function erfSeries(x: number): number {
  const x2 = x * x;
  let term = x;
  let sum = x;
  for (let n = 1; n < 200; n++) {
    term *= (2 * x2) / (2 * n + 1);
    sum += term;
    if (term < 1e-17 * sum) break;
  }
  return ((2 / SQRT_PI) * Math.exp(-x2) * sum);
}

function erfcFraction(x: number): number {
  // Depth 120 converges to double precision for x >= 2.
  let f = x;
  for (let n = 120; n >= 1; n--) f = x + n / 2 / f;
  return Math.exp(-x * x) / SQRT_PI / f;
}

/** Complementary error function, accurate in relative terms in both tails. */
export function erfc(x: number): number {
  if (Number.isNaN(x)) return NaN;
  if (x > 2) return x > 27 ? 0 : erfcFraction(x);
  if (x >= -2) return 1 - (x >= 0 ? erfSeries(x) : -erfSeries(-x));
  return 2 - (x < -27 ? 0 : erfcFraction(-x));
}

/** Error function. */
export function erf(x: number): number {
  if (Math.abs(x) <= 2) return x >= 0 ? erfSeries(x) : -erfSeries(-x);
  return x > 0 ? 1 - erfcFraction(x) : erfcFraction(-x) - 1;
}

/** Standard normal distribution function Φ(z). */
export const normCdf = (z: number) => 0.5 * erfc(-z / SQRT2);
/** Upper tail 1 - Φ(z). */
export const normCcdf = (z: number) => 0.5 * erfc(z / SQRT2);

/** erf written as 2Φ(√2 z) - 1, as the Julia package's erf_naive (for Alfano's method). */
export const erfNaive = (z: number) => 2 * normCdf(SQRT2 * z) - 1;

const GL = MODEL_DATA.gauss_legendre_12;

/**
 * P(a <= Z <= b) for a standard normal Z without cancellation: intervals
 * narrower than 1 by 12-point Gauss-Legendre on the density, wider ones as a
 * difference of distribution functions in the tail that keeps both small.
 * Same rule as interval_mass in the Julia package.
 */
export function intervalMass(a: number, b: number): number {
  if (!(a <= b)) return 0;
  if (b - a < 1) {
    const m = (a + b) / 2;
    const w = (b - a) / 2;
    let s = 0;
    for (let i = 0; i < GL.nodes.length; i++) {
      const z = m + w * GL.nodes[i];
      s += GL.weights[i] * Math.exp(-0.5 * z * z);
    }
    return (w * s) / Math.sqrt(2 * Math.PI);
  }
  if (a >= 0) return normCcdf(a) - normCcdf(b);
  if (b <= 0) return normCdf(b) - normCdf(a);
  return 1 - normCdf(a) - normCcdf(b);
}

/** 12-point Gauss-Legendre on [a, b]. */
export function gl12(f: (x: number) => number, a: number, b: number): number {
  const m = (a + b) / 2;
  const w = (b - a) / 2;
  let s = 0;
  for (let i = 0; i < GL.nodes.length; i++) s += GL.weights[i] * f(m + w * GL.nodes[i]);
  return w * s;
}
