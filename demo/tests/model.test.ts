import { describe, expect, it } from 'vitest';
import { encounter, pcChan, pcSerra, pcStrip } from '../src/model/methods';
import { erf, erfc, intervalMass } from '../src/model/normal';
import { monteCarlo } from '../src/model/stats';

describe('error function', () => {
  // Reference values: DLMF Table 7.3.1 style values, erf(1) and erfc at large arguments.
  it('matches known values', () => {
    expect(erf(1)).toBeCloseTo(0.8427007929497149, 15);
    expect(erf(-0.5)).toBeCloseTo(-0.5204998778130465, 15);
    expect(erfc(3) / 2.209049699858544e-5 - 1).toBeLessThan(1e-13);
    expect(Math.abs(erfc(5) / 1.5374597944280349e-12 - 1)).toBeLessThan(1e-13);
    expect(Math.abs(erfc(-2.5) - (2 - erfc(2.5)))).toBeLessThan(1e-16);
  });
  it('joins its two branches smoothly at 2', () => {
    const below = erfc(2 - 1e-12);
    const above = erfc(2 + 1e-12);
    expect(Math.abs(below - above) / above).toBeLessThan(1e-10);
  });
  it('adds normal interval masses consistently', () => {
    for (const a of [-8, -1.3, 0, 2.2]) {
      expect(Math.abs(intervalMass(a, a + 0.4) + intervalMass(a + 0.4, a + 2) - intervalMass(a, a + 2))).toBeLessThan(
        1e-13 * intervalMass(a, a + 2),
      );
    }
  });
});

describe('closed forms and Monte Carlo', () => {
  it('reproduces the centred isotropic case 1 - exp(-R²/2σ²)', () => {
    for (const [s, R] of [[1, 0.5], [3, 2], [0.2, 0.05]]) {
      const exact = -Math.expm1(-(R * R) / (2 * s * s));
      const e = encounter(0, 0, s, s, R);
      expect(Math.abs(pcStrip(e) / exact - 1)).toBeLessThan(1e-12);
      expect(Math.abs(pcSerra(e).pc / exact - 1)).toBeLessThan(1e-12);
      expect(Math.abs(pcChan(e) / exact - 1)).toBeLessThan(1e-12);
    }
  });
  it('orders the axes so that sx >= sy', () => {
    const e = encounter(1, 2, 1, 3, 0.5);
    expect([e.sx, e.sy, e.xm, e.ym]).toEqual([3, 1, 2, 1]);
  });
  it('gives a Clopper-Pearson interval that contains the exact value for a fixed seed', () => {
    const e = encounter(150 * Math.cos(Math.PI / 6), 150 * Math.sin(Math.PI / 6), 200, 50, 10);
    const mc = monteCarlo(e, 200000, 12345);
    const p = pcStrip(e);
    expect(mc.lower).toBeLessThanOrEqual(p);
    expect(mc.upper).toBeGreaterThanOrEqual(p);
    expect(mc.points.length).toBe(1500);
  });
});
