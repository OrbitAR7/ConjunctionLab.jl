// The demo's methods against values from the Julia package
// (scripts/export_demo.jl). Tolerances:
// - reference (adaptive strip integral): 1e-10 relative; both sides run at 1e-12;
// - Serra's series: 1e-10 relative where both ran (rounding in the recurrence);
// - Chan's series and Foster's sum: 1e-12 relative (same finite formulas);
// - Alfano's series: 1e-12 relative plus 1e-18 absolute (its error functions
//   cancel for large miss distances, so tiny values are noise in both);
// - Clopper-Pearson bounds: 1e-9 relative;
// - dilution curves: 1e-10 relative, with 1e-300 absolute for subnormal values;
// - maximum over covariance scale: 1e-6 relative in k, 1e-10 in probability.
import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { clopperPearson } from '../src/model/stats';
import {
  alfanoTerms,
  maxPc,
  maxPcSmallObject,
  pcAlfano,
  pcChan,
  pcFoster,
  pcSerra,
  pcStrip,
  scaled,
  type Encounter,
} from '../src/model/methods';

interface Case {
  xm: number;
  ym: number;
  sx: number;
  sy: number;
  R: number;
}
interface MethodRow {
  case: Case;
  strip: number;
  reference2d: number;
  serra: number | null;
  serra_terms: number | null;
  chan: number;
  alfano: number;
  alfano_m: number;
  foster: number;
}
const golden = JSON.parse(readFileSync(new URL('./fixtures/golden.json', import.meta.url), 'utf8')) as {
  methods: MethodRow[];
  dilution: { case: Case; k: number[]; pc: number[]; max: { k: number; pc: number }; max_small: { k: number; pc: number } }[];
  clopper_pearson: { k: number; n: number; lower: number; upper: number }[];
};

const rel = (a: number, b: number) => (b === 0 ? Math.abs(a) : Math.abs(a - b) / Math.abs(b));
const label = (c: Case) => `xm=${c.xm.toPrecision(4)} ym=${c.ym.toPrecision(4)} sx=${c.sx} sy=${c.sy} R=${c.R}`;
const enc = (c: Case): Encounter => ({ ...c });

describe('methods against the Julia package', () => {
  it.each(golden.methods.map((m) => [label(m.case), m] as const))('%s', (_l, m) => {
    const e = enc(m.case);
    expect(rel(pcStrip(e), m.strip)).toBeLessThan(1e-10);
    // the two Julia references agree, so the comparison above is with a checked value
    expect(rel(m.reference2d, m.strip)).toBeLessThan(1e-10);
    expect(rel(pcChan(e), m.chan)).toBeLessThan(1e-12);
    expect(rel(pcFoster(e), m.foster)).toBeLessThan(1e-12);
    expect(alfanoTerms(e)).toBe(m.alfano_m);
    expect(Math.abs(pcAlfano(e) - m.alfano)).toBeLessThanOrEqual(1e-12 * Math.abs(m.alfano) + 1e-18);
    const s = pcSerra(e);
    expect(s.ran).toBe(m.serra !== null);
    if (m.serra !== null) expect(rel(s.pc, m.serra)).toBeLessThan(1e-10);
  });
});

describe('dilution', () => {
  it.each(golden.dilution.map((d) => [label(d.case), d] as const))('%s', (_l, d) => {
    const e = enc(d.case);
    // values below 1e-300 are subnormal in double precision and compared in absolute terms
    d.k.forEach((k, i) => expect(Math.abs(pcStrip(scaled(e, k)) - d.pc[i])).toBeLessThanOrEqual(1e-10 * d.pc[i] + 1e-300));
    const m = maxPc(e)!;
    expect(rel(m.k, d.max.k)).toBeLessThan(1e-6);
    expect(rel(m.pc, d.max.pc)).toBeLessThan(1e-10);
    const s = maxPcSmallObject(e)!;
    expect(rel(s.k, d.max_small.k)).toBeLessThan(1e-14);
    expect(rel(s.pc, d.max_small.pc)).toBeLessThan(1e-14);
  });
});

describe('Clopper-Pearson', () => {
  it.each(golden.clopper_pearson.map((c) => [`${c.k} of ${c.n}`, c] as const))('%s', (_l, c) => {
    const [lo, hi] = clopperPearson(c.k, c.n);
    expect(rel(lo, c.lower)).toBeLessThan(1e-9);
    expect(rel(hi, c.upper)).toBeLessThan(1e-9);
  });
});
