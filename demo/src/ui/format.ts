const SUP: Record<string, string> = {
  '-': '⁻',
  '0': '⁰',
  '1': '¹',
  '2': '²',
  '3': '³',
  '4': '⁴',
  '5': '⁵',
  '6': '⁶',
  '7': '⁷',
  '8': '⁸',
  '9': '⁹',
};

/** a × 10ⁿ with `digits` significant digits; plain decimals between 0.001 and 1000. */
export function sci(v: number, digits = 4): string {
  if (!Number.isFinite(v)) return '–';
  if (v === 0) return '0';
  const e = Math.floor(Math.log10(Math.abs(v)));
  if (e >= -3 && e < 3) return v.toPrecision(digits);
  let m = v / 10 ** e;
  let ee = e;
  if (Math.abs(Number(m.toPrecision(digits))) >= 10) {
    m /= 10;
    ee += 1;
  }
  const exp = String(ee).replace(/[-0-9]/g, (c) => SUP[c]);
  return `${m.toPrecision(digits)} × 10${exp}`;
}

/** Probabilities: scientific below 0.01, plain decimals above. */
export function prob(v: number, digits = 4): string {
  if (!Number.isFinite(v)) return '–';
  if (v === 0) return '0';
  if (v >= 0.01) return v.toPrecision(digits);
  const e = Math.floor(Math.log10(v));
  let m = v / 10 ** e;
  let ee = e;
  if (Number(m.toPrecision(digits)) >= 10) {
    m /= 10;
    ee += 1;
  }
  return `${m.toPrecision(digits)} × 10${String(ee).replace(/[-0-9]/g, (c) => SUP[c])}`;
}

/** Plain-text version for screen readers ("1.38 times 10 to the minus 3"). */
export function sciSpoken(v: number, digits = 4): string {
  if (!Number.isFinite(v)) return 'not available';
  if (v === 0) return 'zero';
  const e = Math.floor(Math.log10(Math.abs(v)));
  if (e >= -3 && e < 3) return v.toPrecision(digits);
  return `${(v / 10 ** e).toPrecision(digits)} times 10 to the ${e < 0 ? 'minus ' : ''}${Math.abs(e)}`;
}

/** Lengths: m below 1000, km above. */
export function length(v: number): string {
  if (v >= 1000) return `${Number((v / 1000).toPrecision(3))} km`;
  if (v >= 1) return `${Number(v.toPrecision(3))} m`;
  return `${Number(v.toPrecision(2))} m`;
}

export const pct = (r: number) => (Math.abs(r) < 1e-4 ? `${sci(r * 100, 2)}%` : `${(r * 100).toFixed(r < 0.01 && r > -0.01 ? 3 : 2)}%`);
