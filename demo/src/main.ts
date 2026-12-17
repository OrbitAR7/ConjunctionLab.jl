import { MODEL_DATA } from './model/data';
import {
  SERRA_MAX_TERMS,
  encounter,
  maxPc,
  pcAlfano,
  pcChan,
  pcFoster,
  pcSerra,
  pcStrip,
  scaled,
  type Encounter,
} from './model/methods';
import { monteCarlo, type MonteCarlo } from './model/stats';
import { DilutionChart } from './ui/dilution';
import { length, pct, prob, sci, sciSpoken } from './ui/format';
import { drawPlane } from './ui/plane';

const $ = <T extends HTMLElement>(sel: string) => {
  const e = document.querySelector<T>(sel);
  if (!e) throw new Error(`missing ${sel}`);
  return e;
};

type Key = 'miss' | 'angle' | 'sigma' | 'aspect' | 'radius' | 'scale';

interface SliderSpec {
  key: Key;
  title: string;
  help: string;
  low: number;
  high: number;
  log: boolean;
  format: (v: number) => string;
}

const SLIDERS: SliderSpec[] = [
  { key: 'miss', title: 'Miss distance', help: 'Distance between the predicted positions at closest approach, in the encounter plane.', low: 0.1, high: 50000, log: true, format: length },
  { key: 'angle', title: 'Miss direction', help: 'Angle of the miss vector from the long axis of the uncertainty ellipse.', low: 0, high: 90, log: false, format: (v) => `${v.toFixed(1)}°` },
  { key: 'sigma', title: 'Uncertainty, long axis (1σ)', help: 'Standard deviation of the relative position along the long axis of the combined covariance.', low: 0.5, high: 20000, log: true, format: length },
  { key: 'aspect', title: 'Aspect ratio', help: 'Long-axis over short-axis standard deviation. Orbit uncertainty is usually much larger along the track.', low: 1, high: 10000, log: true, format: (v) => Number(v.toPrecision(3)).toString() },
  { key: 'radius', title: 'Hard-body radius', help: 'Sum of the two objects’ radii.', low: 0.5, high: 100, log: true, format: length },
  { key: 'scale', title: 'Covariance scale k', help: 'Multiplies both standard deviations (the covariance by k²), to see how the probability depends on the size of the uncertainty.', low: 0.01, high: 100, log: true, format: (v) => Number(v.toPrecision(3)).toString() },
];

const STEPS = 400;
const DEFAULTS: Record<Key, number> = { miss: 150, angle: 30, sigma: 200, aspect: 4, radius: 10, scale: 1 };

const state = {
  values: { ...DEFAULTS },
  preset: -1,
  mc: null as MonteCarlo | null,
  scheduled: false,
};

// ------------------------------------------------------------------ controls

const inputs = new Map<Key, { input: HTMLInputElement; out: HTMLOutputElement; spec: SliderSpec }>();

const toPos = (s: SliderSpec, v: number) =>
  Math.round(
    (s.log ? Math.log(v / s.low) / Math.log(s.high / s.low) : (v - s.low) / (s.high - s.low)) * STEPS,
  );
const fromPos = (s: SliderSpec, p: number) =>
  s.log ? s.low * Math.exp((p / STEPS) * Math.log(s.high / s.low)) : s.low + (p / STEPS) * (s.high - s.low);

function buildSlider(s: SliderSpec): HTMLElement {
  const id = `in-${s.key}`;
  const wrap = document.createElement('div');
  wrap.className = 'slider';
  const head = document.createElement('div');
  head.className = 'slider-head';
  const label = document.createElement('label');
  label.htmlFor = id;
  label.textContent = s.title;
  const out = document.createElement('output');
  out.htmlFor.add(id);
  head.append(label, out);
  const input = document.createElement('input');
  input.type = 'range';
  input.id = id;
  input.min = '0';
  input.max = String(STEPS);
  input.step = '1';
  const help = document.createElement('p');
  help.className = 'help';
  help.id = `${id}-help`;
  help.textContent = s.help;
  input.setAttribute('aria-describedby', help.id);
  const ends = document.createElement('div');
  ends.className = 'ends';
  ends.setAttribute('aria-hidden', 'true');
  const lo = document.createElement('span');
  lo.textContent = s.format(s.low);
  const hi = document.createElement('span');
  hi.textContent = s.format(s.high);
  ends.append(lo, hi);
  input.addEventListener('input', () => {
    state.values[s.key] = fromPos(s, Number(input.value));
    state.preset = -1;
    $<HTMLSelectElement>('#preset').value = '-1';
    sync();
    schedule();
  });
  wrap.append(head, input, ends, help);
  inputs.set(s.key, { input, out, spec: s });
  return wrap;
}

function sync(): void {
  for (const { input, out, spec } of inputs.values()) {
    const v = state.values[spec.key];
    input.value = String(Math.max(0, Math.min(STEPS, toPos(spec, v))));
    out.textContent = spec.format(v);
    input.setAttribute('aria-valuetext', spec.format(v));
  }
}

function initControls(): void {
  const box = $('#sliders');
  for (const s of SLIDERS) box.append(buildSlider(s));
  const sel = $<HTMLSelectElement>('#preset');
  const custom = document.createElement('option');
  custom.value = '-1';
  custom.textContent = 'Custom';
  sel.append(custom);
  MODEL_DATA.published_cases.forEach((c, i) => {
    const o = document.createElement('option');
    o.value = String(i);
    o.textContent = c.name;
    sel.append(o);
  });
  sel.addEventListener('change', () => {
    const i = Number(sel.value);
    state.preset = i;
    if (i >= 0) {
      const c = MODEL_DATA.published_cases[i];
      state.values = {
        miss: Math.hypot(c.xm, c.ym),
        angle: (Math.atan2(Math.abs(c.ym), Math.abs(c.xm)) * 180) / Math.PI,
        sigma: c.sx,
        aspect: c.sx / c.sy,
        radius: c.R,
        scale: 1,
      };
    }
    sync();
    schedule();
  });
  $('#reset').addEventListener('click', () => {
    state.values = { ...DEFAULTS };
    state.preset = -1;
    sel.value = '-1';
    sync();
    schedule();
  });
  $('#mc-run').addEventListener('click', () => {
    const n = Number($<HTMLSelectElement>('#mc-n').value);
    state.mc = monteCarlo(current(), n, 20261218 + Math.floor(Math.random() * 1e6));
    render();
  });
  sync();
}

/** The encounter as drawn and computed (covariance scaled by k²). */
function base(): Encounter {
  const v = state.values;
  const a = (v.angle * Math.PI) / 180;
  if (state.preset >= 0) {
    const c = MODEL_DATA.published_cases[state.preset];
    return encounter(Math.abs(c.xm), Math.abs(c.ym), c.sx, c.sy, c.R);
  }
  return encounter(v.miss * Math.cos(a), v.miss * Math.sin(a), v.sigma, v.sigma / v.aspect, v.radius);
}
const current = () => scaled(base(), state.values.scale);

// -------------------------------------------------------------------- output

const live = $('#live');
const chart = new DilutionChart($('#chart-dilution'), live);

function schedule(): void {
  state.mc = null;
  if (state.scheduled) return;
  state.scheduled = true;
  requestAnimationFrame(() => {
    state.scheduled = false;
    render();
  });
}

function row(table: HTMLTableSectionElement, cells: (string | Node)[], header = false): HTMLTableRowElement {
  const tr = table.insertRow();
  cells.forEach((c, i) => {
    const cell = i === 0 ? document.createElement('th') : tr.insertCell();
    if (i === 0) {
      (cell as HTMLTableCellElement).scope = 'row';
      tr.append(cell);
    }
    if (typeof c === 'string') cell.textContent = c;
    else cell.append(c);
    if (header) cell.classList.add('ref');
  });
  return tr;
}

function note(text: string): HTMLSpanElement {
  const s = document.createElement('span');
  s.className = 'cell-note';
  s.textContent = text;
  return s;
}

function render(): void {
  const e = current();
  const ref = pcStrip(e);
  const serra = pcSerra(e);
  const methods: [string, number, string][] = [
    ['Serra et al. (2016)', serra.pc, serra.ran ? `${serra.n.toLocaleString('en-US')} terms` : `not run: needs about ${sci(serra.peak, 2)} terms (limit ${SERRA_MAX_TERMS.toLocaleString('en-US')})`],
    ['Foster and Estes (1992)', pcFoster(e), 'polar grid, R/12 and 0.5°'],
    ['Chan (1997)', pcChan(e), 'equal-area circle'],
    ['Alfano (2005)', pcAlfano(e), 'erf across chords, Simpson along the disk'],
  ];

  // methods table
  const table = $<HTMLTableElement>('#methods');
  const caption = table.querySelector('caption');
  table.replaceChildren();
  if (caption) table.append(caption);
  const head = table.createTHead().insertRow();
  for (const t of ['Method', 'Probability', 'Difference']) {
    const th = document.createElement('th');
    th.scope = 'col';
    th.textContent = t;
    head.append(th);
  }
  const body = table.createTBody();
  row(body, ['Reference (adaptive quadrature)', prob(ref, 6), '–'], true);
  for (const [name, p, how] of methods) {
    const nameCell = document.createElement('span');
    nameCell.append(name, note(how));
    const diff = Number.isFinite(p) ? (ref > 0 ? pct(p / ref - 1) : p === 0 ? '0' : '–') : '–';
    row(body, [nameCell, Number.isFinite(p) ? prob(p, 4) : '–', diff]);
  }
  if (state.preset >= 0) {
    const c = MODEL_DATA.published_cases[state.preset];
    const pub = c.published;
    const label = document.createElement('span');
    label.append(`Published (${pub.table.replace('Serra et al. (2016), ', 'Serra et al. 2016, ')})`);
    if ('reference' in pub) {
      label.append(note(`reference ${prob(pub.reference)}, Chan ${prob(pub.chan)}, Alfano ${prob(pub.alfano)}`));
      row(body, [label, prob(pub.reference), ref > 0 ? pct(pub.reference / ref - 1) : '–']);
    } else {
      label.append(note(`series ${prob(pub.series, 5)}; Monte Carlo reference (Alfano 2009) ${prob(pub.monte_carlo, 5)}`));
      row(body, [label, prob(pub.series, 5), ref > 0 ? pct(pub.series / ref - 1) : '–']);
    }
  }

  // dilution
  const ks = Array.from({ length: 81 }, (_, i) => 10 ** (-2 + (4 * i) / 80));
  const b = base();
  const curve = ks.map((k) => pcStrip(scaled(b, k)));
  const m = maxPc(b);
  chart.render({ k: ks, pc: curve, current: state.values.scale, max: m });
  const inDilution = m !== null && state.values.scale > m.k;
  $('#dilution-note').textContent = m
    ? `The largest probability over covariance scale is ${prob(m.pc)} at k = ${Number(m.k.toPrecision(3))}. ` +
      (inDilution
        ? 'The current setting is in the dilution region: shrinking the uncertainty would raise the probability.'
        : 'The current setting is below that scale: growing the uncertainty would raise the probability, up to the maximum.')
    : Math.hypot(b.xm, b.ym) <= b.R
      ? 'The predicted miss is inside the hard-body radius, so the probability rises towards 1 as the uncertainty shrinks; there is no dilution maximum.'
      : 'The probability is largest at the edge of the range of scales shown.';

  // summary
  $('#summary').textContent =
    `Collision probability ${prob(ref)}` +
    (m ? `; at most ${prob(m.pc)} over covariance scale (k = ${Number(m.k.toPrecision(3))})` : '') +
    (inDilution ? '. This setting is in the dilution region.' : '.');
  live.textContent = '';

  // encounter plane
  drawPlane($<SVGSVGElement & HTMLElement>('#plane'), e, state.mc?.points ?? []);
  $('#plane-desc').textContent =
    `Hard-body circle of radius ${length(e.R)} at the origin; ellipses at 1, 2 and 3 standard deviations ` +
    `(${length(e.sx)} by ${length(e.sy)}) around the predicted relative position, ${length(Math.hypot(e.xm, e.ym))} away. ` +
    `Axes along the principal directions of the uncertainty.`;

  // Monte Carlo
  const mc = state.mc;
  const res = $('#mc-result');
  if (!mc) {
    res.textContent = 'No samples drawn for this setting yet.';
  } else {
    const est = mc.hits / mc.n;
    const covers = mc.lower <= ref && ref <= mc.upper;
    res.textContent =
      `${mc.hits.toLocaleString('en-US')} hits in ${mc.n.toLocaleString('en-US')} samples: estimate ${prob(est)}, ` +
      `95% interval ${prob(mc.lower, 3)} to ${prob(mc.upper, 3)}. ` +
      (covers ? 'The interval contains the reference value.' : 'The interval does not contain the reference value (expected in about 1 run in 20).') +
      (mc.hits === 0 ? ` With no hits, Monte Carlo can only say the probability is below ${prob(mc.upper, 2)}.` : '');
    live.textContent = `Monte Carlo estimate ${sciSpoken(est)}, interval ${sciSpoken(mc.lower, 3)} to ${sciSpoken(mc.upper, 3)}.`;
  }
}

$('#provenance').textContent = `Data exported from commit ${MODEL_DATA.commit.replace(' +uncommitted changes', '')}.`;
initControls();
render();
