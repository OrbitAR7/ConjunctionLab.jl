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
  { key: 'sigma', title: 'Uncertainty (1σ, long axis)', help: 'Standard deviation of the relative position along the long axis of the combined covariance.', low: 0.5, high: 20000, log: true, format: length },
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
  // The explanation is read out with the slider and shown on hover; the rail stays compact.
  const help = document.createElement('span');
  help.className = 'sr-only';
  help.id = `${id}-help`;
  help.textContent = s.help;
  input.setAttribute('aria-describedby', help.id);
  label.title = s.help;
  input.addEventListener('input', () => {
    state.values[s.key] = fromPos(s, Number(input.value));
    state.preset = -1;
    $<HTMLSelectElement>('#preset').value = '-1';
    sync();
    schedule();
  });
  wrap.append(head, input, help);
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

function render(): void {
  const e = current();
  const ref = pcStrip(e);
  const serra = pcSerra(e);
  const methods: [string, number, string][] = [
    ['Serra 2016', serra.pc, serra.ran ? `${serra.n.toLocaleString('en-US')} terms` : `Not run: needs about ${sci(serra.peak, 2)} terms (limit ${SERRA_MAX_TERMS.toLocaleString('en-US')}).`],
    ['Foster 1992', pcFoster(e), 'polar grid'],
    ['Chan 1997', pcChan(e), 'equal-area circle'],
    ['Alfano 2005', pcAlfano(e), 'erf + Simpson'],
  ];

  // headline
  const b = base();
  const ks = Array.from({ length: 81 }, (_, i) => 10 ** (-2 + (4 * i) / 80));
  const curve = ks.map((k) => pcStrip(scaled(b, k)));
  const m = maxPc(b);
  const inDilution = m !== null && state.values.scale > m.k;
  $('#pc').textContent = prob(ref, 4);
  const sub = $('#pc-sub');
  sub.textContent = m
    ? `Largest over covariance scale: ${prob(m.pc, 3)} at k = ${Number(m.k.toPrecision(3))}`
    : Math.hypot(b.xm, b.ym) <= b.R
      ? 'The predicted miss is inside the hard body.'
      : '';
  if (inDilution) {
    const t = document.createElement('span');
    t.className = 'tag';
    t.textContent = 'dilution region';
    sub.append(t);
  }

  // method errors as bars on a log scale, 1e-12 to 100%
  const list = $('#methods');
  list.replaceChildren(
    ...methods.map(([name, p, how]) => {
      const li = document.createElement('li');
      const n = document.createElement('span');
      n.className = 'name';
      n.textContent = name;
      const small = document.createElement('small');
      small.textContent = how;
      n.append(small);
      const v = document.createElement('span');
      v.className = 'val';
      v.textContent = Number.isFinite(p) ? prob(p, 4) : '–';
      const track = document.createElement('div');
      track.className = 'track';
      track.setAttribute('aria-hidden', 'true');
      const fill = document.createElement('div');
      fill.className = 'fill';
      const err = document.createElement('span');
      err.className = 'err';
      if (!Number.isFinite(p)) {
        err.textContent = how;
        small.textContent = '';
      } else if (ref > 0) {
        const r = Math.abs(p / ref - 1);
        const w = r === 0 ? 0 : Math.max(0, Math.min(1, (Math.log10(r) + 12) / 12));
        fill.style.width = `${(100 * w).toFixed(1)}%`;
        if (r >= 0.01) fill.classList.add('big-error');
        err.textContent =
          r < 1e-9
            ? `agrees to ${r === 0 ? 'double precision' : `${sci(r, 1)} relative`}`
            : `${p >= ref ? '+' : '−'}${pct(r)} from the reference`;
      } else {
        err.textContent = p === 0 ? 'matches (0)' : 'reference is 0';
      }
      track.append(fill);
      li.append(n, v, track, err);
      return li;
    }),
  );

  const pubLine = $('#published');
  pubLine.textContent = '';
  if (state.preset >= 0) {
    const c = MODEL_DATA.published_cases[state.preset];
    const pub = c.published;
    pubLine.textContent =
      'reference' in pub
        ? `Published (Serra et al. 2016, Table 3): reference ${prob(pub.reference)}, Chan ${prob(pub.chan)}, Alfano ${prob(pub.alfano)}.`
        : `Published (Serra et al. 2016, Table 5): series ${prob(pub.series, 5)}; Monte Carlo (Alfano 2009) ${prob(pub.monte_carlo, 5)}.`;
  }

  // dilution
  chart.render({ k: ks, pc: curve, current: state.values.scale, max: m });
  $('#dilution-note').textContent = m
    ? inDilution
      ? 'Beyond the maximum, more uncertainty gives a smaller probability: a low value there reflects poor knowledge, not safety.'
      : 'Below the maximum, more uncertainty would raise the probability.'
    : 'With the predicted miss inside the hard body, the probability rises towards 1 as the uncertainty shrinks.';
  live.textContent = '';

  // encounter plane
  drawPlane($<SVGSVGElement & HTMLElement>('#plane'), e, state.mc?.points ?? []);
  $('#plane-desc').textContent =
    `Hard body (${length(e.R)} radius) at the origin; 1, 2 and 3σ ellipses (${length(e.sx)} by ${length(e.sy)}) ` +
    `around the predicted relative position, ${length(Math.hypot(e.xm, e.ym))} away.`;

  // Monte Carlo
  const mc = state.mc;
  const res = $('#mc-result');
  res.replaceChildren();
  if (mc) {
    const est = mc.hits / mc.n;
    const covers = mc.lower <= ref && ref <= mc.upper;
    const hits = document.createElement('b');
    hits.textContent = mc.hits.toLocaleString('en-US');
    const val = document.createElement('b');
    val.textContent = prob(est, 3);
    res.append(
      hits,
      ` hits: `,
      val,
      ` (95%: ${prob(mc.lower, 3)} to ${prob(mc.upper, 3)}). `,
      mc.hits === 0
        ? 'No hits, so only an upper bound.'
        : covers
          ? 'Contains the reference.'
          : 'Misses the reference (expected 1 run in 20).',
    );
    live.textContent = `Monte Carlo estimate ${sciSpoken(est)}, interval ${sciSpoken(mc.lower, 3)} to ${sciSpoken(mc.upper, 3)}.`;
  }
}

$('#provenance').textContent = `Data from commit ${MODEL_DATA.commit.replace(' +uncommitted changes', '')}.`;
initControls();
render();
