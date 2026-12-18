// The three-dimensional picture behind the two-dimensional integral
// (after Alfano 2007, Fig. 1): the combined position uncertainty of the two
// objects is an ellipsoid around their predicted relative position; during a
// short encounter it slides along the relative velocity. The objects collide
// if the relative position passes through the collision tube, the cylinder of
// the combined radius R around the relative-velocity direction through the
// primary. The encounter plane, normal to the relative velocity, cuts the
// ellipsoid in exactly the ellipse of the 2D problem, and the tube in the
// hard-body disk.
//
// Drawn on a canvas with a hand-written orthographic projection: drag to turn
// the view. Axes: x and y in the encounter plane along the principal axes of
// the 2D covariance, z along the relative velocity. The spread along z does
// not change the probability in a short encounter, so it is drawn at an
// illustrative 2 times the long axis.

import type { Encounter } from '../model/methods';

type V3 = [number, number, number];

export class Scene3D {
  private readonly canvas: HTMLCanvasElement;
  private e: Encounter | null = null;
  private yaw = -0.95;
  private pitch = 0.5;
  private drag: { x: number; y: number; yaw: number; pitch: number } | null = null;
  private frame = 0;
  private readonly t0 = performance.now();
  private readonly still = matchMedia('(prefers-reduced-motion: reduce)').matches;
  private visible = false;

  constructor(private readonly host: HTMLElement) {
    this.canvas = document.createElement('canvas');
    this.canvas.setAttribute('role', 'img');
    this.canvas.setAttribute(
      'aria-label',
      'Three-dimensional view: the uncertainty ellipsoid of the relative position passes along the relative velocity through the encounter plane, which cuts it in the two-dimensional ellipse; the collision tube around the primary cuts the plane in the hard-body disk.',
    );
    this.canvas.tabIndex = 0;
    host.append(this.canvas);
    new ResizeObserver(() => this.draw()).observe(host);
    new IntersectionObserver((entries) => {
      this.visible = entries.some((x) => x.isIntersecting);
      if (this.visible) this.loop();
    }).observe(host);
    this.canvas.addEventListener('pointerdown', (ev) => {
      this.drag = { x: ev.clientX, y: ev.clientY, yaw: this.yaw, pitch: this.pitch };
      this.canvas.setPointerCapture(ev.pointerId);
    });
    this.canvas.addEventListener('pointermove', (ev) => {
      if (!this.drag) return;
      this.yaw = this.drag.yaw + (ev.clientX - this.drag.x) * 0.01;
      this.pitch = Math.max(-1.4, Math.min(1.4, this.drag.pitch + (ev.clientY - this.drag.y) * 0.01));
      this.draw();
    });
    this.canvas.addEventListener('pointerup', () => (this.drag = null));
    this.canvas.addEventListener('keydown', (ev) => {
      const step = 0.12;
      if (ev.key === 'ArrowLeft') this.yaw -= step;
      else if (ev.key === 'ArrowRight') this.yaw += step;
      else if (ev.key === 'ArrowUp') this.pitch = Math.min(1.4, this.pitch + step);
      else if (ev.key === 'ArrowDown') this.pitch = Math.max(-1.4, this.pitch - step);
      else return;
      ev.preventDefault();
      this.draw();
    });
  }

  render(e: Encounter): void {
    this.e = e;
    this.draw();
  }

  private loop(): void {
    cancelAnimationFrame(this.frame);
    if (!this.visible || this.still) return;
    this.draw();
    this.frame = requestAnimationFrame(() => this.loop());
  }

  private draw(): void {
    const e = this.e;
    if (!e) return;
    const W = Math.max(300, this.host.clientWidth);
    const H = Math.round(Math.min(420, Math.max(300, W * 0.48)));
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    this.canvas.width = Math.round(W * dpr);
    this.canvas.height = Math.round(H * dpr);
    this.canvas.style.width = `${W}px`;
    this.canvas.style.height = `${H}px`;
    const ctx = this.canvas.getContext('2d');
    if (!ctx) return;
    ctx.scale(dpr, dpr);
    const css = getComputedStyle(this.host);
    const col = (name: string, fallback: string) => css.getPropertyValue(name).trim() || fallback;
    const cEll = col('--scene-ellipsoid', '#7aa2ff');
    const cPlane = col('--scene-plane', 'rgba(122,162,255,0.10)');
    const cBody = col('--body', '#f47230');
    const cText = col('--scene-text', '#cbd5e1');

    // Model geometry, in units of the long-axis σ.
    const sx = 1;
    const sy = e.sy / e.sx;
    const sz = 2.0;
    const mx = e.xm / e.sx;
    const my = e.ym / e.sx;
    const r = e.R / e.sx;
    const zLen = 2 * sz + 2;
    // Ellipsoid centre moves along z through the plane, period 7 s.
    const t = this.still ? 0 : ((performance.now() - this.t0) / 1000) % 7;
    const zc = this.still ? 0 : -zLen + (2 * zLen * t) / 7;

    const inPlane = Math.max(Math.hypot(mx, my) + 3.3 * sx, 3.4);
    const extent = Math.max(inPlane, zLen * 0.85);
    const scale = Math.min(W, H * 1.5) / (2.15 * extent);
    const cy = Math.cos(this.yaw);
    const syaw = Math.sin(this.yaw);
    const cp = Math.cos(this.pitch);
    const sp = Math.sin(this.pitch);
    // Camera: turn about the vertical (y) axis, then tilt. Screen x right, y up.
    const P = ([x, y, z]: V3): [number, number, number] => {
      const x1 = cy * x + syaw * z;
      const z1 = -syaw * x + cy * z;
      const y2 = cp * y - sp * z1;
      const z2 = sp * y + cp * z1;
      return [W / 2 + x1 * scale, H / 2 - y2 * scale, z2];
    };
    const line = (pts: V3[], stroke: string, width = 1, dash: number[] = []) => {
      ctx.beginPath();
      pts.forEach((p, i) => {
        const [u, v] = P(p);
        if (i === 0) ctx.moveTo(u, v);
        else ctx.lineTo(u, v);
      });
      ctx.strokeStyle = stroke;
      ctx.lineWidth = width;
      ctx.setLineDash(dash);
      ctx.stroke();
      ctx.setLineDash([]);
    };
    const label = (p: V3, text: string, dx = 6, dy = -6) => {
      const [u, v] = P(p);
      ctx.fillStyle = cText;
      ctx.font = '12px Inter, system-ui, sans-serif';
      const w = ctx.measureText(text).width;
      // keep labels inside the canvas: flip to the left near the right edge
      const x = u + dx + w > W - 8 ? u - Math.abs(dx) - w : Math.max(8, u + dx);
      ctx.fillText(text, x, Math.min(H - 8, Math.max(14, v + dy)));
    };

    // encounter plane (z = 0)
    const L = inPlane * 1.05;
    const corners: V3[] = [
      [-L, -L * 0.75, 0],
      [L, -L * 0.75, 0],
      [L, L * 0.75, 0],
      [-L, L * 0.75, 0],
    ];
    ctx.beginPath();
    corners.forEach((p, i) => {
      const [u, v] = P(p);
      if (i === 0) ctx.moveTo(u, v);
      else ctx.lineTo(u, v);
    });
    ctx.closePath();
    ctx.fillStyle = cPlane;
    ctx.fill();
    line([...corners, corners[0]], cEll, 0.6);
    label(corners[2], 'encounter plane', -110, 16);

    // collision tube: cylinder of radius R along z through the primary
    const rt = Math.max(r, 0.02);
    const ring = (z: number): V3[] => Array.from({ length: 33 }, (_, i) => [rt * Math.cos((i / 32) * 2 * Math.PI), rt * Math.sin((i / 32) * 2 * Math.PI), z]);
    line(ring(-zLen), cBody, 1);
    line(ring(zLen), cBody, 1);
    for (const a of [0, Math.PI / 2, Math.PI, (3 * Math.PI) / 2]) {
      line(
        [
          [rt * Math.cos(a), rt * Math.sin(a), -zLen],
          [rt * Math.cos(a), rt * Math.sin(a), zLen],
        ],
        cBody,
        1,
      );
    }
    label([0, rt, zLen], 'collision tube', 6, -4);

    // relative velocity arrow along the predicted path
    line(
      [
        [mx, my, -zLen - 1],
        [mx, my, zLen + 1],
      ],
      cText,
      1,
      [4, 4],
    );
    label([mx, my, -zLen - 1], 'relative velocity', 6, 14);

    // the 2D slice: ellipses on the plane, and the hard-body disk
    for (const k of [1, 2, 3]) {
      const pts: V3[] = Array.from({ length: 65 }, (_, i) => {
        const a = (i / 64) * 2 * Math.PI;
        return [mx + k * sx * Math.cos(a), my + k * sy * Math.sin(a), 0];
      });
      line(pts, cEll, k === 1 ? 2 : 1.2, k === 3 ? [4, 3] : []);
    }
    const disk: V3[] = Array.from({ length: 33 }, (_, i) => [rt * Math.cos((i / 32) * 2 * Math.PI), rt * Math.sin((i / 32) * 2 * Math.PI), 0]);
    ctx.beginPath();
    disk.forEach((p, i) => {
      const [u, v] = P(p);
      if (i === 0) ctx.moveTo(u, v);
      else ctx.lineTo(u, v);
    });
    ctx.fillStyle = cBody;
    ctx.fill();

    // moving 2σ ellipsoid, as meridians and parallels
    const k = 2;
    for (let m = 0; m < 10; m++) {
      const ph = (m / 10) * Math.PI;
      const pts: V3[] = Array.from({ length: 49 }, (_, i) => {
        const th = (i / 48) * 2 * Math.PI;
        return [mx + k * sx * Math.cos(ph) * Math.sin(th), my + k * sy * Math.sin(ph) * Math.sin(th), zc + k * sz * Math.cos(th)];
      });
      line(pts, cEll, 0.7);
    }
    for (let j = 1; j < 6; j++) {
      const th = (j / 6) * Math.PI;
      const pts: V3[] = Array.from({ length: 49 }, (_, i) => {
        const ph = (i / 48) * 2 * Math.PI;
        return [mx + k * sx * Math.cos(ph) * Math.sin(th), my + k * sy * Math.sin(ph) * Math.sin(th), zc + k * sz * Math.cos(th)];
      });
      line(pts, cEll, 0.7);
    }
    const [cu, cv] = P([mx, my, zc]);
    ctx.fillStyle = cText;
    ctx.beginPath();
    ctx.arc(cu, cv, 2.5, 0, 2 * Math.PI);
    ctx.fill();
    label([mx + k * sx, my, zc], '2σ uncertainty', 6, -2);

    // primary
    const [pu, pv] = P([0, 0, 0]);
    ctx.fillStyle = cBody;
    ctx.beginPath();
    ctx.arc(pu, pv, 3.5, 0, 2 * Math.PI);
    ctx.fill();
  }
}
