// Fixed data exported from the Julia package by scripts/export_demo.jl.
import raw from '../data/model.json';

export interface PublishedCase {
  name: string;
  sx: number;
  sy: number;
  R: number;
  xm: number;
  ym: number;
  published:
    | { reference: number; chan: number; alfano: number; table: string }
    | { series: number; monte_carlo: number; table: string };
}

export interface ModelData {
  commit: string;
  gauss_legendre_12: { nodes: number[]; weights: number[] };
  alfano_terms_bounds: [number, number];
  foster_steps: { nr: number; dtheta_deg: number };
  published_cases: PublishedCase[];
}

export const MODEL_DATA = raw as unknown as ModelData;
