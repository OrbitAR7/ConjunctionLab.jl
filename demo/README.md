# Browser demo

An interactive page for the short-encounter methods of this package, served at
<https://orbitar7.github.io/ConjunctionLab.jl/>. It runs TypeScript ports of
`pc_strip` (the reference), `pc_serra`, `pc_foster`, `pc_chan`, `pc_alfano`
and `max_pc` (`src/model/`), a Monte Carlo sampler with Clopper–Pearson
intervals, and draws the encounter plane and the dilution curve as plain SVG.
There are no runtime dependencies.

## Data

The published test cases (Serra et al. 2016, Tables 1, 3 and 5) and the
Gauss–Legendre rule are exported from the Julia package, with reference
values for the tests, by

```bash
julia --project=. scripts/export_demo.jl
```

which writes `src/data/model.json` and `tests/fixtures/golden.json`.

## Checks

`npm test` compares every method with the Julia package on 134 encounters
(the published cases and a grid over aspect ratio, radius, miss distance and
direction), on four dilution curves and their maxima, and on Clopper–Pearson
bounds: the reference and Serra's series to 1e-10 relative, Foster's, Chan's
and Alfano's sums to 1e-12. It also checks the error function against known
values, the centred circular closed form, and that a seeded Monte Carlo
interval contains the reference.

The `Demo` workflow runs the tests, lints and builds the page, and deploys
`dist/` to GitHub Pages on every push to `main` that changes `demo/`.

## Develop

```bash
npm ci
npm run dev
```
