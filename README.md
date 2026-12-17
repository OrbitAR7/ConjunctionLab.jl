# ConjunctionLab.jl

Collision probability between two spherical objects under Gaussian position uncertainty. This first version covers the short-encounter, two-dimensional problem: the published methods of Foster, Chan, Alfano and Serra et al. are implemented from their descriptions and compared with two independent high-precision references, together with the maximum probability over covariance scale.

**Live demo:** <https://orbitar7.github.io/ConjunctionLab.jl/> computes the probability in the browser for any miss distance, uncertainty and object size, or for the published test cases. It shows every method beside the reference, the probability against covariance scale with the dilution region marked, and a Monte Carlo check with exact binomial intervals. It is a TypeScript port of this package, tested against it before each deploy ([demo/](demo/)).

## Problems

How accurate are the published short-encounter methods, and where do they fail? Can their published test values be reproduced from their descriptions? What does scaling the covariance do to the computed probability?

This version answers these for the two-dimensional problem. Long encounters, Monte Carlo propagation, rare-event estimators and decision rules under a wrong covariance are not done yet.

## Methods

- **Short-encounter probability:** the integral of a two-dimensional Gaussian over the hard-body disk in the encounter plane (Alfano 2007, Eq. 1; Serra et al. 2016, Eq. 4). Every formula, source and implementation choice is in [docs/methods.md](docs/methods.md).
- **References:**
  - `pc_strip`: exact chord masses and adaptive Gauss–Kronrod quadrature along the disk;
  - `pc_reference`: a two-dimensional adaptive cubature.

  Both run at a relative tolerance of 1e-12. Both window and split the integration range where the Gaussian mass on a chord switches on, which thin covariances need.
- **Published methods:**
  - Foster and Estes' polar grid, with the step sizes reported for NASA's implementation;
  - Chan's equal-area series;
  - Alfano's error-function series with Simpson's rule;
  - Serra et al.'s exact series, with its truncation bounds and an extended-precision option.

  Foster's, Chan's and Alfano's are taken from Alfano's 2007 review, Serra's from the paper itself.
- **Maximum over covariance scale:** the largest probability over a scaling of the covariance by k², found numerically, and its small-object closed form.
- **Test cases:** the inputs and published probabilities of Serra et al. (2016, Tables 1, 3 and 5): Chan's twelve cases and Alfano's cases 3 and 5.

## Findings

**1. The two references agree to about 1e-14, and reproduce the published reference values.** On all fourteen published cases the two-dimensional cubature and the strip integral differ by at most 1e-14 relative ([results/published_cases.md](results/published_cases.md)). Both give the published reference column of Serra et al. (Table 3, computed by NASA with Foster's method) to four digits in all twelve of Chan's cases. On Alfano's case 3 they give 0.100383, which matches Serra's series (0.10038) and is 0.47% below the Monte Carlo value of Alfano (2009) quoted by Serra (0.10085).

**2. Thin covariances break a straightforward adaptive cubature without warning.** On Alfano's case 5 (σy = R/268) adaptive cubature on the standard disk-to-square map reports convergence to a relative tolerance of 1e-8 at about half the true 0.04451 (tested). With the inner variable scaled to the Gaussian and the range split where the chord starts to meet the Gaussian, it agrees with the strip integral to 1e-16.

**3. Foster's and Chan's published values are reproduced exactly; Alfano's are not.**

- Foster's grid matches the published reference to four digits in all twelve of Chan's cases.
- Chan's series matches the published Chan column to four digits in all twelve, including its errors: +0.13% on case 1, −0.50% on case 12.
- Alfano's method, read from the 2007 summary as Simpson's rule on uniform steps in x, gives 0 for Chan's cases 8 and 10 as published: its error functions cancel. On the other ten it is about 0.46% low, where the published values equal the reference. Simpson's rule in the angle variable reproduces all ten, but the summary places the nodes uniformly in x. The 2005 paper that defines the method has not been read, so this stays open.
- For Alfano's case 5, Serra et al. list 1.66e-77 for Chan's method. Chan's series as written, evaluated in 2000-bit arithmetic, gives 8.77e-184, the same as `pc_chan`.

**4. The approximations hold to about 1% only inside their stated domains.** Maximum relative error against the reference, over a grid like Alfano's (smaller standard deviation 1, aspect ratio 1 to 300, 1e-7 < P < 1e-1, object no larger than the miss distance) ([results/approximation_accuracy.md](results/approximation_accuracy.md)):

| Method | AR 1 | AR 3 | AR 10 | AR 50 | AR 300 |
|---|---|---|---|---|---|
| Foster, R ≤ σ_minor | 0.21% | 0.24% | 0.64% | 0.64% | 0.24% |
| Foster, all cases | 0.21% | 1.9% | 1.6% | 28% | 28% |
| Chan, R ≤ σ_minor/10 | 4e-15 | 0.77% | 1.01% | 1.09% | 1.11% |
| Chan, all cases | 4e-15 | 337% | 2,790% | 1,120% | 900% |
| Alfano (this reading) | 1.6% | 1.7% | 0.76% | 0.81% | 0.62% |

With Alfano's filters, Foster's method stays within 1%. Chan's goes just over 1% in one case at each aspect ratio from 10 up; Alfano reports it within 1% at aspect ratio 3. Outside the filters both fail by large factors: Chan's equal-area circle misplaces the mass of a thin ellipse, and Foster's grid is too coarse once R exceeds the smaller standard deviation. On Alfano's case 5, Foster is 24% high and Chan's value is 180 orders of magnitude too small.

**5. Serra's exact series is limited by rounding, not truncation.** Its truncation bounds held in every case tested (648 combinations of encounter and number of terms). Its recurrence has terms of both signs, so in double precision the error grows with pR² = R²/(2σy²):

| Case | pR² | Error |
|---|---|---|
| Cross-check grid | ≤ 4.5 | within 1e-11 of the reference on 144 encounters |
| Alfano's case 3 | 57 | 4e-12 |
| Alfano's case 5 | 35,900 | 4.6e-4, after 38.6 million terms |

In 256-bit arithmetic the case-3 result agrees with the reference to within 1e-13 (tested). This matches in kind the rounding-error analysis of Arzelier et al. (2024).

**6. Dilution.** Scaling the covariance by k² gives a probability that rises to a maximum and then falls. On the demo's default case the maximum is 1.380e-3 at k = 1.15. The small-object closed form, R²/(e σx σy v), gives 1.377e-3 at k = 1.16, and the two converge as R → 0 (tested). When the miss distance is inside the hard-body radius there is no maximum: the probability rises to 1 as the uncertainty shrinks.

## Verification

- **Tests.** 490 Julia tests in about 15 s, with 100% line coverage of `src/` measured locally. CI runs them on Julia LTS and the current release. They cover:
  - the centred isotropic closed form 1 − exp(−R²/2σ²) to 1e-12 for the references, Serra's series and Chan's series;
  - the two references against each other and Serra's series to 1e-11 on 144 encounters;
  - Serra's truncation bounds on 648 combinations, and Proposition III.5's term count;
  - the published values to four digits, as above;
  - the accuracy of the approximations on the grid above;
  - convergence of Foster's and Alfano's sums as their steps shrink;
  - the maximum over scale against its small-object limit;
  - rotation invariance of the encounter-plane transform, and the error paths.
- **Browser demo.** The demo's TypeScript port is compared with this package on 134 encounters (including the published cases), on four dilution curves and on Clopper–Pearson bounds. Its tests run in the `Demo` workflow before every deploy:
  - the reference and Serra's series to 1e-10;
  - Foster's, Chan's and Alfano's sums to 1e-12.

## Gaps

- **Two-dimensional only.** Straight-line relative motion, a constant covariance and a short encounter are assumed. Long encounters (Coppola; Hall), propagated Monte Carlo and Gaussian mixtures are not implemented yet.
- **Rare-event estimators and decision rules** are not implemented yet: subset simulation, cross-entropy importance sampling, and decisions under a covariance that is wrong by a known factor.
- **Sources read in summary only.** Foster and Estes (1992), Chan (1997) and Alfano (2005) are implemented from Alfano's 2007 review and from Serra et al. (2016). The quadrature rule inside Foster's cells is not stated there; the midpoint rule is used. Alfano's method is one reading of the summary and does not reproduce his published values (Finding 3).
- **Serra's series in double precision** loses accuracy for very thin covariances (Finding 5). `pc_serra(…; T=BigFloat)` is available but slow there.
- **References** marked unverified in [docs/references.bib](docs/references.bib): the venue of Alfano (2007), Alfano (2005b), Alfano (2009), the journal details of Balch et al. (2019), and Golub and Welsch (1969).

## Reproduce

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. scripts/reproduce_all.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

`reproduce_all.jl` regenerates `results/` and the demo's data and reference values in about 15 s. No external data is used. The demo is in [demo/](demo/): `npm ci && npm test && npm run dev`.

## Licence

MIT.
