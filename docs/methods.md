# Methods

All lengths are in one unit of the caller's choice; probabilities are dimensionless.

## The short-encounter probability

In a short encounter the relative motion is taken as a straight line crossed quickly, with Gaussian position errors and a covariance that is constant over the encounter (Alfano 2007, Section II.A). The collision probability then reduces to a two-dimensional integral in the encounter plane, the plane normal to the relative velocity at closest approach:

    P = 1/(2π σx σy) ∫∫_{x²+y² ≤ R²} exp(-(x - xm)²/(2σx²) - (y - ym)²/(2σy²)) dx dy

(Alfano 2007, Eq. 1; Serra et al. 2016, Eq. 4). Here `(xm, ym)` is the miss vector in the principal axes of the combined covariance, `σx ≥ σy` are its standard deviations (the ordering of Serra et al. 2016, Eq. 5), and `R` is the combined hard-body radius. `encounter_from_covariance` rotates a general 2×2 covariance and miss vector into this frame with an eigendecomposition.

The centred isotropic case has the closed form `1 - exp(-R²/(2σ²))`.

## Reference: `pc_strip` and `pc_reference`

Two independent high-precision evaluations, used as the reference for everything else.

**`pc_strip`** integrates over x the Gaussian mass of each vertical chord of the disk. The inner integral is exact:

    P = ∫_{-R}^{R} φ((x - xm)/σx)/σx · [Φ((h - ym)/σy) - Φ((-h - ym)/σy)] dx,   h = √(R² - x²),

with the chord mass computed without cancellation (12-point Gauss–Legendre on the normal density for intervals narrower than 1 in standard units, otherwise the difference of distribution functions in the tail that keeps both terms small). The outer integral uses x = R sin t, which removes the square-root behaviour at the ends. It runs adaptive Gauss–Kronrod quadrature (HCubature's one-dimensional rule) on pieces: the window of ±10 standard deviations around the point of [-R, R] nearest xm, split where the chord half-length equals |ym| and |ym| ± 10σy. At those points the chord mass switches on over a width of order σy. A rough first pass sets an absolute tolerance per piece. Default relative tolerance: 1e-12.

**`pc_reference`** is a genuine two-dimensional adaptive cubature (HCubature's Genz–Malik rule) of the density over the disk. The outer variable is t (x = R sin t) as above. The inner variable is z = (y - ym)/σy, running linearly over the chord, cut to ±10 of the chord's point nearest z = 0. The outer range has the same window and cuts. The scaling and the cuts are needed for thin covariances. On Alfano's case 5 (σy = R/268), the plain disk-to-square map converges to half the true value with a small error estimate, and scaling alone converges to a value 2% low.

The two agree to about 1e-15 on every case tested, including all published cases.

## Foster and Estes (1992): `pc_foster`

The double integral in polar coordinates centred on the hard body (Alfano 2007, Section III, Eq. 2):

    P = 1/(2π σx σy) ∫_0^R ∫_0^{2π} exp(-½[((xm - r cos θ)/σx)² + ((ym - r sin θ)/σy)²]) r dθ dr,

with the step sizes Alfano reports for the NASA implementation: radius step R/12 and angle step 0.5°. The rule inside each cell is not given in that summary; the midpoint rule is used. Foster and Estes' report (NASA/JSC-25898) has not been read.

## Chan (1997): `pc_chan`

Chan replaces the elliptical problem by an isotropic one over a disk of equal area (Alfano 2007, Section IV, Eqs. 3a–3c; Serra et al. 2016, Eq. 45):

    P = exp(-v/2) Σ_{m≥0} (v/2)^m/m! [1 - exp(-u/2) Σ_{k≤m} (u/2)^k/k!],
    u = R²/(σx σy),   v = xm²/σx² + ym²/σy².

It is exact for σx = σy. The bracket is the upper tail of a Poisson(u/2) count, summed from the far tail so that it keeps relative accuracy when it is very small (a running subtraction from 1 gives 2e-22 instead of 3e-27 on Chan's case 8). By default the sum runs until the Poisson(v/2) weights are negligible; `terms` fixes the number of terms (Alfano 2007 used 11).

## Alfano (2005): `pc_alfano`

Alfano's error-function series, from its summary in Alfano (2007, Section VI, Eqs. 5a–5b). The chord integral is written with error functions,

    P = 1/(√(8π) σx) ∫_{-R}^{R} [erf((ym + h)/(σy√2)) + erf((-ym + h)/(σy√2))] exp(-(x - xm)²/(2σx²)) dx,

and evaluated with Simpson's one-third rule. The number of terms is m = int(5R / min(σx, σy, √(xm² + ym²))), between 10 and 50 (Eq. 5b). Eq. 5a places the nodes uniformly in x, at x_i = R(2i - n)/n, and Alfano splits the sum into even and odd terms for Simpson's rule. Here that is read as composite Simpson on 2m equal intervals of [-R, R]. The error functions are evaluated directly, as written.

**Open question.** This reading does not reproduce Alfano's published values. Serra et al. (2016, Table 3) list Alfano's method equal to the reference to four digits on Chan's cases 1–7, 9, 11 and 12; this implementation is about 0.5% low on each. Simpson's rule on 2m intervals in the angle variable t (x = R sin t) reproduces all ten values to four digits, but that is not what Eq. 5a shows, and neither reading reproduces the published 4.4712e-2 for Alfano's case 5. Both readings give 0 for Chan's cases 8 and 10, as published: the two error functions cancel. Alfano (2005) has not been consulted, and `pc_alfano` should be treated as one reading of the 2007 summary.

## Serra et al. (2016): `pc_serra`

An exact series (Serra et al. 2016, Section III):

    P = exp(-pR²) Σ_{k≥0} c_k,
    p = 1/(2σy²),  φ = 1 - σy²/σx²,  ωx = xm²/(4σx⁴),  ωy = ym²/(4σy⁴),
    α₀ = 1/(2σxσy) exp(-½(xm²/σx² + ym²/σy²)),

with c_k = α_k R^(2k+2)/(k+1)! positive. The α_k satisfy the four-term recurrence of their Eq. 20 with α₁, α₂, α₃ from Eq. 21; the c_k satisfy the equivalent recurrence of their Proposition III.3 (Eq. 28). The starting values follow from c_k = α_k R^(2k+2)/(k+1)! and Eq. 21, which gives divisors 1, 2, 12 and 144 for c₀ … c₃. The truncation error after n terms is bounded by l_n ≤ P - P̃_n ≤ u_n (Proposition III.4, Eqs. 30–32), and Proposition III.5 (Eqs. 33–35) gives an n for which u_n - l_n < δ.

Implementation notes:

- The recurrence denominators are computed in floating point. In 64-bit integers, (j+2)(j+3)(j+4)(j+5) overflows once j passes about 55,000.
- The terms carry a running scale factor so that large pR² does not overflow.
- By default the sum stops once past the largest term (about 2pR²(1 + φ/2 + (ωx+ωy)/p) terms) when new terms no longer change it, or when u_n is below 1e-15 of the sum.
- The recurrence has terms of both signs, so rounding error grows with pR². On Alfano's case 3 (pR² ≈ 57) the double-precision result is within 4e-12 of the reference and the BigFloat one (`T = BigFloat`, 256 bits) within 1e-15. On Alfano's case 5 (pR² ≈ 35,900) the series needs 38.6 million terms and is 4.6e-4 low in double precision. This agrees in kind with the rounding-error analysis of Arzelier, Bréhard, Joldes and Mezzarobba (2024).

## Maximum over covariance scale: `max_pc`

The largest probability over a scaling of the covariance by k², found by a log grid on [1e-3, 1e3] and golden-section search on log k, with `pc_strip`. When the miss distance is not larger than R, the probability rises towards 1 as k → 0 and there is no interior maximum; `max_pc` throws an `ArgumentError`. Alfano relates position uncertainty to this maximum (Alfano 2005b, not consulted). The small-object form `max_pc_small_object` takes the density as constant over the disk: P(k) ≈ R²/(2k²σxσy) exp(-v/(2k²)), largest at k² = v/2 with P = R²/(e σx σy v). It is derived here and is the limit of `max_pc` as R → 0 (tested).

## Normal and error functions

- The Julia package takes Φ from Distributions.jl. Alfano's error function is taken as erf(z) = 2Φ(√2 z) - 1, so no further dependency is needed.
- The browser demo implements erf by its series with positive terms for |x| ≤ 2 (DLMF 7.6.2), and erfc by its continued fraction for x > 2 (DLMF 7.9.2), evaluated from the back at depth 120.
- The Gauss–Legendre nodes come from the Golub–Welsch eigenproblem.
