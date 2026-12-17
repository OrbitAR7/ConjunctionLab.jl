# Published short-encounter methods, each implemented from its description:
#
# - Foster and Estes (1992), as summarised by Alfano (2007, Section III, Eq. 2);
# - Chan (1997), Alfano (2007, Eqs. 3a-3c) and Serra et al. (2016, Eq. 45);
# - Alfano (2005), as summarised by Alfano (2007, Eqs. 5a-5b);
# - Serra, Arzelier, Joldes, Lasserre, Rondepierre and Salvy (2016,
#   Eqs. 17, 20-23, 26-28, 30-35).

"""
    pc_foster(e::Encounter2D; nr=12, dθ_deg=0.5) -> pc

Foster and Estes' polar double integral over the hard-body disk (Alfano 2007,
Eq. 2), with the radius and angle steps Alfano reports for the NASA
implementation: radius step R/12 and angle step 0.5°. The quadrature rule
inside each cell is not given in that summary; the midpoint rule is used here.
"""
function pc_foster(e::Encounter2D; nr::Integer=12, dθ_deg::Real=0.5)
    (; xm, ym, σx, σy, R) = e
    nθ = round(Int, 360 / dθ_deg)
    dr = R / nr
    dθ = 2π / nθ
    s = 0.0
    for j in 1:nr
        r = (j - 0.5) * dr
        acc = 0.0
        for k in 1:nθ
            θ = (k - 0.5) * dθ
            acc += exp(-0.5 * (((xm - r * cos(θ)) / σx)^2 + ((ym - r * sin(θ)) / σy)^2))
        end
        s += acc * r
    end
    return s * dr * dθ / (2π * σx * σy)
end

"""
    pc_chan(e::Encounter2D; terms=nothing) -> pc

Chan's series (Chan 1997; Alfano 2007, Eq. 3a), an approximation that
replaces the elliptical problem by an isotropic one over a disk of equal area:

    P = exp(-v/2) Σ_m (v/2)^m/m! [1 - exp(-u/2) Σ_{k≤m} (u/2)^k/k!],
    u = R²/(σx σy),  v = xm²/σx² + ym²/σy².

It is exact for σx = σy. With `terms = M` the sum stops at m = M - 1 (Alfano
2007 used 11 terms); by default it runs until the terms no longer change the
sum. The bracket is the upper tail of a Poisson(u/2) count, summed from the
far tail so that it keeps relative accuracy when it is small.
"""
function pc_chan(e::Encounter2D; terms::Union{Nothing,Integer}=nothing)
    u = e.R^2 / (e.σx * e.σy)
    v = (e.xm / e.σx)^2 + (e.ym / e.σy)^2
    a, b = v / 2, u / 2
    # Last index: fixed, or where the Poisson(a) weights are negligible.
    M = terms === nothing ? ceil(Int, a + 40 * sqrt(a) + 60) : terms - 1
    M >= 0 || throw(ArgumentError("terms must be at least 1"))
    # Upper tails T_m = P(K > m), K ~ Poisson(b), for m = M, M-1, ..., 0, by
    # summing upward from the far tail so that no tail is a difference of
    # nearly equal numbers.
    logp(j) = -b + j * log(b) - logfactorial(j)
    tail = zeros(M + 1)
    t = 0.0
    j = M + 1
    term = exp(logp(j))
    while term > eps() * t && term > 0 || j <= M + 1
        t += term
        j += 1
        term *= b / j
        j > M + 10_000 && break
    end
    tail[M + 1] = t
    for m in (M - 1):-1:0
        tail[m + 1] = tail[m + 2] + exp(logp(m + 1))
    end
    # Poisson(a) weights, in logarithms for large a.
    total = 0.0
    for m in 0:M
        logw = a == 0 ? (m == 0 ? 0.0 : -Inf) : -a + m * log(a) - logfactorial(m)
        total += exp(logw) * tail[m + 1]
    end
    return total
end

"""
    alfano_terms(e::Encounter2D) -> m

Number of terms of Alfano's series (Alfano 2007, Eq. 5b):
m = int(5R / min(σx, σy, √(xm² + ym²))), bounded below by 10 and above by 50.
When the miss distance is zero the bound 50 is used.
"""
function alfano_terms(e::Encounter2D)
    d = min(e.σx, e.σy, hypot(e.xm, e.ym))
    d == 0 && return 50
    return clamp(floor(Int, min(5e.R / d, 1e6)), 10, 50)
end

"""
    pc_alfano(e::Encounter2D; m=alfano_terms(e)) -> pc

Alfano's error-function series (Alfano 2005; summarised by Alfano 2007,
Eqs. 5a-5b): the chord integral over x of

    1/(√(8π) σx) [erf((ym + h)/(σy√2)) + erf((-ym + h)/(σy√2))] exp(-(x - xm)²/(2σx²)),

h = √(R² - x²), evaluated with Simpson's one-third rule. Alfano splits the sum
into even and odd terms and applies Simpson's rule; here that is read as
composite Simpson on 2m equal intervals of [-R, R]. The error functions are
evaluated directly, as published, so the cancellation that the published
method shows for large miss distances is reproduced (Serra et al. 2016,
Table 3, cases 8 and 10).
"""
function pc_alfano(e::Encounter2D; m::Integer=alfano_terms(e))
    (; xm, ym, σx, σy, R) = e
    n = 2m
    dx = 2R / n
    c = 1 / (sqrt(8π) * σx)
    g(x) = begin
        h = sqrt(max(R^2 - x^2, 0.0))
        c * (erf_naive((ym + h) / (σy * SQRT2)) + erf_naive((-ym + h) / (σy * SQRT2))) *
            exp(-(x - xm)^2 / (2σx^2))
    end
    s = g(-R) + g(R)
    for i in 1:(n - 1)
        s += (isodd(i) ? 4 : 2) * g(-R + i * dx)
    end
    return s * dx / 3
end

# ------------------------------------------------------------------- Serra

"""Parameters p, φ, ω_x, ω_y and log α₀ of Serra et al. (2016), Section III.B."""
function serra_parameters(e::Encounter2D)
    (; xm, ym, σx, σy) = e
    p = 1 / (2σy^2)
    φ = 1 - σy^2 / σx^2
    ωx = xm^2 / (4σx^4)
    ωy = ym^2 / (4σy^4)
    logα0 = -log(2σx * σy) - 0.5 * (xm^2 / σx^2 + ym^2 / σy^2)
    return p, φ, ωx, ωy, logα0
end

"""
    serra_terms(e::Encounter2D, δ) -> n

A number of terms after which the truncation bounds of Serra et al. (2016,
Proposition III.5, Eqs. 33-35) are within an absolute `δ` of each other:
N₁ = 2⌈e p R² (1 + φ/2 + (ωx + ωy)/p)⌉, N₂ from Eq. 34, n + 1 = max(N₁, N₂).
"""
function serra_terms(e::Encounter2D, δ::Real)
    p, φ, ωx, ωy, logα0 = serra_parameters(e)
    q = 1 + φ / 2 + (ωx + ωy) / p
    pR2 = p * e.R^2
    N1 = 2 * ceil(Int, ℯ * pR2 * q)
    logN2arg = logα0 + pR2 * (φ / 2 + (ωx + ωy) / p) - log(δ * p * sqrt(2π * N1) * q)
    N2 = ceil(Int, max(logN2arg / log(2), 0.0))
    return max(N1, N2) - 1
end

"""
    serra_bounds(e::Encounter2D, n) -> (lower, upper)

The truncation-error bounds of Serra et al. (2016, Proposition III.4, Eqs.
30-32) for the partial sum with `n ≥ 1` terms: l_n ≤ P - P̃_n ≤ u_n, with

    l_n = α₀ exp(-pR²) (pR²)^(n+1) / (p (n+1)!),
    u_n = α₀ exp(p(φ/2 + (ωx+ωy)/p) R²) (p q R²)^(n+1) / (p q (n+1)!),
    q = 1 + φ/2 + (ωx+ωy)/p.

Computed in logarithms to avoid overflow.
"""
function serra_bounds(e::Encounter2D, n::Integer)
    n >= 1 || throw(ArgumentError("the bounds hold for n ≥ 1"))
    p, φ, ωx, ωy, logα0 = serra_parameters(e)
    R2 = e.R^2
    q = 1 + φ / 2 + (ωx + ωy) / p
    lf = logfactorial(n + 1)
    logl = logα0 - p * R2 + (n + 1) * log(p * R2) - log(p) - lf
    logu = logα0 + p * (φ / 2 + (ωx + ωy) / p) * R2 + (n + 1) * log(p * q * R2) - log(p * q) - lf
    return exp(logl), exp(logu)
end

"""log(n!) exactly by summation for n < 20, by Stirling's series (to 1/n⁵) above."""
function logfactorial(n::Integer)
    n < 0 && throw(DomainError(n))
    n < 20 && return sum(log, 2:n; init=0.0)
    x = Float64(n)
    return x * log(x) - x + 0.5 * log(2π * x) + 1 / (12x) - 1 / (360x^3) + 1 / (1260x^5)
end

"""
    pc_serra(e::Encounter2D; n=nothing, rtol=1e-15, T=Float64, nmax=10^7) -> (pc, n, lower, upper)

Serra et al.'s exact series (2016, Eqs. 26-28): P = exp(-pR²) Σ_{k≥0} c_k with
the c_k positive and given by the four-term linear recurrence of their
Proposition III.3 from c₀ … c₃. With `n` given, `n` terms are summed. By
default terms are added until either the upper truncation bound u_n (Eq. 32)
is below `rtol` times the partial sum, or the series is past its largest term
and the new terms no longer change the sum in precision `T`. Returns the
partial sum P̃_n, the number of terms and the interval [P̃_n + l_n, P̃_n + u_n]
that contains P up to rounding error.

`T = BigFloat` (with the current `precision(BigFloat)`) checks rounding error,
which grows with pR² = R²/(2σy²): the recurrence has terms of both signs.
The terms are kept with a running scale factor so that large pR² does not
overflow.
"""
function pc_serra(e::Encounter2D; n::Union{Nothing,Integer}=nothing, rtol::Real=1e-15,
                  T::Type{<:AbstractFloat}=Float64, nmax::Integer=10^7)
    p0, φ0, ωx0, ωy0, logα00 = serra_parameters(e)
    p, φ, ωx, ωy = T(p0), T(φ0), T(ωx0), T(ωy0)
    R2 = T(e.R)^2
    w = ωx + ωy
    A = p * (φ / 2 + 1) + w
    B = p^2 * (φ^2 / 2 + 1) + 2p * φ * ωx
    C = p^3 * (φ^3 / 2 + 1) + 3p^2 * φ^2 * ωx
    # α₁ = α₀A, α₂ = α₀(A² + B)/2, α₃ = α₀(A³ + 3AB + 2C)/6 (Eq. 21), so with
    # c_k = α_k R^(2k+2)/(k+1)! (relative to α₀) the divisors are 1, 2, 12 and 144.
    c0, c1, c2, c3 = R2, R2^2 / 2 * A, R2^3 / 12 * (A^2 + B), R2^4 / 144 * (A^3 + 3A * B + 2C)
    # Fixed parts of the recurrence coefficients (Eq. 28).
    k4 = -R2^4 * p^3 * φ^2 * ωy
    k3a, k3b = R2^3 * p^3 * φ^2, R2^3 * p^2 * φ * 2ωy * (φ / 2 + 1)
    k2a, k2b = R2^2 * p^2 * φ * (φ / 2 + 1), R2^2 * p * (φ * (2ωy + T(3) / 2 * p) + w)
    k1a, k1b = R2 * p * (2φ + 1), R2 * (p * (φ / 2 + 1) + w)
    logscale = T(logα00)
    s = zero(T)
    k = 0
    target = n === nothing ? nmax : n
    target >= 1 || throw(ArgumentError("need at least one term"))
    peak = 2 * p0 * e.R^2 * (1 + φ0 / 2 + (ωx0 + ωy0) / p0) + 10  # past the largest term
    lastcheck = 0
    while k < target
        s += c0
        k += 1
        if n === nothing
            if k > peak && c0 <= eps(T) * s
                break
            end
            if k - lastcheck >= 64
                lastcheck = k
                _, hi = serra_bounds(e, k)
                hi <= rtol * Float64(exp(logscale - p * R2) * s) && break
            end
        end
        j = T(k - 1)  # c_{j+4} from c_j … c_{j+3}; floating point, so no integer overflow
        cnew = (k4 * c0 / ((j + 2) * (j + 3) * (j + 4) * (j + 5)) +
                (k3a * (j + T(5) / 2) + k3b) * c1 / ((j + 3) * (j + 4) * (j + 5)) -
                (k2a * (2j + 5) + k2b) * c2 / ((j + 4) * (j + 5)) +
                (k1a * (j + 3) + k1b) * c3 / (j + 5)) / (j + 4)
        c0, c1, c2, c3 = c1, c2, c3, cnew
        big = max(abs(s), abs(c0), abs(c1), abs(c2), abs(c3))
        if big > T(1e250)
            f = inv(big)
            s, c0, c1, c2, c3 = s * f, c0 * f, c1 * f, c2 * f, c3 * f
            logscale += log(big)
        end
        k == nmax && n === nothing && error("pc_serra: no convergence in $(nmax) terms")
    end
    pc = Float64(exp(logscale - p * R2) * s)
    lo, hi = serra_bounds(e, k)
    return (pc=pc, n=k, lower=pc + lo, upper=pc + hi)
end
