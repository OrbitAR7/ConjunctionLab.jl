# Standard normal helpers. erf is taken from the normal distribution function,
# erf(z) = 2Φ(z√2) - 1, so that no further dependency is needed.

const SQRT2 = sqrt(2.0)
const STD_NORMAL = Normal()

"""
    erf_naive(z)

The error function as 2Φ(√2 z) - 1. Accurate in absolute terms; near ±1 it
loses relative accuracy in the distance to ±1, like any direct erf. Used where
a published method is written with erf and its behaviour is to be reproduced.
"""
erf_naive(z::Real) = 2 * cdf(STD_NORMAL, SQRT2 * z) - 1

"""
Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1], from the
eigenvalues and first eigenvector components of the Jacobi matrix (Golub and
Welsch 1969).
"""
function gauss_legendre(n::Integer)
    β = [k / sqrt(4k^2 - 1) for k in 1:(n - 1)]
    F = eigen(SymTridiagonal(zeros(n), β))
    return F.values, 2 .* F.vectors[1, :] .^ 2
end

const GL12 = gauss_legendre(12)

"""
    interval_mass(a, b)

P(a ≤ Z ≤ b) for a standard normal Z, `a ≤ b`, without cancellation: for
intervals narrower than 1 the density is integrated directly with 12-point
Gauss-Legendre (relative error far below 1e-15 there, as the density is
analytic); otherwise the difference of distribution functions is taken in
whichever tail keeps both terms small.
"""
function interval_mass(a::Real, b::Real)
    a <= b || return 0.0
    if b - a < 1
        m, w = (a + b) / 2, (b - a) / 2
        x, wt = GL12
        return w * sum(wt[i] * exp(-0.5 * (m + w * x[i])^2) for i in eachindex(x)) / sqrt(2π)
    end
    if a >= 0
        return ccdf(STD_NORMAL, a) - ccdf(STD_NORMAL, b)
    elseif b <= 0
        return cdf(STD_NORMAL, b) - cdf(STD_NORMAL, a)
    else
        return 1.0 - cdf(STD_NORMAL, a) - ccdf(STD_NORMAL, b)
    end
end
