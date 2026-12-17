# The short-encounter problem in the encounter plane, in principal axes.

"""
    Encounter2D(xm, ym, σx, σy, R)

A short encounter in the principal axes of the combined position covariance
in the encounter plane.

- `xm`, `ym`: miss components (the hard-body centre relative to the mean
  relative position) along the two principal axes [length].
- `σx`, `σy`: standard deviations along those axes [length], `σx ≥ σy > 0`.
- `R`: combined hard-body radius [length], `R > 0`.

The collision probability is the integral of the density of
N((xm, ym), diag(σx², σy²)) over the disk of radius `R` centred at the origin
(Alfano 2007, Eq. 1; Serra et al. 2016, Eq. 4). The ordering `σx ≥ σy` is
the convention of Serra et al. (2016, Eq. 5); construct with
[`encounter_from_covariance`](@ref) to rotate a general covariance into it.
"""
struct Encounter2D
    xm::Float64
    ym::Float64
    σx::Float64
    σy::Float64
    R::Float64
    function Encounter2D(xm::Real, ym::Real, σx::Real, σy::Real, R::Real)
        (σx > 0 && σy > 0) || throw(ArgumentError("standard deviations must be positive"))
        R > 0 || throw(ArgumentError("hard-body radius must be positive"))
        isfinite(xm) && isfinite(ym) || throw(ArgumentError("miss components must be finite"))
        if σx < σy  # swap axes so that σx is the larger
            return new(Float64(ym), Float64(xm), Float64(σy), Float64(σx), Float64(R))
        end
        new(Float64(xm), Float64(ym), Float64(σx), Float64(σy), Float64(R))
    end
end

"""
    encounter_from_covariance(miss, C, R) -> Encounter2D

Rotate a miss vector `miss` (length 2) and a 2×2 symmetric positive-definite
covariance `C` given in any orthonormal frame of the encounter plane into the
principal axes of `C` (Serra et al. 2016, Eqs. 5-7, done here with an
eigendecomposition). Units of `miss` and `sqrt.(C)` must match `R`.
"""
function encounter_from_covariance(miss::AbstractVector, C::AbstractMatrix, R::Real)
    size(C) == (2, 2) && length(miss) == 2 || throw(DimensionMismatch("expected a 2-vector and a 2×2 matrix"))
    F = eigen(Symmetric(Matrix{Float64}(C)))
    all(F.values .> 0) || throw(ArgumentError("covariance must be positive definite"))
    i = argmax(F.values)  # larger eigenvalue first
    j = 3 - i
    m = Float64.(miss)
    Encounter2D(F.vectors[:, i]' * m, F.vectors[:, j]' * m, sqrt(F.values[i]), sqrt(F.values[j]), R)
end

"""
    scaled(e::Encounter2D, k) -> Encounter2D

The same encounter with the covariance multiplied by `k²` (both standard
deviations by `k > 0`).
"""
scaled(e::Encounter2D, k::Real) = Encounter2D(e.xm, e.ym, k * e.σx, k * e.σy, e.R)

"""
    isotropic_centered_pc(σ, R)

Closed form for a centred isotropic encounter, `1 - exp(-R²/(2σ²))`, computed
with `expm1` to keep relative accuracy for small `R/σ`.
"""
isotropic_centered_pc(σ::Real, R::Real) = -expm1(-R^2 / (2σ^2))
