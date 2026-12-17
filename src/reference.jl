# High-precision references for the two-dimensional probability.

"""
Outer integration range in t (x = R sin t) and the points where it is split:
the part of [-R, R] within `Z` standard deviations of the point nearest `xm`,
cut where the chord half-length √(R² - x²) equals |ym| or |ym| ± Zσy. At
those points the Gaussian mass on the chord switches on over a width of order
σy, and the window edges of [`pc_reference`](@ref) switch.
"""
function outer_cuts(e::Encounter2D, Z::Real)
    (; xm, ym, σx, σy, R) = e
    xc = clamp(xm, -R, R)
    xlo, xhi = max(-R, xc - Z * σx), min(R, xc + Z * σx)
    xlo < xhi || return Float64[]
    tlo, thi = asin(xlo / R), asin(xhi / R)
    cuts = [tlo, thi]
    for hc in (abs(ym), abs(ym) - Z * σy, abs(ym) + Z * σy)
        if 0 < hc < R
            tc = acos(hc / R)  # x = ±R sin(tc) has √(R² - x²) = hc
            append!(cuts, filter(c -> tlo < c < thi, [-tc, tc]))
        end
    end
    return sort!(cuts)
end

"""
Integrate over consecutive pieces with `piece(a, b, rtol, atol) -> (value, error)`.
A rough first pass sets an absolute tolerance per piece, so that a piece with
almost no mass need not meet a relative tolerance alone; the pieces together
stay within `rtol` of the total. Throws if the total error estimate is larger.
"""
function piecewise(piece, cuts::Vector{Float64}, rtol::Real, name::String)
    length(cuts) < 2 && return (0.0, 0.0)
    np = length(cuts) - 1
    rough = sum(piece(cuts[i], cuts[i + 1], 1e-6, 0.0)[1] for i in 1:np)
    atol_piece = rtol * abs(rough) / (4np)
    val, err = 0.0, 0.0
    for i in 1:np
        v, ε = piece(cuts[i], cuts[i + 1], rtol / 4, atol_piece)
        val += v
        err += ε
    end
    (err <= max(rtol * abs(val), floatmin())) ||
        error("$(name): quadrature did not reach rtol=$(rtol) (estimate $(val), error $(err))")
    return val, err
end

"""
    pc_reference(e::Encounter2D; rtol=1e-12, maxevals=10^7, Z=40) -> (pc, err)

Collision probability by adaptive two-dimensional cubature (HCubature, a
Genz-Malik embedded rule) of the Gaussian density over the hard-body disk.

Coordinates: outer x = R sin t over the part of [-R, R] within `Z` standard
deviations of the point of [-R, R] nearest `xm`; inner y = ym + σy z with z
running linearly over the chord [-√(R²-x²), √(R²-x²)] in units of σy, cut to
within `Z` of the chord's point nearest z = 0. Relative to the density's
largest value on each range, the cuts drop at most exp(-Z²/2) (2e-22 for
Z = 10) of the mass. Scaling the inner variable
to the Gaussian keeps the integrand smooth when σy is much smaller than R, and
the outer range is split where the chord half-length equals |ym|, where the
chord mass changes over a width of order σy. Without them the cubature can
report convergence at a wrong value: on the plain disk-to-square map it
returns about half the true value for Alfano's case 5 (σy = R/268), with an
error estimate below 1e-8 (see the tests).

Returns the estimate and HCubature's error estimate. Throws if the error
estimate exceeds `rtol` relative (no silent fallback).
"""
function pc_reference(e::Encounter2D; rtol::Real=1e-12, maxevals::Integer=10^7, Z::Real=10)
    (; xm, ym, σx, σy, R) = e
    logc = -0.5 * log(2π) - log(σx)  # normal density in x
    f(v) = begin
        t, s = v[1], v[2]
        x = R * sin(t)
        h = R * cos(t)
        a, b = (-h - ym) / σy, (h - ym) / σy
        zc = clamp(0.0, a, b)  # where the z-density is largest on the chord
        zlo, zhi = max(a, zc - Z), min(b, zc + Z)
        zlo < zhi || return 0.0
        z = zlo + (s + 1) / 2 * (zhi - zlo)
        # density in x times standard normal density in z, times the Jacobians
        exp(logc - 0.5 * ((x - xm) / σx)^2 - 0.5 * z^2) / sqrt(2π) * (zhi - zlo) / 2 * h
    end
    piece(a, b, rt, at) = hcubature(f, (a, -1.0), (b, 1.0); rtol=rt, atol=at, maxevals=maxevals)
    return piecewise(piece, outer_cuts(e, Z), rtol, "pc_reference")
end

"""
    pc_strip(e::Encounter2D; rtol=1e-12, Z=10) -> (pc, err)

Collision probability as a one-dimensional integral over x of the Gaussian
mass of each vertical chord of the disk, the inner integral done exactly with
the normal distribution function (the form used by Alfano 2005; here with
adaptive Gauss-Kronrod quadrature and a tail-safe chord mass). The
substitution x = R sin t removes the square-root endpoint behaviour, and the
outer range is windowed and split as in [`pc_reference`](@ref). An
independent cross-check of [`pc_reference`](@ref), and the evaluator used
where many probabilities are needed.
"""
function pc_strip(e::Encounter2D; rtol::Real=1e-12, Z::Real=10)
    (; xm, ym, σx, σy, R) = e
    g(t) = begin
        x = R * sin(t)
        h = R * cos(t)
        mass = interval_mass((-h - ym) / σy, (h - ym) / σy)
        exp(logpdf(STD_NORMAL, (x - xm) / σx)) / σx * mass * h
    end
    piece(a, b, rt, at) = hquadrature(g, a, b; rtol=rt, atol=at, maxevals=10^7)
    return piecewise(piece, outer_cuts(e, Z), rtol, "pc_strip")
end
