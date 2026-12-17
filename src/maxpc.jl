# Maximum probability over covariance scale (probability dilution).

"""
    max_pc(e::Encounter2D; kmin=1e-3, kmax=1e3, pc=e -> pc_strip(e)[1]) -> (k, pc)

The largest collision probability over a scaling of the covariance by k²,
the quantity behind the dilution region: once the covariance is larger than
the scale that maximises the probability, more uncertainty lowers the
computed probability. Alfano (2005b) relates position uncertainty to this
maximum; here the maximum is found numerically for any encounter, by a log
grid followed by golden-section search on log k, using [`pc_strip`](@ref) by
default (Serra's series needs very many terms at small scales).

Returns the maximising scale `k` (the covariance multiplier is k²) and the
maximum probability. Throws an `ArgumentError` when the miss distance is not
larger than the hard-body radius (the probability then rises towards 1 as
k → 0 and has no interior maximum), and an error if the maximum lies on the
edge of [kmin, kmax].
"""
function max_pc(e::Encounter2D; kmin::Real=1e-3, kmax::Real=1e3, pc=(x -> pc_strip(x)[1]))
    hypot(e.xm, e.ym) > e.R ||
        throw(ArgumentError("miss distance inside the hard-body radius: the probability tends to 1 as k → 0"))
    f(lk) = pc(scaled(e, exp(lk)))
    grid = range(log(kmin), log(kmax); length=121)
    vals = f.(grid)
    i = argmax(vals)
    (i == 1 || i == length(grid)) &&
        error("max_pc: maximum at the edge of [kmin, kmax] = [$(kmin), $(kmax)]")
    a, b = grid[i - 1], grid[i + 1]
    g = (sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    while b - a > 1e-10
        if fc > fd
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
        end
    end
    lk = (a + b) / 2
    return (k=exp(lk), pc=f(lk))
end

"""
    max_pc_small_object(e::Encounter2D) -> (k, pc)

Small-object approximation of the maximum: with the density taken constant
over the disk, P(k) ≈ R²/(2k²σxσy) exp(-v/(2k²)), v = xm²/σx² + ym²/σy²,
which is largest at k² = v/2 with P = R²/(e σx σy v). Derived here from the
definition; it is the limit of [`max_pc`](@ref) as R → 0. Requires v > 0.
"""
function max_pc_small_object(e::Encounter2D)
    v = (e.xm / e.σx)^2 + (e.ym / e.σy)^2
    v > 0 || throw(ArgumentError("the small-object maximum needs a non-zero miss distance"))
    return (k=sqrt(v / 2), pc=e.R^2 / (ℯ * e.σx * e.σy * v))
end
