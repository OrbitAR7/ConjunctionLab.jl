#!/usr/bin/env julia
# Export what the browser demo needs, and reference values to test it against.
#
#     julia --project=. scripts/export_demo.jl
#
# Writes demo/src/data/model.json (the published test cases of Serra et al.
# 2016 with their sources, the Gauss-Legendre rule used for short normal
# intervals, and the slider ranges) and demo/tests/fixtures/golden.json
# (probabilities from this package for every method on a grid of encounters,
# dilution curves, maxima over covariance scale, and Clopper-Pearson bounds).
# Deterministic; no external data.

using ConjunctionLab
using Distributions: Beta, quantile
const ROOT = dirname(@__DIR__)
include(joinpath(ROOT, "test", "published_data.jl"))

# ---------------------------------------------------------------- tiny JSON writer

json(x::Nothing) = "null"
json(x::Bool) = x ? "true" : "false"
json(x::Integer) = string(x)
json(x::AbstractFloat) = isfinite(x) ? repr(Float64(x)) : "null"
json(x::AbstractString) = "\"" * escape_string(x) * "\""
json(x::Symbol) = json(String(x))
json(x::AbstractVector) = "[" * join(json.(x), ",") * "]"
json(x::Tuple) = json(collect(x))
json(x::NamedTuple) = "{" * join(["$(json(String(k))):$(json(v))" for (k, v) in pairs(x)], ",") * "}"
json(x::AbstractDict) = "{" * join(["$(json(string(k))):$(json(v))" for (k, v) in x], ",") * "}"

function git_commit()
    try
        h = readchomp(`git -C $ROOT rev-parse --short HEAD`)
        dirty = !isempty(readchomp(`git -C $ROOT status --porcelain --untracked-files=no`))
        return h * (dirty ? " +uncommitted changes" : "")
    catch
        return "unknown"
    end
end

# ---------------------------------------------------------------- model data

case_json(e::Encounter2D) = (xm=e.xm, ym=e.ym, sx=e.σx, sy=e.σy, R=e.R)

function published_json()
    out = []
    for (name, σx, σy, R, xm, ym) in SERRA_TABLE1
        t3 = get(SERRA_TABLE3, name, nothing)
        t5 = get(SERRA_TABLE5, name, nothing)
        push!(out, (name=name, sx=σx, sy=σy, R=R, xm=xm, ym=ym,
                    published=t3 === nothing ?
                        (series=t5[1], monte_carlo=t5[2], table="Serra et al. (2016), Tables 1 and 5") :
                        (reference=t3[1], chan=t3[2], alfano=t3[3], table="Serra et al. (2016), Tables 1 and 3")))
    end
    return out
end

function model_data()
    x, w = ConjunctionLab.GL12
    return (
        generated_by="scripts/export_demo.jl",
        commit=git_commit(),
        gauss_legendre_12=(nodes=x, weights=w),
        alfano_terms_bounds=(10, 50),
        foster_steps=(nr=12, dtheta_deg=0.5),
        published_cases=published_json(),
    )
end

# ---------------------------------------------------------------- golden values

const SERRA_MAX_TERMS = 2_000_000  # the demo does not run the series beyond this

function method_values(e::Encounter2D)
    p = 1 / (2e.σy^2)
    φ = 1 - e.σy^2 / e.σx^2
    w = (e.xm^2 / (4e.σx^4) + e.ym^2 / (4e.σy^4)) / p
    peak = 2 * p * e.R^2 * (1 + φ / 2 + w)
    s = peak < SERRA_MAX_TERMS ? pc_serra(e) : nothing
    return (case=case_json(e),
            strip=pc_strip(e)[1], reference2d=pc_reference(e)[1],
            serra=s === nothing ? nothing : s.pc, serra_terms=s === nothing ? nothing : s.n,
            chan=pc_chan(e), alfano=pc_alfano(e), alfano_m=alfano_terms(e), foster=pc_foster(e))
end

function golden()
    cases = [published_encounter(c[1]) for c in SERRA_TABLE1]
    for AR in (1.0, 3.0, 30.0, 300.0), R in (0.05, 0.5, 3.0), d in (0.0, 0.7, 4.0, 15.0), ang in (0.0, 50.0, 90.0)
        d == 0 && ang != 0 && continue
        push!(cases, Encounter2D(d * cosd(ang), d * sind(ang), AR, 1.0, R))
    end
    values = [method_values(e) for e in cases]

    ks = 10 .^ range(-2, 2; length=81)
    dil_cases = [Encounter2D(150 * cosd(30), 150 * sind(30), 200.0, 50.0, 10.0),
                 published_encounter("Chan 1"), published_encounter("Chan 11"),
                 Encounter2D(0.5, 2.0, 40.0, 1.0, 0.3)]
    dilution = [(case=case_json(e), k=collect(ks), pc=[pc_strip(scaled(e, k))[1] for k in ks],
                 max=let m = max_pc(e; kmin=1e-3, kmax=1e3); (k=m.k, pc=m.pc) end,
                 max_small=let m = max_pc_small_object(e); (k=m.k, pc=m.pc) end)
                for e in dil_cases]

    # Clopper-Pearson 95% bounds: Beta(k, n-k+1) and Beta(k+1, n-k) quantiles.
    cp = []
    for (k, n) in ((0, 100), (1, 100), (5, 1000), (37, 10_000), (500, 10_000), (9_990, 10_000), (10_000, 10_000), (3, 100_000))
        lo = k == 0 ? 0.0 : quantile(Beta(k, n - k + 1), 0.025)
        hi = k == n ? 1.0 : quantile(Beta(k + 1, n - k), 0.975)
        push!(cp, (k=k, n=n, lower=lo, upper=hi))
    end
    return (generated_by="scripts/export_demo.jl", commit=git_commit(),
            note="strip = pc_strip (rtol 1e-12), reference2d = pc_reference (rtol 1e-12); serra null where the series needs more than $(SERRA_MAX_TERMS) terms",
            methods=values, dilution=dilution, clopper_pearson=cp)
end

function main()
    t0 = time()
    m = joinpath(ROOT, "demo", "src", "data", "model.json")
    g = joinpath(ROOT, "demo", "tests", "fixtures", "golden.json")
    mkpath(dirname(m)); mkpath(dirname(g))
    write(m, json(model_data()) * "\n")
    write(g, json(golden()) * "\n")
    println("wrote ", relpath(m, ROOT), " (", round(filesize(m) / 1024; digits=1), " KiB) and ",
            relpath(g, ROOT), " (", round(filesize(g) / 1024; digits=1), " KiB) in ", round(time() - t0; digits=1), " s")
end

main()
