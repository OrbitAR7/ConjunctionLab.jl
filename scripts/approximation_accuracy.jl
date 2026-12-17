#!/usr/bin/env julia
# Accuracy of Foster's, Chan's and Alfano's methods against the reference on a
# grid in the style of Alfano (2007, Section II.B): smaller standard deviation
# 1, aspect ratio 1 to 300, hard-body radius and miss distance log-spaced, miss
# direction 0 to 90 degrees; cases with 1e-7 < P < 1e-1 and the object no
# larger than the miss distance, the region in which Alfano reports 1%.
#
#     julia --project=. scripts/approximation_accuracy.jl
#
# Writes results/approximation_accuracy.md.

include(joinpath(@__DIR__, "common.jl"))

function main()
    t0 = time()
    ARs = (1.0, 3.0, 10.0, 50.0, 300.0)
    rows = Dict{Tuple{Symbol,Float64},Vector{Float64}}()
    for AR in ARs, R in 10 .^ range(-2, 1.5; length=8), d in 10 .^ range(-2, 2; length=9), ang in (0.0, 30.0, 60.0, 90.0)
        R <= d || continue
        e = Encounter2D(d * cosd(ang), d * sind(ang), AR, 1.0, R)
        P = pc_strip(e)[1]
        1e-7 < P < 1e-1 || continue
        push!(get!(rows, (:foster_all, AR), Float64[]), abs(relerr(pc_foster(e), P)))
        R <= 1.0 && push!(get!(rows, (:foster, AR), Float64[]), abs(relerr(pc_foster(e), P)))
        push!(get!(rows, (:chan_all, AR), Float64[]), abs(relerr(pc_chan(e), P)))
        R <= 0.1 && push!(get!(rows, (:chan, AR), Float64[]), abs(relerr(pc_chan(e), P)))
        push!(get!(rows, (:alfano, AR), Float64[]), abs(relerr(pc_alfano(e), P)))
        push!(get!(rows, (:serra, AR), Float64[]), abs(relerr(pc_serra(e; nmax=10^8).pc, P)))
    end
    labels = [(:foster, "Foster, R ≤ σ_minor (Alfano's filter)"), (:foster_all, "Foster, all"),
              (:chan, "Chan, R ≤ σ_minor/10 (Alfano's filter)"), (:chan_all, "Chan, all"),
              (:alfano, "Alfano (Simpson on uniform x)"), (:serra, "Serra series, double precision")]
    lines = String["# Accuracy of the published approximations", "", header("approximation_accuracy.jl", 0.0), ""]
    push!(lines, "Largest relative error against `pc_strip`, and the number of cases above 1%, by aspect ratio " *
                 "σ_major/σ_minor. Grid: σ_minor = 1; R = 10^(-2 … 1.5), 8 values; miss distance 10^(-2 … 2), 9 values; " *
                 "miss direction 0, 30, 60, 90°; kept if R ≤ miss distance and 1e-7 < P < 1e-1 (Alfano 2007, Section II.B).", "")
    push!(lines, "| Method | " * join(["AR $(Int(a))" for a in ARs], " | ") * " |", "|---|" * repeat("---|", length(ARs)))
    for (key, lab) in labels
        cells = String[]
        for a in ARs
            v = get(rows, (key, a), Float64[])
            push!(cells, isempty(v) ? "–" : "$(pcts(maximum(v))) ($(count(>(0.01), v)) of $(length(v)) above 1%)")
        end
        push!(lines, "| $(lab) | " * join(cells, " | ") * " |")
    end
    push!(lines, "", "Alfano (2007) reports that with these filters Foster's and Chan's methods stay within 1%, and that his own method does in every case tested, at aspect ratios 1 to 500.", "")
    lines[3] = header("approximation_accuracy.jl", time() - t0)
    out = joinpath(ROOT, "results", "approximation_accuracy.md")
    write(out, join(lines, "\n"))
    println(join(lines, "\n"))
end

main()
