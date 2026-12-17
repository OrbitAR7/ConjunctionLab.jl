#!/usr/bin/env julia
# Regenerate every file in results/ and the demo's data and reference values.
#
#     julia --project=. scripts/reproduce_all.jl

for s in ("published_cases.jl", "approximation_accuracy.jl", "export_demo.jl")
    println("== ", s)
    run(`$(Base.julia_cmd()) --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, s))`)
end
