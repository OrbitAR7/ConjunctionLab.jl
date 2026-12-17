#!/usr/bin/env julia
# Every method on the published test cases of Serra et al. (2016), Tables 1, 3
# and 5, against this package's reference and the published values.
#
#     julia --project=. scripts/published_cases.jl
#
# Writes results/published_cases.md.

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(ROOT, "test", "published_data.jl"))

function main()
    t0 = time()
    lines = String["# Published test cases", "", "", ""]
    push!(lines, "Inputs from Serra et al. (2016), Table 1 (lengths in metres). Published values from their Table 3 " *
                 "(Chan's cases: the reference, computed by NASA with Foster's method, and the columns for Chan's and " *
                 "Alfano's methods) and Table 5 (Alfano's cases: Serra's series and the Monte Carlo reference of " *
                 "Alfano 2009). This package's reference is `pc_strip`; `pc_reference` (two-dimensional cubature) is " *
                 "shown as the difference between the two.", "")
    push!(lines, "| Case | Reference (this package) | 2-D cubature − reference | Serra series | Foster | Chan | Alfano | Published reference | Published Chan | Published Alfano |",
                 "|---|---|---|---|---|---|---|---|---|---|")
    for (name, σx, σy, R, xm, ym) in SERRA_TABLE1
        e = published_encounter(name)
        P = pc_strip(e)[1]
        Q = pc_reference(e)[1]
        s = pc_serra(e; nmax=10^8)
        rel(x) = P == 0 ? "–" : pcts(relerr(x, P))
        cells = [name, sci(P; d=8), sci(Q - P; d=2), "$(sci(s.pc; d=8)) ($(s.n) terms; $(sci(relerr(s.pc, P); d=2)))",
                 "$(sci(pc_foster(e))) ($(rel(pc_foster(e))))", "$(sci(pc_chan(e))) ($(rel(pc_chan(e))))",
                 "$(sci(pc_alfano(e))) ($(rel(pc_alfano(e))))"]
        if haskey(SERRA_TABLE3, name)
            r, c, a = SERRA_TABLE3[name]
            append!(cells, [sci(r), sci(c), sci(a)])
        else
            ser, mc = SERRA_TABLE5[name]
            append!(cells, ["$(sci(ser; d=5)) (series); $(sci(mc; d=5)) (Monte Carlo)", "–", "–"])
        end
        push!(lines, "| " * join(cells, " | ") * " |")
    end
    e5 = published_encounter("Alfano 5")
    big5 = setprecision(BigFloat, 2000) do
        σx, σy, R = big(e5.σx), big(e5.σy), big(e5.R)
        a = (big(e5.xm)^2 / σx^2 + big(e5.ym)^2 / σy^2) / 2
        b = R^2 / (σx * σy) / 2
        P = big(0)
        inner = big(0)
        for m in 0:3000
            inner += b^m / factorial(big(m))
            P += a^m / factorial(big(m)) * (1 - exp(-b) * inner)
        end
        Float64(exp(-a) * P)
    end
    append!(lines, ["",
        "Notes:",
        "",
        "- The reference reproduces the published reference column to four digits in all twelve of Chan's cases, and so do Serra's series and Foster's method.",
        "- Chan's series reproduces the published Chan column to four digits in all twelve cases, including its errors (case 1: +0.13%; case 12: −0.50%).",
        "- Alfano's method, read from Alfano (2007, Eq. 5a) as Simpson's rule on uniform steps in x, gives 0 for cases 8 and 10 as published, but is about 0.5% low in the other ten, where the published column equals the reference to four digits. Simpson's rule in the angle variable x = R sin t reproduces all ten published values, but Eq. 5a places the nodes uniformly in x. Alfano (2005), which defines the method, has not been consulted.",
        "- Serra's series in double precision for Alfano's case 5 needs $(pc_serra(e5; nmax=10^8).n) terms and differs from the reference by $(pcts(relerr(pc_serra(e5; nmax=10^8).pc, pc_strip(e5)[1]))): its recurrence has terms of both signs, and rounding grows with pR² = R²/(2σy²) ≈ $(round(Int, e5.R^2 / (2 * e5.σy^2))).",
        "- For Alfano's case 5, Serra et al. (2016, Table 5) list $(sci(1.6618e-77; d=5)) for Chan's method. Chan's series as written (Alfano 2007, Eq. 3a) evaluated in 2000-bit arithmetic gives $(sci(big5; d=5)), the same as `pc_chan` ($(sci(pc_chan(e5); d=5))). The cause of the difference is not known.",
        ""])
    lines[3] = header("published_cases.jl", time() - t0)
    out = joinpath(ROOT, "results", "published_cases.md")
    mkpath(dirname(out))
    write(out, join(lines, "\n"))
    println(join(lines, "\n"))
end

main()
