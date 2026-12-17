include("published_data.jl")

# Tests against the published values in published_data.jl.

"""Same value to `digits` significant digits (0 matches only 0)."""
function same_digits(x, published; digits=4)
    published == 0 && return x == 0
    return isapprox(round(x; sigdigits=digits), published; rtol=1e-12)
end

function published_case_tests()
    for (name, (ref, chan, alfano)) in SERRA_TABLE3
        e = published_encounter(name)
        P = pc_strip(e)[1]
        @test same_digits(P, ref)                       # reference column
        @test same_digits(pc_reference(e)[1], ref)
        @test same_digits(pc_serra(e).pc, ref)
        @test same_digits(pc_foster(e), ref)            # NASA's reference used Foster's method
        @test same_digits(pc_chan(e), chan)             # Chan's approximation, including its errors
        if alfano == 0
            @test pc_alfano(e) == 0                     # the published method returns 0 here too
        else
            # Not to 4 digits: see docs/methods.md. Within Alfano's stated 1% instead.
            @test isapprox(pc_alfano(e), alfano; rtol=0.01)
        end
    end
    # Table 5: Serra's series agrees with ours to 4 digits for case 3; for case 5
    # our value rounds to 4.4510e-2 against their 4.4509e-2 (difference 2e-5
    # relative, below the precision of the table entry ±1 in the last digit).
    @test same_digits(pc_strip(published_encounter("Alfano 3"))[1], SERRA_TABLE5["Alfano 3"][1]; digits=5)
    @test isapprox(pc_strip(published_encounter("Alfano 5"))[1], SERRA_TABLE5["Alfano 5"][1]; atol=1.5e-6)
end
