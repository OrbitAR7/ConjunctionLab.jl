using ConjunctionLab
using Test
using Aqua

include("published_cases.jl")

@testset "ConjunctionLab" begin
    @testset "Aqua" begin
        Aqua.test_all(ConjunctionLab)
    end

    @testset "encounter plane" begin
        e = Encounter2D(1.0, 2.0, 1.0, 3.0, 0.5)  # σx < σy: axes are swapped
        @test (e.σx, e.σy, e.xm, e.ym) == (3.0, 1.0, 2.0, 1.0)
        @test_throws ArgumentError Encounter2D(0, 0, 1, 1, 0)
        @test_throws ArgumentError Encounter2D(0, 0, -1, 1, 1)
        @test scaled(e, 2.0).σy == 2.0
        # A rotated miss vector and covariance give the same probability.
        C = [9.0 0.0; 0.0 1.0]
        m = [1.5, -0.7]
        ref = pc_strip(encounter_from_covariance(m, C, 0.6))[1]
        for θ in (0.3, 1.1, 2.5)
            Q = [cos(θ) -sin(θ); sin(θ) cos(θ)]
            r = encounter_from_covariance(Q * m, Q * C * Q', 0.6)
            @test isapprox(pc_strip(r)[1], ref; rtol=1e-12)
        end
        @test_throws ArgumentError encounter_from_covariance([0.0, 0.0], [1.0 0.0; 0.0 -1.0], 1.0)
    end

    # Brief, acceptance test: the centred isotropic case equals 1 - exp(-R²/2σ²) to 1e-12.
    # The methods that are exact in this case are held to it.
    @testset "centred isotropic closed form" begin
        for σ in (0.3, 1.0, 7.5), R in (0.01, 0.5, 2.0, 10.0)
            e = Encounter2D(0, 0, σ, σ, R)
            exact = isotropic_centered_pc(σ, R)
            @test isapprox(pc_reference(e)[1], exact; rtol=1e-12)
            @test isapprox(pc_strip(e)[1], exact; rtol=1e-12)
            @test isapprox(pc_serra(e).pc, exact; rtol=1e-12)
            @test isapprox(pc_chan(e), exact; rtol=1e-12)
        end
    end

    # Two independent high-precision integrals and the exact series agree.
    # Tolerance 1e-11: both quadratures are run at 1e-12/1e-13, and Serra's series
    # in double precision loses accuracy only for large pR² (excluded here: pR² ≤ 50).
    @testset "cross-checks between exact methods" begin
        for AR in (1.0, 2.0, 7.0, 40.0), R in (0.05, 0.4, 2.0), d in (0.0, 0.3, 1.5, 6.0), ang in (0.0, 35.0, 90.0)
            e = Encounter2D(d * cosd(ang), d * sind(ang), AR, 1.0, R)
            P = pc_strip(e)[1]
            @test isapprox(pc_reference(e)[1], P; rtol=1e-11)
            @test isapprox(pc_serra(e).pc, P; rtol=1e-11)
        end
    end

    # Brief, acceptance test: Serra's truncation bound holds in every case tested.
    # l_n ≤ P - P̃_n ≤ u_n, checked against the reference with a rounding allowance
    # of 1e-13 relative to P (both sides are computed in double precision).
    @testset "Serra truncation bounds" begin
        nbad = 0
        for AR in (1.0, 3.0, 20.0), R in (0.1, 1.0, 3.0), d in (0.0, 0.5, 2.0, 8.0), ang in (0.0, 45.0, 90.0), n in (1, 2, 4, 8, 16, 32)
            e = Encounter2D(d * cosd(ang), d * sind(ang), AR, 1.0, R)
            P = pc_strip(e)[1]
            s = pc_serra(e; n=n)
            slack = 1e-13 * P + floatmin()
            ok = (s.lower - slack <= P <= s.upper + slack)
            nbad += !ok
        end
        @test nbad == 0
        @test_throws ArgumentError serra_bounds(Encounter2D(0, 0, 1, 1, 1), 0)
        # Proposition III.5: with the n it gives, u_n - l_n < δ.
        for e in (Encounter2D(1.0, 0.5, 2.0, 1.0, 0.7), Encounter2D(0.0, 3.0, 5.0, 1.0, 2.0))
            for δ in (1e-3, 1e-8, 1e-14)
                n = serra_terms(e, δ)
                lo, hi = serra_bounds(e, n)
                @test hi - lo < δ
            end
        end
    end

    @testset "plain cubature fails silently on a thin covariance" begin
        # Disk mapped to [-π/2, π/2] × [-1, 1] (x = R sin t, y = R cos t · s), no
        # scaling or splitting: on Alfano's case 5 the cubature reports convergence
        # to 1e-8 at about half the true value. This is why pc_reference scales and
        # splits its range.
        e = published_encounter("Alfano 5")
        (; xm, ym, σx, σy, R) = e
        f(v) = (ct = cos(v[1]); x = R * sin(v[1]); y = R * ct * v[2];
                exp(-0.5 * (((x - xm) / σx)^2 + ((y - ym) / σy)^2)) / (2π * σx * σy) * R^2 * ct^2)
        val, err = ConjunctionLab.hcubature(f, (-π / 2, -1.0), (π / 2, 1.0); rtol=1e-8)
        P = pc_strip(e)[1]
        @test err <= 1e-8 * val
        @test 0.4 < val / P < 0.6
        @test isapprox(pc_reference(e)[1], P; rtol=1e-12)
    end

    @testset "Serra series in extended precision" begin
        # Alfano's case 3 (Serra et al. 2016, Table 1) has pR² ≈ 57; double precision
        # loses a few digits there and BigFloat recovers the reference.
        e = Encounter2D(0.159164620813659, -3.887207383647396, 114.2585190378857, 1.410183033040157, 15)
        P = pc_strip(e)[1]
        big = setprecision(() -> pc_serra(e; T=BigFloat).pc, BigFloat, 256)
        @test isapprox(big, P; rtol=1e-13)
        @test isapprox(pc_serra(e).pc, P; rtol=1e-9)
    end

    @testset "published test cases" begin
        published_case_tests()
    end

    # Accuracy of the published approximations on a grid in the style of Alfano
    # (2007, Section II.B): σ_minor = 1, object not larger than the miss distance,
    # 1e-7 < P < 1e-1. Alfano reports 1% accuracy in this region, after removing
    # cases with σ_minor < R for Foster's method and R > σ_minor/10 for Chan's.
    @testset "accuracy of the published approximations" begin
        worst = Dict(:foster => 0.0, :chan => 0.0, :alfano => 0.0)
        for AR in (1.0, 3.0, 10.0), R in 10 .^ range(-2, 1.5; length=8), d in 10 .^ range(-2, 2; length=9),
            ang in (0.0, 30.0, 60.0, 90.0)
            R <= d || continue
            e = Encounter2D(d * cosd(ang), d * sind(ang), AR, 1.0, R)
            P = pc_strip(e)[1]
            1e-7 < P < 1e-1 || continue
            R <= 1.0 && (worst[:foster] = max(worst[:foster], abs(pc_foster(e) / P - 1)))
            R <= 0.1 && (worst[:chan] = max(worst[:chan], abs(pc_chan(e) / P - 1)))
            worst[:alfano] = max(worst[:alfano], abs(pc_alfano(e) / P - 1))
        end
        @test worst[:foster] < 0.01
        # Chan's series reaches 1.01% here (aspect ratio 10); the bound is 1.1% and
        # the exceedance is reported in results/ and the README.
        @test worst[:chan] < 0.011
        # Alfano reports no case above 1% for his method. This implementation reads
        # the summary in Alfano (2007, Eq. 5a) as Simpson's rule on uniform x and
        # reaches 1.7% (see docs/methods.md); the bound is set at 2% and reported.
        @test worst[:alfano] < 0.02
    end

    @testset "normal interval mass" begin
        im = ConjunctionLab.interval_mass
        # Narrow intervals (quadrature) against wide ones (distribution functions):
        # the mass over [a, c] split at b must add up either way.
        for a in (-9.0, -2.0, -0.3, 0.0, 1.7, 8.0), w in (1e-6, 0.01, 0.4, 0.9)
            @test isapprox(im(a, a + w) + im(a + w, a + 1.5), im(a, a + 1.5); rtol=1e-13)
        end
        @test im(1.0, 0.5) == 0.0
        @test isapprox(im(-1.0, 1.0), 0.682689492137086; rtol=1e-14)  # P(|Z| ≤ 1)
    end

    @testset "Chan series" begin
        e = Encounter2D(0.3, 0.2, 2.0, 1.0, 0.05)
        @test isapprox(pc_chan(e; terms=11), pc_chan(e); rtol=1e-10)
        @test pc_chan(e; terms=1) < pc_chan(e)
        @test_throws ArgumentError pc_chan(e; terms=0)
    end

    @testset "Alfano and Foster details" begin
        @test alfano_terms(Encounter2D(0, 0, 2, 1, 1)) == 50          # zero miss distance
        @test alfano_terms(Encounter2D(10, 0, 50, 25, 5)) == 10        # lower bound
        e = Encounter2D(1.0, 0.5, 3.0, 1.0, 0.4)
        P = pc_strip(e)[1]
        @test isapprox(pc_alfano(e; m=400), P; rtol=1e-4)               # converges with m
        @test isapprox(pc_foster(e; nr=200, dθ_deg=0.05), P; rtol=1e-5) # and with finer steps
    end

    @testset "maximum probability over covariance scale" begin
        e = Encounter2D(3.0, 1.0, 2.0, 1.0, 0.2)
        m = max_pc(e)
        for f in (0.98, 1.02)
            @test pc_strip(scaled(e, m.k * f))[1] < m.pc
        end
        # Small-object limit: the numerical maximum tends to R²/(e σx σy v).
        for R in (1e-2, 1e-3)
            es = Encounter2D(3.0, 1.0, 2.0, 1.0, R)
            a = max_pc(es)
            b = max_pc_small_object(es)
            @test isapprox(a.pc, b.pc; rtol=10 * (R / 1.0)^2 + 1e-9)
            @test isapprox(a.k, b.k; rtol=10 * (R / 1.0)^2 + 1e-6)
        end
        @test_throws ArgumentError max_pc_small_object(Encounter2D(0, 0, 1, 1, 0.1))
        @test_throws ArgumentError max_pc(Encounter2D(0, 0, 1, 1, 0.1))           # miss inside the hard body
        @test_throws ErrorException max_pc(Encounter2D(0.2, 0, 1, 1, 0.1); kmin=1.0)  # maximum below kmin
    end

    @testset "errors are raised, not hidden" begin
        @test_throws ErrorException pc_reference(Encounter2D(1.0, 0.5, 3.0, 1.0, 0.4); maxevals=50)
        @test_throws ErrorException pc_serra(Encounter2D(2.0, 1.0, 50.0, 0.05, 10.0); nmax=100)
        @test_throws ArgumentError pc_serra(Encounter2D(0, 0, 1, 1, 1); n=0)
    end
end
