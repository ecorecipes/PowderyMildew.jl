@testset "fungicide and added inoculum" begin
    @testset "fungicide schedule" begin
        s = FungicideSchedule([20.0, 10.0]; efficacy = 0.8, decay = 5.0)
        @test s(9.99) == 1.0                                   # before the first application
        @test s(10.0) ≈ 0.2
        @test s(15.0) ≈ 1 - 0.8exp(-1)
        @test s(20.0) ≈ 0.2                                    # the latest application counts
        @test s(30.0) ≈ 1 - 0.8exp(-2)
        @test_throws ArgumentError FungicideSchedule([1.0]; efficacy = 1.5, decay = 5.0)
        @test_throws ArgumentError FungicideSchedule([1.0]; efficacy = 0.5, decay = 0.0)
        # it scales the force of infection: no infection at all under full efficacy forever
        p = MildewParameters(; b_c = 0.0, b_a = 0.0, b_ext = 0.1)
        full = FungicideSchedule([0.0]; efficacy = 1.0, decay = 1.0e9)
        sol = solve(MildewProblem(p, SeasonForcing(; tspan = (0.0, 30.0), leaves0 = 1.0, weather = full), 0.0))
        @test incidence(sol, 1, 30.0) < 1.0e-6
        late = FungicideSchedule([0.5]; efficacy = 1.0, decay = 1.0e9)   # unprotected for half a day
        sol = solve(
            MildewProblem(
                p, SeasonForcing(;
                    tspan = (0.0, 30.0), leaves0 = 1.0, weather = late,
                    tstops = [0.5]
                ), 0.0
            )
        )
        @test incidence(sol, 1, 30.0) ≈ 1 - exp(-0.05) rtol = 1.0e-6
        none = solve(MildewProblem(p, SeasonForcing(; tspan = (0.0, 30.0), leaves0 = 1.0), 0.0))
        @test incidence(none, 1, 30.0) ≈ 1 - exp(-3.0) rtol = 1.0e-8
    end

    @testset "an inoculation infects a share 1 - exp(-dose f)" begin
        p = MildewParameters(; b_c = 0.0, b_a = 0.0)          # K = 1, L = 0: [U M I Z C W]
        f = SeasonForcing(; tspan = (0.0, 30.0), leaves0 = 1.0, weather = t -> 0.5, inoculations = [(10.0, 0.7)])
        sol = solve(MildewProblem(p, f, 0.0))
        @test sol(1, 5.0)[1] ≈ 1.0
        @test sol(1, 20.0)[1] ≈ exp(-0.35) rtol = 1.0e-10
        @test sol(1, 20.0)[3] ≈ 1 - exp(-0.35) rtol = 1.0e-10
        @test 10.0 in f.tstops
        two = solve(
            MildewProblem(
                p, SeasonForcing(;
                    tspan = (0.0, 30.0), leaves0 = 1.0,
                    inoculations = [(15.0, 0.4), (10.0, 0.3)]
                ), 0.0
            )
        )
        @test two(1, 30.0)[1] ≈ exp(-0.7) rtol = 1.0e-10
    end

    @testset "inoculated leaves enter the latent stage; mature leaves at ε" begin
        p = MildewParameters(; b_c = 0.0, b_a = 0.0, tau_s = 5.0, K = 2, epsilon = 0.2, latent = 1.0e6, L = 2)
        f = SeasonForcing(; tspan = (0.0, 40.0), leaves0 = 1.0, inoculations = [(30.0, 1.0)])
        sol = solve(MildewProblem(p, f, 0.0))
        before, after = sol(1, 30.0 - 1.0e-9), sol(1, 30.0 + 1.0e-9)   # leaves age at 0.4 per day
        young_before, mature_before = before[1] + before[2], before[3]
        @test after[1] + after[2] ≈ young_before * exp(-1) rtol = 1.0e-6
        @test after[3] ≈ mature_before * exp(-0.2) rtol = 1.0e-6
        infected = young_before * (1 - exp(-1)) + mature_before * (1 - exp(-0.2))
        @test after[4] ≈ infected rtol = 1.0e-5                  # first latent stage
        @test leaf_area(sol, 1, 40.0) ≈ 1.0 rtol = 1.0e-9         # leaves are conserved
    end

    @testset "argument checks" begin
        @test_throws ArgumentError SeasonForcing(; tspan = (0.0, 10.0), inoculations = [(0.0, 1.0)])
        @test_throws ArgumentError SeasonForcing(; tspan = (0.0, 10.0), inoculations = [(10.0, 1.0)])
        @test_throws ArgumentError SeasonForcing(; tspan = (0.0, 10.0), inoculations = [(5.0, -1.0)])
        p = MildewParameters(; b_c = 0.1, b_a = 0.1)
        f = SeasonForcing(; tspan = (0.0, 10.0), leaves0 = 1.0, inoculations = [(5.0, 1.0)])
        @test_throws ArgumentError SpatialMildewProblem(
            p, Landscape(ones(2, 2); cellsize = 1.0),
            Dispersal(; rho = 0.1, ell = 1.0), f, 0.1
        )
    end
end

@testset "temperature-dependent latent period" begin
    @test degree_day_rate(20.0; base = 5.0, reference = 20.0) == 1.0
    @test degree_day_rate(12.5; base = 5.0, reference = 20.0) ≈ 0.5
    @test degree_day_rate(3.0; base = 5.0, reference = 20.0) == 0.0
    @test_throws ArgumentError degree_day_rate(10.0; base = 20.0, reference = 20.0)

    # a constant rate d is the same model with latent period latent / d
    common = (; b_c = 0.3, b_a = 0.0, b_ext = 0.01, tau_s = 20.0, K = 2, epsilon = 0.1, L = 3, gamma_I = 0.05)
    slow = solve(
        MildewProblem(
            MildewParameters(; common..., latent = 8.0),
            SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0, development = t -> 0.5), 0.0
        )
    )
    ref = solve(
        MildewProblem(
            MildewParameters(; common..., latent = 16.0),
            SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0), 0.0
        )
    )
    @test slow(1, 60.0) ≈ ref(1, 60.0) rtol = 1.0e-6
    @test visible_incidence(slow, 1, 40.0) ≈ visible_incidence(ref, 1, 40.0) rtol = 1.0e-6
    # no development: inoculated leaves stay in the first latent stage until it resumes
    p = MildewParameters(; b_c = 0.0, b_a = 0.0, latent = 2.0, L = 2)   # [U M E1 E2 I Z C W]
    f = SeasonForcing(;
        tspan = (0.0, 30.0), leaves0 = 1.0, inoculations = [(5.0, 1.0)],
        development = t -> t < 20 ? 0.0 : 1.0, tstops = [20.0]
    )
    sol = solve(MildewProblem(p, f, 0.0))
    @test sol(1, 19.0)[3] ≈ 1 - exp(-1) rtol = 1.0e-9
    @test sol(1, 19.0)[5] == 0.0
    @test sol(1, 30.0)[5] > 0.9 * (1 - exp(-1))                      # sporulating soon after day 20
    # the spatial model uses the same development rate
    q = MildewParameters(; common..., latent = 8.0)
    g = SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0, development = t -> 0.5 + 0.01t)
    ssol = solve(SpatialMildewProblem(q, Landscape(ones(1, 2); cellsize = 1.0), Dispersal(; rho = 0.0, ell = 1.0), g, 0.0))
    nsol = solve(MildewProblem(q, g, 0.0))
    @test incidence(ssol, 1, 60.0) ≈ fill(incidence(nsol, 1, 60.0), 2) rtol = 1.0e-6
end

@testset "shedding of diseased leaves" begin
    @test MildewParameters(; b_c = 0.1, b_a = 1.0).shed == 0.0
    @test_throws ArgumentError MildewParameters(; b_c = 0.1, b_a = 1.0, shed = -0.01)
    @test_throws ArgumentError MildewParameters(; b_c = 0.1, b_a = 1.0, shed = Inf)

    # one inoculation on day 1 and no further infection: with s = t - 1 and I0 = 1 - e^-1,
    # I = I0 e^{-(γ+δ)s}, Z = I0 e^{-δs}(1 - e^{-γs}), leaves = 1 - I0 + I0 e^{-δs}
    γ, δ = 0.1, 0.05
    p = MildewParameters(; b_c = 0.0, b_a = 0.0, gamma_I = γ, shed = δ)   # [U M I Z C W]
    f = SeasonForcing(; tspan = (0.0, 40.0), leaves0 = 1.0, inoculations = [(1.0, 1.0)])
    sol = solve(MildewProblem(p, f, 0.0); abstol = 1.0e-12, reltol = 1.0e-10)
    I0 = 1 - exp(-1)
    for t in (5.0, 11.0, 30.0)
        s = t - 1
        @test sol(1, t)[3] ≈ I0 * exp(-(γ + δ) * s) rtol = 1.0e-7
        @test sol(1, t)[4] ≈ I0 * exp(-δ * s) * (1 - exp(-γ * s)) rtol = 1.0e-7
        @test leaf_area(sol, 1, t) ≈ 1 - I0 + I0 * exp(-δ * s) rtol = 1.0e-7
        @test visible_incidence(sol, 1, t) ≈ I0 * exp(-δ * s) / (1 - I0 + I0 * exp(-δ * s)) rtol = 1.0e-7
    end
    # so the visibly diseased share falls, where without shedding it stays at I0
    keep = solve(MildewProblem(MildewParameters(; b_c = 0.0, b_a = 0.0, gamma_I = γ), f, 0.0))
    @test visible_incidence(keep, 1, 30.0) ≈ I0 rtol = 1.0e-6
    @test visible_incidence(sol, 1, 30.0) < visible_incidence(sol, 1, 5.0)

    # the spatial model sheds the same way
    q = MildewParameters(;
        b_c = 0.3, b_a = 0.0, b_ext = 0.01, tau_s = 20.0, K = 2, epsilon = 0.1, latent = 8.0,
        L = 3, gamma_I = 0.05, shed = 0.03
    )
    g = SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0)
    ssol = solve(SpatialMildewProblem(q, Landscape(ones(1, 2); cellsize = 1.0), Dispersal(; rho = 0.0, ell = 1.0), g, 0.0))
    nsol = solve(MildewProblem(q, g, 0.0))
    @test incidence(ssol, 1, 60.0) ≈ fill(incidence(nsol, 1, 60.0), 2) rtol = 1.0e-6
    @test visible_incidence(ssol, 1, 60.0) ≈ fill(visible_incidence(nsol, 1, 60.0), 2) rtol = 1.0e-6
end

@testset "shedding that rises with severity, and a shedding forcing" begin
    @test MildewParameters(; b_c = 0.1, b_a = 1.0).shed_severity == 0.0
    @test_throws ArgumentError MildewParameters(; b_c = 0.1, b_a = 1.0, shed_severity = -0.1)
    @test_throws ArgumentError MildewParameters(; b_c = 0.1, b_a = 1.0, shed_severity = NaN)

    # one inoculation on day 1, no further infection and no end to sporulation (γ = 0): with
    # healthy leaves h = 1 - I0 and δ = a I/(h + I), I' = -a I²/(h + I), so
    # h/I - log I = h/I0 - log I0 + a s with s = t - 1
    a = 0.2
    p = MildewParameters(; b_c = 0.0, b_a = 0.0, shed_severity = a)   # [U M I Z C W]
    f = SeasonForcing(; tspan = (0.0, 40.0), leaves0 = 1.0, inoculations = [(1.0, 1.0)])
    sol = solve(MildewProblem(p, f, 0.0); abstol = 1.0e-12, reltol = 1.0e-10)
    I0 = 1 - exp(-1)
    h = 1 - I0
    for t in (5.0, 20.0, 40.0)
        It = sol(1, t)[3]
        @test h / It - log(It) ≈ h / I0 - log(I0) + a * (t - 1) rtol = 1.0e-7
        @test leaf_area(sol, 1, t) ≈ h + It rtol = 1.0e-9
    end

    # the forcing multiplies both terms: s = 1/2 is the same as halving shed and shed_severity
    common = (;
        b_c = 0.3, b_a = 0.0, b_ext = 0.01, tau_s = 20.0, K = 2, epsilon = 0.1, latent = 8.0, L = 3,
        gamma_I = 0.05,
    )
    g(s) = SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0, shedding = s)
    half = solve(MildewProblem(MildewParameters(; common..., shed = 0.02, shed_severity = 0.1), g(t -> 0.5), 0.0))
    ref = solve(MildewProblem(MildewParameters(; common..., shed = 0.01, shed_severity = 0.05), g(t -> 1.0), 0.0))
    @test half(1, 60.0) ≈ ref(1, 60.0) rtol = 1.0e-6
    # s = 0 switches shedding off; no shedding until day 20, then shedding
    none = solve(MildewProblem(MildewParameters(; common...), g(t -> 1.0), 0.0))
    off = solve(MildewProblem(MildewParameters(; common..., shed = 0.02, shed_severity = 0.1), g(t -> 0.0), 0.0))
    @test off(1, 60.0) ≈ none(1, 60.0) rtol = 1.0e-6
    late = solve(
        MildewProblem(
            MildewParameters(; common..., shed_severity = 0.5),
            SeasonForcing(;
                tspan = (0.0, 60.0), leaves0 = 1.0, shedding = t -> t < 20 ? 0.0 : 1.0,
                tstops = [20.0]
            ), 0.0
        )
    )
    @test late(1, 19.0) ≈ none(1, 19.0) rtol = 1.0e-6
    @test leaf_area(late, 1, 60.0) < leaf_area(none, 1, 60.0)

    # the spatial model sheds the same way
    q = MildewParameters(; common..., shed = 0.01, shed_severity = 0.2)
    s = SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0, shedding = t -> 0.5 + 0.01t)
    ssol = solve(SpatialMildewProblem(q, Landscape(ones(1, 2); cellsize = 1.0), Dispersal(; rho = 0.0, ell = 1.0), s, 0.0))
    nsol = solve(MildewProblem(q, s, 0.0))
    @test visible_incidence(ssol, 1, 60.0) ≈ fill(visible_incidence(nsol, 1, 60.0), 2) rtol = 1.0e-6
    @test leaf_area(ssol, 1, 60.0) ≈ fill(leaf_area(nsol, 1, 60.0), 2) rtol = 1.0e-6
end

@testset "shedding with a power of severity" begin
    @test MildewParameters(; b_c = 0.1, b_a = 1.0).shed_power == 1.0
    @test_throws ArgumentError MildewParameters(; b_c = 0.1, b_a = 1.0, shed_power = 0.0)
    @test_throws ArgumentError MildewParameters(; b_c = 0.1, b_a = 1.0, shed_power = Inf)
    # as above with δ = a (I/(h + I))², I' = -a I³/(h + I)², so
    # h²/(2I²) + 2h/I - log I = (the same at I0) + a s
    a = 0.2
    p = MildewParameters(; b_c = 0.0, b_a = 0.0, shed_severity = a, shed_power = 2.0)
    f = SeasonForcing(; tspan = (0.0, 40.0), leaves0 = 1.0, inoculations = [(1.0, 1.0)])
    sol = solve(MildewProblem(p, f, 0.0); abstol = 1.0e-12, reltol = 1.0e-10)
    I0 = 1 - exp(-1)
    h = 1 - I0
    F(I) = h^2 / (2I^2) + 2h / I - log(I)
    for t in (5.0, 20.0, 40.0)
        @test F(sol(1, t)[3]) ≈ F(I0) + a * (t - 1) rtol = 1.0e-7
    end
    # a power above 1 sheds less at the same rate, since D < 1
    lin = solve(MildewProblem(MildewParameters(; b_c = 0.0, b_a = 0.0, shed_severity = a), f, 0.0))
    @test leaf_area(sol, 1, 40.0) > leaf_area(lin, 1, 40.0)
end

@testset "leaf cohorts" begin
    common = (;
        b_c = 0.3, b_a = 1.0, b_ext = 0.01, tau_s = 20.0, K = 2, epsilon = 0.1, latent = 8.0, L = 3,
        gamma_I = 0.05, c_w = 0.5,
    )
    first_flush, later = FlushProduction([100.0], [5.0], [0.6]), FlushProduction([140.0, 170.0], [6.0, 8.0], [0.3, 0.1])
    both = FlushProduction([100.0, 140.0, 170.0], [5.0, 6.0, 8.0], [0.6, 0.3, 0.1])
    release = ReleaseHazard(; rate = 0.2, optimum = 110.0, curvature = -0.003)
    season(prod) = SeasonForcing(;
        tspan = (90.0, 280.0), production = prod, release, gate = t -> t ≥ 240 ? 1.0 : 0.0,
        inoculations = [(120.0, 0.3)], tstops = [120.0]
    )
    one = solve(MildewProblem(MildewParameters(; common..., shed = 0.01), fill(season(both), 2), 0.05))
    # with equal shedding weights and a shedding rate that does not depend on D, two cohorts sum
    # to the one-cohort model
    two = solve(
        MildewProblem(
            MildewParameters(; common..., shed = 0.01, cohorts = 2),
            fill(season((first_flush, later)), 2), 0.05
        )
    )
    for s in 1:2, t in (115.0, 150.0, 200.0, 280.0)
        @test leaf_area(two, s, t) ≈ leaf_area(one, s, t) rtol = 1.0e-6
        @test visible_incidence(two, s, t) ≈ visible_incidence(one, s, t) rtol = 1.0e-6
        @test incidence(two, s, t) ≈ incidence(one, s, t) rtol = 1.0e-6
        @test leaf_area(two, s, t; cohort = 1) + leaf_area(two, s, t; cohort = 2) ≈ leaf_area(two, s, t) rtol = 1.0e-10
    end
    @test winter_inoculum(two) ≈ winter_inoculum(one) rtol = 1.0e-6
    @test length(two(1, 100.0)) == 2 * (2 + 1 + 3 + 2) + 2
    # a single production function feeds the first cohort only
    lone = solve(MildewProblem(MildewParameters(; common..., cohorts = 2), season(both), 0.05))
    @test leaf_area(lone, 1, 280.0; cohort = 2) == 0.0
    @test visible_incidence(lone, 1, 200.0) ≈ visible_incidence(
        solve(MildewProblem(MildewParameters(; common...), season(both), 0.05)), 1, 200.0
    ) rtol = 1.0e-6

    # shedding of the later cohort only: the first keeps all its leaves
    q = MildewParameters(; common..., shed_severity = 0.2, cohorts = 2, cohort_shedding = [0.0, 1.0])
    late = solve(MildewProblem(q, season((first_flush, later)), 0.05))
    keep = solve(MildewProblem(MildewParameters(; common..., cohorts = 2), season((first_flush, later)), 0.05))
    @test leaf_area(late, 1, 280.0; cohort = 1) ≈ leaf_area(keep, 1, 280.0; cohort = 1) rtol = 1.0e-6
    @test leaf_area(late, 1, 280.0; cohort = 2) < leaf_area(keep, 1, 280.0; cohort = 2) - 1.0e-3
    @test 0 < visible_incidence(late, 1, 200.0; cohort = 2) < 1

    # the spatial model has the same cohorts
    g = SeasonForcing(; tspan = (90.0, 280.0), production = (first_flush, later), release)
    ssol = solve(SpatialMildewProblem(q, Landscape(ones(1, 2); cellsize = 1.0), Dispersal(; rho = 0.0, ell = 1.0), g, 0.05))
    nsol = solve(MildewProblem(q, g, 0.05))
    @test visible_incidence(ssol, 1, 200.0; cohort = 2) ≈ fill(visible_incidence(nsol, 1, 200.0; cohort = 2), 2) rtol = 1.0e-6
    @test leaf_area(ssol, 1, 280.0) ≈ fill(leaf_area(nsol, 1, 280.0), 2) rtol = 1.0e-6

    @test_throws ArgumentError MildewParameters(; common..., cohorts = 0)
    @test_throws ArgumentError MildewParameters(; common..., cohorts = 2, cohort_shedding = [1.0])
    @test_throws ArgumentError MildewParameters(; common..., cohorts = 2, cohort_shedding = [1.0, -1.0])
    @test_throws ArgumentError MildewProblem(MildewParameters(; common...), season((first_flush, later)), 0.0)
    @test_throws ArgumentError leaf_area(late, 1, 200.0; cohort = 3)
end

@testset "colony spread on diseased leaves" begin
    common = (;
        b_c = 0.3, b_a = 1.0, b_ext = 0.01, tau_s = 20.0, K = 2, epsilon = 0.1, latent = 8.0, L = 3,
        gamma_I = 0.05, c_w = 0.5, shed_severity = 0.1, cohorts = 2, cohort_shedding = [0.0, 1.0],
    )
    prod = (FlushProduction([100.0], [5.0], [0.6]), FlushProduction([140.0, 170.0], [6.0, 8.0], [0.3, 0.1]))
    release = ReleaseHazard(; rate = 0.2, optimum = 110.0, curvature = -0.003)
    g = SeasonForcing(;
        tspan = (90.0, 280.0), production = prod, release, gate = t -> t ≥ 240 ? 1.0 : 0.0,
        inoculations = [(120.0, 0.3)], tstops = [120.0]
    )
    base = solve(MildewProblem(MildewParameters(; common...), fill(g, 2), 0.05))
    # the default adds no state and reports the visible share
    @test length(base(1, 100.0)) == 2 * (2 + 1 + 3 + 2) + 2
    @test infected_area(base, 2, 200.0) == visible_incidence(base, 2, 200.0)
    @test infected_area(base, 1, 200.0; cohort = 2) == visible_incidence(base, 1, 200.0; cohort = 2)

    # spread changes the area covered, nothing else
    spread = solve(MildewProblem(MildewParameters(; common..., cover0 = 0.3, cover_rate = 0.05), fill(g, 2), 0.05))
    @test length(spread(1, 100.0)) == 2 * (2 + 1 + 3 + 2) + 2 + 2
    for s in 1:2, t in (130.0, 200.0, 280.0)
        @test visible_incidence(spread, s, t) ≈ visible_incidence(base, s, t) rtol = 1.0e-6
        @test leaf_area(spread, s, t) ≈ leaf_area(base, s, t) rtol = 1.0e-6
        @test 0.3 * visible_incidence(spread, s, t) - 1.0e-9 ≤ infected_area(spread, s, t) ≤ visible_incidence(spread, s, t) + 1.0e-9
        @test infected_area(spread, s, t; cohort = 1) ≤ visible_incidence(spread, s, t; cohort = 1) + 1.0e-9
    end
    @test winter_inoculum(spread) ≈ winter_inoculum(base) rtol = 1.0e-6
    # cover grows with the age of the infections: the covered share of diseased leaves rises
    share(t) = infected_area(spread, 1, t) / visible_incidence(spread, 1, t)
    @test share(150.0) < share(200.0) < share(280.0)

    # without spread the cover stays at cover0, with shedding, cohorts and inoculation
    fixed = solve(MildewProblem(MildewParameters(; common..., cover0 = 0.4), fill(g, 2), 0.05))
    for s in 1:2, t in (130.0, 200.0, 280.0), c in (nothing, 1, 2)
        @test infected_area(fixed, s, t; cohort = c) ≈ 0.4 * visible_incidence(base, s, t; cohort = c) rtol = 1.0e-6
    end
    # fast spread covers diseased leaves almost at once
    fast = solve(MildewProblem(MildewParameters(; common..., cover0 = 0.3, cover_rate = 50.0), g, 0.05))
    @test infected_area(fast, 1, 200.0) ≈ visible_incidence(base, 1, 200.0) rtol = 1.0e-2

    # closed form: one cohort, no maturation or latency, constant force b on leaves all present,
    # so V = 1 - exp(-b t) and A' = σ₀ b exp(-b t) + r (V - A)
    b, r, σ0 = 0.1, 0.05, 0.3
    p = MildewParameters(; b_c = 0.0, b_a = 0.0, b_ext = b, cover0 = σ0, cover_rate = r)
    sol = solve(MildewProblem(p, SeasonForcing(; tspan = (0.0, 40.0), leaves0 = 1.0), 0.0))
    c = (σ0 * b - r) / (r - b)
    for t in (5.0, 10.0, 40.0)
        @test infected_area(sol, 1, t) ≈ 1 + c * exp(-b * t) - (1 + c) * exp(-r * t) rtol = 1.0e-8
    end
    # leaves that sporulate at once (L = 0) are covered σ₀ when inoculated
    p0 = MildewParameters(; b_c = 0.0, b_a = 0.0, cover0 = 0.4)
    f0 = SeasonForcing(; tspan = (0.0, 30.0), leaves0 = 1.0, inoculations = [(10.0, 0.7)])
    s0 = solve(MildewProblem(p0, f0, 0.0))
    @test infected_area(s0, 1, 20.0) ≈ 0.4 * (1 - exp(-0.7)) rtol = 1.0e-10

    # the spatial model has the same cover
    h = SeasonForcing(; tspan = (90.0, 280.0), production = prod, release)
    q = MildewParameters(; common..., cover0 = 0.3, cover_rate = 0.05)
    ssol = solve(SpatialMildewProblem(q, Landscape(ones(1, 2); cellsize = 1.0), Dispersal(; rho = 0.0, ell = 1.0), h, 0.05))
    nsol = solve(MildewProblem(q, h, 0.05))
    @test infected_area(ssol, 1, 250.0) ≈ fill(infected_area(nsol, 1, 250.0), 2) rtol = 1.0e-6
    @test infected_area(ssol, 1, 250.0; cohort = 2) ≈ fill(infected_area(nsol, 1, 250.0; cohort = 2), 2) rtol = 1.0e-6

    @test_throws ArgumentError MildewParameters(; common..., cover0 = 0.0)
    @test_throws ArgumentError MildewParameters(; common..., cover0 = 1.5)
    @test_throws ArgumentError MildewParameters(; common..., cover0 = 0.5, cover_rate = -1.0)
    @test_throws ArgumentError MildewParameters(; common..., cover0 = 0.5, cover_rate = Inf)
    @test_throws ArgumentError infected_area(spread, 1, 200.0; cohort = 3)
end
