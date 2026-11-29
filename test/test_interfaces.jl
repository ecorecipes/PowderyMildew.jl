using EcologicalInterfaces: AbstractEcologicalAction, NoIntervention, no_intervention,
                            with_parameters, apply_action, simulate, outcome
using Random: Xoshiro

@testset "EcologicalInterfaces adapter" begin
    @testset "MildewProblem" begin
        p = MildewParameters(; b_c = 0.2, b_a = 0.5, b_ext = 0.01, gamma_I = 0.05, c_w = 1.0)
        f = SeasonForcing(; tspan = (0.0, 60.0), leaves0 = 1.0,
                          release = ReleaseHazard(; rate = 0.1, optimum = 20.0, curvature = -0.01))
        prob = MildewProblem(p, f, 0.2)

        # with_parameters does not mutate prob
        p2 = with_parameters(prob, (b_c = 0.4, C0 = 0.1))
        @test p2.p.b_c == 0.4
        @test p2.C0 == 0.1
        @test p2.p.b_a == 0.5
        @test prob.p.b_c == 0.2
        @test prob.C0 == 0.2

        # apply_action: nothing, NoIntervention, FungicideSchedule, callable, NamedTuple
        @test apply_action(prob, nothing) === prob
        @test apply_action(prob, no_intervention) === prob
        @test apply_action(prob, NoIntervention()) === prob

        sched = FungicideSchedule([10.0, 30.0]; efficacy = 0.9, decay = 10.0)
        @test sched isa AbstractEcologicalAction
        prob_f = apply_action(prob, sched)
        @test prob_f !== prob
        @test 10.0 in prob_f.forcings[1].tstops
        @test 30.0 in prob_f.forcings[1].tstops

        prob_nt = apply_action(prob, (b_c = 0.05, fungicide = sched))
        @test prob_nt.p.b_c == 0.05
        @test 10.0 in prob_nt.forcings[1].tstops

        prob_fn = apply_action(prob, pr -> with_parameters(pr, (b_ext = 0.0,)))
        @test prob_fn.p.b_ext == 0.0

        # simulate & outcome: fungicide lowers final incidence
        sol_base = simulate(prob; rng = Xoshiro(1))
        sol_f = simulate(prob_f; rng = Xoshiro(1))
        @test sol_base isa MildewSolution
        out_base = outcome(prob, sol_base)
        out_f = outcome(prob_f, sol_f)
        @test out_base == outcome(sol_base)
        @test all(isfinite, values(out_base))
        @test all(isfinite, values(out_f))
        @test 0.0 <= out_f.final_incidence < out_base.final_incidence <= 1.0
        @test out_base.peak_incidence >= out_base.final_incidence

        @test_throws ArgumentError apply_action(prob, :unknown)
    end

    @testset "HamelinProblem" begin
        p = HamelinParameters(; beta = [0.2, 0.15], chi = [1.0, 1.2], alpha = 0.0, season_length = 40.0)
        prob = HamelinProblem(p, [0.01, 0.01]; seasons = 2)

        p2 = with_parameters(prob, (beta = [0.3, 0.1], season_length = 30.0))
        @test p2.p.beta == [0.3, 0.1]
        @test p2.p.season_length == 30.0
        @test prob.p.beta == [0.2, 0.15]

        @test apply_action(prob, nothing) === prob
        @test apply_action(prob, no_intervention) === prob
        p_act = apply_action(prob, (beta = [0.1, 0.05],))
        p_fn = apply_action(prob, pr -> with_parameters(pr, (alpha = 0.02,)))
        @test p_fn.p.alpha == 0.02

        sol_base = simulate(prob; rng = Xoshiro(2))
        sol_act = simulate(p_act; rng = Xoshiro(2))
        out_base = outcome(prob, sol_base)
        out_act = outcome(p_act, sol_act)
        @test out_base == outcome(sol_base)
        @test all(isfinite, values(out_base))
        @test all(isfinite, values(out_act))
        @test out_act.final_incidence < out_base.final_incidence
        @test_throws ArgumentError apply_action(prob, :unknown)
    end

    @testset "SpatialMildewProblem" begin
        land = Landscape([1.0 0.5; 0.0 0.8]; cellsize = 2.0)
        disp = Dispersal(; rho = 0.2, ell = 3.0)
        p = MildewParameters(; b_c = 0.2, b_a = 0.3, b_ext = 0.01, gamma_I = 0.05)
        f = SeasonForcing(; tspan = (0.0, 40.0), leaves0 = 1.0,
                          release = ReleaseHazard(; rate = 0.1, optimum = 15.0, curvature = -0.01))
        prob = SpatialMildewProblem(p, land, disp, f, 0.1)

        p2 = with_parameters(prob, (b_c = 0.35, rho = 0.5))
        @test p2.p.b_c == 0.35
        @test p2.dispersal.rho == 0.5
        @test prob.p.b_c == 0.2
        @test prob.dispersal.rho == 0.2

        @test apply_action(prob, nothing) === prob
        @test apply_action(prob, no_intervention) === prob

        sched = FungicideSchedule([5.0, 20.0]; efficacy = 0.85, decay = 10.0)
        prob_f = apply_action(prob, sched)
        sol_base = simulate(prob; rng = Xoshiro(3))
        sol_f = simulate(prob_f; rng = Xoshiro(3))
        out_base = outcome(prob, sol_base)
        out_f = outcome(prob_f, sol_f)
        @test out_base == outcome(sol_base)
        @test all(isfinite, values(out_base))
        @test all(isfinite, values(out_f))
        @test out_f.regional_incidence < out_base.regional_incidence
        @test_throws ArgumentError apply_action(prob, :unknown)
    end
end
