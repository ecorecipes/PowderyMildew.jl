using DecisionAnalysis: DecisionAnalysis, DecisionProblem, ImportanceSampling,
                        MaxExpectedUtility, Maximin, MinimaxRegret, OutcomeTable,
                        SampleAverage, SampleBelief, ScenarioSet, SummaryStatistics,
                        VOIEstimate, action_labels, decide, evpi, evsi,
                        expected_utility_estimates, no_intervention, outcomes, payoff_table,
                        run_counts, simulate_study, study_loglikelihood, study_posterior
using Random: Xoshiro

@testset "DecisionAnalysis extension" begin
    p = MildewParameters(; b_c=0.25, b_a=0.6, b_ext=0.005, tau_s=25.0, K=3,
                         epsilon=0.05, latent=7.0, L=3, gamma_I=0.05, c_w=1.0)
    season = SeasonForcing(; tspan=(90.0, 240.0),
                           production=FlushProduction([115.0, 175.0], [5.0, 7.0],
                                                      [0.75, 0.25]),
                           release=ReleaseHazard(; rate=0.2, optimum=125.0,
                                                 curvature=-0.003),
                           gate=t -> t >= 200.0 ? 1.0 : 0.0, tstops=[200.0])
    prob = MildewProblem(p, season, 0.5)

    @testset "SprayAction, outcomes, expected utility, EVPI, and MinimaxRegret" begin
        actions = [:bau => no_intervention,
                   :early_spray => SprayAction([115.0]; efficacy=0.9, decay=18.0,
                                               name=:early_spray, cost_per_spray=0.06,
                                               fixed_cost=0.02),
                   :mid_spray => SprayAction([140.0]; efficacy=0.9, decay=18.0,
                                             name=:mid_spray, cost_per_spray=0.06,
                                             fixed_cost=0.02),
                   :double_spray => SprayAction([115.0, 155.0]; efficacy=0.9, decay=18.0,
                                                name=:double_spray, cost_per_spray=0.06,
                                                fixed_cost=0.02)]

        # Uncertain primary inoculum, secondary transmission, and ascospore release timing
        draws = (b_c=[0.08, 0.14, 0.22, 0.30, 0.38, 0.45],
                 C0=[0.05, 0.15, 0.40, 0.70, 1.0, 1.4],
                 release_optimum=[110.0, 118.0, 125.0, 132.0, 140.0, 148.0])

        tbl1 = outcomes(prob, actions, draws; replicates=2, seed=2026, on_error=:throw)
        tbl2 = outcomes(prob, actions, draws; replicates=2, seed=2026, on_error=:throw)
        @test tbl1 isa OutcomeTable
        @test run_counts(tbl1) == (runs=48, ok=48, failed=0, absent=0)
        @test tbl1.values == tbl2.values
        @test action_labels(tbl1) == [:bau, :early_spray, :mid_spray, :double_spray]

        # Verify spray counts and costs in the outcome table
        ns_idx = findfirst(==(:n_sprays), DecisionAnalysis.outcome_names(tbl1))
        sc_idx = findfirst(==(:spray_cost), DecisionAnalysis.outcome_names(tbl1))
        @test all(tbl1.values[1, :, :, ns_idx] .== 0.0)
        @test all(tbl1.values[2, :, :, ns_idx] .== 1.0)
        @test all(tbl1.values[4, :, :, ns_idx] .== 2.0)
        @test all(tbl1.values[4, :, :, sc_idx] .≈ 0.14)

        u = mildew_utility(; severity_metric=:mean_severity, yield_value=1.0,
                           damage_weight=1.0, cost_weight=1.0)
        pt = payoff_table(tbl1, u)
        dp = DecisionProblem(pt, SampleBelief(tbl1); baseline=:bau)
        @test dp isa DecisionProblem

        eu_res = decide(dp, MaxExpectedUtility())
        @test !isempty(eu_res.chosen)
        @test all(isfinite, eu_res.scores)
        eu_est = expected_utility_estimates(dp)
        @test length(eu_est) == 4
        @test [e.value for e in eu_est] ≈ eu_res.scores atol = 1e-12

        v_evpi = evpi(dp)
        @test isfinite(v_evpi) && v_evpi >= 0.0
        v_evpi_sa = evpi(dp, SampleAverage())
        @test v_evpi_sa isa VOIEstimate
        @test v_evpi_sa.value ≈ v_evpi atol = 1e-10

        # MinimaxRegret and Maximin over ScenarioSet
        dp_scen = DecisionProblem(pt, ScenarioSet(DecisionAnalysis.state_labels(tbl1));
                                  baseline=:bau)
        mr = decide(dp_scen, MinimaxRegret())
        mm = decide(dp_scen, Maximin())
        @test !isempty(mr.chosen)
        @test !isempty(mm.chosen)
        @test all(isfinite, mr.scores)

        # Convenience builder agrees exactly
        dp_conv = mildew_decision_problem(prob, actions, draws; utility=u, seed=2026,
                                          baseline=:bau)
        @test dp_conv.payoff.Q ≈ dp.payoff.Q atol = 1e-12
    end

    @testset "SpatialMildewProblem targeted SprayAction and HamelinProblem" begin
        land = Landscape([1.0 0.6; 0.0 0.8]; cellsize=2.0)
        disp = Dispersal(; rho=0.2, ell=3.0)
        sprob = SpatialMildewProblem(p, land, disp, season, [0.8, 0.2, 0.1])

        s_actions = [:bau => no_intervention,
                     :hotspot => SprayAction([120.0]; efficacy=0.9, decay=15.0,
                                             name=:hotspot, cost_per_spray=0.12,
                                             fixed_cost=0.01, stands=[1]),
                     :blanket => SprayAction([120.0]; efficacy=0.9, decay=15.0,
                                             name=:blanket, cost_per_spray=0.12,
                                             fixed_cost=0.01)]
        s_draws = (; b_c=[0.15, 0.30, 0.45], rho=[0.1, 0.25, 0.4])
        sdp = mildew_decision_problem(sprob, s_actions, s_draws;
                                      severity_metric=:mean_severity, seed=5,
                                      baseline=:bau)
        @test sdp isa DecisionProblem
        @test all(isfinite, sdp.payoff.Q)
        @test evpi(sdp) >= 0.0

        # Targeted spray has strictly lower spray cost than blanket spray
        stbl = outcomes(sprob, s_actions, s_draws; seed=5, on_error=:throw)
        sc_idx = findfirst(==(:spray_cost), DecisionAnalysis.outcome_names(stbl))
        @test stbl.values[2, 1, 1, sc_idx] < stbl.values[3, 1, 1, sc_idx]

        # HamelinProblem works seamlessly
        hp = HamelinProblem(HamelinParameters(; beta=[0.2, 0.15], chi=[1.0, 1.2],
                                              season_length=40.0), [0.01, 0.01]; seasons=1)
        hdp = mildew_decision_problem(hp,
                                      [:bau => no_intervention,
                                       :suppress => (beta=[0.08, 0.06],)],
                                      (; alpha=[0.0, 0.02, 0.05]);
                                      seed=3, baseline=:bau)
        @test hdp isa DecisionProblem
        @test all(isfinite, hdp.payoff.Q)
    end

    @testset "mildew_monitoring_study EVSI" begin
        n_draws = 24
        draws = (b_c=collect(range(0.05, 0.50; length=n_draws)),
                 C0=collect(range(0.02, 1.20; length=n_draws)))
        actions = [:bau => no_intervention,
                   :spray => SprayAction([135.0, 175.0]; efficacy=0.9, decay=20.0,
                                         name=:spray, cost_per_spray=0.06, fixed_cost=0.02)]
        dp = mildew_decision_problem(prob, actions, draws;
                                     severity_metric=:mean_severity, seed=77,
                                     baseline=:bau)
        v_evpi = evpi(dp)
        @test isfinite(v_evpi) && v_evpi >= -1e-12

        study = mildew_monitoring_study(prob; season=1, days=[125.0, 150.0],
                                        leaves_per_day=60, visible=true)
        θ1 = (; b_c=draws.b_c[10], C0=draws.C0[10])
        d1 = simulate_study(Xoshiro(8), study, θ1)
        d2 = simulate_study(Xoshiro(8), study, θ1)
        @test d1.counts == d2.counts
        ll = study_loglikelihood(study, d1, θ1)
        @test isfinite(ll) && ll <= 0.0

        ss = SummaryStatistics(dp, study; seed=55)
        e_ss = evsi(dp, ss)
        @test e_ss isa VOIEstimate
        @test isfinite(e_ss.value) && e_ss.value >= -1e-6

        is_s = ImportanceSampling(dp, study; seed=55, datasets=12)
        e_is = evsi(dp, is_s)
        @test e_is isa VOIEstimate
        @test isfinite(e_is.value) && e_is.value >= -1e-6

        @test_throws ArgumentError study_posterior(Xoshiro(1), study, d1, (;))
    end
end
