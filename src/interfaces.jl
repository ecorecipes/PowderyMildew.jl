# EcologicalInterfaces.jl adapter verbs for MildewProblem, HamelinProblem, and
# SpatialMildewProblem.

function _update_mildew_parameters(p::MildewParameters, θ::NamedTuple)
    base = (hasproperty(θ, :p) && θ.p isa MildewParameters) ? θ.p : p
    cohorts = hasproperty(θ, :cohorts) ? Int(θ.cohorts) : base.cohorts
    cohort_shedding = if hasproperty(θ, :cohort_shedding)
        θ.cohort_shedding
    elseif cohorts != base.cohorts
        ones(cohorts)
    else
        copy(base.cohort_shedding)
    end
    L = hasproperty(θ, :L) ? Int(θ.L) : base.L
    latent = if hasproperty(θ, :latent)
        θ.latent
    elseif L == 0
        0.0
    else
        base.latent
    end
    return MildewParameters(;
                            b_c=hasproperty(θ, :b_c) ? θ.b_c : base.b_c,
                            b_a=hasproperty(θ, :b_a) ? θ.b_a : base.b_a,
                            b_ext=hasproperty(θ, :b_ext) ? θ.b_ext : base.b_ext,
                            tau_s=hasproperty(θ, :tau_s) ? θ.tau_s : base.tau_s,
                            K=hasproperty(θ, :K) ? θ.K : base.K,
                            epsilon=hasproperty(θ, :epsilon) ? θ.epsilon : base.epsilon,
                            latent,
                            L,
                            gamma_I=hasproperty(θ, :gamma_I) ? θ.gamma_I : base.gamma_I,
                            c_w=hasproperty(θ, :c_w) ? θ.c_w : base.c_w,
                            shed=hasproperty(θ, :shed) ? θ.shed : base.shed,
                            shed_severity=hasproperty(θ, :shed_severity) ? θ.shed_severity :
                                          base.shed_severity,
                            shed_power=hasproperty(θ, :shed_power) ? θ.shed_power :
                                       base.shed_power,
                            cohorts,
                            cohort_shedding,
                            cover0=hasproperty(θ, :cover0) ? θ.cover0 : base.cover0,
                            cover_rate=hasproperty(θ, :cover_rate) ? θ.cover_rate :
                                       base.cover_rate,)
end

function _update_hamelin_parameters(p::HamelinParameters, θ::NamedTuple)
    base = (hasproperty(θ, :p) && θ.p isa HamelinParameters) ? θ.p : p
    return HamelinParameters(;
                             beta=hasproperty(θ, :beta) ? θ.beta : copy(base.beta),
                             chi=hasproperty(θ, :chi) ? θ.chi : copy(base.chi),
                             alpha=hasproperty(θ, :alpha) ? θ.alpha : base.alpha,
                             S0=hasproperty(θ, :S0) ? θ.S0 : base.S0,
                             season_length=hasproperty(θ, :season_length) ?
                                           θ.season_length : base.season_length,)
end

function _update_dispersal(d::Dispersal, θ::NamedTuple)
    base = (hasproperty(θ, :dispersal) && θ.dispersal isa Dispersal) ? θ.dispersal : d
    return Dispersal(;
                     rho=hasproperty(θ, :rho) ? θ.rho : base.rho,
                     ell=hasproperty(θ, :ell) ? θ.ell : base.ell,)
end

function _update_season_forcing(f::SeasonForcing, θ::NamedTuple)
    rel = f.release
    if rel isa ReleaseHazard &&
       (hasproperty(θ, :release_rate) || hasproperty(θ, :release_optimum) ||
        hasproperty(θ, :release_curvature))
        rel = ReleaseHazard(;
                            rate=hasproperty(θ, :release_rate) ? θ.release_rate : rel.rate,
                            optimum=hasproperty(θ, :release_optimum) ? θ.release_optimum :
                                    rel.optimum,
                            curvature=hasproperty(θ, :release_curvature) ?
                                      θ.release_curvature : rel.curvature,
                            intercept=rel.intercept,
                            wet=rel.wet,)
    end
    ext_val = hasproperty(θ, :external) ? Float64(θ.external) : f.external
    if rel === f.release && ext_val == f.external
        return f
    end
    return SeasonForcing(f.tspan, f.leaves0, f.production, rel, f.pulse, f.weather,
                         f.development, f.shedding, f.gate, copy(f.inoculations),
                         copy(f.tstops), ext_val)
end

function _apply_fungicide_to_forcing(f::SeasonForcing, sched::FungicideSchedule)
    w = f.weather
    t0, t1 = f.tspan
    extra = [d for d in sched.dates if t0 ≤ d ≤ t1]
    new_tstops = sort!(unique!([f.tstops; extra]))
    return SeasonForcing(f.tspan, f.leaves0, f.production, f.release, f.pulse,
                         t -> w(t) * sched(t), f.development, f.shedding, f.gate,
                         copy(f.inoculations), new_tstops, f.external)
end

function _count_in_season_sprays(forcings::AbstractVector{<:SeasonForcing},
                                 sched::FungicideSchedule)
    total = 0
    for f in forcings
        t0, t1 = f.tspan
        total += count(d -> t0 ≤ d ≤ t1, sched.dates)
    end
    return Float64(total)
end

# ─── with_parameters ──────────────────────────────────────────────────────────

function EcologicalInterfaces.with_parameters(prob::MildewProblem, θ::NamedTuple)
    p_new = _update_mildew_parameters(prob.p, θ)
    base_forcings = hasproperty(θ, :forcings) ? θ.forcings : prob.forcings
    forcings_new = [_update_season_forcing(f, θ) for f in base_forcings]
    C0_new = hasproperty(θ, :C0) ? θ.C0 : prob.C0
    return MildewProblem(p_new, forcings_new, C0_new)
end

function EcologicalInterfaces.with_parameters(prob::MildewProblem, p::MildewParameters)
    return MildewProblem(p, prob.forcings, prob.C0)
end

function EcologicalInterfaces.with_parameters(prob::HamelinProblem, θ::NamedTuple)
    p_new = _update_hamelin_parameters(prob.p, θ)
    seasons_new = hasproperty(θ, :seasons) ? Int(θ.seasons) : prob.seasons
    if hasproperty(θ, :I0) || hasproperty(θ, :S)
        n = nspecies(prob.p)
        I0 = hasproperty(θ, :I0) ? θ.I0 : prob.u0[2:(n + 1)]
        S = hasproperty(θ, :S) ? θ.S : p_new.S0 - sum(I0)
        return HamelinProblem(p_new, I0; S, seasons=seasons_new)
    end
    return HamelinProblem(p_new, copy(prob.u0), seasons_new)
end

function EcologicalInterfaces.with_parameters(prob::HamelinProblem, p::HamelinParameters)
    return HamelinProblem(p, copy(prob.u0), prob.seasons)
end

function EcologicalInterfaces.with_parameters(prob::SpatialMildewProblem, θ::NamedTuple)
    p_new = _update_mildew_parameters(prob.p, θ)
    disp_new = _update_dispersal(prob.dispersal, θ)
    base_forcings = hasproperty(θ, :forcings) ? θ.forcings : prob.forcings
    forcings_new = map(f -> _update_season_forcing(f, θ), base_forcings)
    C0_new = hasproperty(θ, :C0) ? θ.C0 : copy(prob.C0)
    return SpatialMildewProblem(p_new, prob.land, disp_new, forcings_new, C0_new)
end

function EcologicalInterfaces.with_parameters(prob::SpatialMildewProblem,
                                              p::MildewParameters)
    return SpatialMildewProblem(p, prob.land, prob.dispersal, prob.forcings, copy(prob.C0))
end

function EcologicalInterfaces.with_parameters(mp::ManagedMildewProblem, θ)
    return ManagedMildewProblem(EcologicalInterfaces.with_parameters(mp.prob, θ),
                                mp.n_sprays, mp.spray_cost)
end

# ─── apply_action ─────────────────────────────────────────────────────────────

EcologicalInterfaces.apply_action(prob::MildewProblem, ::Nothing) = prob
EcologicalInterfaces.apply_action(prob::MildewProblem, ::NoIntervention) = prob

function EcologicalInterfaces.apply_action(prob::MildewProblem, sched::FungicideSchedule)
    forcings = [_apply_fungicide_to_forcing(f, sched) for f in prob.forcings]
    return MildewProblem(prob.p, forcings, prob.C0)
end

function EcologicalInterfaces.apply_action(prob::MildewProblem, action::SprayAction)
    prob_new = EcologicalInterfaces.apply_action(prob, action.schedule)
    n_sprays = _count_in_season_sprays(prob.forcings, action.schedule)
    cost = action.fixed_cost + action.cost_per_spray * n_sprays
    return ManagedMildewProblem(prob_new, n_sprays, cost)
end

function EcologicalInterfaces.apply_action(prob::MildewProblem,
                                           scheds::AbstractVector{<:FungicideSchedule})
    return foldl(EcologicalInterfaces.apply_action, scheds; init=prob)
end

function EcologicalInterfaces.apply_action(prob::MildewProblem, action::NamedTuple)
    prob_new = EcologicalInterfaces.with_parameters(prob, action)
    if hasproperty(action, :fungicide) && action.fungicide !== nothing &&
       !(action.fungicide isa NoIntervention)
        return EcologicalInterfaces.apply_action(prob_new, action.fungicide)
    end
    return prob_new
end

function EcologicalInterfaces.apply_action(prob::MildewProblem, action::Function)
    return action(prob)
end

function EcologicalInterfaces.apply_action(prob::MildewProblem, action)
    applicable(action, prob) && return action(prob)
    throw(ArgumentError("unsupported action of type $(typeof(action)) for MildewProblem"))
end

EcologicalInterfaces.apply_action(prob::HamelinProblem, ::Nothing) = prob
EcologicalInterfaces.apply_action(prob::HamelinProblem, ::NoIntervention) = prob

function EcologicalInterfaces.apply_action(prob::HamelinProblem, action::NamedTuple)
    return EcologicalInterfaces.with_parameters(prob, action)
end

function EcologicalInterfaces.apply_action(prob::HamelinProblem, action::Function)
    return action(prob)
end

function EcologicalInterfaces.apply_action(prob::HamelinProblem, action)
    applicable(action, prob) && return action(prob)
    throw(ArgumentError("unsupported action of type $(typeof(action)) for HamelinProblem"))
end

EcologicalInterfaces.apply_action(prob::SpatialMildewProblem, ::Nothing) = prob
EcologicalInterfaces.apply_action(prob::SpatialMildewProblem, ::NoIntervention) = prob

function EcologicalInterfaces.apply_action(prob::SpatialMildewProblem,
                                           sched::FungicideSchedule)
    forcings = [_apply_fungicide_to_forcing(f, sched) for f in prob.forcings]
    return SpatialMildewProblem(prob.p, prob.land, prob.dispersal, forcings, copy(prob.C0))
end

function EcologicalInterfaces.apply_action(prob::SpatialMildewProblem, action::SprayAction)
    n = nstands(prob.land)
    ns = size(prob.forcings, 2)
    treated = if action.stands === nothing
        trues(n)
    else
        all(i -> 1 ≤ i ≤ n, action.stands) ||
            throw(ArgumentError("SprayAction stand indices $(action.stands) out of bounds 1:$n"))
        m = falses(n)
        m[action.stands] .= true
        m
    end
    forcings = [treated[j] ?
                _apply_fungicide_to_forcing(prob.forcings[j, s], action.schedule) :
                prob.forcings[j, s] for j in 1:n, s in 1:ns]
    prob_new = SpatialMildewProblem(prob.p, prob.land, prob.dispersal, forcings,
                                    copy(prob.C0))
    sprays_per_stand = sum(count(d -> prob.forcings[1, s].tspan[1] ≤ d ≤
                                      prob.forcings[1, s].tspan[2],
                                 action.schedule.dates) for s in 1:ns)
    treated_frac = count(treated) / n
    n_sprays = Float64(sprays_per_stand) * treated_frac
    cost = action.fixed_cost + action.cost_per_spray * n_sprays
    return ManagedMildewProblem(prob_new, n_sprays, cost)
end

function EcologicalInterfaces.apply_action(prob::SpatialMildewProblem,
                                           scheds::AbstractVector{<:FungicideSchedule})
    return foldl(EcologicalInterfaces.apply_action, scheds; init=prob)
end

function EcologicalInterfaces.apply_action(prob::SpatialMildewProblem, action::NamedTuple)
    prob_new = EcologicalInterfaces.with_parameters(prob, action)
    if hasproperty(action, :fungicide) && action.fungicide !== nothing &&
       !(action.fungicide isa NoIntervention)
        return EcologicalInterfaces.apply_action(prob_new, action.fungicide)
    end
    return prob_new
end

function EcologicalInterfaces.apply_action(prob::SpatialMildewProblem, action::Function)
    return action(prob)
end

function EcologicalInterfaces.apply_action(prob::SpatialMildewProblem, action)
    applicable(action, prob) && return action(prob)
    throw(ArgumentError("unsupported action of type $(typeof(action)) for SpatialMildewProblem"))
end

EcologicalInterfaces.apply_action(mp::ManagedMildewProblem, ::Nothing) = mp
EcologicalInterfaces.apply_action(mp::ManagedMildewProblem, ::NoIntervention) = mp

function EcologicalInterfaces.apply_action(mp::ManagedMildewProblem, action::SprayAction)
    mp2 = EcologicalInterfaces.apply_action(mp.prob, action)
    return ManagedMildewProblem(mp2.prob, mp.n_sprays + mp2.n_sprays,
                                mp.spray_cost + mp2.spray_cost)
end

function EcologicalInterfaces.apply_action(mp::ManagedMildewProblem, action)
    p_new = EcologicalInterfaces.apply_action(mp.prob, action)
    p_new isa ManagedMildewProblem && return p_new
    return ManagedMildewProblem(p_new, mp.n_sprays, mp.spray_cost)
end

# ─── simulate ─────────────────────────────────────────────────────────────────

function EcologicalInterfaces.simulate(prob::MildewProblem;
                                       rng::AbstractRNG=Random.default_rng(), kwargs...)
    return solve(prob; kwargs...)
end

function EcologicalInterfaces.simulate(prob::HamelinProblem;
                                       rng::AbstractRNG=Random.default_rng(), kwargs...)
    return solve(prob; kwargs...)
end

function EcologicalInterfaces.simulate(prob::SpatialMildewProblem;
                                       rng::AbstractRNG=Random.default_rng(), kwargs...)
    return solve(prob; kwargs...)
end

function EcologicalInterfaces.simulate(mp::ManagedMildewProblem;
                                       rng::AbstractRNG=Random.default_rng(), kwargs...)
    return EcologicalInterfaces.simulate(mp.prob; rng, kwargs...)
end

# ─── outcome ──────────────────────────────────────────────────────────────────

function _season_audpc(sol::MildewSolution, S::Int)
    odesol = sol.seasons[S]
    p = sol.prob.p
    ts = odesol.t
    us = odesol.u
    length(ts) < 2 && return (0.0, 0.0)
    area = 0.0
    prev = stand_infected_area(p, us[1])
    for k in 2:length(ts)
        curr = stand_infected_area(p, us[k])
        area += 0.5 * (prev + curr) * (ts[k] - ts[k - 1])
        prev = curr
    end
    dur = ts[end] - ts[1]
    return (Float64(area), dur > 0 ? Float64(area / dur) : 0.0)
end

function _spatial_mean_severity(sol::SpatialMildewSolution, S::Int)
    odesol = sol.seasons[S]
    p = sol.prob.p
    land = sol.prob.land
    ns = nstate(p)
    ts = odesol.t
    us = odesol.u
    length(ts) < 2 && return 0.0
    host_sum = sum(land.host[k] for k in land.active)
    host_sum > 0 || return 0.0
    function step_sev(uvec)
        U = reshape(uvec, ns, :)
        acc = 0.0
        for (j, k) in enumerate(land.active)
            acc += land.host[k] * stand_infected_area(p, view(U, :, j))
        end
        return acc / host_sum
    end
    area = 0.0
    prev = step_sev(us[1])
    for k in 2:length(ts)
        curr = step_sev(us[k])
        area += 0.5 * (prev + curr) * (ts[k] - ts[k - 1])
        prev = curr
    end
    dur = ts[end] - ts[1]
    return dur > 0 ? Float64(area / dur) : 0.0
end

function EcologicalInterfaces.outcome(sol::MildewSolution)
    S = length(sol.seasons)
    t1 = sol.prob.forcings[S].tspan[2]
    p = sol.prob.p
    peak_inc = maximum(u -> stand_incidence(p, u), sol.seasons[S].u)
    audpc, mean_severity = _season_audpc(sol, S)
    return (;
            final_incidence=Float64(incidence(sol, S, t1)),
            final_visible_incidence=Float64(visible_incidence(sol, S, t1)),
            final_infected_area=Float64(infected_area(sol, S, t1)),
            final_leaf_area=Float64(leaf_area(sol, S, t1)),
            final_winter_inoculum=Float64(sol.winter[end]),
            peak_incidence=Float64(peak_inc),
            audpc,
            mean_severity,
            n_sprays=0.0,
            spray_cost=0.0,)
end

function EcologicalInterfaces.outcome(::MildewProblem, sol::MildewSolution)
    return EcologicalInterfaces.outcome(sol)
end

function EcologicalInterfaces.outcome(sol::HamelinSolution)
    S = length(sol.seasons)
    t1 = sol.prob.p.season_length
    u = sol(S, t1)
    n = nspecies(sol.prob.p)
    f1 = frequency(sol, S, t1; species=1)
    return (;
            final_incidence=Float64(incidence(sol, S, t1)),
            final_susceptible=Float64(u[1]),
            final_infected=Float64(sum(@view u[2:(n + 1)])),
            final_species1_frequency=isfinite(f1) ? Float64(f1) : 0.0,)
end

function EcologicalInterfaces.outcome(::HamelinProblem, sol::HamelinSolution)
    return EcologicalInterfaces.outcome(sol)
end

function EcologicalInterfaces.outcome(sol::SpatialMildewSolution)
    S = length(sol.seasons)
    t1 = sol.prob.forcings[1, S].tspan[2]
    n = nstands(sol.prob.land)
    mean_severity = _spatial_mean_severity(sol, S)
    return (;
            regional_incidence=Float64(regional_incidence(sol, S, t1)),
            regional_visible_incidence=Float64(regional_incidence(sol, S, t1; visible=true)),
            mean_incidence=Float64(sum(incidence(sol, S, t1)) / n),
            mean_leaf_area=Float64(sum(leaf_area(sol, S, t1)) / n),
            mean_winter_inoculum=Float64(sum(@view sol.winter[:, S]) / n),
            mean_severity,
            n_sprays=0.0,
            spray_cost=0.0,)
end

function EcologicalInterfaces.outcome(::SpatialMildewProblem, sol::SpatialMildewSolution)
    return EcologicalInterfaces.outcome(sol)
end

function EcologicalInterfaces.outcome(mp::ManagedMildewProblem,
                                      sol::Union{MildewSolution,SpatialMildewSolution})
    base = EcologicalInterfaces.outcome(mp.prob, sol)
    return merge(base, (; n_sprays=mp.n_sprays, spray_cost=mp.spray_cost))
end
