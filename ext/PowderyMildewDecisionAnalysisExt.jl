"""
    PowderyMildewDecisionAnalysisExt

Weak-dependency extension bridging `PowderyMildew.jl` with `DecisionAnalysis.jl`. The core
`EcologicalInterfaces` adapter verbs (`with_parameters`, `apply_action`, `simulate`, `outcome`)
live in `PowderyMildew.jl`; this extension adds `mildew_utility`, `mildew_decision_problem`,
and `mildew_monitoring_study` (`MildewSurveyStudy <: DecisionAnalysis.AbstractStudyDesign`)
for spray-timing decision analysis and EVSI.
"""
module PowderyMildewDecisionAnalysisExt

using DecisionAnalysis: DecisionAnalysis, AbstractRegression, AbstractStudyDesign,
                        DecisionProblem, FunctionUtility, SampleBelief, SplineRegression,
                        SummaryStatistics, outcomes, payoff_table
using Distributions: Binomial
using EcologicalInterfaces: AbstractUtility, NoIntervention, with_parameters
using PowderyMildew: PowderyMildew, HamelinProblem, HamelinSolution, ManagedMildewProblem,
                     MildewProblem, MildewSolution, SpatialMildewProblem,
                     SpatialMildewSolution, SprayAction, frequency, incidence,
                     regional_incidence, solve, visible_incidence
using Random: AbstractRNG, Xoshiro

# ─── Utility & DecisionProblem builders ───────────────────────────────────────

function _mildew_utility(; severity_metric::Symbol=:mean_severity, yield_value::Real=1.0,
                         damage_weight::Real=1.0, cost_weight::Real=1.0, fn=nothing)
    yv = Float64(yield_value)
    dw = Float64(damage_weight)
    cw = Float64(cost_weight)
    (isfinite(yv) && yv >= 0.0) ||
        throw(ArgumentError("yield_value must be finite and nonnegative, got $yield_value"))
    (isfinite(dw) && dw >= 0.0) ||
        throw(ArgumentError("damage_weight must be finite and nonnegative, got $damage_weight"))
    (isfinite(cw) && cw >= 0.0) ||
        throw(ArgumentError("cost_weight must be finite and nonnegative, got $cost_weight"))
    if fn !== nothing
        return FunctionUtility(o -> Float64(fn(o)); name=:mildew_custom)
    end
    return FunctionUtility(; name=severity_metric) do o
        haskey(o, severity_metric) ||
            throw(ArgumentError("outcome $(keys(o)) has no field :$severity_metric"))
        sev = Float64(getproperty(o, severity_metric))
        cost = haskey(o, :spray_cost) ? Float64(o.spray_cost) : 0.0
        return yv * (1.0 - dw * sev) - cw * cost
    end
end

function _normalise_actions(actions)
    if actions isa NamedTuple
        return Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(actions)]
    elseif actions isa AbstractDict
        return Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(actions)]
    end
    out = Pair{Symbol,Any}[]
    for (i, item) in enumerate(actions)
        if item isa Pair
            push!(out, Symbol(first(item)) => last(item))
        elseif item isa NoIntervention
            push!(out, :no_intervention => item)
        elseif item isa SprayAction
            push!(out, item.name => item)
        else
            push!(out, Symbol(:action_, i) => item)
        end
    end
    return out
end

function _mildew_decision_problem(prob, actions, draws;
                                  utility=nothing,
                                  severity_metric::Symbol=:mean_severity,
                                  yield_value::Real=1.0, damage_weight::Real=1.0,
                                  cost_weight::Real=1.0, replicates::Integer=1,
                                  seed::Integer=1, baseline=nothing, feasible=nothing,
                                  belief=nothing)
    act_pairs = _normalise_actions(actions)
    isempty(act_pairs) && throw(ArgumentError("actions must be non-empty"))
    sample_bel = draws isa SampleBelief ? draws : SampleBelief(draws)
    tbl = outcomes(prob, act_pairs, sample_bel;
                   replicates=Int(replicates), seed=Int(seed), on_error=:throw)
    u = if utility === nothing
        default_sev = prob isa HamelinProblem && severity_metric === :mean_severity ?
                      :final_incidence : severity_metric
        _mildew_utility(; severity_metric=default_sev, yield_value, damage_weight,
                        cost_weight)
    elseif utility isa AbstractUtility
        utility
    else
        FunctionUtility(o -> Float64(utility(o)); name=:mildew_custom)
    end
    pt = payoff_table(tbl, u)
    bel = belief === nothing ? SampleBelief(tbl) : belief
    base_sym = baseline === nothing ? nothing : Symbol(baseline)
    return DecisionProblem(pt, bel; feasible, baseline=base_sym)
end

# ─── Binomial leaf-inspection surveillance study (EVSI) ───────────────────────

struct MildewSurveyData
    counts::Vector{Int}
    n_leaves::Int
end

struct MildewSurveyStudy{P} <: AbstractStudyDesign
    prob::P
    season::Int
    days::Vector{Float64}
    leaves_per_day::Int
    visible::Bool
    latent_visible::Float64
    species::Int
end

function _mildew_monitoring_study(prob; season::Integer=1, days,
                                  leaves_per_day::Integer=50, visible::Bool=true,
                                  latent_visible::Real=0.0, species::Integer=1)
    prob isa
    Union{MildewProblem,SpatialMildewProblem,HamelinProblem,ManagedMildewProblem} ||
        throw(ArgumentError("unsupported problem type $(typeof(prob)) for mildew_monitoring_study"))
    season >= 1 || throw(ArgumentError("season must be at least 1, got $season"))
    leaves_per_day >= 1 ||
        throw(ArgumentError("leaves_per_day must be at least 1, got $leaves_per_day"))
    0.0 <= latent_visible <= 1.0 ||
        throw(ArgumentError("latent_visible must lie in [0, 1], got $latent_visible"))
    species >= 1 || throw(ArgumentError("species must be at least 1, got $species"))
    ds = collect(Float64, days)
    isempty(ds) && throw(ArgumentError("days must be non-empty"))
    return MildewSurveyStudy(prob, Int(season), ds, Int(leaves_per_day), visible,
                             Float64(latent_visible), Int(species))
end

function _survey_probabilities(s::MildewSurveyStudy, θ)
    p_θ = with_parameters(s.prob, θ)
    sol = p_θ isa ManagedMildewProblem ? solve(p_θ.prob) : solve(p_θ)
    probs = Vector{Float64}(undef, length(s.days))
    for (k, d) in enumerate(s.days)
        val = if sol isa MildewSolution
            s.visible ?
            visible_incidence(sol, s.season, d; latent_visible=s.latent_visible) :
            incidence(sol, s.season, d)
        elseif sol isa SpatialMildewSolution
            regional_incidence(sol, s.season, d; visible=s.visible,
                               latent_visible=s.latent_visible)
        elseif sol isa HamelinSolution
            f = frequency(sol, s.season, d; species=s.species)
            isnan(f) ? 0.0 : f
        end
        probs[k] = clamp(Float64(val), 0.0, 1.0)
    end
    return probs
end

function DecisionAnalysis.simulate_study(rng::AbstractRNG, s::MildewSurveyStudy, θ)
    probs = _survey_probabilities(s, θ)
    n = s.leaves_per_day
    counts = Int[rand(rng, Binomial(n, p)) for p in probs]
    return MildewSurveyData(counts, n)
end

function DecisionAnalysis.study_loglikelihood(s::MildewSurveyStudy, data::MildewSurveyData,
                                              θ)
    length(data.counts) == length(s.days) ||
        throw(ArgumentError("survey data has $(length(data.counts)) counts, expected $(length(s.days))"))
    probs = _survey_probabilities(s, θ)
    n = data.n_leaves
    ll = 0.0
    @inbounds for i in eachindex(probs)
        k = data.counts[i]
        p = probs[i]
        if p <= 0.0
            k == 0 || return -Inf
        elseif p >= 1.0
            k == n || return -Inf
        else
            k > 0 && (ll += k * log(p))
            k < n && (ll += (n - k) * log1p(-p))
        end
    end
    return ll
end

function _mildew_survey_summary(data::MildewSurveyData)
    props = Float64.(data.counts) ./ Float64(data.n_leaves)
    mean_prop = sum(props) / length(props)
    if length(props) > 1
        return (; mean_incidence=mean_prop, late_incidence=props[end])
    end
    return (; mean_incidence=mean_prop)
end

function DecisionAnalysis.SummaryStatistics(belief::Union{SampleBelief,DecisionProblem},
                                            design::MildewSurveyStudy;
                                            seed::Union{Nothing,Integer}=nothing,
                                            regression::AbstractRegression=SplineRegression())
    seed === nothing && throw(ArgumentError("give `seed`"))
    rng = Xoshiro(seed)
    b = belief isa SampleBelief ? belief : belief.belief
    n = length(b.weights)
    cols = b.draws
    ks = keys(cols)
    summaries = map(1:n) do i
        θ = NamedTuple{ks}(Tuple(getfield(cols, k)[i] for k in ks))
        return _mildew_survey_summary(DecisionAnalysis.simulate_study(rng, design, θ))
    end
    return SummaryStatistics(summaries; regression)
end

function DecisionAnalysis.study_posterior(::AbstractRNG, ::MildewSurveyStudy, data, prior;
                                          draws::Integer=1000)
    throw(ArgumentError("MildewSurveyStudy has no closed-form conjugate posterior; use " *
                        "SummaryStatistics or ImportanceSampling"))
end

end # module PowderyMildewDecisionAnalysisExt
