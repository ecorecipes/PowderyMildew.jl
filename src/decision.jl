# Spray-timing control actions and DecisionAnalysis.jl weak-dependency extension entry points.

"""
    SprayAction(schedule::FungicideSchedule; name = :spray, cost_per_spray = 0.0,
                fixed_cost = 0.0, stands = nothing)
    SprayAction(dates; efficacy, decay, name = :spray, cost_per_spray = 0.0,
                fixed_cost = 0.0, stands = nothing)

A costed fungicide spray-timing action wrapping a [`FungicideSchedule`](@ref) for decision
analysis.

- `schedule`: the [`FungicideSchedule`](@ref) applied across seasons.
- `cost_per_spray`: variable cost per in-season spray application (scaled by the fraction of
  stands treated for a [`SpatialMildewProblem`](@ref)).
- `fixed_cost`: fixed operational cost per decision regardless of application count.
- `stands`: optional vector of stand indices (`1:nstands(land)`) targeted on a
  [`SpatialMildewProblem`](@ref); `nothing` sprays all stands.

When applied via `EcologicalInterfaces.apply_action` to a [`MildewProblem`](@ref) or
[`SpatialMildewProblem`](@ref), returns a [`ManagedMildewProblem`](@ref) whose `outcome`
records `n_sprays` and `spray_cost` alongside disease severity and yield-loss summaries.
"""
struct SprayAction <: AbstractEcologicalAction
    name::Symbol
    schedule::FungicideSchedule
    cost_per_spray::Float64
    fixed_cost::Float64
    stands::Union{Nothing,Vector{Int}}
    function SprayAction(name::Symbol, schedule::FungicideSchedule, cost_per_spray::Real,
                         fixed_cost::Real, stands::Union{Nothing,AbstractVector{<:Integer}})
        cps = Float64(cost_per_spray)
        fc = Float64(fixed_cost)
        (isfinite(cps) && cps >= 0.0) ||
            throw(ArgumentError("cost_per_spray must be finite and nonnegative, got $cost_per_spray"))
        (isfinite(fc) && fc >= 0.0) ||
            throw(ArgumentError("fixed_cost must be finite and nonnegative, got $fixed_cost"))
        st = if stands === nothing
            nothing
        else
            v = sort!(unique!(Int[Int(i) for i in stands]))
            isempty(v) && throw(ArgumentError("stands must be non-empty when supplied"))
            all(>=(1), v) || throw(ArgumentError("stand indices must be positive, got $v"))
            v
        end
        return new(name, schedule, cps, fc, st)
    end
end

function SprayAction(schedule::FungicideSchedule; name::Symbol=:spray,
                     cost_per_spray::Real=0.0, fixed_cost::Real=0.0,
                     stands::Union{Nothing,AbstractVector{<:Integer}}=nothing)
    return SprayAction(name, schedule, cost_per_spray, fixed_cost, stands)
end

function SprayAction(dates::AbstractVector{<:Real}; efficacy::Real, decay::Real,
                     name::Symbol=:spray, cost_per_spray::Real=0.0,
                     fixed_cost::Real=0.0,
                     stands::Union{Nothing,AbstractVector{<:Integer}}=nothing)
    return SprayAction(FungicideSchedule(dates; efficacy, decay); name, cost_per_spray,
                       fixed_cost, stands)
end

"""
    ManagedMildewProblem(prob; n_sprays = 0.0, spray_cost = 0.0)

A [`MildewProblem`](@ref) or [`SpatialMildewProblem`](@ref) annotated with spray count and
fungicide application cost. Returned by `EcologicalInterfaces.apply_action(prob, ::SprayAction)`.
Calling `EcologicalInterfaces.outcome` populates `n_sprays` and `spray_cost` alongside all
standard mildew outcomes.
"""
struct ManagedMildewProblem{P<:Union{MildewProblem,SpatialMildewProblem}}
    prob::P
    n_sprays::Float64
    spray_cost::Float64
    function ManagedMildewProblem(prob::P, n_sprays::Real,
                                  spray_cost::Real) where {P<:Union{MildewProblem,
                                                                    SpatialMildewProblem}}
        ns = Float64(n_sprays)
        sc = Float64(spray_cost)
        (isfinite(ns) && ns >= 0.0) ||
            throw(ArgumentError("n_sprays must be finite and nonnegative, got $n_sprays"))
        (isfinite(sc) && sc >= 0.0) ||
            throw(ArgumentError("spray_cost must be finite and nonnegative, got $spray_cost"))
        return new{P}(prob, ns, sc)
    end
end

function ManagedMildewProblem(prob::Union{MildewProblem,SpatialMildewProblem};
                              n_sprays::Real=0.0, spray_cost::Real=0.0)
    return ManagedMildewProblem(prob, n_sprays, spray_cost)
end

# ─── DecisionAnalysis weak-dependency extension entry points ──────────────────

const _NEEDS_DA = "requires DecisionAnalysis.jl: load it first with `using DecisionAnalysis`"

function _require_da_ext(fn::Symbol)
    ext = Base.get_extension(PowderyMildew, :PowderyMildewDecisionAnalysisExt)
    ext === nothing && throw(ArgumentError("$fn $_NEEDS_DA"))
    return ext
end

"""
    mildew_utility(; severity_metric = :mean_severity, yield_value = 1.0,
                   damage_weight = 1.0, cost_weight = 1.0, fn = nothing)

Construct a `DecisionAnalysis.FunctionUtility` (subtyping `EcologicalInterfaces.AbstractUtility`)
balancing powdery mildew disease severity / yield loss against fungicide spray cost:

    yield_value * (1 - damage_weight * outcome[severity_metric]) - cost_weight * outcome.spray_cost

Pass `fn = o -> ...` for a custom scalar utility. Requires `using DecisionAnalysis`.
"""
function mildew_utility(; severity_metric::Symbol=:mean_severity, yield_value::Real=1.0,
                        damage_weight::Real=1.0, cost_weight::Real=1.0, fn=nothing)
    ext = _require_da_ext(:mildew_utility)
    return ext._mildew_utility(; severity_metric, yield_value, damage_weight, cost_weight,
                               fn)
end

"""
    mildew_decision_problem(prob, actions, draws; utility = nothing,
                            severity_metric = :mean_severity, yield_value = 1.0,
                            damage_weight = 1.0, cost_weight = 1.0,
                            replicates = 1, seed = 1, baseline = nothing,
                            feasible = nothing, belief = nothing)

Build a `DecisionAnalysis.DecisionProblem` for a [`MildewProblem`](@ref),
[`SpatialMildewProblem`](@ref), [`HamelinProblem`](@ref), or [`ManagedMildewProblem`](@ref)
by running `DecisionAnalysis.outcomes` across `actions` and parameter `draws` with seeded
common random numbers (CRN). Requires `using DecisionAnalysis`.
"""
function mildew_decision_problem(prob, actions, draws;
                                 utility=nothing,
                                 severity_metric::Symbol=:mean_severity,
                                 yield_value::Real=1.0, damage_weight::Real=1.0,
                                 cost_weight::Real=1.0, replicates::Integer=1,
                                 seed::Integer=1, baseline=nothing, feasible=nothing,
                                 belief=nothing)
    ext = _require_da_ext(:mildew_decision_problem)
    return ext._mildew_decision_problem(prob, actions, draws; utility, severity_metric,
                                        yield_value, damage_weight, cost_weight, replicates,
                                        seed, baseline, feasible, belief)
end

"""
    mildew_monitoring_study(prob; season = 1, days, leaves_per_day = 50,
                            visible = true, latent_visible = 0.0, species = 1)

Construct a `MildewSurveyStudy <: DecisionAnalysis.AbstractStudyDesign` modelling binomial
leaf-inspection surveys on `days` of `season` (inspecting `leaves_per_day` leaves per day).

For [`MildewProblem`](@ref) and [`SpatialMildewProblem`](@ref), observed counts follow a
binomial distribution with probability given by visible or total incidence; for
[`HamelinProblem`](@ref), counts track species frequency among singly infected leaves.
Supports `DecisionAnalysis.simulate_study`, exact binomial
`DecisionAnalysis.study_loglikelihood`, and `DecisionAnalysis.SummaryStatistics` for EVSI.
Requires `using DecisionAnalysis`.
"""
function mildew_monitoring_study(prob; season::Integer=1, days,
                                 leaves_per_day::Integer=50, visible::Bool=true,
                                 latent_visible::Real=0.0, species::Integer=1)
    ext = _require_da_ext(:mildew_monitoring_study)
    return ext._mildew_monitoring_study(prob; season, days, leaves_per_day, visible,
                                        latent_visible, species)
end
