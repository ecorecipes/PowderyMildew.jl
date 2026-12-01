# Leaf-level model

```@meta
CurrentModule = PowderyMildew
```

## Parameters and forcing

```@docs
MildewParameters
SeasonForcing
FlushProduction
ReleaseHazard
DailySeries
beta_response
FungicideSchedule
degree_day_rate
```

## Problem and solution

```@docs
MildewProblem
CommonSolve.solve
MildewSolution
leaf_area
visible_incidence
infected_area
winter_inoculum
```

## Decision analysis

`PowderyMildew.jl` implements the `EcologicalInterfaces.jl` adapter verbs (`with_parameters`,
`apply_action`, `simulate`, `outcome`) and provides a weak-dependency extension for
`DecisionAnalysis.jl` covering spray-timing control actions, net yield-loss utilities, and
leaf-inspection monitoring studies for EVSI.

```@docs
SprayAction
ManagedMildewProblem
mildew_utility
mildew_decision_problem
mildew_monitoring_study
```

## Errors

```@docs
PowderyMildewError
SolverError
```
