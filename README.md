# SymIdent.jl

Structural identifiability analysis in Julia via the Lie symmetries of a model, using the Python package [symident](https://github.com/dModverse/symident). The Python environment and [msolve](https://msolve.lip6.fr) are installed automatically.

A model is structurally non-identifiable if its parameters can be changed without any effect on the predictions. `SymIdent.jl` determines the corresponding directions as closed formulas and can remove them via a reparametrization.

## Usage with InformationGeometry.jl

Any `DataModel`, `ConditionGrid` or `ModelMap` from [InformationGeometry.jl](https://github.com/RafaelArutjunjan/InformationGeometry.jl) can be analyzed directly, irrespective of whether it is based on an ODE:

```julia
using SymIdent, InformationGeometry, SciMLBase

rhs!(du,u,p,t) = (du[1] = -p[1]*u[1];  du[2] = p[1]*u[1] - p[2]*u[2];  nothing)
Mod = GetModel(ODEFunction{true}(rhs!), θ->([θ[3], 0.0], θ[1:2]), (u,t,θ)->[θ[4]*u[2]];
                pnames=["k1","k2","A0","s"], Domain=HyperCube(zeros(4), fill(10.,4)))
ts = 0.5:0.5:10;    θ = [0.7, 0.3, 2.0, 1.5]
DM = DataModel(DataSet(ts, Mod(ts, θ), fill(0.1, length(ts))), Mod, θ, true)

S = SymmetryDetection(DM; mode=:global)
```
```
SymmetryDetection: rank 3 / 4 (proven), 1 non-identifiable direction
  scaling (exact):  ξ(A0) = A0,  ξ(s) = -s
  Discrete symmetries:
    (exact)  k1 ↦ k2,  k2 ↦ k1,  s ↦ (k1*s) / k2
```

* `IsIdentifiable(S)` summarizes the result as `true`, `false` or `missing` if undecided.
* `DiscreteSymmetries(S)` adds the discrete symmetries to a result which was obtained without `mode=:global`.
* `Generator(S, θ)` evaluates the non-identifiable directions, `EquivalentParameters(S, θ)` returns the other isolated solutions.
* `SymmetryReduction(DM, S)` returns a new `DataModel` with parameters `k1, k2, A0*s`. `SymmetryReduction(DM, S; fixed=["s"])` instead fixes `s` to its current value.

| Kwarg of `SymmetryDetection` | |
|---|---|
| `mode=:local` | `:global` also determines discrete symmetries. There is no time limit, see `global_options`. |
| `design=:generic` | `:data` only uses the `x`-values of the data set instead of arbitrary values (non-ODE models only). |
| `errormodel=true` | includes the error parameters of `DataSetUncertain` |
| `events` | effect of callbacks, e.g. `[(var="u1", time=1, value=2, method="add")]` |
| `fixed`, `positive` | names of known or positive parameters. By default, `positive` is inferred from the `Domain`. |
| `verify=true` | numerically compares the symbolic model and the detected symmetries with the predictions of the `DataModel` |

## Usage without InformationGeometry.jl

```julia
# ODE:      rhs(u,θ,t), observables(u,θ,t), initial values(θ)
M = StructuralModel((u,θ,t)->[-θ[1]*u[1]], (u,θ,t)->θ[2]*u[1], θ->[θ[3]]; pnames=["k","s","A0"])
# non-ODE:  y(x,θ)
M = StructuralModel((x,θ)->(θ[1]+θ[2])*x + θ[3]; pnames=["a","b","c"])
S = SymmetryDetection(M);    R = SymmetryReduction(S)
R.pnames, R.Embedding, R.InverseEmbedding
```

## Names of the reduced parameters

New parameters are named by their formula, e.g. `A0*s` or `a + b`. Parameters which result from curved symmetries are instead called `q_1`, `q_2`, ... because their formulas are typically long. Their definitions are displayed with the result of `SymmetryReduction(S)`, stored in its field `InverseEmbeddingExpr`, and logged by `SymmetryReduction(DM, S)`:

```julia
# Reversible binding L + R ⇌ C, where only the complex C is measured on an unknown scale
M = StructuralModel((u,θ,t)->(v = θ[1]*u[1]*u[2] - θ[2]*u[3];  [-v, -v, v]), (u,θ,t)->θ[5]*u[3], θ->[θ[3], θ[4], 0.0];
                pnames=["kon","koff","L0","R0","s"])
SymmetryReduction(SymmetryDetection(M))
```
```
Reparametrization from 5 to 3 parameters: q_1, q_2, q_3
  kon = sqrt(q_1)
  koff = q_2
  L0 = 1
  R0 = 1
  s = sqrt(q_3)
where
  q_1 = L0*R0*(kon^2)
  q_2 = koff - 2sqrt(L0*R0*(kon^2)) + L0*kon + R0*kon
  q_3 = L0*R0*(s^2)
```

## Comparison with dMod2 and symident

[dMod2](https://github.com/dModverse/dMod2) provides access to symident from R. The names correspond to each other as follows:

| dMod2 (R) | symident (Python) | SymIdent.jl |
|---|---|---|
| `f`, `g`, `trafo` | `Model(...)` | `StructuralModel(rhs, observe, initial)` or a `DataModel` |
| `symmetryDetection()` | `detect()` | `SymmetryDetection()` |
| `symmetryReduction()` | `reduce()` | `SymmetryReduction()` |
| `discreteSymmetries(res)` | `res.discrete()` | `DiscreteSymmetries(S)` |
| `res$identifiable` | `res.identifiable` | `IsIdentifiable(S)` |
| `res$symmetries[[1]]$generator` | `res.symmetries[0].generator` | `S.symmetries[1].ξ`, numerically `Generator(S, θ)` |
| `res$discreteSymmetries[[1]]$map` | `res.discrete_symmetries[0]["map"]` | `S.discrete[1].map`, numerically `EquivalentParameters(S, θ)` |
| `red$trafo` | `red.trafo` | `R.EmbeddingExpr`, numerically `R.Embedding(ϑ)` |
| `scalingsOnly`, `globalOptions`, `dPoly`, ... | `scalings_only`, `global_options`, `d_poly`, ... | as in Python |

* For `mode=:global`, `IsIdentifiable(S)` also requires that there are no other isolated solutions, whereas `identifiable` only refers to local identifiability.
* For scalings, dMod2 and symident keep the name of a parameter although its meaning changes, e.g. `Vmax` instead of `Vmax / Km`. `SymIdent.jl` uses the formula as the new name.
* Which parameter is set to 1 can differ, i.e. the results can be different but equivalent reparametrizations. It can be chosen via `fixed`.

## Limitations

* Models are translated by evaluating them with variables from `Symbolics.jl`. Branches such as `if x > 0` must be written as `ifelse`.
* Callbacks are not translated automatically and require `events`. DDEs, SDEs and mass matrices are not supported.
* Priors, measured values and their uncertainties are not taken into account.
* symident is used via its JSON interface, which is not a documented API. Therefore, only versions 0.19.x are permitted.
* symident runs within the Julia process, i.e. only on a single core.
