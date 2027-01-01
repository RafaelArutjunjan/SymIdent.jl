# SymIdent.jl

[![CI](https://github.com/RafaelArutjunjan/SymIdent.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/RafaelArutjunjan/SymIdent.jl/actions/workflows/CI.yml)

Structural identifiability analysis in Julia via the Lie symmetries of a model, using the Python package [symident](https://github.com/dModverse/symident).

A model is structurally non-identifiable if its parameters can be changed without any effect on the predictions, i.e. they cannot be determined uniquely even from perfect data. `SymIdent.jl`

* decides whether this is the case and returns the **non-identifiable directions as closed formulas**,
* finds **discrete symmetries** such as the exchange of two rates, which lead to multiple equivalent optima,
* removes both from the model via a **reparametrization** in terms of identifiable parameters.

It can be applied to ODE models given as Julia functions or `ODEProblem`, to models `y(x,θ)` without an ODE and to any model from [InformationGeometry.jl](https://github.com/RafaelArutjunjan/InformationGeometry.jl).

**Contents:** [Installation](#installation) · [Quick start](#quick-start) · [Defining models](#defining-models) · [Results](#results) · [Options](#options) · [InformationGeometry.jl](#usage-with-informationgeometryjl) · [Examples](#examples) · [Names of the reduced parameters](#names-of-the-reduced-parameters) · [Related packages](#related-packages) · [Limitations](#limitations)

## Installation

```julia-repl
pkg> add https://github.com/RafaelArutjunjan/SymIdent.jl
```

Requires Julia 1.10 or later. No existing Python installation is needed: symident and its dependencies are installed automatically into a separate environment when the package is first loaded, which requires an internet connection. [msolve](https://msolve.lip6.fr), which is used for the discrete symmetries, is also included. symident is available for Linux, Windows and macOS on Apple silicon.

## Quick start

A substance decays via an intermediate, which is measured on an unknown scale `s`. The initial amount `A0` is also unknown:

```julia
using SymIdent, OrdinaryDiffEq

f!(du,u,p,t) = (du[1] = -p[1]*u[1];  du[2] = p[1]*u[1] - p[2]*u[2];  nothing)
prob = ODEProblem(f!, [1.0, 0.0], (0.0, 10.0), [0.7, 0.3])

initial(θ) = [θ[3], 0.0]
observe(u,θ,t) = θ[4]*u[2]
M = StructuralModel(prob, observe, initial; pnames=["k1","k2","A0","s"])

S = SymmetryDetection(M; mode=:global)
```
```
SymmetryDetection: rank 3 / 4 (proven), 1 non-identifiable direction
  scaling (exact):  ξ(A0) = A0,  ξ(s) = -s
  Discrete symmetries:
    (exact)  k1 ↦ k2,  k2 ↦ k1,  s ↦ (k1*s) / k2
```

There are only three identifiable parameters, since increasing `A0` can be compensated by decreasing `s`. In addition, both rates can be exchanged. If `k1` is known to be the larger rate, both ambiguities can be removed:

```julia
R = SymmetryReduction(S; branch="k1 > k2")
```
```
Reparametrization from 4 to 3 parameters: delta, k2, A0*s
  k1 = delta + k2
  A0 = 1
  s = A0*s
where
  delta = k1 - k2
```

Without `branch`, only the non-identifiable direction is removed. The result contains the functions which convert between both sets of parameters, such that the original implementation of the model can still be used:

```julia
θ = [0.7, 0.3, 2.0, 1.5]
ϑ = R.InverseEmbedding(θ) # [0.4, 0.3, 3.0]
R.Embedding(ϑ)            # [0.7, 0.3, 1.0, 3.0]

predict(θ) = [observe(u,θ,0) for u in solve(remake(prob; u0=initial(θ), p=θ), Tsit5(); saveat=0.5, abstol=1e-10, reltol=1e-10).u]
maximum(abs, predict(θ) - predict(R.Embedding(ϑ))) < 1e-8 # true
```

## Defining models

```julia
# ODE:      rhs(u,θ,t), observables(u,θ,t), initial values(θ)
StructuralModel((u,θ,t)->[-θ[1]*u[1]], (u,θ,t)->θ[2]*u[1], θ->[θ[3]]; pnames=["k","s","A0"])

# ODEProblem with known initial values prob.u0
StructuralModel(prob, (u,θ,t)->u[2]; pnames=["k1","k2"])

# non-ODE:  y(x,θ)
StructuralModel((x,θ)->(θ[1]+θ[2])*x + θ[3]; pnames=["a","b","c"])
```

All functions must be out-of-place, only the right-hand side of an `ODEProblem` may also be in-place. Multiple observables are returned as vector.

| Kwarg of `StructuralModel` | |
|---|---|
| `pnames` | names of the parameters. For an `ODEProblem`, those which only occur in `observe` or `initial` are appended to the ones in `prob.p`. |
| `fixed` | names of parameters whose values are known |
| `positive=true` | whether the parameters are known to be positive, alternatively a vector with the names of the positive ones |
| `ynames`, `statenames` | names of observables and states |

## Results

| Function | |
|---|---|
| `SymmetryDetection(M)` | determines the non-identifiable directions, with `mode=:global` also the discrete symmetries |
| `DiscreteSymmetries(S)` | adds the discrete symmetries to an existing result `S` |
| `IsIdentifiable(S)` | summarizes the result as `true`, `false` or `missing` if undecided. `IsIdentifiable(S, "k1")` only refers to a single parameter. |
| `IdentifiableParameters(S)` | names of all parameters which are identifiable |
| `Generator(S, θ)` | matrix whose columns are the non-identifiable directions at `θ` |
| `EquivalentParameters(S, θ)` | other parameters with the same predictions due to discrete symmetries |
| `SymmetryReduction(S)` | reparametrization in terms of fewer parameters |

* `rank 3 / 4` means that three independent combinations of the four parameters are identifiable, where `proven` refers to the status of this number.
* `ξ(A0) = A0,  ξ(s) = -s` is the direction in which the parameters can be changed: a relative increase of `A0` is compensated by the same relative decrease of `s`. Parameters which are not listed are unaffected.
* `exact` means that the symmetry was proven in exact arithmetic.
* `k1 ↦ k2,  k2 ↦ k1,  s ↦ (k1*s) / k2` means that replacing all three values simultaneously leads to the same predictions.

Without `mode=:global`, only local identifiability is determined, i.e. `IsIdentifiable(S)` does not rule out that there are other isolated solutions. For the model from above:

```julia
IdentifiableParameters(SymmetryDetection(M)) # [:k1, :k2]
IdentifiableParameters(S)                    # Symbol[], since k1 and k2 can be exchanged
```

## Options

| Kwarg of `SymmetryDetection` | |
|---|---|
| `mode=:local` | `:global` also determines discrete symmetries. This has no time limit, the effort can be restricted e.g. via `global_options=(msolve_work=1e8,)`. |
| `events` | instantaneous changes of a state, e.g. `[(var="u1", time=1, value=2, method="add")]` with `method` `"add"`, `"multiply"` or `"replace"` |
| `fixed`, `positive` | names of parameters whose values are known or known to be positive. By default, the settings of the model are used. |
| `equilibrate=true` | for models which start in steady state |
| `scalings_only=true` | only determines scaling symmetries, which is fast but not sufficient to prove that a model is identifiable |

| Kwarg of `SymmetryReduction` | |
|---|---|
| `fixed` | names of parameters to be fixed, which allows for choosing the parameter that is eliminated. Their values are given by the second argument, e.g. `SymmetryReduction(S, θ; fixed=["s"])`. |
| `branch` | inequality such as `"k1 > k2"`, which restricts the model to one side of a discrete symmetry. The new parameter `delta` is the difference of both sides and must be positive. |

See the docstrings for further details, e.g. `?SymmetryDetection`.

## Usage with InformationGeometry.jl

Any `DataModel`, `ConditionGrid` or `ModelMap` from [InformationGeometry.jl](https://github.com/RafaelArutjunjan/InformationGeometry.jl) can be analyzed directly, irrespective of whether it is based on an ODE. For the model from above:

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

The result is the same as above. `SymmetryReduction` now directly returns a new `DataModel`:

* `SymmetryReduction(DM, S)` has the parameters `k1, k2, A0*s`.
* `SymmetryReduction(DM, S; fixed=["s"])` instead fixes `s` to its current value.
* `SymmetryReduction(DM, S; branch="k1 > k2")` has the parameters `delta, k2, A0*s`, such that only one of the two equivalent optima remains.

| Additional kwarg of `SymmetryDetection` | |
|---|---|
| `design=:generic` | `:data` only uses the `x`-values of the data set instead of arbitrary values (non-ODE models only). |
| `errormodel=true` | includes the error parameters of `DataSetUncertain` |
| `fixed`, `positive` | as for `StructuralModel`. By default, `positive` is inferred from the `Domain`. |
| `verify=true` | numerically compares the symbolic model and the detected symmetries with the predictions of the `DataModel` |

## Examples

### Lotka-Volterra model where only the prey is observed

```julia
using SymIdent, OrdinaryDiffEq

lotka(u,θ,t) = [θ[1]*u[1] - θ[2]*u[1]*u[2],  θ[3]*u[1]*u[2] - θ[4]*u[2]]
initial(θ) = [θ[5], θ[6]]
observe(u,θ,t) = u[1]
names = ["α","β","δ","γ","x0","y0"]

S = SymmetryDetection(StructuralModel(lotka, observe, initial; pnames=names))
```
```
SymmetryDetection: rank 5 / 6 (proven), 1 non-identifiable direction
  scaling (exact):  ξ(β) = β,  ξ(y0) = -y0
```

The absolute number of predators cannot be determined, i.e. doubling `β` and halving `y0` leads to the same solution for the prey:

```julia
predict(θ) = [observe(u,θ,0) for u in solve(ODEProblem(lotka, initial(θ), (0.0,10.0), θ), Tsit5(); saveat=0.1, abstol=1e-10, reltol=1e-10).u]
θ = [1.5, 1.0, 0.8, 3.0, 1.0, 0.5]
maximum(abs, predict(θ) - predict(θ .* [1,2,1,1,1,1/2])) < 1e-8 # true
```

Candidate measurements can be compared before performing an experiment. Here, the sum of both populations is already sufficient, whereas their ratio is not:

```julia
IsIdentifiable(SymmetryDetection(StructuralModel(lotka, (u,θ,t)->u[1]+u[2], initial; pnames=names))) # true
IsIdentifiable(SymmetryDetection(StructuralModel(lotka, (u,θ,t)->u[2]/u[1], initial; pnames=names))) # false
```

### Plasma concentration after an oral dose

A dose of 100 is absorbed with rate `ka` and bioavailability `F`, and eliminated with clearance `CL` from the volume `V`:

```julia
pk(u,θ,t) = ((ka, CL, V, F) = θ;  [-ka*u[1],  ka*u[1] - CL/V*u[2]])
M = StructuralModel(pk, (u,θ,t)->u[2]/θ[3], θ->[100*θ[4], 0]; pnames=["ka","CL","V","F"], statenames=["gut","plasma"])

S = DiscreteSymmetries(SymmetryDetection(M))
```
```
SymmetryDetection: rank 3 / 4 (proven), 1 non-identifiable direction
  scaling (exact):  ξ(CL) = CL,  ξ(V) = V,  ξ(F) = F
  Discrete symmetries:
    (exact)  ka ↦ CL / V,  V ↦ CL / ka
```

`CL`, `V` and `F` can only be determined relative to each other. In addition, the rates of absorption and elimination can be exchanged, which is known as flip-flop kinetics:

```julia
EquivalentParameters(S, [1.0, 5.0, 25.0, 0.8]) # [[0.2, 5.0, 5.0, 0.8]]
```

If absorption is known to be faster than elimination, both ambiguities can be removed from the model:

```julia
SymmetryReduction(S; branch="ka > CL/V")
```
```
Reparametrization from 4 to 3 parameters: delta, V / CL, F / CL
  ka = (1 + delta) / (V / CL)
  CL = 1
  V = V / CL
  F = F / CL
where
  delta = -1 + (V*ka) / CL
```

Both ambiguities are also resolved by an additional intravenous dose:

```julia
DiscreteSymmetries(SymmetryDetection(M; events=[(var="plasma", time=24, value=50, method="add")]))
```
```
SymmetryDetection: rank 4 / 4 (proven), locally identifiable
  No discrete symmetries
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

## Related packages

### StructuralIdentifiability.jl

[StructuralIdentifiability.jl](https://github.com/SciML/StructuralIdentifiability.jl) is based on differential algebra instead of symmetries. Both packages complement each other:

* `SymIdent.jl` describes how the parameters can be changed without any effect, via directions and maps, and uses them for a reparametrization of the model, whereas `StructuralIdentifiability.jl` classifies arbitrary functions of the parameters and determines generators of all identifiable functions.
* `SymIdent.jl` also supports non-rational models, e.g. with unknown Hill exponents, as well as events and models without an ODE.
* `StructuralIdentifiability.jl` does not require Python and also supports inputs, the observability of states, discrete-time models and `ModelingToolkit`.

### dMod2 and symident

[dMod2](https://github.com/dModverse/dMod2) provides access to symident from R. The names correspond to each other as follows:

| dMod2 (R) | symident (Python) | SymIdent.jl |
|---|---|---|
| `f`, `g`, `trafo` | `Model(...)` | `StructuralModel(rhs, observe, initial)` or a `DataModel` |
| `symmetryDetection()` | `detect()` | `SymmetryDetection()` |
| `symmetryReduction()` | `reduce()` | `SymmetryReduction()` |
| `discreteSymmetries(res)` | `res.discrete()` | `DiscreteSymmetries(S)` |
| `res$identifiable` | `res.identifiable` | `IsIdentifiable(S)`, `IdentifiableParameters(S)` |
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
* An `ODEProblem` which was generated by `ModelingToolkit` is not supported directly.
* Priors, measured values and their uncertainties are not taken into account.
* symident is used via its JSON interface, which is not a documented API. Therefore, only versions 0.19.x are permitted.
* symident runs within the Julia process, i.e. only on a single core.

## License

MIT. The methods are implemented by [symident](https://github.com/dModverse/symident), which was developed by Simon Beyer, see its [documentation](https://dmodverse.github.io/symident/).
