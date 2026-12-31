## Backend-independent representation of the model

"""
    StructuralModel(rhs::Function, observe::Function, initial::Function; pnames::AbstractVector, kwargs...)
    StructuralModel(observe::Function; pnames::AbstractVector, xdim::Int=1, kwargs...)
    StructuralModel(prob::ODEProblem, observe::Function, initial=prob.u0; pnames::AbstractVector, kwargs...)
Symbolic representation of a model for the analysis of its structural identifiability via [`SymmetryDetection`](@ref).

The first method describes the ODE model `u' = rhs(u,θ,t)` with `u(0) = initial(θ)` and observables `observe(u,θ,t)`.
The second method describes a non-ODE model `y = observe(x,θ)`, which is assumed to be observed for generic values of `x`.

The third method uses the right-hand side of an `ODEProblem`, which may also be in-place. The values of `prob.p` are treated as unknown, whereas the initial values `prob.u0` are treated as known,
unless they are given as a function `initial(θ)`. If this function or `observe` depend on further parameters, their names must be appended to `pnames`, e.g. `["k1", "k2", "scale"]` where `prob.p` has two components.
If `prob.p` is a `NamedTuple`, its names are used by default and `θ` is also a `NamedTuple`.

All functions must be out-of-place and are evaluated with symbolic variables from `Symbolics.jl`.
If `InformationGeometry.jl` is loaded, a `StructuralModel` can also be constructed from any `DataModel`, `ConditionGrid` or `ModelMap`.

Kwargs:
* `pnames`: names of the parameters `θ`
* `positive`: `Bool` or vector of parameter names whose values are known to be positive. Default is `true`.
* `fixed`: vector of parameter names whose values are known
* `ynames`, `statenames`: names of observables and states
"""
struct StructuralModel
    # Internally, unique names (aliases) p1,...; x1,...; w1,...; y1,...; are used for parameters, states, inputs and observables since arbitrary names are not permitted by symident
    pnames::Vector{Symbol}
    statenames::Vector{Symbol}
    inputnames::Vector{Symbol}
    ynames::Vector{Symbol}
    rhs::Vector{String}
    initial::Vector{String}
    obs::Vector{String}
    positive::Union{Bool,Vector{Symbol}}
    fixed::Vector{Symbol}
end

# Collects independent parts of the model, e.g. different experimental conditions
struct ModelBuilder
    params::Vector{Num}
    M::StructuralModel
    function ModelBuilder(pnames::AbstractVector{<:StringOrSymb}; positive::Union{Bool,AbstractVector}=true, fixed::AbstractVector=Symbol[])
        P = Symbol.(pnames)
        allunique(P) || throw(ArgumentError("Parameter names must be unique, got $P."))
        Pos = positive isa Bool ? positive : ToAlias(P, positive)
        new([SymVar("p$i") for i in eachindex(P)], StructuralModel(P, Symbol[], Symbol[], Symbol[], String[], String[], String[], Pos, ToAlias(P, fixed)))
    end
end

"Convert names or indices of parameters to aliases."
ToAlias(pnames::AbstractVector{Symbol}, X::AbstractVector) = Symbol[ToAlias(pnames, x) for x in X]
ToAlias(pnames::AbstractVector{Symbol}, i::Int) = (checkbounds(pnames, i);  Symbol("p$i"))
function ToAlias(pnames::AbstractVector{Symbol}, S::StringOrSymb)
    i = findfirst(isequal(Symbol(S)), pnames)
    isnothing(i) && throw(ArgumentError("Unknown parameter $S, available parameters are $pnames."))
    Symbol("p$i")
end

const TIME = :time

_Num(X::AbstractArray) = Num[x for x in X]
_Num(x::Number) = Num[x]

# Evaluate user-defined function with symbolic input
function Trace(F::Function, what::AbstractString)
    try
        F()
    catch E
        E isa InterruptException && rethrow()
        throw(ArgumentError("Unable to represent the $what symbolically. Typical causes are branches `if x > 0` on variables (use `ifelse` instead), numerical solvers or " *
            "functions which are restricted to `Float64`. The error was:\n" * first(sprint(showerror, E), 500)))
    end
end

function AddStates!(B::ModelBuilder, names::AbstractVector{<:StringOrSymb})
    n = length(B.M.statenames);    append!(B.M.statenames, Symbol.(names))
    [SymVar("x$(n+i)") for i in eachindex(names)]
end
function AddInputs!(B::ModelBuilder, names::AbstractVector{<:StringOrSymb})
    n = length(B.M.inputnames);    append!(B.M.inputnames, Symbol.(names))
    [SymVar("w$(n+i)") for i in eachindex(names)]
end
function AddDynamics!(B::ModelBuilder, rhs, initial)
    append!(B.M.rhs, SymidentString.(_Num(rhs)));    append!(B.M.initial, SymidentString.(_Num(initial)))
    @assert length(B.M.rhs) == length(B.M.initial) == length(B.M.statenames) "Got $(length(B.M.statenames)) states, $(length(B.M.rhs)) equations and $(length(B.M.initial)) initial values."
end
function AddObservables!(B::ModelBuilder, obs, names::Union{Nothing,AbstractVector{<:StringOrSymb}}=nothing)
    Obs = SymidentString.(_Num(obs));    n = length(B.M.obs)
    @assert isnothing(names) || length(names) == length(Obs) "Got $(length(Obs)) observables but names $names."
    append!(B.M.obs, Obs);    append!(B.M.ynames, isnothing(names) ? [Symbol("y$(n+i)") for i in eachindex(Obs)] : Symbol.(names))
end

function StructuralModel(rhs::Function, observe::Function, initial::Function; pnames::AbstractVector{<:StringOrSymb}, ynames=nothing, statenames=nothing, kwargs...)
    B = ModelBuilder(pnames; kwargs...);    θ = B.params;    t = SymVar(TIME)
    u0 = _Num(Trace(()->initial(θ), "initial values"))
    u = AddStates!(B, isnothing(statenames) ? ["u$i" for i in eachindex(u0)] : statenames)
    AddDynamics!(B, Trace(()->rhs(u, θ, t), "right-hand side of the ODE"), u0)
    AddObservables!(B, Trace(()->observe(u, θ, t), "observables"), ynames)
    B.M
end
function StructuralModel(observe::Function; pnames::AbstractVector{<:StringOrSymb}, xdim::Int=1, ynames=nothing, xnames=(xdim == 1 ? ["x"] : ["x$i" for i in 1:xdim]), kwargs...)
    B = ModelBuilder(pnames; kwargs...)
    x = AddInputs!(B, xnames)
    AddObservables!(B, Trace(()->observe(xdim == 1 ? x[1] : x, B.params), "model"), ynames)
    B.M
end

pnames(M::StructuralModel) = M.pnames
IsODE(M::StructuralModel) = !isempty(M.statenames)

const ALIAS = r"\b[pxwy]\d+\b"
# Dictionary from alias to actual name
function AliasDict(M::StructuralModel)
    Dict{Symbol,Symbol}(Symbol(base, i) => name for (base, names) in ((:p, M.pnames), (:x, M.statenames), (:w, M.inputnames), (:y, M.ynames)) for (i, name) in enumerate(names))
end
InsertNames(S::AbstractString, Names::AbstractDict{Symbol,Symbol}) = replace(S, ALIAS => (s->string(get(Names, Symbol(s), s))))

"Unknown parameters which do not occur in the model at all, which is not permitted by symident."
AbsentParams(M::StructuralModel) = (Known = OccuringAliases(M) ∪ M.fixed;  [i for i in eachindex(M.pnames) if Symbol("p$i") ∉ Known])
OccuringAliases(M::StructuralModel) = Set(Symbol(m.match) for S in Iterators.flatten((M.rhs, M.initial, M.obs)) for m in eachmatch(ALIAS, S))

function Base.show(io::IO, ::MIME"text/plain", M::StructuralModel)
    Names = AliasDict(M)
    println(io, "StructuralModel with $(length(M.statenames)) states, $(length(M.obs)) observables and $(length(M.pnames)) parameters: ", join(M.pnames, ", "))
    for i in eachindex(M.rhs)
        println(io, "  $(M.statenames[i])' = ", InsertNames(M.rhs[i], Names), ",   $(M.statenames[i])(0) = ", InsertNames(M.initial[i], Names))
    end
    print(io, join(("  $(M.ynames[i]) = " * InsertNames(M.obs[i], Names) for i in eachindex(M.obs)), "\n"))
end
Base.show(io::IO, M::StructuralModel) = print(io, "StructuralModel($(length(M.statenames)) states, $(length(M.obs)) observables, $(length(M.pnames)) parameters)")
