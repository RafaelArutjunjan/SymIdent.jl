"""
Generator `X = Σᵢ ξᵢ(θ) ∂ᵢ` of a continuous symmetry, i.e. a direction in parameter space along which the predictions of the model do not change.

* `kind`: e.g. `:scaling`, `:translation`, `:curved`
* `level`: `:exact` if proven over the rational numbers
* `ξ`: vector of components, one for each parameter. `nothing` if no closed form was found, see `support` for the affected parameters.
"""
struct Symmetry
    kind::Symbol
    level::Symbol
    support::Vector{Int}
    ξ::Union{Nothing,Vector{Num}}
    Raw::Dict{String,Any}
end

"""
Discrete symmetry `θ ↦ map(θ)` such as an exchange of two rates, which leaves the predictions of the model unchanged.
"""
struct DiscreteSymmetry
    level::Symbol
    changes::Vector{Int}
    map::Vector{Num}
    Raw::Dict{String,Any}
end

"""
    SymmetryDetection(M::StructuralModel; mode::Symbol=:local, fixed=Symbol[], positive=nothing, events=nothing, options...)
    SymmetryDetection(DM::AbstractDataModel; design::Symbol=:generic, errormodel::Bool=true, verify::Bool=true, kwargs...)
Determines all symmetries of the parameters which leave the predictions of a model unchanged.
The parameters are locally structurally identifiable if and only if there are no continuous symmetries.

The result is independent of the recorded values and their uncertainties, and does not take into account any priors.

Kwargs:
* `mode=:global` also determines discrete symmetries, i.e. whether multiple isolated parameter configurations lead to the same predictions.
  This has no time limit and can take many minutes. The effort can be restricted e.g. via `global_options=(msolve_work=1e8,)`.
* `fixed`, `positive`: names of parameters whose values are known or known to be positive, see [`StructuralModel`](@ref). By default, the settings of the model are used.
* `events`: vector of `NamedTuple`s such as `(var=:u2, time=1, value="k1+3", method="add")` which describe instantaneous changes of a state at a given time, where `method`
  is one of `"replace"`, `"add"` and `"multiply"`. States are specified by their name or index. Instead of `time`, a condition `root="u1-k2"` can be given.
* `equilibrate=true` for models which start in steady state, where `free_initial` contains the names of states whose resting values are free
* `scalings_only=true` only determines scaling symmetries, which is fast but not sufficient to prove that a model is identifiable.
* `gauge_preference`: names of parameters which are preferably held fixed to simplify the remaining symmetries, or `"auto"`. These are also fixed by [`SymmetryReduction`](@ref).
* Other `options` are passed on to symident: `control`, `reconstruct`, `reduce_cq`, `sym_engine` and `verify`.

Kwargs for objects from `InformationGeometry.jl`:
* `design=:generic` assumes that the model is observed for arbitrary values of the independent variable.
  `design=:data` instead only takes into account the values contained in the data, which is only possible for non-ODE models.
* `errormodel=true` also includes error parameters, where the uncertainty is treated as an additional observable.
* `verify=true` numerically checks the symbolic representation of the model as well as the detected symmetries.

See also [`SymmetryReduction`](@ref), [`DiscreteSymmetries`](@ref), [`EquivalentParameters`](@ref).
"""
struct SymmetryDetection
    Model::StructuralModel
    symmetries::Vector{Symmetry}
    discrete::Vector{DiscreteSymmetry}
    absent::Vector{Int} # parameters which do not occur in the model
    rank::Union{Nothing,Int} # unknown for scalings_only=true
    rankstatus::Symbol
    mode::Symbol
    Raw::Dict{String,Any}
end

ParamVars(M::StructuralModel) = Dict{Symbol,Num}(Symbol(:p, i) => SymVar(name) for (i, name) in enumerate(M.pnames))
AliasIndex(S::StringOrSymb) = parse(Int, match(r"^p(\d+)$", string(S))[1])

function Symmetry(M::StructuralModel, D::Dict{String,Any})
    G = D["generator"];    support = sort!(AliasIndex.(isnothing(D["support"]) ? collect(keys(something(G, Dict()))) : D["support"]))
    ξ = isnothing(G) || !get(D, "explicit", true) ? nothing : _EvalComponents(M, something(get(D, "display", nothing), G), zeros(Num, length(M.pnames)))
    Symmetry(Symbol(something(get(D, "kind", nothing), :unknown)), Symbol(something(get(D, "level", nothing), :unknown)), support, ξ, D)
end
function DiscreteSymmetry(M::StructuralModel, D::Dict{String,Any}, Blocks::AbstractVector=[])
    Vars = Dict{Symbol,Num}(Symbol(:p, i) => SymVar("p$i") for i in eachindex(M.pnames));    New = LiftMap(D["map"], Blocks, Vars)
    # Names of parameters might coincide with aliases
    ToNames(ex) = EvalSymident(SymidentString(ex), ParamVars(M))
    changes = [i for i in eachindex(M.pnames) if !_IsZero(New[Symbol(:p, i)] - Vars[Symbol(:p, i)])]
    DiscreteSymmetry(Symbol(D["level"]), changes, Num[i ∈ changes ? ToNames(New[Symbol(:p, i)]) : SymVar(M.pnames[i]) for i in eachindex(M.pnames)], D)
end

# If there are also continuous symmetries, symident determines the discrete symmetries of the reduced model where some parameters are eliminated.
# To obtain a map of the original parameters, the reduction must be undone block by block.
function LiftMap(Map::AbstractDict, Blocks::AbstractVector, Vars::Dict{Symbol,Num})
    Stages = [Dict{Symbol,Any}(Vars)]
    foreach(B -> push!(Stages, ParameterFormulas([B], Stages[end])), Blocks)
    New = merge(Stages[end], Dict{Symbol,Any}(Symbol(k) => EvalSymident(v, Stages[end]) for (k, v) in Map))
    for (B, Old) in Iterators.reverse(zip(Blocks, Stages[1:end-1]))
        New = UndoBlock(B, New, Old)
    end;    New
end
# Eliminated parameters retain their old values and the remaining ones are determined such that the new parameters of the block have the given values.
# If this is not possible in closed form, the eliminated parameters are instead set to the constants which are used by symident.
function UndoBlock(B::AbstractDict, New::AbstractDict{Symbol}, Old::AbstractDict{Symbol})
    Get(key) = Dict(Symbol(k) => ParseSymident(string(v)) for (k, v) in something(get(B, key, nothing), Dict()))
    Eqs, Pins = Get("new_parameters"), Get("pins");    Pinned = Dict{Symbol,Any}(k => EvalSymident(ex, New) for (k, ex) in Pins)
    Held = [k for (k, ex) in Pins if isempty(FreeSymbols(ex))]
    Known = merge(New, Dict{Symbol,Any}(k => Old[k] for k in Held));    Unknown = setdiff(union(keys(Pins), map(FreeSymbols, values(Eqs))...), Held)
    Open = Dict{Symbol,Any}(Eqs)
    while !isempty(Open)
        found = nothing
        for (k, ex) in Open
            U = FreeSymbols(ex) ∩ Unknown;    length(U) == 1 || continue
            val = SolveAffine(ex, only(U), New[k], Known);    isnothing(val) && continue
            found = (k, only(U), val);    break
        end
        isnothing(found) && return merge(New, Pinned)
        k, u, val = found;    delete!(Open, k);    Known[u] = val;    setdiff!(Unknown, [u])
    end
    isempty(Unknown) ? Known : merge(New, Pinned)
end
# Solves ex(u) = rhs for u if ex is affine in u
function SolveAffine(ex, u::Symbol, rhs, Known::AbstractDict{Symbol})
    X = SymVar("unknown_");    F = EvalSymident(ex, merge(Known, Dict{Symbol,Any}(u => X)))
    slope = Symbolics.simplify(Symbolics.derivative(F, X));    any(isequal(Symbolics.unwrap(X)), Symbolics.get_variables(slope)) && return nothing
    _Simplify((rhs - Symbolics.substitute(F, Dict(X => 0))) / slope)
end
_Simplify(ex) = Num(Symbolics.simplify_fractions(Symbolics.unwrap(Num(ex))))
_IsZero(ex) = isequal(Symbolics.value(_Simplify(ex)), 0)
# Unspecified components keep given defaults
function _EvalComponents(M::StructuralModel, D::AbstractDict, Res::Vector{Num})
    Vars = ParamVars(M)
    for (key, val) in D
        Res[AliasIndex(key)] = EvalSymident(val, Vars)
    end;    Res
end

const DETECTIONOPTIONS = (:control, :cores, :equilibrate, :free_initial, :gauge_preference, :global_options, :reconstruct, :reduce_cq, :scalings_only, :sym_engine, :verify)

function SymmetryDetection(Model::StructuralModel; mode::Symbol=:local, fixed::AbstractVector=Symbol[], positive::Union{Nothing,Bool,AbstractVector}=nothing, events=nothing, options...)
    mode ∈ (:local, :global) || throw(ArgumentError("mode must be :local or :global, got $mode."))
    unknown = setdiff(keys(options), DETECTIONOPTIONS)
    isempty(unknown) || throw(ArgumentError("Unknown options for symident: $(join(unknown, ", ")). Available options are $(join(DETECTIONOPTIONS, ", "))."))
    # Parallelization in symident forks the current process, which would be Julia here
    get(options, :cores, 1) == 1 || throw(ArgumentError("Only cores=1 is supported since symident is executed within the Julia process."))
    mode === :global && get(options, :scalings_only, false) && throw(ArgumentError("Discrete symmetries cannot be determined for scalings_only=true."))
    M = _WithSettings(Model, fixed, positive);    absent = AbsentParams(M)
    spec = merge!(ModelSpec(M), Dict{String,Any}("mode" => mode, "reconstruct" => true), Dict{String,Any}(string(k) => TranslateOption(M, k, v) for (k, v) in options))
    isnothing(events) || (spec["events"] = [TranslateEvent(M, E) for E in events])
    # No unknown parameters in model
    if length(absent ∪ AliasIndex.(M.fixed)) == length(M.pnames)
        return SymmetryDetection(M, Symmetry[], DiscreteSymmetry[], absent, 0, :proven, mode, Dict{String,Any}())
    end
    SymmetryDetection(M, _Detect(M, spec), mode)
end
function _WithSettings(M::StructuralModel, fixed::AbstractVector, positive::Union{Nothing,Bool,AbstractVector})
    Pos = isnothing(positive) ? M.positive : positive isa Bool ? positive : ToAlias(M.pnames, positive)
    StructuralModel(M.pnames, M.statenames, M.inputnames, M.ynames, M.rhs, M.initial, M.obs, Pos, M.fixed ∪ ToAlias(M.pnames, fixed))
end
# Names in options are given by user, not by aliases
function TranslateOption(M::StructuralModel, key::Symbol, val)
    (key ∈ (:free_initial, :gauge_preference) && !isnothing(val)) || return val
    key === :gauge_preference && val isa StringOrSymb && lowercase(string(val)) == "auto" && return "AUTO"
    Names = val isa AbstractVector ? val : [val]
    key === :gauge_preference ? ToAlias(M.pnames, Names) : [_StateAlias(M, x) for x in Names]
end
function _StateAlias(M::StructuralModel, x)
    i = x isa Integer ? x : findfirst(isequal(Symbol(x)), M.statenames)
    i ∈ eachindex(M.statenames) || throw(ArgumentError("Unknown state $x, available states are $(M.statenames)."))
    Symbol("x$i")
end

# Ignore maps whose image always lies outside of the domain, e.g. changes of the sign of positive parameters
_RelevantMaps(Raw::AbstractDict) = filter(D -> get(D, "preserves_domain", nothing) !== false, something(get(Raw, "discrete_symmetries", nothing), []))

function SymmetryDetection(M::StructuralModel, Raw::Dict{String,Any}, mode::Symbol)
    for W in Raw["warnings"]
        @warn "symident: " * InsertNames(W, AliasDict(M))
    end
    discrete = _RelevantMaps(Raw)
    Blocks = isempty(discrete) ? [] : DiscreteBlocks(M, Raw)
    if isnothing(Blocks)
        @warn "Discrete symmetries exist but could not be expressed in terms of the original parameters."
        discrete = []
    end
    SymmetryDetection(M, Symmetry[Symmetry(M, D) for D in Raw["symmetries"]], DiscreteSymmetry[DiscreteSymmetry(M, D, Blocks) for D in discrete],
            AbsentParams(M), Raw["rank"], isnothing(Raw["rank"]) ? :unknown : Symbol(Raw["info"]["rank_status"]["status"]), mode, Raw)
end

"""
    DiscreteSymmetries(S::SymmetryDetection; options...) -> SymmetryDetection
Continues a local analysis with the global analysis, which determines discrete symmetries, i.e. whether multiple isolated parameter configurations lead to the same predictions.
The result is equivalent to `mode=:global` in [`SymmetryDetection`](@ref), where all previous settings such as `events` are retained.
The symmetries are contained in the field `discrete`, see also [`EquivalentParameters`](@ref).

This has no time limit and can take many minutes. The effort can be restricted via the `options`, which are passed on to symident:
`order`, `points`, `memory`, `experiments`, `msolve_work`, `msolve_terms`, `search_entries` and `elimination_terms`.
"""
function DiscreteSymmetries(S::SymmetryDetection; options...)
    unknown = setdiff(keys(options), GLOBALOPTIONS)
    isempty(unknown) || throw(ArgumentError("Unknown options for global analysis: $(join(unknown, ", ")). Available options are $(join(GLOBALOPTIONS, ", "))."))
    isnothing(S.rank) && throw(ArgumentError("Discrete symmetries cannot be determined for scalings_only=true."))
    isempty(S.Raw) && return SymmetryDetection(S.Model, S.symmetries, S.discrete, S.absent, S.rank, S.rankstatus, :global, S.Raw)
    spec = merge(S.Raw["spec"], ModelSpec(S.Model), Dict{String,Any}("mode" => :global, "global_options" => Dict{String,Any}(string(k) => v for (k, v) in options)))
    SymmetryDetection(S.Model, _Detect(S.Model, spec), :global)
end
const GLOBALOPTIONS = (:order, :points, :memory, :experiments, :msolve_work, :msolve_terms, :search_entries, :elimination_terms)

# Blocks of the reduction which was used for the global analysis, `nothing` if this cannot be determined
function DiscreteBlocks(M::StructuralModel, Raw::AbstractDict)
    section = get(something(get(Raw["info"]["discrete"], "reduced", nothing), Dict()), "section", nothing)
    if isnothing(section)
        return isempty(Raw["symmetries"]) && all(D -> all(k -> occursin(r"^p\d+$", k), keys(D["map"])), Raw["discrete_symmetries"]) ? [] : nothing
    end
    Red = _Parse(CallPython(SECTIONREDUCTION, M, Raw["json"]))
    Red["trafo"] == section ? Red["blocks"] : nothing
end

_DiscreteCount(Raw::AbstractDict) = get(something(get(Raw["info"], "discrete", nothing), Dict()), "count", nothing)

function _Detect(M::StructuralModel, spec::Dict{String,Any})
    # Choices made by symident depend on the order of names in its result, which is not preserved by `Dict`. Therefore, the original string is kept for subsequent calls.
    Run(spec) = (str = CallPython(RJSON.detect_json, M, JSON.json(spec));  merge!(_Parse(str), Dict{String,Any}("json" => str)))
    (spec["mode"] === :global && !IsODE(M)) || return Run(spec)
    # Global analysis of symident 0.19 fails for unobserved states and for known inputs in non-rational functions. Since the model is typically analytic,
    # a single independent variable can equivalently be represented by the time.
    G = merge(spec["g"], (; ydummy="dummystate"));    specs = [merge(spec, Dict{String,Any}("g" => G))]
    if length(M.inputnames) == 1
        push!(specs, merge(spec, Dict{String,Any}("g" => map(ex->replace(ex, r"\bw1\b" => string(TIME)), G), "known_inputs" => Symbol[])))
    end
    Res = nothing
    for S in specs
        Raw = try Run(S) catch E;   E isa ErrorException || rethrow();   continue   end
        isnothing(_DiscreteCount(Raw)) || return Raw
        Res = something(Res, Raw)
    end
    isnothing(Res) || return Res
    @warn "Global analysis by symident failed for this model, only performing local analysis."
    Run(merge(spec, Dict{String,Any}("mode" => :local)))
end

# Names in events are given by user, not by aliases
function TranslateEvent(M::StructuralModel, E)
    Vars = Dict{Symbol,Num}(name => SymVar(alias) for (alias, name) in AliasDict(M));    Vars[TIME] = SymVar(TIME)
    Translate(x::Number) = SymidentString(x)
    Translate(x::StringOrSymb) = SymidentString(EvalSymident(string(x), Vars))
    D = Dict{String,Any}("method" => "replace")
    for (key, val) in pairs(E)
        if key === :var
            D["var"] = _StateAlias(M, val)
        else
            D[string(key)] = key ∈ (:time, :value, :root) ? Translate(val) : val
        end
    end;    D
end

pnames(S::SymmetryDetection) = pnames(S.Model)

Base.length(S::SymmetryDetection) = length(S.symmetries)
Base.getindex(S::SymmetryDetection, i) = S.symmetries[i]
Base.iterate(S::SymmetryDetection, args...) = iterate(S.symmetries, args...)
Base.eltype(::Type{SymmetryDetection}) = Symmetry

_UnprovenGlobal(S::SymmetryDetection) = !isempty(S.Raw) && isnothing(_DiscreteCount(S.Raw))

"""
    IsIdentifiable(S::SymmetryDetection) -> Union{Bool,Missing}
    IsIdentifiable(S::SymmetryDetection, param) -> Union{Bool,Missing}
Whether all parameters, or only the parameter with the given name or index, are structurally identifiable.
For `mode=:local`, this refers to local identifiability. For `mode=:global`, it also requires that no other value leads to the same predictions.
Returns `missing` if this could not be decided. Parameters whose values are known are considered identifiable.

See also [`IdentifiableParameters`](@ref).
"""
function IsIdentifiable(S::SymmetryDetection)
    (!isempty(S.absent) || !isempty(S.symmetries)) && return false
    isempty(S.Raw) && return true
    isnothing(S.rank) && return missing
    S.rank < S.Raw["dim"] && return false
    S.mode === :local && return true
    _UnprovenGlobal(S) && return missing
    _SolutionCount(S) == 1 ? true : (isempty(S.discrete) ? missing : false)
end
function IsIdentifiable(S::SymmetryDetection, param::Union{StringOrSymb,Int})
    i = AliasIndex(ToAlias(pnames(S), param))
    (i ∈ S.absent || any(X -> i ∈ X.support, S.symmetries)) && return false
    (isempty(S.Raw) || Symbol(:p, i) ∈ S.Model.fixed) && return true
    # Other parameters might be affected by directions which were not determined
    (isnothing(S.rank) || length(S.symmetries) < S.Raw["dim"] - S.rank) && return missing
    S.mode === :local && return true
    any(D -> i ∈ D.changes, S.discrete) && return false
    _UnprovenGlobal(S) && return missing
    _SolutionCount(S) == 1 || _AllSolutionsKnown(S) ? true : missing
end

"""
    IdentifiableParameters(S::SymmetryDetection) -> Vector{Symbol}
Names of all parameters which are structurally identifiable according to [`IsIdentifiable`](@ref), even if the remaining ones are not.
"""
IdentifiableParameters(S::SymmetryDetection) = [name for (i, name) in enumerate(pnames(S)) if IsIdentifiable(S, i) === true]

# Other solutions might lie outside of the domain if there is no corresponding symmetry
_SolutionCount(S::SymmetryDetection) = something(get(S.Raw["info"]["discrete"], "count_domain", nothing), _DiscreteCount(S.Raw))
# Whether all solutions in the domain are related by the symmetries in `S.discrete`
function _AllSolutionsKnown(S::SymmetryDetection)
    info = S.Raw["info"]["discrete"]
    get(info, "count_final", false) === true && isnothing(get(info, "relaxed", nothing)) && length(S.discrete) == length(_RelevantMaps(S.Raw))
end

"""
    Generator(X::Symmetry, S::SymmetryDetection, θ::AbstractVector{<:Number}) -> Vector
Evaluates the direction of the given symmetry at the parameter configuration `θ`.
"""
function Generator(X::Symmetry, S::SymmetryDetection, θ::AbstractVector{<:Number})
    isnothing(X.ξ) && throw(ArgumentError("No closed form available for this symmetry."))
    Vars = _Values(S.Model, θ);    Res = zeros(float(eltype(θ)), length(θ))
    for (key, val) in something(get(X.Raw, "display", nothing), X.Raw["generator"])
        Res[AliasIndex(key)] = EvalSymident(val, Vars)
    end;    Res
end
"""
    Generator(S::SymmetryDetection, θ::AbstractVector{<:Number}) -> Matrix
Matrix whose columns contain the directions of all symmetries, which are known in closed form, evaluated at the parameter configuration `θ`.
"""
Generator(S::SymmetryDetection, θ::AbstractVector{<:Number}) = reduce(hcat, [Generator(X, S, θ) for X in S if !isnothing(X.ξ)]; init=zeros(float(eltype(θ)), length(θ), 0))

function _Values(M::StructuralModel, θ::AbstractVector{<:Number})
    length(θ) == length(M.pnames) || throw(DimensionMismatch("Expected $(length(M.pnames)) parameters, got $(length(θ))."))
    Dict(Symbol(:p, i) => θ[i] for i in eachindex(θ))
end

"""
    EquivalentParameters(S::SymmetryDetection, θ::AbstractVector{<:Number}) -> Vector{Vector}
Images of the parameter configuration `θ` under all discrete symmetries, which lead to the same predictions and satisfy the positivity of the parameters. Requires `mode=:global`.
If there are also continuous symmetries, only a single representative is given for each image, where as many parameters as possible retain their values.
"""
function EquivalentParameters(S::SymmetryDetection, θ::AbstractVector{<:Number})
    S.mode === :global || throw(ArgumentError("Discrete symmetries are only determined for mode=:global."))
    length(θ) == length(S.Model.pnames) || throw(DimensionMismatch("Expected $(length(S.Model.pnames)) parameters, got $(length(θ))."))
    Images = [_Build(D.map, SymVar.(S.Model.pnames))(float.(collect(θ))) for D in S.discrete]
    # Some symmetries only apply in parts of the parameter space
    Pos = S.Model.positive isa Bool ? (S.Model.positive ? eachindex(θ) : Int[]) : AliasIndex.(S.Model.positive)
    filter(X -> all(i -> X[i] > 0 || θ[i] ≤ 0, Pos), Images)
end


"""
Reparametrization `θ = Embedding(ϑ)` in terms of fewer parameters `ϑ = InverseEmbedding(θ)`, see [`SymmetryReduction`](@ref).

* `pnames`, `oldpnames`: names of `ϑ` and `θ`
* `EmbeddingExpr`, `InverseEmbeddingExpr`: symbolic form of both functions
* `positive`: indices of components of `ϑ` which must be positive due to the choice of `branch`
* `remaining`: number of continuous symmetries which could not be eliminated
"""
struct Reparametrization
    pnames::Vector{Symbol}
    oldpnames::Vector{Symbol}
    Embedding::Function
    InverseEmbedding::Function
    EmbeddingExpr::Vector{Num}
    InverseEmbeddingExpr::Vector{Num}
    positive::Vector{Int}
    remaining::Int
    Raw::Dict{String,Any}
end

"""
    SymmetryReduction(S::SymmetryDetection, values::AbstractVector{<:Number}=ones(length(pnames(S))); fixed=Symbol[], kwargs...) -> Reparametrization
    SymmetryReduction(DM::AbstractDataModel, S::SymmetryDetection=SymmetryDetection(DM); kwargs...) -> AbstractDataModel
Eliminates the continuous symmetries by a reparametrization `θ = Embedding(ϑ)` in terms of fewer, locally identifiable parameters `ϑ`.
Parameters which do not occur in the model are also set to the respective component of `values`.

Kwargs:
* `fixed`: names or indices of parameters which are fixed to the respective component of `values` (or of the `MLE`) instead of being estimated.
  This allows for choosing which parameter is removed, whereas the remaining parameters retain their meaning. Default is the result of `gauge_preference` in [`SymmetryDetection`](@ref).
* `branch`: inequality such as `"k1 > k2"`, which also eliminates a discrete symmetry by restricting the parameters to one of its two sides. Requires the result of [`DiscreteSymmetries`](@ref).
  The difference between both sides becomes a new parameter `delta`, which must be positive. If the `MLE` of a `DataModel` is located on the other side, it is replaced by the equivalent configuration.
* Other kwargs are passed on to symident.

New parameters are named by their formula, e.g. `A0*s`. Only those which result from curved symmetries are called `q_1`, `q_2`, ... since their formulas are typically long.
The formulas of all new parameters in terms of the original ones are contained in the field `InverseEmbeddingExpr`.
"""
function SymmetryReduction(S::SymmetryDetection, values::AbstractVector{<:Number}=ones(length(pnames(S))); fixed::AbstractVector=Symbol[], branch::Union{Nothing,AbstractString}=nothing, kwargs...)
    M = S.Model;    n = length(M.pnames);    length(values) == n || throw(DimensionMismatch("Expected $n parameters, got $(length(values))."))
    Args = Dict{String,Any}(string(k) => (k === :positive && v isa AbstractVector ? ToAlias(M.pnames, v) : v) for (k, v) in kwargs)
    isempty(fixed) || (Args["fixed"] = ToAlias(M.pnames, fixed))
    isnothing(branch) || isempty(Args) || throw(ArgumentError("`branch` cannot be combined with other options. Known parameters can instead be specified via `fixed` in SymmetryDetection."))
    # Parameters which were already held fixed by the detection
    isempty(fixed) && (fixed = AliasIndex.(something(get(S.Raw, "gauge", nothing), [])))
    Raw = !isnothing(branch) ? BranchReduction(S, branch) : isempty(S.symmetries) ? Dict{String,Any}("trafo" => Dict{String,Any}(), "blocks" => [], "remaining" => [], "warnings" => []) :
                _Parse(CallPython(RJSON.reduce_json, M, S.Raw["json"], JSON.json(Args)))
    for W in Raw["warnings"]
        @warn "symident: " * InsertNames(W, AliasDict(M))
    end
    # Fixed parameters are treated as known by symident and might also occur in the new parameters
    Known = Dict{Symbol,Any}(q => values[AliasIndex(q)] for q in ToAlias(M.pnames, fixed))
    Trafo = Any[i ∈ S.absent ? values[i] : get(Known, Symbol(:p, i), ParseSymident(get(Raw["trafo"], "p$i", "p$i"))) for i in 1:n]
    New = setdiff(unique(reduce(vcat, map(FreeSymbols, Trafo); init=Symbol[])), keys(Known))
    Formulas = ParameterFormulas(Raw["blocks"], ParamVars(M))
    NewExprs = Num[Formulas[q] for q in New];    NewNames = ParameterNames(New, NewExprs, Raw["blocks"], M.pnames)

    ϑ = [SymVar("q$i") for i in eachindex(New)];    θ = [SymVar("p$i") for i in 1:n]
    Insert(Vars) = Num[EvalSymident(T, merge(Known, Dict{Symbol,Any}(New .=> Vars))) for T in Trafo]
    InvFormulas = ParameterFormulas(Raw["blocks"], Dict(Symbol(:p, i) => θ[i] for i in 1:n))
    ToNew = Num[InvFormulas[q] for q in New]
    Reparametrization(NewNames, M.pnames, _Build(Insert(ϑ), ϑ), _Build(ToNew, θ), Insert(SymVar.(NewNames)), NewExprs, findall(isequal(BRANCHPARAM), New), length(Raw["remaining"]), Raw)
end

const BRANCHPARAM = :delta
# Reduction where the discrete symmetry is also eliminated via an additional block
function BranchReduction(S::SymmetryDetection, branch::AbstractString)
    S.mode === :global || throw(ArgumentError("`branch` requires a global analysis, see DiscreteSymmetries."))
    isempty(S.discrete) && throw(ArgumentError("`branch` requires a discrete symmetry."))
    M = S.Model;    n = length(M.pnames);    Raw = _Parse(CallPython(SECTIONREDUCTION, M, S.Raw["json"]));    D = Raw["discrete"]
    isempty(D["branches"]) && throw(ArgumentError("No reparametrization for the branches of the discrete symmetry available: " * InsertNames(string(get(D, "why", "unknown reason")), AliasDict(M))))
    Blocks = [vcat(Raw["blocks"], Dict{String,Any}("kind" => "branch", "new_parameters" => B["new_parameters"], "pins" => B["solved"])) for B in D["branches"]]
    # Sides are given by symident in terms of the reduced model but by user in terms of the original parameters, therefore compare them numerically
    Side(Bl, θ) = ParameterFormulas(Bl, Dict{Symbol,Any}(Symbol(:p, i) => θ[i] for i in 1:n))[BRANCHPARAM]
    ex = ParseSymident(ReplaceNames(branch, Dict(string(name) => "p$i" for (i, name) in enumerate(M.pnames))))
    ex isa Expr && ex.head === :call && length(ex.args) == 3 && ex.args[1] ∈ (:<, :>) || throw(ArgumentError("`branch` must be an inequality such as \"k1 > k2\", got \"$branch\"."))
    Diff(θ) = (Vars = Dict(Symbol(:p, i) => θ[i] for i in 1:n);  (ex.args[1] === :> ? 1 : -1) * (EvalSymident(ex.args[2], Vars) - EvalSymident(ex.args[3], Vars)))
    ispos(i) = M.positive isa Bool ? M.positive : Symbol(:p, i) ∈ M.positive
    Points = [[(z = 2sin(7.3i + 3.1i*j + j^2);  ispos(i) ? exp(z) : z) for i in 1:n] for j in 1:50]
    k = findfirst(Bl -> all(θ -> sign(Diff(θ)) == sign(Side(Bl, θ)), Points), Blocks)
    isnothing(k) && throw(ArgumentError("`branch` \"$branch\" does not separate both sides of the discrete symmetry, which are: " *
        join(("\"" * ExprString(ParameterFormulas(Bl, ParamVars(M))[BRANCHPARAM]) * " > 0\"" for Bl in Blocks), ", ")))
    isempty(D["branches"][k]["unproven"]) || @warn "symident: Claims of the branch are not proven: " * InsertNames(join(D["branches"][k]["unproven"], "; "), AliasDict(M))
    merge(Raw, Dict{String,Any}("trafo" => D["branches"][k]["trafo"], "blocks" => Blocks[k], "warnings" => []))
end
# Simultaneous replacement of names, which might contain special characters
function ReplaceNames(S::AbstractString, Names::AbstractDict{<:AbstractString,<:AbstractString})
    Sorted = sort!(collect(keys(Names)); by=length, rev=true);    escape(s) = replace(s, r"([^\w\s])" => s"\\\1")
    replace(S, Regex("(?<!\\w)(?:" * join(escape.(Sorted), "|") * ")(?!\\w)") => (s -> Names[s]))
end

# Symmetries are eliminated block by block, where the formulas of each block refer to the parameters which result from the previous blocks.
# Therefore, they must be composed to obtain the new parameters as functions of the original ones.
function ParameterFormulas(Blocks::AbstractVector, Vars::AbstractDict{Symbol})
    Res = Dict{Symbol,Any}(Vars)
    for B in Blocks
        New = Dict{Symbol,Any}(Symbol(k) => EvalSymident(v, Res) for (k, v) in something(get(B, "new_parameters", nothing), Dict()))
        merge!(Res, New)
        for (k, v) in something(get(B, "pins", nothing), Dict())
            haskey(New, Symbol(k)) || (Res[Symbol(k)] = EvalSymident(v, Res))
        end
    end;    Res
end
# Formulas of parameters which result from curved symmetries are typically too long for names
function ParameterNames(New::AbstractVector{Symbol}, Exprs::AbstractVector{Num}, Blocks::AbstractVector, oldpnames::AbstractVector{Symbol})
    Curved = Set(Symbol(k) for B in Blocks if B["kind"] == "curved" for k in keys(something(get(B, "new_parameters", nothing), Dict())))
    Names = Symbol.(ExprString.(Exprs));    i = 0
    for j in eachindex(New)
        (New[j] ∈ Curved && Names[j] ∉ oldpnames) || continue
        i += 1;    while Symbol("q_$i") ∈ oldpnames   i += 1   end
        Names[j] = Symbol("q_$i")
    end
    # Same name as in dMod2
    j = findfirst(isequal(BRANCHPARAM), New)
    isnothing(j) || (Names[j] = first(name for name in Iterators.flatten(((BRANCHPARAM,), (Symbol(BRANCHPARAM, "_", i) for i in Iterators.countfrom(1)))) if name ∉ oldpnames))
    Names
end
# Definitions of new parameters whose name differs from their formula
Definitions(R::Reparametrization) = String["$name = $(ExprString(ex))" for (name, ex) in zip(R.pnames, R.InverseEmbeddingExpr) if string(name) != ExprString(ex)]

function _Build(Exprs::Vector{Num}, Vars::Vector{Num})
    F = Symbolics.build_function(Exprs, Vars; expression=Val{false})[1];    n = length(Vars)
    # Generated code does not check bounds
    θ::AbstractVector -> (length(θ) == n || throw(DimensionMismatch("Expected $n parameters, got $(length(θ)).")); F(θ))
end

pnames(R::Reparametrization) = R.pnames


_Component(M::StructuralModel, X::Symmetry, i::Int) = "ξ($(M.pnames[i])) = " * (isnothing(X.ξ) ? "?" : ExprString(X.ξ[i]))
function Base.show(io::IO, ::MIME"text/plain", S::SymmetryDetection)
    M = S.Model;    nonid = length(S.symmetries) + length(S.absent)
    print(io, "SymmetryDetection: ", isnothing(S.rank) ? "only scalings" : "rank $(S.rank) / $((isempty(S.Raw) ? 0 : S.Raw["dim"]) + length(S.absent)) ($(S.rankstatus))", ", ")
    print(io, nonid == 0 ? (isnothing(S.rank) ? "none found" : "locally identifiable") : "$nonid non-identifiable direction" * (nonid == 1 ? "" : "s"))
    for X in S.symmetries
        print(io, "\n  $(X.kind) ($(X.level)):  ", join((_Component(M, X, i) for i in X.support), ",  "))
    end
    isempty(S.absent) || print(io, "\n  not contained in model:  ", join(M.pnames[S.absent], ", "))
    S.mode === :global && print(io, "\n", isempty(S.discrete) ? (_UnprovenGlobal(S) ? "  Global analysis inconclusive" : "  No discrete symmetries") : "  Discrete symmetries:")
    for D in S.discrete
        print(io, "\n    ($(D.level))  ", join(("$(M.pnames[i]) ↦ $(ExprString(D.map[i]))" for i in D.changes), ",  "))
    end
end
Base.show(io::IO, S::SymmetryDetection) = print(io, "SymmetryDetection(rank $(something(S.rank, "unknown")), $(length(S.symmetries)) continuous and $(length(S.discrete)) discrete symmetries)")

function Base.show(io::IO, ::MIME"text/plain", R::Reparametrization)
    # Names which are formulas must be distinguishable from the remaining expression
    Brackets(ex) = Dict(SymVar(name) => SymVar("($name)") for name in R.pnames if occursin(r"[-+*/^\s]", string(name)) && !isequal(ex, SymVar(name)))
    print(io, "Reparametrization from $(length(R.oldpnames)) to $(length(R.pnames)) parameters: ", join(R.pnames, ", "))
    for i in eachindex(R.oldpnames)
        (ex = ExprString(Symbolics.substitute(R.EmbeddingExpr[i], Brackets(R.EmbeddingExpr[i])));  ex == string(R.oldpnames[i]) || print(io, "\n  $(R.oldpnames[i]) = $ex"))
    end
    Defs = Definitions(R);    isempty(Defs) || print(io, "\nwhere\n  ", join(Defs, "\n  "))
    R.remaining > 0 && print(io, "\n  $(R.remaining) continuous symmetries could not be eliminated")
end
Base.show(io::IO, R::Reparametrization) = print(io, "Reparametrization($(length(R.oldpnames)) → $(length(R.pnames)) parameters)")
