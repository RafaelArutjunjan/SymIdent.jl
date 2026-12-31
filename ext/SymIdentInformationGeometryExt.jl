module SymIdentInformationGeometryExt

using SymIdent, InformationGeometry, SciMLBase
using InformationGeometry: AbstractConditionGrid, AbstractNonConditionGrid, AbstractUnknownUncertaintyDataSet, DataSetUncertain, ModelMap, HyperCube
using InformationGeometry: xnames, ynames, xdim, ydim, isinplacemodel, iscustommodel, GetOnlyModelParams, SplitErrorParams, yinverrormodelraw, EmbedLogPrior, Pnames, Trafos, ConditionNames
using SymIdent: Definitions, Num, ModelBuilder, AddStates!, AddInputs!, AddDynamics!, AddObservables!, Trace, SymVar, TIME, EvalSymident, SymidentString
import SymIdent: StructuralModel, SymmetryDetection, SymmetryReduction


# Both packages have their own function `pnames`
InformationGeometry.pnames(X::Union{SymmetryDetection,Reparametrization,StructuralModel}) = string.(SymIdent.pnames(X))

# Model might also be given as plain function
_Model(DM::AbstractNonConditionGrid) = _Model(DM, Predictor(DM))
_Model(DM::AbstractNonConditionGrid, M::ModelMap) = M
_Model(DM::AbstractNonConditionGrid, F::Function) = ModelMap(F, (xdim(DM), ydim(DM), length(GetOnlyModelParams(Data(DM))(MLE(DM)))); TrySymbolic=false)

# Non-ODE models have Meta === nothing
_IsDEModel(M::ModelMap) = !isnothing(M.Meta)

function _ODEFunction(M::ModelMap)
    M.Meta isa Tuple && length(M.Meta) == 4 || throw(ArgumentError("Only ODE-based models are supported, got Meta of type $(typeof(M.Meta))."))
    # Models from ModelingToolkit contain the System instead of the ODEFunction
    func = M.Meta[1] isa SciMLBase.AbstractDiffEqFunction ? M.Meta[1] : _ConvertSystem(M.Meta[1])
    func isa SciMLBase.AbstractODEFunction || throw(ArgumentError("Only ODE-based models are supported, got $(nameof(typeof(func)))."))
    func.mass_matrix == SciMLBase.I || throw(ArgumentError("ODEs with mass matrix are not supported."))
    func
end

function _ConvertSystem(sys)
    Ext = Base.get_extension(InformationGeometry, :InformationGeometryModelingToolkitBaseExt)
    isnothing(Ext) && throw(ArgumentError("Only ODE-based models are supported, got $(typeof(sys))."))
    Ext._PerformGetModel(sys; jac=false, sparse=false)
end

function _TraceRHS(func::SciMLBase.AbstractODEFunction, u, p, t)
    SciMLBase.isinplace(func) || return func.f(u, p, t)
    du = fill!(similar(u, Num), Num(0));    func.f(du, u, p, t);    du
end

_Prediction(M::ModelMap, x, θ) = isinplacemodel(M) ? (Res = Vector{Num}(undef, M.xyp[2]);  M.Map(Res, x, θ);  Res) : M.Map(x, θ)

# Adds model and returns pairs (x, y) of (symbolic) independent variables and the corresponding prediction for use in error model
function _AddModel!(B::ModelBuilder, M::ModelMap, θ::AbstractVector; xnames, ynames, prefix::AbstractString="", design::Symbol=:generic, woundX=nothing, ignorecallback::Bool=false)
    design ∈ (:generic, :data) || throw(ArgumentError("design must be :generic or :data, got $design."))
    Names = prefix .* string.(ynames)
    if _IsDEModel(M)
        design === :generic || throw(ArgumentError("design=:data is only possible for non-ODE models."))
        func = _ODEFunction(M);    _, Splitter, Observe, callback = M.Meta
        isnothing(callback) || ignorecallback || throw(ArgumentError("Callbacks cannot be translated automatically. Specify their effect via the `events` kwarg instead."))
        t = SymVar(TIME)
        u0, p = Trace(()->(Splitter isa Function ? Splitter(θ) : (Splitter, θ)), "SplitterFunction")
        vars = AddStates!(B, ["$(prefix)u$i" for i in 1:length(u0)])
        u = u0 isa Number ? vars[1] : reshape(vars, size(u0))
        AddDynamics!(B, Trace(()->_TraceRHS(func, u, p, t), "right-hand side of the ODE"), u0)
        y = Trace(()->(Observe isa Function ? Observe(u, t, θ) : u[Observe]), "ObservationFunction")
        AddObservables!(B, y, Names)
        return [(t, y)]
    elseif design === :generic
        x = AddInputs!(B, prefix .* string.(xnames));    X = M.xyp[1] == 1 ? x[1] : x
        y = Trace(()->_Prediction(M, X, θ), "model (if it is an ODE model whose time was transformed e.g. via LogXdata, analyze it before this transformation instead)")
        length(y) == M.xyp[2] || throw(ArgumentError("Model does not evaluate each x independently, try design=:data instead."))
        AddObservables!(B, y, Names)
        return [(X, y)]
    else
        isnothing(woundX) && throw(ArgumentError("design=:data requires a DataModel."))
        Y = if iscustommodel(M)
            ypred = Trace(()->(isinplacemodel(M) ? (Res = Vector{Num}(undef, M.xyp[2]*length(woundX));  M.Map(Res, woundX, θ);  Res) : M.Map(woundX, θ)), "model")
            [M.xyp[2] == 1 ? y[1] : collect(y) for y in Iterators.partition(ypred, M.xyp[2])]
        else
            [Trace(()->_Prediction(M, x, θ), "model") for x in woundX]
        end
        # Repeated measurements contain no additional structural information
        inds = unique(i -> (woundX[i], string(Y[i])), eachindex(woundX))
        foreach(i -> AddObservables!(B, Y[i], Names .* "[$i]"), inds)
        return [(woundX[i], Y[i]) for i in inds]
    end
end

function _AddDataModel!(B::ModelBuilder, DM::AbstractNonConditionGrid, θ::AbstractVector; prefix::AbstractString="", errormodel::Bool=true, kwargs...)
    DS = Data(DM)
    Pairs = _AddModel!(B, _Model(DM), GetOnlyModelParams(DS)(θ); xnames=xnames(DM), ynames=ynames(DM), prefix, woundX=InformationGeometry.WoundX(DM), kwargs...)
    if errormodel && DS isa AbstractUnknownUncertaintyDataSet
        DS isa DataSetUncertain || throw(ArgumentError("Analysis of the error parameters is only implemented for DataSetUncertain, got $(nameof(typeof(DS))). Use errormodel=false to exclude them."))
        c = SplitErrorParams(DS)(θ)[end]
        for (i, (x, y)) in enumerate(Pairs)
            Y = ydim(DM) == 1 && y isa AbstractArray ? y[1] : y
            σinv = Trace(()->yinverrormodelraw(DS)(x, Y, c), "error model")
            AddObservables!(B, σinv, ["$(prefix)1/σ$k" * (length(Pairs) == 1 ? "" : "[$i]") for k in 1:length(σinv)])
        end
    end;    nothing
end

# Error parameters are treated as known if errormodel=false
function _ErrorParams(DM::AbstractNonConditionGrid)
    Data(DM) isa AbstractUnknownUncertaintyDataSet ? setdiff(1:length(MLE(DM)), GetOnlyModelParams(Data(DM))(collect(1:length(MLE(DM))))) : Int[]
end

_Positive(::Nothing) = Int[]
_Positive(C::HyperCube) = findall(≥(0), C.L)

"""
    StructuralModel(M::ModelMap; positive, fixed)
    StructuralModel(DM::AbstractDataModel; design::Symbol=:generic, errormodel::Bool=true, ignorecallback::Bool=false, positive, fixed)
Symbolic representation of the given model. By default, parameters are assumed to be positive if this is ensured by the `Domain` of the model.
"""
function StructuralModel(M::ModelMap; positive=_Positive(Domain(M)), fixed::AbstractVector=Symbol[], kwargs...)
    B = ModelBuilder(Pnames(M); positive, fixed)
    _AddModel!(B, M, B.params; xnames=(M.xyp[1] == 1 ? ["x"] : ["x$i" for i in 1:M.xyp[1]]), ynames=(M.xyp[2] == 1 ? ["y"] : ["y$i" for i in 1:M.xyp[2]]), kwargs...)
    B.M
end
function StructuralModel(DM::AbstractNonConditionGrid; positive=_Positive(Domain(_Model(DM))), fixed::AbstractVector=Symbol[], errormodel::Bool=true, kwargs...)
    B = ModelBuilder(Pnames(DM); positive, fixed=(errormodel ? fixed : Any[fixed; _ErrorParams(DM)]))
    _AddDataModel!(B, DM, B.params; errormodel, kwargs...)
    B.M
end
# Conditions are represented by independent sets of states and observables, which only share the parameters
function StructuralModel(CG::AbstractConditionGrid; positive=_Positive(Domain(CG)), fixed::AbstractVector=Symbol[], kwargs...)
    B = ModelBuilder(Pnames(CG); positive, fixed)
    for (i, DM) in enumerate(Conditions(CG))
        θ = Trace(()->Trafos(CG)[i](B.params), "parameter transformation of condition $i")
        _AddDataModel!(B, DM, θ; prefix=string(ConditionNames(CG)[i], ":"), kwargs...)
    end
    B.M
end


## Numerical checks

_VerifyModel(CG::AbstractConditionGrid, θ::AbstractVector; kwargs...) = foreach(i->_VerifyModel(Conditions(CG)[i], Trafos(CG)[i](θ); kwargs...), eachindex(Conditions(CG)))
function _VerifyModel(DM::AbstractNonConditionGrid, θfull::AbstractVector; design::Symbol=:generic, N::Int=5, rtol::Real=1e-4)
    M = _Model(DM);    θ = GetOnlyModelParams(Data(DM))(θfull);    woundX = InformationGeometry.WoundX(DM)
    Match(a, b) = isapprox(collect(Float64, a isa Number ? [a] : vec(collect(a))), collect(Float64, b isa Number ? [b] : vec(collect(b))); rtol, atol=1e-8)
    Fail(what) = throw(ErrorException("The $what saved in the given model is inconsistent with its predictions, i.e. it was presumably modified after construction via GetModel. Use verify=false to ignore this."))
    if _IsDEModel(M)
        ts = filter(≥(0), unique(woundX));    isempty(ts) && return
        ts = sort(ts)[unique(round.(Int, range(1, length(ts); length=min(N, length(ts)))))]
        _, Splitter, Observe, _ = M.Meta;    u0, p = Splitter isa Function ? Splitter(θ) : (Splitter, θ)
        sol = M(ts, θ; FullSol=true)
        # Transformations of the output are also applied to the solution object
        hasproperty(sol, :prob) || Fail("ObservationFunction")
        Match(sol.prob.u0, u0) && Match(sol.prob.p, p) || Fail("SplitterFunction")
        Match(reduce(vcat, [Observe isa Function ? Observe(sol(t), t, θ) : sol(t)[Observe] for t in ts]), M(ts, θ)) || Fail("ObservationFunction")
    elseif design === :generic
        # Models with custom embedding might mix different x-values
        S = StructuralModel(M);    Vars = Dict{Symbol,Any}(Symbol(:p, i) => θ[i] for i in eachindex(θ))
        for x in unique(woundX)[1:min(N, end)]
            foreach(i -> Vars[Symbol(:w, i)] = x[i], 1:M.xyp[1])
            y = iscustommodel(M) ? M([x], θ) : M(x, θ)
            Match(y, [EvalSymident(ex, Vars) for ex in S.obs]) || throw(ErrorException("Symbolic representation of the model is inconsistent with its predictions, try design=:data instead."))
        end
    end;    nothing
end

# Predictions must not change along any of the symmetries
_OnlyModelParams(DM::AbstractNonConditionGrid, X::AbstractVector) = GetOnlyModelParams(Data(DM))(X)
_OnlyModelParams(::AbstractConditionGrid, X::AbstractVector) = X
_Jacobian(DM::AbstractNonConditionGrid, θ::AbstractVector) = EmbeddingMatrix(DM, _OnlyModelParams(DM, θ))
_Jacobian(CG::AbstractConditionGrid, θ::AbstractVector) = reduce(vcat, [(T = Trafos(CG)[i];  DM = Conditions(CG)[i];
        _Jacobian(DM, T(θ)) * InformationGeometry.GetJac(Val(:ForwardDiff), x->_OnlyModelParams(DM, T(x)))(θ)) for i in eachindex(Conditions(CG))])
_Predictions(DM::AbstractNonConditionGrid, θ::AbstractVector) = EmbeddingMap(Data(DM), _Model(DM), _OnlyModelParams(DM, θ))
_Predictions(CG::AbstractConditionGrid, θ::AbstractVector) = reduce(vcat, [_Predictions(DM, T(θ)) for (DM, T) in zip(Conditions(CG), Trafos(CG))])
function _VerifySymmetries(DM::AbstractDataModel, S::SymmetryDetection, θ::AbstractVector; tol::Real=1e-3)
    for E in (isempty(S.discrete) ? [] : EquivalentParameters(S, θ))
        y, ynew = _Predictions(DM, θ), _Predictions(DM, E);    all(isfinite, ynew) || continue
        maximum(abs, ynew .- y) ≤ tol * maximum(abs, y) + 1e-10 ||
            throw(ErrorException("Predictions of the model differ between $θ and $E, i.e. a detected discrete symmetry appears to be incorrect. Use verify=false to ignore this."))
    end
    isempty(S.symmetries) && return
    J = _Jacobian(DM, θ)
    for X in S
        isnothing(X.ξ) && continue
        ξ = _OnlyModelParams(DM, Generator(X, S, θ));    all(isfinite, ξ) || continue
        maximum(abs, J * ξ) ≤ tol * maximum(abs.(J) * abs.(ξ)) + 1e-10 ||
            throw(ErrorException("Predictions of the model change along the symmetry $(X.ξ), i.e. its symbolic representation appears to be incorrect. Use verify=false to ignore this."))
    end
end


SymmetryDetection(M::ModelMap; mode::Symbol=:local, positive=_Positive(Domain(M)), fixed::AbstractVector=Symbol[], events=nothing, options...) =
    SymmetryDetection(StructuralModel(M; positive, fixed, ignorecallback=!isnothing(events)); mode, events, options...)

function SymmetryDetection(DM::AbstractDataModel; design::Symbol=:generic, errormodel::Bool=true, verify::Bool=true, positive=nothing, fixed::AbstractVector=Symbol[],
                                        events=nothing, options...)
    M = StructuralModel(DM; design, errormodel, fixed, ignorecallback=!isnothing(events), (isnothing(positive) ? (;) : (; positive))...)
    verify && _VerifyModel(DM, MLE(DM); design)
    S = SymmetryDetection(M; events, options...)
    verify && _VerifySymmetries(DM, S, MLE(DM))
    S
end


## Reparametrization

# Bounds of new parameters from the corners of the old domain, which is exact for functions which are monotone in each component, e.g. products and ratios
function _NewDomain(R::Reparametrization, Old::HyperCube, mle::AbstractVector; maxval::Real=(all(isfinite, Old.L) && all(isfinite, Old.U) ? 1e5 : Inf), maxcorners::Int=2^10)
    L, U = float.(collect(Old.L)), float.(collect(Old.U));    n = length(L)
    New = [R.InverseEmbedding(L)  R.InverseEmbedding(U)]
    for k in 1:min(maxcorners, 2^min(n, 60))
        corner = n ≤ log2(maxcorners) ? [isodd((k-1) >> (i-1)) ? U[i] : L[i] for i in 1:n] : [rand(Bool) ? U[i] : L[i] for i in 1:n]
        New = [New R.InverseEmbedding(corner)]
    end
    Bound(row, F, default) = (Finite = filter(isfinite, row);  length(Finite) < length(row) ? default : F(Finite))
    lower = [Bound(@view(New[i,:]), minimum, -maxval) for i in axes(New, 1)];    upper = [Bound(@view(New[i,:]), maximum, maxval) for i in axes(New, 1)]
    lower[R.positive] .= max.(lower[R.positive], 0)
    HyperCube(min.(lower, mle), max.(upper, mle, nextfloat.(lower)))
end

function _CheckReduction(DM::AbstractDataModel, New::AbstractDataModel, rtol::Real=1e-4)
    a, b = loglikelihood(DM, MLE(DM)), loglikelihood(New, MLE(New))
    isapprox(a - InformationGeometry.EvalLogPrior(LogPrior(DM), MLE(DM)), b - InformationGeometry.EvalLogPrior(LogPrior(New), MLE(New)); rtol, atol=1e-6) ||
        throw(ErrorException("Reparametrization changes the likelihood at the MLE from $a to $b, i.e. it does not cover the current parameter configuration."))
    New
end

function SymmetryReduction(DM::AbstractDataModel, S::SymmetryDetection=SymmetryDetection(DM); fixed::AbstractVector=Symbol[], SkipOptim::Bool=true, SkipTests::Bool=true, kwargs...)
    R = SymmetryReduction(S, MLE(DM); fixed, kwargs...);    start = MLE(DM)
    if !_InBranch(R, start)
        Equivalent = filter(θ -> _InBranch(R, θ), EquivalentParameters(S, start))
        isempty(Equivalent) || (start = Equivalent[1])
    end
    New = SymmetryReduction(DM, R; start, SkipOptim, SkipTests)
    # Meaning of these names is not contained in the new DataModel
    Defs = Definitions(R);    isempty(Defs) || @info "New parameters:\n  " * join(Defs, "\n  ")
    New
end

_InBranch(R::Reparametrization, θ::AbstractVector) = isempty(R.positive) || all(>(0), R.InverseEmbedding(θ)[R.positive])
_CheckBranch(R::Reparametrization, θ::AbstractVector) = _InBranch(R, θ) || throw(ArgumentError("Parameter configuration $θ is not contained in the chosen branch."))

function SymmetryReduction(CG::AbstractConditionGrid, R::Reparametrization; start::AbstractVector=MLE(CG), SkipOptim::Bool=true, SkipTests::Bool=true)
    R.pnames == R.oldpnames && return CG
    _CheckBranch(R, start);    mle = R.InverseEmbedding(start);    Dom = isnothing(Domain(CG)) ? nothing : _NewDomain(R, Domain(CG), mle)
    _CheckReduction(CG, ModelEmbedding(CG, R.Embedding, mle; pnames=R.pnames, Domain=something(Dom, FullDomain(length(mle), 1e5)), SkipOptim, SkipTests))
end
function SymmetryReduction(DM::AbstractNonConditionGrid, R::Reparametrization; start::AbstractVector=MLE(DM), SkipOptim::Bool=true, SkipTests::Bool=true)
    R.pnames == R.oldpnames && return DM
    _CheckBranch(R, start)
    # Model only receives the leading parameters, which are followed by the error parameters
    nold = length(R.oldpnames);    err = _ErrorParams(DM);    n = nold - length(err);    m = length(R.pnames) - length(err)
    err == n+1:nold && R.pnames[m+1:end] == R.oldpnames[n+1:end] || throw(ArgumentError("Symmetries which involve error parameters cannot be reduced automatically."))
    mleold = start;    mle = R.InverseEmbedding(mleold);    c = mle[m+1:end]
    Emb(θ::AbstractVector) = isempty(c) ? R.Embedding(θ) : R.Embedding([θ; c])[1:n]
    # Domain and names of the model usually already include the error parameters
    M = _Model(DM);    Old = Domain(M);    k = length(Old)
    Dom = _NewDomain(R, HyperCube([Old.L; mleold[k+1:end] .- 5], [Old.U; mleold[k+1:end] .+ 5]), mle)
    model = EmbedModelVia(M, Emb; Domain=Dom, pnames=R.pnames)
    dmodel = InformationGeometry.EmbedDModelVia(dPredictor(DM), Emb, (ydim(DM), m), mle[1:m]; Domain=Dom, pnames=R.pnames)
    _CheckReduction(DM, DataModel(Data(DM), model, dmodel, mle, EmbedLogPrior(DM, R.Embedding); SkipOptim, SkipTests, name=InformationGeometry.name(DM)))
end

end # module
