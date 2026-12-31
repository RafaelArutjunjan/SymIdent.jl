module SymIdentSciMLBaseExt

using SymIdent, SciMLBase
using SymIdent: Num, StringOrSymb
import SymIdent: StructuralModel

# Parameters are passed on in the same form as they are contained in the ODEProblem
_Names(p::NamedTuple) = collect(keys(p))
_Names(p::AbstractVector{<:Number}) = [Symbol("p$i") for i in eachindex(p)]
_Names(::Number) = [:p]
_Names(::SciMLBase.NullParameters) = Symbol[]
_Names(p) = throw(ArgumentError("Parameters of the ODEProblem must be given as vector, number or NamedTuple, got $(typeof(p))."))
_Restrict(p::NamedTuple, θ::AbstractVector) = NamedTuple{keys(p)}(Tuple(θ[1:length(p)]))
_Restrict(p::AbstractVector, θ::AbstractVector) = θ[1:length(p)]
_Restrict(::Number, θ::AbstractVector) = θ[1]
_Restrict(p::SciMLBase.NullParameters, θ::AbstractVector) = p

function StructuralModel(prob::SciMLBase.ODEProblem, observe::Function, initial::Union{Function,AbstractVector{<:Number}}=prob.u0;
                    pnames::AbstractVector{<:StringOrSymb}=_Names(prob.p), ignorecallback::Bool=false, kwargs...)
    func = prob.f
    func isa SciMLBase.ODEFunction || throw(ArgumentError("Only ordinary ODEProblems are supported, got $(nameof(typeof(func)))."))
    func.mass_matrix == SciMLBase.I || throw(ArgumentError("ODEs with mass matrix are not supported."))
    prob.u0 isa AbstractVector || throw(ArgumentError("Initial values of the ODEProblem must be given as vector, got $(typeof(prob.u0))."))
    iszero(prob.tspan[1]) || throw(ArgumentError("ODEProblem must start at t = 0, got tspan = $(prob.tspan)."))
    isnothing(get(prob.kwargs, :callback, nothing)) || ignorecallback ||
        throw(ArgumentError("Callbacks cannot be translated automatically. Use ignorecallback=true and specify their effect via the `events` kwarg of SymmetryDetection instead."))
    n = length(_Names(prob.p));    length(pnames) ≥ n || throw(DimensionMismatch("ODEProblem has $n parameters, got names $pnames."))
    # For NamedTuples, the additional parameters are also accessible by name
    Full(θ::AbstractVector) = prob.p isa NamedTuple ? NamedTuple{Tuple(Symbol.(pnames))}(Tuple(θ)) : θ
    function rhs(u, θ, t)
        p = _Restrict(prob.p, θ);    SciMLBase.isinplace(func) || return func.f(u, p, t)
        du = fill!(similar(u, Num), Num(0));    func.f(du, u, p, t);    du
    end
    M = StructuralModel(rhs, (u,θ,t)->observe(u, Full(θ), t), θ->(initial isa Function ? initial(Full(θ)) : initial); pnames, kwargs...)
    length(M.statenames) == length(prob.u0) || throw(DimensionMismatch("ODEProblem has $(length(prob.u0)) states, got $(length(M.statenames)) initial values."))
    M
end

end # module
