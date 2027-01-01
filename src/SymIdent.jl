"""
Structural identifiability analysis via Lie symmetries using the Python package [symident](https://github.com/dModverse/symident).
"""
module SymIdent

using CondaPkg, JSON, PythonCall, Symbolics, msolve_jll
using Symbolics: Num

const StringOrSymb = Union{AbstractString,Symbol}

include("Expressions.jl")
include("StructuralModel.jl")
include("Bridge.jl")
include("Results.jl")

export StructuralModel, SymmetryDetection, DiscreteSymmetries, SymmetryReduction
export Symmetry, Reparametrization, DiscreteSymmetry
export IsIdentifiable, IdentifiableParameters, Generator, EquivalentParameters

end # module
