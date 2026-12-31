## Calls to symident, which exchange models and results as JSON strings

const RJSON = PythonCall.pynew()
function __init__()
    PythonCall.pycopy!(RJSON, pyimport("symident.rjson"))
end

# Path to msolve and its libraries is only set during the call
function MsolveEnv()
    msolve_jll.is_available() || return Dict{String,String}()
    exe = joinpath(msolve_jll.artifact_dir, "bin", Sys.iswindows() ? "msolve.exe" : "msolve")
    var = Sys.iswindows() ? "PATH" : Sys.isapple() ? "DYLD_FALLBACK_LIBRARY_PATH" : "LD_LIBRARY_PATH"
    paths = filter(!isempty, [msolve_jll.LIBPATH[], get(ENV, var, "")])
    Dict("SYMIDENT_MSOLVE" => get(ENV, "SYMIDENT_MSOLVE", exe), var => join(paths, Sys.iswindows() ? ';' : ':'))
end

# NamedTuple preserves the order
_Ordered(Names, Values) = NamedTuple{Tuple(Symbol.(Names))}(Tuple(Values))
_Ordered(base::Symbol, Values::AbstractVector) = _Ordered([Symbol(base, i) for i in eachindex(Values)], Values)

function ModelSpec(M::StructuralModel)
    isempty(M.obs) && throw(ArgumentError("Model has no observables."))
    Occuring = OccuringAliases(M);    present(X) = filter(∈(Occuring), X)
    # Symident requires at least one state
    states, rhs, initial = IsODE(M) ? ([Symbol(:x, i) for i in eachindex(M.rhs)], M.rhs, M.initial) : ([:dummystate], ["0"], ["0"])
    Dict{String,Any}("f" => _Ordered(states, rhs), "g" => _Ordered(:y, M.obs), "trafo" => _Ordered(states, initial),
        "known_inputs" => present([Symbol(:w, i) for i in eachindex(M.inputnames)]),
        "positive" => (M.positive isa Bool ? M.positive : present(M.positive)), "fixed" => present(M.fixed))
end

function CallPython(F::Py, M::StructuralModel, args...)
    try
        pyconvert(String, F(args..., JSON.json(MsolveEnv())))
    catch E
        E isa PyException || rethrow()
        throw(ErrorException("symident: " * InsertNames(pyconvert(String, pystr(E.v)), AliasDict(M))))
    end
end

_Parse(S::AbstractString) = JSON.parse(S; dicttype=Dict{String,Any})
