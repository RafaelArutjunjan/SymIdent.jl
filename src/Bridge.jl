## Calls to symident, which exchange models and results as JSON strings

const RJSON = PythonCall.pynew()
function __init__()
    PythonCall.pycopy!(RJSON, pyimport("symident.rjson"))
    PythonCall.pycopy!(SECTIONREDUCTION, pyexec(@NamedTuple{section_reduction::Py}, SECTIONCODE, Main).section_reduction)
end

# Repeats the reduction which symident performs internally before the global analysis (see `rjson._global` and `Symmetries._reduced_detection`)
const SECTIONREDUCTION = PythonCall.pynew()
const SECTIONCODE = """
def section_reduction(obj, env):
    import json, warnings
    from symident import api, rjson, state
    raw = json.loads(obj)
    kw = rjson.kwargs_of(raw["spec"])
    model = api.Model(kw["f"], kw["g"], trafo=kw.get("trafo"), conditions=kw.get("conditions"), events=kw.get("events"),
        inputs=kw.get("forcings") or (), unknown_inputs=kw.get("unknown_inputs") or (), known_inputs=kw.get("known_inputs") or (),
        fixed=kw.get("fixed") or (), parameters=kw.get("parameters") or (), reactions=kw.get("reactions"),
        totals=kw.get("totals"), regimes=kw.get("regimes"))
    with rjson._context(env), warnings.catch_warnings(), state.options(section_charts=True):
        warnings.simplefilter("ignore")
        return rjson._dumps(api.reduce(api.Symmetries(raw, model), check=False).to_dict())
"""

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
