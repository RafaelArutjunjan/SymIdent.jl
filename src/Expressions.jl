## Translation between Symbolics expressions and the expression language of symident

SymVar(name::StringOrSymb) = Symbolics.variable(Symbol(name))

# Names of functions in symident's expression language, identical unless stated otherwise
const SUPPORTED = Dict{Symbol,String}([(f => string(f) for f in (:exp, :exp2, :exp10, :log, :log2, :log10, :sqrt, :cbrt, :pow,
        :sin, :cos, :tan, :cot, :sec, :csc, :asin, :acos, :atan, :acot, :asec, :acsc, :sinh, :cosh, :tanh, :coth, :sech, :csch,
        :asinh, :acosh, :atanh, :acoth, :asech, :acsch, :abs, :max, :min, :sign, :ifelse))...])
const INFIX = Dict{Symbol,String}(:+ => "+", :* => "*", :/ => "/", :^ => "^", :(<) => "<", :(<=) => "<=", :≤ => "<=", :(>) => ">", :(>=) => ">=", :≥ => ">=",
        :(==) => "==", :(!=) => "!=", :& => "&", :| => "|")

# Names which are not valid identifiers, such as `log(k)`, are printed as var"log(k)"
ExprString(x) = replace(string(x), r"var\"([^\"]*)\"" => s"\1")

"""
    SymidentString(x) -> String
Translates number or `Symbolics` expression to the expression language of symident.
"""
SymidentString(x::Bool) = string(Int(x))
SymidentString(x::Integer) = x < 0 ? "($x)" : string(x)
SymidentString(x::Rational) = isinteger(x) ? SymidentString(numerator(x)) : "($(numerator(x))/$(denominator(x)))"
SymidentString(x::Irrational{:π}) = "pi"
function SymidentString(x::AbstractFloat)
    isfinite(x) || throw(ArgumentError("Model contains the non-finite constant $x."))
    isinteger(x) && abs(x) < 1e15 && return SymidentString(Int(x))
    # Symident treats decimals as exact fractions, i.e. 1/3 should not become 0.3333333333333333
    r = rationalize(x);    denominator(r) ≤ 1000 && oftype(x, r) == x && return SymidentString(r)
    x < 0 ? "($x)" : string(x)
end
SymidentString(x::Real) = x isa Num ? _SymidentString(Symbolics.unwrap(x)) : SymidentString(float(x))
SymidentString(x) = _SymidentString(x)

function _SymidentString(x)
    val = Symbolics.value(x)
    val isa Number && !(val isa Num) && !Symbolics.iscall(x) && !Symbolics.issym(x) && return SymidentString(val)
    Symbolics.iscall(x) || return string(x)
    f = Symbolics.operation(x);    args = map(SymidentString, Symbolics.arguments(x))
    name = try nameof(f) catch; Symbol(string(f)) end
    haskey(INFIX, name) && return "(" * join(args, INFIX[name]) * ")"
    haskey(SUPPORTED, name) && return SUPPORTED[name] * "(" * join(args, ",") * ")"
    name === :abs2 && return "($(args[1])^2)"
    name === :inv && return "(1/$(args[1]))"
    name === :expm1 && return "(exp($(args[1]))-1)"
    name === :log1p && return "log(1+$(args[1]))"
    name === :exp && return "exp($(args[1]))"
    name === :! && return "!($(args[1]))"
    throw(ArgumentError("Function `$name` in the model is not supported by symident."))
end


# Functions which can occur in the results of symident, which are printed by SymPy
const EVALUATORS = Dict{Symbol,Function}(:+ => +, :* => *, :- => -, :exp => exp, :log => log, :sqrt => sqrt, :cbrt => cbrt, :sin => sin, :cos => cos, :tan => tan, :cot => cot,
        :asin => asin, :acos => acos, :atan => atan, :sinh => sinh, :cosh => cosh, :tanh => tanh, :coth => coth, :asinh => asinh, :acosh => acosh, :atanh => atanh,
        :abs => abs, :Abs => abs, :sign => sign, :Max => max, :Min => min,
        :exp2 => exp2, :exp10 => exp10, :log2 => log2, :log10 => log10, :pow => ^, :sec => sec, :csc => csc, :acot => acot, :asec => asec, :acsc => acsc, :sech => sech, :csch => csch,
        :acoth => acoth, :asech => asech, :acsch => acsch, :max => max, :min => min, :ifelse => ifelse, :! => !, :& => &, :| => |,
        :(<) => <, :(<=) => <=, :(>) => >, :(>=) => >=, :(==) => ==, :(!=) => !=)

_Div(a, b) = a / b
_Div(a::Union{Integer,Rational}, b::Union{Integer,Rational}) = _Int(a // b)
_Pow(a, b) = a^b
_Pow(a::Union{Integer,Rational}, b::Integer) = _Int((a//1)^b)
_Int(x::Rational) = isinteger(x) ? numerator(x) : x

ParseSymident(S::AbstractString) = Meta.parse(replace(S, "**" => "^"))

"""
    EvalSymident(ex, Vars::AbstractDict{Symbol})
Evaluates parsed output of symident for given values of the variables, which can either be numbers or symbolic.
Only allows for known mathematical functions, i.e. no arbitrary code is executed.
"""
EvalSymident(S::AbstractString, Vars::AbstractDict{Symbol}) = EvalSymident(ParseSymident(S), Vars)
EvalSymident(x::Number, Vars::AbstractDict{Symbol}) = x
function EvalSymident(x::Symbol, Vars::AbstractDict{Symbol})
    haskey(Vars, x) && return Vars[x]
    x === :pi ? π : x === :E ? exp(1) : throw(ArgumentError("Unknown variable `$x` in output of symident."))
end
function EvalSymident(ex::Expr, Vars::AbstractDict{Symbol})
    ex.head === :call || throw(ArgumentError("Unable to interpret output of symident: $ex"))
    f = ex.args[1];    args = [EvalSymident(a, Vars) for a in @view ex.args[2:end]]
    f === :/ && return _Div(args...)
    f === :^ && return _Pow(args...)
    haskey(EVALUATORS, f) || throw(ArgumentError("Unknown function `$f` in output of symident."))
    EVALUATORS[f](args...)
end

# All variables in parsed expression, excluding names of functions
FreeSymbols(x) = Symbol[]
FreeSymbols(x::Symbol) = x ∈ (:pi, :E) ? Symbol[] : [x]
FreeSymbols(ex::Expr) = unique(reduce(vcat, map(FreeSymbols, ex.args[2:end]); init=Symbol[]))
