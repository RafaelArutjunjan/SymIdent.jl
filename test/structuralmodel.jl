using SymIdent, Test, Symbolics, LinearAlgebra
using SymIdent: SymidentString, EvalSymident, SymVar

a, b = SymVar("a"), SymVar("b")
# Translated expressions must evaluate to same value
for F in ((a,b)->2a*b, (a,b)->-a/(b+1/3), (a,b)->a^0.5 + b^2, (a,b)->exp10(-a)*log1p(b), (a,b)->ifelse(a < b, a, b), (a,b)->0.1a - 1e-7b, (a,b)->sqrt(a)*tanh(b)^3, (a,b)->abs2(a)+inv(b))
    @test EvalSymident(SymidentString(F(a,b)), Dict(:a=>0.7, :b=>1.9)) ≈ F(0.7, 1.9)
end
@test SymidentString(1/3) == "(1/3)"
@test_throws ArgumentError EvalSymident("run(a)", Dict(:a=>1))

# A → B with exchange symmetry of rates and scaling
rhs(u,θ,t) = [-θ[1]*u[1], θ[1]*u[1] - θ[2]*u[2]]
M = StructuralModel(rhs, (u,θ,t)->θ[4]*u[2], θ->[θ[3], 0.0]; pnames=["k1", "log(k2)", "A0", "s"])
S = SymmetryDetection(M; mode=:global)
@test S.rank == 3 && length(S) == 1 && S[1].kind === :scaling && S[1].level === :exact && S[1].support == [3,4]
@test IsIdentifiable(S) === false
@test Generator(S, [1.,2,3,4])[:,1] ≈ [0,0,3,-4]
@test only(EquivalentParameters(S, [1.,2,3,4])) ≈ [2,1,3,2]
@test occursin("ξ(A0) = A0", sprint(show, MIME("text/plain"), S)) && !occursin("var", sprint(show, MIME("text/plain"), S))

R = SymmetryReduction(S)
@test R.pnames == [:k1, Symbol("log(k2)"), Symbol("A0*s")]
@test R.InverseEmbedding(R.Embedding([1.,2,12])) ≈ [1,2,12]
@test R.Embedding([1.,2,12])[3]*R.Embedding([1.,2,12])[4] ≈ 12
@test_throws DimensionMismatch R.Embedding([1.,2])
# Choose which parameter is eliminated
RF = SymmetryReduction(S, [1.,2,3,4]; fixed=["s"])
@test RF.pnames == [:k1, Symbol("log(k2)"), :A0] && RF.Embedding([1.,2,3]) == [1,2,3,4] && RF.InverseEmbedding([1.,2,3,4]) == [1,2,3]

# Known parameters
@test IsIdentifiable(SymmetryDetection(StructuralModel(rhs, (u,θ,t)->θ[4]*u[2], θ->[θ[3], 0.0]; pnames=["k1", "k2", "A0", "s"], fixed=["s"]))) === true
@test IsIdentifiable(SymmetryDetection(StructuralModel(rhs, (u,θ,t)->θ[4]*u[2], θ->[θ[3], 0.0]; pnames=["k1", "k2", "A0", "s"], fixed=["s"]); mode=:global)) === false

# Events with known dose allow for identification of scale
E = SymmetryDetection(M; events=[(var=:u1, time=1, value=2, method="add")])
@test IsIdentifiable(E)
@test_throws ArgumentError SymmetryDetection(M; events=[(var=:nonexistent, time=1, value=2)])

@test_throws ArgumentError SymmetryDetection(M; cores=4)
@test_throws ArgumentError SymmetryDetection(M; nonexistent=4)
@test_throws ArgumentError StructuralModel((x,θ)->(x > 0 ? θ[1] : θ[2]); pnames=["a","b"])

# Non-ODE model, one parameter does not occur
S2 = SymmetryDetection(StructuralModel((x,θ)->(θ[1]+θ[2])*x[1] + θ[3]*exp(-x[2]); pnames=[:a,:b,:c,:unused], xdim=2))
@test S2.rank == 2 && S2.absent == [4] && length(S2) == 1 && S2[1].kind === :translation
@test !IsIdentifiable(S2)
R2 = SymmetryReduction(S2, [1,2,3,4.])
@test R2.pnames == [Symbol("a + b"), :c] && R2.Embedding(R2.InverseEmbedding([1,2,3,4.]))[4] == 4

# Changes of sign are not possible for positive parameters
@test IsIdentifiable(SymmetryDetection(StructuralModel((x,θ)->θ[1]^2*x; pnames=[:a]); mode=:global)) === true
@test IsIdentifiable(SymmetryDetection(StructuralModel((x,θ)->θ[1]^2*x; pnames=[:a], positive=false); mode=:global)) === false
# Continue local analysis, where fixed parameters, events and options are retained
SL = SymmetryDetection(M);    SD = DiscreteSymmetries(SL)
@test SL.mode === :local && isempty(SL.discrete) && SD.mode === :global && SD.rank == 3 && length(SD) == 1
@test EquivalentParameters(SD, [1.,2,3,4]) ≈ EquivalentParameters(S, [1.,2,3,4])
# Exchange of rates is still possible for known dose
ED = DiscreteSymmetries(E)
@test isempty(ED.symmetries) && IsIdentifiable(ED) === false && only(EquivalentParameters(ED, [1.,2,3,4])) ≈ [2,1,3,2]
@test IsIdentifiable(DiscreteSymmetries(SymmetryDetection(StructuralModel((x,θ)->θ[1]*exp(-θ[2]*x)+θ[3]*exp(-θ[4]*x); pnames=["a","b","c","d"]); verify=false); points=2)) === false
@test_throws ArgumentError DiscreteSymmetries(SL; nonexistent=1)
# Symmetry a ↦ 1-a only applies for a < 1
SC = SymmetryDetection(StructuralModel((x,θ)->(θ[1]^2-θ[1])*x; pnames=[:a]); mode=:global)
@test IsIdentifiable(SC) === false && only(EquivalentParameters(SC, [0.3])) ≈ [0.7] && isempty(EquivalentParameters(SC, [2.]))

# Discrete symmetries must refer to the original parameters, also if there are continuous symmetries. Here, B(t) for A → B → ∅ with rates k1, k2 is known analytically
Bateman(t, k1, k2, A0) = A0*k1/(k2-k1)*(exp(-k1*t) - exp(-k2*t))
Chain(K1, K2) = (u,θ,t) -> [-K1(θ)*u[1], K1(θ)*u[1] - K2(θ)*u[2]]
for (K1, K2, A0, scale, names, θ, changes) in (
            (θ->θ[1], θ->θ[2]/θ[3], θ->100*θ[4], θ->1/θ[3], ["ka","CL","V","F"], [1.0,5.0,25.0,0.8], [1,3]), # scaling, flip-flop kinetics
            (θ->θ[1]*θ[2], θ->θ[3], θ->θ[4]*θ[5], θ->1, ["a","b","k2","A0","s"], [0.5,0.2,0.9,2.0,3.0], nothing), # two scalings
            (θ->θ[1]+θ[2], θ->θ[3], θ->θ[4], θ->1, ["k1","k0","k2","A0"], [0.5,0.2,0.9,2.0], nothing), # translation
            (θ->θ[1], θ->θ[2], θ->θ[3], θ->θ[4], ["p2","p1","p4","p3"], [1.0,2.0,3.0,4.0], [1,2,4])) # names coincide with internal ones
    SK = SymmetryDetection(StructuralModel(Chain(K1, K2), (u,θ,t)->scale(θ)*u[2], θ->[A0(θ), 0.0]; pnames=names); mode=:global)
    y(θ) = [scale(θ)*Bateman(t, K1(θ), K2(θ), A0(θ)) for t in 0.5:0.5:10]
    @test !isempty(SK.symmetries) && length(SK.discrete) == 1 && (isnothing(changes) || SK.discrete[1].changes == changes)
    E = only(EquivalentParameters(SK, θ))
    @test y(E) ≈ y(θ) && !(E ≈ θ) && K1(E) ≈ K2(θ)
end

# Restriction to one side of discrete symmetry, which is specified in terms of the original parameters
for (K1, K2, A0, scale, names, θ, branch) in (
            (θ->θ[1], θ->θ[2], θ->θ[3], θ->1, ["k1","log(k2)","delta"], [1.0,2.0,3.0], "k1 < log(k2)"), # no continuous symmetry, name must not coincide
            (θ->θ[1], θ->θ[2]/θ[3], θ->100*θ[4], θ->1/θ[3], ["ka","CL","V","F"], [1.0,5.0,25.0,0.8], "ka > CL/V")) # eliminated parameter occurs in branch
    SB = SymmetryDetection(StructuralModel(Chain(K1, K2), (u,θ,t)->scale(θ)*u[2], θ->[A0(θ), 0.0]; pnames=names); mode=:global)
    RB = SymmetryReduction(SB; branch);    ϑ = RB.InverseEmbedding(θ)
    y(θ) = [scale(θ)*Bateman(t, K1(θ), K2(θ), A0(θ)) for t in 0.5:0.5:10]
    @test length(RB.pnames) == SB.rank && RB.pnames[only(RB.positive)] == ("delta" ∈ names ? :delta_1 : :delta)
    @test all(ϑ .> 0) && y(RB.Embedding(ϑ)) ≈ y(θ)
    # Equivalent configuration is located on other side
    @test only(RB.InverseEmbedding(only(EquivalentParameters(SB, θ)))[RB.positive]) < 0
    @test_throws "does not separate" SymmetryReduction(SB; branch="$(names[1]) > $(names[3])")
    @test_throws "must be an inequality" SymmetryReduction(SB; branch=names[1])
end
@test_throws "requires a global analysis" SymmetryReduction(SL; branch="k1 > log(k2)")
# Names of new parameters which are formulas are put in brackets
@test occursin("ka = (1 + delta) / (V / CL)", sprint(show, MIME("text/plain"), SymmetryReduction(SymmetryDetection(
        StructuralModel(Chain(θ->θ[1], θ->θ[2]/θ[3]), (u,θ,t)->u[2]/θ[3], θ->[100*θ[4], 0.0]; pnames=["ka","CL","V","F"]); mode=:global); branch="ka > CL/V")))

# Only parameters from curved symmetries receive short names, which must not coincide with existing ones
RS = SymmetryReduction(SymmetryDetection(StructuralModel((x,θ)->θ[1]*θ[2]*(θ[3]+θ[4])*x + θ[5]*θ[1]; pnames=["a","q_1","c","d","e"])))
@test Set(RS.pnames) == Set([:q_2, Symbol("a*e")]) && length(RS.InverseEmbeddingExpr) == 2
@test occursin("where\n  q_2 = ", sprint(show, MIME("text/plain"), RS)) && !occursin("where", sprint(show, MIME("text/plain"), R))

# New parameters must be invariant under all symmetries, also if these are eliminated successively in multiple blocks
Binding(u,θ,t) = (v = θ[1]*u[1]*u[2] - θ[2]*u[3];  [-v, -v, v])
Cascade(u,θ,t) = [θ[1] + θ[2]*θ[6] - (θ[3]+θ[4])*u[1], θ[3]*u[1] - θ[5]*u[2]]
for (Mod, blocks) in ((StructuralModel(Binding, (u,θ,t)->θ[5]*u[3], θ->[θ[3],θ[4],0.0]; pnames=["kon","koff","L0","R0","s"]), 2),
                (StructuralModel((u,θ,t)->[-θ[1]*θ[2]*θ[3]*u[1]], (u,θ,t)->θ[4]*θ[5]*u[1], θ->[θ[6]+θ[7]]; pnames=["a","b","c","d","e","f","g"]), 3),
                (StructuralModel(Cascade, (u,θ,t)->θ[7]*u[2], θ->[0.0, 0.0]; pnames=["kb","kin","k1","kl","k2","dose","s"]), 2),
                (StructuralModel((x,θ)->θ[1]*θ[2]*(θ[3]+θ[4])*x + θ[5]*θ[1]; pnames=["a","b","c","d","e"]), 2))
    S = SymmetryDetection(Mod);    R = SymmetryReduction(S)
    θ = [0.7, 1.3, 0.4, 2.1, 0.9, 1.7, 0.6][1:length(Mod.pnames)];    ϑ = R.InverseEmbedding(θ)
    @test R.remaining == 0 && length(R.Raw["blocks"]) ≥ blocks && length(ϑ) == S.rank
    @test R.InverseEmbedding(R.Embedding(ϑ)) ≈ ϑ
    @test allunique(R.pnames) && SymIdent._Build(R.InverseEmbeddingExpr, SymVar.(Mod.pnames))(θ) ≈ ϑ
    for ξ in eachcol(Generator(S, θ))
        @test norm(R.InverseEmbedding(θ .+ 1e-5ξ) .- R.InverseEmbedding(θ .- 1e-5ξ)) < 1e-8*norm(ξ)
    end
end

# Identifiability of individual parameters
@test IdentifiableParameters(SL) == [:k1, Symbol("log(k2)")] && isempty(IdentifiableParameters(SymmetryDetection(M; mode=:global)))
@test IsIdentifiable(SL, "k1") === true && IsIdentifiable(SL, :s) === false && IsIdentifiable(SL, 3) === false
@test IdentifiableParameters(S2) == [:c] && IsIdentifiable(S2, :unused) === false
@test_throws ArgumentError IsIdentifiable(SL, "nonexistent")
# b is determined uniquely although a is not
SP = SymmetryDetection(StructuralModel((x,θ)->θ[1]^2*x + θ[2]; pnames=["a","b"], positive=false); mode=:global)
@test IsIdentifiable(SP) === false && IsIdentifiable(SP, "a") === false && IsIdentifiable(SP, "b") === true
# Exchange of rates does not affect the additional offset
SE = SymmetryDetection(StructuralModel(rhs, (u,θ,t)->θ[3]*u[2] + θ[4], θ->[1, 0.0]; pnames=["k1","k2","s","c"]); mode=:global)
@test IdentifiableParameters(SE) == [:c] && IsIdentifiable(SE, "s") === false
# Exchange of rates also affects A0, whereas fixed parameters are known
@test IdentifiableParameters(DiscreteSymmetries(SymmetryDetection(M; fixed=["s"]))) == [:s]

# Names in options refer to the names of the user, also if these coincide with internal ones
MN = StructuralModel((u,θ,t)->[-θ[2]*u[1]], (u,θ,t)->θ[1]*u[1], θ->[θ[3]]; pnames=["p2","p1","A0"], statenames=["x2"])
@test IsIdentifiable(SymmetryDetection(MN; fixed=["p1"])) === false && IsIdentifiable(SymmetryDetection(MN; fixed=["p2"])) === true
@test SymmetryDetection(MN; fixed=["p2"]).Model.fixed == [:p1] && SymmetryDetection(MN; positive=["p2"]).Model.positive == [:p1]
@test SymmetryDetection(MN).Model.positive === true && SymmetryDetection(MN; positive=false).Model.positive === false
@test_throws "Unknown parameter" SymmetryDetection(MN; fixed=["nonexistent"])
@test_throws "Unknown options" SymmetryDetection(MN; parameters=["p1"])
# Parameters fixed by the detection must not be estimated
for (gauge, pn) in ((["p2"], [:p1, :A0]), (["A0"], [:p2, :p1]))
    SG = SymmetryDetection(MN; gauge_preference=gauge);    RG = SymmetryReduction(SG, [2.,3,4])
    @test length(SG) == 1 && RG.pnames == pn && RG.Embedding(RG.InverseEmbedding([2.,3,4])) == [2,3,4]
end
@test length(SymmetryReduction(SymmetryDetection(MN; gauge_preference="auto")).pnames) == 2
SG = SymmetryDetection(StructuralModel(rhs, (u,θ,t)->θ[4]*u[2], θ->[θ[3], 0.0]; pnames=["k1", "k2", "A0", "s"]); gauge_preference=["A0"], mode=:global)
RG = SymmetryReduction(SG, [3.,2,5,4]; branch="k1 > k2")
@test RG.pnames == [:delta, :k2, :s] && RG.Embedding(RG.InverseEmbedding([3.,2,5,4])) ≈ [3,2,5,4] && only(EquivalentParameters(SG, [1.,2,3,4])) ≈ [2,1,3,2]
# Resting value of state
MC = StructuralModel((u,θ,t)->[θ[1] - θ[2]*u[1]], (u,θ,t)->θ[3]*u[1], θ->[θ[4]]; pnames=["kin","kout","s","x0"], statenames=["x2"])
@test_throws "Unknown state" SymmetryDetection(MC; equilibrate=true, free_initial=["x1"])

# Scalings are not sufficient to prove identifiability
SS = SymmetryDetection(M; scalings_only=true)
@test isnothing(SS.rank) && length(SS) == 1 && IsIdentifiable(SS) === false && IsIdentifiable(SS, "k1") === missing && IsIdentifiable(SS, "s") === false
@test SymmetryReduction(SS).pnames == R.pnames && occursin("only scalings, 1 non-identifiable direction", sprint(show, MIME("text/plain"), SS))
@test IsIdentifiable(SymmetryDetection(StructuralModel((x,θ)->(θ[1]+θ[2])*x; pnames=["a","b"]); scalings_only=true, fixed=["b"])) === missing
@test_throws "scalings_only" SymmetryDetection(M; scalings_only=true, mode=:global)
@test_throws "scalings_only" DiscreteSymmetries(SS)

# No unknown parameters
for mode in (:local, :global), M0 in (StructuralModel((u,θ,t)->[-u[1]], (u,θ,t)->u[1], θ->[1.0]; pnames=String[]),
                                    StructuralModel((u,θ,t)->[-θ[1]*u[1]], (u,θ,t)->u[1], θ->[1.0]; pnames=["k"], fixed=["k"]))
    S0 = SymmetryDetection(M0; mode)
    @test IsIdentifiable(S0) === true && IdentifiableParameters(S0) == M0.pnames && isempty(S0) && occursin("locally identifiable", sprint(show, MIME("text/plain"), S0))
end
