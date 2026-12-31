using SymIdent, InformationGeometry, SciMLBase, LinearAlgebra, Test

rhs!(du,u,p,t) = (du[1] = -p[1]*u[1];  du[2] = p[1]*u[1] - p[2]*u[2];  nothing)
Split(θ) = ([θ[3], 0.0], θ[1:2]);    ts = collect(0.5:0.5:10);    θtrue = [0.7, 0.3, 2.0, 1.5]
Mod = GetModel(ODEFunction{true}(rhs!), Split, (u,t,θ)->[θ[4]*u[2]]; pnames=["k1","k2","A0","s"], Domain=HyperCube(zeros(4), fill(10.,4)), tol=1e-9)
DM = DataModel(DataSet(ts, Mod(ts, θtrue) .+ 0.01sin.(1:20), fill(0.1, length(ts))), Mod, θtrue, true)

S = SymmetryDetection(DM; mode=:global)
@test S.rank == 3 == rank(FisherMetric(DM, MLE(DM)); rtol=1e-8) && S[1].support == [3,4]
@test IsIdentifiable(SymmetryDetection(Mod)) === false
# Other parameter configuration with same predictions
@test Mod(ts, only(EquivalentParameters(S, θtrue))) ≈ Mod(ts, θtrue) rtol=1e-6
@test EquivalentParameters(DiscreteSymmetries(SymmetryDetection(DM)), θtrue) ≈ EquivalentParameters(S, θtrue)

Red = SymmetryReduction(DM, S)
@test pdim(Red) == 3 && pnames(Red) == ["k1","k2","A0*s"] && MLE(Red) ≈ [0.7,0.3,3.0]
@test loglikelihood(Red, MLE(Red)) ≈ loglikelihood(DM, MLE(DM)) rtol=1e-6
@test isposdef(Symmetric(FisherMetric(Red, MLE(Red))))
@test IsIdentifiable(SymmetryDetection(Red)) # also requires embedded Meta
@test SymmetryReduction(Red) === Red
RedFix = SymmetryReduction(DM, S; fixed=["s"])
@test pnames(RedFix) == ["k1","k2","A0"] && MLE(RedFix) ≈ θtrue[1:3] && IsIdentifiable(SymmetryDetection(RedFix))

@test pnames(S) == pnames(DM) == pnames(S.Model) && pnames(SymmetryReduction(S)) == ["k1","k2","A0*s"]

# Only one of both equivalent optima remains, where the MLE might be located on the other side
RedL, RedR = (SymmetryReduction(DM, S; branch) for branch in ("k1 > k2", "k1 < k2"))
@test MLE(RedL) ≈ [0.4,0.3,3.0] && pnames(RedL) == ["delta","k2","A0*s"]
@test MLE(RedR) ≈ [0.3,0.4,7.0] && pnames(RedR) == ["k1","delta","A0*s"]
for R in (RedL, RedR)
    @test all(≥(0), Domain(R).L) && isapprox(loglikelihood(R, MLE(R)), loglikelihood(DM, MLE(DM)); rtol=1e-6)
    @test IsIdentifiable(SymmetryDetection(R; mode=:global)) === true
end

# Transformed models
SE = SymmetryDetection(ExpTransform(DM))
@test SE.rank == 3 && SE[1].kind === :translation && SE.Model.positive == Symbol[]
@test SymmetryDetection(LogTransform(DM)).rank == 3
@test pdim(SymmetryReduction(ExpTransform(DM))) == 3 == pdim(SymmetryReduction(LogTransform(DM)))
@test IsIdentifiable(SymmetryDetection(FixParameters(DM, [4], [1.5]; SkipOptim=true)))

# Multiple symmetries which are eliminated successively
BMod = GetModel(ODEFunction{true}((du,u,p,t)->(v = p[1]*u[1]*u[2]-p[2]*u[3];  du[1] = -v;  du[2] = -v;  du[3] = v;  nothing)), θ->([θ[3],θ[4],0.0], θ[1:2]), (u,t,θ)->[θ[5]*u[3]];
        pnames=["kon","koff","L0","R0","s"], Domain=HyperCube(zeros(5), fill(10.,5)), tol=1e-9)
θB = [0.8, 0.3, 2.0, 1.5, 1.2];    RB = SymmetryReduction(SymmetryDetection(BMod))
@test length(RB.pnames) == 3
@test BMod(ts, RB.Embedding(RB.InverseEmbedding(θB))) ≈ BMod(ts, θB) rtol=1e-5
RedB = @test_logs (:info, r"q_1 = .*q_2 = .*q_3 = "s) match_mode=:any SymmetryReduction(DataModel(DataSet(ts, BMod(ts, θB), fill(0.1, length(ts))), BMod, θB, true))
@test pdim(RedB) == 3 && pnames(RedB) == ["q_1", "q_2", "q_3"]

# Out-of-place, observation via index, constant initial values
DM2 = DataModel(DataSet(ts, Mod(ts, θtrue)./1.5, fill(0.1, length(ts))), ODEFunction{false}((u,p,t)->[-p[1]*u[1], p[1]*u[1]-(p[2]+p[3])*u[2]]), [2.0, 0.0], [2], [0.7,0.2,0.1], true)
S2 = SymmetryDetection(DM2)
@test S2.rank == 2 && S2[1].kind === :translation && S2[1].support == [2,3]

# Models which were modified such that Meta is no longer correct must be detected
@test_throws ErrorException SymmetryDetection(DataModel(Data(DM), EmbedModelVia(Mod, x->reverse(x); Domain=Domain(Mod), Meta=Mod.Meta), reverse(θtrue), true))
# Transformations of the predictions are contained in Meta, transformations of the time cannot be
SY = SymmetryDetection(DataModel(Data(DM), InformationGeometry.EmbedModelY(Mod, y->y.^2 .+ 1), θtrue, true))
@test SY.rank == 3 && SY[1].support == [3,4] && only(SY.Model.obs) != only(S.Model.obs)
@test_throws ArgumentError SymmetryDetection(DataModel(Data(DM), InformationGeometry.EmbedModelX(Mod, x->2x), θtrue, true))

# Callback requires events
CBMod = GetModel(ODEFunction{true}(rhs!), Split, (u,t,θ)->[θ[4]*u[2]]; pnames=["k1","k2","A0","s"], Domain=HyperCube(zeros(4), fill(10.,4)),
        callback=DiscreteCallback((u,t,i)->t==1, i->(i.u[1] += 2)), tstops=[1.0])
@test_throws ArgumentError SymmetryDetection(CBMod)
@test IsIdentifiable(SymmetryDetection(CBMod; events=[(var="u1", time=1, value=2, method="add")]))

# Error parameters
DSU = DataSetUncertain(ts, Mod(ts, θtrue) .+ 0.05sin.(1:20), (x,y,c)->1/(exp10(c[1])+exp10(c[2])), [-1.,-1.])
DMU = DataModel(DSU, Mod, [θtrue; -1; -1], true)
SU = SymmetryDetection(DMU)
@test SU.rank == 4 && length(SU) == 2 && any(X->X.support == [5,6], SU)
@test length(SymmetryDetection(DMU; errormodel=false)) == 1
RU = SymmetryReduction(DataModel(DataSetUncertain(ts, Mod(ts, θtrue) .+ 0.05sin.(1:20), (x,y,c)->exp10(-c[1]), [-1.]), Mod, [θtrue; -1], true))
@test length(MLE(RU)) == 4 == length(Domain(RU)) && IsIdentifiable(SymmetryDetection(RU))

# ModelingToolkit
using ModelingToolkitBase
@independent_variables t;    @variables A(t) B(t);    @parameters k1 k2 K
sys = ODESystem([Differential(t)(A) ~ -k1*A/(K+A), Differential(t)(B) ~ k1*A/(K+A) - k2*B], t, [A,B], [k1,k2,K]; name=:sys)
MTK = GetModel(sys, θ->([θ[4],0.], θ[1:3]), (u,t,θ)->[θ[5]*u[2]]; startp=ones(5), Domain=HyperCube(zeros(5), fill(10.,5)), pnames=["k1","k2","K","A0","s"])
S3 = SymmetryDetection(MTK)
@test S3.rank == 4 && S3[1].support == [1,3,4,5]
