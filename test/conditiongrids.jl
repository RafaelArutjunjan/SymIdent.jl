using SymIdent, InformationGeometry, SciMLBase, LinearAlgebra, Test

rhs!(du,u,p,t) = (du[1] = -p[1]*u[1];  du[2] = p[1]*u[1] - p[2]*u[2];  nothing)
ts = collect(0.5:0.5:10)
Mod = GetModel(ODEFunction{true}(rhs!), θ->([θ[3], 0.0], θ[1:2]), (u,t,θ)->[θ[4]*u[2]]; pnames=["k1","k2","A0","s"], Domain=HyperCube(zeros(4), fill(10.,4)), tol=1e-9)
MakeDM(θ, name) = DataModel(DataSet(ts, Mod(ts, θ) .+ 0.01sin.(1:20), fill(0.1, 20)), Mod, θ, true; name)

# Unknown initial value in both conditions
CG = ConditionGrid([MakeDM([0.7,0.3,2,1.5], :C1), MakeDM([0.7,0.3,4,1.5], :C2)], [θ->θ[[1,2,3,5]], θ->θ[[1,2,4,5]]], [0.7,0.3,2,4,1.5]; pnames=["k1","k2","A1","A2","s"], Domain=HyperCube(zeros(5), fill(10.,5)), SkipOptim=true)
S = SymmetryDetection(CG)
@test S.rank == 4 == rank(FisherMetric(CG, MLE(CG)); rtol=1e-8) && S[1].support == [3,4,5]
Red = SymmetryReduction(CG, S)
@test pdim(Red) == 4 && pnames(Red)[1:2] == ["k1","k2"]
@test loglikelihood(Red, MLE(Red)) ≈ loglikelihood(CG, MLE(CG)) rtol=1e-6
@test IsIdentifiable(SymmetryDetection(Red))

# Known dose in second condition identifies scale
CG2 = ConditionGrid([MakeDM([0.7,0.3,2,1.5], :C1), MakeDM([0.7,0.3,4,1.5], :C2)], [identity, θ->[θ[1],θ[2],4.0,θ[4]]], [0.7,0.3,2,1.5]; pnames=["k1","k2","A0","s"], SkipOptim=true)
@test IsIdentifiable(SymmetryDetection(CG2))
