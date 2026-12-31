using SymIdent, InformationGeometry, LinearAlgebra, Test

X = collect(0.5:0.5:5)
DM = DataModel(DataSet(X, 2 .* exp.(-0.5 .* X), 0.1), (x,θ)->θ[1]*θ[2]*exp(-θ[3]*x), [2.,1.,0.5], true)
S = SymmetryDetection(DM)
@test S.rank == 2 && S[1].support == [1,2]
Red = SymmetryReduction(DM, S)
@test pdim(Red) == 2 && isposdef(Symmetric(FisherMetric(Red, MLE(Red)))) && loglikelihood(Red, MLE(Red)) ≈ loglikelihood(DM, MLE(DM))
@test IsIdentifiable(SymmetryDetection(Red))

# Two exponentials: exchange of both terms
S2 = SymmetryDetection(ModelMap((x,θ)->θ[1]*exp(-θ[2]*x) + θ[3]*exp(-θ[4]*x), HyperCube(zeros(4), fill(5.,4))); mode=:global)
@test S2.rank == 4 && only(EquivalentParameters(S2, [1.,2,3,4])) ≈ [3,4,1,2]
@test IsIdentifiable(S2) === false
@test IsIdentifiable(SymmetryDetection(ModelMap((x,θ)->θ[1]*x[1]/(θ[2]+x[2]), HyperCube(zeros(2), fill(5.,2)), (2,1,2)); mode=:global)) === true
# Global analysis inconclusive
@test IsIdentifiable(SymmetryDetection(ModelMap((x,θ)->θ[1]*log(θ[2]*x), HyperCube(zeros(2), fill(5.,2))); mode=:global)) === missing

# Too few data points: generically identifiable, but not for given data
Quad = DataModel(DataSet([1.,2.], [1.,4.], [0.1,0.1]), (x,θ)->θ[1] + θ[2]*x + θ[3]*x^2, [0.,0.,1.], true)
@test IsIdentifiable(SymmetryDetection(Quad))
SQ = SymmetryDetection(Quad; design=:data)
@test SQ.rank == 2 && normalize(Generator(SQ, [1.,2,3])[:,1]) ≈ normalize([2.,-3,1]) * sign(Generator(SQ, [1.,2,3])[3,1])

# Multidimensional x and y, in-place
DM3 = DataModel(DataSet([1. 2; 3 1; 2 5; 0.5 1], rand(4,2), 0.1ones(4,2)), (y,x,θ)->(y[1] = θ[1]*x[1] + θ[2]*x[2];  y[2] = θ[2]*θ[3]*θ[4]*x[1];  nothing), [1.,2,3,4], true)
@test SymmetryDetection(DM3).rank == 3
@test SymmetryDetection(DM3; design=:data).rank == 3
# Discrete symmetries are also checked numerically
DM4 = DataModel(DataSet([1. 2; 3 1; 2 5; 0.5 1], rand(4,2), 0.1ones(4,2)), (y,x,θ)->(y[1] = (θ[1]+θ[2])*x[1];  y[2] = θ[1]*θ[2]*x[2];  nothing), [1.,2.], true)
S4 = SymmetryDetection(DM4; mode=:global)
@test isempty(S4.symmetries) && only(EquivalentParameters(S4, [1.,2.])) ≈ [2,1]

# Custom model where the predictions depend on all x-values together
Custom = ModelMap((x,θ)->θ[1].*x .+ θ[2]*θ[3]*sum(x), (1,1,3); IsCustom=true)
DMC = DataModel(DataSet([1.,2.,3.], [1.,2.,3.], [1.,1.,1.]), Custom, [1.,1.,1.], true)
@test SymmetryDetection(DMC; design=:data).rank == 2
@test_throws Exception SymmetryDetection(DMC)
