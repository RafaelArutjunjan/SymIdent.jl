using SymIdent, Test

@testset "StructuralModel" begin include("structuralmodel.jl") end
@testset "ODEProblem" begin include("odeproblems.jl") end
@testset "InformationGeometry: ODE models" begin include("odemodels.jl") end
@testset "InformationGeometry: non-ODE models" begin include("staticmodels.jl") end
@testset "InformationGeometry: ConditionGrid" begin include("conditiongrids.jl") end
