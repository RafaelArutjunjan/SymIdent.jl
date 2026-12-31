using SymIdent, SciMLBase, Test

f!(du,u,p,t) = (du[1] = -p[1]*u[1];  du[2] = p[1]*u[1] - p[2]*u[2];  nothing)
f(u,p,t) = [-p[1]*u[1], p[1]*u[1] - p[2]*u[2]]
observe(u,θ,t) = θ[4]*u[2];    initial(θ) = [θ[3], 0.0];    names = ["k1","k2","A0","s"]
Ref = StructuralModel(f, observe, initial; pnames=names)
Same(A::StructuralModel, B::StructuralModel) = all(getfield(A, x) == getfield(B, x) for x in fieldnames(StructuralModel))

for F in (f, f!)
    prob = ODEProblem(F, [1.0, 0.0], (0.0, 10.0), [0.7, 0.3])
    @test Same(StructuralModel(prob, observe, initial; pnames=names), Ref)
    # Initial values are known by default
    M = StructuralModel(prob, (u,θ,t)->θ[3]*u[2]; pnames=["k1","k2","s"], statenames=["A","B"])
    @test M.initial == ["1", "0"] && M.statenames == [:A, :B] && IsIdentifiable(SymmetryDetection(M))
end

# Names and access of parameters for NamedTuple
prob = ODEProblem((u,p,t)->[-p.k*u[1]], [1.0], (0.0, 1.0), (k=1.0, s=2.0))
@test StructuralModel(prob, (u,θ,t)->θ.s*u[1]).pnames == [:k, :s]
@test !IsIdentifiable(SymmetryDetection(StructuralModel(prob, (u,θ,t)->θ.s*u[1], θ->[θ.A0]; pnames=["k","s","A0"])))
@test StructuralModel(ODEProblem((u,p,t)->-p*u, [1.0], (0.0, 1.0), 2.0), (u,θ,t)->u[1]).pnames == [:p]

# Unsupported problems must not lead to wrong results
P(; u0=[1.0,0.0], tspan=(0.0,1.0), F=f!, kwargs...) = ODEProblem(F, u0, tspan, [0.7,0.3]; kwargs...)
@test_throws ArgumentError StructuralModel(P(; tspan=(1.0,2.0)), (u,θ,t)->u[2])
@test_throws ArgumentError StructuralModel(P(; F=ODEFunction(f!; mass_matrix=[1 0; 0 0])), (u,θ,t)->u[2])
CB = P(; callback=DiscreteCallback((u,t,i)->t==1, i->(i.u[1] += 2)))
@test_throws ArgumentError StructuralModel(CB, (u,θ,t)->u[2])
@test StructuralModel(CB, (u,θ,t)->u[2]; ignorecallback=true) isa StructuralModel
@test_throws DimensionMismatch StructuralModel(P(), (u,θ,t)->u[2]; pnames=["k1"])
@test_throws DimensionMismatch StructuralModel(P(), (u,θ,t)->u[2], [1.0, 0.0, 0.0])
