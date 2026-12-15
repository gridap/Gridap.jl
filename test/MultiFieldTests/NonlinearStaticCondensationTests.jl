module NonlinearStaticCondensationTests

using Test
using Gridap
using Gridap.Geometry, Gridap.FESpaces, Gridap.MultiField
using Gridap.CellData, Gridap.Fields, Gridap.Helpers, Gridap.Algebra
using BlockArrays

############################################################################################
# Setup: Mixed HDG for the nonlinear diffusion-reaction problem
#
#   q + κ(u)∇u = 0,   ∇⋅q + u³ = f   in Ω,     u = g on ∂Ω,
#
# with κ(u) = 1 + u². Unknowns: (q,u) on cells (eliminated), û on faces (retained).

κ(u) = 1.0 + u*u

u_ex(x) = x[1]*(1-x[1])*x[2]*(1-x[2]) + x[1] + 0.5*x[2]
q_ex(x) = -κ(u_ex(x))*∇(u_ex)(x)
f(x) = (∇ ⋅ q_ex)(x) + u_ex(x)^3

nc = (6,6)
model = UnstructuredDiscreteModel(simplexify(CartesianDiscreteModel((0,1,0,1),nc)))
D = num_cell_dims(model)
Ω = Triangulation(ReferenceFE{D}, model)
Γ = Triangulation(ReferenceFE{D-1}, model)

ptopo = Geometry.PatchTopology(model)
Ωp = Geometry.PatchTriangulation(model,ptopo)
Γp = Geometry.PatchBoundaryTriangulation(model,ptopo)

order = 1
reffeV = ReferenceFE(lagrangian, VectorValue{D, Float64}, order; space=:P)
reffeQ = ReferenceFE(lagrangian, Float64, order; space=:P)
reffeM = ReferenceFE(lagrangian, Float64, order; space=:P)

V_test = TestFESpace(Ω, reffeV; conformity=:L2)
Q_test = TestFESpace(Ω, reffeQ; conformity=:L2)
M_test = TestFESpace(Γ, reffeM; conformity=:L2, dirichlet_tags="boundary")

V = TrialFESpace(V_test)
Q = TrialFESpace(Q_test)
M = TrialFESpace(M_test, u_ex)

mfs = MultiField.BlockMultiFieldStyle(2,(2,1))
X = MultiFieldFESpace([V, Q, M];style=mfs)
Y = MultiFieldFESpace([V_test, Q_test, M_test];style=mfs)

degree = 2*(order+1)
dΩp = Measure(Ωp,degree)
dΓp = Measure(Γp,degree)

τ = 1.0
n = get_normal_vector(Γp)
Πn(u) = u⋅n
Π(u) = change_domain(u,Γp,DomainStyle(u))

# Linear part (HDG Poisson)
a((qh,uh,sh),(vh,wh,lh)) = ∫( qh⋅vh - uh*(∇⋅vh) - qh⋅∇(wh) )dΩp + ∫(sh*Πn(vh))dΓp +
                           ∫((Πn(qh) + τ*(Π(uh) - sh))*(Π(wh) + lh))dΓp
l((vh,wh,lh)) = ∫( f*wh )*dΩp

# Nonlinear problem
res((qh,uh,sh),(vh,wh,lh)) =
  ∫( (qh⋅vh)/(κ∘uh) - uh*(∇⋅vh) - qh⋅∇(wh) + uh*uh*uh*wh - f*wh )dΩp +
  ∫(sh*Πn(vh))dΓp + ∫((Πn(qh) + τ*(Π(uh) - sh))*(Π(wh) + lh))dΓp

jac((qh,uh,sh),(dqh,duh,dsh),(vh,wh,lh)) =
  ∫( (dqh⋅vh)/(κ∘uh) - 2.0*uh*duh*(qh⋅vh)/((κ∘uh)*(κ∘uh)) - duh*(∇⋅vh) - dqh⋅∇(wh) + 3.0*uh*uh*duh*wh )dΩp +
  ∫(dsh*Πn(vh))dΓp + ∫((Πn(dqh) + τ*(Π(duh) - dsh))*(Π(wh) + lh))dΓp

# Both solution strategies:
#  - Condense, then linearise: any NonlinearSolver
#  - Linearise, then condense: CondensedNewtonSolver
nls = NewtonRaphsonSolver(LUSolver(),1.e-10,20)
cns = CondensedNewtonSolver(LUSolver();tol=1.e-10,max_iters=20)

dist(xh,yh) = maximum(abs,get_free_dof_values(xh) - get_free_dof_values(yh))

############################################################################################

@testset "AD on PatchTriangulations" begin
  xh = interpolate([q_ex,u_ex,u_ex],X)
  dx = get_trial_fe_basis(X)
  dy = get_fe_basis(Y)
  passem = FESpaces.PatchAssembler(ptopo,X,Y)

  jac_ad = jacobian(x -> res(x,dy),xh)
  mats_ad = assemble_matrix(passem,FESpaces.collect_patch_cell_matrix(passem,X,Y,jac_ad))
  mats_ex = assemble_matrix(passem,FESpaces.collect_patch_cell_matrix(passem,X,Y,jac(xh,dx,dy)))
  err = maximum(p -> maximum(norm.(mats_ad[p].array .- mats_ex[p].array)), 1:length(mats_ad))
  @test err < 1.e-12
end

@testset "Linear problem" begin
  # For a linear problem, we should recover the linear StaticCondensationOperator
  op_l = MultiField.StaticCondensationOperator(ptopo,X,a,l)
  xh_l = solve(op_l)

  res_l(x,y) = a(x,y) - l(y)
  jac_l(x,dx,y) = a(dx,y)
  op_nl = NonlinearStaticCondensationOperator(ptopo,res_l,jac_l,X,Y)
  op_ad = NonlinearStaticCondensationOperator(ptopo,res_l,X,Y)

  for op in (op_nl, op_ad)
    xh, cache = solve!(zero(X),nls,op)
    @test dist(xh,xh_l) < 1.e-10

    # Newton on the full problem converges in a single iteration
    xh, cache = solve!(zero(X),cns,op)
    @test dist(xh,xh_l) < 1.e-10
    @test length(cache.residuals) == 2
  end
end

@testset "Nonlinear solve" begin
  op = NonlinearStaticCondensationOperator(ptopo,res,jac,X,Y)
  op_ad = NonlinearStaticCondensationOperator(ptopo,res,X,Y)

  # The operator is defined on the full spaces
  @test get_trial(op) === X
  @test get_test(op) === Y

  # The same operator is solved with both strategies
  xh_nls, cache_nls = solve!(zero(X),nls,op)
  xh_cns, cache_cns = solve!(zero(X),cns,op)
  @test dist(xh_nls,xh_cns) < 1.e-8

  for (solver,xh,cache) in ((nls,xh_nls,cache_nls),(cns,xh_cns,cache_cns))
    # Full nonlinear problem is solved: both eliminated and retained residuals vanish
    r = residual(op,xh)
    @test length(r) == num_free_dofs(X)
    @test maximum(abs,r) < 1.e-10

    # AD jacobian
    xh_ad, _ = solve!(zero(X),solver,op_ad)
    @test dist(xh_ad,xh) < 1.e-10

    # Reuse cache
    xh2, cache = solve!(zero(X),solver,op,cache)
    @test dist(xh2,xh) < 1.e-10

    # Discretisation error
    qh, uh, sh = xh
    eu = uh - u_ex
    eq = qh - q_ex
    @test sqrt(sum(∫(eu⋅eu)*dΩp)) < 1.e-2
    @test sqrt(sum(∫(eq⋅eq)*dΩp)) < 1.e-1
  end

  # Same solution with NLsolve's Newton (default solver)
  @test dist(solve(op),xh_nls) < 1.e-8
  x = get_free_dof_values(xh_nls)
  test_fe_solver(FESolver(nls),op,zero_free_values(X),x,(a,b) -> maximum(abs,a-b) < 1.e-8)
  test_fe_solver(cns,op,zero_free_values(X),x,(a,b) -> maximum(abs,a-b) < 1.e-8)

  # Quadratic convergence of Newton on the full problem
  e = cache_cns.residuals
  @test e[end] < 1.e-10
  @test all(e[k+1] < 0.5*e[k] for k in 2:length(e)-1)
end

@testset "Local solver" begin
  op = NonlinearStaticCondensationOperator(ptopo,res,jac,X,Y)
  xh, _ = solve!(zero(X),nls,op)

  # Any NonlinearSolver can be used for the local problems
  # (not NewtonRaphsonSolver: its tolerance is relative to the initial residual, which
  # cannot be reached when the local solves start from an almost converged state)
  local_solver = NLSolver(LUSolver();method=:newton,ftol=1.e-12,iterations=50)
  op_ls = NonlinearStaticCondensationOperator(ptopo,res,jac,X,Y;local_solver)
  xh_ls, _ = solve!(zero(X),nls,op_ls)
  @test dist(xh_ls,xh) < 1.e-8

  # Non-convergence of the local solves throws an error
  local_solver = NewtonRaphsonSolver(LUSolver(),1.e-14,1)
  op_bad = NonlinearStaticCondensationOperator(ptopo,res,jac,X,Y;local_solver)
  @test_throws ErrorException solve!(zero(X),nls,op_bad)

  # The local solver is not used by the CondensedNewtonSolver
  xh_cns, _ = solve!(zero(X),cns,op_bad)
  @test dist(xh_cns,xh) < 1.e-8
end

@testset "Condensed Newton step" begin
  # A condensed Newton step gives the same iterate as Newton on the full system.
  op = NonlinearStaticCondensationOperator(ptopo,res,jac,X,Y)
  xh = interpolate([q_ex,u_ex,x -> sin(x[1]+x[2])],X)
  x = get_free_dof_values(xh)

  # Full (uncondensed) jacobian and residual as dense arrays, assembled block by block
  strategies = op.patch_assem.strategy.array.array
  patch_matvecs = MultiField._patch_linearisation(op,xh)
  J = map(CartesianIndices((2,2))) do I
    i, j = Tuple(I)
    mats = lazy_map(mv -> mv[1].array[i,j],patch_matvecs)
    assem = SparseMatrixAssembler(blocks(X)[j],blocks(Y)[i])
    data = ([mats,],[strategies[i,j].patch_rows,],[strategies[i,j].patch_cols,])
    Matrix(assemble_matrix(assem,data))
  end
  r = residual(op,xh)
  x_full = Vector(x) - [J[1,1] J[1,2]; J[2,1] J[2,2]] \ Vector(r)

  # A single iteration: The solver does not converge, but x holds the first iterate
  @test_throws ErrorException solve!(xh,CondensedNewtonSolver(;max_iters=1),op)
  @test maximum(abs,Vector(x) - x_full) < 1.e-10
end

end # module
