module HDGHyperelasticityTests

# Hybridizable Discontinuous Galerkin (HDG) discretisation of compressible
# Neo-Hookean hyperelasticity, solved with a NonlinearStaticCondensationOperator.
#
# Reference:
#
#   S. Terrana, N.C. Nguyen, J. Bonet, J. Peraire. A hybridizable discontinuous Galerkin
#   method for both thin and 3D nonlinear elastic structures. Computer Methods in Applied
#   Mechanics and Engineering, 352:561-585, 2019. doi:10.1016/j.cma.2019.04.029
#
# Strong form (reference configuration), Eq. (1):
#
#   -Div P = f  in Ω,    P = ∂Ψ/∂F,    F = I + ∇u,    u = g  on ∂Ω
#
# with the Neo-Hookean energy, Eq. (2b), and first Piola-Kirchhoff stress
#
#   Ψ(F) = μ/2 (tr(FᵀF) - d - 2 log J) + λ/2 (log J)²,
#   P(F) = μ (F - F⁻ᵀ) + λ log(J) F⁻ᵀ,    J = det(F).
#
# HDG formulation, Eq. (13): Find (L,P,u) on cells and û on faces s.t. for every cell K
#
#   (L, G)_K + (u, Div G)_K - <û, G n>_∂K = 0          ∀ G       (13b, L ≈ ∇u = F - I)
#   (P, Q)_K - (P(I + L), Q)_K = 0                      ∀ Q       (13c, P = Π_h ∂Ψ/∂F)
#   (P, ∇v)_K - <P̂ n, v>_∂K = (f, v)_K                  ∀ v       (13a, Equilibrium)
#
# and on the skeleton
#
#   Σ_K <P̂ n, v̂>_∂K = 0                                 ∀ v̂       (13d, Conservativity)
#
# with the numerical traction P̂ n = P n - τ (u - û), Eq. (13e). Note that P is the L²
# projection of ∂Ψ/∂F onto the discrete tensor space, so that the scheme corresponds to
# the stationary points of the discrete energy functional Eq. (5). For the stabilisation,
# we follow Sec. 3.3 and take τ = c/L_c with L_c = h, where c = 2μ + λ is the largest
# eigenvalue of the acoustic tensor C_IJKL N_J N_L of Eq. (15) in the undeformed state.
# Smaller values of τ (e.g τ = O(1), or Eq. (14) with τ = μ/h for λ ≫ μ) lead to a loss of
# coercivity of the discrete problem, and Newton's method does not converge.
# Dirichlet conditions are imposed strongly on û (instead of weakly as in Eq. (13d)).
#
# The cell unknowns (L,P,u) are eliminated patch-wise (here, one patch per cell), so the
# global systems only involve the face unknowns û. The problem is solved with the two
# strategies for combining Newton's method and static condensation:
#
#  1. Condense, then linearise: any `NonlinearSolver`. Newton on the face unknowns,
#     with local nonlinear solves for the cell unknowns at every evaluation.
#  2. Linearise, then condense: `CondensedNewtonSolver`. Newton on the full problem,
#     where the linearised systems are solved by static condensation.
#
# Both strategies solve the same discrete problem, so they converge to the same solution.
#
# Note on Gridap conventions:
#   - (∇u)ᵢⱼ = ∂ᵢuⱼ, so our L is the transpose of the reference's F - I, i.e F = I + Lᵀ.
#   - (∇⋅G)ⱼ = ∂ᵢGᵢⱼ and (n⋅G)ⱼ = nᵢGᵢⱼ, so that (∇u, G) = -(u, ∇⋅G) + <u, n⋅G>.
#   - P : ∇vᵀ = Pᵢⱼ ∂ⱼvᵢ and (P⋅n)ᵢ = Pᵢⱼ nⱼ.

using Test
using Gridap
using Gridap.Geometry, Gridap.FESpaces, Gridap.MultiField
using Gridap.CellData, Gridap.Algebra

# Material
const λ = 10.0
const μ = 1.0

F(L) = one(L) + L'
J(F) = det(F)
P(F) = μ*(F - inv(F)') + λ*log(J(F))*inv(F)'
P_L(L) = P(F(L))

# Manufactured solution
u_ex(x) = 0.1*x[1]*(1-x[1])*x[2]*(1-x[2])*VectorValue(1.0, 2.0) # Vanishes on ∂Ω
L_ex(x) = ∇(u_ex)(x)
P_ex(x) = P_L(L_ex(x))
f(x) = -(∇⋅(y -> P_ex(y)'))(x) # Div P = ∇⋅(Pᵀ)

function solve_hdg_hyperelasticity(n_cells,order)
  model = UnstructuredDiscreteModel(simplexify(CartesianDiscreteModel((0,1,0,1),(n_cells,n_cells))))
  D = num_cell_dims(model)
  Ω = Triangulation(ReferenceFE{D}, model)
  Γ = Triangulation(ReferenceFE{D-1}, model)

  ptopo = Geometry.PatchTopology(model)
  Ωp = Geometry.PatchTriangulation(model,ptopo)
  Γp = Geometry.PatchBoundaryTriangulation(model,ptopo)

  # FE spaces: L (gradient), P (stress) and u (displacement) on cells,
  # û (displacement trace) on faces. All of them of the same order, see Eq. (3).
  reffeL = ReferenceFE(lagrangian, TensorValue{D,D,Float64}, order; space=:P)
  reffeU = ReferenceFE(lagrangian, VectorValue{D,Float64}, order; space=:P)
  reffeM = ReferenceFE(lagrangian, VectorValue{D,Float64}, order; space=:P)

  L_test = TestFESpace(Ω, reffeL; conformity=:L2)
  U_test = TestFESpace(Ω, reffeU; conformity=:L2)
  M_test = TestFESpace(Γ, reffeM; conformity=:L2, dirichlet_tags="boundary")

  L_trial = TrialFESpace(L_test)
  P_trial = TrialFESpace(L_test)
  U_trial = TrialFESpace(U_test)
  M_trial = TrialFESpace(M_test, u_ex)

  # Block 1: eliminated (L,P,u), block 2: retained (û)
  mfs = MultiField.BlockMultiFieldStyle(2,(3,1))
  X = MultiFieldFESpace([L_trial, P_trial, U_trial, M_trial];style=mfs)
  Y = MultiFieldFESpace([L_test, L_test, U_test, M_test];style=mfs)

  degree = 2*order + 2
  dΩp = Measure(Ωp,degree)
  dΓp = Measure(Γp,degree)

  h = 1.0/n_cells
  τ = (2μ + λ)/h # HDG stabilisation, see header
  n = get_normal_vector(Γp)
  Π(u) = change_domain(u,Γp,DomainStyle(u))

  res((Lh,Ph,uh,ûh),(Gh,Qh,vh,v̂h)) =
    ∫( Lh⊙Gh + uh⋅(∇⋅Gh) + (Ph - P_L∘Lh)⊙Qh + Ph⊙(∇(vh)') - f⋅vh )dΩp -
    ∫( ûh⋅(n⋅Π(Gh)) )dΓp -
    ∫( (Π(Ph)⋅n - τ*(Π(uh) - ûh))⋅(Π(vh) - v̂h) )dΓp

  # Jacobian computed with AD
  op = NonlinearStaticCondensationOperator(ptopo,res,X,Y)

  # Strategy 1: Condense, then linearise
  nls = NewtonRaphsonSolver(LUSolver(),1.e-10,20)
  xh, _ = solve!(zero(X),nls,op)

  # Strategy 2: Linearise, then condense
  cns = CondensedNewtonSolver(LUSolver();tol=1.e-10,max_iters=20)
  xh_cns, _ = solve!(zero(X),cns,op)
  @test maximum(abs,get_free_dof_values(xh) - get_free_dof_values(xh_cns)) < 1.e-8

  Lh, Ph, uh, ûh = xh

  eu = uh - u_ex
  eL = Lh - L_ex
  l2_u = sqrt(sum(∫(eu⋅eu)*dΩp))
  l2_L = sqrt(sum(∫(eL⊙eL)*dΩp))

  return h, l2_u, l2_L
end

order = 1
results = map(n -> solve_hdg_hyperelasticity(n,order), (4,8,16))
hs = map(r -> r[1], results)
eus = map(r -> r[2], results)
eLs = map(r -> r[3], results)
rates_u = log.(eus[2:end] ./ eus[1:end-1]) ./ log.(hs[2:end] ./ hs[1:end-1])
rates_L = log.(eLs[2:end] ./ eLs[1:end-1]) ./ log.(hs[2:end] ./ hs[1:end-1])

@test rates_u[end] > order + 0.8 # Expected: order + 1
@test rates_L[end] > order - 0.2 # Expected: order, since L_c = h degrades the gradient (Sec. 3.3)

end # module
