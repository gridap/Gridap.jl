module FESpacesWithLinearConstraintsTests

using Gridap.Algebra
using Gridap.Arrays
using Gridap.Fields
using Gridap.Geometry
using Gridap.FESpaces
using Test
using LinearAlgebra
using Gridap.CellData
using Gridap.ReferenceFEs

domain = (0,1,0,1)
partition = (2,2)
model = CartesianDiscreteModel(domain,partition)

labels = get_face_labeling(model)
add_tag_from_tags!(labels,"dirichlet",[1,2,5])
add_tag_from_tags!(labels,"neumann",[6,7,8])

Ω = Triangulation(model)
Γ = BoundaryTriangulation(model,tags="neumann")
Λ = SkeletonTriangulation(model)
dΩ = Measure(Ω,2)
dΓ = Measure(Γ,2)
dΛ = Measure(Λ,2)

V = FESpace(
  model,ReferenceFE(lagrangian,Float64,1), conformity=:H1, dirichlet_tags="dirichlet")
test_single_field_fe_space(V)

fdof_to_val = collect(Float64,1:num_free_dofs(V))
ddof_to_val = -collect(Float64,1:num_dirichlet_dofs(V))
vh = FEFunction(V,fdof_to_val,ddof_to_val)

sDOF_to_dof = [1,5,-2]
sDOF_to_dofs = Table([[-1,4],[4,6],[-1,-3]])
sDOF_to_coeffs = Table([[0.5,0.5],[0.5,0.5],[0.5,0.5]])

Vc = FESpaceWithLinearConstraints(
  sDOF_to_dof,
  sDOF_to_dofs,
  sDOF_to_coeffs,
  V)

test_single_field_fe_space(Vc)
@test has_constraints(Vc)

@test isa(get_cell_constraints(Vc,Λ)[1],ArrayBlock)

@test Vc.n_fdofs == 6
@test Vc.n_fmdofs == 4

fmdof_to_val = collect(Float64,1:num_free_dofs(Vc))
dmdof_to_val = -collect(Float64,1:num_dirichlet_dofs(Vc))
vch = FEFunction(Vc,fmdof_to_val,dmdof_to_val)
r = [[-1.0, -1.5, 1.0, 1.0], [-1.5, -2.0, 1.0, 2.0], [1.0, 1.0, 3.0, 3.5], [1.0, 2.0, 3.5, 4.0]]
@test get_cell_dof_values(vch) ≈ r

v(x) = sin(4*x[1]+0.4)*cos(5*x[2]+0.7)
vch = interpolate(v,Vc)


#using Gridap.Visualization
#writevtk(Ω,"trian",nsubcells=10,cellfields=["vh"=>vh,"vch"=>vch])

u(x) = x[1] + 2*x[2]
f(x) = -Δ(u)(x)
Uc = TrialFESpace(Vc,u)
@test has_constraints(Uc)
uch = interpolate(u,Uc)

n_Γ = get_normal_vector(Γ)

a(u,v) = ∫( ∇(v)⋅∇(u) )*dΩ + ∫( jump(u)*jump(v) )*dΛ
l(v) = ∫( v*f )*dΩ + ∫( v*(n_Γ⋅∇(u)) )*dΓ

op = AffineFEOperator(a,l,Uc,Vc)
uch = solve(op)

#using Gridap.Visualization
#writevtk(trian,"trian",nsubcells=10,cellfields=["uch"=>uch])

e = u - uch

e_l2 = sqrt(sum(∫( e*e )*dΩ))
e_h1 = sqrt(sum(∫( e*e + ∇(e)⋅∇(e) )*dΩ))

tol = 1.e-9
@test e_l2 < tol
@test e_h1 < tol

V2 = FESpace(
  model,ReferenceFE(lagrangian,Float64,1), conformity=:H1, dirichlet_tags="dirichlet", vector_type=ComplexF64)

Vc2 = FESpaceWithLinearConstraints(
  sDOF_to_dof,
  sDOF_to_dofs,
  sDOF_to_coeffs,
  V2)

@test get_dof_value_type(Vc2) <: ComplexF64

@testset "Empty triangulation" begin
  Ω_empty = Triangulation(model, Int[])
  dΩ_empty = Measure(Ω_empty, 2)

  # Issue #1319: empty portion constraint queries
  cell_isconstrained = get_cell_isconstrained(Vc, Ω_empty)
  @test isempty(cell_isconstrained)

  # Weak forms on the empty triangulation
  a_empty(u, v) = ∫( u * v ) * dΩ_empty
  l_empty(v) = ∫( v ) * dΩ_empty

  # Matrix assembly (exercises ConstrainColsMap, ConstrainRowsMap, and Array * Array return_value)
  A = assemble_matrix(a_empty, Uc, Vc)
  @test size(A) == (num_free_dofs(Vc), num_free_dofs(Uc))
  @test iszero(A)

  # Vector assembly (exercises ConstrainRowsMap vector return_value)
  b = assemble_vector(l_empty, Vc)
  @test length(b) == num_free_dofs(Vc)
  @test iszero(b)

  # Combined matrix & vector assembly (exercises the (mat, vec) Tuple overloads for Codecov)
  op = AffineFEOperator(a_empty, l_empty, Uc, Vc)
  A_op = get_matrix(op)
  b_op = get_vector(op)
  @test size(A_op) == (num_free_dofs(Vc), num_free_dofs(Uc))
  @test iszero(A_op)
  @test length(b_op) == num_free_dofs(Vc)
  @test iszero(b_op)
end




end # module
