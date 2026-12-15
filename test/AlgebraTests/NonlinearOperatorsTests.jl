module NonlinearOperatorsTests

using Test
using Gridap.Algebra
using Gridap.Algebra: NonlinearOperatorMock

op = NonlinearOperatorMock()

x = [1.0, 3.0]
b = [0.0,0.0]
A = [-1.0 0.0; 0.0 1.0]

test_nonlinear_operator(op,x,b,jac=A)

@test residual(op,x) ≈ b
@test jacobian(op,x) ≈ A
b1, A1 = residual_and_jacobian(op,x)
@test b1 ≈ b
@test A1 ≈ A

# Same operator, defined by functions
gop = GenericNonlinearOperator(
  (b,x) -> residual!(b,op,x),
  (A,x) -> jacobian!(A,op,x),
  x -> allocate_residual(op,x),
  x -> allocate_jacobian(op,x),
)
@test residual(gop,x) ≈ b
@test jacobian(gop,x) ≈ A
b1, A1 = residual_and_jacobian(gop,x)
@test b1 ≈ b
@test A1 ≈ A
test_nonlinear_solver(NewtonRaphsonSolver(LUSolver(),1.e-10,20),gop,[0.0,0.0],x)

# With a custom residual_and_jacobian!
ncalls = Ref(0)
gop2 = GenericNonlinearOperator(
  gop.residual!, gop.jacobian!, gop.allocate_residual, gop.allocate_jacobian,
  (b,A,x) -> (ncalls[] += 1; residual_and_jacobian!(b,A,op,x)),
)
b1, A1 = residual_and_jacobian(gop2,x)
@test b1 ≈ b
@test A1 ≈ A
@test ncalls[] == 1
test_nonlinear_solver(NLSolver(LUSolver();method=:newton),gop2,[0.0,0.0],x)
@test ncalls[] > 1

end # module
