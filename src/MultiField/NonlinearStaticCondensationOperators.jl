#
# Nonlinear static condensation operators
#
# We consider a nonlinear problem posed on a 2-block multifield space
#
#   X = X_e × X_r   (eliminated × retained)
#
# where the eliminated dofs are local to a single patch (e.g cell unknowns in HDG/HHO).
# The residual and its jacobian, assembled patch-wise, read
#
#   r = [r_e; r_r],      J = [J_ee J_er; J_re J_rr].
#
# Given the retained dofs x_r, the eliminated dofs are defined implicitly (patch by patch)
# as the solution of the local nonlinear problems
#
#   r_e(x_e(x_r), x_r) = 0,
#
# which we solve with any `NonlinearSolver`. This defines the condensed residual
#
#   R(x_r) := r_r(x_e(x_r), x_r),
#
# a nonlinear operator acting on the retained dofs only. By the implicit function theorem,
# its exact jacobian is the Schur complement
#
#   dR/dx_r = J_rr - J_re J_ee⁻¹ J_er.
#
# The condensed nonlinear problem R(x_r) = 0 is then solved with any `NonlinearSolver`.
# At convergence, both r_r = 0 and r_e = 0, i.e we have solved the full nonlinear problem.
#

"""
    struct NonlinearStaticCondensationOperator <: FEOperator

Nonlinear `FEOperator` on a 2-block multifield space `X = X_e × X_r`, where the
eliminated dofs (first block) are statically condensed onto the retained dofs
(second block) patch-by-patch.

Like the linear [`StaticCondensationOperator`](@ref), the operator is defined on the
full spaces and the condensation happens within `solve!`: The given nonlinear solver
acts on the retained dofs only, solving the condensed problem

    R(x_r) = r_r(x_e(x_r),x_r) = 0,    dR/dx_r = J_rr - J_re J_ee⁻¹ J_er

where, at every evaluation, the eliminated dofs `x_e(x_r)` are obtained by solving the
local problems `r_e(x_e,x_r) = 0` with `local_solver`. The eliminated dofs computed in
the last evaluation are used as initial guess for the local solves of the next one.

`residual(op,uh)` returns the full (uncondensed) residual `[r_e; r_r]`. The full
jacobian is never assembled.
"""
struct NonlinearStaticCondensationOperator <: FEOperator
  res :: Function
  jac :: Function
  trial :: FESpace
  test :: FESpace
  patch_assem :: Assembler
  assem :: Assembler
  local_solver :: NonlinearSolver
end

"""
    NonlinearStaticCondensationOperator(ptopo,res,jac,trial,test;local_solver=NLSolver(LUSolver();method=:newton,ftol=1.e-10,iterations=20))
    NonlinearStaticCondensationOperator(ptopo,res,trial,test;local_solver=NLSolver(LUSolver();method=:newton,ftol=1.e-10,iterations=20))

Creates a `NonlinearStaticCondensationOperator` from a residual `res(uh,vh)` and
jacobian `jac(uh,duh,vh)`, both defined on the full multifield spaces. If the jacobian
is not provided, it is computed using AD.

The trial and test spaces must have a `BlockMultiFieldStyle{2}`, with the
eliminated fields in the first block and the retained fields in the second block.

Keyword arguments:

- `local_solver`: `NonlinearSolver` used to solve the local problems at every evaluation
  of the condensed residual and jacobian.
  Since local problems are uncoupled, the local solver acts on all patches simultaneously
  (the jacobian of the local problems is block-diagonal).
  The default is Newton's method with an absolute tolerance on the max-norm of the local
  residual. Note that `NewtonRaphsonSolver` is not a good default, since it uses a relative
  tolerance w.r.t the initial residual: local problems are usually solved starting from an
  (almost) converged state, for which a relative tolerance cannot be reached.
"""
function NonlinearStaticCondensationOperator(
  ptopo,
  res :: Function,
  jac :: Function,
  trial :: FESpace,
  test :: FESpace;
  local_solver = NLSolver(LUSolver();method=:newton,ftol=1.e-10,iterations=20)
)
  @assert !isa(test,TrialFESpace) """\n
    It is not allowed to build a FEOperator with a test space of type TrialFESpace.
  """
  @check isa(MultiFieldStyle(trial),BlockMultiFieldStyle{2})
  @check isa(MultiFieldStyle(test),BlockMultiFieldStyle{2})
  eliminated_trial, retained_trial = blocks(trial)
  eliminated_test, retained_test = blocks(test)

  n_elim = num_fields(eliminated_trial)
  n_ret = num_fields(retained_trial)
  @assert isa(MultiFieldStyle(trial),BlockMultiFieldStyle{2,(n_elim,n_ret)})
  @assert isa(MultiFieldStyle(test),BlockMultiFieldStyle{2,(n_elim,n_ret)})
  @assert all(V -> num_dirichlet_dofs(V) == 0, eliminated_trial) """\n
    The eliminated (first block) space cannot have Dirichlet dofs.
  """

  patch_assem = FESpaces.PatchAssembler(ptopo,trial,test)

  # Block assembler with one block per block of fields (eliminated, retained), since
  # the patch assembler already merges the fields within each block.
  R = (2,(1,1),(1,2))
  assem = BlockSparseMatrixAssembler{R,R}(SparseMatrixAssembler(trial,test).block_assemblers)

  return NonlinearStaticCondensationOperator(
    res,jac,trial,test,patch_assem,assem,local_solver
  )
end

function NonlinearStaticCondensationOperator(
  ptopo, res::Function, trial::FESpace, test::FESpace; kwargs...
)
  jac(u,du,dv) = jacobian(x -> res(x,dv),u)
  NonlinearStaticCondensationOperator(ptopo,res,jac,trial,test;kwargs...)
end

FESpaces.get_trial(op::NonlinearStaticCondensationOperator) = op.trial
FESpaces.get_test(op::NonlinearStaticCondensationOperator) = op.test

# Solve

function Algebra.solve!(uh,solver::NonlinearFESolver,op::NonlinearStaticCondensationOperator,::Nothing)
  solve!(uh,solver,op,(nothing,nothing))
end

function Algebra.solve!(uh,solver::NonlinearFESolver,op::NonlinearStaticCondensationOperator,cache)
  nls_cache, local_cache = cache
  x = get_free_dof_values(uh)
  x_e, x_r = blocks(x)
  elim, ret = op.assem.block_assemblers[1,1], op.assem.block_assemblers[2,2]

  # Sets the block x_i of x to y, returns the full state
  function state!(x_i,y)
    (x_i !== y) && copy!(x_i,y)
    return FEFunction(op.trial,x)
  end

  # Local problems: x_e ↦ r_e(x_e,x_r), with (block-diagonal) jacobian J_ee
  local_op = GenericNonlinearOperator(
    (b,y) -> assemble_vector!(b,elim,_residual_data(op,state!(x_e,y),1)),
    (A,y) -> assemble_matrix!(A,elim,_local_jacobian_data(op,state!(x_e,y))),
    y -> allocate_vector(elim,_residual_data(op,state!(x_e,y),1)),
    y -> allocate_matrix(elim,_local_jacobian_data(op,state!(x_e,y))),
  )

  # Sets x_r = y and x_e = x_e(x_r), returns the full state
  function local_solve!(y)
    state!(x_r,y)
    local_cache = solve!(x_e,op.local_solver,local_op,local_cache)
    return FEFunction(op.trial,x)
  end

  # Condensed problem: x_r ↦ r_r(x_e(x_r),x_r), with jacobian J_rr - J_re J_ee⁻¹ J_er.
  # Allocation only needs the sparsity pattern, so no local solves are performed.
  # Computing residual and jacobian together requires a single local solve and a
  # single integration. It assembles r_r - J_re J_ee⁻¹ r_e, which is r_r since r_e = 0
  # (up to the tolerance of the local solver).
  function condensed_residual_and_jacobian!(b,A,y)
    assemble_matrix_and_vector!(A,b,ret,_condensed_data(op,local_solve!(y)))
    return b, A
  end
  condensed_op = GenericNonlinearOperator(
    (b,y) -> assemble_vector!(b,ret,_residual_data(op,local_solve!(y),2)),
    (A,y) -> assemble_matrix!(A,ret,_condensed_jacobian_data(op,local_solve!(y))),
    y -> allocate_vector(ret,_residual_data(op,state!(x_r,y),2)),
    y -> allocate_matrix(ret,_condensed_jacobian_data(op,state!(x_r,y))),
    condensed_residual_and_jacobian!,
  )

  nls_cache = solve!(x_r,solver.nls,condensed_op,nls_cache)
  xh = local_solve!(x_r)
  return xh, (nls_cache,local_cache)
end

# Full (uncondensed) residual [r_e; r_r]

function Algebra.allocate_residual(op::NonlinearStaticCondensationOperator,uh)
  zero_free_values(op.test)
end

function Algebra.residual!(b::AbstractVector,op::NonlinearStaticCondensationOperator,uh)
  assemble_vector!(b,op.assem,_residual_data(op,uh))
  return b
end

# Assembly data, from the patch-wise residual and jacobian at the full state uh

_patch_rows(op::NonlinearStaticCondensationOperator,i) = op.patch_assem.strategy.array.array[i,i].patch_rows
_patch_cols(op::NonlinearStaticCondensationOperator,i) = op.patch_assem.strategy.array.array[i,i].patch_cols

function _patch_residual(op::NonlinearStaticCondensationOperator,uh)
  v = get_fe_basis(op.test)
  vecdata = FESpaces.collect_patch_cell_vector(op.patch_assem,op.test,op.res(uh,v))
  return assemble_vector(op.patch_assem,vecdata)
end

# [r_e; r_r]
function _residual_data(op::NonlinearStaticCondensationOperator,uh)
  patch_rows = lazy_map(BlockMap(2,[1,2]),_patch_rows(op,1),_patch_rows(op,2))
  return ([_patch_residual(op,uh),],[patch_rows,])
end

# r_e (i = 1) or r_r (i = 2)
function _residual_data(op::NonlinearStaticCondensationOperator,uh,i)
  patch_r_i = lazy_map(vec -> get_array(vec)[i],_patch_residual(op,uh))
  return ([patch_r_i,],[_patch_rows(op,i),])
end

# J_ee
function _local_jacobian_data(op::NonlinearStaticCondensationOperator,uh)
  du = get_trial_fe_basis(op.trial)
  v = get_fe_basis(op.test)
  matdata = FESpaces.collect_patch_cell_matrix(op.patch_assem,op.trial,op.test,op.jac(uh,du,v))
  patch_mats = assemble_matrix(op.patch_assem,matdata)
  patch_J_ee = lazy_map(mat -> get_array(mat)[1,1],patch_mats)
  return ([patch_J_ee,],[_patch_rows(op,1),],[_patch_cols(op,1),])
end

# Patch-wise tuples (J_rr - J_re J_ee⁻¹ J_er, r_r - J_re J_ee⁻¹ r_e)
function _patch_condensation(op::NonlinearStaticCondensationOperator,uh)
  du = get_trial_fe_basis(op.trial)
  v = get_fe_basis(op.test)
  data = FESpaces.collect_patch_cell_matrix_and_vector(
    op.patch_assem,op.trial,op.test,op.jac(uh,du,v),op.res(uh,v)
  )
  patch_matvecs = assemble_matrix_and_vector(op.patch_assem,data)
  return lazy_map(StaticCondensationMap(),patch_matvecs)
end

# J_rr - J_re J_ee⁻¹ J_er
function _condensed_jacobian_data(op::NonlinearStaticCondensationOperator,uh)
  patch_S = lazy_map(first,_patch_condensation(op,uh))
  return ([patch_S,],[_patch_rows(op,2),],[_patch_cols(op,2),])
end

# J_rr - J_re J_ee⁻¹ J_er and r_r - J_re J_ee⁻¹ r_e
function _condensed_data(op::NonlinearStaticCondensationOperator,uh)
  matvecdata = ([_patch_condensation(op,uh),],[_patch_rows(op,2),],[_patch_cols(op,2),])
  return (matvecdata, ([],[],[]), ([],[]))
end
