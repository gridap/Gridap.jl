"""

$(public_names_in_md(@__MODULE__))
"""
module MultiField

using DocStringExtensions
using Gridap.Helpers
using Gridap.Algebra
using Gridap.Arrays
using Gridap.FESpaces
using Gridap.Geometry
using Gridap.TensorValues
using Gridap.CellData
using Gridap.Fields

using Gridap.Fields: ArrayBlock, MatrixBlock, VectorBlock
using Gridap.FESpaces: FEBasis, TestBasis, TrialBasis, get_cell_dof_values
using Gridap.FESpaces: SingleFieldFEBasis, TestBasis, TrialBasis
using Gridap.FESpaces: get_rows, get_cols, get_assembly_strategy
using Gridap.CellData: CellFieldAt
using Gridap.CellData: SkeletonCellFieldPair

using SparseMatricesCSR: SparseMatrixCSR

import Gridap.Fields: gradient, DIV, ∇∇

using FillArrays
using SparseArrays
using LinearAlgebra
import ForwardDiff
using BlockArrays

export num_fields
export compute_field_offsets
export restrict_to_field
export MultiFieldCellField
export MultiFieldFESpace
export MultiFieldFEFunction
export MultiFieldFEBasis
export MultiFieldStyle
export ConsecutiveMultiFieldStyle
export BlockMultiFieldStyle

export StaticCondensationOperator
export NonlinearStaticCondensationOperator
export CondensedNewtonSolver

include("MultiFieldCellFields.jl")

include("MultiFieldFESpaces.jl")

include("MultiFieldFEFunctions.jl")

include("BlockSparseMatrixAssemblers.jl")

include("PatchAssemblers.jl")

include("StaticCondensationOperators.jl")

include("NonlinearStaticCondensationOperators.jl")

include("MultiFieldAutodiff.jl")

end # module
