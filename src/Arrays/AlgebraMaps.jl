
# Make Base.:* behave like a Map

return_value(::typeof(*),a::Number,b::AbstractArray{<:Number}) = a*b

function return_cache(::typeof(*),a::Number,b::AbstractArray{<:Number})
  T = typeof(a*testitem(b))
  N = ndims(b)
  CachedArray(T,N)
end

function evaluate!(cache,::typeof(*),a::Number,b::AbstractArray{<:Number})
  setsize!(cache,size(b))
  c = cache.array
  mul!(c,b,a)
  return c
end

return_value(::typeof(*),a::AbstractArray{<:Number},b::Number) = a*b
return_cache(::typeof(*),a::AbstractArray{<:Number},b::Number) = return_cache(*,b,a)
evaluate!(cache,::typeof(*),a::AbstractArray{<:Number},b::Number) = evaluate!(cache,*,b,a)

function return_cache(::typeof(*),a::AbstractArray{<:Number},b::AbstractArray{<:Number})
  T = typeof(testitem(a)*testitem(b))
  N = ifelse(isa(b,AbstractVector),1,2)
  CachedArray(T,N)
end

function evaluate!(cache,::typeof(*),a::AbstractArray{<:Number},b::AbstractArray{<:Number})
  setsize_op!(*,cache,a,b)
  c = cache.array
  mul!(c,a,b)
  return c
end

function return_cache(::typeof(*), a::Diagonal{<:Number}, b::Diagonal{<:Number})
  T = typeof(testitem(a)*testitem(b))
  Diagonal{T}(undef,0)
end

function evaluate!(cache,::typeof(*), a::Diagonal{<:Number}, b::Diagonal{<:Number})
  setsize_op!(*,cache,a,b)
  mul!(cache,a,b)
  return cache
end

function return_value(::typeof(*),a::ArrayBlock{A,2},b::ArrayBlock{B,1}) where {A,B}
  ri = return_value(*,testvalue(A),testvalue(B))
  array = Vector{typeof(ri)}(undef,size(a.array,1))
  touched = fill(false,size(a.array,1))
  ArrayBlock(array,touched)
end

function return_cache(::typeof(*),a::ArrayBlock,b::ArrayBlock)
  c1 = CachedArray(a*b)
  c2 = return_cache(unwrap_cached_array,c1)
  return c1, c2
end

function evaluate!(cache,::typeof(*),a::ArrayBlock,b::ArrayBlock)
  c1, c2 = cache
  setsize_op!(*,c1,a,b)
  c = evaluate!(c2,unwrap_cached_array,c1)
  mul!(c,a,b)
  c
end

# MulAddMap: Cached version of `mul!(d,a,b,α,β)`

"""
    struct MulAddMap{T} <: Map
      α::T
      β::T
    end

Map for the operation `a,b,c -> LinearAlgepra.mul!(copy(c),a,b,α,β)`
"""
struct MulAddMap{T} <: Map
  α::T
  β::T
end

function return_cache(k::MulAddMap,a,b,c)
  d = a*b+c
  CachedArray(d)
end

function evaluate!(cache,k::MulAddMap,a,b,c)
  setsize!(cache,size(c))
  d = cache.array
  copyto!(d,c)
  iszero(k.α) && isone(k.β) && return d
  mul!(d,a,b,k.α,k.β)
  d
end

function return_value(k::MulAddMap,a::ArrayBlock,b::ArrayBlock,c::ArrayBlock)
  x = return_value(*,a,b)
  return_value(+,x,c)
end

function return_cache(k::MulAddMap,a::ArrayBlock,b::ArrayBlock,c::ArrayBlock)
  c1 = CachedArray(a*b+c)
  c2 = return_cache(unwrap_cached_array,c1)
  (c1,c2)
end

function evaluate!(cache,k::MulAddMap,a::ArrayBlock,b::ArrayBlock,c::ArrayBlock)
  c1,c2 = cache
  setsize_op!(copy,c1,c)
  setsize_op!(*,c1,a,b)
  d = evaluate!(c2,unwrap_cached_array,c1)
  copyto!(d,c)
  iszero(k.α) && isone(k.β) && return d
  mul!(d,a,b,k.α,k.β)
  d
end

# Assembly Maps: AddEntriesMap and TouchEntriesMap

"""
    struct AddEntriesMap{F} <: Map

[`Map`](@ref) for [`add_entries!`](@ref) where `F` is the combine function.
"""
struct AddEntriesMap{F} <: Map
  combine::F
end

function evaluate!(cache,k::AddEntriesMap,A,v,i,j)
  add_entries!(k.combine,A,v,i,j)
end

function evaluate!(cache,k::AddEntriesMap,A,v,i)
  add_entries!(k.combine,A,v,i)
end

"""
    struct TouchEntriesMap <: Map

Dummy [`AddEntriesMap`](@ref) used to keep track of sparsity patterns in symbolic
assemblies, see the symbolic methods of [`SparseMatrixAssembler`](@ref Gridap.FESpaces.SparseMatrixAssembler).
"""
struct TouchEntriesMap <: Map end

function evaluate!(cache,k::TouchEntriesMap,A,v,i,j)
  add_entries!(+,A,nothing,i,j)
end

function evaluate!(cache,k::TouchEntriesMap,A,v,i)
  add_entries!(+,A,nothing,i)
end

for T in (:AddEntriesMap,:TouchEntriesMap)
  @eval begin

    function return_cache(k::$T,A,v::MatrixBlock,I::VectorBlock,J::VectorBlock)
      qs = findall(v.touched)
      i, j = Tuple(first(qs))
      cij = return_cache(k,A,v.array[i,j],I.array[i],J.array[j])
      ni,nj = size(v.touched)
      cache = Matrix{typeof(cij)}(undef,ni,nj)
      for j in 1:nj
        for i in 1:ni
          if v.touched[i,j]
            cache[i,j] = return_cache(k,A,v.array[i,j],I.array[i],J.array[j])
          end
        end
      end
      cache
    end

    function evaluate!(cache, k::$T,A,v::MatrixBlock,I::VectorBlock,J::VectorBlock)
      ni,nj = size(v.touched)
      for j in 1:nj
        for i in 1:ni
          if v.touched[i,j]
            evaluate!(cache[i,j],k,A,v.array[i,j],I.array[i],J.array[j])
          end
        end
      end
    end

    function return_cache(k::$T,A,v::VectorBlock,I::VectorBlock)
      qs = findall(v.touched)
      i = first(qs)
      ci = return_cache(k,A,v.array[i],I.array[i])
      ni = length(v.touched)
      cache = Vector{typeof(ci)}(undef,ni)
      for i in 1:ni
        if v.touched[i]
          cache[i] = return_cache(k,A,v.array[i],I.array[i])
        end
      end
      cache
    end

    function evaluate!(cache, k::$T,A,v::VectorBlock,I::VectorBlock)
      ni = length(v.touched)
      for i in 1:ni
        if v.touched[i]
          evaluate!(cache[i],k,A,v.array[i],I.array[i])
        end
      end
    end
  end

  for MT in (:MatrixBlock,:MatrixBlockView)
    Aij = (MT == :MatrixBlock) ? :(A.array[i,j]) : :(A[i,j])
    @eval begin

      function return_cache(k::$T,A::$MT,v::MatrixBlock,I::VectorBlock,J::VectorBlock)
        qs = findall(v.touched)
        i, j = Tuple(first(qs))
        cij = return_cache(k,$Aij,v.array[i,j],I.array[i],J.array[j])
        ni,nj = size(v.touched)
        cache = Matrix{typeof(cij)}(undef,ni,nj)
        for j in 1:nj
          for i in 1:ni
            if v.touched[i,j]
              cache[i,j] = return_cache(k,$Aij,v.array[i,j],I.array[i],J.array[j])
            end
          end
        end
        cache
      end

      function evaluate!(cache,k::$T,A::$MT,v::MatrixBlock,I::VectorBlock,J::VectorBlock)
        ni,nj = size(v.touched)
        for j in 1:nj
          for i in 1:ni
            if v.touched[i,j]
              evaluate!(cache[i,j],k,$Aij,v.array[i,j],I.array[i],J.array[j])
            end
          end
        end
      end

    end # @eval
  end # for MT

  for VT in (:VectorBlock,:VectorBlockView)
    Ai = (VT == :VectorBlock) ? :(A.array[i]) : :(A[i])
    @eval begin

      function return_cache(k::$T,A::$VT,v::VectorBlock,I::VectorBlock)
        qs = findall(v.touched)
        i = first(qs)
        ci = return_cache(k,$Ai,v.array[i],I.array[i])
        ni = length(v.touched)
        cache = Vector{typeof(ci)}(undef,ni)
        for i in 1:ni
          if v.touched[i]
            cache[i] = return_cache(k,$Ai,v.array[i],I.array[i])
          end
        end
        cache
      end

      function evaluate!(cache, k::$T,A::$VT,v::VectorBlock,I::VectorBlock)
        ni = length(v.touched)
        for i in 1:ni
          if v.touched[i]
            evaluate!(cache[i],k,$Ai,v.array[i],I.array[i])
          end
        end
      end

    end # @eval
  end # for VT
end # end for T

###########################################################################################
# Local solver maps

"""
    LocalSolveMap(; factorize! = lu!, pivot = RowMaximum())

A map for solving local linear systems `A x = B`, relying on a factorization method:
`x = ldiv!(factorize!(A,pivot),B)`.

- Given a matrix `A` and an array `B`, returns the array `x`.
- Given a block matrix `A` and a block array `B` (test blocks x input blocks, or a block
  vector), the blocks are solved together as a single system, which has to be square. Returns
  the solution as a block array (trial blocks x input blocks, or a block vector).
"""
struct LocalSolveMap{A,B} <: Map
  factorize! :: A
  pivot :: B
end

LocalSolveMap(; factorize! = lu!, pivot = RowMaximum()) = LocalSolveMap(factorize!, pivot)

Arrays.return_value(k::LocalSolveMap, matvec::Tuple) = return_value(k,matvec[1],matvec[2])
Arrays.return_cache(k::LocalSolveMap, matvec::Tuple) = return_cache(k,matvec[1],matvec[2])
Arrays.evaluate!(cache, k::LocalSolveMap, matvec::Tuple) = evaluate!(cache,k,matvec[1],matvec[2])

Arrays.return_value(k::LocalSolveMap, mat, vec) = similar(vec)

function Arrays.return_cache(k::LocalSolveMap, mat, vec)
  CachedArray(copy(mat)), CachedArray(copy(vec))
end

function Arrays.evaluate!(cache,k::LocalSolveMap, mat, vec)
  cmat, cvec = cache

  setsize!(cmat, size(mat))
  copy!(cmat.array, mat)
  f = k.factorize!(cmat.array,k.pivot;check=false)
  @check issuccess(f) "Factorization failed"

  setsize!(cvec, size(vec))
  ldiv!(cvec.array,f,vec)

  return cvec.array
end

# Block systems: a single stage with all the blocks, and all the trial blocks as output
# (see `LocalStagedSolveMap`)

function Arrays.return_value(k::LocalSolveMap, lhs::MatrixBlock, rhs::Union{MatrixBlock,VectorBlock})
  evaluate!(return_cache(k,lhs,rhs),k,lhs,rhs)
end

function Arrays.return_cache(k::LocalSolveMap, lhs::MatrixBlock, rhs::Union{MatrixBlock,VectorBlock})
  rows, cols = axes(lhs.array)
  return_cache(LocalStagedSolveMap(((rows,cols),),cols,k.factorize!,k.pivot),lhs,rhs)
end

function Arrays.evaluate!(cache, k::LocalSolveMap, lhs::MatrixBlock, rhs::Union{MatrixBlock,VectorBlock})
  rows, cols = axes(lhs.array)
  evaluate!(cache,LocalStagedSolveMap(((rows,cols),),cols,k.factorize!,k.pivot),lhs,rhs)
end

###########################################################################################

"""
    LocalPenaltySolveMap(; factorize! = lu!, pivot = RowMaximum())

A map for solving local constrained linear systems, relying on a factorization method.

Given a left-hand-side 2x2 block matrix `mat` and a 2x2 block array (or a block vector of
length 2) of right-hand sides, returns the primal solution as a 1 x 2 block array (or a
block vector of length 1): the multiplier is not computed.

Each system is given by `A*[x_i; λ_i] = b_i`, where `A = [App, Aλp; Apλ, 0]` is the
augmented matrix, and `b_i = [Bp; Bλ]` is the right-hand side vector. The solution is
computed using a penalty method, as `x_i = ldiv!(factorize!(C,pivot),d_i)` with
`C = App + μT * Apλ * Aλp` and `d_i = Bp + μT * Apλ * Bλ`, where `μT` is a penalty parameter.
The penalty parameter μT is heuristically chosen as `μT = norm(App)/norm(Apλ*Aλp)`.

"""
struct LocalPenaltySolveMap{A,B} <: Map
  factorize! :: A
  pivot :: B
end

LocalPenaltySolveMap(; factorize! = lu!, pivot = RowMaximum()) = LocalPenaltySolveMap(factorize!, pivot)

Arrays.return_cache(k::LocalPenaltySolveMap, mats::Tuple) = return_cache(k, mats...)
Arrays.evaluate!(cache, k::LocalPenaltySolveMap, mats::Tuple) = evaluate!(cache, k, mats...)

# The solution blocks: the primal block, for each input block
function Arrays.return_cache(k::LocalPenaltySolveMap, lhs::MatrixBlock, rhs::ArrayBlock{A,N}) where {A,N}
  osize = (1, Base.tail(size(rhs))...)
  return ArrayBlock(Array{A,N}(undef, osize), fill(true, osize))
end

function Arrays.evaluate!(cache, k::LocalPenaltySolveMap, lhs, rhs::VectorBlock)
  @check size(lhs) == (2,2)
  @check size(rhs) == (2,)

  App, Aλp, Apλ, _ = get_array(lhs)
  Bp, Bλ = get_array(rhs)

  # μT = norm(App)/norm(Apλ*Aλp) is a heuristic choice for the penalty parameter
  if isone(size(Apλ,2))
    μT = tr(App)/norm(Apλ)^2 # Single constraint
  else
    μT = tr(App)/norm(Apλ*Aλp) # Multiple constraints
  end

  # App = App + μT * Apλ * Aλp
  mul!(App, Apλ, Aλp, μT, 1)

  # Bp = Bp + μT * Apλ * Bλ
  mul!(Bp, Apλ, Bλ, μT, 1)

  Ainv = k.factorize!(App,k.pivot;check=false)
  @check issuccess(Ainv) "Factorization failed"

  cache.array[1] = ldiv!(Ainv,Bp)
  return cache
end

function Arrays.evaluate!(cache, k::LocalPenaltySolveMap, lhs, rhs)
  @check size(lhs) == (2,2)
  @check size(rhs) == (2,2)

  App, Aλp, Apλ, _ = get_array(lhs)
  BpΩ, BλΩ, BpΓ, _ = get_array(rhs)

  # μT = norm(App)/norm(Apλ*Aλp) is a heuristic choice for the penalty parameter
  if isone(size(Apλ,2))
    μT = tr(App)/norm(Apλ)^2 # Single constraint
  else
    μT = tr(App)/norm(Apλ*Aλp) # Multiple constraints
  end

  # App = App + μT * Apλ * Aλp
  mul!(App, Apλ, Aλp, μT, 1)

  # BpΩ = BpΩ + μT * Apλ * BλΩ
  mul!(BpΩ, Apλ, BλΩ, μT, 1)

  Ainv = k.factorize!(App,k.pivot;check=false)
  @check issuccess(Ainv) "Factorization failed"

  cache.array[1,1] = ldiv!(Ainv,BpΩ)
  cache.array[1,2] = ldiv!(Ainv,BpΓ)
  return cache
end


"""
    LocalConstrainedSolveMap(; factorize! = lu!)

A map for solving local linear systems given as block arrays, with or without constraints.

Constrained case: given a 2x2 block matrix `lhs = [App Apλ; Aλp 0]` and a 2xN block array
`rhs`, whose columns are `[Bp_j; Bλ_j]`, computes the primal solutions `x_j` of

    [App Apλ; Aλp 0] * [x_j; λ_j] = [Bp_j; Bλ_j]

The multipliers `λ_j` are discarded. Blocks `Bλ_j` that are not touched are taken as zero.

Unconstrained case: given a 1x1 block matrix `lhs = [App]` and a 1xN block array `rhs`,
computes the solutions of `App * x_j = Bp_j`.

The primal solutions `x_j` are returned as a 1xN block array. If `rhs` is a block vector (a
single right-hand side), a block vector of length 1 is returned.

Unlike `LocalPenaltySolveMap`, the saddle-point system is solved exactly and
any number `N` of right-hand-side blocks is supported, each with its own constraint data.
"""
struct LocalConstrainedSolveMap{A} <: Map
  factorize! :: A
end

LocalConstrainedSolveMap(; factorize! = lu!) = LocalConstrainedSolveMap(factorize!)

Arrays.return_cache(k::LocalConstrainedSolveMap, mats::Tuple) = return_cache(k, mats...)
Arrays.evaluate!(cache, k::LocalConstrainedSolveMap, mats::Tuple) = evaluate!(cache, k, mats...)

function Arrays.return_cache(k::LocalConstrainedSolveMap, lhs::MatrixBlock, rhs::ArrayBlock{A,N}) where {A,N}
  osize = (1, Base.tail(size(rhs))...)
  return ArrayBlock(Array{A,N}(undef, osize), fill(true, osize))
end

function Arrays.evaluate!(cache, k::LocalConstrainedSolveMap, lhs::MatrixBlock, rhs::VectorBlock)
  @check size(rhs,1) == size(lhs,1)
  F, np = _factorize_constrained_system(k, lhs)
  B = isone(size(rhs,1)) ? rhs.array[1] : vcat(rhs.array[1], rhs.array[2])
  cache.array[1] = (F \ B)[1:np]
  return cache
end

function Arrays.evaluate!(cache, k::LocalConstrainedSolveMap, lhs::MatrixBlock, rhs::MatrixBlock)
  @check size(rhs,1) == size(lhs,1)
  F, np = _factorize_constrained_system(k, lhs)
  nλ = size(F,1) - np
  constrained = (size(rhs,1) == 2)
  for j in axes(rhs.array,2)
    Bp = rhs.array[1,j]
    if constrained
      Bλ = rhs.touched[2,j] ? rhs.array[2,j] : zeros(eltype(Bp), nλ, size(Bp,2))
      B = vcat(Bp, Bλ)
    else
      B = Bp
    end
    x = F \ B
    cache.array[1,j] = x[1:np,:]
  end
  return cache
end

function _factorize_constrained_system(k::LocalConstrainedSolveMap, lhs::MatrixBlock)
  @check size(lhs) == (2,2) || size(lhs) == (1,1)
  App = lhs.array[1,1]
  np = size(App,1)
  if size(lhs) == (1,1)
    return k.factorize!(copy(App)), np
  end
  Aλp, Apλ = lhs.array[2,1], lhs.array[1,2]
  nλ = size(Aλp,1)
  K = [App Apλ; Aλp zeros(eltype(App), nλ, nλ)]
  return k.factorize!(K), np
end

"""
    LocalStagedSolveMap(stages; output = last trial block, factorize! = lu!, pivot = RowMaximum())

A map that solves a block system `A x = B` stage by stage, by block forward substitution.

`stages` is a list of `(rows, cols)` pairs, the test and trial blocks of each stage. The
blocks of a stage are solved together, as a single system which has to be square:

    x[cols] = A[rows,cols] \\ ( B[rows,:] - Σ_l A[rows,l] * x[l] ),   with l the trial blocks already solved

`output` is the trial block, or tuple of trial blocks, to return. The result is a block array
(output blocks x input blocks, or a block vector if `B` is one), reused between evaluations.

E.g. `LocalStagedSolveMap((((1,),(1,)), ((2,3),(2,3))); output = 2)`: block 1 is solved
first; blocks 2 and 3 are then solved together, using block 1. Only block 2 is returned.
"""
struct LocalStagedSolveMap{S,O,A,B} <: Map
  stages :: S
  output :: O
  factorize! :: A
  pivot :: B
end

function LocalStagedSolveMap(
  stages; output = last(last(last(stages))), factorize! = lu!, pivot = RowMaximum()
)
  _stages = [(collect(Int,rows), collect(Int,cols)) for (rows,cols) in stages]
  _output = Tuple(output)
  solved = reduce(vcat, map(last, _stages))
  @check allunique(reduce(vcat, map(first, _stages))) "A test block can only be used in one stage"
  @check allunique(solved) "A trial block can only be solved in one stage"
  @check all(in(solved), _output) "The output blocks have to be solved in some stage"
  LocalStagedSolveMap(_stages, _output, factorize!, pivot)
end

Arrays.return_cache(k::LocalStagedSolveMap, matvec::Tuple) = return_cache(k, matvec...)
Arrays.evaluate!(cache, k::LocalStagedSolveMap, matvec::Tuple) = evaluate!(cache, k, matvec...)

# Cache: sizes of the test and trial blocks, which trial blocks are solved, the matrix and
# right-hand side of a stage, the solution blocks (trial blocks x input blocks) and the
# output blocks. A block vector `rhs` is a single input.
function Arrays.return_cache(
  k::LocalStagedSolveMap, lhs::MatrixBlock, rhs::ArrayBlock{A,N}
) where {A,N}
  T = promote_type(eltype(eltype(lhs.array)), eltype(eltype(rhs.array)))
  ni = Base.tail(size(rhs))
  nr, nc = zeros(Int, size(lhs,1)), zeros(Int, size(lhs,2))
  solved = fill(false, size(lhs,2))
  F, R = CachedArray(zeros(T,0,0)), CachedArray(zeros(T,0,0))
  x = [CachedArray(zeros(T, ntuple(_ -> 0, Val(N)))) for _ in CartesianIndices((size(lhs,2), ni...))]
  osize = (length(k.output), ni...)
  out = ArrayBlock(Array{Array{T,N},N}(undef, osize), fill(true, osize))
  return nr, nc, solved, F, R, x, out
end

function Arrays.evaluate!(
  cache, k::LocalStagedSolveMap, lhs::MatrixBlock, rhs::ArrayBlock{A,N}
) where {A,N}
  @check size(lhs,1) == size(rhs,1)
  nr, nc, solved, cF, cR, x, out = cache

  # Block sizes are read from the touched blocks (zero blocks can be untouched)
  for i in axes(lhs.array,1)
    j = findfirst(j -> lhs.touched[i,j], axes(lhs.array,2))
    @check !isnothing(j) "Test block $i is empty"
    nr[i] = size(lhs.array[i,j],1)
  end
  for j in axes(lhs.array,2)
    i = findfirst(i -> lhs.touched[i,j], axes(lhs.array,1))
    @check !isnothing(i) "Trial block $j is empty"
    nc[j] = size(lhs.array[i,j],2)
  end

  fill!(solved, false)
  for (rows, cols) in k.stages
    n = sum(j -> nc[j], cols)
    @check sum(i -> nr[i], rows) == n "Stage $((rows,cols)) is not square"

    # Stage matrix
    setsize!(cF, (n,n))
    F = cF.array
    fill!(F, zero(eltype(F)))
    oi = 0
    for i in rows
      oj = 0
      for j in cols
        lhs.touched[i,j] && copyto!(view(F,oi+1:oi+nr[i],oj+1:oj+nc[j]), lhs.array[i,j])
        oj += nc[j]
      end
      oi += nr[i]
    end
    f = k.factorize!(F, k.pivot; check = false)
    @check issuccess(f) "Factorization failed in stage $((rows,cols))"

    for b in axes(rhs.array,2)
      l = findfirst(l -> rhs.touched[l,b], axes(rhs.array,1))
      @check !isnothing(l) "Input block $b is empty"
      m = size(rhs.array[l,b],2)

      # Right-hand side, minus the contributions of the unknowns solved in previous stages
      setsize!(cR, (n,m))
      R = cR.array
      fill!(R, zero(eltype(R)))
      oi = 0
      for i in rows
        # A block vector `rhs` has vector blocks: its rows of `R` are a vector too
        Ri = isone(N) ? view(R,oi+1:oi+nr[i],1) : view(R,oi+1:oi+nr[i],:)
        rhs.touched[i,b] && copyto!(Ri, rhs.array[i,b])
        for l in eachindex(solved)
          (solved[l] && lhs.touched[i,l]) || continue
          mul!(Ri, lhs.array[i,l], x[l,b].array, -1, 1)
        end
        oi += nr[i]
      end
      ldiv!(f, R)

      # Solution blocks
      oj = 0
      for j in cols
        nj = nc[j]
        setsize!(x[j,b], ntuple(d -> isone(d) ? nj : m, Val(N)))
        copyto!(x[j,b].array, view(R,oj+1:oj+nj,:))
        oj += nj
      end
    end
    for j in cols
      solved[j] = true
    end
  end

  for b in axes(rhs.array,2), (o,j) in enumerate(k.output)
    out.array[o,b] = x[j,b].array
  end
  return out
end
