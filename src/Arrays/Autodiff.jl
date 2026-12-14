
"""
    struct GridapADTag{L} end
    GridapADTag(level::Integer)

`ForwardDiff` tag carrying the nesting level `L` of a differentiation, so that
nested derivatives can be ordered. A higher level was applied first, hence is
inside the dual number of a lower level one.
"""
struct GridapADTag{L} end
GridapADTag(level::Integer) = GridapADTag{Val{level}}()
Base.max(::GridapADTag{Val{N}}, ::GridapADTag{Val{M}}) where {N,M} = GridapADTag(max(N,M))
Base.:+(::GridapADTag{Val{N}}, j::Int) where {N} = GridapADTag(N+j)

# Define dual ordering: a tag with a higher level was applied first and therefore
# wraps an inner dual. ForwardDiff's ≺(a,b)=true means a appears inside b.
ForwardDiff.:(≺)(
  ::Type{ForwardDiff.Tag{GridapADTag{Val{L1}},V1}},
  ::Type{ForwardDiff.Tag{GridapADTag{Val{L2}},V2}}) where {L1,L2,V1,V2} = L1 > L2

# Fallback tag
function default_tag(f,a)
  return x -> f(a,x)
end

"""
"""
function autodiff_array_gradient(V,a,i_to_x;tag=default_tag(ForwardDiff.gradient,a))
  i_to_cfg = lazy_map(ConfigMap(ForwardDiff.gradient,tag),i_to_x)
  i_to_xdual = lazy_map(DualizeMap(),i_to_cfg,i_to_x)
  i_to_ydual = a(i_to_xdual)
  i_to_result = lazy_map(AutoDiffMap(),i_to_cfg,i_to_ydual)
  return i_to_result
end

"""
"""
function autodiff_array_jacobian(V,a,i_to_x;tag=default_tag(ForwardDiff.jacobian,a))
  i_to_cfg = lazy_map(ConfigMap(ForwardDiff.jacobian,tag),i_to_x)
  i_to_xdual = lazy_map(DualizeMap(),i_to_cfg,i_to_x)
  i_to_ydual = a(i_to_xdual)
  i_to_result = lazy_map(AutoDiffMap(),i_to_cfg,i_to_ydual)
  return i_to_result
end

"""
"""
function autodiff_array_hessian(V,a,i_to_x;tag=default_tag(ForwardDiff.gradient,a))
  agrad = i_to_y -> autodiff_array_gradient(V,a,i_to_y;tag)
  agrad_tag = isa(tag,GridapADTag) ? (tag + 1) : default_tag(ForwardDiff.jacobian,agrad)
  autodiff_array_jacobian(V,agrad,i_to_x;tag=agrad_tag)
end

function autodiff_array_gradient(V,a,i_to_x,j_to_i;tag=default_tag(ForwardDiff.gradient,a))
  i_to_cfg = lazy_map(ConfigMap(ForwardDiff.gradient,tag),i_to_x)
  i_to_xdual = lazy_map(DualizeMap(),i_to_cfg,i_to_x)
  j_to_ydual = a(i_to_xdual)
  j_to_cfg = autodiff_array_reindex(i_to_cfg,j_to_i)
  j_to_result = lazy_map(AutoDiffMap(),j_to_cfg,j_to_ydual)
  return j_to_result
end

function autodiff_array_jacobian(V,a,i_to_x,j_to_i;tag=default_tag(ForwardDiff.jacobian,a))
  i_to_cfg = lazy_map(ConfigMap(ForwardDiff.jacobian,tag),i_to_x)
  i_to_xdual = lazy_map(DualizeMap(),i_to_cfg,i_to_x)
  j_to_ydual = a(i_to_xdual)
  j_to_cfg = autodiff_array_reindex(i_to_cfg,j_to_i)
  j_to_result = lazy_map(AutoDiffMap(),j_to_cfg,j_to_ydual)
  return j_to_result
end

function autodiff_array_hessian(V,a,i_to_x,j_to_i;tag=default_tag(ForwardDiff.gradient,a))
  agrad = i_to_y -> autodiff_array_gradient(V,a,i_to_y,j_to_i;tag)
  agrad_tag = isa(tag,GridapADTag) ? (tag + 1) : default_tag(ForwardDiff.jacobian,agrad)
  autodiff_array_jacobian(V,agrad,i_to_x,j_to_i;tag=agrad_tag)
end

# Gradient AD for computing complex-valued functionals
# This is slightly more intricate than what we usually deal with
# for real-valued functionals. There are three cases:
# 1. Holomorphic maps from ℂ → ℂ: As standard in AD systems, we compute
#    the conjugate gradient f'(z)ᴴ = ∂ᵣu + i ∂ₛu so that dF(z)(v) = <f'(z)ᴴ, v> = f'(z)v.
# 2. Non-holomorphic maps from ℂ → ℝ: We use CR-Calculus, i.e., it can be shown
#    that the gradient is given by ∇z(f) = 2∂f/∂z* =  ∂ᵣu + i ∂ₛu and the directional derivative
#    is given by dF(z)(v)=Re{∇z(f),v}.
# 3. (NOT IMPLEMENTED) General non-holomorphic maps from ℂ → ℂ: requires splitting into
#    derivative in z and derivative in z*. This is not implemented yet.
# Because (1) and (2) are in the same form, we reuse the code below for both cases.
function autodiff_array_gradient_complex(a,i_to_x,j_to_i...;tag)
  s = lazy_map(Broadcasting(imag),i_to_x)
  r = lazy_map(Broadcasting(real),i_to_x)
  u_r(r) = lazy_map(Broadcasting(real),a(lazy_map((r,s) -> r + im*s,r,s)))
  u_s(s) = lazy_map(Broadcasting(real),a(lazy_map((r,s) -> r + im*s,r,s)))
  ∂ᵣu = autodiff_array_gradient(Real,u_r,r,j_to_i...;tag)
  ∂ₛu = autodiff_array_gradient(Real,u_s,s,j_to_i...;tag)
  return lazy_map((r,s) -> r + im*s,∂ᵣu,∂ₛu)
end

"""
"""
function autodiff_array_gradient(::Type{<:Complex},a,i_to_x;tag=default_tag(ForwardDiff.gradient,a))
  return autodiff_array_gradient_complex(a,i_to_x;tag)
end

"""
"""
function autodiff_array_gradient(::Type{<:Complex},a,i_to_x,j_to_i;tag=default_tag(ForwardDiff.gradient,a))
  return autodiff_array_gradient_complex(a,i_to_x,j_to_i;tag)
end

# For now, taking the Jacobian or Hessian of a complex-valued functional is not implemented.
# To implement this, we need to consider the case of f being either holomorphic or non-holomorphic
function autodiff_array_jacobian(::Type{<:Complex},a,i_to_x...;kwargs...)
  @notimplemented
end

function autodiff_array_hessian(::Type{<:Complex},a,i_to_x...;kwargs...)
  @notimplemented
end

function autodiff_array_reindex(i_to_val, j_to_i)
  if isempty(j_to_i)
    # Necessary to avoid https://github.com/gridap/Gridap.jl/issues/1288
    return Fill(testitem(i_to_val),0)
  end
  n_neg = count(j -> j < 0, j_to_i)
  if iszero(n_neg)
    j_to_val = lazy_map(Reindex(i_to_val),j_to_i)
  else
    neg_to_val = Fill(testitem(i_to_val),n_neg)
    j_to_val = lazy_map(PosNegReindex(i_to_val,neg_to_val),j_to_i)
  end
  return j_to_val
end

#     autodiff_combine_contributions(op,terms,cols,n)
# 
# Combines `terms[l]`, the derivatives w.r.t. the block `cols[l]` (out of `n` blocks), into
# a single block array of derivatives. Blocks that are not in `cols` are left untouched.
# 
# - `op == ForwardDiff.gradient`: `terms[l]` are the blocks `cols[l]` of a length-`n` block vector.
# - `op == ForwardDiff.jacobian`: `terms[l]` are length-`n` block vectors, which become the
#   block columns `cols[l]` of a `n×n` block matrix.
# 
# Used e.g. to merge the +/- sides of a skeleton, or the fields of a multifield.
function autodiff_combine_contributions(op,terms,cols,n)
  lazy_map(autodiff_combine_map(op,cols,n),terms...)
end

autodiff_combine_map(::typeof(ForwardDiff.gradient),cols,n) = BlockMap(n,cols)

function autodiff_combine_map(::typeof(ForwardDiff.jacobian),cols,n)
  I = [[(CartesianIndex(i),CartesianIndex(i,j)) for i in 1:n] for j in cols]
  MergeBlockMap((n,n),I)
end

"""
    struct ConfigMap{F,T} <: Map

Map for ForwardDiff.[`F`]Config(`T`,...) where `T` is tag function and `F` is
either gradient or jacobian.
"""
struct ConfigMap{
  F <: Union{typeof(ForwardDiff.gradient),typeof(ForwardDiff.jacobian)},
  T <: Union{<:GridapADTag,<:Function,Nothing}} <: Map

  f::F # ForwardDiff operation
  tag::T # function for config tag name
end

ConfigMap(f) = ConfigMap(f,nothing)

# TODO Prescribing long chunk size can lead to slow compilation times!
function return_cache(k::ConfigMap{typeof(ForwardDiff.gradient)},x)
  cfg = ForwardDiff.GradientConfig(k.tag,x,ForwardDiff.Chunk{length(x)}())
  return cfg
end

function return_cache(k::ConfigMap{typeof(ForwardDiff.jacobian)},x)
  cfg = ForwardDiff.JacobianConfig(k.tag,x,ForwardDiff.Chunk{length(x)}())
  return cfg
end

function evaluate!(cfg,k::ConfigMap,x)
  return cfg
end

# For a zero-length LazyArray of GradientConfig/JacobianConfig, the generic testitem
# computes return_value(ConfigMap, testitem(x_slice)) where testitem(x_slice) is a
# zero-length vector (because x_slice is also zero-length). This yields a config with
# chunk size 0, which does not match the declared type T whose chunk size N > 0.
# Fix: extract N from T and call return_cache with a vector of length N, using the
# actual tag closure recovered from testitem(a.maps). The cache is never used for
# zero-length arrays, so the constructed config is only needed for type correctness.
function testitem(a::LazyArray{A,T} where A) where {Tag,V,N,D,T<:ForwardDiff.GradientConfig{Tag,V,N,D}}
  if length(a) > 0
    first(a)::T
  else
    gi = testitem(a.maps)
    return_cache(gi, zeros(V, N))
  end::T
end

function testitem(a::LazyArray{A,T} where A) where {Tag,V,N,D,T<:ForwardDiff.JacobianConfig{Tag,V,N,D}}
  if length(a) > 0
    first(a)::T
  else
    gi = testitem(a.maps)
    return_cache(gi, zeros(V, N))
  end::T
end

"""
    struct DualizeMap <: Map
"""
struct DualizeMap <: Map end

function evaluate!(cache,::DualizeMap,cfg,x)
  xdual, seeds = cfg.duals, cfg.seeds
  ForwardDiff.seed!(xdual, x, seeds)
  return xdual
end

# When testitem of a zero-length ConfigMap LazyArray is called, it returns a
# GradientConfig/JacobianConfig with the correct chunk size N (recovered from
# the type parameter), while the companion x test item has length 0. Calling
# evaluate! with a length-N config and a length-0 x would crash in seed!.
# return_value only needs to produce a type-correct placeholder; its value is
# irrelevant since zero-length arrays are never iterated.
function return_value(::DualizeMap, cfg::Union{ForwardDiff.GradientConfig, ForwardDiff.JacobianConfig}, x::AbstractVector)
  similar(cfg.duals, length(x))
end

"""
    struct AutoDiffMap <: Map
"""
struct AutoDiffMap <: Map end

function return_cache(::AutoDiffMap,cfg::ForwardDiff.GradientConfig,ydual)
  ydual isa Real || throw(ForwardDiff.GRAD_ERROR)
  result = CachedArray(similar(cfg.duals, ForwardDiff.valtype(ydual)))
  return result
end

function evaluate!(result,::AutoDiffMap,cfg::ForwardDiff.GradientConfig{T},ydual) where T
  @check ForwardDiff.chunksize(cfg) == length(result)
  setsize!(result, (ForwardDiff.chunksize(cfg),))
  result = ForwardDiff.extract_gradient!(T, result, ydual)
  return result
end

function return_cache(::AutoDiffMap,cfg::ForwardDiff.JacobianConfig{T,V,N},ydual) where {T,V,N}
  ydual isa AbstractArray || throw(ForwardDiff.JACOBIAN_ERROR)
  result = CachedArray(similar(ydual, ForwardDiff.valtype(eltype(ydual)), length(ydual), N))
  return result
end

function evaluate!(result,::AutoDiffMap,cfg::ForwardDiff.JacobianConfig{T,V,N},ydual) where {T,V,N}
  @check ForwardDiff.chunksize(cfg) == size(result,2)
  if !isempty(ydual)  # TODO: Temporary fix, sometimes ydual.touched is incorrectly true for the
                      #       case of SkeletonTriangulation + MultiField on different triangulations.
    setsize!(result, (length(ydual),N))
    ForwardDiff.extract_jacobian!(T, result, ydual, N)
    ForwardDiff.extract_value!(T, result, ydual)
  end
  return result
end

# Autodiff - Skeleton + SingleField

function return_cache(k::AutoDiffMap,cfg::ForwardDiff.JacobianConfig,ydual::VectorBlock)
  i = findfirst(ydual.touched)
  yi = ydual.array[i]
  ci = return_cache(k,cfg,yi)
  ri = evaluate!(ci,k,cfg,yi)
  cache = Vector{typeof(ci)}(undef,length(ydual.array))
  array = Vector{typeof(ri)}(undef,length(ydual.array))
  @inbounds for i in eachindex(ydual.array)
    if ydual.touched[i]
      cache[i] = return_cache(k,cfg,ydual.array[i])
    end
  end
  result = ArrayBlock(array,ydual.touched)
  return result, cache
end

function evaluate!(cache,k::AutoDiffMap,cfg::ForwardDiff.JacobianConfig,ydual::VectorBlock)
  r, c = cache
  @check length(r) >= length(c) >= length(ydual)
  @inbounds for i in eachindex(ydual.array)
    if ydual.touched[i]
      r.array[i] = evaluate!(c[i],k,cfg,ydual.array[i])
    end
  end
  return r
end

# Autodiff - MultiField

struct BlockConfig{C,T,V,N,D,O} <: ForwardDiff.AbstractConfig{N}
  seeds::NTuple{N,ForwardDiff.Partials{N,V}}
  duals::D
  offsets::O
end

function BlockConfig(
  op::Union{typeof(ForwardDiff.gradient),typeof(ForwardDiff.jacobian)},
  f::F,
  x::Union{VectorBlock{<:AbstractArray{V}},VectorBlock{<:VectorBlock{<:AbstractArray{V}}}},
  ::T = ForwardDiff.Tag(f,V)
) where {F,V,T}
  offsets, N = block_offsets(x, 0)
  seeds = ForwardDiff.construct_seeds(ForwardDiff.Partials{N,V})
  duals = similar(x, ForwardDiff.Dual{T,V,N})
  BlockConfig{typeof(op),T,V,N,typeof(duals),typeof(offsets)}(seeds,duals,offsets)
end

@inline block_offsets(x::Vector, offset) = offset, offset + length(x)

function block_offsets(x::VectorBlock, offset)
  offsets = ()
  @inbounds for i in eachindex(x.touched)
    if x.touched[i]
      offsets_i, offset = block_offsets(x.array[i], offset)
    else
      offsets_i = -1
    end
    offsets = (offsets...,offsets_i)
  end
  return offsets, offset
end

for F in (ForwardDiff.gradient,ForwardDiff.jacobian)
  @eval begin
    function return_cache(k::ConfigMap{typeof($F)},x::VectorBlock)
      return BlockConfig($F,k.tag,x)
    end
  end
end

function evaluate!(cache,k::DualizeMap,cfg::BlockConfig,x)
  xdual, seeds, offsets = cfg.duals, cfg.seeds, cfg.offsets
  seed_block!(xdual, x, seeds, offsets)
  return xdual
end

function return_cache(::AutoDiffMap,cfg::BlockConfig{typeof(ForwardDiff.gradient),T},ydual) where T
  ydual isa Real || throw(ForwardDiff.GRAD_ERROR)
  result = CachedArray(similar(cfg.duals, ForwardDiff.valtype(ydual)))
  return result
end

function evaluate!(result,::AutoDiffMap,cfg::BlockConfig{typeof(ForwardDiff.gradient),T},ydual) where T
  _setsize!(result, cfg.duals)
  extract_gradient_block!(T, result, ydual, cfg.offsets)
  return result
end

function _setsize!(result::VectorBlock,duals::VectorBlock{<:Vector})
  ni = size(result.array,1)
  for i in 1:ni
    if result.touched[i]
      setsize!(result[i], (length(duals[i]),))
    end
  end
end

function return_cache(::AutoDiffMap,cfg::BlockConfig{typeof(ForwardDiff.jacobian),T},ydual) where T
  ydual isa VectorBlock || throw(ForwardDiff.JACOBIAN_ERROR)
  result = _alloc_jacobian(ydual,cfg.duals)
  return result
end

function evaluate!(result,::AutoDiffMap,cfg::BlockConfig{typeof(ForwardDiff.jacobian),T},ydual) where T
  _setsize!(result,ydual)
  extract_jacobian_block!(T, result, ydual, cfg.offsets)
  return result
end

function _alloc_jacobian(ydual::AbstractVector,xdual::AbstractVector)
  T = ForwardDiff.valtype(eltype(ydual))
  CachedArray(zeros(T,length(ydual),length(xdual)))
end

function _setsize!(result::MatrixBlock,ydual::VectorBlock{<:AbstractVector})
  ni,nj = size(result)
  for i in 1:ni
    for j in 1:nj
      if result.touched[i,j]
        setsize!(result[i,j], (length(ydual[i]),length(ydual[j])))
      end
    end
  end
end

# Skeleton + Multifield: The VectorBlock corresponds to +/-
function _alloc_jacobian(ydual::VectorBlock,xdual::AbstractVector)
  i = findfirst(ydual.touched)
  ai = _alloc_jacobian(ydual.array[i],xdual)
  ni = size(ydual.array,1)
  array = Vector{typeof(ai)}(undef,ni)
  for i in 1:ni
    if ydual.touched[i]
      array[i] = _alloc_jacobian(ydual.array[i],xdual)
    end
  end
  ArrayBlock(array,ydual.touched)
end

function _alloc_jacobian(ydual::VectorBlock,xdual::VectorBlock)
  i = findfirst(ydual.touched)
  j = findfirst(xdual.touched)
  ai = _alloc_jacobian(ydual.array[i],xdual.array[j])

  ni, nj = size(ydual.array,1), size(xdual.array,1)
  array = Matrix{typeof(ai)}(undef,ni,nj)
  touched = fill(false,ni,nj)
  for i in 1:ni
    for j in 1:nj
      if ydual.touched[i] && xdual.touched[j]
        array[i,j]   = _alloc_jacobian(ydual.array[i],xdual.array[j])
        touched[i,j] = true
      end
    end
  end
  ArrayBlock(array,touched)
end

function _setsize!(result::MatrixBlock{<:VectorBlock},ydual::VectorBlock{<:VectorBlock})
  ni,nj = size(result)
  for i in 1:ni
    for j in 1:nj
      if result.touched[i,j]
        setsize!(result[i,j][1], (length(ydual[i][1]),length(ydual[j][1])))
        setsize!(result[i,j][2], (length(ydual[i][2]),length(ydual[j][2])))
      end
    end
  end
end

function seed_block!(
  duals::VectorBlock, x::VectorBlock, seeds::NTuple{N,ForwardDiff.Partials{N}}, offsets
) where N
  @check length(x) == length(duals) == length(offsets)
  @inbounds for i in eachindex(duals.touched)
    if duals.touched[i]
      @check x.touched[i]
      seed_block!(duals.array[i], x.array[i], seeds, offsets[i])
    end
  end
  return duals
end

function seed_block!(
  duals::AbstractArray{ForwardDiff.Dual{T,V,N}}, x, seeds::NTuple{N,ForwardDiff.Partials{N,V}}, offset
) where {T,V,N}
  for j in eachindex(duals)
    @inbounds duals[j] = ForwardDiff.Dual{T,V,N}(x[j], seeds[j+offset])
  end
  return duals
end

function extract_gradient_block!(::Type{T}, result::VectorBlock, dual, offsets) where T
  @inbounds for i in eachindex(result.touched)
    if result.touched[i]
      extract_gradient_block!(T, result.array[i], dual, offsets[i])
    end
  end
  return result
end

function extract_gradient_block!(::Type{T}, result::AbstractArray, dual::ForwardDiff.Dual, offset) where {T}
  for j in eachindex(result)
    @inbounds result[j] = ForwardDiff.partials(T,dual,j+offset)
  end
  return result
end

function extract_gradient_block!(::Type{T}, result::AbstractArray, dual::Real, offset) where {T}
  fill!(result,zero(dual))
  return result
end

function extract_jacobian_block!(::Type{T}, result::MatrixBlock, dual::VectorBlock, offsets) where T
  for i in axes(result.touched,1)
    for j in axes(result.touched,2)
      @inbounds if result.touched[i,j]
        extract_jacobian_block!(T, result.array[i,j], dual.array[i], offsets[j])
      end
    end
  end
  return result
end

# Skeleton + Multifield: The VectorBlocks correspond to +/-
function extract_jacobian_block!(::Type{T}, result::VectorBlock, dual::VectorBlock, offset) where T
  for i in axes(result.touched,1)
    @inbounds if result.touched[i]
      @check dual.touched[i]
      extract_jacobian_block!(T, result.array[i], dual.array[i], offset)
    end
  end
  return result
end

function extract_jacobian_block!(::Type{T}, result::AbstractArray, dual::AbstractArray{<:ForwardDiff.Dual}, offset) where {T}
  for k in axes(result,1)
    for l in axes(result,2)
      @inbounds result[k,l] = ForwardDiff.partials(T,dual[k],l+offset)
    end
  end
  return result
end

function extract_jacobian_block!(::Type{T}, result::AbstractArray, dual::AbstractArray{<:Real}, offset) where {T}
  fill!(result,zero(eltype(dual)))
  return result
end
