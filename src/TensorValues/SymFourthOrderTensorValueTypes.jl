###############################################################
# MinorSymFourthOrderTensorValue Type
###############################################################

"""
    MinorSymFourthOrderTensorValue{D,T,L} <: MultiValue{Tuple{D,D,D,D},T,4,L}

Type representing a symmetric second-order `D`×`D`×`D`×`D` tensor, with symmetries ijkl↔jikl and ijkl↔ijlk. It must hold `L` = (`D`(`D`+1)/2)^2.

It is constructed by providing the components of index (i,j,k,l) for 1 ≤ i ≤ j ≤ `D` and 1 ≤ k ≤ l ≤ `D`.
"""
struct MinorSymFourthOrderTensorValue{D,T,L} <: MultiValue{Tuple{D,D,D,D},T,4,L}
  data::NTuple{L,T}
  function MinorSymFourthOrderTensorValue{D,T}(data::NTuple{L,T}) where {D,T,L}
    @check L == (D*(D+1)÷2)^2
    new{D,T,L}(data)
  end
end

function promote_rule(::Type{<:MinorSymFourthOrderTensorValue{D,Ta}}, ::Type{<:MinorSymFourthOrderTensorValue{D,Tb}}) where {D,Ta,Tb}
  T = promote_type(Ta,Tb)
  MinorSymFourthOrderTensorValue{D,T}
end

###############################################################
# Constructors (MinorSymFourthOrderTensorValue)
###############################################################

# Empty MinorSymFourthOrderTensorValue constructor

MinorSymFourthOrderTensorValue()                   = MinorSymFourthOrderTensorValue{0,Int}(NTuple{0,Int}())
MinorSymFourthOrderTensorValue{0}()                = MinorSymFourthOrderTensorValue{0,Int}(NTuple{0,Int}())
MinorSymFourthOrderTensorValue{0,T}() where {T}    = MinorSymFourthOrderTensorValue{0,T}(NTuple{0,T}())
MinorSymFourthOrderTensorValue(data::NTuple{0})    = MinorSymFourthOrderTensorValue{0,Int}(data)
MinorSymFourthOrderTensorValue{0}(data::NTuple{0}) = MinorSymFourthOrderTensorValue{0,Int}(data)

# MinorSymFourthOrderTensorValue single NTuple argument constructor

@generated function MinorSymFourthOrderTensorValue(data::NTuple{L,T}) where {L,T}
  msg = "Invalid number of scalar arguments in MinorSymFourthOrderTensorValue constructor"
  D = (isqrt(1+8*isqrt(L))-1)÷2
  @assert L == (D*(D+1)÷2)^2 msg
  quote
    MinorSymFourthOrderTensorValue{$D,T}(data)
  end
end
MinorSymFourthOrderTensorValue{D}(data::NTuple{L,T}) where {D,L,T}           = MinorSymFourthOrderTensorValue{D,T}(data)
MinorSymFourthOrderTensorValue{D,T1}(data::NTuple{L,T2}) where {D,L,T1,T2}   = MinorSymFourthOrderTensorValue{D,T1}(NTuple{L,T1}(data))
MinorSymFourthOrderTensorValue{D,T1,L}(data::NTuple{L,T2}) where {D,L,T1,T2} = MinorSymFourthOrderTensorValue{D,T1}(NTuple{L,T1}(data))

# MinorSymFourthOrderTensorValue single Tuple argument constructor

MinorSymFourthOrderTensorValue(data::Tuple) = MinorSymFourthOrderTensorValue(promote(data...))
MinorSymFourthOrderTensorValue{D}(data::Tuple) where {D} = MinorSymFourthOrderTensorValue{D}(promote(data...))
MinorSymFourthOrderTensorValue{D,T1}(data::Tuple) where {D,T1} = MinorSymFourthOrderTensorValue{D,T1}(NTuple{length(data),T1}(data))

# MinorSymFourthOrderTensorValue Vararg constructor

MinorSymFourthOrderTensorValue(data::Number...) = MinorSymFourthOrderTensorValue(data)
MinorSymFourthOrderTensorValue{D}(data::Number...) where {D} = MinorSymFourthOrderTensorValue{D}(data)
MinorSymFourthOrderTensorValue{D,T1}(data::Number...) where {D,T1} = MinorSymFourthOrderTensorValue{D,T1}(data)

# MinorSymFourthOrderTensorValue single AbstractArray argument constructor

#From square 4-dim Array
@generated function _flatten_minor_sym_fourth_order_tensor(data::AbstractArray,::Val{D}) where D
  comps = Expr[]
  for i in 1:D
    for j in i:D
      for k in 1:D
        for l in k:D
          push!(comps, :(data[$i,$j,$k,$l]) )
        end
      end
    end
  end

  quote
    @check ($D,$D,$D,$D) == size(data)
    return tuple($(comps...))
  end
end

MinorSymFourthOrderTensorValue(data::AbstractArray{T}) where {T} = ((D,)=size(data); MinorSymFourthOrderTensorValue{D}(data))
MinorSymFourthOrderTensorValue{D}(data::AbstractArray{T}) where {D,T} = MinorSymFourthOrderTensorValue{D,T}(_flatten_minor_sym_fourth_order_tensor(data,Val(D)))
MinorSymFourthOrderTensorValue{D,T1}(data::AbstractArray{T2}) where {D,T1,T2} = MinorSymFourthOrderTensorValue{D,T1}(_flatten_minor_sym_fourth_order_tensor(data,Val(D)))
MinorSymFourthOrderTensorValue{D,T1,L}(data::AbstractArray{T2}) where {D,T1,T2,L} = MinorSymFourthOrderTensorValue{D,T1,L}(_flatten_minor_sym_fourth_order_tensor(data,Val(D)))

###############################################################
# Conversions (MinorSymFourthOrderTensorValue)
###############################################################

@generated function _MinorSymFourthOrder_to_array(arg::MinorSymFourthOrderTensorValue{D,T,L}) where {D,T,L}
  comps = Expr[]
  for l in 1:D
    for k in 1:D
      for j in 1:D
        for i in 1:D
          push!(comps, :(arg[$i,$j,$k,$l]))
        end
      end
    end
  end
  :( return SArray{Tuple{D,D,D,D},T}( $(Expr(:tuple, comps...))) )
end

# Inverse conversion
convert(::Type{<:MArray{Tuple{D,D,D,D},T}}, arg::MinorSymFourthOrderTensorValue) where {D,T} = MArray{Tuple{D,D,D,D},T}(_MinorSymFourthOrder_to_array(arg))
convert(::Type{<:SArray{Tuple{D,D,D,D},T}}, arg::MinorSymFourthOrderTensorValue) where {D,T} = SArray{Tuple{D,D,D,D},T}(_MinorSymFourthOrder_to_array(arg))

# Internal conversion
convert(::Type{<:MinorSymFourthOrderTensorValue{D,T}}, arg::MinorSymFourthOrderTensorValue{D}) where {D,T} = MinorSymFourthOrderTensorValue{D,T}(Tuple(arg))
convert(::Type{<:MinorSymFourthOrderTensorValue{D,T}}, arg::MinorSymFourthOrderTensorValue{D,T}) where {D,T} = arg

###############################################################
# Other constructors and conversions (MinorSymFourthOrderTensorValue)
###############################################################

# This is in fact the "symmetrized" 4th order identity
"""
    one(::MinorSymFourthOrderTensorValue{D,T}})

Returns the tensor `resᵢⱼₖₗ = δᵢₖδⱼₗ(δᵢⱼ + (1-δᵢⱼ)/2)`.

The scalar type `T2` of the result is `typeof(one(T)/2)`.
"""
@generated function one(::Type{<:MinorSymFourthOrderTensorValue{D,T}}) where {D,T}
  S = typeof(one(T)/2)
  comps = [
    :( (($i==$k && $j==$l) ?  ( $i==$j ? one($S) :  one($S)/2) : zero($S)) )
    for i in 1:D for j in i:D for k in 1:D for l in k:D
  ]
  :( MinorSymFourthOrderTensorValue{D,$S}($(comps...)) )
end

change_eltype(::Type{<:MinorSymFourthOrderTensorValue{D}},::Type{T2}) where {D,T2} = MinorSymFourthOrderTensorValue{D,T2}
change_eltype(::Type{MinorSymFourthOrderTensorValue{D,T1,L}},::Type{T2}) where {D,T1,T2,L} = MinorSymFourthOrderTensorValue{D,T2,L}

num_indep_components(::Type{<:MinorSymFourthOrderTensorValue{D}}) where {D} = (D*(D+1)÷2)^2

###############################################################
# VTK export (MinorSymFourthOrderTensorValue)
###############################################################

function indep_components_names(::Type{<:MinorSymFourthOrderTensorValue{A}}) where A
  if A>3
    return ["$i$j$k$l" for i in 1:A for j in i:A for k in 1:A for l in k:A ]
  else
    c_name = ["X", "Y", "Z"]
    return [c_name[i]*c_name[j]*c_name[k]*c_name[l] for i in 1:A for j in i:A for k in 1:A for l in k:A ]
  end
end


###############################################################
# SymFourthOrderTensorValue alias
###############################################################

"""
    SymFourthOrderTensorValue

Alias of [`MinorSymFourthOrderTensorValue`](@ref), the fourth order tensor type
with the minor symmetries only, kept so that existing code does not break.
"""
const SymFourthOrderTensorValue = MinorSymFourthOrderTensorValue

###############################################################
# MajorMinorSymFourthOrderTensorValue Type
###############################################################

"""
    MajorMinorSymFourthOrderTensorValue{D,T,L} <: MultiValue{Tuple{D,D,D,D},T,4,L}

Type representing a `D`×`D`×`D`×`D` tensor with the minor symmetries ijkl↔jikl
and ijkl↔ijlk, and the major symmetry ijkl↔klij, e.g. a linear elasticity
(stiffness or compliance) tensor. It must hold `L` = `P`(`P`+1)/2, with
`P` = `D`(`D`+1)/2, that is 6 components in 2D and 21 in 3D.

It is constructed by providing the components of index (i,j,k,l) for
1 ≤ i ≤ j ≤ `D`, 1 ≤ k ≤ l ≤ `D` and (i,j) ≤ (k,l), the pairs being ordered
(1,1), (1,2), …, (1,`D`), (2,2), …, (`D`,`D`). This is the upper triangle of the
`P`×`P` matrix whose rows are stored by [`MinorSymFourthOrderTensorValue`](@ref).

The constructors from an `AbstractArray` read only these components and do not
check the symmetries of the other ones.

The double contraction of two such tensors only has the minor symmetries in
general, so it returns a [`MinorSymFourthOrderTensorValue`](@ref).
"""
struct MajorMinorSymFourthOrderTensorValue{D,T,L} <: MultiValue{Tuple{D,D,D,D},T,4,L}
  data::NTuple{L,T}
  function MajorMinorSymFourthOrderTensorValue{D,T}(data::NTuple{L,T}) where {D,T,L}
    @check L == _major_minor_sym_length(D)
    new{D,T,L}(data)
  end
end

_major_minor_sym_length(D) = (P = D*(D+1)÷2; P*(P+1)÷2)

# The fourth order tensor types with (at least) the minor symmetries.
const HasMinorSymFourthOrderTensorValue{D,T,L} = Union{
  MinorSymFourthOrderTensorValue{D,T,L},MajorMinorSymFourthOrderTensorValue{D,T,L}}

function promote_rule(
  ::Type{<:MajorMinorSymFourthOrderTensorValue{D,Ta}},
  ::Type{<:MajorMinorSymFourthOrderTensorValue{D,Tb}}) where {D,Ta,Tb}

  T = promote_type(Ta,Tb)
  MajorMinorSymFourthOrderTensorValue{D,T}
end

# A tensor with both symmetries is a particular tensor with the minor ones.
function promote_rule(
  ::Type{<:MajorMinorSymFourthOrderTensorValue{D,Ta}},
  ::Type{<:MinorSymFourthOrderTensorValue{D,Tb}}) where {D,Ta,Tb}

  T = promote_type(Ta,Tb)
  MinorSymFourthOrderTensorValue{D,T}
end

###############################################################
# Constructors (MajorMinorSymFourthOrderTensorValue)
###############################################################

# Empty MajorMinorSymFourthOrderTensorValue constructor

MajorMinorSymFourthOrderTensorValue()                   = MajorMinorSymFourthOrderTensorValue{0,Int}(NTuple{0,Int}())
MajorMinorSymFourthOrderTensorValue{0}()                = MajorMinorSymFourthOrderTensorValue{0,Int}(NTuple{0,Int}())
MajorMinorSymFourthOrderTensorValue{0,T}() where {T}    = MajorMinorSymFourthOrderTensorValue{0,T}(NTuple{0,T}())
MajorMinorSymFourthOrderTensorValue(data::NTuple{0})    = MajorMinorSymFourthOrderTensorValue{0,Int}(data)
MajorMinorSymFourthOrderTensorValue{0}(data::NTuple{0}) = MajorMinorSymFourthOrderTensorValue{0,Int}(data)

# MajorMinorSymFourthOrderTensorValue single NTuple argument constructor

@generated function MajorMinorSymFourthOrderTensorValue(data::NTuple{L,T}) where {L,T}
  msg = "Invalid number of scalar arguments in MajorMinorSymFourthOrderTensorValue constructor"
  P = (isqrt(1+8*L)-1)÷2
  D = (isqrt(1+8*P)-1)÷2
  @assert L == _major_minor_sym_length(D) msg
  quote
    MajorMinorSymFourthOrderTensorValue{$D,T}(data)
  end
end
MajorMinorSymFourthOrderTensorValue{D}(data::NTuple{L,T}) where {D,L,T}           = MajorMinorSymFourthOrderTensorValue{D,T}(data)
MajorMinorSymFourthOrderTensorValue{D,T1}(data::NTuple{L,T2}) where {D,L,T1,T2}   = MajorMinorSymFourthOrderTensorValue{D,T1}(NTuple{L,T1}(data))
MajorMinorSymFourthOrderTensorValue{D,T1,L}(data::NTuple{L,T2}) where {D,L,T1,T2} = MajorMinorSymFourthOrderTensorValue{D,T1}(NTuple{L,T1}(data))

# MajorMinorSymFourthOrderTensorValue single Tuple argument constructor

MajorMinorSymFourthOrderTensorValue(data::Tuple) = MajorMinorSymFourthOrderTensorValue(promote(data...))
MajorMinorSymFourthOrderTensorValue{D}(data::Tuple) where {D} = MajorMinorSymFourthOrderTensorValue{D}(promote(data...))
MajorMinorSymFourthOrderTensorValue{D,T1}(data::Tuple) where {D,T1} = MajorMinorSymFourthOrderTensorValue{D,T1}(NTuple{length(data),T1}(data))

# MajorMinorSymFourthOrderTensorValue Vararg constructor

MajorMinorSymFourthOrderTensorValue(data::Number...) = MajorMinorSymFourthOrderTensorValue(data)
MajorMinorSymFourthOrderTensorValue{D}(data::Number...) where {D} = MajorMinorSymFourthOrderTensorValue{D}(data)
MajorMinorSymFourthOrderTensorValue{D,T1}(data::Number...) where {D,T1} = MajorMinorSymFourthOrderTensorValue{D,T1}(data)

# MajorMinorSymFourthOrderTensorValue single AbstractArray argument constructor

# Index pairs (i,j), i ≤ j, in the order of the rows of a MinorSymFourthOrderTensorValue
_sym_index_pairs(D) = [ (i,j) for i in 1:D for j in i:D ]

#From square 4-dim Array
@generated function _flatten_major_minor_sym_fourth_order_tensor(data::AbstractArray,::Val{D}) where D
  pairs = _sym_index_pairs(D)
  P = length(pairs)
  comps = Expr[]
  for p in 1:P
    i, j = pairs[p]
    for q in p:P
      k, l = pairs[q]
      push!(comps, :(data[$i,$j,$k,$l]) )
    end
  end

  quote
    @check ($D,$D,$D,$D) == size(data)
    return tuple($(comps...))
  end
end

MajorMinorSymFourthOrderTensorValue(data::AbstractArray{T}) where {T} = ((D,)=size(data); MajorMinorSymFourthOrderTensorValue{D}(data))
MajorMinorSymFourthOrderTensorValue{D}(data::AbstractArray{T}) where {D,T} = MajorMinorSymFourthOrderTensorValue{D,T}(_flatten_major_minor_sym_fourth_order_tensor(data,Val(D)))
MajorMinorSymFourthOrderTensorValue{D,T1}(data::AbstractArray{T2}) where {D,T1,T2} = MajorMinorSymFourthOrderTensorValue{D,T1}(_flatten_major_minor_sym_fourth_order_tensor(data,Val(D)))
MajorMinorSymFourthOrderTensorValue{D,T1,L}(data::AbstractArray{T2}) where {D,T1,T2,L} = MajorMinorSymFourthOrderTensorValue{D,T1,L}(_flatten_major_minor_sym_fourth_order_tensor(data,Val(D)))

###############################################################
# Conversions (MajorMinorSymFourthOrderTensorValue)
###############################################################

@generated function _MajorMinorSymFourthOrder_to_array(arg::MajorMinorSymFourthOrderTensorValue{D,T,L}) where {D,T,L}
  comps = Expr[]
  for l in 1:D
    for k in 1:D
      for j in 1:D
        for i in 1:D
          push!(comps, :(arg[$i,$j,$k,$l]))
        end
      end
    end
  end
  :( return SArray{Tuple{D,D,D,D},T}( $(Expr(:tuple, comps...))) )
end

# Inverse conversion
convert(::Type{<:MArray{Tuple{D,D,D,D},T}}, arg::MajorMinorSymFourthOrderTensorValue) where {D,T} = MArray{Tuple{D,D,D,D},T}(_MajorMinorSymFourthOrder_to_array(arg))
convert(::Type{<:SArray{Tuple{D,D,D,D},T}}, arg::MajorMinorSymFourthOrderTensorValue) where {D,T} = SArray{Tuple{D,D,D,D},T}(_MajorMinorSymFourthOrder_to_array(arg))

# Internal conversion
convert(::Type{<:MajorMinorSymFourthOrderTensorValue{D,T}}, arg::MajorMinorSymFourthOrderTensorValue{D}) where {D,T} = MajorMinorSymFourthOrderTensorValue{D,T}(Tuple(arg))
convert(::Type{<:MajorMinorSymFourthOrderTensorValue{D,T}}, arg::MajorMinorSymFourthOrderTensorValue{D,T}) where {D,T} = arg

# To the type with the minor symmetries only, always possible
@generated function convert(::Type{<:MinorSymFourthOrderTensorValue{D,T}}, arg::MajorMinorSymFourthOrderTensorValue{D}) where {D,T}
  comps = [ :(arg[$i,$j,$k,$l]) for i in 1:D for j in i:D for k in 1:D for l in k:D ]
  :( MinorSymFourthOrderTensorValue{D,T}($(comps...)) )
end

###############################################################
# Other constructors and conversions (MajorMinorSymFourthOrderTensorValue)
###############################################################

# The "symmetrized" 4th order identity also has the major symmetry.
"""
    one(::MajorMinorSymFourthOrderTensorValue{D,T}})

Returns the tensor `resᵢⱼₖₗ = δᵢₖδⱼₗ(δᵢⱼ + (1-δᵢⱼ)/2)`, the same as
`one(MinorSymFourthOrderTensorValue{D,T})`.

The scalar type `T2` of the result is `typeof(one(T)/2)`.
"""
@generated function one(::Type{<:MajorMinorSymFourthOrderTensorValue{D,T}}) where {D,T}
  S = typeof(one(T)/2)
  pairs = _sym_index_pairs(D)
  P = length(pairs)
  comps = Expr[]
  for p in 1:P
    i, j = pairs[p]
    for q in p:P
      k, l = pairs[q]
      push!(comps, :( (($i==$k && $j==$l) ?  ( $i==$j ? one($S) :  one($S)/2) : zero($S)) ))
    end
  end
  :( MajorMinorSymFourthOrderTensorValue{D,$S}($(comps...)) )
end

change_eltype(::Type{<:MajorMinorSymFourthOrderTensorValue{D}},::Type{T2}) where {D,T2} = MajorMinorSymFourthOrderTensorValue{D,T2}
change_eltype(::Type{MajorMinorSymFourthOrderTensorValue{D,T1,L}},::Type{T2}) where {D,T1,T2,L} = MajorMinorSymFourthOrderTensorValue{D,T2,L}

num_indep_components(::Type{<:MajorMinorSymFourthOrderTensorValue{D}}) where {D} = _major_minor_sym_length(D)

###############################################################
# VTK export (MajorMinorSymFourthOrderTensorValue)
###############################################################

function indep_components_names(::Type{<:MajorMinorSymFourthOrderTensorValue{A}}) where A
  pairs = _sym_index_pairs(A)
  P = length(pairs)
  if A>3
    name = ij -> "$(ij[1])$(ij[2])"
  else
    c_name = ["X", "Y", "Z"]
    name = ij -> c_name[ij[1]]*c_name[ij[2]]
  end
  return [ name(pairs[p])*name(pairs[q]) for p in 1:P for q in p:P ]
end
