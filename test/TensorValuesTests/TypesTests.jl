module TypesTests

using Gridap.TensorValues
using Test
using Gridap.Arrays: get_array
using StaticArrays
using LinearAlgebra: I

# Dense D×D×D×D array with the minor and major symmetries. Integer entries keep
# the symmetrization exact, so symmetric entries are equal, not only close.
function major_minor_sym_array(D, T=Float64)
  A = T.(rand(-9:9, D, D, D, D))
  C = similar(A)
  for i in 1:D, j in 1:D, k in 1:D, l in 1:D
    C[i,j,k,l] = A[i,j,k,l] + A[j,i,k,l] + A[i,j,l,k] + A[j,i,l,k] +
                 A[k,l,i,j] + A[l,k,i,j] + A[k,l,j,i] + A[l,k,j,i]
  end
  C
end

# Constructors (TensorValue)

a = SMatrix{2,2}(1,2,3,4)
t = TensorValue(a)
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]
@test_throws MethodError convert(SMatrix{1,2,Int},t)
@test convert(SMatrix{2,2,Int},t) === SArray(t)
@test convert(MMatrix{2,2,Int},t) == MArray(t)
@test t === MultiValue(a)

a = MMatrix{2,2}(1,2,3,4)
t = TensorValue(a)
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]
@test t === MultiValue(a)

t = TensorValue{2}((1,2,3,4))
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]

t = TensorValue{2}(1,2,3,4)
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]

t = TensorValue(1,2,3,4)
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]

t = TensorValue((1,2,3,4))
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]

t = TensorValue{1}(10)
@test isa(t,TensorValue{1,1,Int})
@test convert(SMatrix{1,1,Int},t) == 10*ones(1,1)

t = TensorValue{1}((10,))
@test isa(t,TensorValue{1,1,Int})
@test convert(SMatrix{1,1,Int},t) == 10*ones(1,1)

t = TensorValue(1,2.0,3,4)
@test isa(t,TensorValue{2,2,Float64})
@test convert(SMatrix{2,2,Float64},t) == [1 3;2 4]
@test convert(SMatrix{2,2,Float64},t) ===SMatrix(t)
@test convert(MMatrix{2,2,Float64},t) == MMatrix(t)

t = TensorValue{2}(1,2.0,3,4)
@test isa(t,TensorValue{2,2,Float64})
@test convert(SMatrix{2,2,Float64},t) == [1 3;2 4]

t = TensorValue{2,2}(1,2.0,3,4)
@test isa(t,TensorValue{2,2,Float64})
@test convert(SMatrix{2,2,Float64},t) == [1 3;2 4]

t = TensorValue{2,2,Int}(1,2.0,3,4)
@test isa(t,TensorValue{2,2,Int})
@test convert(SMatrix{2,2,Int},t) == [1 3;2 4]

a = [11.0 21.0; 12.0 22.0]
@test isa(a,AbstractArray{Float64,2})
t = convert(TensorValue{2,2,Float64},a)
@test  t == TensorValue{2,2,Float64,3}(11, 12, 21, 22)
t = convert(TensorValue{2,2,Float32},a)
@test  t == TensorValue{2,2,Float32,3}(11, 12, 21, 22)
m = convert(MMatrix{2,2,Float64},t)
@test m == MMatrix{2}(11.0, 12.0, 21.0, 22.0)
u = convert(NTuple{4,Float64},t)
@test u == tuple(11.0, 12.0, 21.0, 22.0)

v = (VectorValue(1.0,2.0),VectorValue(3.0,4.0),VectorValue(5.0,6.0))
t = TensorValues.tensor_from_columns(v...)
@test isa(t,TensorValue{2,3,Float64})
@test t == TensorValue{2,3,Float64}(1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
t = TensorValues.tensor_from_rows(v...)
@test isa(t,TensorValue{3,2,Float64})
@test t == TensorValue{3,2,Float64}(1.0, 3.0, 5.0, 2.0, 4.0, 6.0)

# Constructors (SymTensorValue)

s = SymTensorValue( (11,21,22) )
@test isa(s,SymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},s) == [11 21;21 22]
@test_throws MethodError convert(SMatrix{1,2,Int},s)

s = SymTensorValue(11,21,22)
@test isa(s,SymTensorValue{2,Int})
@test convert(SMatrix{2,2,Float64},s) == [11.0 21.0;21.0 22.0]

s = SymTensorValue{2}( (11,21,22) )
@test isa(s,SymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},s) == [11 21;21 22]

s = SymTensorValue{2}(11,21,22)
@test isa(s,SymTensorValue{2,Int})
@test convert(SMatrix{2,2,Float64},s) == [11.0 21.0;21.0 22.0]

s = SymTensorValue{2,Int}( (11,21,22) )
@test isa(s,SymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},s) == [11 21;21 22]

s = SymTensorValue{2,Float64}(11,21,22)
@test isa(s,SymTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},s) == [11.0 21.0;21.0 22.0]

s = SymTensorValue{0,Int}( () )
@test isa(s,SymTensorValue{0,Int})
@test convert(SMatrix{0,0,Int},s) == Array{Any,2}(undef,0,0)

s = SymTensorValue{0,Int}()
@test isa(s,SymTensorValue{0,Int})
@test convert(SMatrix{0,0,Int},s) == Array{Any,2}(undef,0,0)

s = SymTensorValue(11,21.0,22)
@test isa(s,SymTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},s) == [11.0 21.0;21.0 22.0]

s = SymTensorValue{2}(11,21.0,22)
@test isa(s,SymTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},s) == [11.0 21.0;21.0 22.0]

s = SymTensorValue{2,Int}(11,21.0,22)
@test isa(s,SymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},s) == [11.0 21.0;21.0 22.0]

a = [11.0 21.0; NaN 22.0]
@test isa(a,AbstractArray{Float64,2})
@test convert(SymTensorValue{2,Float64},a) == SymTensorValue{2,Float64,3}(11.0, 21.0, 22.0)

# Constructors (SymTracelessTensorValue)
q_none = SymTracelessTensorValue{0, Int, 0}()
q = SymTracelessTensorValue()
@test q == q_none
q = SymTracelessTensorValue{0}()
@test q == q_none
q = SymTracelessTensorValue{0}()
@test q == q_none
q = SymTracelessTensorValue(Tuple{}())
@test q == q_none
q = SymTracelessTensorValue{0}(Tuple{}())
@test q == q_none

q_zero = SymTracelessTensorValue{1,Int}(NTuple{0,Int}())
q = SymTracelessTensorValue{1}(Tuple{}())
@test q == q_zero
q = SymTracelessTensorValue{1,Int}(Tuple{}())
@test q == q_zero

q = rand(SymTracelessTensorValue{0,Int})
@test eltype(q) == Int
@test eltype(typeof(q)) == Int

q = SymTracelessTensorValue( (11,21) )
@test isa(q,SymTracelessTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [11 21;21 -11]
@test_throws MethodError convert(SMatrix{1,2,Int},q)

q = SymTracelessTensorValue{2,Int,3}( (11,21) )
@test isa(q,SymTracelessTensorValue{2,Int,3})
@test convert(SMatrix{2,2,Int},q) == [11 21;21 -11]

q = SymTracelessTensorValue{2,Int,3}(11,21)
@test isa(q,SymTracelessTensorValue{2,Int,3})
@test convert(SMatrix{2,2,Int},q) == [11 21;21 -11]

q = SymTracelessTensorValue(11,21)
@test isa(q,SymTracelessTensorValue{2,Int})
@test convert(SMatrix{2,2,Float64},q) == [11.0 21.0;21.0 -11.0]

q = SymTracelessTensorValue{2}( (11,21) )
@test isa(q,SymTracelessTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [11 21;21 -11]

q = SymTracelessTensorValue{2}(11,21)
@test isa(q,SymTracelessTensorValue{2,Int})
@test convert(SMatrix{2,2,Float64},q) == [11.0 21.0;21.0 -11.0]

q = SymTracelessTensorValue{2,Int}( (11,21) )
@test isa(q,SymTracelessTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [11 21;21 -11]

q = SymTracelessTensorValue{2,Float64}(11,21)
@test isa(q,SymTracelessTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},q) == [11.0 21.0;21.0 -11.0]

q = SymTracelessTensorValue{0,Int}( () )
@test isa(q,SymTracelessTensorValue{0,Int})
@test convert(SMatrix{0,0,Int},q) == Array{Any,2}(undef,0,0)

q = SymTracelessTensorValue{0,Int}()
@test isa(q,SymTracelessTensorValue{0,Int})
@test convert(SMatrix{0,0,Int},q) == Array{Any,2}(undef,0,0)

q = SymTracelessTensorValue{1,Int}( () )
@test isa(q,SymTracelessTensorValue{1,Int})
@test convert(SMatrix{1,1,Int},q) == zeros(Int,1,1)

q = SymTracelessTensorValue{1,Int}()
@test isa(q,SymTracelessTensorValue{1,Int})
@test convert(SMatrix{1,1,Int},q) == zeros(Int,1,1)

q = SymTracelessTensorValue(11,21.0)
@test isa(q,SymTracelessTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},q) == [11.0 21.0;21.0 -11.0]

q = SymTracelessTensorValue{2}(11,21.0)
@test isa(q,SymTracelessTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},q) == [11.0 21.0;21.0 -11.0]

q = SymTracelessTensorValue{2,Int}(11,21.0)
@test isa(q,SymTracelessTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [11.0 21.0;21.0 -11.0]

a = [11.0 21.0; NaN NaN]
@test isa(a,AbstractArray{Float64,2})
t = convert(SymTracelessTensorValue{2,Float64},a)
@test  t == SymTracelessTensorValue{2,Float64,3}(11.0, 21.0)
m = convert(MMatrix{2,2,Float64},t)
@test m == MMatrix{2}(11.0, 21.0, 21.0, -11.0)
u = convert(NTuple{3,Float64},t)
@test u == tuple(11.0, 21.0, -11.0)

# Constructors (SkewSymTensorValue)

q_none = SkewSymTensorValue{0, Int, 0}()
q = SkewSymTensorValue()
@test q == q_none
q = SkewSymTensorValue{0}()
@test q == q_none
q = SkewSymTensorValue(Tuple{}())
@test q == q_none
q = SkewSymTensorValue{0}(Tuple{}())
@test q == q_none

q_zero = SkewSymTensorValue{1,Int}(NTuple{0,Int}())
q = SkewSymTensorValue{1}()
@test q == q_zero
q = SkewSymTensorValue{1}(Tuple{}())
@test q == q_zero
q = SkewSymTensorValue{1,Int}(Tuple{}())
@test q == q_zero

q = rand(SkewSymTensorValue{0,Int})
@test eltype(q) == Int
@test eltype(typeof(q)) == Int

q = SkewSymTensorValue( (12,) )
@test isa(q,SkewSymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [0 12;-12 0]
@test_throws MethodError convert(SMatrix{1,2,Int},q)

q = SkewSymTensorValue{2,Int,1}( (12,) )
@test isa(q,SkewSymTensorValue{2,Int,1})
@test convert(SMatrix{2,2,Int},q) == [0 12;-12 0]

q = SkewSymTensorValue{2,Int,1}(12)
@test isa(q,SkewSymTensorValue{2,Int,1})
@test convert(SMatrix{2,2,Int},q) == [0 12;-12 0]

q = SkewSymTensorValue( (12.,13,23) )
@test isa(q,SkewSymTensorValue{3,Float64})
@test convert(SMatrix{3,3,Int},q) == [0 12 13; -12 0 23; -13 -23 0]

q = SkewSymTensorValue(12)
@test isa(q,SkewSymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [0 12;-12 0]

q = SkewSymTensorValue{3}( (12.,13,23) )
@test isa(q,SkewSymTensorValue{3,Float64})
@test convert(SMatrix{3,3,Int},q) == [0 12 13; -12 0 23; -13 -23 0]

q = SkewSymTensorValue{2}( 12 )
@test isa(q,SkewSymTensorValue{2,Int})
@test convert(SMatrix{2,2,Int},q) == [0 12;-12 0]

q = SkewSymTensorValue{3,Int}( (12.,13,23) )
@test isa(q,SkewSymTensorValue{3,Int})
@test convert(SMatrix{3,3,Int},q) == [0 12 13; -12 0 23; -13 -23 0]

q = SkewSymTensorValue{2,Float64}(12)
@test isa(q,SkewSymTensorValue{2,Float64})
@test convert(SMatrix{2,2,Int},q) == [0 12;-12 0]

q = SkewSymTensorValue{3,Int,3}( (12.,13,23) )
@test isa(q,SkewSymTensorValue{3,Int,3})
@test convert(SMatrix{3,3,Int},q) == [0 12 13; -12 0 23; -13 -23 0]

q = SkewSymTensorValue{0,Int}( () )
@test isa(q,SkewSymTensorValue{0,Int})
@test convert(SMatrix{0,0,Int},q) == Array{Any,2}(undef,0,0)

q = SkewSymTensorValue{0,Int}()
@test isa(q,SkewSymTensorValue{0,Int})
@test convert(SMatrix{0,0,Int},q) == Array{Any,2}(undef,0,0)

q = SkewSymTensorValue{1,Int}( () )
@test isa(q,SkewSymTensorValue{1,Int})
@test convert(SMatrix{1,1,Int},q) == zeros(Int,1,1)

q = SkewSymTensorValue{1,Int}()
@test isa(q,SkewSymTensorValue{1,Int})
@test convert(SMatrix{1,1,Int},q) == zeros(Int,1,1)

q = SkewSymTensorValue(12.0)
@test isa(q,SkewSymTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},q) == [0. 12.;-12. 0.]

q = SkewSymTensorValue{2}(12.0)
@test isa(q,SkewSymTensorValue{2,Float64})
@test convert(SMatrix{2,2,Float64},q) == [0. 12.;-12. 0.]

q = SkewSymTensorValue{2,Int}(12.)
@test isa(q,SkewSymTensorValue{2,Int})
@test convert(SMatrix{2,2,Float64},q) == [0 12.;-12. 0]

a = [NaN 12.0; NaN NaN]
@test isa(a,AbstractArray{Float64,2})
t = convert(SkewSymTensorValue{2,Float64},a)
@test  t == SkewSymTensorValue{2,Float64,3}(12.0)
m = convert(MMatrix{2,2,Float64},t)
@test m == MMatrix{2}(0, -12.0, 12.0, 0)
u = convert(NTuple{1,Float64},t)
@test u == tuple(12.0)

# Constructors (SymFourthOrderTensorValue)

s = SymFourthOrderTensorValue( (1111,1121,1122, 2111,2121,2122, 2211,2221,2222) )
@test isa(s,SymFourthOrderTensorValue{2,Int})
@test Tuple(s) == (1111,1121,1122, 2111,2121,2122, 2211,2221,2222)

s = SymFourthOrderTensorValue(1111,2111,2211, 1121,2121,2221, 1122,2122,2222)
@test isa(s,SymFourthOrderTensorValue{2,Int})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

s = SymFourthOrderTensorValue{2}( (1111,2111,2211, 1121,2121,2221, 1122,2122,2222) )
@test isa(s,SymFourthOrderTensorValue{2,Int})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

s = SymFourthOrderTensorValue{2}(1111,2111,2211, 1121,2121,2221, 1122,2122,2222)
@test isa(s,SymFourthOrderTensorValue{2,Int})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

s = SymFourthOrderTensorValue{2,Int}( (1111,2111,2211, 1121,2121,2221, 1122,2122,2222) )
@test isa(s,SymFourthOrderTensorValue{2,Int})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

s = SymFourthOrderTensorValue{2,Float64}(1111,2111,2211, 1121,2121,2221, 1122,2122,2222)
@test isa(s,SymFourthOrderTensorValue{2,Float64})
@test Tuple(s) == (1111.0,2111.0,2211.0, 1121.0,2121.0,2221.0, 1122.0,2122.0,2222.0)

s = SymFourthOrderTensorValue{0,Int}( () )
@test isa(s,SymFourthOrderTensorValue{0,Int})
@test Tuple(s) == ()

s = SymFourthOrderTensorValue{0,Int}()
@test isa(s,SymFourthOrderTensorValue{0,Int})
@test Tuple(s) == ()

s = SymFourthOrderTensorValue(1111,2111,2211.0, 1121,2121.0,2221, 1122,2122,2222)
@test isa(s,SymFourthOrderTensorValue{2,Float64})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

s = SymFourthOrderTensorValue{2}(1111,2111,2211.0, 1121,2121.0,2221, 1122,2122,2222)
@test isa(s,SymFourthOrderTensorValue{2,Float64})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

s = SymFourthOrderTensorValue{2,Int}(1111,2111,2211.0, 1121,2121.0,2221, 1122,2122,2222)
@test isa(s,SymFourthOrderTensorValue{2,Int})
@test Tuple(s) == (1111,2111,2211, 1121,2121,2221, 1122,2122,2222  )

# Constructors (MajorMinorSymFourthOrderTensorValue)

# 2D: pairs (1,1),(1,2),(2,2); the upper triangle of the 3×3 matrix of pairs
comps = (1111, 1112, 1122, 1212, 1222, 2222)
for s in (MajorMinorSymFourthOrderTensorValue(comps), MajorMinorSymFourthOrderTensorValue(comps...),
          MajorMinorSymFourthOrderTensorValue{2}(comps), MajorMinorSymFourthOrderTensorValue{2}(comps...),
          MajorMinorSymFourthOrderTensorValue{2,Int}(comps), MajorMinorSymFourthOrderTensorValue{2,Int,6}(comps))
  @test isa(s, MajorMinorSymFourthOrderTensorValue{2,Int,6})
  @test s.data == comps
end
@test isa(MajorMinorSymFourthOrderTensorValue{2,Float64}(comps...), MajorMinorSymFourthOrderTensorValue{2,Float64,6})
@test isa(MajorMinorSymFourthOrderTensorValue(1111, 1112, 1122, 1212, 1222, 2222.0), MajorMinorSymFourthOrderTensorValue{2,Float64,6})

s = MajorMinorSymFourthOrderTensorValue(comps)
for (i,j,k,l) in ((1,1,1,1), (1,1,1,2), (1,1,2,2), (1,2,1,2), (1,2,2,2), (2,2,2,2))
  v = 1000i + 100j + 10k + l
  # the stored component and all the components it stands for
  @test s[i,j,k,l] == s[j,i,k,l] == s[i,j,l,k] == s[j,i,l,k] == v
  @test s[k,l,i,j] == s[l,k,i,j] == s[k,l,j,i] == s[l,k,j,i] == v
end

@test isa(MajorMinorSymFourthOrderTensorValue(), MajorMinorSymFourthOrderTensorValue{0,Int,0})
@test isa(MajorMinorSymFourthOrderTensorValue{0}(), MajorMinorSymFourthOrderTensorValue{0,Int,0})
@test isa(MajorMinorSymFourthOrderTensorValue{0,Float64}(), MajorMinorSymFourthOrderTensorValue{0,Float64,0})
@test isa(MajorMinorSymFourthOrderTensorValue(5), MajorMinorSymFourthOrderTensorValue{1,Int,1})
@test isa(MajorMinorSymFourthOrderTensorValue(Tuple(1:21)), MajorMinorSymFourthOrderTensorValue{3,Int,21})

# a number of components that is not P(P+1)/2 with P = D(D+1)/2
@test_throws Exception MajorMinorSymFourthOrderTensorValue(1,2,3)
@test_throws Exception MajorMinorSymFourthOrderTensorValue(Tuple(1:9))

# Like the other tensor types, only the stored components are read: (i,j) ≤ (k,l)
A = zeros(2,2,2,2)
A[1,1,2,2] = 1.0
A[2,2,1,1] = 2.0
s = MajorMinorSymFourthOrderTensorValue(A)
@test s[1,1,2,2] == s[2,2,1,1] == 1.0

# Constructors (VectorValue)

a = SVector(1)
g = VectorValue(a)
@test isa(g,VectorValue{1,Int})
@test convert(SVector{1,Int},g) == [1,]
@test_throws MethodError convert(SVector{2,Int},g)
@test convert(SVector{1,Int},g) === SArray(g)
@test convert(MVector{1,Int},g) ==  MArray(g)
@test g === MultiValue(a)

a = SVector(1,2,3,4)
g = VectorValue(a)
@test isa(g,VectorValue{4,Int})
@test convert(SVector{4,Int},g) == [1,2,3,4]

a = MVector(1,2,3,4)
g = VectorValue(a)
@test isa(g,VectorValue{4,Int})
@test convert(MVector{4,Int},g) == [1,2,3,4]
@test g === MultiValue(a)

g = VectorValue{4}((1,2,3,4))
@test isa(g,VectorValue{4,Int})
@test convert(SVector{4,Int},g) == [1,2,3,4]

g = VectorValue{1}((1,))
@test isa(g,VectorValue{1,Int})
@test convert(SVector{1,Int},g) == [1,]

g = VectorValue{0,Int}(())
@test isa(g,VectorValue{0,Int})
@test convert(SVector{0,Int},g) == []

g = VectorValue{4}(1,2,3,4)
@test isa(g,VectorValue{4,Int})
@test convert(SVector{4,Int},g) == [1,2,3,4]

g = VectorValue{1}(1)
@test isa(g,VectorValue{1,Int})
@test convert(SVector{1,Int},g) == [1,]

g = VectorValue{1,Float64}(1)
@test isa(g,VectorValue{1,Float64})
@test convert(SVector{1,Float64},g) == [1,]

g = VectorValue{0,Int}()
@test isa(g,VectorValue{0,Int})
@test convert(SVector{0,Int},g) == []

g = VectorValue{4,Float64}((1,2,3,4))
@test isa(g,VectorValue{4,Float64})
@test convert(SVector{4,Float64},g) == [1,2,3,4]

g = VectorValue{4,Float64}(1,2,3,4)
@test isa(g,VectorValue{4,Float64})
@test convert(SVector{4,Float64},g) == [1,2,3,4]

g = VectorValue(1,2,3,4)
@test isa(g,VectorValue{4,Int})
@test convert(SVector{4,Int},g) == [1,2,3,4]

g = VectorValue((1,2,3,4))
@test isa(g,VectorValue{4,Int})
@test convert(SVector{4,Int},g) == [1,2,3,4]

g = VectorValue(1)
@test isa(g,VectorValue{1,Int})
@test convert(SVector{1,Int},g) == [1,]

g = VectorValue(1.0,2,3.0,4)
@test isa(g,VectorValue{4,Float64})
@test convert(SVector{4,Float64},g) == [1,2,3,4]

g = VectorValue{4}(1.0,2,3.0,4)
@test isa(g,VectorValue{4,Float64})
@test convert(SVector{4,Float64},g) == [1,2,3,4]

g = VectorValue{4,Int}(1.0,2,3.0,4)
@test isa(g,VectorValue{4,Int})
@test convert(SVector{4,Int},g) == [1,2,3,4]

g = VectorValue((1.0,2,3.0,4))
@test isa(g,VectorValue{4,Float64})
@test convert(SVector{4,Float64},g) == [1,2,3,4]

a = [1.0, 2.0]
@test isa(a,AbstractArray{Float64,1})
t = convert(VectorValue{2,Float64},a)
@test  t == VectorValue{2,Float64}(1.0, 2.0)
m = convert(MVector{2,Float64},t)
@test m == MVector{2}(1.0, 2.0)
u = convert(NTuple{2,Float64},t)
@test u == tuple(1.0, 2.0)

# Initializers

z = zero(TensorValue{3,3,Int,9})
z2= zero(z)
@test z == z2
@test isa(z,TensorValue{3,3,Int,9})
@test convert(SMatrix{3,3,Int},z) == zeros(Int,(3,3))

z = zero(SymTensorValue{3,Int})
z2= zero(z)
@test z == z2
@test isa(z,SymTensorValue{3,Int,6})
@test convert(SMatrix{3,3,Int},z) == zeros(Int,(3,3))

z = zero(SymTracelessTensorValue{3,Int})
z2= zero(z)
@test z == z2
@test isa(z,SymTracelessTensorValue{3,Int,6})
@test convert(SMatrix{3,3,Int},z) == zeros(Int,(3,3))

z = zero(ThirdOrderTensorValue{3,3,3,Int,27})
z2= zero(z)
@test z == z2
@test isa(z,ThirdOrderTensorValue{3,3,3,Int,27})
@test Tuple(z) == Tuple(zeros(Int,(27)))

z = zero(SymFourthOrderTensorValue{2,Int})
z2= zero(z)
@test z == z2
@test isa(z,SymFourthOrderTensorValue{2,Int,9})
@test Tuple(z) == Tuple(zeros(Int,(9)))

z = zero(HighOrderTensorValue{Tuple{3,3,3,3},Int,4,81})
z2= zero(z)
@test z == z2
@test isa(z,HighOrderTensorValue{Tuple{3,3,3,3},Int,4,81})
@test Tuple(z) == Tuple(zeros(Int,(81)))

z = zero(VectorValue{3,Int})
z2= zero(z)
@test z == z2
@test isa(z,VectorValue{3,Int})
@test convert(SVector{3,Int},z) == zeros(Int,3)

z = one(TensorValue{3,3,Int,9})
@test isa(z,TensorValue{3,3,Int,9})
@test convert(SMatrix{3,3,Int},z) == [1 0 0; 0 1 0; 0 0 1]
s = one(z)
@test convert(SMatrix{3,3,Int},s) == [1 0 0; 0 1 0; 0 0 1]

z = one(TensorValue{2,3,Int,6})
@test isa(z,TensorValue{2,3,Int,6})
@test convert(SMatrix{2,3,Int},z) == [1 0 0; 0 1 0]

z = one(SymFourthOrderTensorValue{2,Int})
@test isa(z,SymFourthOrderTensorValue{2})
@test Tuple(z) == (1.,0.,0., 0.,0.5,0., 0.,0.,1.)

r = rand(VectorValue{3,Int})
@test isa(r,VectorValue{3,Int})
@test r ≠ rand(typeof(r))

r = rand(TensorValue{3,3,Int})
@test isa(r,TensorValue{3,3,Int,9})
@test r ≠ rand(typeof(r))

r = rand(ThirdOrderTensorValue{3,3,3,Int})
@test isa(r,ThirdOrderTensorValue{3,3,3,Int,27})
@test r ≠ rand(typeof(r))

r = rand(SymTensorValue{3,Int})
@test isa(r,SymTensorValue{3,Int,6})
@test r ≠ rand(typeof(r))

r = rand(SymTracelessTensorValue{3,Int})
@test isa(r,SymTracelessTensorValue{3,Int,6})
@test r ≠ rand(typeof(r))

r = rand(SymFourthOrderTensorValue{3,Int})
@test isa(r,SymFourthOrderTensorValue{3,Int,36})
@test r ≠ rand(typeof(r))

r = rand(HighOrderTensorValue{Tuple{3,3,3,3},Int})
@test isa(r,HighOrderTensorValue{Tuple{3,3,3,3},Int,4,81})
@test r ≠ rand(typeof(r))

for D in 1:3
  @test get_array(one(MajorMinorSymFourthOrderTensorValue{D,Float64})) == get_array(one(SymFourthOrderTensorValue{D,Float64}))
  @test isa(one(MajorMinorSymFourthOrderTensorValue{D,Int}), MajorMinorSymFourthOrderTensorValue{D,Float64})
  @test iszero(zero(MajorMinorSymFourthOrderTensorValue{D,Int}))
  r = rand(MajorMinorSymFourthOrderTensorValue{D,Float64})
  @test isa(r, MajorMinorSymFourthOrderTensorValue{D,Float64})
  @test get_array(r) ≈ permutedims(get_array(r), (3,4,1,2))
end

# Conversions

a = @SVector ones(Int,3)
b = convert(VectorValue{3,Int},a)
@test isa(b,VectorValue{3,Int})

a = ones(Int,3)
b = convert(VectorValue{3,Int},a)
@test isa(b,VectorValue{3,Int})

ab = Vector(b)
@test ab isa Vector{Int}
@test ab == a
ab = Vector{Float64}(b)
@test ab isa Vector{Float64}
@test ab == a

a = ones(Int,1)
b = convert(VectorValue{1,Int},a)
@test isa(b,VectorValue{1,Int})

a = (1,2,2,1,3,2)
V = TensorValue{3,2,Int,6}
b = convert(V,a)
@test isa(b,V)
b = V[a,a,a,]
@test isa(b,Vector{V})

a = ones(Int,(2,3))
b = convert(TensorValue{2,3,Int},a)
@test isa(b,TensorValue{2,3,Int})

ab = Matrix(b)
@test ab isa Matrix{Int}
@test ab == a
ab = Matrix{Float64}(b)
@test ab isa Matrix{Float64}
@test ab == a

a = (11,21,22)
V = SymTensorValue{2,Int,3}
b = convert(V,a)
@test isa(b,V)
b = V[a,a,a,]
@test isa(b,Vector{V})

a = (11,21)
V = SymTracelessTensorValue{2,Int,3}
b = convert(V,a)
@test isa(b,V)
b = V[a,a,a]
@test isa(b,Vector{V})

a = ones(Int,(2,3,1))
b = convert(ThirdOrderTensorValue{2,3,1,Int},a)
@test isa(b,ThirdOrderTensorValue{2,3,1,Int})

ab = Array(b)
@test ab isa Array{Int}
@test ab == a
ab = Array{Float64}(b)
@test ab isa Array{Float64}
@test ab == a

a = (1111,1121,1122, 2111,2121,2122, 2211,2221,2222)
V = SymFourthOrderTensorValue{2,Int,9}
b = convert(V,a)
@test isa(b,V)
@test b[2,2,2,1] == 2221
@test b[2,2,1,2] == 2221
@test b[2,1,2,1] == 2121
@test b[1,2,2,1] == 2121
b = V[a,a,a,]
@test isa(b,Vector{V})

for D in 1:4
  A = major_minor_sym_array(D)
  s = MajorMinorSymFourthOrderTensorValue(A)
  @test isa(s, MajorMinorSymFourthOrderTensorValue{D,Float64})
  @test MajorMinorSymFourthOrderTensorValue{D}(A) == s
  @test MajorMinorSymFourthOrderTensorValue{D,Float64}(A) == s
  @test all(s[i,j,k,l] == A[i,j,k,l] for i in 1:D, j in 1:D, k in 1:D, l in 1:D)
  @test get_array(s) == A
  @test convert(SArray{Tuple{D,D,D,D},Float64}, s) == A
  @test convert(MArray{Tuple{D,D,D,D},Float64}, s) == A
  @test_throws BoundsError s[D+1,1,1,1]

  # Same entries as the tensor with the minor symmetries only
  m = convert(SymFourthOrderTensorValue{D,Float64}, s)
  @test isa(m, SymFourthOrderTensorValue{D,Float64})
  @test get_array(m) == A
  @test SymFourthOrderTensorValue(A) == m
end

a = ones(Int,(2,3,1,5))
b = convert(HighOrderTensorValue{Tuple{2,3,1,5},Int},a)
@test isa(b,HighOrderTensorValue{Tuple{2,3,1,5},Int})

# Misc operations on the type itself

V = VectorValue{3,Int}
@test length(V) == 3
@test size(V) == (3,)

V = VectorValue{3}
@test length(V) == 3
@test size(V) == (3,)

# Custom type printing

v = TensorValue{3,2,Float64}(1,2,3,4,5,6)
s = "(1.0, 2.0, 3.0, 4.0, 5.0, 6.0)"
@test string(v) == s

v = SymTensorValue{3,Int}(1, 0, 0, 1, 0, 1)
s = "(1, 0, 0, 1, 0, 1)"
@test string(v) == s

v = SymFourthOrderTensorValue{2,Int}(1111,1121,1122, 2111,2121,2122, 2211,2221,2222)
s = "(1111, 1121, 1122, 2111, 2121, 2122, 2211, 2221, 2222)"
@test string(v) == s

# Third order tensors

a = SArray{Tuple{2,2,2}}(1,2,3,4,5,6,7,8)
t = ThirdOrderTensorValue(a)
@test isa(t,ThirdOrderTensorValue{2,2,2,Int})
@test convert(SArray{Tuple{2,2,2},Int},t) === SArray(t)
@test convert(MArray{Tuple{2,2,2},Int},t) == MArray(t)
@test t === MultiValue(a)

t = ThirdOrderTensorValue(1,2,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Int})

t = ThirdOrderTensorValue{2}(1,2,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Int})

t = ThirdOrderTensorValue{2,2,2}(1,2,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Int})

t = ThirdOrderTensorValue{2,2,2,Float64}(1,2,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Float64})

t = ThirdOrderTensorValue(1,2.0,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Float64})

t = ThirdOrderTensorValue{2}(1,2.0,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Float64})

t = ThirdOrderTensorValue{2,2,2}(1,2.0,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Float64})

t = ThirdOrderTensorValue{2,2,2,Int}(1,2.0,3,4,5,6,7,8)
@test isa(t,ThirdOrderTensorValue{2,2,2,Int})

# FourthOrderTensorValue alias

a = SArray{Tuple{2,2,2,2}}(1:16...)
t = FourthOrderTensorValue(a)
@test isa(t,FourthOrderTensorValue{2,2,2,2,Int,16})
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Int,4,16})
@test t === MultiValue(a)
@test t === FourthOrderTensorValue(1:16...)
@test t === FourthOrderTensorValue(Tuple(1:16))
@test t === FourthOrderTensorValue{2}(1:16...)
@test t === FourthOrderTensorValue{2,2,2,2}(1:16...)
@test t === FourthOrderTensorValue{2,2,2,2,Int}(1:16...)
@test t === FourthOrderTensorValue{2,2,2,2,Int,16}(1:16...)

t = FourthOrderTensorValue(1,2.0,(3:16)...)
@test isa(t, FourthOrderTensorValue{2,2,2,2,Float64})

t = FourthOrderTensorValue{2,2,2,2,Float64}(1:16...)
@test isa(t, FourthOrderTensorValue{2,2,2,2,Float64})

t = FourthOrderTensorValue(reshape(1:16,2,2,2,2))
@test isa(t, FourthOrderTensorValue{2,2,2,2,Int})

t = FourthOrderTensorValue{2,1,3,2}(1:12...)
@test isa(t,FourthOrderTensorValue{2,1,3,2,Int,12})

t = zero(FourthOrderTensorValue{3,3,3,3,Int,81})
@test isa(t,FourthOrderTensorValue{3,3,3,3,Int,81})

# SymFourthOrderTensorValue alias

@test SymFourthOrderTensorValue === MinorSymFourthOrderTensorValue
a = SymFourthOrderTensorValue{2}(1:9...)
@test a isa MinorSymFourthOrderTensorValue{2,Int,9}
@test a == MinorSymFourthOrderTensorValue{2,Int}(Tuple(1:9))
@test SymFourthOrderTensorValue{2,Float64} === MinorSymFourthOrderTensorValue{2,Float64}

# Fourth order tensor

a = SArray{Tuple{2,2,2,2}}(1:16...)
t = HighOrderTensorValue(a)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Int})
@test convert(SArray{Tuple{2,2,2,2},Int},t) === SArray(t)
@test convert(MArray{Tuple{2,2,2,2},Int},t) == MArray(t)
@test t === MultiValue(a)

t = HighOrderTensorValue(Val(4),1:16...)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Int})

t = HighOrderTensorValue{Tuple{2,2,2,2}}(1:16...)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Int})

t = HighOrderTensorValue{Tuple{2,2,2,2},Float64}(1:16...)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Float64})

t = HighOrderTensorValue(Val(4),1,2.0,3:16...)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Float64})

t = HighOrderTensorValue{Tuple{2,2,2,2}}(1,2.0,3:16...)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Float64})

t = HighOrderTensorValue{Tuple{2,2,2,2},Int}(1.,2.0,3:16...)
@test isa(t,HighOrderTensorValue{Tuple{2,2,2,2},Int})


# mutable, Mutable, implicit convert

v = VectorValue(3,2,1)
m = mutable(v)
@test m == get_array(v) == SArray(v)
@test isa(m,MVector)

v = TensorValue{2,3}(1,2,3,4,5,6)
m = mutable(v)
@test m == get_array(v) == SArray(v)
@test isa(m,MMatrix)

v = SymTensorValue{2}(1,2,3)
m = mutable(v)
@test m == get_array(v) == SArray(v)
@test isa(m,MMatrix)

v = SymTracelessTensorValue{2}(1,2)
m = mutable(v)
@test m == get_array(v) == SArray(v)
@test isa(m,MMatrix)

v = ThirdOrderTensorValue{2,1,3}(1:6...)
m = mutable(v)
@test m == get_array(v) == SArray(v)
@test isa(m,MArray)

v = SymFourthOrderTensorValue{2}(1:9...)
m = mutable(v)
@test m == get_array(v)
@test isa(m,MArray)

v = HighOrderTensorValue{Tuple{2,1,3,1}}(1:6...)
m = mutable(v)
@test m == get_array(v) == SArray(v)
@test isa(m,MArray)

V = VectorValue{3,Int}
M = Mutable(V)
@test M == MVector{3,Int}
m = rand(M)
v = VectorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ] # convert test
@test M[ v ] == M[ m ] # convert test

V = TensorValue{3,3,Int}
M = Mutable(V)
@test M == MMatrix{3,3,Int,9}
m = rand(M)
v = TensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test M[ v ] == M[ m ]
@test V[ v ] == V[ m ]

V = SymTensorValue{3,Int}
M = Mutable(V)
@test M == MMatrix{3,3,Int,9}
m = rand(M)
v = SymTensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ]

V = SymTracelessTensorValue{3,Int}
M = Mutable(V)
@test M == MMatrix{3,3,Int,9}
m = rand(M)
v = SymTracelessTensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ]

V = SkewSymTensorValue{3,Int}
M = Mutable(V)
@test M == MMatrix{3,3,Int,9}
m = rand(M)
v = SkewSymTensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ]

V = ThirdOrderTensorValue{3,1,2,Int}
M = Mutable(V)
@test M == MArray{Tuple{3,1,2},Int,3,6}
m = rand(M)
v = ThirdOrderTensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ]
@test M[ v ] == M[ m ]

V = SymFourthOrderTensorValue{2,Int}
M = Mutable(V)
@test M == MArray{Tuple{2,2,2,2},Int,4,16}
m = zero(M)
v = SymFourthOrderTensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ]

V = HighOrderTensorValue{Tuple{3,1,2,1},Int}
M = Mutable(V)
@test M == MArray{Tuple{3,1,2,1},Int,4,6}
m = rand(M)
v = HighOrderTensorValue(m)
@test isa(v,V)
M2 = Mutable(v)
@test M == M2
@test V[ v ] == V[ m ]
@test M[ v ] == M[ m ]

@test_throws ErrorException Mutable(MultiValue) # @abstractmethod

# conversion with scalar for Tensors with exactly one physical component
v  = VectorValue(1)
t2 = TensorValue(1)
s  = SymTensorValue(1)
t3 = ThirdOrderTensorValue(1)
f  = SymFourthOrderTensorValue(1)
h5 = HighOrderTensorValue(Val(5),1)
@test Float64[ v ]  == [ 1. ]
@test Float64[ t2 ] == [ 1. ]
@test Float64[ s ]  == [ 1. ]
@test Float64[ t3 ] == [ 1. ]
@test Float64[ f ]  == [ 1. ]
@test Float64[ h5 ]  == [ 1. ]
@test VectorValue{1}[ 1 ] == [ v ]
@test TensorValue{1,1,Int,1}[ 1 ] == [ t2 ]
@test SymTensorValue{1,Int}[ 1 ] == [ s ]
@test ThirdOrderTensorValue{1,1,1,Int,1}[ 1 ] == [ t3 ]
@test SymFourthOrderTensorValue{1,Int}[ 1 ] == [ f ]
@test HighOrderTensorValue{Tuple{1,1,1,1,1},Int,5,1}[ 1 ] == [ h5 ]

v  = VectorValue(1,2)
st = SymTracelessTensorValue{1}()
sk = SkewSymTensorValue(1)
@test Float64[ st ] == [ 0. ]
@test_throws ErrorException Float64[ v ]
@test_throws ErrorException Float64[ sk ]
@test_throws ErrorException VectorValue{2,Int,2}[ 1 ]
@test_throws ErrorException SymTracelessTensorValue{1,Int,0}[ 1 ]
@test_throws ErrorException SkewSymTensorValue{1,Int,1}[ 1 ]
@test_throws ErrorException HighOrderTensorValue{Tuple{1,2,1,1},Int,2}[ 1 ]

# component number APIs
@test num_components(Int) == 1
@test num_components(Float64) == 1
@test num_components(1.0) == 1
@test num_components(1) == 1
@test num_components(VectorValue{3,Float64}) == 3
@test num_components(AbstractSymTensorValue{2}) == 4
@test num_components(VectorValue(1,2,3)) == 3
@test num_components(TensorValue(1,2,3,4)) == 4
@test num_components(SymTensorValue(1,2,3)) == 4
@test num_components(SymTracelessTensorValue(1,2)) == 4
@test num_components(ThirdOrderTensorValue(111,112,121,122,211,212,221,222)) == 8
@test num_components(SymFourthOrderTensorValue(1111,1121,1122, 2111,2121,2122, 2211,2221,2222)) == 16
@test num_components(HighOrderTensorValue{Tuple{2,3,1,5}}) == 2*3*1*5

@test num_indep_components(Int) == 1
@test num_indep_components(Float64) == 1
@test num_indep_components(1.0) == 1
@test num_indep_components(1) == 1
@test num_indep_components(VectorValue{0}) == 0
@test num_indep_components(VectorValue{3}) == 3
@test num_indep_components(VectorValue(1,2,3)) == 3
@test num_indep_components(TensorValue{2,2}) == 4
@test num_indep_components(TensorValue(1,2,3,4)) == 4
@test num_indep_components(SymTensorValue{0}) == 0
@test num_indep_components(SymTensorValue{2}) == 3
@test num_indep_components(SymTensorValue(1,2,3)) == 3
@test num_indep_components(SymTracelessTensorValue{0}) == 0
@test num_indep_components(SymTracelessTensorValue{1}) == 0
@test num_indep_components(SymTracelessTensorValue{2}) == 2
@test num_indep_components(SymTracelessTensorValue(1,2)) == 2
@test num_indep_components(ThirdOrderTensorValue{2,2,2}) == 8
@test num_indep_components(ThirdOrderTensorValue(111,112,121,122,211,212,221,222)) == 8
@test num_indep_components(SymFourthOrderTensorValue{2}) == 9
@test num_indep_components(SymFourthOrderTensorValue(1111,1121,1122, 2111,2121,2122, 2211,2221,2222)) == 9
@test num_indep_components(HighOrderTensorValue{Tuple{2,3,1,5}}) == 2*3*1*5

for (D, L) in ((0,0), (1,1), (2,6), (3,21), (4,55))
  @test num_indep_components(MajorMinorSymFourthOrderTensorValue{D}) == L
  @test num_components(MajorMinorSymFourthOrderTensorValue{D}) == D^4
  @test isa(zero(MajorMinorSymFourthOrderTensorValue{D,Float64}), MajorMinorSymFourthOrderTensorValue{D,Float64,L})
end

@test_throws ErrorException num_components(VectorValue)
@test_throws ErrorException num_components(TensorValue)
@test_throws ErrorException num_components(TensorValue{2})
@test_throws ErrorException num_components(AbstractSymTensorValue)
@test_throws ErrorException num_components(SymTensorValue)
@test_throws ErrorException num_components(SymTracelessTensorValue)
@test_throws ErrorException num_components(ThirdOrderTensorValue{2,2})
@test_throws ErrorException num_components(SymFourthOrderTensorValue)
@test_throws ErrorException num_indep_components(VectorValue)
@test_throws ErrorException num_indep_components(TensorValue)
@test_throws ErrorException num_indep_components(TensorValue{2})
@test_throws ErrorException num_indep_components(AbstractSymTensorValue{2})
@test_throws ErrorException num_indep_components(SymTensorValue)
@test_throws ErrorException num_indep_components(SymTracelessTensorValue)
@test_throws ErrorException num_indep_components(ThirdOrderTensorValue{2,2})
@test_throws ErrorException num_indep_components(SymFourthOrderTensorValue)
@test_throws ErrorException num_indep_components(HighOrderTensorValue)

# To vizualise component names:
# tt = TensorValue(1:4...)
# for ci in CartesianIndices(tt)
#   di = tt[ci] # di = data_index(tt,Tuple(ci)...)
#   println(di, " ", indep_components_names(tt)[di]," ", ci)
# end
@test indep_components_names(VectorValue{3}) == ["X","Y","Z"]
@test indep_components_names(VectorValue{4}) == ["1","2","3","4"]
@test indep_components_names(TensorValue{2,2}) == ["XX","YX","XY","YY"]
@test indep_components_names(TensorValue{2,4}) == ["11","21","12","22","13","23","14","24"]
@test indep_components_names(SymTensorValue{2}) == ["XX","XY","YY"]
@test indep_components_names(SymTensorValue{4}) == ["11","12","13","14","22","23","24","33","34","44"]
@test indep_components_names(SymTracelessTensorValue{2}) == ["XX","XY","YY"]
@test indep_components_names(SymTracelessTensorValue{4}) == ["11","12","13","14","22","23","24","33","34","44"]
@test indep_components_names(SkewSymTensorValue{2}) == ["XY"]
@test indep_components_names(SkewSymTensorValue{3}) == ["XY", "XZ", "YZ"]
@test indep_components_names(ThirdOrderTensorValue{2,2,1}) == ["XXX","YXX","XYX","YYX"]
@test indep_components_names(ThirdOrderTensorValue{1,4,1}) == ["111","121","131","141"]
@test indep_components_names(SymFourthOrderTensorValue{2}) == [
 "XXXX", "XXXY", "XXYY", "XYXX", "XYXY", "XYYY", "YYXX", "YYXY", "YYYY"
]
@test indep_components_names(MajorMinorSymFourthOrderTensorValue{2}) == ["XXXX","XXXY","XXYY","XYXY","XYYY","YYYY"]
@test length(indep_components_names(MajorMinorSymFourthOrderTensorValue{3})) == 21
@test indep_components_names(MajorMinorSymFourthOrderTensorValue{4})[1:2] == ["1111","1112"]
@test indep_components_names(HighOrderTensorValue{Tuple{1,2,2,1}}) == ["XXXX","XYXX","XXYX","XYYX"]
@test indep_components_names(HighOrderTensorValue{Tuple{1,1,4,1}}) == ["1111","1121","1131","1141"]
V = MultiValue{Tuple{3,4},Int,2,5}
warn_log = "indep_components_names has not been implemented"
@test (@test_warn  warn_log indep_components_names(V)) == ["1","2","3","4","5"]

a = VectorValue(1,2,3,4)
@test change_eltype(a,Float64) == VectorValue{4,Float64}

a = TensorValue(1,2,3,4)
@test change_eltype(a,Float64) == TensorValue{2,2,Float64,4}
@test change_eltype(TensorValue{2,2,Float64},Int) == TensorValue{2,2,Int}

@test change_eltype(1,Float64) == Float64

a = TensorValue(1,2,3,4)
@test isa(Tuple(a),Tuple)
@test Tuple(a) == a.data

p = VectorValue(2,3)
t = diagonal_tensor(p)
@test t == TensorValue(2,0,0,3)

p = VectorValue(1,2,3)
t = diagonal_tensor(p)
@test t == TensorValue(1,0,0,0,2,0,0,0,3)

a = SymTensorValue(11,21,22)
@test change_eltype(a,Float64) == SymTensorValue{2,Float64,3}
@test change_eltype(SymTensorValue{2,Float64},Int) == SymTensorValue{2,Int}
@test isa(Tuple(a),Tuple)
@test Tuple(a) == a.data
b = Matrix{Int}(undef,2,2)
b[1,1] = a[1,1]
b[1,2] = a[1,2]
b[2,1] = a[2,1]
b[2,2] = a[2,2]
a = SymTensorValue(11,21,22)
bt = SymTensorValue{2,Int}(b)
@test all(bt .== a)

a = SymTracelessTensorValue(11,21)
@test change_eltype(a,Float64) == SymTracelessTensorValue{2,Float64,3}
@test change_eltype(SymTracelessTensorValue{2,Float64},Int) == SymTracelessTensorValue{2,Int}
@test isa(Tuple(a),Tuple)
@test Tuple(a) == a.data
b = Matrix{Int}(undef,2,2)
b[1,1] = a[1,1]
b[1,2] = a[1,2]
b[2,1] = a[2,1]
b[2,2] = a[2,2]
bt = SymTracelessTensorValue{2,Int}(b)
@test all(bt .== a)

a = SymFourthOrderTensorValue(1111,1121,1122, 2111,2121,2122, 2211,2221,2222)
@test change_eltype(a,Float64) == SymFourthOrderTensorValue{2,Float64,9}
@test change_eltype(SymFourthOrderTensorValue{2,Float64},Int) == SymFourthOrderTensorValue{2,Int}
@test isa(Tuple(a),Tuple)
@test Tuple(a) == a.data

@test change_eltype(MajorMinorSymFourthOrderTensorValue{3,Int,21}, Float64) == MajorMinorSymFourthOrderTensorValue{3,Float64,21}
@test change_eltype(MajorMinorSymFourthOrderTensorValue{3}, Float64) == MajorMinorSymFourthOrderTensorValue{3,Float64}
@test change_eltype(MajorMinorSymFourthOrderTensorValue(1,2,3,4,5,6), Float64) == MajorMinorSymFourthOrderTensorValue{2,Float64,6}

for V in (VectorValue, SymTensorValue, SkewSymTensorValue,
            SymTracelessTensorValue, SymFourthOrderTensorValue)

  VD = V{3,Float32}
  u = rand(VD)
  comp_basis = component_basis(VD)
  dual_basis_rpzs = representatives_of_componentbasis_dual(VD)
  @test comp_basis == component_basis(u)
  @test dual_basis_rpzs == representatives_of_componentbasis_dual(u)

  @test length(comp_basis) == length(dual_basis_rpzs) == num_indep_components(VD)
  @test eltype(comp_basis) <: VD
  @test eltype(dual_basis_rpzs) <: VD
  @test u ≈ sum( indep_comp_getindex(u,i) * Vi for (i,Vi) in enumerate(comp_basis) )
  @test u ≈ V( (u ⊙ Vi for Vi in dual_basis_rpzs)... )
end

for D in 1:3
  V = MajorMinorSymFourthOrderTensorValue{D,Float64}
  B = component_basis(V)
  Bd = representatives_of_componentbasis_dual(V)
  @test length(B) == length(Bd) == num_indep_components(V)
  @test [ bi ⊙ dj for bi in B, dj in Bd ] ≈ I
end

end # module TypesTests
