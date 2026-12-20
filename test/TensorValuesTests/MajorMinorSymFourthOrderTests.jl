module MajorMinorSymFourthOrderTests

using Test
using Gridap.TensorValues
using Gridap.Arrays: get_array
using LinearAlgebra
using StaticArrays
using Random

Random.seed!(1)

const MMSym4 = MajorMinorSymFourthOrderTensorValue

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

dense_double_contraction(A, B) =
  [ sum(A[i,j,m,n]*B[m,n,k,l] for m in axes(A,3), n in axes(A,4); init=zero(eltype(A)))
    for i in axes(A,1), j in axes(A,2), k in axes(B,3), l in axes(B,4) ]

has_major_symmetry(A) = A ≈ permutedims(A, (3,4,1,2))

@testset "number of components" begin
  for (D, L) in ((0,0), (1,1), (2,6), (3,21), (4,55))
    @test num_indep_components(MMSym4{D}) == L
    @test num_components(MMSym4{D}) == D^4
    @test isa(zero(MMSym4{D,Float64}), MMSym4{D,Float64,L})
  end
end

@testset "constructors" begin
  # 2D: pairs (1,1),(1,2),(2,2); the upper triangle of the 3×3 matrix of pairs
  comps = (1111, 1112, 1122, 1212, 1222, 2222)
  for s in (MMSym4(comps), MMSym4(comps...), MMSym4{2}(comps), MMSym4{2}(comps...),
            MMSym4{2,Int}(comps), MMSym4{2,Int,6}(comps))
    @test isa(s, MMSym4{2,Int,6})
    @test s.data == comps
  end
  @test isa(MMSym4{2,Float64}(comps...), MMSym4{2,Float64,6})
  @test isa(MMSym4(1111, 1112, 1122, 1212, 1222, 2222.0), MMSym4{2,Float64,6})

  s = MMSym4(comps)
  for (i,j,k,l) in ((1,1,1,1), (1,1,1,2), (1,1,2,2), (1,2,1,2), (1,2,2,2), (2,2,2,2))
    v = 1000i + 100j + 10k + l
    # the stored component and all the components it stands for
    @test s[i,j,k,l] == s[j,i,k,l] == s[i,j,l,k] == s[j,i,l,k] == v
    @test s[k,l,i,j] == s[l,k,i,j] == s[k,l,j,i] == s[l,k,j,i] == v
  end

  @test isa(MMSym4(), MMSym4{0,Int,0})
  @test isa(MMSym4{0}(), MMSym4{0,Int,0})
  @test isa(MMSym4{0,Float64}(), MMSym4{0,Float64,0})
  @test isa(MMSym4(5), MMSym4{1,Int,1})
  @test isa(MMSym4(Tuple(1:21)), MMSym4{3,Int,21})

  # a number of components that is not P(P+1)/2 with P = D(D+1)/2
  @test_throws Exception MMSym4(1,2,3)
  @test_throws Exception MMSym4(Tuple(1:9))
end

@testset "indexing and conversion, D = $D" for D in 1:4
  A = major_minor_sym_array(D)
  s = MMSym4(A)
  @test isa(s, MMSym4{D,Float64})
  @test MMSym4{D}(A) == s
  @test MMSym4{D,Float64}(A) == s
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

  @test to_voigt(s) == to_voigt(m)
  @test to_mandel(s) == to_mandel(m)
  V = get_array(to_voigt(s))
  @test V == transpose(V)
end

@testset "array without the major symmetry" begin
  # Like the other tensor types, only the stored components are read: (i,j) ≤ (k,l)
  A = zeros(2,2,2,2)
  A[1,1,2,2] = 1.0
  A[2,2,1,1] = 2.0
  s = MMSym4(A)
  @test s[1,1,2,2] == s[2,2,1,1] == 1.0
end

@testset "zero, one, rand, change_eltype" begin
  for D in 1:3
    @test get_array(one(MMSym4{D,Float64})) == get_array(one(SymFourthOrderTensorValue{D,Float64}))
    @test isa(one(MMSym4{D,Int}), MMSym4{D,Float64})
    @test iszero(zero(MMSym4{D,Int}))
    r = rand(MMSym4{D,Float64})
    @test isa(r, MMSym4{D,Float64})
    @test has_major_symmetry(get_array(r))
  end
  @test change_eltype(MMSym4{3,Int,21}, Float64) == MMSym4{3,Float64,21}
  @test change_eltype(MMSym4{3}, Float64) == MMSym4{3,Float64}
  @test change_eltype(MMSym4(1,2,3,4,5,6), Float64) == MMSym4{2,Float64,6}
end

@testset "arithmetic and promotion" begin
  a = MMSym4(1,2,3,4,5,6)
  b = MMSym4(6.0,5,4,3,2,1)
  @test a + b == MMSym4(7.0,7,7,7,7,7)
  @test isa(a + b, MMSym4{2,Float64})
  @test a - a == zero(a)
  @test -a == MMSym4(-1,-2,-3,-4,-5,-6)
  @test 2*a == a*2 == MMSym4(2,4,6,8,10,12)

  # With a tensor that only has the minor symmetries, the result has the minor ones
  A = major_minor_sym_array(2)
  B = rand(2,2,2,2)
  m = SymFourthOrderTensorValue(B)
  s = MMSym4(A)
  c = s + m
  @test isa(c, SymFourthOrderTensorValue{2,Float64})
  @test get_array(c) ≈ get_array(s) + get_array(m)
  @test isa(m - s, SymFourthOrderTensorValue{2,Float64})
end

@testset "contractions, D = $D" for D in 1:3
  A = major_minor_sym_array(D)
  B = major_minor_sym_array(D)
  a = MMSym4(A)
  b = MMSym4(B)

  # Two tensors with both symmetries only give the minor ones in general
  c = a ⋅² b
  @test isa(c, SymFourthOrderTensorValue{D,Float64})
  @test get_array(c) ≈ dense_double_contraction(A, B)
  if D > 1
    @test !has_major_symmetry(get_array(c))
  end
  m = convert(SymFourthOrderTensorValue{D,Float64}, b)
  @test get_array(a ⋅² m) ≈ get_array(c)
  @test get_array(m ⋅² a) ≈ dense_double_contraction(B, A)

  # Second order tensors
  e = SymTensorValue(Tuple(rand(D*(D+1)÷2)))
  E = get_array(e)
  @test isa(a ⋅² e, SymTensorValue{D,Float64})
  @test get_array(a ⋅² e) ≈ [ sum(A[i,j,k,l]*E[k,l] for k in 1:D, l in 1:D) for i in 1:D, j in 1:D ]
  @test get_array(e ⋅² a) ≈ [ sum(E[k,l]*A[k,l,i,j] for k in 1:D, l in 1:D) for i in 1:D, j in 1:D ]
  t = TensorValue(Tuple(rand(D*D)))
  @test get_array(a ⋅² t) ≈ get_array(a ⋅² symmetric_part(t))

  # Third order tensor
  g = ThirdOrderTensorValue{2,D,D}(Tuple(rand(2*D*D)))
  G = get_array(g)
  @test get_array(g ⋅² a) ≈ [ sum(G[i,l,m]*A[l,m,j,k] for l in 1:D, m in 1:D) for i in 1:2, j in 1:D, k in 1:D ]

  # Full contraction
  @test a ⊙ b ≈ sum(A .* B)
end

@testset "inner with D = 0 and 1" begin
  @test inner(MMSym4{0,Float64}(), MMSym4{0,Float64}()) == 0.0
  @test inner(MMSym4(2.0), MMSym4(3.0)) == 6.0
  @test inner(SymFourthOrderTensorValue(2.0), SymFourthOrderTensorValue(3.0)) == 6.0
end

@testset "inv" begin
  @test inv(MMSym4(4.0)) == MMSym4(0.25)
  @test_throws SingularException inv(MMSym4(1.0,0,0,1,0,1))
end

@testset "component basis and dual" begin
  for D in 1:3
    V = MMSym4{D,Float64}
    B = component_basis(V)
    Bd = representatives_of_componentbasis_dual(V)
    @test length(B) == length(Bd) == num_indep_components(V)
    @test [ bi ⊙ dj for bi in B, dj in Bd ] ≈ I
  end
end

@testset "component names" begin
  @test indep_components_names(MMSym4{2}) == ["XXXX","XXXY","XXYY","XYXY","XYYY","YYYY"]
  @test length(indep_components_names(MMSym4{3})) == 21
  @test indep_components_names(MMSym4{4})[1:2] == ["1111","1112"]
end

@testset "SymFourthOrderTensorValue alias" begin
  @test SymFourthOrderTensorValue === MinorSymFourthOrderTensorValue
  a = SymFourthOrderTensorValue{2}(1:9...)
  @test a isa MinorSymFourthOrderTensorValue{2,Int,9}
  @test a == MinorSymFourthOrderTensorValue{2,Int}(Tuple(1:9))
  @test SymFourthOrderTensorValue{2,Float64} === MinorSymFourthOrderTensorValue{2,Float64}
end

end # module
