###########
# 1 stage #
###########
function SDIRK11(α::Real, ::Type{T}=Float64) where {T<:Real}
  matrix = T[α;;]
  weights = T[1]
  cond2 = (α ≈ 1 / 2)
  order = cond2 ? 2 : 1
  GenericTableau(matrix, weights, order)
end

function SDIRK12(T::Type{<:Real}=Float64)
  SDIRK11(1 / 2, T)
end

"""
    SDIRK_Euler_1_1
"""
struct SDIRK_Euler_1_1 <: TableauName end

function ButcherTableau(::SDIRK_Euler_1_1, ::Type{T}=Float64) where {T}
  SDIRK11(1, T)
end

"""
    SDIRK_Midpoint_1_2
"""
struct SDIRK_Midpoint_1_2 <: TableauName end

function ButcherTableau(::SDIRK_Midpoint_1_2, ::Type{T}=Float64) where {T}
  SDIRK12(T)
end

############
# 2 stages #
############
function DIRK22(α::Real, β::Real, γ::Real, ::Type{T}=Float64) where {T<:Real}
  δ = β - γ
  θ = (1 - 2 * α) / 2 / (β - α)
  matrix = T[
    α 0
    δ γ
  ]
  weights = T[1-θ, θ]
  cond31 = ((1 - θ) * α^2 + θ * β^2 ≈ 1 / 3)
  cond32 = ((1 - θ) * α^2 + θ * (δ * α + γ * β) ≈ 1 / 6)
  cond3 = cond31 && cond32
  order = cond3 ? 3 : 2
  GenericTableau(matrix, weights, order)
end

function DIRK23(λ::Real, ::Type{T}=Float64) where {T<:Real}
  α = 1 / 2 - sqrt(3) / 6 / λ
  β = sqrt(3) / 3 * λ
  γ = 1 / 2 - sqrt(3) / 6 * λ
  θ = 1 / (λ^2 + 1)
  matrix = T[
    α 0
    β γ
  ]
  weights = T[1-θ, θ]
  order = 3
  GenericTableau(matrix, weights, order)
end

"""
    DIRK_CrankNicolson_2_2
"""
struct DIRK_CrankNicolson_2_2 <: TableauName end

function ButcherTableau(::DIRK_CrankNicolson_2_2, ::Type{T}=Float64) where {T}
  DIRK22(0, 1, 1 // 2, T)
end

"""
    SDIRK_QinZhang_2_2
"""
struct SDIRK_QinZhang_2_2 <: TableauName end

function ButcherTableau(::SDIRK_QinZhang_2_2, ::Type{T}=Float64) where {T}
  DIRK22(1 // 4, 3 // 4, 1 // 4, T)
end

"""
    DIRK_LobattoIIIA_2_2
"""
struct DIRK_LobattoIIIA_2_2 <: TableauName end

function ButcherTableau(::DIRK_LobattoIIIA_2_2, ::Type{T}=Float64) where {T}
  tableau = DIRK22(0, 1, 1 // 2, T)
  emb_weights = T[1, 0]
  emb_order = 1
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

"""
    DIRK_RadauI_2_3
"""
struct DIRK_RadauI_2_3 <: TableauName end

function ButcherTableau(::DIRK_RadauI_2_3, ::Type{T}=Float64) where {T<:Real}
  a = 1 // 3
  b = 1 // 4
  c = 3 // 4
  matrix = T[
    0 0
    a a
  ]
  weights = T[b, c]
  order = 3
  GenericTableau(matrix, weights, order)
end

"""
    DIRK_RadauII_2_3
"""
struct DIRK_RadauII_2_3 <: TableauName end

function ButcherTableau(::DIRK_RadauII_2_3, ::Type{T}=Float64) where {T<:Real}
  a = 1 // 3
  b = 3 // 4
  c = 1 // 4
  matrix = T[
    a 0
    1 0
  ]
  weights = T[b, c]
  order = 3
  GenericTableau(matrix, weights, order)
end

"""
    SDIRK_LobattoIIIC_2_2
"""
struct SDIRK_LobattoIIIC_2_2 <: TableauName end

function ButcherTableau(::SDIRK_LobattoIIIC_2_2, ::Type{T}=Float64) where {T}
  DIRK22(0, 1, 0, T)
end

"""
    SDIRK_2_2
"""
struct SDIRK_2_2 <: TableauName end

function ButcherTableau(::SDIRK_2_2, ::Type{T}=Float64) where {T}
  DIRK22(1, 0, 1, T)
end

"""
    SDIRK_SSP_2_3
    SDIRK_Crouzeix_2_3
"""
struct SDIRK_SSP_2_3 <: TableauName end

function ButcherTableau(::SDIRK_SSP_2_3, ::Type{T}=Float64) where {T}
  DIRK23(-1, T)
end

struct SDIRK_Crouzeix_2_3 <: TableauName end

function ButcherTableau(::SDIRK_Crouzeix_2_3, ::Type{T}=Float64) where {T}
  ButcherTableau(SDIRK_SSP_2_3(), T)
end

############
# 3 stages #
############
"""
    SDIRK_3_2
"""
struct SDIRK_3_2 <: TableauName end

function ButcherTableau(::SDIRK_3_2, ::Type{T}=Float64) where {T<:Real}
  c = (2 - sqrt(2)) / 2
  b = (1 - 2 * c) / (4 * c)
  a = 1 - b - c
  matrix = T[
    0 0 0
    c c 0
    a b c
  ]
  weights = T[a, b, c]
  order = 2
  tableau = GenericTableau(matrix, weights, order)

  ĉ = -2 * (c^2) * (1 - c + c^2) / (2 * c - 1)
  b̂ = c * (-2 + 7 * c - 5(c^2) + 4(c^3)) / (2 * (2 * c - 1))
  â = 1 - b̂ - ĉ
  emb_weights = T[â, b̂, ĉ]
  emb_order = 1
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

"""
    DIRK_TRBDF_3_2

L-stable 3-stage 2nd order ESDIRK method with a 3rd order embedded method.

# References
M.E. Hosea, L.F. Shampine, Analysis and implementation of TR-BDF2 (1996).
"""
struct DIRK_TRBDF_3_2 <: TableauName end

function ButcherTableau(::DIRK_TRBDF_3_2, ::Type{T}=Float64) where {T<:Real}
  γ = 2 - sqrt(2)
  d = γ / 2
  w = sqrt(2) / 4
  matrix = T[
    0 0 0
    d d 0
    w w d
  ]
  weights = T[w, w, d]
  order = 2
  tableau = GenericTableau(matrix, weights, order)

  ĉ = d / 3
  b̂ = (3 * w + 1) / 3
  â = 1 - b̂ - ĉ
  emb_weights = [â, b̂, ĉ]
  emb_order = 3
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

"""
    DIRK_TRX_3_2

A-stable 3-stage 2nd order ESDIRK method with a 3rd order embedded method.

# References
M.E. Hosea, L.F. Shampine, Analysis and implementation of TR-BDF2 (1996).
"""
struct DIRK_TRX_3_2 <: TableauName end

function ButcherTableau(::DIRK_TRX_3_2, ::Type{T}=Float64) where {T<:Real}
  a = 1 // 4
  b = 1 // 2
  matrix = T[
    0 0 0
    a a 0
    a b a
  ]
  weights = T[a, b, a]
  order = 2
  tableau = GenericTableau(matrix, weights, order)

  c = 1 // 6
  d = 2 // 3
  emb_weights = T[c, d, c]
  emb_order = 3
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

"""
    SDIRK_3_3

L-stable, 3-stage, 3rd order SDIRK

# References
R. Alexander, Diagonally Implicit Runge–Kutta Methods for Stiff O.D.E.’s (1977)
"""
struct SDIRK_3_3 <: TableauName end

function ButcherTableau(::SDIRK_3_3, ::Type{T}=Float64) where {T}
  α = 1 + sqrt(2) * cos((acos(sqrt(8) / 3) - 2π) / 3)
  a = (1 - α) / 2
  b = -3 // 2 * α^2 + 4 * α - 1 // 4
  c = 3 // 2 * α^2 - 5 * α + 5 // 4
  matrix = T[
    α 0 0
    a α 0
    b c α
  ]
  weights = T[b, c, α]
  order = 3
  GenericTableau(matrix, weights, order)
end

"""
    SDIRK_Crouzeix_3_4
    SDIRK_Norsett_3_4

A-stable 3-stage 4th order SDIRK
"""
struct SDIRK_Crouzeix_3_4 <: TableauName end

function ButcherTableau(::SDIRK_Crouzeix_3_4, ::Type{T}=Float64) where {T}
  α = 2 * cospi(1 // 18) / sqrt(3)
  # One of the three roots of x^3 - 3*x^2 + x/2 - 1/24
  # The largest one brings most stability
  a = (1 + α) / 2
  b = -α / 2
  c = 1 + α
  d = -(1 + 2 * α)
  e = 1 // 6 / α^2
  f = 1 - 1 // 3 / α^2
  matrix = T[
    a 0 0
    b a 0
    c d a
  ]
  weights = T[e, f, e]
  order = 4
  GenericTableau(matrix, weights, order)
end

struct SDIRK_Norsett_3_4 <: TableauName end

function ButcherTableau(::SDIRK_Norsett_3_4, ::Type{T}=Float64) where {T}
  return ButcherTableau(SDIRK_Crouzeix_3_4(), T)
end

"""
    DIRK_LobattoIIIC_3_4
"""
struct DIRK_LobattoIIIC_3_4 <: TableauName end

function ButcherTableau(::DIRK_LobattoIIIC_3_4, ::Type{T}=Float64) where {T}
  a = 1 // 4
  b = 1 // 6
  c = 2 // 3
  matrix = T[
    0 0 0
    a a 0
    0 1 0
  ]
  weights = T[b, c, b]
  order = 4
  GenericTableau(matrix, weights, order)
end

############
# 4 stages #
############
"""
    SDIRK_4_3
"""
struct SDIRK_4_3 <: TableauName end

function ButcherTableau(::SDIRK_4_3, ::Type{T}=Float64) where {T}
  a = 1 // 2
  b = 1 // 6
  c = -1 // 2
  d = 3 // 2
  e = -3 // 2
  matrix = T[
    a 0 0 0
    b a 0 0
    c a a 0
    d e a a
  ]
  weights = T[d, e, a, a]
  order = 3
  GenericTableau(matrix, weights, order)
end

"""
    SDIRK_KennedyCarpenter_4_3

L-stable 4-stage 3rd order ESDIRK method with a 2nd order A-stable embedded error estimator.

# References
C. A. Kennedy, M. H. Carpenter, Additive Runge-Kutta Schemes for Convection-Diffusion-Reaction Equations (2003).
C. A. Kennedy, M. H. Carpenter, Diagonally implicit Runge-Kutta methods for stiff ODEs (2019).
"""
struct SDIRK_KennedyCarpenter_4_3 <: TableauName end

function ButcherTableau(::SDIRK_KennedyCarpenter_4_3, ::Type{T}=Float64) where {T}
  c₃ = 3//5
  γ = T(1 + sqrt(2) * cos((acos(sqrt(8) / 3) - 2π) / 3))
  a₃₂ = c₃ * (c₃ - 2γ) / (4γ)
  a₃₁ = c₃ - a₃₂ - γ
  b₃ = (1 - 6γ + 6γ^2) / (3c₃ * (c₃ - 2γ))
  b₂ = (-2 + 3c₃ + 6γ * (1 - c₃)) / (12γ * (c₃ - 2γ))
  b₁ = 1 - b₂ - b₃ - γ

  matrix = T[
    0   0   0  0
    γ   γ   0  0
    a₃₁ a₃₂ γ  0
    b₁  b₂  b₃ γ
  ]
  weights = matrix[end,:]
  order = 3
  tableau = GenericTableau(matrix, weights, order)

  p₁ = @evalpoly(γ, 1, -6, 6)
  p₂ = 2γ - c₃

  b̂₄ = -3γ^2 * @evalpoly(γ, -1, 4, -2, 1) / p₁
  b̂₃ = γ * @evalpoly(γ, -2, 21, -68, 79, -33, 12) / (c₃ * p₂ * p₁)
  b̂₂ = (
    c₃ * @evalpoly(γ, -1, 6, 0, -24, 12, -6) / (2γ) +
    @evalpoly(γ, 3, -27, 68, -55, 21, -6)
  ) / (2 * p₂ * p₁)
  b̂₁ = 1 - b̂₄ - b̂₃ - b̂₂
  emb_weights = T[b̂₁, b̂₂, b̂₃, b̂₄]
  emb_order = 2
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

############
# 5 stages #
############

"""
    SDIRK_KennedyCarpenter_5_3

L-stable 5-stage 3rd order ESDIRK method with a 2nd order L-stable embedded error estimator.

# References
C. A. Kennedy, M. H. Carpenter, Diagonally implicit Runge-Kutta methods for Ordinary Differential Equations. A Review (2016).
C. A. Kennedy, M. H. Carpenter, Diagonally implicit Runge-Kutta methods for stiff ODEs (2019).
"""
struct SDIRK_KennedyCarpenter_5_3 <: TableauName end

function ButcherTableau(::SDIRK_KennedyCarpenter_5_3, ::Type{T}=Float64) where {T}
  sqrt2 = sqrt(T(2))
  γ = 9//40
  c4 = 3//5
  a32 = (1 + sqrt2) * γ / 2
  a43 = (-1 + sqrt2) * (2γ^2 - 4γ*c4 + c4^2) / (2γ)
  a42 = (c4 - γ - a43)/2
  a54 = (1 - 9γ + 18γ^2 - 6γ^3) / (6γ^2 - 12γ*c4 + 3c4^2)
  a53 = (-1 + sqrt2) * (2γ^2 - 4γ + 1 + 2a54*(γ - c4)) / (2γ)
  a52 = (1 - γ - a54 - a53) / 2

  matrix = T[
    0   0   0   0   0
    γ   γ   0   0   0
    a32 a32 γ   0   0
    a42 a42 a43 γ   0
    a52 a52 a53 a54 γ
  ]
  weights = matrix[end,:]
  order = 3
  tableau = GenericTableau(matrix, weights, order)

  emb_weights = T[
    (-4800247+5547709sqrt2)/16519545,
    (-4800247+5547709sqrt2)/16519545,
    (1-sqrt2)*11095418/16519545,
    30698249//44052120,
    49563//233080,
  ]
  emb_order = 2
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

############
# 7 stages #
############

"""
    SDIRK_KennedyCarpenter_7_4

L-stable 7-stage 4th order ESDIRK method with a 3rd order L-stable embedded error estimator.

# References
C. A. Kennedy, M. H. Carpenter, Diagonally implicit Runge-Kutta methods for stiff ODEs (2019).
"""
struct SDIRK_KennedyCarpenter_7_4 <: TableauName end

function ButcherTableau(::SDIRK_KennedyCarpenter_7_4, ::Type{T}=Float64) where {T}
  sqrt2 = sqrt(T(2))
  γ = T(1 // 8)
  matrix = T[
    0 0 0 0 0 0 0
    0 γ 0 0 0 0 0
    0 (1-sqrt2)*γ/2 γ 0 0 0 0
    0 1748874742213 // 5168247530883 -1748874742213 // 5795261096931 γ 0 0 0
    0 -6429340993097 // 17896796106705 9711656375562 // 10370074603625 1137589605079 // 3216875020685 γ 0 0
    0 405169606099 // 1734380148729 -264468840649 // 6105657584947 118647369377 // 6233854714037 683008737625 // 4934655825458 γ 0
    0 -5649241495537 // 14093099002237 5718691255176 // 6089204655961 2199600963556 // 4241893152925 8860614275765 // 11425531467341 -3696041814078 // 6641566663007 γ
  ]
  matrix[:,1] = matrix[:,2]
  weights = matrix[end,:]
  order = 4
  tableau = GenericTableau(matrix, weights, order)

  emb_weights = T[
    -1517409284625 // 6267517876163,
    -1517409284625 // 6267517876163,
    8291371032348 // 12587291883523,
    5328310281212 // 10646448185159,
    5405006853541 // 7104492075037,
    -4254786582061 // 7445269677723,
    19 // 140,
  ]
  emb_order = 3
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

"""
    SDIRK_KennedyCarpenter_7_5

L-stable 7-stage 5th order ESDIRK method with a 4th order A-stable embedded error estimator.

# References
C. A. Kennedy, M. H. Carpenter, Diagonally implicit Runge-Kutta methods for stiff ODEs (2019).
"""
struct SDIRK_KennedyCarpenter_7_5 <: TableauName end

function ButcherTableau(::SDIRK_KennedyCarpenter_7_5, ::Type{T}=Float64) where {T}
  sqrt2 = sqrt(T(2))
  γ = T(23 // 125)
  matrix = T[
    0 0 0 0 0 0 0
    0 γ 0 0 0 0 0
    0 (1+sqrt2)*γ/2 γ 0 0 0 0
    0 -158159076358//11257294102345 -85517644447//5003708988389 γ 0 0 0
    0 -1653327111580//4048416487981 1514767744496//9099671765375 14283835447591//12247432691556 γ 0 0
    0 -4540011970825//8418487046959 -1790937573418//7393406387169 10819093665085//7266595846747 4109463131231//7386972500302 γ 0
    0 -188593204321//4778616380481 2809310203510//10304234040467 1021729336898//2364210264653 870612361811//2470410392208 -1307970675534//8059683598661 γ
  ]
  matrix[:,1] = matrix[:,2]
  weights = matrix[end,:]
  order = 5
  tableau = GenericTableau(matrix, weights, order)

  emb_weights = T[
    -582099335757 // 7214068459310,
    -582099335757 // 7214068459310,
    615023338567 // 3362626566945,
    3192122436311 // 6174152374399,
    6156034052041 // 14430468657929,
    -1011318518279 // 9693750372484,
    1914490192573 // 13754262428401,
  ]
  emb_order = 4
  EmbeddedTableau(tableau, emb_weights, emb_order)
end

############
# 8 stages #
############

"""
    SDIRK_KenedyCarpenter_8_5

L-stable 8-stage 5th order ESDIRK method with a 4th order L-stable embedded error estimator.

# References
C. A. Kennedy, M. H. Carpenter, Diagonally implicit Runge-Kutta methods for stiff ODEs (2019).
"""
struct SDIRK_KennedyCarpenter_8_5 <: TableauName end

function ButcherTableau(::SDIRK_KennedyCarpenter_8_5, ::Type{T}=Float64) where {T}
  sqrt2 = sqrt(T(2))
  γ = T(1 // 7)
  matrix = T[
    0 0 0 0 0 0 0 0
    0 γ 0 0 0 0 0 0
    0 (1+sqrt2)*γ/2 γ 0 0 0 0 0
    0 5338711108027//29869763600956 1483184435021//6216373359362 γ 0 0 0 0
    0 2264935805846//12599242299355 1330937762090//13140498839569 -287786842865//17211061626069 γ 0 0 0
    0 118352937080//527276862197 -2960446233093//7419588050389 -3064256220847//46575910191280 6010467311487//7886573591137 γ 0 0
    0 1134270183919//9703695183946 4862384331311//10104465681802 1127469817207//2459314315538 -9518066423555//11243131997224 -811155580665//7490894181109 γ 0
    0 2162042939093//22873479087181 -4222515349147//9397994281350 3431955516634//4748630552535 -374165068070//9085231819471 -1847934966618//8254951855109 5186241678079//7861334770480 γ
  ]
  matrix[:,1] = matrix[:,2]
  weights = matrix[end,:]
  order = 5
  tableau = GenericTableau(matrix, weights, order)

  emb_weights = T[
    701879993119 // 7084679725724,
    701879993119 // 7084679725724,
    -8461269287478 // 14654112271769,
    6612459227430 // 11388259134383,
    2632441606103 // 12598871370240,
    -2147694411931 // 10286892713802,
    4103061625716 // 6371697724583,
    36 // 233,
  ]
  emb_order = 4
  EmbeddedTableau(tableau, emb_weights, emb_order)
end
