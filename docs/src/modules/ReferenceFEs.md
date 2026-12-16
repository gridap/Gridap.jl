```@meta
CurrentModule = Gridap.ReferenceFEs
```

# Gridap.ReferenceFEs

#### Contents

```@contents
Pages = ["ReferenceFEs.md"]
Depth = 2:3
```

## Reference FE summary

A reference finite element is defined using the following signature
```@docs; canonical=false
ReferenceFE(::ReferenceFEName, args...; kwargs...)
```

The following table summarizes the elements implemented in Gridap ([legend below](@ref "Legend")).

#### $H^1$-elements
| Name                                                                                    | Gridap name                                  | FEEC name | Polytopes   | Order           | Conformity|
| :-------------------------------------------------------------------------------------- | :------------------------------------------- | :-------- | :---------- | --------------: | :-------- |
| [Lagrangian](https://defelement.org/elements/lagrange.html)                             | [`lagrangian`](@ref LagrangianRefFE)         | 𝓟ᵣ⁽⁻⁾Λ⁰   | △           | ``{r=o≥1, o}``  | `:H1`     |
|                                                                                         |                                              | 𝓠ᵣ⁻Λ⁰     | ``\square`` | ``{r=o≥1, o}``  | `:H1`     |
|                                                                                         |                                              |     |`WEDGE`, `PYRAMID` | ``{o≥1, o}``    | `:H1`     |
| [Serendipity](https://defelement.org/elements/serendipity.html)                         | [`serendipity`](@ref SerendipityRefFE)       | 𝓢ᵣΛ⁰      | ``\square`` | ``{r=o≥1, o}``  | `:H1`     |
| [Bezier](https://defelement.org/elements/bernstein.html)                                | [`bezier`](@ref BezierRefFE)                 | 𝓟ᵣ⁻Λ⁰     | △           | ``{r=o≥1, o}``  | `:H1`     |
|                                                                                         |                                              | 𝓠ᵣ⁻Λ⁰     | ``\square`` | ``{r=o≥1, o}``  | `:H1`     |
| [ModalC0](https://doi.org/10.48550/arXiv.2201.06632)                                    | [`modalC0`](@ref ModalC0RefFE)               | 𝓠ᵣ⁻Λ⁰     | ``\square`` | ``{r=o≥1, o}``  | `:H1`     |
| [Modal scalar](@ref "Modal and nodal scalar reference elements")                        | [`modal_lagrangian`](@ref ModalScalarRefFE)  | 𝓟/𝓠ᵣ⁻Λ⁰   |△,``\square``| ``{r=o≥1, o}``  | `:H1`     |
|                                                                                         | [`modal_serendipity`](@ref ModalScalarRefFE) | SᵣΛ⁰      | ``\square`` | ``{r=o≥1, o}``  | `:H1`     |
| [Hermite](https://defelement.org/elements/hermite.html)                                 | [`hermite`](@ref HermiteRefFE)               |           | △           | ``{o=3, o}``    | `:H1`     |
| [Morley](https://defelement.org/elements/morley.html)                                   | [`morley`](@ref MorleyRefFE)                 |           | `TRI`       | ``{o=2, o}``    | `:H1`     |

#### $H^2$ elements
| Name                                                                                    | Gridap name                                  | FEEC name | Polytopes   | Order           | Conformity|
| :-------------------------------------------------------------------------------------- | :------------------------------------------- | :-------- | :---------- | --------------: | :-------- |
| [Argyris](https://defelement.org/elements/argyris.html)                                 | [`argyris`](@ref ArgyrisRefFE)               |           | `TRI`       | ``{o=5, o}``    | `:H2`     |

#### $H(\text{curl})$ and $H(\text{div})$ elements
| Name                                                                                    | Gridap name                                  | FEEC name | Polytopes   | Order           | Conformity|
| :-------------------------------------------------------------------------------------- | :------------------------------------------- | :-------- | :---------- | --------------: | :-------- |
| [Nédélec (first kind)](https://defelement.org/elements/nedelec1.html)                   | [`nedelec`](@ref NedelecRefFE)               | 𝓟ᵣ⁻Λ¹     | `TRI`,`TET` | ``{r=o+1≥1, r}``| `:Hcurl`  |
|                                                                                         |                                              | 𝓠ᵣ⁻Λ¹     | `QUAD`,`HEX`| ``{r=o+1≥1, r}``| `:Hcurl`  |
| [Nédélec (second kind)](https://defelement.org/elements/nedelec2.html)                  | [`nedelec2`](@ref NedelecRefFE)              | 𝓟ᵣΛ¹      | `TRI`,`TET` | ``{r=o≥1,   r}``| `:Hcurl`  |
| [Serendipity H(curl)](https://defelement.org/elements/scurl.html)                      | [`scurl`](@ref SerendipityCurlRefFE)         | 𝓢ᵣΛ¹      | `QUAD`,`HEX`| ``{r=o≥1, r+1}``| `:Hcurl`  |
| [Trimmed serendipity H(curl)](https://defelement.org/elements/trimmed-serendipity-curl.html)| [`trimmed_scurl`](@ref TrimmedSerendipityCurlRefFE) | 𝓢ᵣ⁻Λ¹ | `QUAD`,`HEX`| ``{r=o+1≥1, r}``| `:Hcurl`  |
|                                                                                                                                                                                                |
| [Raviart-Thomas](https://defelement.org/elements/raviart-thomas.html)                   | [`raviart_thomas`](@ref LagrangianRefFE)     | 𝓟ᵣ⁻Λᴰ⁻¹   | `TRI`,`TET` | ``{r=o+1≥1, r}``| `:Hdiv`   |
|                                                                                         |                                              | 𝓠ᵣ⁻Λᴰ⁻¹   | `QUAD`,`HEX`| ``{r=o+1≥1, r}``| `:Hdiv`   |
| [Brezzi-Douglas-Marini](https://defelement.org/elements/brezzi-douglas-marini.html)     | [`bdm`](@ref BDMRefFE)                       | 𝓟ᵣΛᴰ⁻¹    | `TRI`,`TET` | ``{r=o≥1,   r}``| `:Hdiv`   |
| [Serendipity H(div)](https://defelement.org/elements/sdiv.html)                        | [`sdiv`](@ref SerendipityDivRefFE)           | 𝓢ᵣΛᴰ⁻¹    | `QUAD`,`HEX`| ``{r=o≥1, r+1}``| `:Hdiv`   |
| [Trimmed serendipity H(div)](https://defelement.org/elements/trimmed-serendipity-div.html)| [`trimmed_sdiv`](@ref TrimmedSerendipityDivRefFE) | 𝓢ᵣ⁻Λᴰ⁻¹ | `QUAD`,`HEX`| ``{r=o+1≥1, r}``| `:Hdiv`   |
| [Mardal-Tai-Winther](https://defelement.org/elements/mardal-tai-winther.html)           | [`mtw`](@ref MardalTaiWintherRefFE)          |           | `TRI`,`TET` | ``{o=1, D+1}``  | `:Hdiv`   |

#### $L^2$ elements
| Name                                                                                    | Gridap name                                  | FEEC name | Polytopes   | Order           | Conformity|
| :-------------------------------------------------------------------------------------- | :------------------------------------------- | :-------- | :---------- | --------------: | :-------- |
| [Crouzeix-Raviart](https://defelement.org/elements/crouzeix-raviart.html)               |[`crouzeix_raviart`](@ref CrouzeixRaviartRefFE)|          |  `TRI`      | ``{o=1, o}``    | `:L2`     |
| [discontinuous Lagrangian](https://defelement.org/elements/discontinuous-lagrange.html) | [`lagrangian`](@ref LagrangianRefFE)         | 𝓟ᵣ⁻Λᴰ     | △           | ``{r-1=o≥0, o}``| `:L2`     |
|                                                                                         |                                              | 𝓟ᵣΛᴰ      | △           | ``{r=o≥0, o}``  | `:L2`     |
|                                                                                         |                                              | 𝓠ᵣ⁻Λᴰ     | ``\square`` | ``{r-1=o≥0, o}``| `:L2`     |
|                                                                                         | kwarg `space=:P`                             | 𝓢ᵣΛᴰ      | ``\square`` | ``{r=o≥0, o}``  | `:L2`     |
| [MINI bubble](@ref "Bubble reference element")                                               | [`bubble`](@ref BubbleRefFE)                 |           |△,``\square``| ``{o=1, 2}``    | `:L2`     |
| Bezier, ModalC0                                                                         | as above                                     |           |             | ``{o≥0, o}``    | `:L2`     |

#### Square $2$-tensor valued elements

For these elements, the conformity indicates continuity of left and right,
normal and/or tangential, traces on facets. This is not full
$H(\text{op},\text{op})$ conformity, see
[GLS2020](https://arxiv.org/abs/1901.04648).

| Name                                                                                    | Gridap name                                  | FEEC name | Polytopes   | Order           | Conformity|
| :-------------------------------------------------------------------------------------- | :------------------------------------------- | :-------- | :---------- | --------------: | :-------- |
| [Arnold-Winther (nonconforming)](https://defelement.org/elements/nonconforming-arnold-winther.html) | [`aw_nc`](@ref ArnoldWintherNCRefFE) |           | `TRI`       | ``{o=2, o}``    | $L^2$-$L^2$   |
|                                                                                                                                                                                                |
| [Arnold-Winther](https://defelement.org/elements/arnold-winther.html)                    | [`aw_c`](@ref ArnoldWintherCRefFE)           |           | `TRI`       | ``{o=3, o}``    | div-div   |
| [Hellan-Herrmann-Johnson](https://defelement.org/elements/hellan-herrmann-johnson.html) | [`hhj`](@ref HHJRefFE)                       |           | `TRI`       | ``{o≥0, o}``  | div-div   |
|                                                                                                                                                                                                |
| [Regge](https://defelement.org/elements/regge.html)                                     | [`regge`](@ref ReggeRefFE)                   |           | `TRI`       | ``{o≥0, o}``  | curl-curl   |
|                                                                                                                                                                                                |
| [Gopalakrishnan-Lederer-Schoberl](https://arxiv.org/abs/1901.04648) | [`gls`](@ref GLSRefFE) |     | `TRI`       | ``{o≥0, o}``  | div-curl   |
|                                                                                                                                                                                                |

##### Legend

- __Name__: usual name of the element and link to its
    [DefElement](https://defelement.org/) page, containing all the details
    defining the element and references.
- __Gridap name__: the name  to use in the Gridap APIs (it is a [`ReferenceFEName`](@ref ReferenceFEs.ReferenceFEName)
    singleton), with a link to the docstring of the element constructor.
- __FEEC name__: name of the element family in the [Periodic Table of the Finite
    Elements](https://www-users.cse.umn.edu/~arnold/femtable/index.html) [1]
- __Polytopes__:
  - △ simplices (`SEGMENT`, `TRI`  (triangle),      `TET` (tetrahedron))
  - ``\square`` n-cubes   (`SEGMENT`, `QUAD` (quadridateral), `HEX` (hexahedron))
- __Order__: ( _definition of ``r`` and ``o``_; _``k``_ ) where
  - ``r`` is the FEEC polynomial degree parameter (if defined).
  - ``o`` is the `order` parameter of the non FEEC `ReferenceFE` constructor (using [`name::ReferenceFEName`](@ref ReferenceFEName)),
  - ``k`` is the maximum polynomial order of the shape functions in one direction (Lagrange superdegree), defined in function of ``r`` or ``o``,
- __Conformity__: supported [`Conformity`](@ref). All the elements also implement `:L2` conformity.

#### Additional information

###### Anisotropic and Cartesian product elements

The `lagrangian`, `modalC0` and `bezier` elements support anisotropic orders on
`QUAD` and `HEX`, leveraging the tensor product basis in each dimension.

Also, a Cartesian product finite-element space is available for all the `:H1`
conforming elements, for all polytopes. It means that a tensor type
([`<:MultiValue`](@ref Gridap.TensorValues)) can be given as value type
argument `T`, for example `VectorValue{3,Float64}` or
`SymTensorValue{2,Float64}`.

The function space is the Cartesian product of the scalar space, where a copy
of the scalar space is assigned to each independent component of the tensor,
and same for the DOF. For example, the function space of `ReferenceFE(SEGMENT,
lagrangian, VectorValue{2,Float64}, 1)` is `{ VectorValue(x₁,x₂) | x₁ ∈ 𝓟¹,  x₂
∈ 𝓟¹ }`. Its basis is a direct sum basis of the scalar basis duplicated over
each component: `{VectorValue{1,0}, VectorValue{x,0}, VectorValue{0,1},
VectorValue{0,x} }`

See [Cartesian product ReferenceFEs](@ref) for the same operation applied to an
arbitrary reference element rather than to a scalar space.

The `modalC0` element has the particularity that the support of its
shape-function can be scaled to be adapted to the physical element.

###### `poly_type` keyword argument

The `lagrangian`, `nedelec`, `raviart_thomas`, `bdm`, `serendipity`, and
`modal_scalar` element constructors support the `poly_type::Type{<:Polynomial}`
keyword argument, which gives the choice of the polynomial family to use as
(pre-)basis for the approximation space of the element. This changes the
*basis* but not the spanned polynomial *space* (for affine-mapped reference
elements).

`poly_type` defaults to `Bernstein` on simplices and n-cubes (incl. `SEGMENT`),
except for `lagrangian` and `serendipity` elements for which it defaults to
`Monomial`, and for `modal_serendipity` for which it defaults to `ModalC0`.

###### `mom_poly_type` keyword argument

Additionally, the `modal_scalar`, `nedelec`, `raviart_thomas`, `bdm` element
constructors support the `mom_poly_type::Type{<:Polynomial}` keyword argument,
which gives the choice of the polynomial basis to use as "test" polynomials in
the moment functionals defining the DoFs (``q`` in [1, eq. (2)]).

`mom_poly_type` defaults to `poly_type`.

###### `change_dof` keyword argument

The `change_dof::Bool` argument is available for reference FEs using moment based
DoFs, to tell the constructor to use the polynomial basis directly as
shape-functions basis, and to define the DoFs as a change of basis from the
usual DoF (treating them as "pre-"DoFs). It is available, and defaults to
`true`, for `modal_scalar`, `nedelec`, `raviart_thomas` and `bdm` elements. See
the [Geometric decompositions](@ref "Geometric decompositions") section for
more detail.

The `mom_poly_type` and `poly_type` keywords change the choice of DoF *basis*
when `change_dof` is `false` and `true` respectively, but not the DoF *space*
(polynomial space dual).

##### Modal and nodal scalar reference elements

`lagrangian`, `modalC0`, `bezier` and `serendipity` are nodal elements.
`lagrangian` and `serendipity` can be constructed via the constructor using
FEEC notations by passing the keyword argument `nodal=true`.

By default, `nodal` is `false`, so these FEEC constructors return
`modal_scalar` ([`ModalScalar{F}()`](@ref ModalScalarRefFE)) elements whose DOFs
are the FEEC moments described in [1].

The `ModalScalar` elements support all `poly_type`, `mom_poly_type` and `change_dof`
keyword arguments, while the nodal ones only support `poly_type`.

###### Bubble reference element

The [`BubbleRefFE`](@ref) currently implements bubble space for MINI element,
but the bubble can be fine-tuned. The MINI element on `TRI`angle is documented
[here](https://defelement.org/elements/mini.html).

```@docs
ReferenceFEs
```

## Polytopes

### Abstract API

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["/Polytopes.jl"]
```

### Extrusion Polytopes

| Name | Extrusion | Nodes | Edges | Faces |
| :--- | :-------- | :---- | :---- | :---- |
| `SEGMENT` | `(HEX,)` | ![](../assets/polytopes/SEGMENT_0.svg) | |  |
| `TRI` | `(TET,TET)` | ![](../assets/polytopes/TRI_0.svg) | ![](../assets/polytopes/TRI_1.svg) | |
| `QUAD` | `(HEX,HEX)` | ![](../assets/polytopes/QUAD_0.svg) | ![](../assets/polytopes/QUAD_1.svg) | |
| `HEX` | `(HEX,HEX,HEX)` | ![](../assets/polytopes/HEX_0.svg) | ![](../assets/polytopes/HEX_1.svg) | ![](../assets/polytopes/HEX_2.svg) |
| `TET` | `(TET,TET,TET)` | ![](../assets/polytopes/TET_0.svg) | ![](../assets/polytopes/TET_1.svg) | ![](../assets/polytopes/TET_2.svg) |
| `WEDGE` | `(TET,TET,HEX)` | ![](../assets/polytopes/WEDGE_0.svg) | ![](../assets/polytopes/WEDGE_1.svg) | ![](../assets/polytopes/WEDGE_2.svg) |
| `PYRAMID` | `(HEX,HEX,TET)` | ![](../assets/polytopes/PYRAMID_0.svg) | ![](../assets/polytopes/PYRAMID_1.svg) | ![](../assets/polytopes/PYRAMID_2.svg) |

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["ExtrusionPolytopes.jl"]
```

### General Polytopes

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["GeneralPolytopes.jl"]
```

## Quadratures

### Abstract API

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["/Quadratures.jl"]
```

### Available Quadratures

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["TensorProductQuadratures.jl","DuffyQuadratures.jl","StrangQuadratures.jl","XiaoGimbutasQuadratures.jl","WitherdenVincentQuadratures.jl","MomentBasedQuadratures.jl"]
```

## ReferenceFEs

### Abstract API

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["ReferenceFEInterfaces.jl","Dofs.jl","LinearCombinationDofVectors.jl","Pullbacks.jl"]
```

### Nodal ReferenceFEs

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["LagrangianRefFEs.jl","LagrangianDofBases.jl","SerendipityRefFEs.jl","BezierRefFEs.jl","ModalC0RefFEs.jl","BubbleRefFEs.jl"]
```

### Moment-Based ReferenceFEs

#### Framework

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["MomentBasedReferenceFEs.jl"]
```

##### Geometric decompositions

The geometric decomposition API consist in the methods
- [`has_geometric_decomposition(polybasis,p,conf)`](@ref),
- [`get_face_own_funs(polybasis,p,conf)`](@ref),
- [`apply_face_signflip(polybasis,p,conf)`](@ref).
where `polybasis` is a polynomial basis, `p` a polytope and `conf` a conformity.

This API ensures that:
- each polynomial ``𝑝_i`` of the basis is associated to a face ``f`` of `p`,
- the `conf`-trace of ``𝑝_i`` (scalar trace, tangential trace,
    normal trace) over another face ``g`` of `p` is zero whenever ``g`` does not
    contain ``f``, and
- the polynomials owned by boundary faces can be glued together with conformity
    `conf` in the physical space.

The bases that currently support the geometric decomposition are:
- those of ``P^-Λ^k`` and ``PΛ^k`` spaces for `Bernstein` polynomial type (on simplices), see also Bernstein basis [Geometric decomposition](@ref "Geometric decomposition"),
- those of ``Q^-Λ^k`` spaces for `ModalC0` and `Bernstein` polynomial types (on n-cubes),
- those of ``SΛ^0`` spaces for `ModalC0` polynomial types (on n-cubes).

The keyword argument `change_dof=true` means that, if possible, the shape
functions are defined as the basis polynomials of the pre-basis. This is
possible if the pre-basis verifies a geometric decomposition. Setting
`change_dof=false` forces the shape functions to be defined as the dual basis of
the DoF basis. This kwarg does not alter the polynomial space and dual space
respectively spanned by the shape-functions and the DoFs basis, but does change
the DoF basis choice for the dual space (and usually the DoF ownership to faces).

The kwarg `change_dof` is implemented for `bdm`, `raviart_thomas`, `nedelec[1,2]`,
`modal_serendipity` and `modal_lagrangian` elements. It defaults to `true` for
these elements. `change_dof` is ignored if the pre-basis for the given `poly_type <:
Polynomial` does not admit the geometric decomposition.

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :macro, :function, :constant]
Pages   = ["GeometricDecompositions.jl"]
```

#### Available Moment-Based ReferenceFEs

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["RaviartThomasRefFEs.jl","NedelecRefFEs.jl","BDMRefFEs.jl","CrouzeixRaviartRefFEs.jl","ModalScalarRefFEs.jl","RotatingPLambdaRefFEs.jl","HermiteRefFEs.jl","MorleyRefFEs.jl","ArgyrisRefFEs.jl","HHJRefFEs.jl","ReggeRefFEs.jl","GLSRefFEs.jl","ArnoldWintherNCRefFEs.jl","ArnoldWintherCRefFEs.jl","MardalTaiWintherRefFEs.jl","SerendipityHdivHcurl.jl"]
```

### Cartesian product ReferenceFEs

[`CartProdRefFE`](@ref) represents the Cartesian product ``V_1 × … × V_K`` of
reference elements sharing a polytope, a conformity and a value type, stacking
the factors along the **last** index of the value type:

| value of ``V`` | value of ``V^K`` |
|---|---|
| `Float64` | `VectorValue{K}` |
| `VectorValue{d}` | `TensorValue{d,K}` |

so factor ``c`` is the ``c``-th *column*. Passing one element and a count gives
the power ``V^K``:

```julia
CartProdRefFE(ArgyrisRefFE(Float64, TRI), 3)                    # 3 Argyris components
CartProdRefFE(ReferenceFE(TET, raviart_thomas, Float64, 0), 3)  # each column an RT space
CartProdRefFE(lag, lag, ArgyrisRefFE(Float64, TRI))             # C0, C0, C1 components
```

DoFs, shape functions and face ownership are **blocked by factor**: factor ``c``
occupies the ``c``-th contiguous block, matching the value layout, so the change
of basis is `blockdiag` of the factors'. This is also Gridap's own numbering for
vector-valued elements, so a stacked scalar Lagrangian element reproduces
`ReferenceFE(p, lagrangian, VectorValue{K,T}, r)` DoF for DoF.

#### Why the last index

Such elements are usually stacked on the *first* index in the literature (each
*row* a Raviart-Thomas space). Two reasons to do the opposite here.

**A - It commutes with differentiation.** Gridap writes the derivative index first,

```math
(∇A)_{kij} = ∂_k A_{ij},
```

so the injection ``ι_c(v) = v ⊗ e_c`` appends the copy index, which never collides
with the prepended derivative index:

```math
∇(ι_c v) = (k, j…, c) = ι_c(∇v),
\qquad\text{i.e.}\qquad ∇ ∘ ι_c = ι_c ∘ ∇ .
```

A consequence, since [`divergence`](@ref)`(f) = tr(∇f)` and `tr` of a third-order
tensor traces its first two indices: on ``V^K`` it is exactly the vector of the
``K`` copies' divergences.

On the other hand, first-index stacking would give ``(k, c, j…)`` instead
of ``(c, k, j…)``: the copy index would be inserted *between* the derivative
and the value indices, and every gradient would come out transposed
(invisibly when ``K = D``).

**B - Each copy is contiguous.** [`MultiValue`](@ref Gridap.TensorValues)s are stored
column major, so the *first* index runs fastest and the last one labels the
columns. With last-index stacking, the ``d`` components of copy ``c`` occupy a
contiguous run; first-index stacking would interleave the copies instead.

```@autodocs
Modules = [ReferenceFEs,]
Order   = [:type, :constant, :macro, :function]
Pages   = ["CartProdRefFEs.jl"]
```

## References

[1] [D.N. Arnold and A. Logg, Periodic Table of the Finite Elements, SIAM News, vol. 47 no. 9, November 2014.](https://www-users.cse.umn.edu/~arnold/papers/periodic-table.pdf)
