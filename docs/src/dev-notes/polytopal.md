
# Development notes for polytopal methods

## Quadratures on non-convex polytopes

By default, polytopal quadratures are constructed by splitting the polytope into simplices (see `simplexify(poly)`) and applying a simplex quadrature to each one (see `PolytopalQuadrature`). 

Currently, `simplexify(poly)` returns a fan of simplices from a vertex of the polytope. If the polytope is not star-shaped with respect to that vertex, some simplices may lie (partly) outside of the polytope. To handle this, the quadrature weights are computed from the signed volumes of the simplices. This ensures that the contributions of the inverted simplices cancel appropriately, yielding the correct integral for polynomials. However, this has a couple of drawbacks:

- The quadrature points may lie outside of the polytope. This is not an issue for integrating polynomial bases, but can yield incorrect results or crashes for integrands that are not defined or smooth outside of the polytope.
- The quadrature weights can be negative due to the signed volumes of inverted simplices, which can affect the stability of numerical integration.

Moreover, the number of quadrature points grows rapidly with the number of faces of the polytope, leading to potentially high computational cost for complex polytopes.

The remedy we recommend is to use moment-based quadratures (see `MomentBasedMeasure`). By default, these quadratures have nodes that are those of a Lagrangian basis on the bounding box of the polytope. The weights are then determined so that they match the moments of that basis. This returns quadratures with all-positive weights and a cost independent of the number of faces of the polytope. However, some points might still lie outside of the polytope. More complex constructions based on moments could be used, and might be implemented in the future. 
