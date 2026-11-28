# Mapping from the parametric domain to the real element, with J = dNdξ * X (d × d).
# Generic in the dimension d, which comes from the sizes of the matrices.
#   dNdξ : d × N derivatives in the parametric domain, one row per parametric
#          coordinate: ∂N/∂ξ, then ∂N/∂η (d ≥ 2), then ∂N/∂ζ (d = 3)
#   X    : N × d node coordinates, row a = node a: (x, y) or (x, y, z)
# Returns (dNdx, det J), with dNdx = J \ dNdξ (d × N).
# det J = 0 (degenerate element) is an error: J has no inverse. det J < 0 (inverted element, or
# nodes not counterclockwise) only warns. The node numbers are unknown here, so both messages show X.
function jacobian(dNdξ, X)
    J = dNdξ * X
    detJ = det(J)
    iszero(detJ) && error("det J = 0: degenerate element, node coordinates (one per row): $X")
    detJ < 0 && @warn "det J = $detJ < 0: inverted element, or nodes not counterclockwise" X
    return J \ dNdξ, detJ
end
