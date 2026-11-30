# Mapping from the parametric domain to the real element, with J = dNdξ * X (d × d).
# Generic in the dimension d, which comes from the sizes of the matrices.
#   dNdξ : d × N derivatives in the parametric domain, one row per parametric
#          coordinate: ∂N/∂ξ, then ∂N/∂η (d ≥ 2), then ∂N/∂ζ (d = 3)
#   X    : N × d node coordinates, row a = node a: (x, y) or (x, y, z); see coordinate_matrix
# Returns (dNdx, det J), with dNdx = J \ dNdξ (d × N).
# det J ≤ 0 is an error: a degenerate or inverted element, or nodes in the wrong order, would give a
# wrong Ke. The node numbers are unknown here, so the message shows X.
function jacobian(dNdξ, X)
    J = dNdξ * X
    detJ = det(J)
    detJ > 0 || error("det J = $detJ ≤ 0: degenerate or inverted element, or nodes in the wrong ",
                      "order (counterclockwise in 2D). Node coordinates (one per row): $X")
    return J \ dNdξ, detJ
end

# Node coordinates as one vector per node (element_coords) -> the N × d matrix X of jacobian
coordinate_matrix(X) = permutedims(reduce(hcat, X))
