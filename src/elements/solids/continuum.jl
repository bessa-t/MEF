# Common to every solid element: B and Ke. N and the Gauss points come from shape(e), the stress
# state from the property (constitutive_matrix and thickness).

# Shape of the element type. One method per solid, next to its alias: shape(::Type{<:Quad4}) = Quad4Shape()
function shape end
shape(e::Element) = shape(typeof(e))

# Integration order: the one in the property, or the full order of the element
gauss_order(e::SolidElement) = something(e.property.gauss, full_order(shape(e)))

# X from element_coords (one coordinate vector per node) -> N × d matrix
coordinate_matrix(X) = permutedims(reduce(hcat, X))

# B, with ε = B u and u ordered node by node, chosen by the dimension of dNdx (d × N).
# Same Voigt order as constitutive_matrix.
strain_displacement(dNdx) = strain_displacement(Val(size(dNdx, 1)), dNdx)

# 2D: ε = (εx, εy, γxy), B is 3 × 2N
function strain_displacement(::Val{2}, dNdx)
    B = zeros(3, 2 * size(dNdx, 2))
    for (a, (dx, dy)) in enumerate(eachcol(dNdx))
        B[:, 2a-1:2a] = [dx 0
                         0  dy
                         dy dx]
    end
    return B
end

strain_displacement(::Val{d}, _) where {d} = error("B matrix in $(d)D is not implemented yet")

# Ke = sum over the Gauss points of Bᵀ D B t det J w, already in global axes
function element_stiffness(e::SolidElement, X)
    shp, Xm = shape(e), coordinate_matrix(X)
    D, t = constitutive_matrix(e.material, e.property), thickness(e.property)
    n = length(dof_types(e)) * length(nodes(e))

    Ke = zeros(n, n)
    for (ξ, w) in gauss_points_and_weights(shp, gauss_order(e))
        dNdx, detJ = jacobian(shape_derivatives(shp, ξ), Xm)   # errors if det J = 0, warns if < 0
        B = strain_displacement(dNdx)
        Ke .+= B' * D * B * (t * detJ * w)
    end
    return Ke
end
