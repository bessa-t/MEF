# Common to every solid element: B, Ke and f_int. N and the Gauss points come from shape(e), the
# stress state from the property (constitutive_matrix and thickness).

# Every element with a plane property is a 2D solid: the property, not the shape, sets the DOFs
const PlaneSolid = Element{<:SolidKind, <:PlaneProperty}
spatial_dim(::Type{<:PlaneSolid}) = 2
dof_types(::Type{<:PlaneSolid})   = (UX, UY)

# A 3D solid
const VolumeSolid = Element{<:SolidKind, Solid3D}
spatial_dim(::Type{<:VolumeSolid}) = 3
dof_types(::Type{<:VolumeSolid})   = (UX, UY, UZ)

# B, with ε = B u and u ordered node by node. dNdx is d × N, and the strains are in the Voigt order of
# constitutive_matrix.

# 2D: ε = (εx, εy, γxy). B is 3 × 2N
function strain_displacement(::PlaneProperty, dNdx)
    B = zeros(3, 2 * size(dNdx, 2))
    for a in axes(dNdx, 2)
        dx, dy = dNdx[1, a], dNdx[2, a]
        B[1, 2a-1] = dx                  # block of node a:  [dx  0
        B[2, 2a]   = dy                  #                     0  dy
        B[3, 2a-1] = dy                  #                    dy  dx]
        B[3, 2a]   = dx
    end
    return B
end

# 3D: ε = (εx, εy, εz, γyz, γxz, γxy). B is 6 × 3N
function strain_displacement(::Solid3D, dNdx)
    B = zeros(6, 3 * size(dNdx, 2))
    for a in axes(dNdx, 2)
        dx, dy, dz = dNdx[1, a], dNdx[2, a], dNdx[3, a]
        B[1, 3a-2] = dx                                      # block of node a:  [dx  0   0
        B[2, 3a-1] = dy                                      #                     0   dy  0
        B[3, 3a]   = dz                                      #                     0   0   dz
        B[4, 3a-1] = dz;  B[4, 3a]   = dy                    #                     0   dz  dy
        B[5, 3a-2] = dz;  B[5, 3a]   = dx                    #                     dz  0   dx
        B[6, 3a-2] = dy;  B[6, 3a-1] = dx                    #                     dy  dx  0 ]
    end
    return B
end

# Calls f(B, dV) at each Gauss point of the element, with dV = t det J w
function each_gauss_point(f, e::SolidElement, X)
    shp    = shape(e)
    coords = coordinate_matrix(X)
    t      = thickness(e.property)

    for (ξ, w) in gauss_points_and_weights(shp, gauss_order(e))
        dNdx, detJ = jacobian(shape_derivatives(shp, ξ), coords)
        f(strain_displacement(e.property, dNdx), t * detJ * w)
    end
end

# Ke = sum over the Gauss points of Bᵀ D B t det J w, already in global axes
function element_stiffness(e::SolidElement, X)
    D = constitutive_matrix(e.material, e.property)
    n = length(dof_types(e)) * length(nodes(e))

    Ke = zeros(n, n)
    each_gauss_point(e, X) do B, dV
        Ke .+= B' * D * B * dV
    end
    return Ke
end

# Internal forces of the element: f_int = sum over the Gauss points of Bᵀ σ t det J w, with the
# stress σ = D B u_e. u_e is in the order of the rows of Ke
function internal_force_vector(e::SolidElement, X, u_e)
    D = constitutive_matrix(e.material, e.property)

    f = zeros(length(u_e))
    each_gauss_point(e, X) do B, dV
        σ = D * (B * u_e)
        f .+= B' * σ * dV
    end
    return f
end
