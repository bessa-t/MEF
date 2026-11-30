# Reissner–Mindlin shell of 8 nodes, following Special elements §5.3. The Jacobian does not vary
# through the thickness, so the integrals in z are done in closed form (section_stiffness).
# The rotation about the normal (drilling) has no stiffness: it must be restrained or otherwise
# treated by the model; no artificial stiffness is added.
const Shell8 = Element{ShellKind, PlaneStress, 8}

type_name(::Type{Shell8})   = "shell8"
spatial_dim(::Type{Shell8}) = 3
dof_types(::Type{Shell8})   = (UX, UY, UZ, RX, RY, RZ)
shape(::Type{Shell8})       = Quad8Shape()

# Local basis at the parametric point ξ: rows l, m (tangent, l along ∂x/∂ξ) and n (normal)
function shell_basis(shp, X, ξ)
    a, b = eachrow(shape_derivatives(shp, ξ) * X)
    n = cross(a, b)
    norm(n) > 0 || error("degenerate shell surface at ξ = $ξ")
    n = normalize(n)
    l = normalize(a)
    return [l'; cross(n, l)'; n']
end

# Normal at each node: the direction of its fibre
shell_normals(shp, X) = [shell_basis(shp, X, ξ)[3, :] for ξ in shape_nodes(shp)]

# Generalized strains at ξ, in the local basis, as matrices on the element DOFs (u, θ node by node):
#   membrane ε = (εx, εy, γxy), curvature κ = (κx, κy, κxy), transverse shear γ = (γyz, γxz)
# Returns (Bm, Bb, Bs, dA), with dA the area per unit of the parametric domain.
function shell_strain_matrices(shp, X, ξ, normals)
    R = shell_basis(shp, X, ξ)
    l, m, n = eachrow(R)
    dN, dA = jacobian(shape_derivatives(shp, ξ), X * R[1:2, :]')   # derivatives along l and m
    N = shape_functions(shp, ξ)

    Bm, Bb, Bs = zeros(3, 6length(N)), zeros(3, 6length(N)), zeros(2, 6length(N))
    for i in eachindex(N)
        dx, dy = dN[1, i], dN[2, i]
        u, θ = 6i-5:6i-3, 6i-2:6i                  # columns of node i
        # the rotation θ moves the fibre of node i by z θ × nᵢ: local rotations βx = rx ⋅ θ, βy = ry ⋅ θ
        rx, ry = -cross(normals[i], m), cross(normals[i], l)
        Bm[1, u] = dx * l;   Bm[2, u] = dy * m;    Bm[3, u] = dy * l + dx * m
        Bb[1, θ] = dx * ry;  Bb[2, θ] = -dy * rx;  Bb[3, θ] = dy * ry - dx * rx
        Bs[1, u] = dy * n;   Bs[1, θ] = -N[i] * rx
        Bs[2, u] = dx * n;   Bs[2, θ] =  N[i] * ry
    end
    return Bm, Bb, Bs, dA
end

# Stiffness of the section per unit area, the integrals through the thickness of the plane-stress D:
# membrane t D, bending t³/12 D, transverse shear κ G t with κ = 5/6
function section_stiffness(e::Shell8)
    t = e.property.t
    D = constitutive_matrix(e.material, e.property)
    return (membrane = t * D, bending = t^3 / 12 * D, shear = 5/6 * G(e.material.E, e.material.v) * t)
end

function element_stiffness(e::Shell8, coords)
    shp, X = shape(e), coordinate_matrix(coords)
    C = section_stiffness(e)
    normals = shell_normals(shp, X)
    n = 6 * length(nodes(e))

    Ke = zeros(n, n)
    for (ξ, w) in gauss_points_and_weights(shp, gauss_order(e))
        Bm, Bb, Bs, dA = shell_strain_matrices(shp, X, ξ, normals)
        Ke .+= (Bm' * C.membrane * Bm + Bb' * C.bending * Bb + Bs' * Bs * C.shear) * (dA * w)
    end
    return Ke
end
