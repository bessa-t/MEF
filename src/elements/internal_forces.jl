# Internal forces of each bar. Every method returns a NamedTuple, so the report can print any structure.
V(x, q, c1)     = q * x + c1
M(x, q, c1, c2) = q * x^2 / 2 + c1 * x + c2

# Integration constants from the end displacements (v1, θ1) and (v2, θ2)
function integration_constants(EI, L, q, v1, θ1, v2, θ2)
    A = [ 12*EI/L^3    6*EI/L^2   -12*EI/L^3    6*EI/L^2
          -6*EI/L^2   -4*EI/L       6*EI/L^2   -2*EI/L
           0           EI           0           0
           EI          0            0           0       ]

    return A * [v1, θ1, v2 - q*L^4/(24*EI), θ2 - q*L^3/(6*EI)]
end

function bending_forces(EI, L, q, v1, θ1, v2, θ2)
    c1, c2, c3, c4 = integration_constants(EI, L, q, v1, θ1, v2, θ2)
    return (Vi = V(0, q, c1), Vj = V(L, q, c1), Mi = M(0, q, c1, c2), Mj = M(L, q, c1, c2))
end


function get_internal_forces(t::Union{Truss2D,Truss3D}, X, u_e, q = (qa = 0.0, qt = 0.0))
    L = bar_geometry(t, X).L
    u_local = transformation_matrix(t, X) * u_e
    return (N = t.material.E * t.property.A / L * (u_local[2] - u_local[1]),)
end

function get_internal_forces(e::Beam, X, u_e, q = (qa = 0.0, qt = 0.0))
    EI = e.material.E * e.property.Iz
    v1, θ1, v2, θ2 = u_e
    return bending_forces(EI, bar_geometry(e, X).L, q.qt, v1, θ1, v2, θ2)
end

function get_internal_forces(e::Frame_2D, X, u_e, q = (qa = 0.0, qt = 0.0))
    u_local = transformation_matrix(e, X) * u_e

    E, A, L = e.material.E, e.property.A, bar_geometry(e, X).L
    EI = E * e.property.Iz
    N0 = E * A / L * (u_local[4] - u_local[1])      # mean axial force (tension positive)

    # An axial load qa makes N vary linearly: N(x) = Ni - qa*x, with mean N0
    return (Ni = N0 + q.qa * L / 2, Nj = N0 - q.qa * L / 2,
            bending_forces(EI, L, q.qt, u_local[2], u_local[3], u_local[5], u_local[6])...)
end

# Stress resultants per unit length at the element's parametric centre, in the local basis there:
# N = t D ε, M = ∫ z σ dz = t³/12 D κ, Q = κ G t γ (shear correction factor κ = 5/6)
function get_internal_forces(e::Shell8, coords, u_e, q = nothing)
    shp, X = shape(e), coordinate_matrix(coords)
    C = section_stiffness(e)
    Bm, Bb, Bs, _ = shell_strain_matrices(shp, X, (0.0, 0.0), shell_normals(shp, X))
    N = C.membrane * (Bm * u_e)
    M = C.bending * (Bb * u_e)
    Q = C.shear * (Bs * u_e)
    return (Nxx = N[1], Nyy = N[2], Nxy = N[3], Mxx = M[1], Myy = M[2], Mxy = M[3], Qyz = Q[1], Qxz = Q[2])
end

# Nodal internal forces of a bar, in global axes (a solid integrates its stresses, see continuum.jl).
# The loads along the bar are in F, as nodal equivalents
internal_force_vector(e::StructuralElement, X, u_e) = element_stiffness(e, X) * u_e

# element_q: uniform load of each element, from load_model
function element_internal_forces(s::Structure, u, element_q)
    return [get_internal_forces(e, element_coords(s, e), u[element_dofs(e, s.dofmap)], q)
            for (e, q) in zip(s.elements, element_q)]
end

# Global Cauchy stress tensor, including the transverse stress in plane strain.
function element_stresses(e::SolidElement, X, u_e)
    shp = shape(e)
    coords = coordinate_matrix(X)
    D = constitutive_matrix(e.material, e.property)
    return map(shape_nodes(shp)) do ξ
        dNdx, _ = jacobian(shape_derivatives(shp, ξ), coords)
        σ = D * (strain_displacement(e.property, dNdx) * u_e)
        if e.property isa PlaneProperty
            xx, yy, xy = σ
            zz = e.property isa PlaneStrain ? e.material.v * (xx + yy) : 0.0
            return [xx xy 0.; xy yy 0.; 0. 0. zz]
        end
        xx, yy, zz, yz, xz, xy = σ
        return [xx xy xz; xy yy yz; xz yz zz]
    end
end
