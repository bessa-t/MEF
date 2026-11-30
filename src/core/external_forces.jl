function local_load(e::Union{Beam,Frame_2D}, X, qx, qy)
    (; c, s) = bar_geometry(e, X)
    return (qa = c*qx + s*qy, qt = -s*qx + c*qy)
end

# Nodal equivalents of the uniform load, in global axes.
# Local vector (u, v, θ at i and j): [qa L/2, qt L/2, qt L²/12, qa L/2, qt L/2, -qt L²/12]
function equivalent_nodal_loads(e::Beam, X, qx, qy)
    L = bar_geometry(e, X).L
    return [qy*L/2, qy*L^2/12, qy*L/2, -qy*L^2/12]
end

function equivalent_nodal_loads(e::Frame_2D, X, qx, qy)
    L = bar_geometry(e, X).L
    qa, qt = local_load(e, X, qx, qy)
    f_local = [qa*L/2, qt*L/2, qt*L^2/12, qa*L/2, qt*L/2, -qt*L^2/12]
    return transformation_matrix(e, X)' * f_local          
end

# Length (edge) or area (face) per unit of the parametric domain. J = dNdξ * X has one row per
# parametric coordinate: the tangent vectors of the facet
facet_measure(J) = size(J, 1) == 1 ? norm(J) : norm(cross(J[1, :], J[2, :]))

# Nodal equivalents of a uniform traction q, force per area in global axes, on a facet of a solid: an
# edge of a 2D solid of thickness t, or a face of a 3D solid (t = 1).
# One row (fx, fy(, fz)) per facet node: f_a = integral of N_a q t dΓ
function facet_nodal_loads(shp, X, q, t)
    coords = coordinate_matrix(X)
    f = zeros(length(shape_nodes(shp)), length(q))
    for (ξ, w) in gauss_points_and_weights(shp, full_order(shp))
        dΓ = facet_measure(shape_derivatives(shp, ξ) * coords)
        f .+= shape_functions(shp, ξ) * q' .* (t * dΓ * w)
    end
    return f
end

# Adds to f the nodal equivalents of the traction q on one facet: shape shp, nodes conn, thickness t.
# The facet is an edge or a face of a solid, or the surface of a shell element (its own shape, t = 1);
# the forces go to the translation DOFs of the nodes.
function add_facet_load!(f, s::Structure, shp, conn, q, t)
    loads = facet_nodal_loads(shp, map(n -> s.nodes[n], conn), q, t)   # conn: vector or tuple
    for (a, n) in enumerate(conn)
        f[translation_dofs(s.dofmap, n)] .+= loads[a, :]
    end
    return f
end

# nodal_loads: pairs (node, values) from parse_nodal_rows
# constant_loads:  (element, qx, qy) from parse_constant_loads
# surface_loads:  (element, q) from parse_surface_loads, q per area of a shell, in global axes
# Returns (f_vec, f_dist): loads applied at the nodes and nodal equivalents of the distributed loads.
function build_F_vector(s::Structure, nodal_loads, constant_loads, surface_loads = [])
    n = ndofs(s.dofmap)
    f_vec = zeros(n)
    f_dist = zeros(n)

    for (node, values) in nodal_loads
        f_vec[node_dofs(s.dofmap, node)] .+= values
    end

    # Nodal equivalents of a uniform load (global components qx, qy), already in global axes
    for (e, qx, qy) in constant_loads
        element = s.elements[e]
        X = element_coords(s, element)
        f_dist[element_dofs(element, s.dofmap)] .+= equivalent_nodal_loads(element, X, qx, qy)
    end

    # The surface of a shell element is a facet of its own shape
    for (e, q) in surface_loads
        element = s.elements[e]
        add_facet_load!(f_dist, s, shape(element), nodes(element), q, 1.0)
    end

    # Trapezoidal loads: not wired in yet (trapezoidal_loads is neither an argument nor read from the TOML)
    # for (e, q1,q2) in trapezoidal_loads
    #     element = s.elements[e]
    #     L = bar_geometry(element, element_coords(s, element)).L
    #
    #     e_dofs = element_dofs(element, s.dofmap)
    #     half = length(e_dofs) ÷ 2
    #
    #     i,j = e_dofs[1:half][end-1:end]
    #     k,l = e_dofs[half+1:end][end-1:end]
    #
    #     f_dist[i] += (7*q1*L)/20 + (3*q2*L)/20
    #     f_dist[j] += (q1*L^2)/20 + (q2*L^2)/30
    #     f_dist[k] += (3*q1*L)/20 + (7*q2*L)/20
    #     f_dist[l] -= (q1*L^2)/30 + (q2*L^2)/20
    # end

    return (f_vec, f_dist)
end

