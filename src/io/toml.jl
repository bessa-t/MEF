# Single entry point for the input file: only this file knows the TOML keys and row layouts.
# Everything downstream receives named, validated data.

# Element type of each structure
const ELEMENT_TYPES = Dict("2d_truss" => Truss2D, "3d_truss" => Truss3D, "2d_beam" => Beam,
                           "2d_frame" => Frame_2D, "3d_frame" => Frame_3D)

# Element property of each structure, read from an entry of [sections]
const PROPERTY_PARSERS = Dict(
    "2d_truss" => d -> TrussProperty(d["A"]),
    "3d_truss" => d -> TrussProperty(d["A"]),
    "2d_beam"  => d -> BeamProperty(d["Iz"]),
    "2d_frame" => d -> Frame2DProperty(d["A"], d["Iz"]),
    "3d_frame" => d -> Frame3DProperty(d["A"], d["Ix"], d["Iy"], d["Iz"],
                                       d["Jx"], d["Jy"], d["Jz"]),
)

function load_model(path::AbstractString)
    data  = TOML.parsefile(path)
    s     = build_structure(data)
    loads = get(data, "loads", Dict())

    u_pre = build_displacement_vector(s, parse_nodal_rows(data["mesh"]["boundary"], s, "boundary"))
    constant_loads = parse_constant_loads(get(loads, "constant_loads", []), s)
    f_vec, f_dist  = build_F_vector(s, parse_nodal_rows(get(loads, "nodal_loads", []), s, "nodal_loads"),
                                    constant_loads)

    # The solver and the reactions (R = K*u - F) use the total load
    F = f_vec .+ f_dist

    # Uniform load of each element in local components (qa, qt), needed for the internal forces
    element_q = [(qa = 0.0, qt = 0.0) for _ in s.elements]
    for (e, qx, qy) in constant_loads
        l = local_load(s.elements[e], element_coords(s, s.elements[e]), qx, qy)
        element_q[e] = (qa = element_q[e].qa + l.qa, qt = element_q[e].qt + l.qt)
    end

    return (; s, u_pre, F, f_vec, f_dist, element_q)
end

function build_structure(data)
    kind = data["structure"]
    haskey(ELEMENT_TYPES, kind) ||
        error("Unknown structure \"$kind\". Options: $(join(keys(ELEMENT_TYPES), ", "))")

    mesh  = data["mesh"]
    ElementType = ELEMENT_TYPES[kind]
    nodes = parse_nodes(mesh["nodes"], spatial_dim(ElementType))
    conn  = parse_connectivity(mesh["elements"], length(nodes))

    parse_property = PROPERTY_PARSERS[kind]
    materials = Dict(k => Material(v["E"], v["v"]) for (k, v) in data["materials"])
    sections  = Dict(k => parse_property(v)        for (k, v) in data["sections"])
    mats, props = assign_properties(mesh, length(conn), materials, sections)

    elements = [ElementType(conn[k], mats[k], props[k]) for k in eachindex(conn)]

    return Structure(kind, nodes, elements)
end

# Rows [x, y(, z)] -> node coordinates. dim = coordinates per node of the element type
function parse_nodes(rows, dim)
    for (k, row) in enumerate(rows)
        length(row) == dim || error("nodes: node $k has $(length(row)) coordinates, expected $dim")
    end
    return [Float64.(row) for row in rows]
end

# Rows [i, j] -> (i, j). The element number k is the position of the row.
function parse_connectivity(rows, n_nodes)
    conn = Tuple{Int,Int}[]
    for (k, row) in enumerate(rows)
        length(row) == 2 ||
            error("elements: element $k has $(length(row)) nodes, expected 2")
        i, j = Int(row[1]), Int(row[2])
        (1 <= i <= n_nodes && 1 <= j <= n_nodes) ||
            error("elements: element $k uses nodes ($i, $j), but the model has $n_nodes nodes")
        push!(conn, (i, j))
    end
    return conn
end

# Material and property of each element: the defaults, overridden by groups in file order.
function assign_properties(mesh, n_elements, materials, sections)
    mats = fill(materials[mesh["default_material"]], n_elements)
    props = fill(sections[mesh["default_section"]], n_elements)

    for g in get(mesh, "groups", [])
        for k in g["elements"]
            1 <= k <= n_elements ||
                error("groups: element $k does not exist (model has $n_elements elements)")
            haskey(g, "material") && (mats[k] = materials[g["material"]])
            haskey(g, "section")  && (props[k] = sections[g["section"]])
        end
    end

    return mats, props
end

# Rows [node, v1, ..., vd] (supports and nodal loads) -> pairs (node, values).
# One value per DOF of that node.
function parse_nodal_rows(rows, s::Structure, label)
    parsed = Tuple{Int,Vector{Float64}}[]

    for row in rows
        node   = Int(row[1])
        values = Float64.(row[2:end])

        1 <= node <= nnodes(s) ||
            error("$label: node $node does not exist (model has $(nnodes(s)) nodes)")
        d = length(node_dofs(s.dofmap, node))
        length(values) == d ||
            error("$label: node $node has $(length(values)) values, expected $d")

        push!(parsed, (node, values))
    end

    return parsed
end

# Rows [element, qx, qy] -> triples (element, qx, qy): uniform load per unit length of bar, in global
# axes. The frame accepts any bar; the beam only horizontal bars (checked by its stiffness) and qx = 0.
function parse_constant_loads(rows, s::Structure)
    parsed = Tuple{Int,Float64,Float64}[]

    for row in rows
        length(row) == 3 ||
            error("constant_loads: row $row has $(length(row)) values, expected 3 (element, qx, qy)")
        e, qx, qy = Int(row[1]), Float64(row[2]), Float64(row[3])

        s.kind in ("2d_beam", "2d_frame") ||
            error("constant_loads: not supported for structure \"$(s.kind)\"")
        1 <= e <= length(s.elements) ||
            error("constant_loads: element $e does not exist (model has $(length(s.elements)) elements)")
        (s.kind == "2d_frame" || qx == 0) ||
            error("constant_loads: element $e is a beam (no axial DOF), qx must be 0")

        push!(parsed, (e, qx, qy))
    end

    return parsed
end
