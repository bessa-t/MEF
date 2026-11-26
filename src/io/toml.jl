# Single entry point for the input file: only this file knows the TOML keys and row layouts.
# Everything downstream receives named, validated data.

# Element types accepted in the input, by name
const ELEMENT_TYPES = Dict(type_name(E) => E for E in (Truss2D, Truss3D, Beam, Frame_2D, Frame_3D))

# Planned element types: asking for one of them gives a clear message
const SOLID_NAMES = ("2d_solid", "tri3", "quad4")

# How each element type reads its entry of [properties]: property struct and keys, in field order
const PROPERTY_PARSERS = Dict(
    Truss2D  => (TrussProperty,   ("A",)),
    Truss3D  => (TrussProperty,   ("A",)),
    Beam     => (BeamProperty,    ("Iz",)),
    Frame_2D => (Frame2DProperty, ("A", "Iz")),
    Frame_3D => (Frame3DProperty, ("A", "Ix", "Iy", "Iz", "Jx", "Jy", "Jz")),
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
    haskey(data, "mesh_file") &&
        error("mesh_file: solid models (Gmsh meshes) are not implemented yet")
    haskey(data, "sections") &&
        error("[sections] was renamed to [properties], and default_section to default_property")

    mesh = data["mesh"]
    conn = parse_connectivity(mesh["elements"], length(mesh["nodes"]))
    isempty(conn) && error("elements: the model has no elements")

    names, mat_names, prop_names = assign_names(mesh, default_element(data, mesh), length(conn))
    types = element_type.(names)
    check_compatibility(types)
    nodes = parse_nodes(mesh["nodes"], spatial_dim(first(types)))

    materials = Dict(k => Material(v["E"], v["v"]) for (k, v) in data["materials"])
    elements = [E(conn[k], lookup(materials, mat_names[k], "materials"),
                  parse_property(E, prop_names[k],
                                 lookup(data["properties"], prop_names[k], "properties")))
                for (k, E) in enumerate(types)]

    return Structure(nodes, elements)
end

# `structure = "..."` at the top is a shortcut for mesh.default_element
function default_element(data, mesh)
    top, inside = haskey(data, "structure"), haskey(mesh, "default_element")
    top && inside && error("use either structure or mesh.default_element, not both")
    top || inside || error("element type not given: set structure or mesh.default_element")
    return top ? data["structure"] : mesh["default_element"]
end

function element_type(name)
    name in SOLID_NAMES &&
        error("element type \"$name\": solid elements are not implemented yet")
    haskey(ELEMENT_TYPES, name) || error("Unknown element type \"$name\". Options: ",
                                         join(sort!(collect(keys(ELEMENT_TYPES))), ", "))
    return ELEMENT_TYPES[name]
end

lookup(table, name, label) =
    haskey(table, name) ? table[name] : error("$label: \"$name\" is not defined")

# Reads an entry of [properties] as the property of element type E. Extra keys are ignored, so one
# entry can serve several element types.
function parse_property(E, name, entry)
    Property, required = PROPERTY_PARSERS[E]
    for key in required
        haskey(entry, key) ||
            error("properties: \"$name\" has no \"$key\", needed by $(type_name(E))")
    end
    return Property((entry[key] for key in required)...)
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

# Names of the element type, material and property of each element: the defaults, overridden by
# groups in file order.
function assign_names(mesh, default_type, n_elements)
    types = fill(default_type, n_elements)
    mats  = fill(mesh["default_material"], n_elements)
    props = fill(mesh["default_property"], n_elements)

    for g in get(mesh, "groups", [])
        haskey(g, "section") && error("groups: \"section\" was renamed to \"property\"")
        for k in g["elements"]
            1 <= k <= n_elements ||
                error("groups: element $k does not exist (model has $n_elements elements)")
            haskey(g, "element")  && (types[k] = g["element"])
            haskey(g, "material") && (mats[k]  = g["material"])
            haskey(g, "property") && (props[k] = g["property"])
        end
    end

    return types, mats, props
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
# axes. A frame accepts any bar load; a beam only qx = 0 (its stiffness requires it to be horizontal).
function parse_constant_loads(rows, s::Structure)
    parsed = Tuple{Int,Float64,Float64}[]

    for row in rows
        length(row) == 3 ||
            error("constant_loads: row $row has $(length(row)) values, expected 3 (element, qx, qy)")
        e, qx, qy = Int(row[1]), Float64(row[2]), Float64(row[3])

        1 <= e <= length(s.elements) ||
            error("constant_loads: element $e does not exist (model has $(length(s.elements)) elements)")
        element = s.elements[e]
        element isa Union{Beam,Frame_2D} ||
            error("constant_loads: not supported for element $e ($(type_name(element)))")
        (element isa Frame_2D || qx == 0) ||
            error("constant_loads: element $e is a beam (no axial DOF), qx must be 0")

        push!(parsed, (e, qx, qy))
    end

    return parsed
end
