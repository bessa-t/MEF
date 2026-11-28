# Single entry point for the input file: only this file knows the TOML keys and row layouts.
# Everything downstream receives named, validated data.

# Element types accepted in the input, by name
const ELEMENT_TYPES = Dict(type_name(E) => E for E in (Truss2D, Truss3D, Beam, Frame_2D, Frame_3D))

# Solid types come from a mesh file (gmsh.jl); asking for one of them in [mesh] gives a clear message
const SOLID_NAMES = ("2d_solid", "tri3", "quad4", "quad8")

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
    haskey(data, "mesh_file") && return load_solid_model(data)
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
        error("element type \"$name\": solid elements are not implemented yet in [mesh], ",
              "use mesh_file")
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

# ---------------------------------------------------------------------------------------------------
# Solid models: the mesh comes from mesh_file, and [domains], [boundary] and [loads] give the values
# of its physical groups, by name.

# plane = "stress" or "strain" in [properties]
const PLANE_PROPERTIES = Dict("stress" => PlaneStress, "strain" => PlaneStrain)

# Keys of a [boundary] and of a [loads] entry, in the order of the DOFs of a node
const SUPPORT_KEYS = ("ux", "uy")
const TRACTION_KEYS = ("qx", "qy")

# Shape of a loaded edge, by Gmsh code
const EDGE_SHAPES = Dict(1 => Line2Shape())

function load_solid_model(data)
    (haskey(data, "structure") || haskey(data, "mesh")) &&
        error("mesh_file together with structure or [mesh] is not implemented yet: ",
              "a solid model takes its mesh only from the file")

    # relative paths are resolved from the project root
    mesh = read_msh(joinpath(@__DIR__, "..", "..", data["mesh_file"]))
    s = build_solid_structure(data, mesh)

    u_pre = build_displacement_vector(s, parse_group_supports(data["boundary"], mesh, s))
    f_vec = zeros(ndofs(s.dofmap))
    f_dist, _ = build_F_vector(s, parse_edge_loads(get(data, "loads", Dict()), mesh, s), [])

    return (; s, u_pre, F = f_vec .+ f_dist, f_vec, f_dist, element_q = [])
end

# [domains]: area group => { material, property }. Every area group of the mesh needs an entry.
function build_solid_structure(data, mesh)
    domains = data["domains"]
    for name in keys(mesh.domains)
        haskey(domains, name) || error("domains: no entry for the mesh group \"$name\"")
    end

    elements = SolidElement[]
    for name in sort!(collect(keys(domains)))
        entry = domains[name]
        group = lookup(mesh.domains, name, "domains (groups of the mesh)")
        v = lookup(data["materials"], entry["material"], "materials")
        material = Material(v["E"], v["v"])
        property = parse_plane_property(entry["property"],
                                        lookup(data["properties"], entry["property"], "properties"))
        append!(elements, [GMSH_TYPES[code](Tuple(conn), material, property) for (code, conn) in group])
    end

    allunique(Set(nodes(e)) for e in elements) ||
        error("domains: an element is in two area groups of the mesh")

    return Structure(mesh.nodes, map(identity, elements))    # narrows the element type of the vector
end

# Property of a 2D solid: { plane, t, gauss }. t is optional in plane strain (1), gauss always.
function parse_plane_property(name, entry)
    plane = get(entry, "plane", nothing)
    haskey(PLANE_PROPERTIES, plane) ||
        error("properties: \"$name\" needs plane = \"stress\" or \"strain\"")
    (plane == "strain" || haskey(entry, "t")) ||
        error("properties: \"$name\" has no \"t\", needed in plane stress")
    return PLANE_PROPERTIES[plane](get(entry, "t", 1.0), get(entry, "gauss", nothing))
end

# Values of a group entry, one per key; a missing key gives `missing_value`
function group_values(entry, keys_, missing_value, label)
    for key in keys(entry)
        key in keys_ || error("$label: unknown key \"$key\". Options: ", join(keys_, ", "))
    end
    return [Float64(get(entry, key, missing_value)) for key in keys_]
end

# [boundary]: edge or point group => { ux, uy }; a missing key leaves the DOF free.
# A node in two groups gets the supports of both. Returns pairs (node, values).
function parse_group_supports(boundary, mesh, s::Structure)
    supports = Dict{Int,Vector{Float64}}()
    for (name, entry) in boundary
        group = lookup(mesh.edges, name, "boundary (line and point groups of the mesh)")
        values = group_values(entry, SUPPORT_KEYS, NaN, "boundary: $name")

        for n in unique(n for (_, conn) in group for n in conn), (k, value) in enumerate(values)
            isnan(value) && continue
            node = get!(() -> fill(NaN, length(SUPPORT_KEYS)), supports, n)
            (isnan(node[k]) || node[k] == value) ||
                error("boundary: two groups prescribe different $(SUPPORT_KEYS[k]) at node $n")
            node[k] = value
        end
    end
    return collect(supports)
end

# [loads]: line group => { qx, qy }, traction (force per area) in global axes.
# Returns the equivalent pairs (node, values).
function parse_edge_loads(loads, mesh, s::Structure)
    nodal = Tuple{Int,Vector{Float64}}[]
    for (name, entry) in loads
        group = lookup(mesh.edges, name, "loads (line groups of the mesh)")
        qx, qy = group_values(entry, TRACTION_KEYS, 0.0, "loads: $name")

        for (code, conn) in group
            haskey(EDGE_SHAPES, code) ||
                error("loads: \"$name\" must be a group of 2-node lines (loads on points and on ",
                      "quadratic edges are not implemented yet)")
            owner = findfirst(e -> issubset(conn, nodes(e)), s.elements)
            owner === nothing && error("loads: edge $conn of \"$name\" is not part of any element")

            f = edge_nodal_loads(EDGE_SHAPES[code], s.nodes[conn], qx, qy,
                                 thickness(s.elements[owner].property))
            append!(nodal, [(n, f[a, :]) for (a, n) in enumerate(conn)])
        end
    end
    return nodal
end
