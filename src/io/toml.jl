# Single entry point for the input file: only this file knows the TOML keys and row layouts.
# Everything downstream receives named, validated data.

# Element types accepted in the input, by name
const ELEMENT_TYPES = Dict(type_name(E) => E for E in (Truss2D, Truss3D, Beam, Frame_2D, Frame_3D, Shell8))

# Solid types come from a mesh file (gmsh.jl); asking for one of them in [mesh] gives a clear message
const SOLID_NAMES = ("2d_solid", "3d_solid", "tri3", "quad4", "quad8", "tet4", "hex8")

# How each element type reads its entry of [properties]: property struct and keys, in field order
const PROPERTY_PARSERS = Dict(
    Truss2D  => (TrussProperty,   ("A",)),
    Truss3D  => (TrussProperty,   ("A",)),
    Beam     => (BeamProperty,    ("Iz",)),
    Frame_2D => (Frame2DProperty, ("A", "Iz")),
    Frame_3D => (Frame3DProperty, ("A", "Ix", "Iy", "Iz", "Jx", "Jy", "Jz")),
    Shell8   => (PlaneStress,     ("t",)),
)

function load_model(path::AbstractString)
    data  = TOML.parsefile(path)
    haskey(data, "mesh_file") && return load_solid_model(data)
    s     = build_structure(data)
    loads = get(data, "loads", Dict())

    u_pre = build_displacement_vector(s, parse_nodal_rows(data["mesh"]["boundary"], s, "boundary"))
    constant_loads = parse_constant_loads(get(loads, "constant_loads", []), s)
    f_vec, f_dist  = build_F_vector(s, parse_nodal_rows(get(loads, "nodal_loads", []), s, "nodal_loads"),
                                    constant_loads,
                                    parse_surface_loads(get(loads, "surface_loads", []), s))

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
    for (k, (E, c)) in enumerate(zip(types, conn))
        length(c) == node_count(E) ||
            error("elements: element $k has $(length(c)) nodes, expected $(node_count(E))")
    end
    nodes = parse_nodes(mesh["nodes"], spatial_dim(first(types)))

    materials = Dict(k => Material(v["E"], v["v"]) for (k, v) in data["materials"])
    elements = [E(conn[k], lookup(materials, mat_names[k], "materials"),
                  parse_property(E, prop_names[k],
                                 lookup(data["properties"], prop_names[k], "properties")))
                for (k, E) in enumerate(types)]

    # a shell integrates the plane-stress D through its thickness
    for k in findall(==(Shell8), types)
        check_elastic(mat_names[k], elements[k].material)
        elements[k].property.t > 0 || error("properties: \"$(prop_names[k])\" needs t > 0")
    end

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

# Material of a solid or a shell: the D of elasticity needs E > 0 and -1 < v < 0.5
check_elastic(name, m::Material) = (m.E > 0 && -1 < m.v < 0.5) ||
    error("materials: \"$name\" needs E > 0 and -1 < v < 0.5 (E = $(m.E), v = $(m.v))")

# Reads an entry of [properties] as the property of element type E. Extra keys are ignored, so one
# entry can serve several element types.
function parse_property(E, name, entry)
    Property, required = PROPERTY_PARSERS[E]
    for key in required
        haskey(entry, key) ||
            error("properties: \"$name\" has no \"$key\", needed by $(type_name(E))")
    end
    values = (entry[key] for key in required)
    # a property with an integration order (shells) also takes gauss, which is optional
    hasfield(Property, :gauss) && return Property(values..., get(entry, "gauss", nothing))
    return Property(values...)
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
    conn = Tuple[]
    for (k, row) in enumerate(rows)
        c = Tuple(Int.(row))
        all(n -> 1 <= n <= n_nodes, c) ||
            error("elements: element $k uses nodes $c, but the model has $n_nodes nodes")
        push!(conn, c)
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

# Rows [element, qx, qy, qz] -> pairs (element, q): uniform load per unit area of a shell, in global
# axes (a pressure p on a horizontal shell is qz = -p)
function parse_surface_loads(rows, s::Structure)
    parsed = Tuple{Int,Vector{Float64}}[]
    for row in rows
        length(row) == 4 ||
            error("surface_loads: row $row has $(length(row)) values, expected 4 (element, qx, qy, qz)")
        e = Int(row[1])
        1 <= e <= length(s.elements) ||
            error("surface_loads: element $e does not exist (model has $(length(s.elements)) elements)")
        s.elements[e] isa Shell8 ||
            error("surface_loads: only for shell elements, element $e is $(type_name(s.elements[e]))")
        push!(parsed, (e, Float64.(row[2:4])))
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

# Keys of a [boundary] and of a [loads] entry, in the order of the DOFs of a node. A 2D model uses
# the first two
const SUPPORT_KEYS = ("ux", "uy", "uz")
const TRACTION_KEYS = ("qx", "qy", "qz")
const FORCE_KEYS = ("fx", "fy", "fz")

# Gmsh code of a point
const GMSH_POINT = 15

# Loaded facets (edges in 2D, faces in 3D): dimension of the model => Gmsh code => shape
const FACET_SHAPES = Dict(2 => Dict(1 => Line2Shape(), 8 => Line3Shape()),
                          3 => Dict(2 => Tri3Shape(), 3 => Quad4Shape()))
const FACET_NAMES = Dict(2 => "lines of 2 or 3 nodes", 3 => "3-node triangles or 4-node quadrilaterals")

function load_solid_model(data)
    (haskey(data, "structure") || haskey(data, "mesh")) &&
        error("mesh_file together with structure or [mesh] is not implemented yet: ",
              "a solid model takes its mesh only from the file")

    # relative paths are resolved from the project root
    mesh = read_msh(joinpath(@__DIR__, "..", "..", data["mesh_file"]))
    s = build_solid_structure(data, mesh)

    loads  = get(data, "loads", Dict())
    u_pre  = build_displacement_vector(s, parse_group_supports(data["boundary"], mesh))
    f_vec, _ = build_F_vector(s, parse_point_loads(loads, mesh), [])
    f_dist = parse_facet_loads(loads, mesh, s)

    return (; s, u_pre, F = f_vec .+ f_dist, f_vec, f_dist, element_q = [])
end

# [domains]: area (2D) or volume (3D) group => { material, property }. Every such group of the mesh
# needs an entry.
function build_solid_structure(data, mesh)
    domains = data["domains"]
    for name in keys(mesh.domains)
        haskey(domains, name) || error("domains: no entry for the mesh group \"$name\"")
    end

    elements = SolidElement[]
    for name in sort!(collect(keys(domains)))
        entry = domains[name]
        group = lookup(mesh.domains, name, "domains (groups of the mesh)")
        mat = lookup(data["materials"], entry["material"], "materials")
        material = Material(mat["E"], mat["v"])
        check_elastic(entry["material"], material)
        property = parse_solid_property(entry["property"],
                                        lookup(data["properties"], entry["property"], "properties"),
                                        mesh.dim)
        append!(elements, [GMSH_TYPES[code](Tuple(conn), material, property) for (code, conn) in group])
    end

    allunique(Set(nodes(e)) for e in elements) ||
        error("domains: an element is in two domain groups of the mesh")

    return Structure(mesh.nodes, map(identity, elements))    # narrows the element type of the vector
end

# Property of a solid, by the dimension of the mesh. gauss is always optional.
#   3D: { gauss }
#   2D: { plane, t, gauss }, with t optional in plane strain (1)
function parse_solid_property(name, entry, dim)
    dim == 3 && return Solid3D(get(entry, "gauss", nothing))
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

# [boundary]: boundary group => { ux, uy(, uz) }; a missing key leaves the DOF free.
# A node in two groups gets the supports of both. Returns pairs (node, values).
function parse_group_supports(boundary, mesh)
    support_keys = SUPPORT_KEYS[1:mesh.dim]
    supports = Dict{Int,Vector{Float64}}()
    for (name, entry) in boundary
        group = lookup(mesh.boundaries, name, "boundary (boundary groups of the mesh)")
        values = group_values(entry, support_keys, NaN, "boundary: $name")

        for n in unique(n for (_, conn) in group for n in conn), (k, value) in enumerate(values)
            isnan(value) && continue
            node = get!(() -> fill(NaN, mesh.dim), supports, n)
            (isnan(node[k]) || node[k] == value) ||
                error("boundary: two groups prescribe different $(support_keys[k]) at node $n")
            node[k] = value
        end
    end
    return collect(supports)
end

# [loads]: boundary group => values in global axes, by the kind of the group:
#   point group                      { fx, fy(, fz) }  force, applied at each point of the group
#   line (2D) or surface (3D) group  { qx, qy(, qz) }  traction (force per area)
is_point_group(group) = all(code == GMSH_POINT for (code, _) in group)

# Point groups of [loads]. Returns pairs (node, values).
function parse_point_loads(loads, mesh)
    point_loads = Tuple{Int,Vector{Float64}}[]
    for (name, entry) in loads
        group = lookup(mesh.boundaries, name, "loads (boundary groups of the mesh)")
        is_point_group(group) || continue

        values = group_values(entry, FORCE_KEYS[1:mesh.dim], 0.0, "loads: $name")
        append!(point_loads, [(only(conn), values) for (_, conn) in group])
    end
    return point_loads
end

# Line and surface groups of [loads]. Returns f_dist: the nodal equivalents of the tractions, one
# entry per DOF.
function parse_facet_loads(loads, mesh, s::Structure)
    shapes = FACET_SHAPES[mesh.dim]
    f_dist = zeros(ndofs(s.dofmap))
    elements_of_node = [Int[] for _ in s.nodes]
    for (k, e) in enumerate(s.elements), n in nodes(e)
        push!(elements_of_node[n], k)
    end

    for (name, entry) in loads
        group = lookup(mesh.boundaries, name, "loads (boundary groups of the mesh)")
        is_point_group(group) && continue
        q = group_values(entry, TRACTION_KEYS[1:mesh.dim], 0.0, "loads: $name")

        for (code, conn) in group
            haskey(shapes, code) ||
                error("loads: \"$name\" must be a group of points or of $(FACET_NAMES[mesh.dim]) ",
                      "(other loads are not implemented yet)")
            # thickness of the elements on the facet (1 in 3D): one element on the outer boundary,
            # two on an interface
            t = unique(thickness(s.elements[k].property) for k in elements_of_node[conn[1]]
                       if issubset(conn, nodes(s.elements[k])))
            isempty(t) && error("loads: facet $conn of \"$name\" is not part of any element")
            length(t) == 1 ||
                error("loads: facet $conn of \"$name\" lies between elements of different thickness")

            add_facet_load!(f_dist, s, shapes[code], conn, q, only(t))
        end
    end
    return f_dist
end
