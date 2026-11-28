# Single place that knows the mesh file: Gmsh MSH 2.2, ASCII. Only the standard library is used.
# The mesh holds geometry, connectivity and named physical groups; values come from the TOML.

# Gmsh element code -> (dimension, number of nodes): point, line, triangle, quadrilaterals
const GMSH_ELEMENTS = Dict(15 => (0, 1), 1 => (1, 2), 8 => (1, 3),
                           2 => (2, 3), 3 => (2, 4), 16 => (2, 8))

# Codes of the area elements -> element type
const GMSH_TYPES = Dict(2 => Tri3, 3 => Quad4, 16 => Quad8)

# Returns (; nodes, domains, edges):
#   nodes    coordinates [x, y]; only the nodes of the area elements, renumbered 1..N
#   domains  name => [(code, nodes), ...]   area groups (dimension 2)
#   edges    name => [(code, nodes), ...]   line and point groups (dimension 1 and 0)
function read_msh(path)
    isfile(path) || error("mesh_file: \"$path\" does not exist (generate it with Gmsh)")
    lines = strip.(readlines(path))

    # lines of a section, without the line with their count
    function section(name)
        first_line = findfirst(==("\$$name"), lines)
        last_line = findfirst(==("\$End$name"), lines)
        (first_line === nothing || last_line === nothing) &&
            error("$path: section \$$name not found")
        return lines[first_line+2:last_line-1]
    end

    # "2.2 0 8": version, 0 = ASCII, size of a float
    format = findfirst(==("\$MeshFormat"), lines)
    (format !== nothing && startswith(lines[format+1], "2.2 0")) ||
        error("$path: only MSH 2.2 ASCII is supported (Mesh.MshFileVersion = 2.2)")

    # dimension number "name" -> (dimension, number) => name
    names = Dict((parse(Int, d), parse(Int, g)) => String(strip(name, '"'))
                 for (d, g, name) in split.(section("PhysicalNames"), limit = 3))

    # tag x y z -> tag => [x, y]
    coords = Dict{Int,Vector{Float64}}()
    for line in section("Nodes")
        values = split(line)
        x, y, z = parse.(Float64, values[2:4])
        iszero(z) || error("$path: node $(values[1]) is out of the xy plane (z = $z)")
        coords[parse(Int, values[1])] = [x, y]
    end

    # id code ntags group (other tags) nodes...
    domains = Dict{String,Vector{Tuple{Int,Vector{Int}}}}()
    edges   = Dict{String,Vector{Tuple{Int,Vector{Int}}}}()
    for line in section("Elements")
        values = parse.(Int, split(line))
        id, code, ntags = values[1:3]
        haskey(GMSH_ELEMENTS, code) ||
            error("$path: element $id has the unsupported Gmsh type $code")
        dim = GMSH_ELEMENTS[code][1]
        group = (dim, ntags > 0 ? values[4] : 0)
        haskey(names, group) || error("$path: element $id is not in a named physical group")

        table = dim == 2 ? domains : edges
        push!(get!(table, names[group], []), (code, values[4+ntags:end]))
    end
    isempty(domains) && error("$path: no area elements in a named physical group")

    # renumber 1..N the nodes used by the area elements
    used = sort!(unique(t for elements in values(domains) for (_, conn) in elements for t in conn))
    id = Dict(tag => k for (k, tag) in enumerate(used))
    function renumber(conn)
        all(t -> haskey(id, t), conn) ||
            error("$path: nodes $conn of a boundary group do not belong to any area element")
        return [id[t] for t in conn]
    end
    renumber_table(table) =
        Dict(name => [(code, renumber(conn)) for (code, conn) in elements] for (name, elements) in table)

    return (; nodes = [coords[t] for t in used],
              domains = renumber_table(domains), edges = renumber_table(edges))
end
