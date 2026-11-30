# Single place that knows the mesh file: Gmsh MSH 2.2, ASCII. Only the standard library is used.
# The mesh holds geometry, connectivity and named physical groups; values come from the TOML.

# Gmsh element code -> dimension: point, lines, triangle, quadrilaterals, tetrahedron, hexahedron
const GMSH_DIMENSIONS = Dict(15 => 0, 1 => 1, 8 => 1, 2 => 2, 3 => 2, 16 => 2, 4 => 3, 5 => 3)

# Codes of the domain elements -> element type
const GMSH_TYPES = Dict(2 => Tri3, 3 => Quad4, 16 => Quad8, 4 => Tet4, 5 => Hex8)

# The dimension d of the model is the highest one among the elements of the mesh: 2 or 3.
# Returns (; dim, nodes, domains, boundaries):
#   dim         d
#   nodes       coordinates [x, y] or [x, y, z]; only the nodes of the domains, renumbered 1..N
#   domains     name => [(code, nodes), ...]   groups of dimension d (areas or volumes)
#   boundaries  name => [(code, nodes), ...]   groups of lower dimension (surfaces, lines, points)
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

    # id code ntags group (other tags) nodes...  ->  (code, name of the group, nodes)
    elements = map(section("Elements")) do line
        values = parse.(Int, split(line))
        id, code, ntags = values[1:3]
        haskey(GMSH_DIMENSIONS, code) ||
            error("$path: element $id has the unsupported Gmsh type $code")
        group = (GMSH_DIMENSIONS[code], ntags > 0 ? values[4] : 0)
        haskey(names, group) || error("$path: element $id is not in a named physical group")
        return (code, names[group], values[4+ntags:end])
    end

    dim = maximum(GMSH_DIMENSIONS[code] for (code, _, _) in elements; init = 0)
    dim >= 2 || error("$path: no area or volume elements in a named physical group")

    # tag x y z -> tag => [x, y] or [x, y, z]
    coords = Dict{Int,Vector{Float64}}()
    for line in section("Nodes")
        values = split(line)
        xyz = parse.(Float64, values[2:4])
        (dim == 3 || iszero(xyz[3])) ||
            error("$path: node $(values[1]) is out of the xy plane (z = $(xyz[3]))")
        coords[parse(Int, values[1])] = xyz[1:dim]
    end

    # renumber 1..N the nodes used by the domain elements
    used = sort!(unique(t for (code, _, conn) in elements if GMSH_DIMENSIONS[code] == dim for t in conn))
    id = Dict(tag => k for (k, tag) in enumerate(used))

    domains    = Dict{String,Vector{Tuple{Int,Vector{Int}}}}()
    boundaries = Dict{String,Vector{Tuple{Int,Vector{Int}}}}()
    for (code, name, conn) in elements
        all(t -> haskey(id, t), conn) ||
            error("$path: nodes $conn of a boundary group do not belong to any domain element")
        table = GMSH_DIMENSIONS[code] == dim ? domains : boundaries
        push!(get!(table, name, []), (code, [id[t] for t in conn]))
    end

    return (; dim, nodes = [coords[t] for t in used], domains, boundaries)
end
