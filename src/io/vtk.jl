# Single place that knows the ParaView file: legacy VTK, ASCII, unstructured grid.

# Element type -> VTK cell type. The node order of these elements is the VTK one.
const VTK_TYPES = Dict("tri3" => 5, "quad4" => 9, "quad8" => 23, "tet4" => 10, "hex8" => 12)

# A 2D or 3D vector as the three components of the file, with z = 0 in 2D
vtk_vector(v) = join(v, " ") * " 0"^(3 - length(v))

# Mesh and nodal vectors of a solid model. fields: pairs name => vector with one value per DOF,
# numbered by s.dofmap (the displacements first: ParaView takes the first one by default)
function write_vtk(io::IO, s::Structure, fields::Pair...)
    n, ne = nnodes(s), length(s.elements)

    println(io, "# vtk DataFile Version 3.0")
    println(io, "DirectStiffness")                 # title
    println(io, "ASCII")
    println(io, "DATASET UNSTRUCTURED_GRID")

    println(io, "\nPOINTS $n double")
    for x in s.nodes
        println(io, vtk_vector(x))
    end

    # one line per element: number of nodes, then the nodes, numbered from 0.
    # The header also gives the total count of numbers in these lines.
    println(io, "\nCELLS $ne ", sum(e -> 1 + length(nodes(e)), s.elements))
    for e in s.elements
        println(io, length(nodes(e)), " ", join(nodes(e) .- 1, " "))
    end

    println(io, "\nCELL_TYPES $ne")
    for e in s.elements
        println(io, VTK_TYPES[type_name(e)])
    end

    # one vector per node; ParaView expects three components
    println(io, "\nPOINT_DATA $n")
    for (name, values) in fields
        println(io, "VECTORS $name double")
        for k in 1:n
            println(io, vtk_vector(values[node_dofs(s.dofmap, k)]))
        end
    end
end

function write_vtk(path::AbstractString, s::Structure, fields::Pair...)
    open(io -> write_vtk(io, s, fields...), path, "w")
    return path
end
