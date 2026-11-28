# Single place that knows the ParaView file: legacy VTK, ASCII, unstructured grid.

# Element type -> VTK cell type. The node order of the three elements is the VTK one.
const VTK_TYPES = Dict("tri3" => 5, "quad4" => 9, "quad8" => 23)

# Mesh and nodal displacements of a 2D solid model. u: full solution, numbered by s.dofmap.
function write_vtk(io::IO, s::Structure, u)
    n, ne = nnodes(s), length(s.elements)

    println(io, "# vtk DataFile Version 3.0")
    println(io, "DirectStiffness")                 # title
    println(io, "ASCII")
    println(io, "DATASET UNSTRUCTURED_GRID")

    println(io, "\nPOINTS $n double")
    for (x, y) in s.nodes
        println(io, "$x $y 0")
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
    println(io, "VECTORS displacement double")
    for k in 1:n
        ux, uy = u[node_dofs(s.dofmap, k)]
        println(io, "$ux $uy 0")
    end
end

function write_vtk(path::AbstractString, s::Structure, u)
    open(io -> write_vtk(io, s, u), path, "w")
    return path
end
