struct Structure{E<:Element}
    nodes::Vector{Vector{Float64}}    # coordinates; node k = nodes[k]
    elements::Vector{E}
    dofmap::DofMap
end

# The elements must be compatible; the DOF map comes from them
function Structure(nodes, elements)
    check_compatibility(elements)
    return Structure(nodes, elements, build_dofmap(length(nodes), elements))
end

nnodes(s::Structure) = length(s.nodes)

# Coordinates of the element's nodes, in the order of nodes(e): the X of the element methods
element_coords(s::Structure, e::Element) = map(n -> s.nodes[n], nodes(e))

function build_global_stiffness_matrix(s::Structure)
    n = ndofs(s.dofmap)

    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for e in s.elements
        idx = element_dofs(e, s.dofmap)
        Ke  = element_stiffness(e, element_coords(s, e))

        for b in eachindex(idx), a in eachindex(idx)
            push!(rows, idx[a])
            push!(cols, idx[b])
            push!(vals, Ke[a, b])
        end
    end

    return sparse(rows, cols, vals, n, n)
end

# Global internal forces: those of each element, summed at its DOFs
function build_internal_force_vector(s::Structure, u)
    f_int = zeros(ndofs(s.dofmap))

    for e in s.elements
        idx = element_dofs(e, s.dofmap)
        f_int[idx] .+= internal_force_vector(e, element_coords(s, e), u[idx])
    end

    return f_int
end
