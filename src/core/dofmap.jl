# DOF map: the position of each degree of freedom in the global system. It only deals with numbering,
# from the connectivity and the dof_types of the elements.

# The order of declaration is the canonical order of the DOFs of a node
@enum DofType UX UY UZ RX RY RZ

struct DofMap
    ids  :: Dict{Tuple{Int,DofType},Int}    # (node, type) -> global number
    dofs :: Vector{Tuple{Int,DofType}}      # global number -> (node, type)
end

# A node has the union of the dof_types of its elements. Numbering is node by node.
function build_dofmap(n_nodes, elements)
    found = Set((n, t) for e in elements for n in nodes(e) for t in dof_types(e))
    used  = Set(n for (n, _) in found)
    for n in 1:n_nodes
        n in used || error("nodes: node $n is not used by any element")
    end

    dofs = sort!(collect(found))
    return DofMap(Dict(d => g for (g, d) in enumerate(dofs)), dofs)
end

ndofs(m::DofMap) = length(m.dofs)

# Global DOFs of node n, in canonical order (the order of the values in supports and nodal loads)
node_dofs(m::DofMap, n) = [m.ids[(n, t)] for t in instances(DofType) if haskey(m.ids, (n, t))]

# Global DOFs of the translations of node n (ux, uy(, uz)): where a force acts, also on a shell node
translation_dofs(m::DofMap, n) = [m.ids[(n, t)] for t in (UX, UY, UZ) if haskey(m.ids, (n, t))]

# Global DOFs of the element, node by node, in the order of the rows of Ke
element_dofs(e::Element, m::DofMap) = [m.ids[(n, t)] for n in nodes(e) for t in dof_types(e)]
