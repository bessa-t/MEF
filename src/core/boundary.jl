# supports: pairs (node, values) from parse_nodal_rows
function build_displacement_vector(s::Structure, supports)
    u_vec = fill(NaN, ndofs(s.dofmap))

    for (node, values) in supports
        u_vec[node_dofs(s.dofmap, node)] .= values
    end

    any(!isnan, u_vec) || error("boundary: no supports defined")
    return u_vec
end
