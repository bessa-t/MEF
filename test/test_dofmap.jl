# Level 7: DOF map and models that mix element types

# 2D frame (nodes 1-2-3) with a truss tie (3-4)
@testset "7. DOF map: frame with a tie" begin
    material = DS.Material(200.0, 0.3)
    frame(i, j) = DS.Frame_2D((i, j), material, DS.Frame2DProperty(3.0, 0.7))
    tie(i, j)   = DS.Truss2D((i, j), material, DS.TrussProperty(0.5))
    elements = [frame(1, 2), frame(2, 3), tie(3, 4)]
    m = DS.build_dofmap(4, elements)

    @test DS.ndofs(m) == 11
    @test m.ids[(3, DS.RZ)] == 9
    @test m.dofs[9] == (3, DS.RZ)
    @test DS.node_dofs(m, 4) == [10, 11]
    @test !haskey(m.ids, (4, DS.RZ))
    @test DS.element_dofs(elements[2], m) == 4:9
    @test DS.element_dofs(elements[3], m) == [7, 8, 10, 11]
    @test_throws "node 5 is not used" DS.build_dofmap(5, elements)
end

# One type of element: node by node, d DOFs per node
@testset "7. DOF map of a single element type: $name" for name in EXAMPLES
    (; s) = analyze_example(name)
    d = length(DS.dof_types(s.elements[1]))

    @test DS.ndofs(s.dofmap) == d * length(s.nodes)
    @test all(DS.node_dofs(s.dofmap, n) == (n-1)*d+1 : n*d for n in eachindex(s.nodes))
end

# Cantilever 1-2 (clamped at 1), hung at its tip by a vertical tie to the pinned node 3.
# Under a tip load P, the bending stiffness 3EI/L^3 and the tie stiffness EA/h act in parallel.
@testset "7. mixed model: cantilever with a tie" begin
    E, A, Iz, At, L, h, P = 200.0, 3.0, 0.7, 0.05, 2.5, 1.5, 10.0
    material = DS.Material(E, 0.3)
    nodes    = [[0.0, 0.0], [L, 0.0], [L, h]]
    elements = [DS.Frame_2D((1, 2), material, DS.Frame2DProperty(A, Iz)),
                DS.Truss2D((2, 3), material, DS.TrussProperty(At))]
    s = DS.Structure("2d_frame", nodes, elements)

    u_pre = DS.build_displacement_vector(s, [(1, [0.0, 0.0, 0.0]), (3, [0.0, 0.0])])
    F, _  = DS.build_F_vector(s, [(2, [0.0, -P, 0.0])], [])
    u, R  = DS.solve_system(DS.build_global_stiffness_matrix(s), F, u_pre)
    beam, tie = DS.element_internal_forces(s, u, fill((qa = 0.0, qt = 0.0), 2))

    kb, kt = 3E * Iz / L^3, E * At / h
    v = -P / (kb + kt)                          # tip deflection
    dof(n, t) = s.dofmap.ids[(n, t)]

    @test u[dof(2, DS.UX)] ≈ 0            atol = 1e-12
    @test u[dof(2, DS.UY)] ≈ v
    @test u[dof(2, DS.RZ)] ≈ 3v / 2L
    @test tie.N  ≈ -kt * v
    @test beam.Mi ≈ kb * v * L                  # clamp moment, tension on the top face
    @test R[dof(1, DS.UY)] ≈ -kb * v
    @test R[dof(3, DS.UY)] ≈ -kt * v

    # Labels and the "DOFs per node" line (the tables of a mixed model are not handled yet)
    @test DS.dof_name(s, dof(2, DS.RZ)) == "u2θ"
    @test DS.dof_name(s, dof(3, DS.UY)) == "u3y"
    report = sprint(DS.write_report, s, F, u_pre, u, R, [beam, tie])
    @test occursin("DOFs per node  : 2 to 3", report)
end
