# Level 3: equilibrium. R = K*u - F closes by construction, so most of these tests go through
# the internal forces, which are computed by separate code.

@testset "3. residual and global equilibrium: $name" for name in EXAMPLES
    (; s, F, u_pre, R) = analyze_example(name)
    free = findall(isnan, u_pre)

    @test norm(R[free]) <= 1e-10 * norm(F)

    # ΣFx, ΣFy, ΣM, ...: loads and reactions do no work in a rigid body motion
    @testset "rigid body mode $k" for (k, r) in enumerate(rigid_modes(s))
        @test abs(dot(r, F + R)) <= 1e-10 * norm(F) * norm(r)
    end
end

# A bar in tension pulls node i towards j and node j towards i
@testset "3. joint equilibrium with N: $name" for name in ("2d_truss", "2d_truss_trabalho1", "3d_truss")
    (; s, F, u_pre, forces) = analyze_example(name)

    bar_forces = zeros(length(F))               # forces of the bars on the nodes
    for (e, f) in zip(s.elements, forces)
        i, j = DS.nodes(e)
        direction = normalize(s.nodes[j] - s.nodes[i])
        bar_forces[DS.node_dofs(s.dofmap, i)] .+= f.N .* direction
        bar_forces[DS.node_dofs(s.dofmap, j)] .-= f.N .* direction
    end

    free = findall(isnan, u_pre)
    @test norm(bar_forces[free] + F[free]) <= 1e-10 * norm(F)
end

# Transverse uniform load of each element, typed from the input files (elements not listed: 0)
const TRANSVERSE_LOADS = Dict("2d_beam"  => Dict(1 => -0.5),
                              "2d_frame" => Dict(2 => -0.5))

@testset "3. V-M relation along each bar: $name" for name in ("2d_beam", "2d_frame")
    (; s, forces) = analyze_example(name)

    @testset "element $k" for (k, (e, f)) in enumerate(zip(s.elements, forces))
        L  = DS.bar_geometry(e, DS.element_coords(s, e)).L
        qt = get(TRANSVERSE_LOADS[name], k, 0.0)

        @test f.Vj ≈ f.Vi + qt * L                      atol = 1e-10
        @test f.Mj ≈ f.Mi + f.Vi * L + qt * L^2 / 2     atol = 1e-10
    end
end

# Beam bars are numbered left to right: node n joins element n-1 (left) and element n (right)
@testset "3. continuity at the beam nodes" begin
    (; forces) = analyze_example("2d_beam")

    @testset "node $node" for (node, Fy, Mz) in ((2, 0.0, 0.0), (3, -10.0, 2.0))
        left, right = forces[node-1], forces[node]

        @test right.Vi - left.Vj ≈ Fy       atol = 1e-10    # jump of V = nodal force
        @test left.Mj - right.Mi ≈ Mz       atol = 1e-10    # drop of M = nodal moment
    end
end
