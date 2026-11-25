# Level 2: properties of the global stiffness matrix

@testset "2. stiffness matrix: $name" for name in EXAMPLES
    (; s, K, u_pre) = analyze_example(name)
    n = length(s.nodes) * s.dofs_per_node

    @test size(K) == (n, n)
    @test K ≈ K'

    # The unsupported structure does not resist a rigid body motion.
    # (Counting zero eigenvalues would not work: the 3D truss also has internal mechanisms.)
    @testset "rigid body mode $k" for (k, r) in enumerate(rigid_modes(s))
        @test norm(K * r) <= 1e-12 * norm(K) * norm(r)
    end

    # Stable supports: Kff is positive definite
    free = findall(isnan, u_pre)
    @test issuccess(cholesky(Symmetric(K[free, free]); check = false))
end
