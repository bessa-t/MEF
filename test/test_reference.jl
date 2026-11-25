# Level 4: reference solutions obtained independently of this code

const RTOL = 1e-8

axial_forces(forces) = [f.N for f in forces]

# Equilibrium + compatibility, one degree of static indeterminacy
@testset "4. reference: 2d_truss" begin
    (; u, R, forces) = analyze_example("2d_truss")
    P, L, h, EA = 10e3, 200.0, 100 * sqrt(3), 9e7      # kgf, cm

    @test axial_forces(forces) ≈ P * [1/4, -1/4, 1/2, -1/2, 1/2, -1/2, -1/2]  rtol = RTOL

    # DOFs: u1x u1y u2x u2y u3x u3y ...
    @test R[1] ≈ -P/2           rtol = RTOL
    @test R[5] ≈ -P/2           rtol = RTOL
    @test R[2] ≈ -P * h / 400   rtol = RTOL
    @test R[6] ≈  P * h / 400   rtol = RTOL
    @test u[3] ≈ P * L / (4EA)  rtol = RTOL
end

# Same truss in kN and m: linearity and consistency of units, with no value typed by hand
@testset "4. reference: 2d_truss_trabalho1" begin
    base  = analyze_example("2d_truss")
    other = analyze_example("2d_truss_trabalho1")

    @test axial_forces(other.forces) ≈ 1e-3 * axial_forces(base.forces)  rtol = RTOL
    @test other.R ≈ 1e-3 * base.R                                        rtol = RTOL
    @test other.u ≈ 1e-3 * base.u                                        rtol = RTOL
end

# Statically determinate: equilibrium of node 1
@testset "4. reference: 3d_truss" begin
    (; u, u_pre, R, forces) = analyze_example("3d_truss")
    L1, EA = 3.0, 9e5                                  # m, kN

    @test axial_forces(forces) ≈ [15, -5 * sqrt(13), 0]  rtol = RTOL
    @test u[3] ≈ 15 * L1 / EA                            rtol = RTOL    # u1z

    expected = zeros(length(R))
    expected[6] = -15      # R2z
    expected[8] = -10      # R3y
    expected[9] =  15      # R3z
    prescribed = findall(!isnan, u_pre)
    @test R[prescribed] ≈ expected[prescribed]           rtol = RTOL
end

# Force method
@testset "4. reference: 2d_beam" begin
    (; R) = analyze_example("2d_beam")

    # DOFs: u1y u1θ u2y u2θ u3y u3θ u4y u4θ
    @test R[1] ≈   37/7    rtol = RTOL
    @test R[2] ≈  181/21   rtol = RTOL
    @test R[7] ≈   40/7    rtol = RTOL
    @test R[8] ≈ -202/21   rtol = RTOL
end

# Slope-deflection, which neglects the axial deformation. This code does not, so the quantities
# that depend on it differ slightly and use a looser tolerance.
@testset "4. reference: 2d_frame" begin
    (; u, R, forces) = analyze_example("2d_frame")
    q, L, h = 0.5, 2.0, 2.0                            # kN/m, m
    EI, EA = 378.0, 9e5                                # kN.m2, kN
    approx = 1e-3

    # DOFs per node (ux, uy, θ): node 1 = 1:3, node 2 = 4:6, node 3 = 7:9, node 4 = 10:12
    @testset "vertical equilibrium and column shortening" begin
        @test R[2]  ≈ q * L / 2                  rtol = RTOL     # R1y
        @test R[11] ≈ q * L / 2                  rtol = RTOL     # R4y
        @test u[5]  ≈ -(q * L / 2) * h / EA      rtol = RTOL     # u2y
        @test u[8]  ≈ -(q * L / 2) * h / EA      rtol = RTOL     # u3y
    end

    @testset "joint rotations" begin
        θ = q * L^3 / (72 * EI)
        @test u[6] ≈ -θ                          rtol = approx   # θ2
        @test u[9] ≈  θ                          rtol = approx   # θ3
    end

    @testset "bending moments" begin
        corner = q * L^2 / 18
        base   = q * L^2 / 36
        left, beam, right = forces

        @test left.Mj  ≈ -corner                 rtol = approx
        @test beam.Mi  ≈ -corner                 rtol = approx
        @test beam.Mj  ≈ -corner                 rtol = approx
        @test right.Mi ≈ -corner                 rtol = approx
        @test left.Mi  ≈  base                   rtol = approx
        @test right.Mj ≈  base                   rtol = approx
        @test R[3]     ≈ -base                   rtol = approx   # R1θ
        @test R[12]    ≈  base                   rtol = approx   # R4θ
    end

    @testset "horizontal reactions" begin
        @test R[1]  ≈  q * L / 12                rtol = approx   # R1x
        @test R[10] ≈ -q * L / 12                rtol = approx   # R4x
    end

    @testset "symmetry" begin
        @test u[4] ≈ -u[7]                       rtol = 1e-12    # u2x = -u3x
        @test u[6] ≈ -u[9]                       rtol = 1e-12    # θ2 = -θ3
    end
end
