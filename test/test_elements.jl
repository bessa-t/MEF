# Level 5: isolated elements

# One bar from the origin to `tip`
bar(tip, section; E = 200.0) =
    DS.Element(DS.element_geometry(1, 2, [zero(tip), tip]), DS.Material(E, 0.3), section)

@testset "5. 2D truss stiffness at $angle deg" for angle in (0, 30, 90)
    E, A, L = 200.0, 3.0, 2.5
    e = bar(L * [cosd(angle), sind(angle)], DS.TrussSection(A); E)
    c, s = cosd(angle), sind(angle)

    expected = E * A / L * [ c^2   c*s  -c^2  -c*s
                             c*s   s^2  -c*s  -s^2
                            -c^2  -c*s   c^2   c*s
                            -c*s  -s^2   c*s   s^2 ]
    @test DS.element_stiffness(e) ≈ expected
end

# Local stiffness of a 2D frame bar, DOFs (u, v, θ) at i and j
function frame_local_stiffness(E, A, I, L)
    a = E * A / L
    b, c, d = 12E * I / L^3, 6E * I / L^2, 2E * I / L
    return [  a   0    0   -a   0    0
              0   b    c    0  -b    c
              0   c   2d    0  -c    d
             -a   0    0    a   0    0
              0  -b   -c    0   b   -c
              0   c    d    0  -c   2d ]
end

@testset "5. 2D frame" begin
    E, A, Iz, L = 200.0, 3.0, 0.7, 2.5
    section  = DS.Frame_2D_Section(A, Iz)
    expected = frame_local_stiffness(E, A, Iz, L)

    horizontal = bar([L, 0.0], section; E)
    @test DS.element_stiffness(horizontal) ≈ expected

    rotated = bar(L * [cosd(30), sind(30)], section; E)
    T = DS.transformation_matrix(rotated)
    @test T * T' ≈ I(6)
    @test T[1:2, 1:2] ≈ [cosd(30) sind(30); -sind(30) cosd(30)]
    @test DS.element_stiffness(rotated) ≈ T' * expected * T
end

@testset "5. beam" begin
    E, Iz, L = 200.0, 0.7, 2.5
    section = DS.Beam_Section(Iz)

    expected = E * Iz / L^3 * [ 12    6L    -12    6L
                               6L    4L^2  -6L    2L^2
                              -12   -6L     12   -6L
                               6L    2L^2  -6L    4L^2 ]
    @test DS.element_stiffness(bar([L, 0.0], section; E)) ≈ expected

    inclined = bar(L * [cosd(30), sind(30)], section; E)
    @test_throws "not horizontal" DS.element_stiffness(inclined)
end

@testset "5. equivalent nodal loads add up to the resultant" begin
    L, qx, qy = 2.5, 1.2, -0.8
    e = bar(L * [cosd(30), sind(30)], DS.Frame_2D_Section(3.0, 0.7))
    f = DS.equivalent_nodal_loads(e, qx, qy)

    @test f[1] + f[4] ≈ qx * L
    @test f[2] + f[5] ≈ qy * L
end

@testset "5. local_load on a vertical bar" begin
    e = bar([0.0, 2.0], DS.Frame_2D_Section(3.0, 0.7))
    q = DS.local_load(e, 0.0, -0.5)

    @test q.qa ≈ -0.5
    @test q.qt ≈ 0.0    atol = 1e-15
end

@testset "5. shear modulus" begin
    @test DS.G(180e6, 0.3) ≈ 180e6 / 2.6
end
