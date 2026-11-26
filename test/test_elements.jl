# Level 5: isolated elements

# One bar from the origin to `tip`: the element of type T and the coordinates of its nodes
bar(T, tip, property; E = 200.0) = (T((1, 2), DS.Material(E, 0.3), property), (zero(tip), tip))

@testset "5. element interface: $T" for (T, tip, property, dofs) in (
        (DS.Truss2D,  [2.0, 0.0],      DS.TrussProperty(3.0),        (DS.UX, DS.UY)),
        (DS.Truss3D,  [2.0, 0.0, 0.0], DS.TrussProperty(3.0),        (DS.UX, DS.UY, DS.UZ)),
        (DS.Beam,     [2.0, 0.0],      DS.BeamProperty(0.7),         (DS.UY, DS.RZ)),
        (DS.Frame_2D, [2.0, 0.0],      DS.Frame2DProperty(3.0, 0.7), (DS.UX, DS.UY, DS.RZ)),
        (DS.Frame_3D, [2.0, 0.0, 0.0], DS.Frame3DProperty(ones(7)...), instances(DS.DofType)))
    e, X = bar(T, tip, property)
    @test e isa T
    @test DS.nodes(e) == (1, 2)
    @test DS.spatial_dim(e) == length(tip)
    @test DS.dof_types(e) == dofs
    @test DS.element_family(e) == :structural
    @test e isa DS.StructuralElement
    @test !(e isa DS.SolidElement)

    d = length(dofs)
    @test DS.element_dofs(e, DS.build_dofmap(2, [e])) == 1:2d
    if T != DS.Frame_3D                          # no stiffness yet
        @test size(DS.element_stiffness(e, X)) == (2d, 2d)
    end
end

# A made-up 3-node solid: the interface does not assume 2 nodes
struct DummyKind <: DS.SolidKind end
struct DummyProperty <: DS.AbstractProperty end
const DummySolid = DS.Element{DummyKind, DummyProperty, 3}
DS.dof_types(::Type{DummySolid}) = (DS.UX, DS.UY)

@testset "5. made-up 3-node solid" begin
    e = DummySolid((3, 1, 2), DS.Material(1.0, 0.3), DummyProperty())
    @test DS.element_dofs(e, DS.build_dofmap(3, [e])) == [5, 6, 1, 2, 3, 4]
    @test DS.element_family(e) == :solid
    @test e isa DS.SolidElement
    @test !(e isa DS.StructuralElement)
end

@testset "5. bar geometry" begin
    e2, X2 = bar(DS.Truss2D, [3.0, 4.0], DS.TrussProperty(1.0))
    g2 = @inferred DS.bar_geometry(e2, X2)
    @test [g2.c, g2.s, g2.L] ≈ [0.6, 0.8, 5.0]

    e3, X3 = bar(DS.Truss3D, [2.0, 3.0, 6.0], DS.TrussProperty(1.0))
    g3 = @inferred DS.bar_geometry(e3, X3)
    @test [g3.l, g3.m, g3.n, g3.L] ≈ [2/7, 3/7, 6/7, 7.0]
end

@testset "5. 2D truss stiffness at $angle deg" for angle in (0, 30, 90)
    E, A, L = 200.0, 3.0, 2.5
    e, X = bar(DS.Truss2D, L * [cosd(angle), sind(angle)], DS.TrussProperty(A); E)
    c, s = cosd(angle), sind(angle)

    expected = E * A / L * [ c^2   c*s  -c^2  -c*s
                             c*s   s^2  -c*s  -s^2
                            -c^2  -c*s   c^2   c*s
                            -c*s  -s^2   c*s   s^2 ]
    @test DS.element_stiffness(e, X) ≈ expected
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
    property = DS.Frame2DProperty(A, Iz)
    expected = frame_local_stiffness(E, A, Iz, L)

    horizontal, X = bar(DS.Frame_2D, [L, 0.0], property; E)
    @test DS.element_stiffness(horizontal, X) ≈ expected

    rotated, X = bar(DS.Frame_2D, L * [cosd(30), sind(30)], property; E)
    T = DS.transformation_matrix(rotated, X)
    @test T * T' ≈ I(6)
    @test T[1:2, 1:2] ≈ [cosd(30) sind(30); -sind(30) cosd(30)]
    @test DS.element_stiffness(rotated, X) ≈ T' * expected * T
end

@testset "5. beam" begin
    E, Iz, L = 200.0, 0.7, 2.5
    property = DS.BeamProperty(Iz)

    expected = E * Iz / L^3 * [ 12    6L    -12    6L
                               6L    4L^2  -6L    2L^2
                              -12   -6L     12   -6L
                               6L    2L^2  -6L    4L^2 ]
    horizontal, X = bar(DS.Beam, [L, 0.0], property; E)
    @test DS.element_stiffness(horizontal, X) ≈ expected

    inclined, X = bar(DS.Beam, L * [cosd(30), sind(30)], property; E)
    @test_throws "not horizontal" DS.element_stiffness(inclined, X)
end

@testset "5. equivalent nodal loads add up to the resultant" begin
    L, qx, qy = 2.5, 1.2, -0.8
    e, X = bar(DS.Frame_2D, L * [cosd(30), sind(30)], DS.Frame2DProperty(3.0, 0.7))
    f = DS.equivalent_nodal_loads(e, X, qx, qy)

    @test f[1] + f[4] ≈ qx * L
    @test f[2] + f[5] ≈ qy * L
end

@testset "5. local_load on a vertical bar" begin
    e, X = bar(DS.Frame_2D, [0.0, 2.0], DS.Frame2DProperty(3.0, 0.7))
    q = DS.local_load(e, X, 0.0, -0.5)

    @test q.qa ≈ -0.5
    @test q.qt ≈ 0.0    atol = 1e-15
end

@testset "5. shear modulus" begin
    @test DS.G(180e6, 0.3) ≈ 180e6 / 2.6
end
