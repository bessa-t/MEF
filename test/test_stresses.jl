@testset "Solid stresses at local nodes" begin
    m = DS.Material(200., 0.25)
    for (kind, name, prop) in ((DS.Tri3, DS.Tri3Shape(), DS.PlaneStress(1.)),
                               (DS.Quad4, DS.Quad4Shape(), DS.PlaneStress(1.)),
                               (DS.Quad8, DS.Quad8Shape(), DS.PlaneStrain()),
                               (DS.Tet4, DS.Tet4Shape(), DS.Solid3D()),
                               (DS.Hex8, DS.Hex8Shape(), DS.Solid3D()))
        X = map(collect, DS.shape_nodes(name))
        e = kind(ntuple(identity, length(X)), m, prop)
        # u_x = y gives uniform engineering shear strain of one.
        u = reduce(vcat, [vcat(x[2], zeros(length(x)-1)) for x in X])
        σ = DS.element_stresses(e, X, u)
        expected = [0. 80. 0.; 80. 0. 0.; 0. 0. 0.]
        @test length(σ) == length(X)
        @test all(t -> t ≈ expected, σ)
    end

    # u_x = xy on a square gives εxx = y and γxy = x.
    e = DS.Quad4((1,2,3,4), m, DS.PlaneStrain())
    X = map(collect, DS.shape_nodes(DS.shape(e)))
    u = reduce(vcat, [[x*y, 0.] for (x,y) in X])
    σ = DS.element_stresses(e, X, u)
    for ((x, y), tensor) in zip(X, σ)
        @test tensor ≈ [240y 80x 0.; 80x 80y 0.; 0. 0. 80y]
    end
end
