# Hypostatic structures must be rejected

# TOML of a 2D truss
truss(; nodes, elements, boundary, loads = "[]") = """
    structure = "2d_truss"

    [materials]
    steel = { E = 180e6, v = 0.3 }

    [properties]
    bar = { A = 5.0e-3 }

    [mesh]
    default_material = "steel"
    default_property = "bar"
    nodes    = $nodes
    elements = $elements
    boundary = $boundary

    [loads]
    nodal_loads = $loads
    """

throws_error(str) = try
    with_toml(DS.analyze, str)
    false
catch
    true
end

@testset "hypostatic: no supports" begin
    model = truss(nodes    = "[[0.0, 0.0], [1.0, 0.0]]",
                  elements = "[[1, 2]]",
                  boundary = "[]")

    @test_throws "no supports defined" with_toml(DS.analyze, model)
end

# Known problem 1 (CLAUDE.md): solve_system does not check stability. Two collinear inclined bars
# with a free middle node are a mechanism, yet this geometry returns huge displacements instead of
# an error. Once the check exists, this reports "unexpected pass": replace it with @test.
@testset "hypostatic: mechanism" begin
    # The round-off, and so the outcome, depends on the geometry and on E and A
    model = truss(nodes    = "[[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]]",
                  elements = "[[1, 2], [2, 3]]",
                  boundary = "[[1, 0.0, 0.0], [3, 0.0, 0.0]]",
                  loads    = "[[2, 0.0, -10.0]]")

    @test_broken throws_error(model)
end
