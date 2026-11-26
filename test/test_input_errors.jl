# Level 6: invalid inputs must fail with a clear message

# TOML of a small model: by default one horizontal bar from node 1 to node 2, pinned at node 1.
# Both structures used here have 2 DOFs per node.
function small_model(; structure = "2d_truss",
                       material  = "{ E = 1.0, v = 0.3 }",
                       section   = "{ A = 1.0 }",
                       nodes     = "[[0.0, 0.0], [1.0, 0.0]]",
                       elements  = "[[1, 2]]",
                       boundary  = "[[1, 0.0, 0.0], [2, nan, 0.0]]",
                       loads     = "")
    return """
    structure = "$structure"

    [materials]
    steel = $material

    [sections]
    sec_1 = $section

    [mesh]
    default_material = "steel"
    default_section = "sec_1"
    nodes = $nodes
    elements = $elements
    boundary = $boundary

    [loads]
    $loads
    """
end

analyze_string(str) = with_toml(DS.analyze, str)

@testset "6. input errors" begin
    # Guards the cases below: the unchanged model is valid, so each error comes from the change
    @testset "base models are valid" begin
        @test analyze_string(small_model()) isa NamedTuple
        @test analyze_string(small_model(structure = "2d_beam", section = "{ Iz = 1.0 }")) isa NamedTuple
    end

    @testset "unknown structure" begin
        @test_throws "Unknown structure" analyze_string(small_model(structure = "4d_truss"))
    end

    @testset "element with a missing node" begin
        @test_throws "elements: element 1 uses nodes (1, 3)" analyze_string(
            small_model(elements = "[[1, 3]]"))
    end

    @testset "node with the wrong dimension" begin
        @test_throws "node 1 has 3 coordinates, expected 2" analyze_string(
            small_model(nodes = "[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]"))
    end

    @testset "node without elements" begin
        @test_throws "node 3 is not used" analyze_string(
            small_model(nodes = "[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]"))
    end

    @testset "boundary row with the wrong number of values" begin
        @test_throws "expected 2" analyze_string(small_model(boundary = "[[1, 0.0]]"))
    end

    @testset "bar load on a truss" begin
        @test_throws "not supported" analyze_string(
            small_model(loads = "constant_loads = [[1, 0.0, -1.0]]"))
    end

    @testset "axial bar load on a beam" begin
        @test_throws "qx must be 0" analyze_string(
            small_model(structure = "2d_beam", section = "{ Iz = 1.0 }",
                        loads = "constant_loads = [[1, 1.0, -1.0]]"))
    end

    @testset "no supports" begin
        @test_throws "no supports defined" analyze_string(small_model(boundary = "[]"))
    end

    @testset "zero length bar" begin
        @test_throws "zero length" analyze_string(
            small_model(nodes = "[[0.0, 0.0], [0.0, 0.0]]"))
    end
end

# Expected failure: when the 3D frame is implemented, turn this into a normal test
@testset "6. 3d_frame is not implemented" begin
    @test_throws MethodError analyze_example("3d_frame")
end

# Known problem 1 (CLAUDE.md): solve_system does not check stability. Two collinear inclined bars
# with a free middle node are a mechanism, yet this geometry returns huge displacements instead of
# an error. Once the check exists, this reports "unexpected pass": replace it with @test_throws.
@testset "6. mechanism is rejected" begin
    # The round-off, and so the outcome, depends on the geometry and on E and A
    mechanism = small_model(material = "{ E = 180e6, v = 0.3 }",
                            section  = "{ A = 5.0e-3 }",
                            nodes    = "[[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]]",
                            elements = "[[1, 2], [2, 3]]",
                            boundary = "[[1, 0.0, 0.0], [3, 0.0, 0.0]]",
                            loads    = "nodal_loads = [[2, 0.0, -10.0]]")

    throws_error(str) = try
        analyze_string(str)
        false
    catch
        true
    end

    @test_broken throws_error(mechanism)
end
