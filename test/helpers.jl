const DS = DirectStiffness
const ROOT = normpath(joinpath(@__DIR__, ".."))

# The working examples with a single element type. 3d_frame is not implemented and is only tested
# as an expected failure.
const EXAMPLES = ("2d_truss", "2d_truss_trabalho1", "3d_truss", "2d_beam", "2d_frame")
const MIXED_EXAMPLE = "2d_frame_tie"

analyze_example(name) = DS.analyze("inputs/$name.toml")

# Rigid body modes of the unsupported structure, built from the node coordinates.
# Each mode is a global displacement vector, in the DOF order of the structure.
function rigid_modes(s)
    kind = DS.type_name(s.elements[1])          # only for models with a single element type
    # mode(f): f(x) gives the DOF values of the node at coordinates x
    mode(f) = reduce(vcat, [collect(Float64, f(x)) for x in s.nodes])

    if kind == "2d_truss"
        return [mode(x -> (1, 0)),
                mode(x -> (0, 1)),
                mode(x -> (-x[2], x[1]))]
    elseif kind == "3d_truss"
        axes = ([1, 0, 0], [0, 1, 0], [0, 0, 1])
        return vcat([mode(x -> t) for t in axes],
                    [mode(x -> cross(ω, x)) for ω in axes])
    elseif kind == "2d_beam"            # DOFs (uy, θ)
        return [mode(x -> (1, 0)),
                mode(x -> (x[1], 1))]
    elseif kind == "2d_frame"           # DOFs (ux, uy, θ)
        return [mode(x -> (1, 0, 0)),
                mode(x -> (0, 1, 0)),
                mode(x -> (-x[2], x[1], 1))]
    end
    error("rigid_modes: not defined for element type \"$kind\"")
end

# Writes `str` to a temporary .toml file and calls f(path)
function with_toml(f, str)
    mktempdir() do dir
        path = joinpath(dir, "model.toml")
        write(path, str)
        f(path)
    end
end
