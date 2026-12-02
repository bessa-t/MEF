module DirectStiffness
using LinearAlgebra, SparseArrays, TOML, Printf

include("isoparametric/shape_functions.jl")   # first: pure functions, depend on nothing else
include("isoparametric/integration.jl")
include("isoparametric/jacobian.jl")

include("core/material_property.jl")
include("core/element.jl")
include("core/dofmap.jl")
include("core/geometry.jl")

include("elements/structural/truss.jl")
include("elements/structural/bernoulli_beam.jl")
include("elements/structural/frame.jl")
include("elements/structural/shell.jl")
include("elements/solids/continuum.jl")
include("elements/solids/tri3.jl")
include("elements/solids/quad4.jl")
include("elements/solids/quad8.jl")
include("elements/solids/tet4.jl")
include("elements/solids/hex8.jl")

include("core/assemble.jl")
include("io/gmsh.jl")
include("io/toml.jl")
include("core/boundary.jl")
include("core/external_forces.jl")
include("core/solver.jl")
include("elements/internal_forces.jl")
include("io/report.jl")
include("io/vtk.jl")

# Reads the TOML and solves the model, without writing anything
function analyze(input_path::AbstractString)
    # relative paths are resolved from the project root, not from where Julia was started
    (; s, u_pre, F, element_q) = load_model(joinpath(@__DIR__, "..", input_path))

    K      = build_global_stiffness_matrix(s)
    u, R   = solve_system(K, F, u_pre)
    solid  = element_family(first(s.elements)) == :solid
    forces = solid ? nothing : element_internal_forces(s, u, element_q)

    stresses = solid ? [element_stresses(e, element_coords(s, e), u[element_dofs(e, s.dofmap)])
                        for e in s.elements] : nothing

    # residual: zero at the free DOFs (equilibrium), the support reactions at the prescribed ones
    f_int  = build_internal_force_vector(s, u)
    r      = f_int - F

    return (; s, K, F, u_pre, u, R, forces, f_int, r, stresses)
end

# Full analysis: analyze, then write outputs/<input name>: the .txt report of a bar model, or the
# .vtk file (ParaView) of a solid model, for which the residual check is also printed
function run_analysis(input_path::AbstractString;
                      output_dir = joinpath(@__DIR__, "..", "outputs"))
    (; s, F, u_pre, u, R, forces, f_int, r, stresses) = analyze(input_path)

    mkpath(output_dir)
    base = joinpath(output_dir, splitext(basename(input_path))[1])
    forces === nothing || return write_report(base * ".txt", s, F, u_pre, u, R, forces)

    @printf("Residual at the free DOFs: |r| / |f_int| = %.1e\n",
            norm(r[isnan.(u_pre)]) / norm(f_int))
    return write_vtk(base * ".vtk", s, "displacement" => u, "external_force" => F,
                     "internal_force" => f_int, "residual" => r; stresses)
end
end

# `julia src/Direct_Stiffness.jl [input.toml]` runs the analysis (default: inputs/2d_truss.toml)
if abspath(PROGRAM_FILE) == @__FILE__
    input = isempty(ARGS) ? "inputs/2d_truss.toml" : ARGS[1]
    println("Output written to ", normpath(DirectStiffness.run_analysis(input)))
end
