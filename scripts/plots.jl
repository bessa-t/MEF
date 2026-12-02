# Figures of the report (trabalho 3), from the examples in inputs/, with the labels in Portuguese:
#   julia --project=. scripts/plots.jl      -> relatorios/r3/figures/*.pdf
# The list of figures is fixed here; the values come from analyze, so the figures follow the solver.
# Run with --stresses to render only the nodal stress figures.
using CairoMakie, LinearAlgebra, Printf
include(joinpath(@__DIR__, "..", "src", "Direct_Stiffness.jl"))
using .DirectStiffness: analyze, node_dofs, ndofs, nodes, type_name

const FIGURES = joinpath(@__DIR__, "..", "relatorios", "r3", "figures")

# Tick labels with a decimal comma, with as few decimals as the values need
function comma(values)
    exact(d) = all(v -> isapprox(round(v, digits = d), v; atol = 1e-9), values)
    d = something(findfirst(exact, 0:6), 7) - 1
    format = Printf.Format("%.$(d)f")
    return [replace(Printf.format(format, round(v, digits = d) + 0.0), "." => ",", "-" => "−")
            for v in values]
end

# ---------------------------------------------------------------------------------------------------
# Cantilever beam (inputs/beam_*.toml), kN and m: tip deflection against the number of DOFs

const BEAM = (E = 200e6, ν = 0.25, L = 1.0, h = 0.15, b = 0.1, q = 150.0)

# Analytical tip deflection under the load per length w = q b: Euler–Bernoulli, and Timoshenko
# (with the shear term, κ = 5/6)
function beam_reference((; E, ν, L, h, b, q) = BEAM)
    w, I, A, G = q * b, b * h^3 / 12, b * h, E / (2 * (1 + ν))
    bernoulli = w * L^4 / (8 * E * I)
    return (; bernoulli, timoshenko = bernoulli + w * L^2 / (2 * 5/6 * G * A))
end

# Inputs of each element type, coarse to fine
const BEAM_SERIES = [
    "Q4" => ["beam_q4", "beam_q4_16x4", "beam_q4_32x8"],
    "T3" => ["beam_t3", "beam_t3_16x4", "beam_t3_32x8"],
    "Q8" => ["beam_q8", "beam_q8_16x4", "beam_q8_32x8"],
]

# Tip deflection (downwards positive): mean of uy over the nodes at x = L
function tip_deflection(r)
    tip = [n for (n, x) in enumerate(r.s.nodes) if x[1] ≈ BEAM.L]
    return -sum(r.u[node_dofs(r.s.dofmap, n)[2]] for n in tip) / length(tip)
end

function beam_convergence()
    ref = beam_reference()
    fig = Figure(size = (600, 400))
    ax = Axis(fig[1, 1], xscale = log10, xticks = [50, 100, 200, 500, 1000, 2000],
              xtickformat = comma, ytickformat = comma, xlabel = "graus de liberdade",
              ylabel = "flecha na extremidade livre [mm]", title = "Viga em balanço: convergência")

    hlines!(ax, [ref.timoshenko * 1e3], color = :black, label = "Timoshenko")
    hlines!(ax, [ref.bernoulli * 1e3], color = :gray, linestyle = :dash, label = "Euler–Bernoulli")
    for (name, inputs) in BEAM_SERIES
        results = [analyze("inputs/$input.toml") for input in inputs]
        dofs = [ndofs(r.s.dofmap) for r in results]
        scatterlines!(ax, dofs, [tip_deflection(r) * 1e3 for r in results], label = name)
    end
    axislegend(ax, position = :rb)
    return fig
end

# ---------------------------------------------------------------------------------------------------
# Deformed meshes, coloured by the magnitude of the displacement

magnitude(v) = sqrt(sum(abs2, v))

function solve(input)
    r = analyze("inputs/$input.toml")
    return (; s = r.s, u = [r.u[node_dofs(r.s.dofmap, n)] for n in eachindex(r.s.nodes)])
end

# Largest size of a model
extent(s) = maximum(reduce((a, b) -> max.(a, b), s.nodes) .- reduce((a, b) -> min.(a, b), s.nodes))

# 2D: nodes of an element along its boundary (a Q8 goes through its mid-side nodes) and the local
# nodes of the triangles that fill it
ring(e) = type_name(e) == "quad8" ? collect(nodes(e))[[1, 5, 2, 6, 3, 7, 4, 8]] : collect(nodes(e))
const TRIANGLES = Dict(
    "tri3"  => [(1, 2, 3)],
    "quad4" => [(1, 2, 3), (1, 3, 4)],
    "quad8" => [(1, 5, 8), (5, 2, 6), (6, 3, 7), (7, 4, 8), (5, 6, 7), (5, 7, 8)])

edges(P, polygons) = [P[p[k]] => P[p[mod1(k + 1, length(p))]] for p in polygons for k in eachindex(p)]

function draw_2d(model; scale, colorrange, unit, u_unit, u_factor, titles)
    (; s, u) = model
    X = [x .+ scale .* d for (x, d) in zip(s.nodes, u)]
    faces = reduce(vcat, [[nodes(e)[t[k]] for k in 1:3]' for e in s.elements
                          for t in TRIANGLES[type_name(e)]])
    rings = ring.(s.elements)

    subtitle = "$(titles[2])deslocamentos × $(round(Int, scale))"
    return field_2d(X, faces, rings, u_factor .* magnitude.(u); colorrange, unit,
                    title = titles[1], subtitle, label = "|u| [$u_unit]", original = s.nodes)
end

function field_2d(X, faces, rings, values; colorrange, unit, title, subtitle, label, original = nothing)
    bounds = isnothing(original) ? X : [original; X]
    # 500 points along the longer side, in the proportions of the drawing
    low  = reduce((a, b) -> min.(a, b), bounds)
    high = reduce((a, b) -> max.(a, b), bounds)
    w, h = high .- low
    width, height = w >= h ? (500, 500h / w) : (450w / h, 450)

    fig = Figure()
    ax = Axis(fig[1, 1]; aspect = DataAspect(), width, height, xlabel = "x [$unit]",
              ylabel = "y [$unit]", xtickformat = comma, ytickformat = comma,
              title, subtitle)
    if original !== nothing
        linesegments!(ax, edges(Point2f.(original), rings), color = (:gray, 0.5), linewidth = 0.5)
    end
    mesh!(ax, permutedims(reduce(hcat, X)), faces, color = values,
          colormap = :viridis, colorrange = colorrange)
    linesegments!(ax, edges(Point2f.(X), rings), color = :black, linewidth = 0.4)
    Colorbar(fig[1, 2]; colormap = :viridis, colorrange, label, tickformat = comma)
    resize_to_layout!(fig)                    # the figure takes the size of the drawing
    return fig
end

# 3D: faces of a solid element, ordered so that the normal points outwards
const FACES = Dict(
    "hex8" => ((1, 4, 3, 2), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8)),
    "tet4" => ((1, 3, 2), (1, 2, 4), (2, 3, 4), (1, 4, 3)))

# Faces that belong to a single element: the surface of the body
function boundary_faces(s)
    found = Dict{Vector{Int},Vector{Vector{Int}}}()
    for e in s.elements, f in FACES[type_name(e)]
        face = [nodes(e)[a] for a in f]
        push!(get!(found, sort(face), Vector{Int}[]), face)
    end
    return [only(v) for v in values(found) if length(v) == 1]
end

# Orthographic view: VIEW points to the observer, RIGHT and UP are the axes of the drawing
const VIEW  = normalize([0.55, 0.35, 1.0])
const RIGHT = normalize(cross([0.0, 1.0, 0.0], VIEW))
const UP    = cross(VIEW, RIGHT)
project(x) = Point2f(dot(RIGHT, x), dot(UP, x))

# Faces turned to the observer, the farthest first (they are painted in this order)
function visible_faces(X, faces)
    normal(f) = cross(X[f[3]] - X[f[1]], X[f[end]] - X[f[2]])
    seen = [f for f in faces if dot(normal(f), VIEW) > 0]
    return sort!(seen; by = f -> sum(dot(X[n], VIEW) for n in f) / length(f))
end

function draw_3d(model; scale, colorrange, unit, u_unit, u_factor, titles)
    (; s, u) = model
    X = [x .+ scale .* d for (x, d) in zip(s.nodes, u)]
    faces = boundary_faces(s)
    before, after = visible_faces(s.nodes, faces), visible_faces(X, faces)
    values = [u_factor * sum(magnitude(u[n]) for n in f) / length(f) for f in after]
    P0, P = project.(s.nodes), project.(X)

    # the axes triad goes to the lower left corner of the drawing
    all_points = [P0; P]
    low  = Point2f(minimum(first, all_points), minimum(last, all_points))
    high = Point2f(maximum(first, all_points), maximum(last, all_points))
    arm = 0.09f0 * (high[2] - low[2])
    origin = low - Point2f(1.6f0 * arm, 0)
    w, h = high - origin + Point2f(0, 0.3f0 * arm)
    width, height = 450w / h, 450

    fig = Figure()
    ax = Axis(fig[1, 1]; aspect = DataAspect(), width, height, title = titles[1],
              subtitle = "$(titles[2])deslocamentos × $(round(Int, scale))")
    hidedecorations!(ax)
    hidespines!(ax)
    linesegments!(ax, edges(P0, before), color = (:gray, 0.35), linewidth = 0.4)   # undeformed
    poly!(ax, [P[f] for f in after]; color = values, colormap = :viridis, colorrange,
          strokecolor = :black, strokewidth = 0.25)
    for (axis, name) in (([1.0, 0, 0], "x"), ([0, 1.0, 0], "y"), ([0, 0, 1.0], "z"))
        tip = origin + arm * project(axis)
        lines!(ax, [origin, tip], color = :black, linewidth = 1)
        text!(ax, origin + 1.3f0 * arm * project(axis), text = name, align = (:center, :center),
              fontsize = 11)
    end
    Colorbar(fig[1, 2]; colormap = :viridis, colorrange, tickformat = comma,
             label = "|u| [$u_unit], coordenadas em $unit")
    resize_to_layout!(fig)
    return fig
end

# Figures to be compared with each other: they share the deformation scale and the colour range.
# cases: input name => (title, start of the subtitle). u_unit is u_factor times the model unit
function comparison(draw, cases; unit, u_unit = unit, u_factor = 1)
    models = [solve(input) for (input, _) in cases]
    largest = maximum(magnitude(d) for m in models for d in m.u)
    # the largest displacement is drawn with 10% of the size of the smallest model
    scale = round(0.1 * minimum(extent(m.s) for m in models) / largest)
    colorrange = (0.0, u_factor * largest)
    return ["$(input)_deformed" => draw(m; scale, colorrange, unit, u_unit, u_factor, titles)
            for (m, (input, titles)) in zip(models, cases)]
end

# ---------------------------------------------------------------------------------------------------

# Duplicate vertices across elements to colour each triangle from its own nodal stresses.
function nodal_stress(input, component; factor, unit, title, label)
    (; s, stresses) = analyze("inputs/$input.toml")
    X = eltype(s.nodes)[]
    values = Float64[]
    triangles = NTuple{3, Int}[]
    rings = Vector{Int}[]
    for (e, tensors) in zip(s.elements, stresses)
        offset = length(X)
        conn = nodes(e)
        append!(X, (s.nodes[n] for n in conn))
        append!(values, (factor * t[component, component] for t in tensors))
        append!(triangles, (offset .+ tri for tri in TRIANGLES[type_name(e)]))
        push!(rings, [offset + findfirst(==(n), conn) for n in ring(e)])
    end
    faces = permutedims(reduce(hcat, collect.(triangles)))
    return field_2d(X, faces, rings, values; colorrange = extrema(values), unit, title,
                    subtitle = "tensões nos nós dos elementos", label = "$label [MPa]")
end

stress_figures() = [
    "beam_q8_stress_xx" => nodal_stress("beam_q8", 1; factor = 0.001, unit = "m",
        title = "Viga em balanço · tensão longitudinal", label = "σxx"),
    "plate_q8_n8_stress_yy" => nodal_stress("plate_q8_n8", 2; factor = 1., unit = "mm",
        title = "Placa com furo · tensão na direção da carga", label = "σyy")
]

figure_list() = [
    stress_figures();
    "beam_convergence" => beam_convergence();

    comparison(draw_2d, [
        "beam_q8"           => ("Viga em balanço, Q8 8×2", ""),
        "beam_q8_16x4"      => ("Viga em balanço, Q8 16×4", ""),
        "beam_q8_32x8"      => ("Viga em balanço, Q8 32×8", ""),
        "beam_t3"           => ("Viga em balanço, T3 8×2", ""),
        "beam_q4"           => ("Viga em balanço, Q4 8×2: travamento por cisalhamento",
                                "integração completa (2×2), "),
        "beam_q4_hourglass" => ("Viga em balanço, Q4 8×2: hourglass", "1 ponto de Gauss, "),
    ]; unit = "m", u_unit = "mm", u_factor = 1000);

    comparison(draw_2d, [
        "beam_q8_point" => ("Viga em balanço, Q8 16×4: carga pontual", "10 kN na extremidade, "),
    ]; unit = "m", u_unit = "mm", u_factor = 1000);

    comparison(draw_2d, [
        "plate_q8_n8"     => ("Q8, tensão plana", "malha grossa\n"),
        "plate_q8_n16"    => ("Q8, tensão plana", "malha refinada\n"),
        "plate_q8_strain" => ("Q8, deformação plana", "malha refinada\n"),
    ]; unit = "mm");

    comparison(draw_3d, [
        "plate_tet4"      => ("Placa 3D, 1/4, Tet4", ""),
        "plate_hex8_full" => ("Placa 3D inteira, Hex8", ""),
    ]; unit = "mm")
]

mkpath(FIGURES)
for (name, figure) in ("--stresses" in ARGS ? stress_figures() : figure_list())
    path = joinpath(FIGURES, name * ".pdf")
    save(path, figure)
    println("Figure written to ", normpath(path))
end
