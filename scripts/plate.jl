# Mesh of the plate with a circular hole, 60 × 100 mm, hole radius 15 mm: a quarter of it
# (30 × 50 mm, by symmetry) or the full plate:
#   julia --project=. scripts/plate.jl     -> meshes/plate_{q4,t3,hex8,tet4}_n8.msh,
#                                             meshes/plate_q8_{n8,n16}.msh, meshes/plate_hex8_full_n8.msh
# Physical groups, edges in 2D and faces in 3D:
#   quarter: "domain" (the area or volume), "left" (x = 0), "bottom" (y = 0), "top" (loaded);
#            in 3D, also "pin" (one point, to hold the translation in z)
#   full:    "domain", "top" (y = 50, loaded), "bottom" (y = -50, loaded) and, in 3D only, the points
#            "pin_right" (15, 0, 0), "pin_left" (-15, 0, 0), "pin_back" (15, 0, t) and "pin_top"
#            (0, 15, 0), which hold the rigid body motions
#
# Three structured blocks of quadrilaterals:          D ────── C
#   1: A B F M    around the hole, below the diagonal   |   3    |
#   2: M F G E    around the hole, above the diagonal   G ────── F
#   3: G F C D    the rectangle on top                  |  2   / |
#                                                       E_   /   |
#                                                          ╲M  1 |
#                                                       O    A ─ B
# The full plate mirrors the three blocks in the four quadrants.
using Gmsh: gmsh

# n cells around each half of the quarter hole and from the hole to the outer square.
# quad = true: quadrilaterals (hexahedra in 3D); false: triangles (tetrahedra).
# order = 2: quadratic elements (Q8, with 3-node edges).
# nz = 0: 2D; otherwise the section is extruded over the thickness t in nz layers
function plate_mesh(path, n; quad = true, order = 1, nz = 0, full = false,
                    r = 15.0, w = 30.0, h = 50.0, t = 5.0)
    gmsh.initialize()
    gmsh.model.add("plate")
    geo = gmsh.model.geo

    # points are shared between the blocks of two quadrants (adding 0.0 turns -0.0 into 0.0)
    points = Dict{Tuple{Float64,Float64},Int}()
    point(x, y) = get!(() -> geo.addPoint(x, y, 0.0), points, (x + 0.0, y + 0.0))
    lines = Dict{Tuple{Int,Int},Int}()
    line(p, q) = get!(() -> geo.addLine(p, q), lines, (p, q))

    loops = Vector{Int}[]                       # one per block: lines, negative = backwards
    radial, around, upper = Int[], Int[], Int[]  # lines by their number of cells
    left, bottom, top, base = Int[], Int[], Int[], Int[]

    quadrants = full ? ((1, 1), (-1, 1), (-1, -1), (1, -1)) : ((1, 1),)
    for (sx, sy) in quadrants
        # 1. points: O is only the center of the arcs
        q(x, y) = point(sx * x, sy * y)
        O = q(0.0, 0.0)
        A, M, E = q(r, 0.0), q(r/√2, r/√2), q(0.0, r)
        B, F, G = q(w, 0.0), q(w, w), q(0.0, w)
        C, D = q(w, h), q(0.0, h)

        # 2. lines. AB, MF and EG go outwards from the hole (used by the grading below)
        AB, MF, EG = line(A, B), line(M, F), line(E, G)
        AM, ME = geo.addCircleArc(A, O, M), geo.addCircleArc(M, O, E)
        BF, FG = line(B, F), line(F, G)
        FC, CD, DG = line(F, C), line(C, D), line(D, G)

        # 3. boundaries of the blocks, counterclockwise: a mirrored quadrant reverses the loop
        for loop in ([AB, BF, -MF, -AM], [MF, FG, -EG, -ME], [-FG, FC, CD, DG])
            push!(loops, sx * sy > 0 ? loop : -reverse(loop))
        end

        append!(radial, (AB, MF, EG))
        append!(around, (AM, ME, BF, FG, CD))
        append!(upper, (FC, DG))
        append!(left, (EG, DG))
        push!(bottom, AB)
        push!(sy > 0 ? top : base, CD)
    end
    surfaces = [geo.addPlaneSurface([geo.addCurveLoop(loop)]) for loop in loops]

    # 4. in 3D, extrude the surfaces. For each one, extrude returns (dimension, tag) pairs: the other
    #    end face, the volume, then one face per line of its loop (6 pairs per surface)
    domain = surfaces
    if nz > 0
        out = geo.extrude([(2, s) for s in surfaces], 0.0, 0.0, t, [nz], [], quad)
        domain = [out[6(k-1) + 2][2] for k in eachindex(loops)]
        face = Dict(abs(l) => out[6(k-1) + 2 + i][2] for (k, loop) in enumerate(loops)
                    for (i, l) in enumerate(loop))
        left, bottom, top, base = (Int[face[l] for l in group] for group in (left, bottom, top, base))
    end
    geo.synchronize()                         # only once: another call would drop the grid below

    # 5. physical groups: (dimension, entities, automatic number, name)
    d = nz == 0 ? 2 : 3
    gmsh.model.addPhysicalGroup(d, unique(domain), -1, "domain")
    if full
        gmsh.model.addPhysicalGroup(d-1, top,  -1, "top")
        gmsh.model.addPhysicalGroup(d-1, base, -1, "bottom")
        if d == 3
            # the point of the extruded section, at z = t, is found by its position
            back = only(gmsh.model.getEntitiesInBoundingBox(r - 1e-3, -1e-3, t - 1e-3,
                                                            r + 1e-3, 1e-3, t + 1e-3, 0))[2]
            for (name, tag) in ("pin_right" => point(r, 0.0), "pin_left" => point(-r, 0.0),
                                "pin_back" => back, "pin_top" => point(0.0, r))
                gmsh.model.addPhysicalGroup(0, [tag], -1, name)
            end
        end
    else
        gmsh.model.addPhysicalGroup(d-1, left,   -1, "left")
        gmsh.model.addPhysicalGroup(d-1, bottom, -1, "bottom")
        gmsh.model.addPhysicalGroup(d-1, top,    -1, "top")
        d == 3 && gmsh.model.addPhysicalGroup(0, [point(r, 0.0)], -1, "pin")
    end

    # 6. structured grid (nodes per line = cells + 1). Smaller cells near the hole: the outermost
    #    one is about 3 times the innermost one
    for l in unique(radial)
        gmsh.model.mesh.setTransfiniteCurve(l, n + 1, "Progression", 3^(1/n))
    end
    for l in unique(around)
        gmsh.model.mesh.setTransfiniteCurve(l, n + 1)
    end
    for l in unique(upper)
        gmsh.model.mesh.setTransfiniteCurve(l, round(Int, 2n/3) + 1)
    end
    for surface in surfaces
        gmsh.model.mesh.setTransfiniteSurface(surface)
        quad && gmsh.model.mesh.setRecombine(2, surface)
    end

    # 7. generate and write
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.ElementOrder", order)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)   # 8-node quadrilaterals, not 9
    gmsh.model.mesh.generate(d)
    mkpath(dirname(path))
    gmsh.write(path)
    gmsh.finalize()
    return path
end

for (name, n, options) in (("q4_n8",        8,  (;)),
                           ("t3_n8",        8,  (; quad = false)),
                           ("q8_n8",        8,  (; order = 2)),
                           ("q8_n16",       16, (; order = 2)),
                           ("hex8_n8",      8,  (; nz = 2)),
                           ("tet4_n8",      8,  (; quad = false, nz = 2)),
                           ("hex8_full_n8", 8,  (; nz = 2, full = true)))
    path = joinpath(@__DIR__, "..", "meshes", "plate_$name.msh")
    println("Mesh written to ", normpath(plate_mesh(path, n; options...)))
end
