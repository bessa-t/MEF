# Mesh of the cantilever beam as a 3D solid, L × h × b = 1 × 0.15 × 0.1 m:
#   julia --project=. scripts/beam_3d.jl   -> meshes/beam_hex8_8x2x1.msh, meshes/beam_tet4_8x2x1.msh
# Physical groups: "domain" (the volume), "fixed" (face x = 0), "top" (loaded face y = h)
using Gmsh: gmsh

# nx elements along the length, ny along the height, nz along the width.
# hex = true: hexahedra; false: tetrahedra (each cell of the grid split)
function beam_mesh(path, nx, ny, nz; hex, L = 1.0, h = 0.15, b = 0.1)
    gmsh.initialize()
    gmsh.model.add("beam")
    geo = gmsh.model.geo

    # 1. cross-section in the xy plane, as in beam.jl: points counterclockwise, lines, surface
    p1 = geo.addPoint(0.0, 0.0, 0.0)
    p2 = geo.addPoint(L,   0.0, 0.0)
    p3 = geo.addPoint(L,   h,   0.0)
    p4 = geo.addPoint(0.0, h,   0.0)

    bottom = geo.addLine(p1, p2)
    right  = geo.addLine(p2, p3)
    top    = geo.addLine(p3, p4)
    left   = geo.addLine(p4, p1)

    surface = geo.addPlaneSurface([geo.addCurveLoop([bottom, right, top, left])])

    # 2. extrude along z in nz layers. It returns (dimension, tag) pairs: the other end face, the
    #    volume, then one lateral face per line of the loop (bottom, right, top, left)
    out = geo.extrude([(2, surface)], 0.0, 0.0, b, [nz], [], hex)
    volume = out[2][2]
    top_face, left_face = out[5][2], out[6][2]
    geo.synchronize()                         # only once: another call would drop the grid below

    # 3. structured grid on the cross-section (nodes per line = elements + 1)
    for line in (bottom, top)
        gmsh.model.mesh.setTransfiniteCurve(line, nx + 1)
    end
    for line in (left, right)
        gmsh.model.mesh.setTransfiniteCurve(line, ny + 1)
    end
    gmsh.model.mesh.setTransfiniteSurface(surface)
    hex && gmsh.model.mesh.setRecombine(2, surface)

    # 4. physical groups: (dimension, entities, automatic number, name)
    gmsh.model.addPhysicalGroup(3, [volume],    -1, "domain")
    gmsh.model.addPhysicalGroup(2, [left_face], -1, "fixed")
    gmsh.model.addPhysicalGroup(2, [top_face],  -1, "top")

    # 5. generate and write
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(3)
    mkpath(dirname(path))
    gmsh.write(path)
    gmsh.finalize()
    return path
end

for (name, hex) in (("hex8", true), ("tet4", false))
    path = joinpath(@__DIR__, "..", "meshes", "beam_$(name)_8x2x1.msh")
    println("Mesh written to ", normpath(beam_mesh(path, 8, 2, 1; hex)))
end
