# Mesh of the cantilever beam, L × h = 1 × 0.15 m:
#   julia --project=. scripts/beam.jl      -> meshes/beam_{q4,t3,q8}_{8x2,16x4,32x8}.msh
# Physical groups: "domain" (the area), "fixed" (left edge), "top" (loaded edge), "tip" (the point
# at x = L, y = h)
using Gmsh: gmsh

# nx cells along the length, ny along the height. quad = true: one quadrilateral per cell;
# false: two triangles. order = 2: quadratic elements (Q8, with 3-node edges)
function beam_mesh(path, nx, ny; quad = true, order = 1, L = 1.0, h = 0.15)
    gmsh.initialize()
    gmsh.model.add("beam")
    geo = gmsh.model.geo

    # 1. points (x, y, z), counterclockwise
    p1 = geo.addPoint(0.0, 0.0, 0.0)
    p2 = geo.addPoint(L,   0.0, 0.0)
    p3 = geo.addPoint(L,   h,   0.0)
    p4 = geo.addPoint(0.0, h,   0.0)

    # 2. lines
    bottom = geo.addLine(p1, p2)
    right  = geo.addLine(p2, p3)
    top    = geo.addLine(p3, p4)
    left   = geo.addLine(p4, p1)

    # 3. boundary and surface
    loop    = geo.addCurveLoop([bottom, right, top, left])
    surface = geo.addPlaneSurface([loop])
    geo.synchronize()

    # 4. physical groups: (dimension, entities, automatic number, name)
    gmsh.model.addPhysicalGroup(2, [surface], -1, "domain")
    gmsh.model.addPhysicalGroup(1, [left],    -1, "fixed")
    gmsh.model.addPhysicalGroup(1, [top],     -1, "top")
    gmsh.model.addPhysicalGroup(0, [p3],      -1, "tip")    # top right corner: point load

    # 5. structured grid (nodes per line = cells + 1)
    for line in (bottom, top)
        gmsh.model.mesh.setTransfiniteCurve(line, nx + 1)
    end
    for line in (left, right)
        gmsh.model.mesh.setTransfiniteCurve(line, ny + 1)
    end
    gmsh.model.mesh.setTransfiniteSurface(surface)
    quad && gmsh.model.mesh.setRecombine(2, surface)  # without it: triangles

    # 6. generate and write
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.ElementOrder", order)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)   # 8-node quadrilaterals, not 9
    gmsh.model.mesh.generate(2)
    mkpath(dirname(path))
    gmsh.write(path)
    gmsh.finalize()
    return path
end

for (name, quad, order) in (("q4", true, 1), ("t3", false, 1), ("q8", true, 2)),
        (nx, ny) in ((8, 2), (16, 4), (32, 8))
    path = joinpath(@__DIR__, "..", "meshes", "beam_$(name)_$(nx)x$(ny).msh")
    println("Mesh written to ", normpath(beam_mesh(path, nx, ny; quad, order)))
end
