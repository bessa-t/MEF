direction_header(::GeomData2D) = "angle [deg]"
direction_header(::GeomData3D) = "l, m, n"
direction_str(g::GeomData2D) = @sprintf("%11.3f", rad2deg(atan(g.s, g.c)))
direction_str(g::GeomData3D) = @sprintf("%.3f, %.3f, %.3f", g.l, g.m, g.n)

# Element property shown in the elements table: the area, except for beams (no A)
property_header(::AbstractProperty) = "A"
property_header(::BeamProperty)     = "Iz"
property_str(p::AbstractProperty)   =      # a small area would print as 0.0000
    p.A < 1e-3 ? @sprintf("%12.4e", p.A) : @sprintf("%12.4f", p.A)
property_str(p::BeamProperty)       = @sprintf("%12.4e", p.Iz)   # Iz can be very small, e.g. 2.1e-6

# Elements table: header and one row per element, by element type. X: coordinates of the element
function element_header(e::Element, X)
    g = bar_geometry(e, X)
    return @sprintf("%4s %5s %5s %12s %12s %12s  %s", "elem", "i", "j", "L", "E",
                    property_header(e.property), direction_header(g))
end
function element_row(k, e::Element, X)
    g = bar_geometry(e, X)
    i, j = nodes(e)
    return @sprintf("%4d %5d %5d %12.4f %12.4e %s  %s", k, i, j, g.L, e.material.E,
                    property_str(e.property), direction_str(g))
end
element_header(::Shell8, X) = @sprintf("%4s %-30s %12s %10s %12s", "elem", "nodes", "E", "nu", "thickness")
element_row(k, e::Shell8, X) = @sprintf("%4d %-30s %12.4e %10.4f %12.4e", k, join(nodes(e), ","),
                                        e.material.E, e.material.v, e.property.t)

# Internal forces table: a note above it (or nothing), and the format of one value, by element type
forces_note(::Element) = nothing
forces_note(::Shell8) = "Resultants at (xi, eta) = (0, 0), in the local basis at the centre.\n" *
                        "N and Q = integral of stress through thickness; M = integral of z * stress."
force_str(::Element, value) = @sprintf(" %14.4f", value)
force_str(::Shell8, value)  = @sprintf(" %14.6e", value)     # resultants span many orders of magnitude

section_title(io::IO, title) = println(io, "\n", title, "\n", "-"^length(title))

const DOF_LABELS = Dict(UX => "x", UY => "y", UZ => "z", RX => "θx", RY => "θy", RZ => "θz")

# Global DOF number -> label, e.g. 5 in a 2D truss -> "u3x". The rotation of a 2D model is just θ.
function dof_name(s::Structure, g::Int)
    node, t = s.dofmap.dofs[g]
    label = t == RZ && length(s.nodes[node]) == 2 ? "θ" : DOF_LABELS[t]
    return "u$(node)$(label)"
end

# Elements grouped by type, in order of first appearance: pairs (type name, element numbers)
function elements_by_type(s::Structure)
    names = type_name.(s.elements)
    return [(name, findall(==(name), names)) for name in unique(names)]
end

# Calls table(element numbers) once per element type. The type is only named if there are several.
function table_per_type(table, io::IO, s::Structure)
    groups = elements_by_type(s)
    for (i, (name, numbers)) in enumerate(groups)
        if length(groups) > 1
            i > 1 && println(io)
            println(io, name)
        end
        table(numbers)
    end
end

# Plain-text report. u_pre: prescribed displacements (NaN = free), u: full solution,
# R = K*u - F (support reactions are the entries at the prescribed DOFs),
# forces: internal forces of each element, from element_internal_forces.
function write_report(io::IO, s::Structure, F, u_pre, u, R, forces)
    fewest, most = extrema(length(node_dofs(s.dofmap, n)) for n in 1:nnodes(s))
    prescribed = findall(!isnan, u_pre)
    free = findall(isnan, u_pre)

    println(io, "DIRECT STIFFNESS METHOD - REPORT")
    println(io, "=" ^ 32)
    println(io, "(values in the units of the input file)")

    section_title(io, "1. Model")
    println(io, "Structure type : ", join(first.(elements_by_type(s)), " + "))
    println(io, "Nodes          : ", nnodes(s))
    println(io, "Elements       : ", length(s.elements))
    println(io, "DOFs per node  : ", fewest == most ? most : "$fewest to $most")
    println(io, "DOFs total     : ", length(u), " (", length(free), " free, ",
            length(prescribed), " prescribed)")

    section_title(io, "2. Elements")
    table_per_type(io, s) do numbers
        head = s.elements[numbers[1]]
        println(io, element_header(head, element_coords(s, head)))
        for k in numbers
            println(io, element_row(k, s.elements[k], element_coords(s, s.elements[k])))
        end
    end

    section_title(io, "3. Applied loads")
    loaded = findall(!iszero, F)
    isempty(loaded) && println(io, "(none)")
    for g in loaded
        println(io, @sprintf("%-8s %14.4f", "F" * dof_name(s, g)[2:end], F[g]))
    end

    section_title(io, "4. Prescribed displacements")
    for g in prescribed
        println(io, @sprintf("%-8s %14.6f", dof_name(s, g), u_pre[g]))
    end

    section_title(io, "5. Nodal displacements")
    println(io, @sprintf("%-8s %16s", "DOF", "value"))
    for g in eachindex(u)
        println(io, @sprintf("%-8s %16.6e", dof_name(s, g), u[g]))
    end

    section_title(io, "6. Support reactions")
    println(io, @sprintf("%-8s %16s", "DOF", "value"))
    for g in prescribed
        println(io, @sprintf("%-8s %16.4f", "R" * dof_name(s, g)[2:end], R[g]))
    end

    section_title(io, "7. Internal forces")
    table_per_type(io, s) do numbers
        head = s.elements[numbers[1]]
        note = forces_note(head)
        note === nothing || println(io, note)
        println(io, @sprintf("%4s", "elem"),
                join(@sprintf(" %14s", name) for name in keys(forces[numbers[1]])))
        for k in numbers
            println(io, @sprintf("%4d", k), join(force_str(head, value) for value in forces[k]))
        end
    end
end

function write_report(path::AbstractString, args...)
    open(io -> write_report(io, args...), path, "w")
    return path
end
