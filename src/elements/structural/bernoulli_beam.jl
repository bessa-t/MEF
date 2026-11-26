const Beam = Element{BeamKind, BeamProperty, 2}

type_name(::Type{Beam}) = "2d_beam"
spatial_dim(::Type{Beam}) = 2
dof_types(::Type{Beam}) = (UY, RZ)

function element_stiffness(e::Beam, X)
    (; c, L) = bar_geometry(e, X)
    E,I = e.material.E, e.property.Iz
    # This matrix has no rotation: it only holds for horizontal bars with node i on the left
    c ≈ 1 || error("Beam between nodes $(nodes(e)) is not horizontal with node i on the left")

    return (E * I / L^3) * [
     12     6*L   -12     6*L
    6*L   4*L^2  -6*L   2*L^2
    -12    -6*L    12    -6*L
    6*L   2*L^2  -6*L   4*L^2
]
end