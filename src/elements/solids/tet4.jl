# 4-node tetrahedron (constant strain)
const Tet4 = Element{TetKind, Solid3D, 4}

type_name(::Type{<:Tet4}) = "tet4"
shape(::Type{<:Tet4})     = Tet4Shape()
