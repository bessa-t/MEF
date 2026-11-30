# 8-node hexahedron (trilinear)
const Hex8 = Element{HexKind, Solid3D, 8}

type_name(::Type{<:Hex8}) = "hex8"
shape(::Type{<:Hex8})     = Hex8Shape()
