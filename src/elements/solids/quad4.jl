# 4-node quadrilateral (bilinear)
const Quad4{P<:PlaneProperty} = Element{QuadKind, P, 4}
Quad4(nodes, material, property::P) where {P} = Quad4{P}(nodes, material, property)

type_name(::Type{<:Quad4}) = "quad4"
shape(::Type{<:Quad4})     = Quad4Shape()
