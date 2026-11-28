# 8-node serendipity quadrilateral (quadratic). Node order: the 4 corners counterclockwise, then the
# mid-side nodes of edges 1-2, 2-3, 3-4 and 4-1
const Quad8{P<:PlaneProperty} = Element{QuadKind, P, 8}
Quad8(nodes, material, property::P) where {P} = Quad8{P}(nodes, material, property)

type_name(::Type{<:Quad8})   = "quad8"
spatial_dim(::Type{<:Quad8}) = 2
dof_types(::Type{<:Quad8})   = (UX, UY)
shape(::Type{<:Quad8})       = Quad8Shape()
