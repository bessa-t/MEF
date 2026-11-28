# 3-node triangle (constant strain)
const Tri3{P<:PlaneProperty} = Element{TriKind, P, 3}
Tri3(nodes, material, property::P) where {P} = Tri3{P}(nodes, material, property)

type_name(::Type{<:Tri3})   = "tri3"
spatial_dim(::Type{<:Tri3}) = 2
dof_types(::Type{<:Tri3})   = (UX, UY)
shape(::Type{<:Tri3})       = Tri3Shape()
