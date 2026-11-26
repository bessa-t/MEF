struct Material 
    E::Float64
    v::Float64
end


function G(E,v)
    return E/(2*(1+v))
end

# What an element needs besides its nodes and material: cross section of a bar, thickness of a plate
abstract type AbstractProperty end

struct TrussProperty <: AbstractProperty
    A::Float64
end

struct BeamProperty <: AbstractProperty
    Iz::Float64
end

struct Frame2DProperty <: AbstractProperty
    A::Float64
    Iz::Float64
end

struct Frame3DProperty <: AbstractProperty
    A::Float64
    Ix::Float64
    Iy::Float64
    Iz::Float64
    Jx::Float64
    Jy::Float64
    Jz::Float64
end
