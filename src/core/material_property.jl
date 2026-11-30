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

# Solids and shells: gauss is the integration order (nothing = full integration of the element)
struct PlaneStress <: AbstractProperty   # σz = 0: thin plate loaded in its plane; also the shell
    t     :: Float64                     # thickness
    gauss :: Union{Int,Nothing}
end
PlaneStress(t) = PlaneStress(t, nothing)

struct PlaneStrain <: AbstractProperty   # εz = 0: slice of a long body
    t     :: Float64                     # length of the slice
    gauss :: Union{Int,Nothing}
end
PlaneStrain(t = 1.0) = PlaneStrain(t, nothing)   # default: slice of unit length

struct Solid3D <: AbstractProperty
    gauss :: Union{Int,Nothing}
end
Solid3D() = Solid3D(nothing)

const PlaneProperty = Union{PlaneStress,PlaneStrain}   # properties of a 2D solid

thickness(p::PlaneProperty) = p.t
thickness(::Solid3D) = 1.0               # the volume integral has no thickness

# Constitutive matrix D, with σ = D ε and engineering shear strains (γ). Voigt order:
#   2D: (x, y, xy)
#   3D: (x, y, z, yz, xz, xy)
function constitutive_matrix(m::Material, ::PlaneStress)
    E, ν = m.E, m.v
    return E / (1 - ν^2) * [1 ν 0
                            ν 1 0
                            0 0 (1-ν)/2]
end

function constitutive_matrix(m::Material, ::PlaneStrain)
    E, ν = m.E, m.v
    return E / ((1+ν) * (1-2ν)) * [1-ν ν   0
                                   ν   1-ν 0
                                   0   0   (1-2ν)/2]
end

function constitutive_matrix(m::Material, ::Solid3D)
    E, ν = m.E, m.v
    s = (1-2ν) / 2                       # shear term
    return E / ((1+ν) * (1-2ν)) * [1-ν ν   ν   0 0 0
                                   ν   1-ν ν   0 0 0
                                   ν   ν   1-ν 0 0 0
                                   0   0   0   s 0 0
                                   0   0   0   0 s 0
                                   0   0   0   0 0 s]
end
