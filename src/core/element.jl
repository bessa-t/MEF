abstract type AbstractElement end

# The kind says what an element is; the abstract supertype of the kind gives its family
abstract type ElementKind end
abstract type StructuralKind <: ElementKind end    # bars and shells
abstract type SolidKind      <: ElementKind end    # solids

struct TrussKind{D} <: StructuralKind end          # D = spatial dimension
struct BeamKind     <: StructuralKind end
struct FrameKind{D} <: StructuralKind end
struct ShellKind    <: StructuralKind end
struct TriKind      <: SolidKind end               # shape of the 2D solids
struct QuadKind     <: SolidKind end
struct TetKind      <: SolidKind end               # shape of the 3D solids
struct HexKind      <: SolidKind end

# An element type is an alias of Element{kind, property, number of nodes}, e.g. Truss2D.
# The alias is also its constructor: Truss2D(nodes, material, property).
# Bars and 3D solids fix the property; 2D solids leave it as a parameter, e.g. Quad4{PlaneStrain}.
#
# Element interface. What every type declares, and the assembly relies on:
#   nodes(e)                 global node numbers, in the local node order (any number of nodes)
#   type_name(E)             name of the type in the input file and in the report
#   spatial_dim(E)           number of coordinates of each node
#   dof_types(E)             DOFs used at each node: a tuple of DofType (dofmap.jl), listed in the
#                            order of declaration of the enum
#   element_family(E)        :structural or :solid
#   element_stiffness(e, X)  Ke in global axes; rows ordered node by node, dof_types at each node
# A solid declares only type_name and shape(E), its shape in the parametric domain: spatial_dim,
# dof_types and element_stiffness are shared (elements/solids/continuum.jl), and the property gives
# gauss, thickness and constitutive_matrix.
# Post-processing, with u_e in the same order as Ke:
#   internal_force_vector(e, X, u_e)    nodal internal forces, one per row of Ke (residual)
#   get_internal_forces(e, X, u_e, q)   internal forces shown in the report (bars only, for now)
#
# Elements store no geometry. X holds the coordinates of the element's nodes, in the order of
# nodes(e) (see element_coords), and each method computes from X what it needs.
struct Element{K<:ElementKind, P<:AbstractProperty, N} <: AbstractElement
    nodes    :: NTuple{N,Int}
    material :: Material
    property :: P
end

# Families: a model is meant to hold elements of only one of them
const StructuralElement = Element{<:StructuralKind}
const SolidElement      = Element{<:SolidKind}

nodes(e::Element) = e.nodes

# One method per element type, next to its alias: dof_types(::Type{Truss2D}) = (UX, UY)
function type_name end
function spatial_dim end
function dof_types end
function shape end                                 # solids and shells: shape(::Type{<:Quad4}) = Quad4Shape()
type_name(e::Element) = type_name(typeof(e))
spatial_dim(e::Element) = spatial_dim(typeof(e))
dof_types(e::Element) = dof_types(typeof(e))
shape(e::Element) = shape(typeof(e))

# Number of nodes, from the type: node_count(Truss2D) == 2
node_count(::Type{<:Element{K,P,N}}) where {K,P,N} = N

# Integration order of an element with a shape: the one in its property, or the full order of the shape
gauss_order(e::Element) = something(e.property.gauss, full_order(shape(e)))

element_family(::Type{<:StructuralElement}) = :structural
element_family(::Type{<:SolidElement})      = :solid
element_family(e::Element) = element_family(typeof(e))

# Element types of one family and one spatial dimension can be mixed in a model.
# Takes elements or element types.
function check_compatibility(elements)
    length(unique(map(element_family, elements))) <= 1 ||
        error("mixing structural and solid elements is not implemented yet")
    length(unique(map(spatial_dim, elements))) <= 1 ||
        error("mixing 2D and 3D elements is not implemented yet")
    return nothing
end
