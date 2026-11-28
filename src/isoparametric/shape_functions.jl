# Reference elements: shape functions and their derivatives.
# Pure functions of a reference point ξ (a tuple): they know nothing about elements or materials.
#   N     : vector with one entry per node
#   dNdξ  : d × N matrix, row k = derivative with respect to the reference coordinate k
# Nodes of the 2D references are numbered counterclockwise.

struct Line2Ref end     # 2-node line, ξ ∈ [-1, 1] (edge loads)
struct Tri3Ref  end     # 3-node triangle: ξ, η ≥ 0 and ξ + η ≤ 1
struct Quad4Ref end     # 4-node quadrilateral: ξ, η ∈ [-1, 1]
struct Quad8Ref end     # 8-node serendipity quadrilateral: ξ, η ∈ [-1, 1]

reference_nodes(::Line2Ref) = ((-1.0,), (1.0,))
reference_nodes(::Tri3Ref)  = ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
reference_nodes(::Quad4Ref) = ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0))
# Q8: corners first, then the mid-side nodes (bottom, right, top, left)
reference_nodes(::Quad8Ref) = (
    (-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0),
    ( 0.0, -1.0), (1.0,  0.0), (0.0, 1.0), (-1.0, 0.0))

shape_functions(::Line2Ref, (ξ,))   = [1-ξ, 1+ξ] ./ 2
shape_functions(::Tri3Ref,  (ξ, η)) = [1-ξ-η, ξ, η]
shape_functions(::Quad4Ref, (ξ, η)) = [(1-ξ)*(1-η), (1+ξ)*(1-η), (1+ξ)*(1+η), (1-ξ)*(1+η)] ./ 4
shape_functions(::Quad8Ref, (ξ, η)) = [
    (1-ξ) * (1-η) * (-1-ξ-η) / 4,       # 1 to 4: corners
    (1+ξ) * (1-η) * (-1+ξ-η) / 4,
    (1+ξ) * (1+η) * (-1+ξ+η) / 4,
    (1-ξ) * (1+η) * (-1-ξ+η) / 4,
    (1-ξ^2) * (1-η) / 2,                # 5 to 8: mid-side nodes
    (1+ξ) * (1-η^2) / 2,
    (1-ξ^2) * (1+η) / 2,
    (1-ξ) * (1-η^2) / 2]

# Linear references: the derivatives do not depend on the point
shape_derivatives(::Line2Ref, _) = [-0.5 0.5]
shape_derivatives(::Tri3Ref,  _) = [-1.0 1.0 0.0
                                    -1.0 0.0 1.0]
shape_derivatives(::Quad4Ref, (ξ, η)) = [-(1-η)  (1-η)  (1+η)  -(1+η)
                                         -(1-ξ) -(1+ξ)  (1+ξ)   (1-ξ)] ./ 4

function shape_derivatives(::Quad8Ref, (ξ, η))
    dNdξ = [(1-η) * (2ξ+η) / 4,         # derivatives with respect to ξ
            (1-η) * (2ξ-η) / 4,
            (1+η) * (2ξ+η) / 4,
            (1+η) * (2ξ-η) / 4,
            -ξ * (1-η),
            (1-η^2) / 2,
            -ξ * (1+η),
            -(1-η^2) / 2]
    dNdη = [(1-ξ) * (2η+ξ) / 4,         # derivatives with respect to η
            (1+ξ) * (2η-ξ) / 4,
            (1+ξ) * (2η+ξ) / 4,
            (1-ξ) * (2η-ξ) / 4,
            -(1-ξ^2) / 2,
            -η * (1+ξ),
            (1-ξ^2) / 2,
            -η * (1-ξ)]
    return [dNdξ'; dNdη']               # 2 × 8
end
