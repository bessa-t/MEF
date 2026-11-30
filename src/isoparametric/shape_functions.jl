# Element shapes in the parametric domain: nodes, shape functions and their derivatives.
# Pure functions of a parametric point ξ (a tuple): they know nothing about elements or materials.
#   N     : vector with one entry per node
#   dNdξ  : d × N matrix, row k = derivative with respect to the parametric coordinate k
# Nodes of the 2D shapes are numbered counterclockwise. In 3D the order is the one of Gmsh and VTK:
# the face ζ = -1 (hexahedron) or ζ = 0 (tetrahedron) counterclockwise seen from the other nodes,
# then those.

struct Line2Shape end     # 2-node line, ξ ∈ [-1, 1] (edge loads)
struct Line3Shape end     # 3-node line, ξ ∈ [-1, 1]: the edge of a Q8
struct Tri3Shape  end     # 3-node triangle: ξ, η ≥ 0 and ξ + η ≤ 1
struct Quad4Shape end     # 4-node quadrilateral: ξ, η ∈ [-1, 1]
struct Quad8Shape end     # 8-node serendipity quadrilateral: ξ, η ∈ [-1, 1]
struct Tet4Shape  end     # 4-node tetrahedron: ξ, η, ζ ≥ 0 and ξ + η + ζ ≤ 1
struct Hex8Shape  end     # 8-node hexahedron (trilinear): ξ, η, ζ ∈ [-1, 1]

shape_nodes(::Line2Shape) = ((-1.0,), (1.0,))
shape_nodes(::Line3Shape) = ((-1.0,), (1.0,), (0.0,))      # the ends, then the middle (Gmsh order)
shape_nodes(::Tri3Shape)  = ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
shape_nodes(::Quad4Shape) = ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0))
# Q8: corners first, then the mid-side nodes (bottom, right, top, left)
shape_nodes(::Quad8Shape) = (
    (-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0),
    ( 0.0, -1.0), (1.0,  0.0), (0.0, 1.0), (-1.0, 0.0))
shape_nodes(::Tet4Shape)  = ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
# Hex8: the face ζ = -1, then the face ζ = 1
shape_nodes(::Hex8Shape)  = (
    (-1.0, -1.0, -1.0), (1.0, -1.0, -1.0), (1.0, 1.0, -1.0), (-1.0, 1.0, -1.0),
    (-1.0, -1.0,  1.0), (1.0, -1.0,  1.0), (1.0, 1.0,  1.0), (-1.0, 1.0,  1.0))

shape_functions(::Line2Shape, (ξ,))   = [1-ξ, 1+ξ] ./ 2
shape_functions(::Line3Shape, (ξ,))   = [ξ*(ξ-1)/2, ξ*(ξ+1)/2, 1-ξ^2]
shape_functions(::Tri3Shape,  (ξ, η)) = [1-ξ-η, ξ, η]
shape_functions(::Quad4Shape, (ξ, η)) = [(1-ξ)*(1-η), (1+ξ)*(1-η), (1+ξ)*(1+η), (1-ξ)*(1+η)] ./ 4
shape_functions(::Quad8Shape, (ξ, η)) = [
    (1-ξ) * (1-η) * (-1-ξ-η) / 4,       # 1 to 4: corners
    (1+ξ) * (1-η) * (-1+ξ-η) / 4,
    (1+ξ) * (1+η) * (-1+ξ+η) / 4,
    (1-ξ) * (1+η) * (-1-ξ+η) / 4,
    (1-ξ^2) * (1-η) / 2,                # 5 to 8: mid-side nodes
    (1+ξ) * (1-η^2) / 2,
    (1-ξ^2) * (1+η) / 2,
    (1-ξ) * (1-η^2) / 2]
shape_functions(::Tet4Shape, (ξ, η, ζ)) = [1-ξ-η-ζ, ξ, η, ζ]
shape_functions(::Hex8Shape, (ξ, η, ζ)) = [
    (1-ξ)*(1-η)*(1-ζ), (1+ξ)*(1-η)*(1-ζ), (1+ξ)*(1+η)*(1-ζ), (1-ξ)*(1+η)*(1-ζ),
    (1-ξ)*(1-η)*(1+ζ), (1+ξ)*(1-η)*(1+ζ), (1+ξ)*(1+η)*(1+ζ), (1-ξ)*(1+η)*(1+ζ)] ./ 8

# Linear shapes: the derivatives do not depend on the point
shape_derivatives(::Line2Shape, _) = [-0.5 0.5]
shape_derivatives(::Line3Shape, (ξ,)) = [ξ-0.5  ξ+0.5  -2ξ]
shape_derivatives(::Tri3Shape,  _) = [-1.0 1.0 0.0
                                      -1.0 0.0 1.0]
shape_derivatives(::Tet4Shape,  _) = [-1.0 1.0 0.0 0.0
                                      -1.0 0.0 1.0 0.0
                                      -1.0 0.0 0.0 1.0]
shape_derivatives(::Quad4Shape, (ξ, η)) = [-(1-η)  (1-η)  (1+η)  -(1+η)
                                           -(1-ξ) -(1+ξ)  (1+ξ)   (1-ξ)] ./ 4

function shape_derivatives(::Hex8Shape, (ξ, η, ζ))
    dNdξ = [-(1-η)*(1-ζ),  (1-η)*(1-ζ),  (1+η)*(1-ζ), -(1+η)*(1-ζ),
            -(1-η)*(1+ζ),  (1-η)*(1+ζ),  (1+η)*(1+ζ), -(1+η)*(1+ζ)]
    dNdη = [-(1-ξ)*(1-ζ), -(1+ξ)*(1-ζ),  (1+ξ)*(1-ζ),  (1-ξ)*(1-ζ),
            -(1-ξ)*(1+ζ), -(1+ξ)*(1+ζ),  (1+ξ)*(1+ζ),  (1-ξ)*(1+ζ)]
    dNdζ = [-(1-ξ)*(1-η), -(1+ξ)*(1-η), -(1+ξ)*(1+η), -(1-ξ)*(1+η),
             (1-ξ)*(1-η),  (1+ξ)*(1-η),  (1+ξ)*(1+η),  (1-ξ)*(1+η)]
    return [dNdξ'; dNdη'; dNdζ'] ./ 8   # 3 × 8
end

function shape_derivatives(::Quad8Shape, (ξ, η))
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
