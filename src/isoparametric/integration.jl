# Gauss integration points and weights of the shapes.
# gauss_points_and_weights(shp, n) -> [(ξ, w), ...], with ξ a tuple:
#   ∫ f ≈ sum of w * f(ξ)

# Line [-1, 1]: n points, exact up to degree 2n - 1
function gauss_points_and_weights(::Union{Line2Shape, Line3Shape}, n)
    n == 1 && return [((0.0,), 2.0)]
    n == 2 && return [((-1/√3,), 1.0), ((1/√3,), 1.0)]
    n == 3 && return [((-√(3/5),), 5/9), ((0.0,), 8/9), ((√(3/5),), 5/9)]
    error("line rule with $n points is not supported (use 1, 2 or 3)")
end

# Quadrilaterals [-1, 1]² (4 and 8 nodes): n points per direction (n² in total). Each weight is
# the product of the two line weights
function gauss_points_and_weights(::Union{Quad4Shape, Quad8Shape}, n)
    a, b = 1/√3, √(3/5)
    n == 1 && return [((0.0, 0.0), 4.0)]
    n == 2 && return [((-a, -a), 1.0), ((a, -a), 1.0),
                      ((-a,  a), 1.0), ((a,  a), 1.0)]
    n == 3 && return [
        ((-b,  -b), 25/81), ((0.0,  -b), 40/81), ((b,  -b), 25/81),
        ((-b, 0.0), 40/81), ((0.0, 0.0), 64/81), ((b, 0.0), 40/81),
        ((-b,   b), 25/81), ((0.0,   b), 40/81), ((b,   b), 25/81)]
    error("quad rule with $n points per direction is not supported ",
          "(use 1, 2 or 3)")
end

# Triangle: n is the total number of points
function gauss_points_and_weights(::Tri3Shape, n)
    n == 1 && return [((1/3, 1/3), 1/2)]
    n == 3 && return [((1/6, 1/6), 1/6), ((2/3, 1/6), 1/6), ((1/6, 2/3), 1/6)]
    error("triangle rule with $n points is not supported (use 1 or 3)")
end

# Hexahedron [-1, 1]³: n points per direction (n³ in total). Each weight is the product of the three
# line weights
function gauss_points_and_weights(::Hex8Shape, n)
    a, b = 1/√3, √(3/5)
    n == 1 && return [((0.0, 0.0, 0.0), 8.0)]
    n == 2 && return [
        ((-a, -a, -a), 1.0), ((a, -a, -a), 1.0), ((-a, a, -a), 1.0), ((a, a, -a), 1.0),
        ((-a, -a,  a), 1.0), ((a, -a,  a), 1.0), ((-a, a,  a), 1.0), ((a, a,  a), 1.0)]
    n == 3 && return [                       # one block of 9 points for each ζ
        ((-b,  -b,  -b), 125/729), ((0.0,  -b,  -b), 200/729), ((b,  -b,  -b), 125/729),
        ((-b, 0.0,  -b), 200/729), ((0.0, 0.0,  -b), 320/729), ((b, 0.0,  -b), 200/729),
        ((-b,   b,  -b), 125/729), ((0.0,   b,  -b), 200/729), ((b,   b,  -b), 125/729),
        ((-b,  -b, 0.0), 200/729), ((0.0,  -b, 0.0), 320/729), ((b,  -b, 0.0), 200/729),
        ((-b, 0.0, 0.0), 320/729), ((0.0, 0.0, 0.0), 512/729), ((b, 0.0, 0.0), 320/729),
        ((-b,   b, 0.0), 200/729), ((0.0,   b, 0.0), 320/729), ((b,   b, 0.0), 200/729),
        ((-b,  -b,   b), 125/729), ((0.0,  -b,   b), 200/729), ((b,  -b,   b), 125/729),
        ((-b, 0.0,   b), 200/729), ((0.0, 0.0,   b), 320/729), ((b, 0.0,   b), 200/729),
        ((-b,   b,   b), 125/729), ((0.0,   b,   b), 200/729), ((b,   b,   b), 125/729)]
    error("hexahedron rule with $n points per direction is not supported ",
          "(use 1, 2 or 3)")
end

# Tetrahedron: n is the total number of points
function gauss_points_and_weights(::Tet4Shape, n)
    a, b = (5 - √5) / 20, (5 + 3√5) / 20
    n == 1 && return [((1/4, 1/4, 1/4), 1/6)]
    n == 4 && return [((a, a, a), 1/24), ((b, a, a), 1/24), ((a, b, a), 1/24), ((a, a, b), 1/24)]
    error("tetrahedron rule with $n points is not supported (use 1 or 4)")
end

# Order of full integration of the element stiffness
full_order(::Line2Shape) = 2
full_order(::Line3Shape) = 3     # 2 is exact on a straight edge; 3 for a curved one
full_order(::Quad4Shape) = 2
full_order(::Quad8Shape) = 3     # 2 is the reduced integration
full_order(::Tri3Shape)  = 1
full_order(::Hex8Shape)  = 2
full_order(::Tet4Shape)  = 1
