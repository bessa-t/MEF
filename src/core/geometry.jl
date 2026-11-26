# Geometry of a straight bar: direction cosines and length
struct GeomData2D
    c::Float64
    s::Float64
    L::Float64
end

struct GeomData3D
    l::Float64
    m::Float64
    n::Float64
    L::Float64
end

# X: coordinates of the two nodes of the bar. The dimension comes from the element type.
function bar_geometry(e::StructuralElement, X)
    xi, xj = X
    d = xj .- xi
    L = norm(d)
    if !(L > 0)
        i, j = nodes(e)
        error("Element between nodes $i and $j has zero length")
    end

    dir = d ./ L
    return spatial_dim(e) == 2 ? GeomData2D(dir[1], dir[2], L) :
                                 GeomData3D(dir[1], dir[2], dir[3], L)
end
