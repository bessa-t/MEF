const Truss2D = Element{TrussKind{2}, TrussProperty, 2}

type_name(::Type{Truss2D}) = "2d_truss"
spatial_dim(::Type{Truss2D}) = 2
dof_types(::Type{Truss2D}) = (UX, UY)

function transformation_matrix(e::Truss2D, X)
    (; c, s) = bar_geometry(e, X)
    return [ c  s  0  0
             0  0  c  s ]
end

function element_stiffness(e::Truss2D, X)
    (; c, s, L) = bar_geometry(e, X)
    E,A = e.material.E, e.property.A
     return(E * A / L) * [
     c^2    c*s   -c^2   -c*s ;
     c*s    s^2   -c*s   -s^2 ;
    -c^2   -c*s    c^2    c*s ;
    -c*s   -s^2    c*s    s^2
]
end

const Truss3D = Element{TrussKind{3}, TrussProperty, 2}

type_name(::Type{Truss3D}) = "3d_truss"
spatial_dim(::Type{Truss3D}) = 3
dof_types(::Type{Truss3D}) = (UX, UY, UZ)

function transformation_matrix(e::Truss3D, X)
    (; l, m, n) = bar_geometry(e, X)
    return [ l m n 0 0 0
             0 0 0 l m n ]
end

function element_stiffness(e::Truss3D, X)
    (; l, m, n, L) = bar_geometry(e, X)
    E,A = e.material.E, e.property.A
     return (E * A / L) * [
     l^2    l*m    l*n   -l^2   -l*m   -l*n ;
     l*m    m^2    m*n   -l*m   -m^2   -m*n ;
     l*n    m*n    n^2   -l*n   -m*n   -n^2 ;
    -l^2   -l*m   -l*n    l^2    l*m    l*n ;
    -l*m   -m^2   -m*n    l*m    m^2    m*n ;
    -l*n   -m*n   -n^2    l*n    m*n    n^2
]
end
