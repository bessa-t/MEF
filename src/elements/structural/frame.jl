const Frame_2D = Element{FrameKind{2}, Frame2DProperty, 2}

type_name(::Type{Frame_2D}) = "2d_frame"
spatial_dim(::Type{Frame_2D}) = 2
dof_types(::Type{Frame_2D}) = (UX, UY, RZ)

# 3D frame: only the interface; element_stiffness is not implemented yet
const Frame_3D = Element{FrameKind{3}, Frame3DProperty, 2}

type_name(::Type{Frame_3D}) = "3d_frame"
spatial_dim(::Type{Frame_3D}) = 3
dof_types(::Type{Frame_3D}) = (UX, UY, UZ, RX, RY, RZ)

function transformation_matrix(e::Frame_2D, X)
    (; c, s) = bar_geometry(e, X)
    return [ c  s  0  0  0  0
            -s  c  0  0  0  0
             0  0  1  0  0  0
             0  0  0  c  s  0
             0  0  0  -s c  0
             0  0  0  0  0  1]
end

function element_stiffness(e::Frame_2D, X)
    L = bar_geometry(e, X).L
    E,A,I = e.material.E, e.property.A, e.property.Iz
    T = transformation_matrix(e, X)
    Ke = [
     E*A/L          0               0         -E*A/L          0               0
       0       12*E*I/L^3      6*E*I/L^2         0      -12*E*I/L^3      6*E*I/L^2
       0        6*E*I/L^2      4*E*I/L           0       -6*E*I/L^2      2*E*I/L
    -E*A/L          0               0          E*A/L          0               0
       0      -12*E*I/L^3     -6*E*I/L^2         0       12*E*I/L^3     -6*E*I/L^2
       0        6*E*I/L^2      2*E*I/L           0       -6*E*I/L^2      4*E*I/L
    ]
    return  T'*Ke* T
end