# Partition method: unknowns are the free DOFs (NaN in u_pre);
# prescribed DOFs (supports and settlements) move to the right-hand side.
function solve_system(K, F, u_pre)
    free       = findall(isnan, u_pre)
    prescribed = findall(!isnan, u_pre)

    Kff = K[free, free]
    rhs = F[free] - K[free, prescribed] * u_pre[prescribed]

    # Kff of a stable structure is symmetric positive definite: Cholesky is faster than LU and uses
    # less memory. It throws PosDefException on some mechanisms, but not on all of them
    uf = cholesky(Symmetric(Kff)) \ rhs

    u = copy(u_pre)
    u[free] = uf

    R = K * u - F          # support reactions are R[prescribed]
    return u, R
end
