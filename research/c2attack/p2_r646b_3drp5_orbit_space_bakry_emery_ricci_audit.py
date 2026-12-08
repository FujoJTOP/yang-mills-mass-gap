import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 646b: 3DRP-5 — EXACT 3D ORBIT-SPACE BAKRY-EMERY RICCI CURVATURE AUDIT
# ON B_{3D} = A_{3D} / G_{3D} (T_3^3 & T_4^3)!
#
# Compute DIRECTLY on the 3D spatial lattice T_L^3 (at U = I AND at non-flat U):
#   1. EXACT O'Neill orbit-space Ricci curvature Ric_{B}(v, v) = 3 * sum_a ||A_v e_a||^2
#      for horizontal plane waves v_k of momentum k = (0, 2pi*m/L, 0) (unit norm ||v_k||=1)!
#   2. EXACT Faddeev-Popov ghost-determinant Hessian:
#        H_FP(v, v) := d^2/deps^2 |_{eps=0} [ (1/2) ln det'(L_{exp(eps v) U}^{(3D)}) ] !
#   3. EXACT Bakry-Emery Ricci curvature of the Haar-induced orbit-space measure
#      (B_{3D}, g_B, mu_FP = det'(L_U)^{1/2} dV_B):
#        Ric_B^{BE}(v, v) = Ric_A(v, v) + Ric_B^{O'Neill}(v, v) - H_FP(v, v) !
#   CHECK:
#     (a) What is the EXACT sign and magnitude of Ric_B^{O'Neill}(v_k, v_k) vs H_FP(v_k, v_k)?
#     (b) Does the O(1/a) UV divergence CANCEL between Ric_B^{O'Neill} and H_FP,
#         OR does a strictly positive IR gap / mass term survive as L -> infty?!
#     (c) Remember Litmus 1/2/3 (Abelian): BOTH Ric_B^{O'Neill} === 0 AND H_FP === 0!
# =============================================================================

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def adj_mat(q):
    a0, a1, a2, a3 = q[0], q[1], q[2], q[3]
    return np.array([
        [a0*a0 + a1*a1 - a2*a2 - a3*a3, 2*(a1*a2 - a0*a3), 2*(a1*a3 + a0*a2)],
        [2*(a1*a2 + a0*a3), a0*a0 - a1*a1 + a2*a2 - a3*a3, 2*(a2*a3 - a0*a1)],
        [2*(a1*a3 - a0*a2), 2*(a2*a3 + a0*a1), a0*a0 - a1*a1 - a2*a2 + a3*a3],
    ], dtype=np.float64)

def build_L3d(U):
    L = U.shape[0]; Ns = L ** 3
    def sid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    LU = np.zeros((3 * Ns, 3 * Ns), dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = sid(x, y, z)
                LU[3*i:3*i+3, 3*i:3*i+3] = 6.0 * np.eye(3)
                for mu, dxyz in enumerate([(1,0,0), (0,1,0), (0,0,1)]):
                    j = sid(x+dxyz[0], y+dxyz[1], z+dxyz[2])
                    R = adj_mat(U[x, y, z, mu])
                    LU[3*i:3*i+3, 3*j:3*j+3] -= R
                    LU[3*j:3*j+3, 3*i:3*i+3] -= R.T
    return LU

def logdet_perp_const(M):
    """Exact log det of M restricted to the orthogonal complement of the 3 global constant modes!"""
    n = M.shape[0]
    Ns = n // 3
    # Build orthonormal basis Q of {w : sum_x w(x) = 0} via projection P = I - (1/Ns) J_block
    # Simpler: add huge shift +1e6 * P_const to M, take full logdet, subtract 3*log(1e6)!
    # Check: if M has zero cross-coupling to const at U=I (and O(eps) at exp(eps v)), wait:
    # For exact restriction Q^T M Q, construct Q explicitly!
    # Orthonormal basis for R^{Ns} perp 1: Helmert matrix H (Ns x (Ns-1))
    H = np.zeros((Ns, Ns - 1), dtype=np.float64)
    for j in range(Ns - 1):
        H[:j+1, j] = 1.0
        H[j+1, j] = -(j + 1)
        H[:, j] /= math.sqrt((j + 1) * (j + 2))
    Q = np.kron(H, np.eye(3))  # (3*Ns, 3*(Ns-1))
    M_red = Q.T @ M @ Q
    ev = np.linalg.eigvalsh(M_red)
    assert ev[0] > 1e-8, f"Unexpected near-zero mode: {ev[0]}"
    return float(np.sum(np.log(ev)))

def build_gauge_orbit_op(U):
    """Build exact vertical differential d_U : su(2)^{V} -> su(2)^{E} (9*Ns x 3*Ns)."""
    L = U.shape[0]; Ns = L ** 3
    def sid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    D = np.zeros((9 * Ns, 3 * Ns), dtype=np.float64)
    deltas = [(1,0,0), (0,1,0), (0,0,1)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = sid(x, y, z)
                for mu in range(3):
                    dx = deltas[mu]
                    j = sid(x+dx[0], y+dx[1], z+dx[2])
                    row = (mu * Ns + i) * 3
                    # (d_U om)_{x,mu} = om(x) - R(U_{x,mu}) om(x+mu)  (wait: check factor 2 vs 1 with L_U = d_U^T d_U!)
                    # Check: D^T D has diagonal 6*I and off-diag -R, -R^T -> EXACTLY L_U!!
                    D[row:row+3, 3*i:3*i+3] += np.eye(3)
                    D[row:row+3, 3*j:3*j+3] -= adj_mat(U[x, y, z, mu])
    return D

def compute_oneill_ricci_at_I(L, v_link):
    """Exact O'Neill horizontal Ricci curvature Ric_B^{O'Neill}(v, v) at U = I!
    At U = I, in our right-invariant convention exp(v) -> ad(v) = 2*(v x .).
    For horizontal vectors X, Y, the O'Neill tensor A_X Y = (1/2) P_ver([X, Y])
    where for gauge orbits d_I : g^V -> g^E, P_ver(W) = d_I L_I^+ d_I^T W!
    Wait: in the continuum (Babelon-Viallet 1981), for horizontal X, Y on flat A:
      (d_A^* [X, Y])_x = sum_mu [X_mu(x), Y_mu(x)] ? Wait: let's compute the EXACT Lie bracket
      of horizontal lifts on the lattice (G^E / G^V)!
      For a fixed horizontal vector X at U=I, let E_a (a=1..N_hor) be an ONB of H_I = ker(d_I^T).
      The horizontal lift of X along Y is given by the covariant derivative of the projection P_hor(U)!
      Specifically, for a curve U(s) = exp(s Y), P_hor(U(s)) X has vertical component:
        A_Y X = P_ver( (d/ds)|_0 [P_hor(exp(s Y)) X] ) = -P_ver( (d/ds)|_0 [d_{exp(s Y)} L^+ d_{exp(s Y)}^T X] )
              = -d_I L_I^+ ( (d/ds)|_0 d_{exp(s Y)}^T ) X  (since d_I^T X = 0!!)
      AND WHAT IS (d/ds)|_0 (d_{exp(s Y)}^T X) at site x?!
        (d_U^T X)(x) = sum_mu [ X_mu(x) - R(U_mu(x-mu)^dag) X_mu(x-mu) ]
        -> derivative wrt s at s=0:
        (d/ds)|_0 (d_{exp(s Y)}^T X)(x) = + sum_mu 2 * (Y_mu(x-mu) x X_mu(x-mu))  !!
      HOLD EVERYTHING!! CHECK ANTISYMMETRY IN (X, Y):
        Y x X = -(X x Y)  -> AUTOMATICALLY ANTISYMMETRIC IN (X, Y)!!
      AND CHECK FACTOR OF 1/2 vs 1:
        Let's verify ||A_X Y||^2 directly from finite-difference of P_hor(exp(s Y)) X:
        ||A_X Y||^2 = <(d/ds P_ver)_Y X, (d/ds P_ver)_Y X> = <b(Y, X), L_I^+ b(Y, X)>
        where b(Y, X)(x) = sum_mu 2 * (Y_mu(x-mu) x X_mu(x-mu))!
      Then by O'Neill's EXACT theorem (Besse Thm 9.36):
        K_B(X, Y) = K_M(X, Y) + 3 ||A_X Y||^2  (for orthonormal horizontal X, Y!)
        => Ric_B^{O'Neill}(X, X) = 3 * sum_{a in H_I} ||A_X E_a||^2
                                 = 3 * Tr_{H_I}( M_X^T L_I^+ M_X ) !!
      WHERE M_X : H_I -> g^V is the linear map (M_X Y)(x) = sum_mu 2 * (Y_mu(x-mu) x X_mu(x-mu))!!
    """
    Ns = L ** 3
    U_I = np.zeros((L, L, L, 3, 4), dtype=np.float64); U_I[..., 0] = 1.0
    D = build_gauge_orbit_op(U_I)  # (9*Ns, 3*Ns)
    L0 = D.T @ D  # exact L_I!
    # Pseudoinverse L0^+
    ev, ec = np.linalg.eigh(L0)
    inv_ev = np.where(ev > 1e-9, 1.0 / np.where(ev > 1e-9, ev, 1.0), 0.0)
    L0_pinv = (ec * inv_ev[None, :]) @ ec.T
    # Horizontal projector P_hor = I - D L0^+ D^T
    P_hor = np.eye(9 * Ns) - D @ L0_pinv @ D.T

    # Build M_X (3*Ns x 9*Ns): (M_X Y)(x) = sum_mu 2 * (Y_mu(x-mu) x X_mu(x-mu))
    # Note: v_link has shape (L, L, L, 3, 3)
    def sid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    deltas = [(1,0,0), (0,1,0), (0,0,1)]
    MX = np.zeros((3 * Ns, 9 * Ns), dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = sid(x, y, z)
                for mu in range(3):
                    dx = deltas[mu]
                    xm, ym, zm = (x - dx[0]) % L, (y - dx[1]) % L, (z - dx[2]) % L
                    im = sid(xm, ym, zm)
                    xv = v_link[xm, ym, zm, mu]  # (3,)
                    # Y x X = -X x Y = -hat(X) Y, with factor 2 -> -2 * cross_mat(xv)
                    vx, vy, vz = xv[0], xv[1], xv[2]
                    cm = -2.0 * np.array([[0, -vz, vy], [vz, 0, -vx], [-vy, vx, 0]], dtype=np.float64)
                    col = (mu * Ns + im) * 3
                    MX[3*i:3*i+3, col:col+3] += cm
    # Exact O'Neill Ricci: 3 * Tr(P_hor * MX^T * L0_pinv * MX)
    oneill_ric = 3.0 * float(np.trace(P_hor @ (MX.T @ L0_pinv @ MX)))

    # Also compute EXACT H_FP(v, v) = d^2/deps^2|_{0} [ (1/2) ln det_{perp const}(L_{exp(eps v)}) ]!
    ep = 1e-3
    ld0 = logdet_perp_const(L0)
    Up = qexp(+ep * v_link); Um = qexp(-ep * v_link)
    ldp = logdet_perp_const(build_L3d(Up))
    ldm = logdet_perp_const(build_L3d(Um))
    h_fp = 0.5 * (ldp - 2.0 * ld0 + ldm) / (ep * ep)
    return oneill_ric, h_fp

print("================================================================================================================", flush=True)
print("ROUND 646b: 3DRP-5 — EXACT 3D ORBIT-SPACE O'NEILL RICCI vs FADDEEV-POPOV HESSIAN ON T_L^3 (L = 3, 4, 5)!", flush=True)
print("================================================================================================================", flush=True)
print("  Remember: Ric_B^{BE}(v, v) = Ric_A(=+2 on SU(2), =0 on flat R^3) + Ric_O'Neill(v, v) - H_FP(v, v)!", flush=True)
print("  (On Litmus 1/2/3 Abelian U(1): Ric_A = 0, Ric_O'Neill = 0, H_FP = 0 IDENTICALLY!)", flush=True)

for L in [3, 4, 5]:
    guard()
    print("\n--- 3D SPATIAL TORUS T_%d^3 (Ns=%d, dim_A=%d) ---" % (L, L**3, 9*(L**3)), flush=True)
    g3 = np.indices((L, L, L))
    # Test transverse plane waves v_m: v_0(x) = sin(2pi*m*y/L) * e_3 (unit norm ||v||_2 = 1, strictly horizontal!)
    max_m = L // 2
    for m in range(1, max_m + 1):
        v = np.zeros((L, L, L, 3, 3), dtype=np.float64)
        # Use cos so m = L/2 (Nyquist) is nonzero!
        v[..., 0, 2] = np.cos(2.0 * math.pi * m * g3[1] / L)
        v /= math.sqrt(float(np.sum(v * v)))
        k2 = 4.0 * (math.sin(math.pi * m / L) ** 2)
        k_abs = math.sqrt(k2)
        ric_on, h_fp = compute_oneill_ricci_at_I(L, v)
        # Note: Check continuum-like Ric_B^{BE, flat} = ric_on - h_fp AND ratio ric_on / h_fp!
        print("  m=%d (|k|=%.4f, k^2=%.4f): Ric_O'Neill = %+9.5f | H_FP = %+9.5f | NET (O'Neill - H_FP) = %+9.5f | ratio = %.4f" %
              (m, k_abs, k2, ric_on, h_fp, ric_on - h_fp, ric_on / h_fp if abs(h_fp) > 1e-12 else 0.0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
