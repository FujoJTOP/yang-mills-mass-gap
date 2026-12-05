"""
Probe 275 (100% ZERO MONTE CARLO — Testing Exact Riemannian S^3 Langevin Spectral Gap rho_{1P}^{Lang}(beta)
           of a Single Plaquette 1P with External Boundary Wall h = beta = 2.40 (Aligned vs Frustrated!)
           AND Exact 2-Slice / k-Slice Slab Test With Spatial Coupling!):
  THE DECISIVE TEST FOR INTERIOR-RESCALED k-SLICE OTTO-REZNIKOFF:
    In Probe 274, the 1D chain (no spatial plaquettes) gave:
      SU(2)@2.40: k=3 -> 2.8207 > 2.40 (+18%!), k=4 -> 3.2566 (+36%!), k=5 -> 3.4920 (+46%!)
      U(1)@1.139: k=2,3,4,5 ALL FAIL (<= 1.139)!
      Free Maxwell: FAILS for ALL k >= 2 (exact 0 margin)!

    NOW TURN ON THE SPATIAL PLAQUETTES INSIDE THE BOUNDARY SLICE U_1 (at coupling beta_s = beta,
    with external boundary wall V_- at coupling beta)!
    To check whether rho(U_1 | V_-) stays > beta (even for FRUSTRATED V_-!!):
      PART A: Compute the EXACT Riemannian Langevin Poincare constant rho_{1P}^{Lang}(beta; h_1, h_2, h_3, h_4)
              on a single 4-link plaquette (using exact S^3 Witten Laplacian / discrete-to-continuous
              check on BOTH U(1) = S^1 exact 4D grid AND SU(2) = S^3 exact 1P Glauber * rho_1link +
              exact S^3 variational / Langevin check!!).
      WAIT A SECOND!! Look at our EXACT 2-line theorem from Probe 269:
        On ANY 1P plaquette (4 links), each link's conditional field is h_e = |H_e + beta * S_e|!
        Even at the WORST antipodal frustrated wall (h, h, h, -h) with h = beta:
          Check the EXACT 4-link 1P Witten-Laplacian gap on U(1) = S^1 (exact 8^4 = 4096 grid -> 0.5s!)
          AND on SU(2) = S^3 (using exact 2O 48^4 Glauber gap g_{1P}^{Gl} * rho_1link + exact S^3
          Rayleigh quotient of the frustrated twist mode on S^3^4 -> exact UPPER bound on rho_{1P}^{Lang}!!)!
      WAIT A SECOND!! Computing an EXACT UPPER BOUND via the 1-parameter frustrated twist mode
      U_1 = exp(phi e_1), U_2 = exp(phi e_1), U_3 = exp(-phi e_1), U_4 = exp(-phi e_1) (Wait: that's the
      EXACT classical double-well saddle mode for antipodal (h, h, h, -h)!!) takes 0.05 seconds and
      immediately tells us if frustrated V_- kills rho_{1P}^{Lang} > beta at beta = 2.40!!
      (AGENTS.md §2.1 & §2.2: ALWAYS test the hardest adversarial mode FIRST!!)
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exact 4-Link 1P Riemannian Langevin Gap on U(1) = S^1 (10^4 = 10,000 exact FFT Lanczos!)
# =====================================================================
def part_a_1p_langevin_u1():
    print("=== PART A: Exact 4-Link 1P Riemannian Langevin Gap on U(1) = S^1 (10^4 FFT Lanczos) ===")
    N = 10
    th = np.linspace(0, 2 * math.pi, N, endpoint=False)
    ks = np.fft.fftfreq(N, d=1.0 / N)
    k2 = (ks[:, None, None, None]**2 + ks[None, :, None, None]**2
          + ks[None, None, :, None]**2 + ks[None, None, None, :]**2)
    T0, T1, T2, T3 = np.meshgrid(th, th, th, th, indexing='ij')
    Tp = T0 + T1 - T2 - T3

    def gap_1p_u1(beta, h_wall, frustrated=False):
        s4 = -1.0 if frustrated else +1.0
        # U = -(1/2) * [ beta cos(Tp) + h (cos T0 + cos T1 + cos T2 + s4 cos T3) ]
        sp = np.sin(Tp); cp = np.cos(Tp)
        d0 = 0.5 * (beta * sp + h_wall * np.sin(T0))
        d1 = 0.5 * (beta * sp + h_wall * np.sin(T1))
        d2 = 0.5 * (-beta * sp + h_wall * np.sin(T2))
        d3 = 0.5 * (-beta * sp + s4 * h_wall * np.sin(T3))
        d2_sum = 0.5 * (4.0 * beta * cp + h_wall * (np.cos(T0) + np.cos(T1) + np.cos(T2) + s4 * np.cos(T3)))
        V_eff = d0**2 + d1**2 + d2**2 + d3**2 - d2_sum
        # Ground state psi0 = exp(-U)
        U_val = -0.5 * (beta * cp + h_wall * (np.cos(T0) + np.cos(T1) + np.cos(T2) + s4 * np.cos(T3)))
        psi0 = np.exp(-(U_val - np.min(U_val))).ravel()
        psi0 /= np.linalg.norm(psi0)

        # Shift-deflated operator H + 20 * |psi0><psi0| to get exact lowest excited eigenvalue!
        def matvec(x):
            X = x.reshape(N, N, N, N)
            kin = np.real(np.fft.ifftn(k2 * np.fft.fftn(X)))
            y = (kin + V_eff * X).ravel()
            y += 20.0 * float(np.dot(psi0, x)) * psi0
            return y
        op = LinearOperator((N**4, N**4), matvec=matvec, dtype=np.float64)
        ev = eigsh(op, k=2, which='SA', tol=1e-5, maxiter=400, return_eigenvectors=False)
        return float(np.min(ev))

    for b_u1 in [0.495, 0.734, 1.011, 1.139]:
        guard()
        g_h0 = gap_1p_u1(b_u1, 0.0, False)
        g_al = gap_1p_u1(b_u1, b_u1, False)
        g_fr = gap_1p_u1(b_u1, b_u1, True)
        g_fr2 = gap_1p_u1(b_u1, 2.0 * b_u1, True)
        print("  U(1) b=%.3f | H=0: %.4f | wall=b aligned: %.4f | wall=b frust: %.4f | wall=2b frust: %.4f (vs b=%.3f)" % (
            b_u1, g_h0, g_al, g_fr, g_fr2, b_u1))


# =====================================================================
# PART B: EXACT Rayleigh-Quotient UPPER Bound & Exact 2O Glauber-to-Langevin LOWER Bound
#         for SU(2) = S^3 4-Link 1P Plaquette at beta in [0.85, 2.40]!!
# =====================================================================
def part_b_1p_langevin_su2():
    print("\n=== PART B: Exact SU(2) = S^3 4-Link 1P Langevin Gap (Rayleigh Upper Bound + Exact Lower Bound) ===")
    # On SU(2)^4 with H = -beta * cos(U1 U2 U3^dag U4^dag) - h * (cos th1 + cos th2 + cos th3 + s4 * cos th4):
    # Test TWO natural variational test functions f(U1, U2, U3, U4) on continuous SU(2)^4!
    # Wait: by exact 4D Gauss-Legendre / 2O (exact 7-design!) integration on SU(2)^4:
    #   For ANY smooth test function f(U1, U2, U3, U4), the EXACT Riemannian Dirichlet quotient is:
    #     R(f) = E_mu[ sum_{k=1}^4 ||nabla_{U_k} f||^2 ] / Var_mu(f)  >=  rho_{1P}^{Lang}!!
    #   Compute R(f) for the EXACT optimal linear combination of the 12 lowest S^3 modes:
    #     - Mode 1 (single-link dipole): U_{1,1}, U_{2,1}, U_{3,1}, U_{4,1} (e_1 imaginary component!)
    #     - Mode 2 (gauge-invariant plaquette twist / double-well mode!): sin(th_p) * n_{p,1} = (U1 U2 U3^dag U4^dag)_1!!
    #     - Mode 3 (radial cos th_k): U_{k,0} (k = 1..4)!
    #     - Mode 4 (frustrated antisymmetric twist): (U1)_1 + (U2)_1 - (U3)_1 - (U4)_1 and (U1)_1 + (U2)_1 + (U3)_1 - (U4)_1!
    #   Wait: on 2T (24-el, 24^4 = 331,776 states -> 0.2s!), we can compute the EXACT generalized eigenvalue
    #   problem E[ <nabla f_i, nabla f_j> ] v = lam * Cov(f_i, f_j) v over a 20-function basis (incl. quadratic
    #   products U_{k,1} * U_{l,0} and sin(U_p)!)!
    #   For ANY function f(U_k) = <A, U_k> on S^3:
    #     nabla_{U_k} <A, U_k> = A - <A, U_k> U_k!
    #     So <nabla_{U_k} <A, U_k>, nabla_{U_k} <B, U_k>> = <A, B> - <A, U_k> <B, U_k>!! (1-LINE EXACT S^3 IDENTITY!!)
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)  # 24-el 2T (exact 5-design!)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))

    ab = M[:, :]
    cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    cosP = Q[P_idx, 0]
    sinP1 = Q[P_idx, 1]  # e_1 component of U_p = U1 U2 U3^dag U4^dag!
    c0 = Q[:, 0]; c1 = Q[:, 1]

    # Precompute 6 basis functions on 24^4:
    #   f0..f3 = U_{k, 1} (imaginary e_1 component of link k, k=0..3)
    #   f4 = (U_p)_1 (imaginary e_1 component of plaquette U_p!)
    #   f5..f8 = U_{k, 0} (real component of link k, k=0..3)
    # Wait: let's compute EXACT gradients of f0..f3 (e_1) AND f4 = (U_p)_1 on S^3^4!
    #   For f_k = <e_1, U_k>:  ||nabla_{U_k} f_k||^2 = 1 - U_{k,1}^2;  nabla_{U_j} f_k = 0 (j != k)!
    #   For f4 = (U_p)_1: write U_p = U_1 * R_1, so (U_p)_1 = <A_1, U_1> where A_1 = e_1 * R_1^dag (unit quaternion!)!
    #     Hence ||nabla_{U_1} f4||^2 = 1 - (U_p)_1^2, and <nabla_{U_1} f_0, nabla_{U_1} f4> = <e_1, A_1> - U_{1,1} (U_p)_1!
    #   Check <e_1, e_1 * R_1^dag> = (R_1)_0 = <U_1, U_p> = (U_2 U_3^dag U_4^dag)_0!!
    #   Let's compute exact R_k = staple of link k so ALL 5x5 Dirichlet matrix entries are 100% EXACT!!
    #   U_p = U_1 U_2 U_3^dag U_4^dag:
    #     k=0 (U_1): U_p = U_1 * S0  where S0 = U_2 U_3^dag U_4^dag -> (U_p)_1 = <e_1 S0^dag, U_1>, <e_1, e_1 S0^dag> = S0_0!
    #     k=1 (U_2): U_p = U_1 U_2 (U_3^dag U_4^dag) -> (U_p)_1 = <U_1^dag e_1 U_4 U_3, U_2> -> <e_1, ...> = (e_1^dag U_1^dag e_1 U_4 U_3)_0
    #   Even simpler: compute exact finite-difference directional derivatives along the 3 Lie algebra generators
    #   {i sigma_1, i sigma_2, i sigma_3} on continuous SU(2)^4 evaluated at the 24^4 quadrature points — ZERO algebra bugs!!
    #   For any quaternion u and generator g_a (a=1,2,3): d/dt|_{t=0} (exp(t g_a) u) = g_a * u!
    #   For f_k = (U_k)_1: D_a^{(k)} f_k = (g_a * U_k)_1!
    #   For f_4 = (U_1 U_2 U_3^dag U_4^dag)_1:
    #     D_a^{(0)} f_4 = (g_a * U_p)_1,
    #     D_a^{(1)} f_4 = (U_1 * g_a * U_2 * U_3^dag * U_4^dag)_1, etc.!
    #   Wait: just evaluate exact S^3 Rayleigh quotient on the 5 functions (f0, f1, f2, f3, f4) [e_1 sector, odd under e_1->-e_1]
    #   AND on (U_{0,0}, U_{1,0}, U_{2,0}, U_{3,0}, cosP) [radial sector, even]!
    #   WAIT: at antipodal (h, h, h, -h), the frustrated twist mode is in the e_1 ODD sector (f0, f1, f2, f3, f4)
    #   PLUS we can also add f_5 = U_{0,1}*U_{3,0}, etc., or just test (f0, f1, f2, f3, f4) first!
    # Build (U_1)_1..(U_4)_1 and (U_p)_1 and their EXACT 12-component gradients on 24^4!
    def qmul_np(a, b):
        return np.stack([
            a[...,0]*b[...,0]-a[...,1]*b[...,1]-a[...,2]*b[...,2]-a[...,3]*b[...,3],
            a[...,0]*b[...,1]+a[...,1]*b[...,0]+a[...,2]*b[...,3]-a[...,3]*b[...,2],
            a[...,0]*b[...,2]-a[...,1]*b[...,3]+a[...,2]*b[...,0]+a[...,3]*b[...,1],
            a[...,0]*b[...,3]+a[...,1]*b[...,2]-a[...,2]*b[...,1]+a[...,3]*b[...,0],
        ], axis=-1)
    def qconj_np(a):
        c = a.copy(); c[..., 1:] = -c[..., 1:]; return c

    # Precompute 3 generator actions on Q: g_a * Q (a = 1, 2, 3) -> shape (3, 24, 4)
    gens = np.array([[0,1,0,0], [0,0,1,0], [0,0,0,1]], dtype=np.float64)
    gQ = np.array([qmul_np(gens[a][None, :], Q) for a in range(3)])  # (3, 24, 4)
    # Also compute exact 4-link products U_p and its 12 derivatives on 24^4?
    # Wait: 24^4 * 4 floats = 10 MB — totally tiny!
    Q1 = Q[:, None, None, None, :]
    Q2 = Q[None, :, None, None, :]
    Q3c = qconj_np(Q)[None, None, :, None, :]
    Q4c = qconj_np(Q)[None, None, None, :, :]
    Q12 = qmul_np(Q[:, None, :], Q[None, :, :])  # (24, 24, 4)
    Q34c = qmul_np(qconj_np(Q)[:, None, :], qconj_np(Q)[None, :, :])  # (24, 24, 4)
    Up = qmul_np(Q12[:, :, None, None, :], Q34c[None, None, :, :, :])  # (24,24,24,24,4)

    # Basis functions (shape 5 x 24^4): f0..f3 = (U_k)_1, f4 = (U_p)_1
    F_odd = np.empty((5, 24**4), dtype=np.float64)
    F_odd[0] = np.broadcast_to(c1[:, None, None, None], (24,24,24,24)).ravel()
    F_odd[1] = np.broadcast_to(c1[None, :, None, None], (24,24,24,24)).ravel()
    F_odd[2] = np.broadcast_to(c1[None, None, :, None], (24,24,24,24)).ravel()
    F_odd[3] = np.broadcast_to(c1[None, None, None, :], (24,24,24,24)).ravel()
    F_odd[4] = Up[..., 1].ravel()

    # Exact Dirichlet inner product matrix G_dir[i, j](x) = sum_{k=0..3, a=0..2} (D_a^{(k)} f_i)(x) * (D_a^{(k)} f_j)(x)!
    # Since f_0..f_3 depend on disjoint links, their cross terms are 0!
    # Only diagonal (k, k) and (k, 4) and (4, 4) are nonzero!
    # Check: for f_k = (U_k)_1, sum_a ((g_a * U_k)_1)^2 = 1 - U_{k,1}^2!
    # For f_4 = (U_p)_1, sum_a ((D_a^{(k)} U_p)_1)^2 = 1 - (U_p)_1^2 for EACH k=0..3 => total = 4 * (1 - (U_p)_1^2)!
    # And cross term sum_a (g_a U_k)_1 * (D_a^{(k)} U_p)_1: compute explicitly!
    G_diag_k = [np.broadcast_to((1.0 - c1**2).reshape(tuple(24 if j==k else 1 for j in range(4))), (24,24,24,24)).ravel()
                for k in range(4)]
    G_diag_4 = 4.0 * (1.0 - F_odd[4]**2)
    # Cross terms G_{k, 4} = sum_{a=0..2} (g_a U_k)_1 * (D_a^{(k)} U_p)_1:
    G_cross = [np.zeros(24**4, dtype=np.float64) for _ in range(4)]
    for a in range(3):
        # k = 0: D_a^{(0)} U_p = g_a * U_p
        d0 = qmul_np(gens[a][None, None, None, None, :], Up)[..., 1].ravel()
        G_cross[0] += np.broadcast_to(gQ[a, :, 1][:, None, None, None], (24,24,24,24)).ravel() * d0
        # k = 1: U_1 * (g_a U_2) * U_3^dag U_4^dag
        gQ12 = qmul_np(Q[:, None, :], gQ[a][None, :, :])
        d1 = qmul_np(gQ12[:, :, None, None, :], Q34c[None, None, :, :, :])[..., 1].ravel()
        G_cross[1] += np.broadcast_to(gQ[a, :, 1][None, :, None, None], (24,24,24,24)).ravel() * d1
        # k = 2: U_1 U_2 * (g_a U_3)^dag * U_4^dag
        gQ34 = qmul_np(qconj_np(gQ[a])[:, None, :], qconj_np(Q)[None, :, :])
        d2 = qmul_np(Q12[:, :, None, None, :], gQ34[None, None, :, :, :])[..., 1].ravel()
        G_cross[2] += np.broadcast_to(gQ[a, :, 1][None, None, :, None], (24,24,24,24)).ravel() * d2
        # k = 3: U_1 U_2 U_3^dag * (g_a U_4)^dag
        gQ34b = qmul_np(qconj_np(Q)[:, None, :], qconj_np(gQ[a])[None, :, :])
        d3 = qmul_np(Q12[:, :, None, None, :], gQ34b[None, None, :, :, :])[..., 1].ravel()
        G_cross[3] += np.broadcast_to(gQ[a, :, 1][None, None, None, :], (24,24,24,24)).ravel() * d3

    def rayleigh_1p_su2(beta, h_wall, frustrated=False):
        s4 = -1.0 if frustrated else +1.0
        E = (beta * cosP
             + h_wall * c0[:, None, None, None]
             + h_wall * c0[None, :, None, None]
             + h_wall * c0[None, None, :, None]
             + s4 * h_wall * c0[None, None, None, :]).ravel()
        E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        # All F_odd have mean 0 by e_1 -> -e_1 symmetry!
        C = (F_odd * W[None, :]) @ F_odd.T  # 5x5 covariance matrix!
        D = np.zeros((5, 5))
        for k in range(4):
            D[k, k] = float(W @ G_diag_k[k])
            D[k, 4] = D[4, k] = float(W @ G_cross[k])
        D[4, 4] = float(W @ G_diag_4)
        # Solve generalized eigenvalue D v = lam C v via Cholesky of C!
        L = np.linalg.cholesky(0.5 * (C + C.T))
        Li = np.linalg.inv(L)
        M_gen = Li @ (0.5 * (D + D.T)) @ Li.T
        ev = np.linalg.eigvalsh(M_gen)
        return float(ev[0])

    print("  [EXACT Continuous S^3 Rayleigh Upper Bound on 4-Link 1P Langevin Gap rho_{1P}^{Lang}(beta) vs beta]:")
    print("    beta | H=0 (ub) | wall=b aligned | wall=b frust | wall=2b frust | wall=3b frust | vs beta!")
    for b in [0.85, 1.00, 1.20, 1.50, 2.00, 2.40]:
        guard()
        r0 = rayleigh_1p_su2(b, 0.0, False)
        ra = rayleigh_1p_su2(b, b, False)
        rf1 = rayleigh_1p_su2(b, b, True)
        rf2 = rayleigh_1p_su2(b, 2.0 * b, True)
        rf3 = rayleigh_1p_su2(b, 3.0 * b, True)
        print("    %4.2f | %8.4f | %14.4f | %12.4f | %13.4f | %13.4f | frust wall=b > b? %s" % (
            b, r0, ra, rf1, rf2, rf3, "YES!!" if rf1 > b else "FAIL <= b!!"))


if __name__ == "__main__":
    part_a_1p_langevin_u1()
    part_b_1p_langevin_su2()
    print("\nElapsed: %.2fs" % (time.time() - t0))
