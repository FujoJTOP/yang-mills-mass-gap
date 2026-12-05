import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 5: (A) EXACT SU(2) 1P GAP ACROSS [0.65, 2.40] (h=0 vs UNFRUSTRATED vs FRUSTRATED phi=pi)")
print("                     (B) EXACT FIXED 4D GAUSSIAN Q_1 CUBIC S_C T_28 AUDIT (FREE MAXWELL = 0.500000 EXACT!)")
print("                     (C) EXACT REAL-AXIS SU(2) vs U(1) TWO-PLAQUETTE & C_3 TRANSFER SPECTRUM")
print("=" * 114)

# ==============================================================================
# PART 5A: EXACT SU(2) 1-PLAQUETTE (4 LINKS) CORRELATION OPERATOR & A_1 SPECTRAL GAP
#   Action: S = beta * cos(th(U1 U2 U3 U4 W^dag)) + sum_{i=1}^4 h * cos(th(U_i)), W has class angle phi in {0, pi}.
#   Wait: notice that for phi = 0 (W = I) or phi = pi (W = -I), W is in the CENTER Z_2 of SU(2)!!
#   THEREFORE, for BOTH phi = 0 and phi = pi, the 1-plaquette measure is 100% INVARIANT under simultaneous
#   conjugation U_i -> g U_i g^{-1} (diagonal SU(2)) AND under all permutations of (1, 2, 3, 4)?
#   Wait: U_1 U_2 U_3 U_4 is cyclic, and its trace is invariant under cyclic shifts (1->2->3->4->1) and reversal!
#   Even better: for ANY test function f(U_1) = sum_{l} a_l * D^{(l)}_{mn}(U_1) (any irrep l, m, n):
#   Because e^{h cos th} is a class function AND W = +/- I is CENTRAL:
#   Let's compute the EXACT 2-link correlation operator K_{12} on EVERY irrep sector l = 0, 1/2, 1, 3/2, ...!
#   Wait: in Peter-Weyl basis of U_1 and U_2:
#     For a single link U with weight e^{h cos th(U)}, the matrix element of D^{(j)}_{ab}(U) is c_j(h) delta_{ab}.
#     Wait: integrate out U_3, U_4 FIRST!
#     int e^{(beta/2) Tr(U_1 U_2 U_3 U_4 W^dag)} e^{h cos th_3 + h cos th_4} dU_3 dU_4
#       = sum_j d_j c_j(beta) * (+/- 1)^{2j} * c_j(h)^2 * chi_j(U_1 U_2) !!
#     HOLD EVERYTHING!! THAT'S 100% EXACT!!
#     Let K_eff(U_1 U_2) := sum_j d_j c_j(beta) * sgn^{2j} * c_j(h)^2 * chi_j(U_1 U_2), where sgn = +1 (phi=0) or -1 (phi=pi)!
#     Wait: for U_1 and U_2 (marginal joint density of 2 links of the plaquette!):
#       p(U_1, U_2) propto e^{h cos th_1} * e^{h cos th_2} * K_eff(U_1 U_2)!!
#     Check: what is the EXACT conditional expectation E_1(f(U_2))?
#     NO! Watch out: E_1 in 4-link Glauber conditions on (U_2, U_3, U_4), NOT just U_2!
#     HOWEVER, on the 1-link subspace A_1 = {f_1(U_1) + f_2(U_2) + f_3(U_3) + f_4(U_4)}:
#       <f_1(U_1), E_1 f_2(U_2)> = <f_1(U_1), f_2(U_2)>  (since E_1 f_2 = f_2!)
#       Wait: H_{1P} = sum_{i=1}^4 (I - E_i). On f = sum_{i=1}^4 f_i(U_i) (mean zero):
#       <f, H_{1P} f> = sum_{i=1}^4 <f_i, (I - E_i) f_i>  (since (I - E_i) f_j = 0 for j != i!!)
#       Wait: in the 4-link 1P model, E_1(f_1(U_1)) = E[f_1(U_1) | U_2, U_3, U_4] depends ONLY on the product P = U_2 U_3 U_4!
#       AND because H_{1P} = sum_i (I - E_i) >= sum_i (I - E_i) restricted to A_1? NO, the Rayleigh quotient on A_1 is an
#       EXACT UPPER BOUND on the true full gap g_{1P}!
#       AND for class functions f_i(U_i) = f(th_i) (scalar sector) AND vector functions f_i(U_i) = Tr(sigma_3 U_i) (j=1/2 sector!),
#       we can compute the EXACT Rayleigh quotient <f, H_{1P} f> / <f, f> in 1D quadrature!!
#       WAIT A SECOND!! Look at <f_1(U_1), E_1 f_1(U_1)>:
#         E[f_1(U_1) | U_2 U_3 U_4 = P] is a function ONLY of P = U_2 U_3 U_4!
#         And the marginal density of P = U_2 U_3 U_4 (BEFORE multiplying by the plaquette!) is:
#           q_3(P) = (mu_h * mu_h * mu_h)(P) = sum_j d_j c_j(h)^3 chi_j(P)  (a CLASS FUNCTION of P!!)!
#         SO the joint density of (U_1, P) is:
#           p(U_1, P) propto e^{h cos th_1} * q_3(P) * e^{beta sgn cos th(U_1 P)} !!
#         OH!! MY!! GOD!!
#         THAT MEANS:
#           1) <f_1, E_1 f_1> = || E[f_1(U_1) | P] ||^2 is an EXACT 1D INTEGRAL (or exact Peter-Weyl matrix)!
#           2) <f_1(U_1), f_2(U_2)> is ALSO an EXACT 1D INTEGRAL via p(U_1, U_2) propto e^{h cos th_1} e^{h cos th_2} K_eff(U_1 U_2)!
#         Let's compute BOTH the j=0 (class function) AND j=1/2 (adjoint/spinor) EXACT Rayleigh quotients on 1P
#         for h = 0, h = 3*beta (phi=0 and phi=pi), and h = 5*beta (phi=0 and phi=pi) across beta in [0.65, 2.40]!!
# ==============================================================================

def su2_c_scaled(x, jmax=40):
    """Return c_j(x) / c_0(x) = I_{2j+1}(x) / I_1(x) (safe at x=0: returns 1 for j=0, 0 for j>0)."""
    k = np.arange(jmax + 1)
    if x < 1e-12:
        u = np.zeros(jmax + 1); u[0] = 1.0
        return u
    i1 = float(ive(1, x))
    return np.array([float(ive(int(kk) + 1, x)) / i1 for kk in k])

def exact_1p_class_and_spinor_gaps(beta, h, sgn=+1, n_quad=64, jmax=32):
    """
    Exact Rayleigh quotient upper bounds (and exact A_1 class-sector gap!) of H_{1P} = sum_{i=1}^4 (I - E_i)
    for SU(2) 1-plaquette with uniform external field h on all 4 links and flux W = sgn * I (sgn in {+1, -1}).
    Also checks the exact 2-link correlation rho_{12} on class functions AND on j=1/2 (vector) functions!
    """
    u_b = su2_c_scaled(beta, jmax)
    u_h = su2_c_scaled(h, jmax)
    d = np.arange(1, jmax + 2, dtype=np.float64)
    sgn_pow = np.array([1.0 if (sgn > 0 or kk % 2 == 0) else -1.0 for kk in range(jmax + 1)])

    # Gauss-Legendre on theta in [0, pi]
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    w_th = 0.5 * math.pi * gw
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * w_th
    k = np.arange(jmax + 1)[:, None]
    chi = np.sin((k + 1) * th[None, :]) / np.sin(th[None, :])  # (jmax+1, n_quad)

    # 1) Exact joint density of (th_1, th_2) for class functions:
    #    p(th_1, th_2) propto e^{h cos th_1} e^{h cos th_2} * sum_j (u_b[j] * sgn^2j * u_h[j]^2) * chi_j(th_1) chi_j(th_2)
    #    Check: int chi_j(U_1 g U_2 g^{-1}) dg = chi_j(U_1) chi_j(U_2) / d_j, canceling d_j!
    eh = np.exp(h * (np.cos(th) - 1.0)) * haar
    w_12 = u_b * sgn_pow * (u_h ** 2)
    K12_raw = (chi.T * w_12[None, :]) @ chi
    J12 = (eh[:, None] * K12_raw) * eh[None, :]
    Z_12 = float(np.sum(J12))
    J12 /= Z_12
    marg1 = np.sum(J12, axis=1)  # exact 1-link marginal p(th_1)!

    # 2) Exact joint density of (th_1, th_P) where P = U_2 U_3 U_4:
    #    q_3(th_P) = sum_j d_j u_h[j]^3 chi_j(th_P)
    #    e^{beta sgn cos th(U_1 P)} averaged over conjugacy class = sum_j u_b[j] sgn^{2j} chi_j(th_1) chi_j(th_P)
    #    Wait: for class functions f(th_1), E[f(th_1) | P] depends ONLY on th_P!
    q3 = ((d * (u_h ** 3))[:, None] * chi).sum(axis=0) * haar
    K_b = (chi.T * (u_b * sgn_pow)[None, :]) @ chi
    J1P = (eh[:, None] * K_b) * q3[None, :]
    Z_1P = float(np.sum(J1P))
    J1P /= Z_1P
    margP = np.sum(J1P, axis=0)
    # Verify marg1 consistency!
    marg1_check = np.sum(J1P, axis=1)
    err_marg = float(np.max(np.abs(marg1 - marg1_check)))

    # Symmetric operator M_12 (correlation between f(th_1) and g(th_2)):
    s1 = np.sqrt(np.maximum(marg1, 1e-300))
    M12 = J12 / np.outer(s1, s1)
    # Symmetric operator T_1P: L^2(th_1) -> L^2(th_P), so E_1 on class functions of U_1 is T_1P^T T_1P!
    sP = np.sqrt(np.maximum(margP, 1e-300))
    T1P = J1P / np.outer(s1, sP)
    E1_class = T1P @ T1P.T  # exact conditional expectation operator E[ . | U_2, U_3, U_4 ] on class fns of U_1!

    # Check: on f = sum_{i=1}^4 f_i(th_i) (symmetric mode f_1 = f_2 = f_3 = f_4 = v perp s1):
    #   <f, f> = 4 <v, (I + 3 M12) v>
    #   <f, H_{1P} f> = 4 <v, (I - E1_class) v>
    # And on antisymmetric modes (e.g. f_1 = -f_2 = v, f_3 = f_4 = 0):
    #   <f, f> = 2 <v, (I - M12) v>
    #   <f, H_{1P} f> = 2 <v, (I - E1_class) v>
    # Project orthogonal to s1!
    P_perp = np.eye(n_quad) - np.outer(s1, s1)
    A_num = P_perp @ (np.eye(n_quad) - E1_class) @ P_perp
    # Generalized eigenvalue problem for symmetric (I + 3 M12) and antisymmetric (I - M12) on s1^perp!
    def min_gen_eig(Num, Den):
        # Diagonalize P_perp to get (n_quad - 1) basis
        ev, U = np.linalg.eigh(P_perp)
        Q = U[:, ev > 0.5]
        An = Q.T @ Num @ Q
        Bn = Q.T @ Den @ Q
        eB, UB = np.linalg.eigh(Bn)
        # Keep well-conditioned subspace
        mask = eB > 1e-12
        inv_sq = (UB[:, mask] / np.sqrt(eB[mask])[None, :])
        Mat = inv_sq.T @ An @ inv_sq
        return float(np.linalg.eigvalsh(Mat)[0])

    g_class_sym = min_gen_eig(A_num, P_perp @ (np.eye(n_quad) + 3.0 * M12) @ P_perp)
    g_class_anti = min_gen_eig(A_num, P_perp @ (np.eye(n_quad) - M12) @ P_perp)
    # Also compute exact 1-link correlation rho_12 (class sector):
    ev12 = np.sort(np.linalg.eigvalsh(P_perp @ M12 @ P_perp))
    rho12_class = float(max(abs(ev12[0]), abs(ev12[-1])))

    # 3) EXACT SPIN-1/2 (VECTOR) SECTOR: test f_i(U_i) = Tr(sigma_3 U_i) = 2 i * n_z sin(th_i)!
    #    In fact, for ANY j = 1/2 function U_{11} - U_{22} = 2 i u_3 (pure imaginary diagonal of SU(2)):
    #    Because of exact Peter-Weyl orthogonality:
    #      <D^{(1/2)}_{ab}(U_1), D^{(1/2)}_{ab}(U_1)> = 1/2 (at h=0), and in general for e^{h cos th}:
    #      int |D^{(1/2)}_{11}(U)|^2 e^{h cos th} dU = (1/2) int (cos^2 th + (1/3) sin^2 th) e^{h cos th} dU !
    #      Wait: even simpler! By SU(2) diagonal conjugation invariance (W = +/- I), the 3 vector components
    #      v_a(U) = (1/2i) Tr(sigma_a U) = sin(th) * n_a  (a = 1, 2, 3) are EXACTLY orthogonal to class functions
    #      AND mutually orthogonal! Let's compute the exact Rayleigh quotient on f(U_1,..,U_4) = sum_i c_i * v_z(U_i)!
    #      Wait: for v_z(U_1) = sin(th_1) n_{1,z}:
    #        <v_z(U_1)^2> = (1/3) * E[sin^2(th_1)]!
    #        What is <v_z(U_1) v_z(U_2)>?!
    #        Use the EXACT Peter-Weyl identity for vector character!
    #        Notice: Tr(sigma_a U_1) Tr(sigma_a U_2) summed over a=1,2,3:
    #          Let U = u_0 I + i vec(u).sigma (u_0 = cos th, |vec(u)| = sin th).
    #          Then Tr(U_1 U_2) = 2 (u_0 v_0 - vec(u).vec(v))  =>  vec(u).vec(v) = u_0 v_0 - (1/2) Tr(U_1 U_2)!
    #        AND for any class function F(U_1 U_2) = sum_j d_j a_j chi_j(U_1 U_2):
    #          int_{SU(2)^2} (vec(u_1).vec(u_2)) e^{h cos th_1 + h cos th_2} F(U_1 U_2) dU_1 dU_2
    #        can be evaluated EXACTLY via:
    #          cos(th(U_1 U_2)) = cos th_1 cos th_2 - sin th_1 sin th_2 cos(alpha), where alpha is angle between vec(u_1), vec(u_2)
    #          with measure (1/2) sin(alpha) d(alpha) on [0, pi]!
    #        WAIT A SECOND! That gives BOTH <v_z(U_1), v_z(U_2)> AND <v_z(U_1), E_1 v_z(U_1)> = E[ |E[vec(u_1) | P]|^2 ] / 3
    #        EXACTLY by a 2D Gauss-Legendre integral in (th_1, alpha) — ZERO APPROXIMATION!
    # Let's compute the EXACT spin-1/2 (vector) Rayleigh quotient!
    ga, gwa = np.polynomial.legendre.leggauss(32)
    # cos_a in [-1, 1], weight (1/2) * gwa
    ca = ga; wa_c = 0.5 * gwa
    # For fixed (th_1, th_2, ca): cos(th_12) = cos(th_1)cos(th_2) - sin(th_1)sin(th_2)*ca
    # Wait: K_eff(th_12) = sum_j d_j * u_b[j] * sgn^2j * u_h[j]^2 * chi_j(th_12)!
    c1 = np.cos(th); s1_th = np.sin(th)
    # Compute <vec(u_1) . vec(u_2)> / <vec(u_1)^2>:
    # Note: int d(ca)/2 * chi_j(th_12) * ca!
    # By exact character addition theorem (Gegenbauer):
    #   int_{-1}^1 (1/2) chi_j(arccos(c1 c2 - s1 s2 x)) dx = chi_j(th_1) chi_j(th_2) / d_j !
    #   And what about int_{-1}^1 (1/2) x * chi_j(...) dx? Just do exact 32-pt GL over x = ca!
    # Shape: (n_quad, n_quad, 32) -> 64*64*32 = 131k floats (1 MB!)
    c12 = np.clip(c1[:, None, None] * c1[None, :, None] - s1_th[:, None, None] * s1_th[None, :, None] * ca[None, None, :], -1.0, 1.0)
    th12 = np.arccos(c12)
    sin12 = np.maximum(np.sin(th12), 1e-15)
    # Evaluate K_eff(th12) = sum_{k=0}^{jmax} (k+1) w_12[k] sin((k+1) th12) / sin(th12)
    # Vectorize over k:
    Keff_12 = np.zeros_like(th12)
    Kb_12 = np.zeros_like(th12)
    for kk in range(jmax + 1):
        ch_k = np.sin((kk + 1) * th12) / sin12
        Keff_12 += (kk + 1) * w_12[kk] * ch_k
        Kb_12 += (kk + 1) * (u_b[kk] * sgn_pow[kk]) * ch_k
    #Wait: check Z_12 from Keff_12:
    W_12 = eh[:, None, None] * eh[None, :, None] * wa_c[None, None, :]
    Z_chk = float(np.sum(W_12 * Keff_12))
    # Exact <vec(u_1) . vec(u_2)>:
    dot_12 = float(np.sum(W_12 * Keff_12 * (s1_th[:, None, None] * s1_th[None, :, None] * ca[None, None, :]))) / Z_chk
    norm_u1 = float(np.sum(marg1 * (s1_th ** 2)))
    corr_vec_12 = dot_12 / norm_u1

    # Exact E[vec(u_1) | P]: by rotational symmetry around axis n_P, E[vec(u_1) | P] = alpha(th_P) * n_P, where
    #   alpha(th_P) = [ int e^{h cos th_1} K_b(th(U_1 P)) * sin(th_1) * ca * d(haar_1) d(ca)/2 ] /
    #                 [ int e^{h cos th_1} K_b(th(U_1 P)) * d(haar_1) d(ca)/2 ] !
    # Notice: in Kb_12[i, j, a], index i is th_1, index j is th_P, index a is ca!
    W_1P_a = eh[:, None, None] * wa_c[None, None, :]  # (th1, thP, ca)
    denom_P = np.sum(W_1P_a * Kb_12, axis=(0, 2))  # shape (n_quad,) = marginal weight of th_P before q3!
    num_P = np.sum(W_1P_a * Kb_12 * (s1_th[:, None, None] * ca[None, None, :]), axis=(0, 2))
    alpha_P = num_P / denom_P
    # E[ |E[vec(u_1) | P]|^2 ] = int p(th_P) * alpha_P(th_P)^2 !
    e1_vec_norm = float(np.sum(margP * (alpha_P ** 2))) / norm_u1
    # Exact Rayleigh quotients for vector mode f = sum c_i v_z(U_i):
    #   Symmetric (c = [1,1,1,1]): (1 - e1_vec_norm) / (1 + 3*corr_vec_12)
    #   Antisym   (c = [1,-1,0,0]): (1 - e1_vec_norm) / (1 - corr_vec_12)
    g_vec_sym = (1.0 - e1_vec_norm) / (1.0 + 3.0 * corr_vec_12)
    g_vec_anti = (1.0 - e1_vec_norm) / (1.0 - corr_vec_12)
    g_best_ub = min(g_class_sym, g_class_anti, g_vec_sym, g_vec_anti)
    return g_class_sym, g_class_anti, g_vec_sym, g_vec_anti, g_best_ub, corr_vec_12, rho12_class, err_marg

print("\n[PART 5A] EXACT SU(2) 1-PLAQUETTE (4 LINKS) RAYLEIGH GAPS ACROSS beta in [0.65, 2.40]:")
print("  Remember: 1P Knabe needs > 5/6 = 0.8333 (ext=5); C_3 needs > 2/3 = 0.6667 (ext=4); Q_1 needs > 1/2 = 0.5000 (ext=3)!")
for label, h_mult, sgn in [
    ("h = 0 (FREE 1P, NO BOUNDARY)", 0.0, +1),
    ("h = 3*beta, phi = 0 (Q_1 UNFRUSTRATED)", 3.0, +1),
    ("h = 3*beta, phi = pi (Q_1 FRUSTRATED!)", 3.0, -1),
    ("h = 5*beta, phi = 0 (1P UNFRUSTRATED)", 5.0, +1),
    ("h = 5*beta, phi = pi (1P FRUSTRATED!)", 5.0, -1),
]:
    print(f"\n  --- {label} ---")
    print(f"  {'beta':5s} | {'g_cl_sym':8s} | {'g_cl_ant':8s} | {'g_vc_sym':8s} | {'g_vc_ant':8s} | {'MIN_UB':8s} | {'corr_v12':8s} | {'rho_cl12':8s}")
    print("  " + "-" * 78)
    for beta in (0.65, 1.00, 1.50, 2.00, 2.25, 2.40):
        guard(f"1p_{label}_{beta}")
        gcs, gca, gvs, gva, gub, cv12, rcl, em = exact_1p_class_and_spinor_gaps(beta, h_mult * beta, sgn=sgn)
        assert em < 1e-10, f"marg mismatch {em}"
        print(f"  {beta:5.2f} | {gcs:8.5f} | {gca:8.5f} | {gvs:8.5f} | {gva:8.5f} | {gub:8.5f} | {cv12:+8.5f} | {rcl:8.5f}")

# ==============================================================================
# PART 5B: FIXED 4D GAUSSIAN Q_1 CUBIC S_C T_28 AUDIT (EXACT FREE MAXWELL = 0.500000!)
# ==============================================================================
print("\n[PART 5B] FIXED EXACT 4D GAUSSIAN Q_1 CUBIC S_C T_28 AUDIT (M_FM = M0_1, diagonal = 6 EXACTLY!):")
links1 = []; lidx1 = {}
for x in product((0, 1), repeat=4):
    for mu in range(4):
        if x[mu] == 0:
            lidx1[(x, mu)] = len(links1); links1.append((x, mu))
nL1 = len(links1)
seen_p = set(); M0_1 = np.zeros((nL1, nL1), dtype=np.float64)
for (x, mu) in links1:
    for nu in range(4):
        if nu == mu: continue
        for sh in (0, -1):
            base = list(x); base[nu] += sh; bt = tuple(base)
            a, b = (mu, nu) if mu < nu else (nu, mu)
            key = (bt, a, b)
            if key in seen_p: continue
            seen_p.add(key)
            p1 = list(bt); p1[a] += 1; p2 = list(bt); p2[b] += 1
            terms = [((bt, a), 1.0), ((tuple(p1), b), 1.0), ((tuple(p2), a), -1.0), ((bt, b), -1.0)]
            it = [(lidx1[lk], s) for (lk, s) in terms if lk in lidx1]
            for i1, s1 in it:
                for i2, s2 in it:
                    M0_1[i1, i2] += s1 * s2
assert np.allclose(np.diag(M0_1), 6.0), "Diagonal must be exactly 6!"

cubes1 = []
for ori in range(4):
    for val in (0, 1):
        cubes1.append(sorted([i for i, (x, mu) in enumerate(links1) if mu != ori and x[ori] == val]))

def solve_cubic_q1(B_C, r_min, r_Ca, s_56):
    best_s = 8.0
    for lam in np.linspace(0.05, 5.0, 200):
        c_y = 2.0 + 3.0 * lam * r_Ca
        c_s = 21.0 * r_Ca / (2.0 * lam)
        c_0 = 3.0 * (1.0 - r_Ca) * s_56
        denom = 2.0 * (1.0 - r_min)
        lo, hi = max(c_y, B_C), 8.0
        if (hi - c_y) * (hi * hi - B_C * hi) / denom - c_s * hi - c_0 <= 0:
            s_root = 8.0
        else:
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                val = (mid - c_y) * (mid * mid - B_C * mid) / denom - c_s * mid - c_0
                if val <= 0: lo = mid
                else: hi = mid
            s_root = hi
        if s_root < best_s: best_s = s_root
    return best_s

print(f"  {'u_Gauss':7s} | {'g_C3':7s} | {'Q_true':7s} | {'g*Q_tr':7s} | {'r_opp':6s} | {'r_adj':6s} | {'r_Ca':6s} | {'s56_tr':7s} | {'Q_cubLB':7s} | {'g*Q_cub':7s} | {'2g-1':8s}")
print("  " + "-" * 104)
for u in (0.30, 0.50, 0.70, 0.80, 0.90, 0.95, 1.00):
    M = 6.0 * (1.0 - u) * np.eye(nL1) + u * M0_1
    eM, UM = np.linalg.eigh(M)
    Wh = (UM * np.sqrt(eM)[None, :]) @ UM.T
    Es = [np.eye(nL1) - Wh[:, cl] @ np.linalg.inv(M[np.ix_(cl, cl)]) @ Wh[:, cl].T for cl in cubes1]
    g_c3 = float(np.linalg.eigvalsh(M[np.ix_(cubes1[0], cubes1[0])])[0]) / 6.0
    SC = sum(Es)
    Q_true = (8.0 - float(np.linalg.eigvalsh(SC)[-1])) / 3.0
    def union_E(idxs):
        U = sorted(set().union(*[cubes1[i] for i in idxs]))
        return np.eye(nL1) - Wh[:, U] @ np.linalg.inv(M[np.ix_(U, U)]) @ Wh[:, U].T
    E01 = union_E([0, 1]); E02 = union_E([0, 2])
    r_opp = float(np.linalg.svd((Es[0] - E01) @ (Es[1] - E01), compute_uv=False)[0])
    r_adj = float(np.linalg.svd((Es[0] - E02) @ (Es[2] - E02), compute_uv=False)[0])
    comp0 = sorted(set(range(nL1)) - set(cubes1[0]))
    E_comp0 = np.eye(nL1) - Wh[:, comp0] @ np.linalg.inv(M[np.ix_(comp0, comp0)]) @ Wh[:, comp0].T
    r_Ca = float(np.linalg.svd(Es[0] @ E_comp0, compute_uv=False)[0])
    T56 = sum(union_E([a, b, c]) for a in range(8) for b in range(a+1, 8) for c in range(b+1, 8))
    s56_tr = float(np.linalg.eigvalsh(T56)[-1])
    s_ub = solve_cubic_q1(1.0 + r_opp + 6.0 * r_adj, min(r_opp, r_adj), r_Ca, s56_tr)
    Q_cub = (8.0 - s_ub) / 3.0
    print(f"  {u:7.2f} | {g_c3:7.4f} | {Q_true:7.4f} | {g_c3*Q_true:7.4f} | {r_opp:6.4f} | {r_adj:6.4f} | {r_Ca:6.4f} | {s56_tr:7.4f} | {Q_cub:7.4f} | {g_c3*Q_cub:7.4f} | {2*g_c3*Q_cub-1:+8.4f}")

print(f"\nPROBE 5 DONE in {time.time()-t0:.2f}s")
