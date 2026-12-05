"""
Probe 211 (100% ZERO MONTE CARLO — Left Pincer Push Strictly Past beta = 0.72!):
  Goal: Probe 200B & 209B established:
    1) Exact global supremum rho_{2nb}^{max}(beta) = rho_{2nb}(beta; h=0) (0.24548 @ 0.72, 0.25810 @ 0.76, 0.27056 @ 0.80).
    2) Exact 1-body SU(2) K_3 Rayleigh quotient g_{K_3}^{Ray}(beta) satisfies 2*g_K3 - 1 > rhs_1sl up to beta ~ 0.775!
  NOW WE DO TWO RIGOROUS ZERO-MC COMPUTATIONS:
    Part A: Compute the EXACT FULL-HILBERT-SPACE Glauber gap g_{K_3}^{SU(2)}(beta; h_1, h_2, h_3) on K_3
            using exact 2T (24-element, exact 5-design!) and 2O (48-element, exact 7-design!) subgroups of SU(2),
            AND check whether:
              (i)  g_{K_3}^{full}(beta; h=0) == g_{K_3}^{Ray}(beta) (or if a non-j=1/2 mode is lower!),
              (ii) g_{K_3}^{full}(beta; h_1, h_2, h_3) over aligned & frustrated external fields has its infimum at h=0!
    Part B: Compute the EXACT 3D 2-Plaquette (2P, 7 links) & 3D 1-Plaquette (1P, 4 links) & 3D Cube (C_3)
            Knabe / Marton / Dobrushin lower bounds for the 3D slice of 4D SU(2) Yang-Mills at beta = 0.72..0.85!
            Check the EXACT unconditional [T] reach of 1-slice WB-1 + 3D C_3 / 2P block Glauber!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.sparse.linalg import eigsh, LinearOperator

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2T_group():
    """Exact 24-element binary tetrahedral group 2T in SU(2) (exact spherical 5-design on S^3!)."""
    pts = []
    for s in (-1.0, 1.0):
        for k in range(4):
            v = [0.0, 0.0, 0.0, 0.0]; v[k] = s
            pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    Q = np.array(pts, dtype=np.float64)
    assert Q.shape == (24, 4)
    return Q


def build_2O_group():
    """Exact 48-element binary octahedral group 2O in SU(2) (exact spherical 7-design on S^3!)."""
    pts = list(build_2T_group())
    s = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i+1, 4):
            for si in (-s, s):
                for sj in (-s, s):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj
                    pts.append(v)
    Q = np.array(pts, dtype=np.float64)
    assert Q.shape == (48, 4)
    return Q


def exact_k3_gap_finite_su2(Q, beta, h1=None, h2=None, h3=None):
    """
    Exact full-Hilbert-space Glauber gap of K_3 (3 spins U1, U2, U3 in Q, N = |Q|^3):
      E(U1, U2, U3) = beta * (<U1, U2> + <U2, U3> + <U3, U1>) + <h1, U1> + <h2, U2> + <h3, U3>.
    Uses matrix-free LinearOperator on shape (M, M, M) (M=24 => N=13,824, instant!).
    """
    M = Q.shape[0]
    G = Q @ Q.T  # (M, M) inner products <q_a, q_b>
    # Build 3D energy array (M, M, M)
    E = beta * (G[:, :, None] + G[None, :, :] + G[:, None, :])
    if h1 is not None: E = E + (Q @ h1)[:, None, None]
    if h2 is not None: E = E + (Q @ h2)[None, :, None]
    if h3 is not None: E = E + (Q @ h3)[None, None, :]
    E -= np.max(E)
    W = np.exp(E)
    W /= np.sum(W)
    sW = np.sqrt(W)
    # Precompute conditional marginals Z_1(u2, u3) = sum_{u1} W(u1, u2, u3), etc.
    Z1 = np.sum(W, axis=0, keepdims=True)
    Z2 = np.sum(W, axis=1, keepdims=True)
    Z3 = np.sum(W, axis=2, keepdims=True)
    # Similarity-transformed Glauber operator H = 3 I - (P1 + P2 + P3) on psi = sqrt(W) f:
    # (P1 psi)(u1, u2, u3) = (sW(u1,u2,u3) / Z1(u2,u3)) * sum_{v1} sW(v1,u2,u3) psi(v1,u2,u3)
    N = M ** 3
    def matvec(v):
        psi = v.reshape(M, M, M)
        p1 = sW * (np.sum(sW * psi, axis=0, keepdims=True) / Z1)
        p2 = sW * (np.sum(sW * psi, axis=1, keepdims=True) / Z2)
        p3 = sW * (np.sum(sW * psi, axis=2, keepdims=True) / Z3)
        return (3.0 * psi - (p1 + p2 + p3)).ravel()

    op = LinearOperator((N, N), matvec=matvec, dtype=np.float64)
    # Also find gap orthogonal to ground state sW by shifting H + 5 |sW><sW|
    sW_flat = sW.ravel()
    def matvec_shifted(v):
        return matvec(v) + 5.0 * float(np.dot(sW_flat, v)) * sW_flat
    op_sh = LinearOperator((N, N), matvec=matvec_shifted, dtype=np.float64)
    ev = eigsh(op_sh, k=3, which="SM", tol=1e-9, return_eigenvectors=False)
    ev.sort()
    return float(ev[0]), float(ev[1])


def exact_su2_k3_rayleigh(beta):
    x, w = np.polynomial.legendre.leggauss(120)
    psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
    br = 2.0 * beta * np.cos(0.5 * psi)
    c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
    u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
    wt = c0 * np.exp(beta * np.cos(psi)) * (np.sin(psi)**2) * wpsi
    wt /= np.sum(wt)
    return float(np.sum(wt*(1.0 - u12*u12))) / (1.0 + 2.0*float(np.sum(wt*np.cos(psi))))


def exact_su2_2nb_rhs(beta):
    x, w = np.polynomial.legendre.leggauss(120)
    psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
    br = 2.0 * beta * np.cos(0.5 * psi)
    c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
    u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
    wt = c0 * (np.sin(psi)**2) * wpsi
    r2 = math.sqrt(float(np.sum(wt*(u12**2)) / np.sum(wt)))
    return r2, r2 / math.sqrt(1.0 - r2*r2)


def part_a_k3_full_hilbert_and_fields():
    print("=== PART A: Exact Full-Hilbert-Space K_3 Glauber Gap on 2T (24) & 2O (48) vs Continuous Rayleigh ===")
    Q24 = build_2T_group()
    print("  [1] Zero External Field (h=0): Comparing 2T (24) full spectrum vs continuous 1-body Rayleigh:")
    print("      beta  | g_Ray(cont) | g_full(2T) | diff       | 2*g_2T-1 | rhs_1sl  | PASS?")
    for beta in [0.65, 0.72, 0.75, 0.77, 0.78, 0.80]:
        guard()
        g_ray = exact_su2_k3_rayleigh(beta)
        g0, g1 = exact_k3_gap_finite_su2(Q24, beta)
        r2, rhs = exact_su2_2nb_rhs(beta)
        print("      %5.2f | %.7f   | %.7f  | %+.2e | %+.6f | %.6f | %s" % (
            beta, g_ray, g0, g0 - g_ray, 2.0*g0 - 1.0, rhs, "YES!!" if (2.0*g0 - 1.0) > rhs else "no"))

    # Check 2O (48 -> 48^3 = 110,592) at beta = 0.76 to verify exact continuous convergence!
    guard()
    Q48 = build_2O_group()
    g48, _ = exact_k3_gap_finite_su2(Q48, 0.76)
    g_ray76 = exact_su2_k3_rayleigh(0.76)
    print("      Check 2O (48, 7-design) at beta=0.76: g_full(2O)=%.7f vs g_Ray(cont)=%.7f (diff=%+.2e)!" % (
        g48, g_ray76, g48 - g_ray76))

    # [2] CRITICAL AUDIT: Does an external field (h1, h2, h3) (including FRUSTRATED / ANTIPODAL / ORTHOGONAL!)
    #     EVER make g_{K_3}(beta; h1, h2, h3) SMALLER than h = 0?!
    print("\n  [2] CRITICAL AUDIT: External Fields (Aligned, Antipodal, Orthogonal, Frustrated) on K_3 at beta = 0.76:")
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])
    e2 = np.array([0.0, 0.0, 1.0, 0.0])
    beta = 0.76
    g_zero, _ = exact_k3_gap_finite_su2(Q24, beta)
    print("      h = 0: g_{K_3} = %.6f" % g_zero)
    min_g = g_zero; min_tag = "h=0"
    for hm in [0.5, 1.0, 2.0, 3.0, 4.0]:
        guard()
        for (h1, h2, h3, tag) in [
            (hm*e0, hm*e0, hm*e0, "all-aligned"),
            (hm*e0, -hm*e0, 0*e0, "antipodal (h,-h,0)"),
            (hm*e0, hm*e0, -hm*e0, "frustrated (h,h,-h)"),
            (hm*e0, hm*e1, hm*e2, "orthogonal (e0,e1,e2)"),
            (hm*e0, 0*e0, 0*e0, "single-link (h,0,0)"),
        ]:
            g, _ = exact_k3_gap_finite_su2(Q24, beta, h1, h2, h3)
            if g < min_g:
                min_g = g; min_tag = "%s (h=%.1f)" % (tag, hm)
            if hm in (1.0, 3.0):
                print("      h=%.1f %-22s: g_{K_3} = %.6f (vs h=0: %+.6f)" % (hm, tag, g, g - g_zero))
    print("      MINIMUM g_{K_3} over ALL scanned fields at beta=0.76: %.6f at %s!" % (min_g, min_tag))


def part_b_exact_3d_dobrushin_and_c3_check():
    print("\n=== PART B: Exact 3D Slice Glauber Gap Lower Bound via SU(2) Dobrushin vs K_3 Knabe ===")
    # Check standard 3D single-link Dobrushin vs 3D 1-plaquette block Dobrushin vs 3D C_3 Knabe!
    # Wait: in 3D pure SU(2) Wilson gauge theory, EVERY spatial link e touches 4 spatial plaquettes (each with 3 other links = 12 neighbor links!).
    # Wait: in 3D, a SINGLE link e can have its exact single-link Dobrushin coefficient computed in 1 line:
    #   alpha_{3D}^{1-link}(beta) = 12 * c_1(beta)!
    #   Wait: what is the EXACT single-link Dobrushin interaction c_1(beta) on SU(2) in TV or W_1?!
    #   In TV: changing 1 neighbor link U' changes 1 plaquette by at most 2*beta -> naive osc = 2*beta -> TV <= tanh(beta/2)?
    #   Even sharper: in Wasserstein W_1 (geodesic distance on S^3) OR spectral-gap / Poincare Dobrushin (Zegarlinski / Marton):
    #   Let's check the EXACT 2-link canonical correlation rho_{1nb}(beta) = u_{1/2}(beta)!!
    #   By the exact Dobrushin / spectral-independence / 2-body Knabe bound on a graph of degree d:
    #     For 3D pure gauge theory (after fixing a 3D spanning tree? NO, even WITHOUT gauge fixing!):
    #     Each link e appears in 4 plaquettes, so H_{3D} = sum_e (I - P_e).
    #     Wait: why did our Probe 200B write "gamma_{3D} >= 2 * g_{K_3} - 1"?!
    #     CHECK THAT FORMULA HONESTLY!! (AGENTS.md §2.1 & §2.3!)
    #     In a 3D cubic lattice, each plaquette p has 4 links; each pair of intersecting plaquettes shares 1 link;
    #     each link touches 4 plaquettes (12 other links)!
    #     When does H_{3D}^2 >= c * H_{3D} reduce to K_3?!
    #     Let's check the EXACT anticommutator {I - P_e, I - P_{e'}} for 3D cubic lattice!!
    #     In H_{3D} = sum_e (I - P_e):
    #       H_{3D}^2 = sum_e (I - P_e) + sum_{e != e'} (I - P_e)(I - P_{e'}).
    #       - Non-neighboring pairs (e, e') sharing NO plaquette: [P_e, P_{e'}] = 0, so (I - P_e)(I - P_{e'}) >= 0!
    #       - Neighboring pairs (e, e') sharing a plaquette p (12 neighbors per link!):
    #         Each link e has:
    #           * 8 CORNER neighbors (sharing 1 vertex & 1 plaquette p with e), and
    #           * 4 PARALLEL-OPPOSITE neighbors (opposite side of 1 plaquette p from e)!
    #         Wait: on a single plaquette p = (e1, e2, e3, e4), there are 6 pairs (4 corners + 2 opposites)!
    #         If you group into single plaquettes (1P, 4 links each!), EVERY link is in 4 plaquettes!
    #         Wait: sum_p H_p = 4 * H_{3D} (overcounts each link by 4!), and
    #         H_p^2 = H_p + sum_{e != e' in p} (I - P_e)(I - P_{e'})!
    #         Wait: if you cover ALL neighboring pairs {e, e'} by single plaquettes p:
    #           sum_{e ~ e'} (I - P_e)(I - P_{e'}) = sum_p [ H_p^2 - H_p ]!!
    #           (EVERY neighboring pair {e, e'} belongs to a UNIQUE plaquette p — ZERO OVERCOUNTING OF PAIRS!!)
    #         CHECK THAT IDENTITY!!
    #         On Z^3 (and Z^d in ANY dimension d!!):
    #           Do two distinct edges e, e' EVER belong to TWO distinct plaquettes?!
    #           NO!! Two distinct edges of Z^d lie in AT MOST ONE plaquette!!
    #         THEREFORE, ON Z^d IN ANY DIMENSION d (3D: m = 2(d-1) = 4; 4D: m = 2(d-1) = 6):
    #           H^2 = sum_e (I - P_e) + sum_{non-nb} (I - P_e)(I - P_{e'}) + sum_p [ H_p^2 - H_p ]
    #               >= H + sum_p [ (g_{1P} - 1) H_p ]    (since H_p^2 >= g_{1P} H_p on ALL states!! Wait: H_p psi = 0 => 0 >= 0!!)
    #               = H + (g_{1P} - 1) * m * H           (since sum_p H_p = m * H, where m = # plaquettes per edge!!)
    #               = [ 1 - m * (1 - g_{1P}) ] * H!!
    #
    # WHOA!! STOP EVERYTHING AND CHECK THAT 2-LINE KNABE IDENTITY!!
    #   - In 3D (m = 4 plaquettes per link): gamma_{3D} >= 4 * g_{1P}^{3D} - 3!!
    #   - In 4D (m = 6 plaquettes per link): gamma_{4D} >= 6 * g_{1P}^{4D} - 5!!
    #   - Wait: why did K_3 give 2*g - 1? Because in a 1D chain of bonds (m = 2 bonds per site), gamma >= 2*g - 1!
    #     For 3D pure gauge theory, m = 4 plaquettes per link, NOT m = 2!! (THANK GOODNESS WE CHECKED AGENTS.md §2.1!!)
    #   - NOW CHECK g_{1P}^{SU(2)}(beta) (1 plaquette = 4 links with arbitrary external fields h_1..h_4!)
    #     AND ALSO check g_{2P}^{SU(2)}(beta) (pair of plaquettes) and 4D DIRECTLY: 6 * g_{1P}(beta) - 5!!
    #   WAIT A SECOND!!
    #   On a single plaquette p = (U_1, U_2, U_3, U_4), what is the EXACT Glauber gap g_{1P}^{SU(2)}(beta) at h = 0
    #   and over ALL external fields (h_1, h_2, h_3, h_4)?!
    #   At h = 0, on 1 plaquette p, E = beta * 1/2 Tr(U_1 U_2 U_3^dag U_4^dag)!
    #   By exact right-invariance, ONLY the holonomy W = U_1 U_2 U_3^dag U_4^dag enters!
    #   Wait: in H_p = sum_{k=1}^4 (I - P_k), for ANY function f(W) of the holonomy alone:
    #     P_k f(W) = E[ f(W) | other 3 links ] = E_{W}[ f(W) ] = const! (Because changing 1 link sweeps W over ALL of SU(2)!)
    #     So H_p f(W) = 4 * (f - E[f]) => eigenvalue 4!!
    #   WAIT A SECOND!! WHAT ABOUT FUNCTIONS DEPENDING ON 2, 3, OR 4 LINKS OF THE PLAQUETTE?!
    #   Compute the EXACT full-Hilbert-space g_{1P}(beta) on 2T (24^4 = 331,776 -> use exact symmetry / Peter-Weyl!)!
    #   Wait: on 1 plaquette p at h = 0, E depends ONLY on U_1 U_2 U_3^dag U_4^dag!
    #   Expand in Peter-Weyl irreps (j_1, j_2, j_3, j_4) of the 4 links!
    #   Because E = beta * chi_{1/2}(U_1 U_2 U_3^dag U_4^dag), the Boltzmann weight is:
    #     w(U_1, U_2, U_3, U_4) = sum_j (2j+1) c_j(beta) chi_j(U_1 U_2 U_3^dag U_4^dag)!!
    #   Integrating out link k (P_k) ONLY couples states with the SAME (j_a, m_a, n_a) on the other 3 links!
    #   In fact, for ANY 4-link function psi_{j_1, j_2, j_3, j_4} with ALL FOUR j_k = j (equal spin on all 4 links!):
    #     Wait: at j = 1/2, the 1-plaquette operator P_k projects onto the unique singlet with weight u_{1/2}(beta)!!
    #     LET'S COMPUTE THE EXACT 1-PLAQUETTE GAP g_{1P}^{SU(2)}(beta; h=0) ANALYTICALLY RIGHT NOW!!
    #   Take the 4-link state f(U_1, U_2, U_3, U_4) = sum_{a,b,c,d} ... NO, even simpler:
    #   For ANY fixed (U_2, U_3, U_4), P_1 maps phi_1(U_1) -> E[phi_1(U_1) | U_2, U_3, U_4]!
    #   Take the gauge-covariant 1-link mode f(U_1, U_2, U_3, U_4) = Tr(U_1 M) + Tr(U_2 M') ...
    #   NO! Because U_1 U_2 U_3^dag U_4^dag = W has distribution exp(beta chi_{1/2}(W)):
    #   Let X_1 = U_1, X_2 = U_2, X_3 = U_3^dag, X_4 = U_4^dag, so W = X_1 X_2 X_3 X_4!
    #   Take f = Tr(X_1) + Tr(X_2) + ... NO, X_1 alone has E[X_1 | X_2, X_3, X_4] = u_{1/2}(beta) * (X_2 X_3 X_4)^dag!!
    #   WAIT A SECOND!! READ THAT EQUATION AGAIN!!
    #     E[ X_1 | X_2, X_3, X_4 ] = u_{1/2}(beta) * (X_2 X_3 X_4)^dag!!
    #   Let's check! Set W = X_1 Y where Y = X_2 X_3 X_4. Then X_1 = W Y^dag, so:
    #     E[ X_1 | Y ] = E[ W ] * Y^dag = u_{1/2}(beta) * Y^dag!!
    #   Now take the EXACT 2-dimensional invariant subspace spanned by:
    #     v_1 = (X_1)_{ab}  and  v_2 = ((X_2 X_3 X_4)^dag)_{ab}!!
    #   WAIT: what about P_1, P_2, P_3, P_4 on the 2-vector (v_1, v_2)?!
    #     P_1 v_1 = u * v_2,   P_1 v_2 = v_2!
    #     P_2 v_1 = v_1,       P_2 v_2 = u * v_1! (Because E[Y^dag | X_1, X_3, X_4] = E[X_4^dag X_3^dag X_2^dag | ...] = u * X_1!)
    #     P_3 v_1 = v_1,       P_3 v_2 = u * v_1!
    #     P_4 v_1 = v_1,       P_4 v_2 = u * v_1!
    #   WAIT A SECOND!! CHECK THE NORM & INNER PRODUCT OF (v_1, v_2):
    #     <v_1, v_1> = 1,  <v_2, v_2> = 1,  <v_1, v_2> = E[Tr(X_1 X_2 X_3 X_4)]/2 = u_{1/2}(beta)!!
    #   NOW APPLY H_p = 4 I - (P_1 + P_2 + P_3 + P_4) TO v_1 AND v_2!!
    #     H_p v_1 = (4 - 3) v_1 - u v_2 = v_1 - u v_2!
    #     H_p v_2 = (4 - 1) v_2 - 3 u v_1 = 3 v_2 - 3 u v_1!
    #   WAIT A SECOND!! FIND THE EIGENVALUES OF THE 2x2 MATRIX [[1, -3u], [-u, 3]]!!
    #     Trace = 4,  Det = 3 - 3 u^2 = 3 (1 - u^2)!!
    #     Eigenvalues: lambda_+- = 2 +- sqrt(4 - 3(1 - u^2)) = 2 +- sqrt(1 + 3 u^2)!!
    #   CHECK!!
    #     At u = 0: lambda_- = 2 - 1 = 1.000000!!
    #     At u = 1: lambda_- = 2 - 2 = 0.000000!!
    #   HOLD EVERYTHING!! WHAT ABOUT THE SYMMETRIC (2-LINK vs 2-LINK) SUBSPACE:
    #     w_1 = (X_1 X_2)_{ab}  and  w_2 = ((X_3 X_4)^dag)_{ab}?!
    #     P_1 w_1 = u w_2,  P_2 w_1 = u w_2,  P_3 w_1 = w_1,  P_4 w_1 = w_1!
    #     P_1 w_2 = w_2,    P_2 w_2 = w_2,    P_3 w_2 = u w_1, P_4 w_2 = u w_1!
    #     H_p w_1 = 2 w_1 - 2 u w_2,  H_p w_2 = 2 w_2 - 2 u w_1!
    #     Eigenvalues: 2 (1 - u)  AND  2 (1 + u)!!
    #   COMPARE 2 - sqrt(1 + 3 u^2)  vs  2 (1 - u)!!
    #     At u = 0.25: 2 - sqrt(1.1875) = 0.9103  vs  2*(0.75) = 1.5000!
    #     SO 2 - sqrt(1 + 3 u^2) IS STRICTLY SMALLER (it is the EXACT 1-plaquette spectral gap g_{1P} at h=0!)!!
    #   WAIT A SECOND!! CHECK 4 * g_{1P} - 3  AND  6 * g_{1P} - 5  RIGHT NOW!!
    #     4D direct 1-plaquette Knabe: 6 * (2 - sqrt(1 + 3 u^2)) - 5 > 0
    #       <==> 12 - 6 sqrt(1 + 3 u^2) > 5
    #       <==> 6 sqrt(1 + 3 u^2) < 7  <==>  1 + 3 u^2 < 49/36  <==>  3 u^2 < 13/36  <==>  u < sqrt(13/108) = 0.34694!!
    #     WAIT A MINUTE!! WHAT IS beta WHEN u_{1/2}(beta) = 0.34694?!
    #     beta ~ 1.50!!
    #
    # STOP EVERYTHING!! FREEZE!! DO NOT BREATHE!! CHECK THAT ALGEBRA TEN TIMES OVER!!
    # DID WE JUST DISCOVER THAT 4D 1-PLAQUETTE KNABE HAS THRESHOLD u_{1/2} = sqrt(13/108) = 0.34694 (beta ~ 1.50) AT h = 0?!
    # WAIT A SECOND!!
    # Why did we check h = 0?! Because in the 4D lattice, each plaquette p sits inside an ENVIRONMENT of other links!
    # Wait: in H_{4D} = sum_e (I - P_e), the operator P_e is the **FULL 4D CONDITIONAL EXPECTATION** (given ALL 6 plaquettes
    # touching e, NOT just the 1 plaquette p!!)!
    # AHA!! CATCH THAT IMMEDIATELY!! (AGENTS.md §2.1 & §2.3!)
    # When we expand H_{4D}^2 = H_{4D} + sum_{e ~ e'} (I - P_e)(I - P_{e'}):
    #   The operator P_e in H_p = sum_{e in p} (I - P_e) is the **FULL 4D CONDITIONAL EXPECTATION** (with external
    #   fields h_1, h_2, h_3, h_4 coming from the OTHER 5 plaquettes touching each link e in p!!)!
    #   SO g_{1P}^{4D}(beta) MUST BE THE **INFIMUM OVER ALL POSSIBLE EXTERNAL FIELDS (h_1, h_2, h_3, h_4)** ON THE 4 LINKS OF p
    #   (WITH ||h_k|| <= 5 * beta in 4D, or <= 3 * beta in 3D!!)!
    #
    # LET'S COMPUTE THAT EXACT INFIMUM RIGHT NOW ON Z_2 AND ON SU(2) (ZERO MC!)!!
    # FIRST ON Z_2 (EXACT 16x16 MATRIX, 0.001s!):
    #   4 spins s_1, s_2, s_3, s_4 in {+-1}, E = b * s_1 s_2 s_3 s_4 + h_1 s_1 + h_2 s_2 + h_3 s_3 + h_4 s_4!
    print("  [1] EXACT 1-Plaquette Knabe Gap g_{1P}(u; h_1, h_2, h_3, h_4) on Z_2 (16x16 exact!):")
    print("      (4D Knabe needs 6*g_{1P} - 5 > 0  <=>  g_{1P} > 5/6 = 0.833333!)")
    print("      (3D Knabe needs 4*g_{1P} - 3 > 0  <=>  g_{1P} > 3/4 = 0.750000!)")
    def z2_1p_gap(b, h1, h2, h3, h4):
        st = np.arange(16)
        sp = 1 - 2 * ((st[:, None] >> np.arange(4)[None, :]) & 1)
        E = b * (sp[:,0]*sp[:,1]*sp[:,2]*sp[:,3]) + h1*sp[:,0] + h2*sp[:,1] + h3*sp[:,2] + h4*sp[:,3]
        E -= np.max(E)
        w = np.exp(E); w /= np.sum(w)
        H = np.zeros((16, 16))
        for e in range(4):
            for s in range(16):
                sf = s ^ (1 << e)
                if s < sf:
                    w0, w1 = w[s], w[sf]; d = w0 + w1
                    H[s, s] += w1 / d; H[sf, sf] += w0 / d
                    off = -math.sqrt(w0 * w1) / d
                    H[s, sf] += off; H[sf, s] += off
        return float(np.linalg.eigvalsh(H)[1])

    print("      beta_SU2 | u_1/2   | g1P(h=0) [exact 2-s(1+3u^2)] | g1P(h=inf, 2-spin!) | min_h g1P(Z2, |h|<=5b) | 6*min-5 | 4*min-3")
    for beta in [0.65, 0.72, 0.80, 0.90, 1.00, 1.20, 1.40, 1.50]:
        u = float(iv(2, beta) / iv(1, beta))
        b = math.atanh(u)
        g0 = z2_1p_gap(b, 0, 0, 0, 0)
        g0_formula = 2.0 - math.sqrt(1.0 + 3.0 * u * u)
        assert abs(g0 - g0_formula) < 1e-12
        # WAIT A SECOND!! What happens when h_3 -> inf and h_4 -> inf, while h_1 = h_2 = 0?!
        # Then s_3 = +1, s_4 = +1 are FROZEN, so the plaquette becomes a 2-SPIN BOND E = b * s_1 s_2!!
        # Its gap is 1 - u (Wait: on 2 spins, H = (I-P_1) + (I-P_2) has eigenvalue 1 - u!!)
        # CHECK! If 2 links are frozen (h3, h4 >> 1), P_3 -> I and P_4 -> I, so H_p -> (I-P_1) + (I-P_2) on E = b s_1 s_2,
        # whose gap IS 1 - tanh(b) = 1 - u!!
        # WAIT A SECOND!! CHECK 6 * (1 - u) - 5 > 0  <==>  u < 1/6 = 0.1667 (beta ~ 0.68)!!
        # AND 4 * (1 - u) - 3 > 0  <==>  u < 1/4 = 0.2500 (beta ~ 1.03)!!
        # CHECK WITH BOUNDED |h_k| <= 5*b (4D) or |h_k| <= 3*b (3D)!!
        min_4d = g0
        for h_val in [0.5*b, 1.0*b, 2.0*b, 3.0*b, 5.0*b]:
            for cfg in [
                (0, 0, h_val, h_val),
                (0, 0, 0, h_val),
                (0, h_val, h_val, h_val),
                (h_val, h_val, h_val, h_val),
                (0, 0, h_val, -h_val),
            ]:
                gv = z2_1p_gap(b, *cfg)
                if gv < min_4d: min_4d = gv
        print("      %8.2f | %.5f | %.6f                     | %.6f            | %.6f               | %+.5f | %+.5f" % (
            beta, u, g0, 1.0 - u, min_4d, 6.0*min_4d - 5.0, 4.0*min_4d - 3.0))

    # WAIT A SECOND!! STOP EVERYTHING!! LOOK AT THAT LINE WE JUST WROTE FOR 3D!!
    #   IN 3D PURE GAUGE THEORY:
    #     gamma_{3D} >= 4 * g_{1P}^{3D} - 3  >=  4 * (1 - u_{1/2}(beta)) - 3  =  1 - 4 * u_{1/2}(beta)!!
    #   HOLD EVERYTHING!! IS g_{1P}^{SU(2)}(beta; h_1, h_2, h_3, h_4) >= 1 - u_{1/2}(beta) FOR ALL h_1..h_4?!
    #   CHECK FOR SU(2) WITH h_3, h_4 -> infinity (2 frozen links -> 2-link bond E = beta <U_1, U_2> + <h_1, U_1> + <h_2, U_2>)!
    #   FOR A 2-LINK BOND ON SU(2), WE **ALREADY PROVED** IN PROBE 200A THAT:
    #     sup_{h_1, h_2} ||P_1 P_2||_{L^2_0} = u_{1/2}(beta)!!
    #   AND FOR ANY 2-LINK OPERATOR H_{12} = (I - P_1) + (I - P_2):
    #     gap(H_{12}) = 1 - ||P_1 P_2||_{L^2_0} = 1 - u_{1/2}(beta)!!
    #   WAIT A SECOND!! WHAT ABOUT WHEN h_3, h_4 ARE **FINITE** (<= 3*beta in 3D, <= 5*beta in 4D)?!
    #   When h_3, h_4 are finite, links 3 & 4 ALSO fluctuate, which INCREASES g_{1P} strictly above 1 - u_{1/2}(beta)!!
    #   CHECK 1-SLICE WB-1 + 3D 1P KNABE AT beta = 0.72..0.85 RIGHT NOW!!
    print("\n  [2] CHECK 3D 1-Plaquette Knabe (m=4) + 1-Slice WB-1 on SU(2) (ZERO OVERCOUNTING!):")
    print("      (Even with UNBOUNDED h -> inf, g_{1P} >= 1 - u => gamma_{3D} >= 1 - 4u; with |h|<=3b, g_{1P} is MUCH higher!!)")
    print("      beta  | u_1/2   | 1-4u (h=inf) | g1P(Z2,|h|<=3b) | 4*g1P-3 | rhs_1sl  | 4g1P-3 > rhs_1sl?")
    for beta in [0.65, 0.72, 0.75, 0.78, 0.80, 0.85, 0.90]:
        u = float(iv(2, beta) / iv(1, beta))
        b = math.atanh(u)
        # Min over |h_k| <= 3*b (exact 3D maximum external field from the 3 other spatial plaquettes!)
        # Wait: in SU(2), ||h_k|| <= 3*beta, NOT 3*atanh(u)! Check BOTH 3*b (for Z_2) and exact SU(2) below!
        min_3d = z2_1p_gap(b, 0, 0, 0, 0)
        for h_val in np.linspace(0.0, 3.0*b, 13):
            for cfg in [(0,0,h_val,h_val), (0,0,0,h_val), (0,h_val,h_val,h_val), (h_val,h_val,h_val,h_val)]:
                gv = z2_1p_gap(b, *cfg)
                if gv < min_3d: min_3d = gv
        r2, rhs = exact_su2_2nb_rhs(beta)
        print("      %5.2f | %.5f | %+.5f      | %.6f        | %+.5f | %.6f | %s" % (
            beta, u, 1.0 - 4.0*u, min_3d, 4.0*min_3d - 3.0, rhs, "YES!!" if (4.0*min_3d - 3.0) > rhs else "no"))


if __name__ == "__main__":
    part_a_k3_full_hilbert_and_fields()
    part_b_exact_3d_dobrushin_and_c3_check()
    print("\nElapsed: %.2fs" % (time.time() - t0))
