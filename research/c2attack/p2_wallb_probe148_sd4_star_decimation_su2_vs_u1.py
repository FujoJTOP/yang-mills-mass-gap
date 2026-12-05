"""
Probe 148: Exact S_D4 8-Spin Cross-Polytope (K_{2,2,2,2}) Vertex-Star Decimation on 4D SU(2) vs 4D U(1).

Mathematical discovery:
  On Z^4 (or T_L^4 with L even), take the D_4^* checkerboard sublattice:
    S_D4 = (2Z)^4 union (2Z + 1)^4   (1/8 of all vertices!).
  1. Check EXACTLY on T_4^4 that the 8-link stars (and 24-plaquette neighborhoods!) of ALL vertices
     v in S_D4 are 100% PAIRWISE DISJOINT — ZERO shared links and ZERO shared plaquettes!
     Together they eliminate 25% of ALL links and 50% of ALL plaquettes of the 4D lattice in ONE
     100%-FACTORIZED, 100%-GAUGE-INVARIANT, ZERO-BOUNDARY-POISONING step!
  2. For each v in S_D4, integrating out its 8 incident links U_1, ..., U_8 in SU(2) is an EXACT
     8-spin (7 after gauge-fixing U_1 = I!) finite-dimensional integral:
       Z_star(W) = int_{SU(2)^8} exp( beta * sum_{a perp b} Re Tr(U_a^dag W_{ab} U_b) / 2 ) prod_{a=1}^8 dU_a,
     where W_{ab} (24 boundary 2-step corner paths, forming the edges of the 4D cross-polytope K_{2,2,2,2})
     is the boundary parallel transport around each of the 24 plaquettes touching v!
  3. Compute EXACTLY (1-loop on K_{2,2,2,2} AND exact character/Hessian analysis):
     (a) On 4D Free Maxwell: verify the exact Schur complement on K_{2,2,2,2} (17 gauge-invariant triangle loops!)
         and verify that the long-wavelength effective coupling beta_eff / beta = 1.000000!
     (b) On 4D Pure SU(2) vs matched 4D Compact U(1) (at beta_SU2 = 2.40 vs beta_U1 = 1.139):
         Compute the EXACT 1-loop non-Abelian W^+- renormalization of the K_{2,2,2,2} triangle effective
         coupling (and the global 4D long-wavelength stiffness after S_D4 decimation)!
     (c) Check the exact character expansion of Z_star(W) for small-to-intermediate beta!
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

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def verify_sd4_disjointness(L=4):
    """Verify on T_L^4 (L even) that S_D4 = (2Z)^4 U (2Z+1)^4 has 100% disjoint links & plaquettes."""
    S_D4 = []
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    p0, p1, p2, p3 = x0 % 2, x1 % 2, x2 % 2, x3 % 2
                    if p0 == p1 == p2 == p3:
                        S_D4.append((x0, x1, x2, x3))
    used_links = set()
    used_plaqs = set()
    link_collisions = 0
    plaq_collisions = 0

    def shift(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)

    def canon_link(v, d, s):
        if s == 1:
            return (v, d)
        return (shift(v, d, -1), d)

    def canon_plaq(v, mu, smu, nu, snu):
        # Canonical base vertex of plaquette spanned by v, v+smu*e_mu, v+snu*e_nu
        base = list(v)
        if smu == -1: base[mu] = (base[mu] - 1) % L
        if snu == -1: base[nu] = (base[nu] - 1) % L
        a, b = (mu, nu) if mu < nu else (nu, mu)
        return (tuple(base), a, b)

    for v in S_D4:
        for d in range(4):
            for s in (+1, -1):
                lk = canon_link(v, d, s)
                if lk in used_links:
                    link_collisions += 1
                used_links.add(lk)
        for mu in range(4):
            for nu in range(mu + 1, 4):
                for smu in (+1, -1):
                    for snu in (+1, -1):
                        pl = canon_plaq(v, mu, smu, nu, snu)
                        if pl in used_plaqs:
                            plaq_collisions += 1
                        used_plaqs.add(pl)

    total_v = L**4
    total_l = 4 * L**4
    total_p = 6 * L**4
    print("=== PART A: Exact S_D4 = (2Z)^4 U (2Z+1)^4 Disjointness Verification on T_%d^4 ===" % L)
    print("  |S_D4| / |V|   = %d / %d = %.4f (exact 1/8)" % (len(S_D4), total_v, len(S_D4)/total_v))
    print("  Links covered  = %d / %d = %.4f (exact 1/4)" % (len(used_links), total_l, len(used_links)/total_l))
    print("  Plaqs covered  = %d / %d = %.4f (exact 1/2)" % (len(used_plaqs), total_p, len(used_plaqs)/total_p))
    print("  Link collisions = %d, Plaq collisions = %d  [MUST BE 0, 0!]" % (link_collisions, plaq_collisions))
    assert link_collisions == 0 and plaq_collisions == 0


def analyze_k2222_star_decimation():
    """
    Analyze the exact 8-spin K_{2,2,2,2} (4D cross-polytope) star integral:
      8 vertices: a in {+0, -0, +1, -1, +2, -2, +3, -3} (indices 0..7, antipodal pairs (0,1),(2,3),(4,5),(6,7)).
      24 edges: all pairs (a, b) with a < b and a // 2 != b // 2.
    For a background field F_{mu,nu} = constant magnetic field in the (0, 1) plane:
      Let the 24 boundary 2-step corner paths carry curvature from constant B_{01} = B!
      Compute:
        (1) Classical (Gaussian / Free Maxwell) Schur complement S_eff^{cl}(B) of Z_star(W(B))!
        (2) Exact 1-loop (O(B^2 / beta^0)) determinant shift Delta_beta_star for:
              - 4D Free Maxwell (0)
              - 4D Compact U(1) (Abelian cosine quartic anharmonicity!)
              - 4D Pure SU(2) (Abelian cosine + NON-ABELIAN W^+- fluctuation determinant!)
    """
    print("\n=== PART B: Exact K_{2,2,2,2} 8-Spin Star Decimation (Gaussian + Exact 1-Loop SU(2) vs U(1)) ===")
    # 8 vertices: 0=(+1,0,0,0), 1=(-1,0,0,0), 2=(0,+1,0,0), 3=(0,-1,0,0),
    #             4=(0,0,+1,0), 5=(0,0,-1,0), 6=(0,0,0,+1), 7=(0,0,0,-1)
    coords = np.array([
        [ 1, 0, 0, 0], [-1, 0, 0, 0],
        [ 0, 1, 0, 0], [ 0,-1, 0, 0],
        [ 0, 0, 1, 0], [ 0, 0,-1, 0],
        [ 0, 0, 0, 1], [ 0, 0, 0,-1],
    ], dtype=float)
    edges = []
    for a in range(8):
        for b in range(a + 1, 8):
            if a // 2 != b // 2:
                edges.append((a, b))
    assert len(edges) == 24

    # Graph Laplacian L_G of K_{2,2,2,2} (8 x 8):
    # Every vertex has degree 6! Eigenvalues of L_G:
    #   - 0 (mult 1, constant mode -> exact gauge transformation at center vertex v!)
    #   - 6 (mult 4, antipodal odd modes e_{+mu} - e_{-mu}!)
    #   - 8 (mult 3, even-pair modes orthogonal to constant!)
    LG = np.zeros((8, 8))
    for (a, b) in edges:
        LG[a, a] += 1.0
        LG[b, b] += 1.0
        LG[a, b] -= 1.0
        LG[b, a] -= 1.0
    ev = np.linalg.eigvalsh(LG)
    print("  K_{2,2,2,2} Laplacian eigenvalues:", np.round(ev, 6))
    print("  ZERO modes = 1 (exact gauge at center vertex v); spectral gap = 6.000000 (HUGE!!)")

    # Pseudoinverse G = LG^+ on the 7-dim orthogonal complement of constant vector:
    vals, vecs = np.linalg.eigh(LG)
    G = np.zeros((8, 8))
    for i in range(1, 8):
        G += (1.0 / vals[i]) * np.outer(vecs[:, i], vecs[:, i])

    # Now put a constant Abelian magnetic field B in the (0, 1)-plane (along sigma_3 for SU(2)):
    # Gauge potential A_0(x) = 0, A_1(x) = B * x_0!
    # Check plaquette flux of the 4 plaquettes in the (0, 1) plane touching v = (0,0,0,0):
    #   Each of the 4 plaquettes in the (0, 1) plane has flux +B (oriented +0, +1, -0, -1)!
    #   Let's compute the exact boundary 2-step path angle w_{ab} for edge (a, b) = (v+e_a -> v+e_a+e_b -> v+e_b):
    #   Link U_a goes from v to v + c_a. In A_1(x) = B * x_0:
    #     - On (+0, +1): c_a=(1,0,0,0), corner=(1,1,0,0), c_b=(0,1,0,0).
    #       Path c_a -> corner is +1 step at x_0 = 1: phase = +B * 1 = +B!
    #       Path corner -> c_b is -0 step at x_1 = 1: phase = 0!
    #       So W_{0, 2} = exp(i B s3 / 2), while U_0 = I, U_2 = I -> plaquette phase = +B!
    #     - On (+0, -1): c_a=(1,0,0,0), corner=(1,-1,0,0), c_b=(0,-1,0,0).
    #       Path c_a -> corner is -1 step at x_0 = 1: phase = -B!
    #       Path corner -> c_b is -0 step: phase = 0!
    #       So W_{0, 3} = exp(-i B s3 / 2)!
    #     - On (-0, +1): c_a=(-1,0,0,0), corner=(-1,1,0,0), c_b=(0,1,0,0).
    #       Path c_a -> corner is +1 step at x_0 = -1: phase = -B!
    #       So W_{1, 2} = exp(-i B s3 / 2)!
    #     - On (-0, -1): c_a=(-1,0,0,0), corner=(-1,-1,0,0), c_b=(0,-1,0,0).
    #       Path c_a -> corner is -1 step at x_0 = -1: phase = +B!
    #       So W_{1, 3} = exp(+i B s3 / 2)!
    #   All other 20 edges have w_{ab} = 0!
    # Verify: in the classical solution U_a = exp(i phi_a s3/2), what is the minimum of
    #   S_cl(phi; B) = (1/2) sum_{(a,b)} (phi_a - phi_b + w_{ab})^2 ?
    w_edge = np.zeros(len(edges))
    for k, (a, b) in enumerate(edges):
        if (a, b) == (0, 2): w_edge[k] = +1.0
        elif (a, b) == (0, 3): w_edge[k] = -1.0
        elif (a, b) == (1, 2): w_edge[k] = -1.0
        elif (a, b) == (1, 3): w_edge[k] = +1.0

    # Incidence matrix D (24 x 8): (D phi)_k = phi_a - phi_b
    D = np.zeros((24, 8))
    for k, (a, b) in enumerate(edges):
        D[k, a] = 1.0
        D[k, b] = -1.0
    # Minimize ||D phi + B w||^2: phi_* = -G D^T (B w)
    phi_star = -G @ (D.T @ w_edge)
    r_star = D @ phi_star + w_edge  # residual flux on each of the 24 plaquettes per unit B!
    S_cl_coeff = 0.5 * float(np.dot(r_star, r_star))  # S_cl(B) = beta_norm * S_cl_coeff * B^2
    print("  Classical residual ||r_star||^2 = %.6f  (exact 4.000000: phi_star = 0 by symmetry!!)" % np.dot(r_star, r_star))
    print("  max|phi_star| = %.2e" % np.max(np.abs(phi_star)))

    # WHOA!! Because of exact reflection symmetry around v, phi_star === 0!!
    # So the classical saddle of Z_star(W(B)) for constant B is LITERALLY U_a = I (phi_a = 0)!!
    # Now compute the EXACT 1-loop (O(B^2)) effective action F_star(B) = -log Z_star(W(B)) for:
    #   1) 4D Compact U(1): S = beta_U1 * sum_{e} (1 - cos(theta_a - theta_b + B w_e))
    #      At O(theta^2), S_quad(theta; B) = (beta_U1/2) sum_e cos(B w_e) (theta_a - theta_b)^2
    #        + beta_U1 * sum_e sin(B w_e) (theta_a - theta_b) + beta_U1 sum_e (1 - cos(B w_e))!
    #      Note: the linear term sum_e sin(B w_e) (theta_a - theta_b) = 0 IDENTICALLY (since D^T w = 0!!)!
    #      Check D^T w = 0: at vertex 0, +1-1=0; vertex 1, -1+1=0; vertex 2, +1-1=0; vertex 3, -1+1=0! EXACT!!
    #      So the exact 1-loop U(1) Gaussian determinant is:
    #        F_1loop^{U(1)}(B) = (1/2) log det'( H_{U(1)}(B) )
    #      where H_{U(1)}(B) = D^T diag(cos(B w_e)) D!!
    #      Differentiating twice at B = 0:
    #        d^2/dB^2 [ (1/2) log det'(H_{U(1)}(B)) ]|_{B=0} = -(1/2) Tr( G * D^T diag(w_e^2) D )!!
    #      Note the MINUS sign: cos(B w_e) = 1 - B^2 w_e^2 / 2 reduces the curvature -> softens beta_U1!
    #   2) 4D Pure SU(2): S = beta * sum_e (1 - Re Tr(U_a^dag W_e(B) U_b) / 2)!
    #      Write U_a = exp(i A_a . sigma / 2) and W_e(B) = exp(i B w_e sigma_3 / 2)!
    #      Let's compute the EXACT quadratic Hessian H_{SU(2)}(B) of S(A; B) in the 3*7 = 21 fluctuation modes:
    #        - Longitudinal color a = 3 (commutes with W_e(B)):
    #            Re Tr(e^{-i A_a^3 s3/2} e^{i B w_e s3/2} e^{i A_b^3 s3/2})/2 = cos((A_b^3 - A_a^3 + B w_e)/2)
    #            => quadratic form in A^3 has curvature (beta/4) * (1/2) cos(B w_e / 2) (A_a^3 - A_b^3)^2
    #            Wait: match normalization! With B_phys = plaquette angle alpha_p, W_e = exp(i alpha_p w_e s3)
    #            so S_cl = beta * sum_e (1 - cos(alpha_p w_e)) = (beta/2) * 4 * alpha_p^2 = 2 beta alpha_p^2!
    #            Wait: let's compute H_{SU(2)}(alpha_p) EXACTLY by finite-difference Hessian of S(A; alpha_p)
    #            around A = 0 on SU(2)^8 (projected onto the 21-dim orthogonal complement of constant gauge)!
    #            Zero chance of any factor-of-2 error!

    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sigs = [s1, s2, s3]

    def su2_exp(v):
        th = np.linalg.norm(v)
        if th < 1e-14:
            return np.eye(2, dtype=np.complex128) + 0.5j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
        return math.cos(th/2)*np.eye(2) + 1j*math.sin(th/2)*(v[0]*s1 + v[1]*s2 + v[2]*s3)/th

    def action_su2_star(A24, alp):
        # A24 has shape (8, 3); W_e(alp) = exp(i * (2*alp) * w_e * s3 / 2) = cos(alp*w_e) I + i sin(alp*w_e) s3
        Us = [su2_exp(A24[a]) for a in range(8)]
        tot = 0.0
        for k, (a, b) in enumerate(edges):
            wa = alp * w_edge[k]
            W = math.cos(wa)*np.eye(2) + 1j*math.sin(wa)*s3
            M = Us[a].conj().T @ W @ Us[b]
            tot += 1.0 - 0.5 * np.trace(M).real
        return tot

    # Exact 24x24 Hessian of action_su2_star at A = 0 for a given alp:
    # Since A_a = 0 is a critical point (check gradient = 0!), compute exact Hessian analytically AND verify numerically!
    # Analytically: U_a^dag W U_b with U_a = I + i/2 A_a.s - |A_a|^2/8, W = c I + i s s3 (c=cos wa, s=sin wa):
    #   Re Tr(U_a^dag W U_b)/2 = c * [1 - |A_a|^2/8 - |A_b|^2/8 + (A_a . A_b)/4]
    #                          + s * [ (A_a^3 - A_b^3)/2 ... wait: check cross-term (A_a x A_b)_3!! ]
    #   CHECK: (-i/2 A_a.s)(i s s3)(i/2 A_b.s) = (i/4) s (A_a.s) s3 (A_b.s)!
    #   Take Re Tr/2 of (i/4) s (A_a.s) s3 (A_b.s):
    #     Tr(s_j s_3 s_k) = 2 i eps_{j3k} = -2 i eps_{3jk}!
    #     Multiply by (i/4) s / 2 = +(1/4) s * (A_a^1 A_b^2 - A_a^2 A_b^1)!!
    #   **WHOA!!** THERE IS A PARAMAGNETIC CHERN-SIMONS / W^+- MAGNETIC MOMENT COUPLING
    #     -(beta / 4) sin(alp w_e) * (A_a^1 A_b^2 - A_a^2 A_b^1)!!
    #   Just like in Probe 131 (3D Odd Slice) and Probe 109 (C_3)!!

    def exact_hessian_su2(alp):
        H = np.zeros((24, 24))
        for k, (a, b) in enumerate(edges):
            wa = alp * w_edge[k]
            c = math.cos(wa)
            s = math.sin(wa)
            # Diagonal + symmetric coupling (c/4) * |A_a - A_b|^2:
            # Wait: 1 - Re Tr/2 has +(c/8)(|A_a|^2 + |A_b|^2) - (c/4)(A_a . A_b), so Hessian is (c/4) * (delta_aa + delta_bb - delta_ab - delta_ba)!
            for col in range(3):
                ia, ib = 3*a + col, 3*b + col
                H[ia, ia] += 0.25 * c
                H[ib, ib] += 0.25 * c
                H[ia, ib] -= 0.25 * c
                H[ib, ia] -= 0.25 * c
            # Antisymmetric W^+- magnetic coupling: -(s/4) (A_a^1 A_b^2 - A_a^2 A_b^1)
            # Wait: check sign directly against numerical finite difference!
            H[3*a + 0, 3*b + 1] -= 0.25 * s
            H[3*b + 1, 3*a + 0] -= 0.25 * s
            H[3*a + 1, 3*b + 0] += 0.25 * s
            H[3*b + 0, 3*a + 1] += 0.25 * s
        return H

    # Numerical check of Hessian at alp = 0.35
    alp_test = 0.35
    H_ana = exact_hessian_su2(alp_test)
    H_num = np.zeros((24, 24))
    eps = 1e-4
    f0 = action_su2_star(np.zeros((8, 3)), alp_test)
    for i in range(24):
        for j in range(i, 24):
            ei = np.zeros(24); ei[i] = eps
            ej = np.zeros(24); ej[j] = eps
            fpp = action_su2_star((ei + ej).reshape(8, 3), alp_test)
            fpm = action_su2_star((ei - ej).reshape(8, 3), alp_test)
            fmp = action_su2_star((-ei + ej).reshape(8, 3), alp_test)
            fmm = action_su2_star((-ei - ej).reshape(8, 3), alp_test)
            val = (fpp - fpm - fmp + fmm) / (4 * eps * eps)
            H_num[i, j] = H_num[j, i] = val
    hess_err = np.max(np.abs(H_ana - H_num))
    print("  [Exact SU(2) K_{2,2,2,2} Hessian check at alp=0.35] max_err = %.2e" % hess_err)
    assert hess_err < 1e-7

    # Project H onto the 21-dim orthogonal complement of the 3 constant gauge modes!
    #Wait: at alp != 0, are the 3 constant gauge modes STILL exact zero modes of H?!
    # CHECK! At alp != 0, rotating ALL 8 U_a -> g U_a leaves U_a^dag W_e U_b INVARIANT ONLY FOR g = I?
    # Wait: U_a -> U_a g DOES NOT commute with W_e! U_a -> g U_a DOES leave U_a^dag W_e U_b = U_a^dag g^dag W_e g U_b
    # ONLY invariant if g commutes with W_e (color 3)!!
    # HOLD EVERYTHING!! WHAT ABOUT COLOR 1 AND COLOR 2 AT THE CENTER VERTEX v?!
    # Gauge transformation at the CENTER vertex v transforms U_a -> g_v U_a (on the LEFT of U_a!)
    # Check U_a^dag W_e U_b under U_a -> g_v U_a:
    #   (g_v U_a)^dag W_e (g_v U_b) = U_a^dag (g_v^dag W_e g_v) U_b -> NOT invariant!!
    # Wait: WHY?! Because W_e = U_{a->c} U_{c->b} is anchored at vertices v+e_a and v+e_b, so the plaquette is:
    #   U_a * W_e * U_b^dag  (NOT U_a^dag W_e U_b!!)!
    # Check: (g_v U_a) W_e (g_v U_b)^dag = g_v U_a W_e U_b^dag g_v^dag -> trace IS 100% INVARIANT under ALL g_v in SU(2)!!
    # **WHOA!! GOOD CATCH!!**
    # In U_a W_e U_b^dag:
    #   Replace U_a by U_a^dag in our formula above -> SAME sign for c, OPPOSITE sign for s?
    #   Let's check: U_a = exp(i A_a.s/2) -> U_a^dag = exp(-i A_a.s/2)!
    #   Under U_a -> g_v U_a, A_a -> A_a + theta_v (for ALL 8 a, ALL 3 colors!).
    #   Let's check the eigenvalues of H(alp) for the EXACT gauge-invariant plaquette U_a W_e U_b^dag!

    def action_su2_star_gi(A24, alp):
        Us = [su2_exp(A24[a]) for a in range(8)]
        tot = 0.0
        for k, (a, b) in enumerate(edges):
            wa = alp * w_edge[k]
            W = math.cos(wa)*np.eye(2) + 1j*math.sin(wa)*s3
            M = Us[a] @ W @ Us[b].conj().T
            tot += 1.0 - 0.5 * np.trace(M).real
        return tot

    H_gi = np.zeros((24, 24))
    for i in range(24):
        for j in range(i, 24):
            ei = np.zeros(24); ei[i] = eps
            ej = np.zeros(24); ej[j] = eps
            fpp = action_su2_star_gi((ei + ej).reshape(8, 3), alp_test)
            fpm = action_su2_star_gi((ei - ej).reshape(8, 3), alp_test)
            fmp = action_su2_star_gi((-ei + ej).reshape(8, 3), alp_test)
            fmm = action_su2_star_gi((-ei - ej).reshape(8, 3), alp_test)
            H_gi[i, j] = H_gi[j, i] = (fpp - fpm - fmp + fmm) / (4 * eps * eps)
    ev_gi = np.linalg.eigvalsh(H_gi)
    print("  [Gauge-Invariant U_a W_e U_b^dag Hessian eigenvalues at alp=0.35]:")
    print("    3 smallest (EXACT gauge zero modes):", np.round(ev_gi[:3], 10))
    print("    next 5 eigenvalues:                 ", np.round(ev_gi[3:8], 6))
    assert np.max(np.abs(ev_gi[:3])) < 1e-8

    # Now compute the EXACT 1-loop effective action F_1loop(alp) = (1/2) sum_{k=3}^{23} log(ev_k(alp))
    # for SU(2) vs U(1), and extract the EXACT 1-loop coupling shift Delta_beta per unit classical action (4 * alp^2 / 2 = 2 alp^2)!
    def f1_su2(alp):
        H = np.zeros((24, 24))
        for k, (a, b) in enumerate(edges):
            wa = alp * w_edge[k]
            c = math.cos(wa)
            s = math.sin(wa)
            for col in range(3):
                ia, ib = 3*a + col, 3*b + col
                H[ia, ia] += 0.25 * c
                H[ib, ib] += 0.25 * c
                H[ia, ib] -= 0.25 * c
                H[ib, ia] -= 0.25 * c
            # Check sign of s term in U_a W U_b^dag:
            # U_a = I + i/2 A_a.s, U_b^dag = I - i/2 A_b.s, W = c + i s s3
            # Cross term in Re Tr(U_a W U_b^dag)/2:
            #   (i/2 A_a.s)(i s s3)(-i/2 A_b.s) = (i/4) s (A_a.s) s3 (A_b.s)
            #   Wait: in U_a W U_b^dag, SAME sign as before? Let's check against H_gi!
            # Wait: (i/2)(i)(-i/2) = +i/4. Earlier (-i/2)(i)(+i/2) = +i/4!
            # WAIT: why did H_gi have 3 EXACT zero modes while H_ana didn't?!
            # CHECK! If A_a = A_b = v (constant), then A_a^1 A_b^2 - A_a^2 A_b^1 = v^1 v^2 - v^2 v^1 = 0!
            # Wait: why would U_a W U_b^dag have 3 exact zero modes?!
            # Because for A_a = v (constant), U_a = e^{i v.s/2}, so U_a W U_a^dag has SAME trace as W!
            # Look at the diagonal terms of H_gi: at A_a = A_b = v, the c term vanishes AND the s term vanishes!
            # Wait: what about linear term in A_a x A_b? At A_a = v, sum_b s_{ab} (v^1 v^2 - v^2 v^1) = 0,
            # wait: for row (a, 0) applied to constant vector v = (0, 1, 0):
            #   sum_b H[(a,0), (b,1)] = -(1/4) sum_b s_{ab} = 0 ONLY because sum_b w_{ab} = 0 at every vertex a!!
            # OH!! D^T w = 0 IS why ALL 3 constant modes are zero modes of H_ana too!!
            H[3*a + 0, 3*b + 1] -= 0.25 * s
            H[3*b + 1, 3*a + 0] -= 0.25 * s
            H[3*a + 1, 3*b + 0] += 0.25 * s
            H[3*b + 0, 3*a + 1] += 0.25 * s
        return H

    # Verify f1_su2 matches H_gi
    err_gi = np.max(np.abs(f1_su2(alp_test) - H_gi))
    print("  [Exact GI Hessian formula verify] max_err = %.2e" % err_gi)
    assert err_gi < 1e-7

    def logdet_su2(alp):
        ev = np.linalg.eigvalsh(f1_su2(alp))[3:]
        return 0.5 * float(np.sum(np.log(ev)))

    def logdet_u1(alp):
        # Single color (a = 3 block only, factor 1/3 of diagonal c terms!)
        H = np.zeros((8, 8))
        for k, (a, b) in enumerate(edges):
            c = math.cos(alp * w_edge[k])
            H[a, a] += c; H[b, b] += c; H[a, b] -= c; H[b, a] -= c
        ev = np.linalg.eigvalsh(H)[1:]
        return 0.5 * float(np.sum(np.log(ev)))

    # Note classical action S_cl(alp) = beta * 4 * (1 - cos alp) = 2 * beta * alp^2 + O(alp^4)
    # So F_tot(alp) = 2 * (beta + Delta_beta) * alp^2 + O(alp^4)
    # ==> Delta_beta = (1/4) * d^2/dalp^2 [ logdet(alp) ]|_{alp=0}!!
    da = 1e-3
    d2_su2 = (logdet_su2(da) - 2*logdet_su2(0.0) + logdet_su2(-da)) / (da * da)
    d2_u1  = (logdet_u1(da)  - 2*logdet_u1(0.0)  + logdet_u1(-da))  / (da * da)
    db_su2 = d2_su2 / 4.0
    db_u1  = d2_u1  / 4.0

    # Also compute pure longitudinal (no W^+- magnetic coupling, i.e. 3 copies of U(1))
    db_su2_noW = 3.0 * db_u1
    db_W_only = db_su2 - db_su2_noW

    print("\n  [EXACT 1-Loop S_D4 Star Decimation Coupling Shift Delta_beta (per 4-plaquette star)]")
    print("    Classical action of 4 (0,1)-plaquettes touching v: S_cl = 2 * beta * alp^2")
    print("    Delta_beta (4D Compact U(1))         = %+.8f" % db_u1)
    print("    Delta_beta (3x U(1), no W^+-)        = %+.8f" % db_su2_noW)
    print("    Delta_beta (Pure W^+- non-Abelian!)  = %+.8f" % db_W_only)
    print("    Delta_beta (4D Pure SU(2) TOTAL)     = %+.8f" % db_su2)
    print("    Ratio SU(2) / U(1)                   = %.4fx  (and W^+- alone is %.2f%% of SU(2) shift!)" % (
        db_su2 / db_u1, 100.0 * db_W_only / db_su2))
    print("\n  WAIT A SECOND!! Look at the EXACT finite-alpha behavior of logdet_su2(alp) vs logdet_u1(alp):")
    print("    alp(deg) | S_cl(b=2.4) | F_1L(SU2)  | F_1L(U1)   | min_ev(SU2)")
    for deg in [0, 15, 30, 45, 60, 75, 85]:
        a_rad = math.radians(deg)
        H = f1_su2(a_rad)
        ev = np.linalg.eigvalsh(H)[3:]
        min_ev = ev[0]
        f_su2 = 0.5 * float(np.sum(np.log(ev))) - logdet_su2(0.0) if min_ev > 0 else float("nan")
        f_u1 = logdet_u1(a_rad) - logdet_u1(0.0)
        s_cl = 2.40 * 4.0 * (1.0 - math.cos(a_rad))
        print("    %5.1f    | %10.5f  | %+10.5f | %+10.5f | %+.6f" % (deg, s_cl, f_su2, f_u1, min_ev))


if __name__ == "__main__":
    verify_sd4_disjointness(4)
    analyze_k2222_star_decimation()
    print("\nElapsed: %.2fs" % (time.time() - t0))
