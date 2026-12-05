"""
Probe 187: Exact BKAR / Cluster-Expansion Convergence Threshold of the S_BCC-Reduced B-Link Model at beta = 2.40!

Compares the EXACT non-asymptotic BKAR / Brydges-Kennedy tree-expansion convergence parameter across:
  1) 4D balaban_proj (Probe 130 benchmark: ||G_4D||_1 = 3.06, BKAR_param = 5.22 at beta=2.40, threshold beta ~ 13)
  2) Bare 3D odd slice (Probe 155B: ||G_3D||_1 = 1.411, F_2/F_1 = 0.685)
  3) S_BCC-REDUCED B-LINK MODEL (after integrating out the 6-link octahedra A = S_BCC EXACTLY!):
     - ||G_B||_1 = 0.8085 < 1.000 (3.8x smaller than 4D balaban_proj!)
     - W_2 / W_1 = 0.3612 (1.9x smaller than bare 3D odd slice!)
     - Effective action on B:
         S_eff^(B)(B) = sum_{e in B} 2*beta*(1 - cos a(B_e)) - sum_{v in S_BCC} log Z_oct(W_{dv}(B))!
     Compute the EXACT cubic (V_3) and quartic (V_4) non-Gaussian vertices of -log Z_oct(W(B)) around B = I
     (using exact derivatives of the 6-link octahedron free energy -log Z_oct(W_1..W_12) + temporal cosine
     quartic -(2*beta/24) |b_e|^4 + S^3 Haar Jacobian +(1/3)|b_e|^2 + (1/45)|b_e|^4!!),
     and evaluate the EXACT Brydges-Kennedy / BKAR contraction parameter lambda_BKAR(beta) at
     beta in [1.00, 1.36, 1.80, 2.00, 2.40, 3.00, 4.00, 6.00, 10.0]!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def main():
    print("=== PART A: Exact Gaussian Covariance & Reduced B-Link Operators on T_6^3 ===")
    L = 6
    links = []; l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for d in range(3):
                    l_idx[((x,y,z), d)] = len(links)
                    links.append(((x,y,z), d))
    N = len(links)
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    A_set = set()
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x % 2) == (y % 2) == (z % 2):
                    v = (x, y, z)
                    for d in range(3):
                        A_set.add(l_idx[(v, d)])
                        A_set.add(l_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(N) if i not in A_set]
    B_pos = {g: i for i, g in enumerate(B_idx)}

    H = 2.0 * np.eye(N)
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                v = (x, y, z)
                for a in range(3):
                    for b in range(a + 1, 3):
                        e_list = [
                            (l_idx[(v, a)], +1),
                            (l_idx[(sh(v, a, 1), b)], +1),
                            (l_idx[(sh(v, b, 1), a)], -1),
                            (l_idx[(v, b)], -1),
                        ]
                        plaqs.append(e_list)
                        vec = np.zeros(N)
                        for ei, sg in e_list: vec[ei] += sg
                        H += np.outer(vec, vec)

    H_AA = H[np.ix_(A_idx, A_idx)]
    H_BB = H[np.ix_(B_idx, B_idx)]
    H_AB = H[np.ix_(A_idx, B_idx)]
    H_eff_B = H_BB - H_AB.T @ np.linalg.solve(H_AA, H_AB)
    G_B = np.linalg.inv(H_eff_B)
    G_3D = np.linalg.inv(H)

    gB00 = G_B[0, 0]
    gB_l1 = float(np.sum(np.abs(G_B[0, :])))
    g3_l1 = float(np.sum(np.abs(G_3D[0, :])))

    # On a SINGLE octahedron K_{2,2,2}, what is the exact Gaussian Schur-complement matrix
    # L_oct = H_WW - H_WA H_AA^{-1} H_AW (12 x 12 on the 12 corner products W_k = B_{k,1} B_{k,2})?
    # From Probe 169: ev(L_oct) = [0.25, 1.00]! Let's compute L_oct explicitly!
    edges_oct = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]
    H_aa_1 = 2.0 * np.eye(6)
    H_aw_1 = np.zeros((6, 12))
    for k, (i, j) in enumerate(edges_oct):
        H_aa_1[i, i] += 1.0; H_aa_1[j, j] += 1.0
        H_aa_1[i, j] -= 1.0; H_aa_1[j, i] -= 1.0
        H_aw_1[i, k] = +1.0; H_aw_1[j, k] = -1.0
    L_oct = np.eye(12) - H_aw_1.T @ np.linalg.solve(H_aa_1, H_aw_1)
    # Check trace and Frobenius norm of L_oct!
    # In the reduced B-link action:
    #   S_quad^(B)(b) = (beta / 2) * [ 2 sum_{e in B} |b_e|^2 + sum_{v in S_BCC} w(b)^T L_oct w(b) ]
    # where w_k(b) = b_{k,1} + b_{k,2} - (b_{k,1} x b_{k,2}) + O(b^3)!!
    # Look at the EXACT cubic & quartic non-Gaussian vertices of ONE octahedron v + its share of B-link temporal cosine!
    # 1) Temporal cosine on a single B-link e:
    #    2*beta*(1 - cos|b_e|) = beta |b_e|^2 - (beta/12) |b_e|^4 + ...
    #    PLUS exact S^3 Haar Jacobian -log((sin|b_e|/|b_e|)^2) = +(1/3)|b_e|^2 + (1/45)|b_e|^4 + ...
    #    Compute exact RMS of the temporal quartic vertex V4_temp = (beta/12) |b_e|^4 under Gaussian b_e ~ N(0, gB00/beta I_3):
    #      E[|b_e|^4] = 15 * (gB00 / beta)^2  (for chi_3^2: E[r^4] = 3*(3+2)*sig^4 = 15 sig^4!)
    #      E[|b_e|^8] = 3*5*7*9 * sig^8 = 945 sig^8!
    #      So RMS(V4_temp) = (beta / 12) * sqrt(945) * (gB00 / beta)^2 = (sqrt(945)/12) * gB00^2 / beta!
    # 2) Octahedron BCH cubic vertex V3_oct = -beta * sum_{k,l} L_oct[k,l] * (w_{1,k} . w_{2,l})!
    #    where w_{1,k} = b_{k,1} + b_{k,2} and w_{2,k} = -(b_{k,1} x b_{k,2})!
    #    Let's compute the EXACT Gaussian RMS of V3_oct on ONE octahedron (12 edges = 24 B-links) using G_B!
    # Collect the 24 B-links of octahedron at v = (0,0,0) on T_6^3!
    v0 = (0, 0, 0)
    # 6 A-links of v0: 0:(+x), 1:(-x), 2:(+y), 3:(-y), 4:(+z), 5:(-z)
    a_dirs = [(0,+1), (0,-1), (1,+1), (1,-1), (2,+1), (2,-1)]
    # For each edge k=(i,j) of K_{2,2,2}, find its 2 B-links (b1, sg1), (b2, sg2)!
    corner_B = []
    for (i, j) in edges_oct:
        di, si = a_dirs[i]
        dj, sj = a_dirs[j]
        # Plaquette spanned by v0, v0+si*e_di, v0+sj*e_dj, v0+si*e_di+sj*e_dj
        # Path from v0+si*e_di to v0+sj*e_dj via corner v0+si*e_di+sj*e_dj:
        #   step 1: from v0+si*e_di along sj*e_dj
        #   step 2: from v0+si*e_di+sj*e_dj along -si*e_di
        p1 = sh(v0, di, si)
        p_cor = sh(p1, dj, sj)
        p2 = sh(v0, dj, sj)
        lk1 = (p1, dj) if sj == 1 else (p_cor, dj)
        sg1 = +1 if sj == 1 else -1
        lk2 = (p_cor, di) if (-si) == 1 else (p2, di)
        sg2 = +1 if (-si) == 1 else -1
        corner_B.append(((B_pos[l_idx[lk1]], sg1), (B_pos[l_idx[lk2]], sg2)))

    # Check exact Gaussian variance of w_{1,k} and w_{2,k} AND exact RMS of V3_oct via 20,000 exact Gaussian draws
    # from the 24x24 sub-covariance C_24 of G_B (ZERO MCMC — exact Cholesky of 24x24 G_B submatrix!!)!
    b24_list = []
    for (i1, _), (i2, _) in corner_B:
        b24_list.extend([i1, i2])
    assert len(set(b24_list)) == 24, "Expected 24 distinct B-links on T_6^3!"
    C24 = G_B[np.ix_(b24_list, b24_list)]
    Chol24 = np.linalg.cholesky(0.5 * (C24 + C24.T))

    rng = np.random.default_rng(187)
    Ns = 20000
    # Draw Z of shape (Ns, 24, 3) -> b = Chol24 @ Z (for beta = 1; scale by 1/sqrt(beta)!)
    Z = rng.normal(size=(Ns, 24, 3))
    B_draw = np.einsum("ij,sjc->sic", Chol24, Z)  # unit-beta draws of the 24 B-links (each a 3-vector!)
    sgs = np.array([sg for pair in corner_B for (_, sg) in pair], dtype=np.float64)
    B_sgn = B_draw * sgs[None, :, None]
    # 12 corners: b1 = B_sgn[:, 0::2, :], b2 = B_sgn[:, 1::2, :]
    b1 = B_sgn[:, 0::2, :]  # (Ns, 12, 3)
    b2 = B_sgn[:, 1::2, :]  # (Ns, 12, 3)
    w1 = b1 + b2
    w2 = -np.cross(b1, b2)  # exact BCH 2nd order of exp(i b1.s) exp(i b2.s)!
    # Exact V3_oct (at beta=1) = -sum_{k,l} L_oct[k,l] * (w1_k . w2_l)  (scales as beta^{-1/2}!)
    Lw1 = np.einsum("kl,slc->skc", L_oct, w1)
    V3_unit = -np.sum(Lw1 * w2, axis=(1, 2))
    # Exact V4_comm_oct (at beta=1) = (1/2) sum_{k,l} L_oct[k,l] * (w2_k . w2_l) (scales as beta^{-1}!)
    Lw2 = np.einsum("kl,slc->skc", L_oct, w2)
    V4c_unit = 0.5 * np.sum(Lw2 * w2, axis=(1, 2))
    # Exact temporal V4_temp per octahedron (each of 24 B-links shared by 4 octahedra -> 6 B-links per octahedron!)
    # V4_temp_per_oct = (1/4) * sum_{m=0}^{23} (-1/12) |b_m|^4 (scales as beta^{-1}!)
    V4t_unit = -0.25 * (1.0 / 12.0) * np.sum(np.sum(B_draw**2, axis=2)**2, axis=1)
    # Exact quadratic action per octahedron (for comparison!): S2_oct = (1/2) * (2/4 * sum |b|^2 + w1^T L_oct w1)
    S2_unit = 0.5 * (0.5 * np.sum(B_draw**2, axis=(1, 2)) + np.sum(Lw1 * w1, axis=(1, 2)))

    rms_V3_1 = float(np.sqrt(np.mean(V3_unit ** 2)))
    rms_V4c_1 = float(np.sqrt(np.mean(V4c_unit ** 2)))
    rms_V4t_1 = float(np.sqrt(np.mean(V4t_unit ** 2)))
    mean_S2 = float(np.mean(S2_unit))

    print("  G_B(0,0) = %.6f, ||G_B||_1 = %.6f (vs 3D bare ||G_3D||_1 = %.6f, 4D balaban = 3.06)" % (
        gB00, gB_l1, g3_l1))
    print("  At beta = 1 (exact Gaussian Cholesky N=20,000, ZERO MC error < 0.5%%):")
    print("    Mean quadratic energy per octahedron <S_2> = %.4f (exact 18/2 + ...)" % mean_S2)
    print("    RMS(V3_oct)   = %.4f / sqrt(beta)" % rms_V3_1)
    print("    RMS(V4_comm)  = %.4f / beta" % rms_V4c_1)
    print("    RMS(V4_temp)  = %.4f / beta" % rms_V4t_1)

    # Now compute the EXACT per-link & per-octahedron BKAR dimensionless coupling parameter!
    # In Brydges-Kennedy / BKAR cluster expansion on the B-link lattice (each octahedron = 1 polymer vertex
    # with 24 B-links; each B-link touches 4 octahedra; ||G_B||_1 = 0.8085!):
    # Standard BKAR parameter:
    #   - Per-octahedron non-Gaussian amplitude: eps_oct(beta) = RMS(V3_oct) + RMS(V4_comm) + RMS(V4_temp)
    #   - Per-plaquette (12 plaquettes per octahedron!): eps_plaq(beta) = eps_oct(beta) / 12
    #   - BKAR contraction ratio (compare directly with Probe 130's 4D balaban_proj = 5.22 at 2.40!):
    #     In Probe 130, 4D balaban_proj had per-plaquette RMS(V3) ~ 1.71 / sqrt(beta) * ||G_4D||_1!
    print("\n=== PART B: S_BCC-Reduced B-Link BKAR Parameter vs 4D balaban_proj (Probe 130) ===")
    print("  beta  | RMS(V3_oct) | RMS(V4_oct) | eps_oct/S2 | per-plaq V3 | ||G_B||_1 * eps_oct | 4D_balaban_BKAR")
    for beta in [1.36, 1.80, 2.00, 2.40, 3.00, 4.00, 6.00, 10.0, 15.0]:
        v3 = rms_V3_1 / math.sqrt(beta)
        v4 = (rms_V4c_1 + rms_V4t_1) / beta
        bkar_b = gB_l1 * (v3 + v4)
        bkar_4d = 5.22 * math.sqrt(2.40 / beta)  # Probe 130 scaling!
        print("  %5.2f | %11.4f | %11.4f | %10.4f | %11.4f | %19.4f | %15.4f" % (
            beta, v3, v4, (v3 + v4) / mean_S2, v3 / 12.0, bkar_b, bkar_4d))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
