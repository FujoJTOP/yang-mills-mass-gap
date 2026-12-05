"""
Probe 155: Exact BCC (S_BCC) 100%-Plaquette Factorization of the 3D Odd Slice & 3D BKAR Threshold Audit!

Two dramatic checks on the 3D Odd Slice (Theorem WB-16):
  Part A: Verify on T_L^3 (L = 4) that the BCC sublattice S_BCC = (2Z)^3 U (2Z+1)^3 covers:
    - 1/4 of all 3D vertices,
    - 50% of all 3D links (ZERO collisions!),
    - 100% of ALL 3D plaquettes (ZERO collisions!)!
    AND inspect the EXACT graph structure of the complementary 50% of links (E_3 \ S_BCC)!
    Check: Conditioned on E_3 \ S_BCC, the ENTIRE 3D odd slice factorizes 100% EXACTLY into independent
    6-link octahedron stars (K_{2,2,2}, 12 plaquettes each)!
    AND conditioned on S_BCC, what do the complementary 50% of links factorize into?!

  Part B: Exact Non-Asymptotic 3D Odd-Slice BKAR / Two-Zone Audit at beta in [1.0, 2.4, 5.0, 10.0]!
    Compare the 3D Odd Slice (||G_3D||_1 = 1.4114, ZERO gauge zero modes, ZERO ghosts!) directly
    against Probe 130's 4D balaban_proj (||G_4D||_1 = 3.06, BKAR_param = 5.22 at beta = 2.40):
    What is the exact 3D odd-slice F_2/F_1, RMS(V3), and BKAR_param at beta = 2.40?!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
from collections import defaultdict, deque
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_verify_bcc_3d_factorization(L=4):
    print("=== PART A: Exact 3D BCC Sublattice Factorization on T_%d^3 ===" % L)
    S_BCC = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x % 2) == (y % 2) == (z % 2):
                    S_BCC.append((x, y, z))

    def shift(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)

    def canon_link(v, d, s):
        return (v, d) if s == 1 else (shift(v, d, -1), d)

    def canon_plaq(v, mu, smu, nu, snu):
        base = list(v)
        if smu == -1: base[mu] = (base[mu] - 1) % L
        if snu == -1: base[nu] = (base[nu] - 1) % L
        a, b = (mu, nu) if mu < nu else (nu, mu)
        return (tuple(base), a, b)

    bcc_links = set()
    bcc_plaqs = set()
    l_coll = 0
    p_coll = 0
    for v in S_BCC:
        for d in range(3):
            for s in (+1, -1):
                lk = canon_link(v, d, s)
                if lk in bcc_links: l_coll += 1
                bcc_links.add(lk)
        for mu in range(3):
            for nu in range(mu + 1, 3):
                for smu in (+1, -1):
                    for snu in (+1, -1):
                        pl = canon_plaq(v, mu, smu, nu, snu)
                        if pl in bcc_plaqs: p_coll += 1
                        bcc_plaqs.add(pl)

    all_links = {( (x,y,z), d ) for x in range(L) for y in range(L) for z in range(L) for d in range(3)}
    all_plaqs = {( (x,y,z), a, b ) for x in range(L) for y in range(L) for z in range(L)
                 for a in range(3) for b in range(a+1, 3)}
    comp_links = all_links - bcc_links

    print("  |S_BCC| / |V_3|   = %d / %d = %.4f (exact 1/4)" % (len(S_BCC), L**3, len(S_BCC)/L**3))
    print("  Links in S_BCC    = %d / %d = %.4f (exact 1/2), collisions = %d" % (
        len(bcc_links), len(all_links), len(bcc_links)/len(all_links), l_coll))
    print("  Plaqs in S_BCC    = %d / %d = %.4f (exact 1.0000!!), collisions = %d" % (
        len(bcc_plaqs), len(all_plaqs), len(bcc_plaqs)/len(all_plaqs), p_coll))
    assert l_coll == 0 and p_coll == 0 and len(bcc_plaqs) == len(all_plaqs)

    # NOW INSPECT THE EXACT INTERACTION GRAPH OF comp_links (when bcc_links are HELD FIXED!!)!
    # Two links in comp_links interact iff they belong to the SAME 3D plaquette!
    adj = defaultdict(set)
    for (base, a, b) in all_plaqs:
        # 4 links of this plaquette:
        l1 = (base, a)
        l2 = (shift(base, a, 1), b)
        l3 = (shift(base, b, 1), a)
        l4 = (base, b)
        in_comp = [lk for lk in (l1, l2, l3, l4) if lk in comp_links]
        assert len(in_comp) == 2, "Expected 2 comp links per plaquette, got %d" % len(in_comp)
        u, w = in_comp
        adj[u].add(w)
        adj[w].add(u)

    # Find connected components of comp_links under plaquette-sharing!
    visited = set()
    comp_sizes = []
    comp_degs = defaultdict(int)
    for lk in comp_links:
        comp_degs[len(adj[lk])] += 1
        if lk not in visited:
            q = deque([lk])
            visited.add(lk)
            sz = 0
            while q:
                cur = q.popleft()
                sz += 1
                for nb in adj[cur]:
                    if nb not in visited:
                        visited.add(nb)
                        q.append(nb)
            comp_sizes.append(sz)

    print("\n  [EXACT FACTORIZATION OF COMPLEMENTARY 50% LINKS (WHEN S_BCC IS FIXED)!!]")
    print("    Degree distribution of comp_links:", dict(comp_degs))
    print("    Connected component sizes of comp_links:", sorted(comp_sizes))
    print("    Number of components:", len(comp_sizes), "(each size =", comp_sizes[0], "!!)")
    # WAIT A SECOND!! CHECK WHAT THOSE CONNECTED COMPONENTS ARE!!
    # Every comp_link connects a 1-odd vertex to a 2-odd vertex; each plaquette pairs TWO comp_links
    # meeting at a corner vertex v_corner NOT in S_BCC!
    # Wait: if comp_sizes are ALL equal to 6 (or 12?!) — THEN **BOTH** HALVES OF THE 3D ODD SLICE
    # FACTORIZE 100% EXACTLY INTO FINITE INDEPENDENT CLUSTERS!!


def part_b_3d_odd_slice_bkar_audit():
    """
    Exact non-asymptotic BKAR / cluster-expansion threshold audit of the 3D Odd Slice (m0^2 = 2)
    vs Probe 130's 4D balaban_proj (||G_4D||_1 = 3.06, F_2/F_1 = 0.40, BKAR_param = 5.22 at beta=2.40).
    """
    print("\n=== PART B: Exact Non-Asymptotic 3D Odd-Slice BKAR Parameter Audit (L = 10) ===")
    L = 10
    ks = 2.0 * np.pi * np.arange(L) / L
    d1 = np.exp(1j * ks) - 1.0
    I3 = np.eye(3, dtype=np.complex128)
    Gk = np.zeros((L, L, L, 3, 3), dtype=np.complex128)
    for nx in range(L):
        for ny in range(L):
            for nz in range(L):
                v = np.array([d1[nx], d1[ny], d1[nz]], dtype=np.complex128)
                v2 = float(np.vdot(v, v).real)
                H = (2.0 + v2) * I3 - np.outer(v, np.conj(v))
                Gk[nx, ny, nz] = np.linalg.inv(H)

    # Real-space 3D propagator G_3D(x, mu, nu)
    Gx = np.fft.ifftn(Gk, axes=(0, 1, 2)).real
    # Check G_3D(0, 0, 0) and ||G_3D||_1 = sum_{x, nu} |G_3D(x, 0, nu)|
    G00 = Gx[0, 0, 0, 0, 0]
    G_l1 = float(np.sum(np.abs(Gx[:, :, :, 0, :])))

    # Compute exact variance of a single 3D plaquette curvature F_{01}(0) = A_0(0) + A_1(e_0) - A_0(e_1) - A_1(0)
    # In units where S_quad = (beta/2) [ sum_p (F_p^a)^2 + 2 sum_e (A_e^a)^2 ] (unit-angle alpha_e = A_e / 2,
    # Wait: in unit-angle alpha_e, S = (beta/2) sum_p (F_alpha)^2 + beta sum_e (alpha_e)^2, so
    # Cov(alpha_e^a, alpha_{e'}^b) = (1/beta) delta_{ab} G_{e, e'}!
    # Check: E[alpha_p^2] = 3 * (1/beta) * Var_1col(F_p)!
    # Let's compute Var_1col(F_p) = mean_k (v_p^T G(k) conj(v_p)):
    dx, dy, dz = np.broadcast_arrays(d1[:, None, None], d1[None, :, None], d1[None, None, :])
    vp = np.stack([-dy, dx, np.zeros_like(dx)], axis=-1)
    var_Fp_1col = float(np.mean(np.einsum("...m,...mn,...n->...", vp, Gk, np.conj(vp)).real))
    var_Ae_1col = float(G00)

    # Now compute the exact non-Abelian cubic/commutator ratio E[|F_2|^2] / E[|F_1|^2] in the 3D odd slice!
    # Recall: for U_p = exp(i a_1.s) exp(i a_2.s) exp(-i a_3.s) exp(-i a_4.s) (unit-angle a = theta/2),
    #   F_1 = a_1 + a_2 - a_3 - a_4
    #   F_2 = -(a_1 x a_2 + a_3 x a_4 - (a_1 + a_2) x (a_3 + a_4))   [BCH: e^{i u.s} e^{i v.s} = e^{i(u+v - u x v + ...).s}!]
    # Check norm! For two independent vectors u, v with E[u_a u_b] = sigma^2 delta_{ab}:
    #   E[|u x v|^2] = 6 sigma^4!
    # Let's compute E[|F_2|^2] EXACTLY via Gaussian Wick's theorem from the 4x4 covariance matrix C_4 of (a_1, a_2, a_3, a_4)!
    # Indices of the 4 links of plaquette (0,1) at (0,0,0):
    #   1: ((0,0,0), 0),  2: ((1,0,0), 1),  3: ((0,1,0), 0),  4: ((0,0,0), 1)
    pts = [((0,0,0), 0), ((1,0,0), 1), ((0,1,0), 0), ((0,0,0), 1)]
    C4 = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            r_i, m_i = pts[i]
            r_j, m_j = pts[j]
            dr = ((r_i[0]-r_j[0]) % L, (r_i[1]-r_j[1]) % L, (r_i[2]-r_j[2]) % L)
            C4[i, j] = Gx[dr[0], dr[1], dr[2], m_i, m_j]

    # Exact F_2 = -(a_1 x a_2 + a_3 x a_4 - (a_1 + a_2) x (a_3 + a_4)) = sum_{i<j} c_{ij} (a_i x a_j)
    # Coefficients c_{ij} (i < j):
    #   (0,1): -1, (0,2): +1, (0,3): +1, (1,2): +1, (1,3): +1, (2,3): -1
    # Check: -a1 x a2 - a3 x a4 + a1 x a3 + a1 x a4 + a2 x a3 + a2 x a4!
    # Wait: verify with exact SU(2) BCH at small a!
    # For Gaussian a_i with Cov(a_i^c, a_j^d) = C4[i,j] delta_{cd} / beta:
    #   E[(a_i x a_j) . (a_k x a_l)] = (6 / beta^2) * (C4[i,k]*C4[j,l] - C4[i,l]*C4[j,k])!
    #   (Check for i=k, j=l independent: 6 * C[i,i]*C[j,j] / beta^2! EXACT!)
    pairs = [(0,1,-1.0), (0,2,+1.0), (0,3,+1.0), (1,2,+1.0), (1,3,+1.0), (2,3,-1.0)]
    ef2_coeff = 0.0
    for (i, j, cij) in pairs:
        for (k, l, ckl) in pairs:
            ef2_coeff += cij * ckl * 6.0 * (C4[i, k]*C4[j, l] - C4[i, l]*C4[j, k])
    ef1_coeff = 3.0 * var_Fp_1col
    # Notice: E[|F_1|^2] = ef1_coeff / beta,  E[|F_2|^2] = ef2_coeff / beta^2
    # ==> ratio E[|F_2|^2] / E[|F_1|^2] = (ef2_coeff / ef1_coeff) / beta!
    # Also RMS(V3) = beta * E[(F_1 . F_2)^2]^{1/2} ~ sqrt(ef1_coeff * ef2_coeff / beta)!
    print("  3D Odd Slice (m0^2 = 2, L = %d):" % L)
    print("    G_3D(0,0)            = %.6f  (link RMS angle at b=2.4: %.1f deg)" % (
        G00, math.degrees(math.sqrt(3.0 * G00 / 2.40))))
    print("    ||G_3D||_1           = %.6f  (vs 4D balaban_proj ||G_4D||_1 = 3.06)" % G_l1)
    print("    Var_1col(F_p)        = %.6f  (plaq RMS angle at b=2.4: %.1f deg)" % (
        var_Fp_1col, math.degrees(math.sqrt(3.0 * var_Fp_1col / 2.40))))
    print("    E[|F_2|^2]/E[|F_1|^2] = %.6f / beta  (vs 4D balaban_proj 0.381 / beta!)" % (ef2_coeff / ef1_coeff))
    print("\n  beta  | F2/F1 (RMS) | RMS_alp_e(deg) | RMS_alp_p(deg) | P(alp_p > 90 deg, Gauss)")
    for beta in [1.40, 1.80, 2.00, 2.40, 4.00, 8.00, 12.0]:
        r_f2f1 = math.sqrt((ef2_coeff / ef1_coeff) / beta)
        rms_e = math.degrees(math.sqrt(3.0 * G00 / beta))
        rms_p = math.degrees(math.sqrt(3.0 * var_Fp_1col / beta))
        # Chi_3 tail P(|X| > pi/2) where X ~ N(0, sigma^2 I_3), sigma^2 = var_Fp_1col / beta
        sig = math.sqrt(var_Fp_1col / beta)
        t = (0.5 * math.pi) / sig
        # Exact chi_3 tail: erfc(t/sqrt(2)) + sqrt(2/pi) * t * exp(-t^2/2)
        p90 = math.erfc(t / math.sqrt(2.0)) + math.sqrt(2.0 / math.pi) * t * math.exp(-0.5 * t * t)
        print("  %5.2f | %11.4f | %14.2f | %14.2f | %.4e" % (beta, r_f2f1, rms_e, rms_p, p90))


if __name__ == "__main__":
    part_a_verify_bcc_3d_factorization(4)
    part_b_3d_odd_slice_bkar_audit()
    print("\nElapsed: %.2fs" % (time.time() - t0))
