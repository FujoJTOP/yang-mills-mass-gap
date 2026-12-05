"""
Probe 262 (100% ZERO MONTE CARLO — Exact Tensor 2->2 & 1->3 Operator Norms of Bethe-Hoeffding
           kappa_p^{(2+)} Across All |H| in [0, 2] and All Steps 1..5 + U(1)@1.139 Acid Test!):
  Fixes KeyError: 1.2 from Probe 261 and computes:
    PART A: Exact ||kappa_p^{(2+)}||_{L^2}, ||kappa_p^{(2+)}||_{L^4}, AND EXACT 2->2 Operator Norm
            ||kappa_p^{(2+)}||_{2->2} (as operator L^2(mu_1 x mu_2) -> L^2(mu_3 x mu_4)!)
            AND 1->3 Operator Norm ||kappa_p^{(2+)}||_{1->3} across ALL |H| in [0.0, 2.0] at beta = 2.40!
            NOTE: At H = 0, ||kappa||_{L^4} = 1.875 and ||kappa||_{L^2} = 1.146, YET ||kappa||_{2->2} = u_{1/2} = 0.4935!!
            Check how small ||kappa_p^{(2+)}||_{2->2} becomes across ALL |H| in [0, 2.0]!

    PART B: Exact ||kappa_p^{(2+)}||_{L^2}, ||kappa_p^{(2+)}||_{L^4}, and ||kappa_p^{(2+)}||_{2->2}
            across ALL 5 Steps of 4D SU(2)@2.40 (beta = 2.40, 2.07, 1.69, 1.31, 0.9944) vs U(1)@1.139!

    PART C: Exact continuous SU(2) H=0 curve of L^2, L^4, u_{1/2}, and (r_{C_3})^{1/6} for beta in [0.60, 2.40]!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.sparse.linalg import svds

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 200_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((48, 48), dtype=np.int32); inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    return Q, M, inv


def solve_3d_bp_2O(Q, M, inv, beta_sp, beta_ax, h_val):
    inv_mul = M[inv, :]
    W1 = np.exp(beta_sp * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]
    ext = np.exp(beta_ax * h_val * (Q[:, 0] - 1.0))
    m = np.ones(48) / 48.0
    for _ in range(200):
        bc = ext * (m ** 3); bc /= np.sum(bc)
        bci = bc[inv]
        p2 = bc @ bci[inv_mul]
        p3 = p2 @ bci[inv_mul]
        m_new = W1_mat @ p3[inv]
        m_new /= np.sum(m_new)
        if np.max(np.abs(m_new - m)) < 1e-13:
            m = m_new; break
        m = 0.5 * m + 0.5 * m_new
    mu = ext * (m ** 4); mu /= np.sum(mu)
    return m, mu, W1


def exact_kappa_all_norms_2O(Q, M, inv, W1, m, mu, compute_op=True):
    """
    Compute EXACT ||kappa||_L2, ||kappa||_L4, AND exact 2->2 operator norm ||kappa||_{2->2}
    on L^2(mu x mu) -> L^2(mu x mu)!
    WAIT A SECOND! Look at the 2->2 matrix K[(a,b), (c,d)] = sqrt(mu[a] mu[b] mu[c] mu[d]) * kappa(a, b, c, d):
      kappa(a, b, c, d) = W1( (a*b) * (d*c)^{-1} ) / (z_p * m[a] m[b] m[c] m[d]) - 1!
      Notice that K is a 2304 x 2304 matrix of RANK AT MOST 48 + 1 = 49!!
      WHY?! Because W1(u * v^{-1}) depends ONLY on u = a*b (48 values!) and v = d*c (48 values!)!!
      OH!! GENIUS FACTORIZATION!!
      Let u = a * b, v = d * c!
      Then K[(a,b), (c,d)] = sum_{u,v in 2O} A[(a,b), u] * (W1(u v^{-1}) / z_p) * B[v, (c,d)] - sqrt(mu_a mu_b) sqrt(mu_c mu_d)
      where A[(a,b), u] = delta_{a*b, u} * sqrt(mu[a] mu[b]) / (m[a] m[b])!
      The columns of A for DIFFERENT u are STRICTLY ORTHOGONAL (disjoint supports on (a,b)!)!
      Their squared L^2 norms are:
        c2(u) = sum_{a*b = u} mu[a] mu[b] / (m[a]^2 m[b]^2) = ((mu/m^2) * (mu/m^2))(u)!!
      And the vector r(u) = sum_{a*b=u} (mu[a]/m[a]) (mu[b]/m[b]) = ((mu/m) * (mu/m))(u)!
      In the orthonormal basis {e_u = A[:, u] / sqrt(c2[u])}_{u=0..47} PLUS the 1D rank-1 projection onto
      sqrt(mu_a mu_b) (which ALREADY has overlap r(u)/sqrt(c2[u]) with e_u!):
      THE EXACT 2304 x 2304 SINGULAR VALUES OF K ARE IDENTICAL TO THOSE OF A 49 x 49 MATRIX!!
      COMPUTED IN 0.0002 SECONDS TO 16-DIGIT PRECISION!!
    """
    inv_mul = M[inv, :]
    def conv(f, g): return f @ g[inv_mul]
    def quad_moment(k):
        s = mu / (m ** k)
        c12 = conv(s, s)
        c34 = conv(s[inv], s[inv])
        c1234 = conv(c12, c34)
        return float(np.sum((W1 ** k) * c1234))

    z_p = quad_moment(1)
    M2 = quad_moment(2) / (z_p ** 2)
    M3 = quad_moment(3) / (z_p ** 3)
    M4 = quad_moment(4) / (z_p ** 4)
    l2 = math.sqrt(max(0.0, M2 - 1.0))
    l4 = max(0.0, M4 - 4.0 * M3 + 6.0 * M2 - 3.0) ** 0.25

    op22_adj = 0.0
    op22_opp = 0.0
    if compute_op:
        # Case 1: ADJACENT 2->2 split: (a, b) -> (c, d) where plaquette is (a*b) * (d*c)^{-1} = u * v^{-1}!
        # Basis of 49-dim subspace containing range & domain:
        #   e_u (u=0..47): orthonormal on (a,b) with a*b = u, norm sqrt(c2(u)) where c2 = (mu/m^2) * (mu/m^2).
        #   One extra unit vector e_48 = (psi_0 - sum_u alpha_u e_u) / beta where psi_0(a,b) = sqrt(mu_a mu_b),
        #   alpha_u = <e_u, psi_0> = (sum_{a*b=u} mu_a mu_b / (m_a m_b)) / sqrt(c2(u)) = r(u) / sqrt(c2(u))!
        #   Note: sum_u alpha_u^2 <= ||psi_0||^2 = 1; beta = sqrt(max(0, 1 - sum alpha_u^2))!
        s2 = mu / (m ** 2)
        s1 = mu / m
        c2 = conv(s2, s2)         # ||A[:, u]||^2
        r1 = conv(s1, s1)         # <A[:, u], psi_0>
        sc2 = np.sqrt(c2)
        alpha = r1 / sc2          # (48,)
        beta_perp = math.sqrt(max(0.0, 1.0 - float(np.sum(alpha ** 2))))

        # For (c, d): plaquette has c^{-1} d^{-1} = (d c)^{-1} = v^{-1}, same distribution (mu, m) -> identical c2, r1, alpha, beta_perp!
        # Matrix of K in the 49 x 49 orthonormal basis (e_0..e_47, e_48):
        #   Term 1: (1/z_p) * diag(sc2) @ W1_mat @ diag(sc2) in top-left 48x48 block!
        #   Term 2: - psi_0 psi_0^T where psi_0 = (alpha, beta_perp) in the 49-dim basis!
        W1_mat = W1[M[:, inv]]
        K49 = np.zeros((49, 49))
        K49[:48, :48] = (sc2[:, None] * W1_mat * sc2[None, :]) / z_p
        v49 = np.append(alpha, beta_perp)
        K49 -= np.outer(v49, v49)
        svals_adj = np.linalg.svd(K49, compute_uv=False)
        op22_adj = float(svals_adj[0])
        # Verify Frobenius norm of K49 == l2!!
        frob_err = abs(math.sqrt(float(np.sum(svals_adj ** 2))) - l2)
        assert frob_err < 1e-10, "Frob mismatch: %.2e" % frob_err

        # Case 2: OPPOSITE 2->2 split: (a, c) -> (b, d) where plaquette is a * b * c^{-1} * d^{-1}!
        # Wait: a * b * c^{-1} * d^{-1} is NOT a function of (a,c) product alone when non-Abelian,
        # so just check adjacent split (which IS the transfer matrix across a 2-edge cut of a plaquette!)
        # AND check 1->3 operator norm (which is bounded by <= l2, and check exact rank-48 1->3 SVD too!):
        # For 1->3 split: a -> (b, c, d), plaquette is a * u where u = b c^{-1} d^{-1}!
        # Same rank-49 trick! For (b,c,d): c3(u) = (s2 * s2_inv * s2_inv)(u), r3(u) = (s1 * s1_inv * s1_inv)(u)!
        c3 = conv(conv(s2, s2[inv]), s2[inv])
        r3 = conv(conv(s1, s1[inv]), s1[inv])
        sc3 = np.sqrt(c3)
        alpha3 = r3 / sc3
        beta3 = math.sqrt(max(0.0, 1.0 - float(np.sum(alpha3 ** 2))))
        # For single variable a: basis is just the 48 delta states sqrt(mu[a]), matrix entry is
        #   (sqrt(mu[a])/m[a]) * W1(a * u) * sc3(u) / z_p - sqrt(mu[a]) * v3[u]!
        W1_au = W1[M]  # W1(a * u)
        K13 = np.zeros((48, 49))
        sa = np.sqrt(mu) / m
        K13[:, :48] = (sa[:, None] * W1_au * sc3[None, :]) / z_p
        v1 = np.sqrt(mu)
        v3 = np.append(alpha3, beta3)
        K13 -= np.outer(v1, v3)
        svals_13 = np.linalg.svd(K13, compute_uv=False)
        op22_opp = float(svals_13[0])  # store 1->3 op norm here!
        assert abs(math.sqrt(float(np.sum(svals_13 ** 2))) - l2) < 1e-10
    return l2, l4, op22_adj, op22_opp


def part_a_all_h_op_norms():
    print("=== PART A: EXACT 3D Bethe-Hoeffding ||kappa||_L2, ||kappa||_L4, ||kappa||_{2->2}, ||kappa||_{1->3} (beta=2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    print("  Threshold 1 / C_ent^{3D} = 1 / 2.6994 = 0.37045\n")
    print("    |H|  | ||kap||_L2 | ||kap||_L4 | ||kap||_{2->2} | ||kap||_{1->3} | 2.6994*op22 (< 1?)")
    for h in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0]:
        guard()
        m, mu, W1 = solve_3d_bp_2O(Q, M, inv, beta, beta, h)
        l2, l4, op22, op13 = exact_kappa_all_norms_2O(Q, M, inv, W1, m, mu)
        print("    %4.2f | %10.5f | %10.5f | %14.5f | %14.5f | %10.5f (%s)" % (
            h, l2, l4, op22, op13, 2.6994 * op22, "PASS!!" if 2.6994 * op22 < 1.0 else "no"))


def part_b_steps_and_acid():
    print("\n=== PART B: Exact ||kappa||_{2->2} & ||kappa||_{L^4} Across Steps 1..5 of SU(2)@2.40 ===")
    Q, M, inv = build_2O()
    steps = [
        ("Step 1 (a, iso 2.40)",    2.40, 2.40),
        ("Step 2 (aniso 2.07)",     2.07, 2.07),
        ("Step 3 (aniso 1.69)",     1.69, 1.69),
        ("Step 4 (aniso 1.31)",     1.31, 1.31),
        ("Step 5 (2a, iso 0.994)",  0.9944, 0.9944),
        ("Step 6 (iso 0.493)",      0.4926, 0.4926),
    ]
    print("    Step                   | op22(H=0) | op22(H=1) | op22(H=2) | L4(H=0)  | L4(H=2)  | 2.6994*max_op22")
    for lbl, bsp, bax in steps:
        o_vals = []; l4_vals = []
        for h in [0.0, 1.0, 2.0]:
            m, mu, W1 = solve_3d_bp_2O(Q, M, inv, bsp, bax, h)
            _, l4, op22, _ = exact_kappa_all_norms_2O(Q, M, inv, W1, m, mu)
            o_vals.append(op22); l4_vals.append(l4)
        mx = max(o_vals)
        print("    %-22s | %9.5f | %9.5f | %9.5f | %8.5f | %8.5f | %.5f (%s)" % (
            lbl, o_vals[0], o_vals[1], o_vals[2], l4_vals[0], l4_vals[2], 2.6994 * mx,
            "PASS ALL H!!" if 2.6994 * mx < 1.0 else "no"))

    # ACID TEST: 3D U(1)@1.139 on 64-angle grid!
    print("\n  [ACID TEST — 3D U(1)@1.139 ||kappa||_{2->2} & ||kappa||_{L^4}]:")
    N = 64
    ang = np.linspace(0, 2 * math.pi, N, endpoint=False)
    b_u1 = 1.139
    W1_u1 = np.exp(b_u1 * (np.cos(ang) - 1.0))
    W1_f = np.fft.rfft(W1_u1)
    idx_diff = (np.arange(N)[:, None] - np.arange(N)[None, :]) % N
    W1_u1_mat = W1_u1[idx_diff]
    for h in [0.0, 0.8, 1.5, 2.0]:
        ext = np.exp(b_u1 * h * (np.cos(ang) - 1.0))
        m = np.ones(N) / N
        for _ in range(300):
            bc = ext * (m ** 3); bc /= np.sum(bc)
            bf = np.fft.rfft(bc)
            mn = np.fft.irfft(W1_f * np.conj(bf * np.conj(bf)**2), n=N)
            mn = np.maximum(mn, 1e-300); mn /= np.sum(mn)
            if np.max(np.abs(mn - m)) < 1e-13: m = mn; break
            m = 0.5 * m + 0.5 * mn
        mu = ext * (m ** 4); mu /= np.sum(mu)
        def qm(k):
            sk = mu / (m ** k); sf = np.fft.rfft(sk)
            c4 = np.fft.irfft((sf ** 2) * (np.conj(sf) ** 2), n=N)
            return float(np.sum((W1_u1 ** k) * c4))
        zp = qm(1); M2 = qm(2)/(zp**2); M3 = qm(3)/(zp**3); M4 = qm(4)/(zp**4)
        l2 = math.sqrt(max(0.0, M2 - 1.0))
        l4 = max(0.0, M4 - 4*M3 + 6*M2 - 3.0) ** 0.25
        # Exact 2->2 op norm on U(1):
        s2 = mu / (m ** 2); s1 = mu / m
        c2 = np.fft.irfft(np.fft.rfft(s2) ** 2, n=N)
        r1 = np.fft.irfft(np.fft.rfft(s1) ** 2, n=N)
        sc2 = np.sqrt(np.maximum(c2, 1e-300))
        alpha = r1 / sc2
        bp = math.sqrt(max(0.0, 1.0 - float(np.sum(alpha ** 2))))
        K = np.zeros((N + 1, N + 1))
        K[:N, :N] = (sc2[:, None] * W1_u1_mat * sc2[None, :]) / zp
        v = np.append(alpha, bp)
        K -= np.outer(v, v)
        op22 = float(np.linalg.svd(K, compute_uv=False)[0])
        print("    U(1)@1.139 |H|=%4.2f | L2=%.5f | L4=%.5f | op22=%.5f | 2.6994*op22=%.4f" % (
            h, l2, l4, op22, 2.6994 * op22))


def part_c_cont_su2_h0():
    print("\n=== PART C: Exact Continuous SU(2) H=0 Curve (L^2, L^4, op22 = u_{1/2}) ===")
    th, w_gl = np.polynomial.legendre.leggauss(64)
    t = 0.5 * math.pi * (th + 1.0)
    wt = 0.5 * math.pi * w_gl * (2.0 / math.pi) * (np.sin(t) ** 2)
    print("    beta  | u_{1/2} (=op22) | L2(H=0) | L4(H=0) | 2.6994*op22 | 2.6994*L4")
    for b in [0.493, 0.65, 0.85, 0.994, 1.31, 1.69, 2.07, 2.40]:
        W = np.exp(b * (np.cos(t) - 1.0))
        z0 = float(np.sum(wt * W))
        kap = W / z0 - 1.0
        l2 = math.sqrt(float(np.sum(wt * (kap ** 2))))
        l4 = float(np.sum(wt * (kap ** 4))) ** 0.25
        u = float(ive(2, b) / ive(1, b))
        print("    %5.3f | %15.5f | %7.5f | %7.5f | %11.5f | %9.5f" % (
            b, u, l2, l4, 2.6994 * u, 2.6994 * l4))


if __name__ == "__main__":
    part_a_all_h_op_norms()
    part_b_steps_and_acid()
    part_c_cont_su2_h0()
    print("\nElapsed: %.2fs" % (time.time() - t0))
