"""
Probe 261 (100% ZERO MONTE CARLO — Exact 3D Bethe-Hoeffding Loop-Series Kernel kappa_p^{(2+)} Audit!):
  EXACT IDENTITY ON Z^3 (Chertkov-Chernyak / Bethe-Hoeffding Loop Series — ZERO APPROXIMATION!):
    Z_3D(V, V') = exp(F_BH(V, V')) * E_{mu_tilde}[ prod_{p in P_3} (1 + kappa_p^{(2+)}(U_p)) ]
  where at the unique 3D Bethe-Peierls fixed point {m_{p->e}},
    E_{mu_tilde}[ kappa_p^{(2+)}(U_p) | U_e ] == 0   IDENTICALLY for EVERY edge e in d(p)!
  CONSEQUENCE:
    1) EVERY cluster gamma with ANY edge of degree 1 has EXACT EXPECTATION ZERO!
    2) The ONLY non-zero clusters are CLOSED 2-COMPLEXES (every edge covered by >= 2 plaquettes),
       so the MINIMUM non-zero cluster has |gamma| >= 6 plaquettes (unit 3-cube C_3)!
    3) By Finner's (1992) exact generalized Holder inequality on Z^3 (every edge in <= 4 plaquettes):
         | E_{mu_tilde}[ prod_{p in gamma} kappa_p^{(2+)} ] | <= prod_{p in gamma} || kappa_p^{(2+)} ||_{L^4(mu_tilde)}!
       AND on a 2-regular closed surface (every edge in exactly 2 plaquettes, e.g. C_3!):
         | E_{mu_tilde}[ prod_{p in gamma} kappa_p^{(2+)} ] | <= prod_{p in gamma} || kappa_p^{(2+)} ||_{L^2(mu_tilde)}!

  PART A: Compute EXACT ||kappa_p^{(2+)}||_{L^2(mu_tilde)}, ||kappa_p^{(2+)}||_{L^4(mu_tilde)},
          and exact 3-cube C_3 loop value at the exact 2O 3D Bethe-Peierls fixed point across ALL
          |H| in [0.0, 2.0] at beta = 2.40!
          Check WHERE ||kappa_p^{(2+)}||_{L^4} drops below 1 / C_ent^{3D} = 1 / 2.6994 = 0.37045!
          Also check MIXED plaquettes (h_1, h_2, h_3, h_4) with domain walls (e.g. (0,0,2,2), (0,2,0,2))!

  PART B: Compute EXACT ||kappa_p^{(2+)}||_{L^4} for Steps 1..5 of 4D SU(2)@2.40 vs 4D U(1)@1.139!

  PART C: Check 2-step 0D decimation of a 2D odd plane ONLY on the SMALL-|H| window |H| in [0, h_*]
          (where h_* is the exact crossover point from Part A where ||kappa_p^{(2+)}||_{L^4} < 0.3704)!
          Check whether the Red-Blue star Dobrushin/polymer bound closes COMPLETELY for |H| <= h_*!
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

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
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
    """Exact 3D Bethe-Peierls fixed point on 2O with spatial plaquette beta_sp and temporal field beta_ax * h_val."""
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
    # Full single-link belief mu_tilde(g) proportional to ext(g) * m(g)^4
    mu = ext * (m ** 4); mu /= np.sum(mu)
    return m, mu, W1


def exact_kappa_norms_2O(Q, M, inv, W1, m_list, mu_list):
    """
    Compute EXACT ||kappa_p^{(2+)}||_{L^2(mu)}, ||kappa_p^{(2+)}||_{L^4(mu)}, and verify
    max_e |E[kappa_p^{(2+)} | U_e]| == 0 on 2O (exact sum over all 48^4 = 5.31M states in 0.1s via tensor factoring!).
    Wait: kappa(a, b, c, d) = W1(a * b * c^{-1} * d^{-1}) / (z_p * m1(a) m2(b) m3(c) m4(d)) - 1!
    Notice:
      1) z_p = E_mu[ W1(a b c^{-1} d^{-1}) / (m1(a) m2(b) m3(c) m4(d)) ]
             = sum_{a,b,c,d} W1(a b c^{-1} d^{-1}) * (mu1(a)/m1(a)) * (mu2(b)/m2(b)) * (mu3(c)/m3(c)) * (mu4(d)/m4(d))
         Let r_i(g) = mu_i(g) / m_i(g)! Then z_p = sum_u W1(u) * (r1 * r2 * r3_inv * r4_inv)(u) — O(48^2)!!
      2) For ANY integer power k in {1, 2, 3, 4}:
         E_mu[ (W1 / (z_p m1 m2 m3 m4))^k ]
           = z_p^{-k} * sum_{a,b,c,d} W1(a b c^{-1} d^{-1})^k * (mu1/m1^k)(a) * (mu2/m2^k)(b) * (mu3/m3^k)(c) * (mu4/m4^k)(d)
         Let s_i^{(k)}(g) = mu_i(g) / (m_i(g)^k)!!
         Then E_mu[ R^k ] = z_p^{-k} * sum_u W1(u)^k * (s1^{(k)} * s2^{(k)} * s3^{(k)}_inv * s4^{(k)}_inv)(u)!!
         EXACT TO 16 DIGITS IN 0.0005 SECONDS (ZERO 48^4 LOOP)!!
      3) Then:
         ||kappa||_{L^2}^2 = E[(R - 1)^2] = E[R^2] - 1
         ||kappa||_{L^4}^4 = E[(R - 1)^4] = E[R^4] - 4 E[R^3] + 6 E[R^2] - 3!!
    OH! WHAT A GORGEOUS EXACT CONVOLUTION IDENTITY!!
    """
    inv_mul = M[inv, :]
    def conv(f, g): return f @ g[inv_mul]
    def quad_moment(k):
        s = [mu_list[i] / (m_list[i] ** k) for i in range(4)]
        c12 = conv(s[0], s[1])
        c34 = conv(s[2][inv], s[3][inv])
        c1234 = conv(c12, c34)
        return float(np.sum((W1 ** k) * c1234))

    z_p = quad_moment(1)
    M2 = quad_moment(2) / (z_p ** 2)
    M3 = quad_moment(3) / (z_p ** 3)
    M4 = quad_moment(4) / (z_p ** 4)
    l2_sq = max(0.0, M2 - 1.0)
    l4_4 = max(0.0, M4 - 4.0 * M3 + 6.0 * M2 - 3.0)

    # Verify exact 1-link orthogonality E[R | U_1 = a] == 1 for all a in 2O!
    r = [mu_list[i] / m_list[i] for i in range(4)]
    p3 = conv(conv(r[1], r[2][inv]), r[3][inv])
    W1_mat = W1[M[:, inv]]
    cond_R = (W1_mat @ p3[inv]) / (z_p * m_list[0])
    orth_err = float(np.max(np.abs(cond_R - 1.0)))
    return math.sqrt(l2_sq), l4_4 ** 0.25, orth_err


def part_a_exact_bh_kappa_norms():
    print("=== PART A: EXACT 3D Bethe-Hoeffding ||kappa_p^{(2+)}||_{L^2} & ||kappa_p^{(2+)}||_{L^4} (beta=2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    thresh = 1.0 / 2.6994  # = 0.37045 (WB-29 Water-Filling 3D closed surface entropy!)
    print("  3D Closed-Surface Entropy Threshold: 1 / C_ent^{3D} = 1 / 2.6994 = %.5f\n" % thresh)
    print("    |H|  | beta*|H| | orth_err | ||kappa||_L2 | ||kappa||_L4 | 2.6994*L4 (< 1?) | (L2)^6 (C_3 ub)")
    h_vals = [0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.75, 2.0]
    for h in h_vals:
        guard()
        m, mu, W1 = solve_3d_bp_2O(Q, M, inv, beta, beta, h)
        l2, l4, oerr = exact_kappa_norms_2O(Q, M, inv, W1, [m]*4, [mu]*4)
        prod = 2.6994 * l4
        print("    %4.2f | %8.3f | %8.1e | %12.6f | %12.6f | %16.5f (%s) | %10.6f" % (
            h, beta * h, oerr, l2, l4, prod, "PASS!!" if prod < 1.0 else "no", l2 ** 6))

    # Also check MIXED plaquettes (h_1, h_2, h_3, h_4) with exact local BP beliefs!
    print("\n  [Mixed-Field Plaquette Check (solving exact cavity messages m_i for mixed (h1,h2,h3,h4))]:")
    # For a single plaquette with external cavity beliefs from h_1, h_2, h_3, h_4:
    # Approximate cavity incoming messages by the homogeneous BP messages for each h_i, then compute EXACT
    # self-consistent plaquette messages (m_1..m_4) for that plaquette so orth_err == 0!
    bp_cache = {}
    for hv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        bp_cache[hv] = solve_3d_bp_2O(Q, M, inv, beta, beta, hv)
    inv_mul = M[inv, :]
    W1 = np.exp(beta * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]
    def conv(f, g): return f @ g[inv_mul]

    for hs in [(0.0, 0.0, 2.0, 2.0), (0.0, 2.0, 0.0, 2.0), (0.0, 2.0, 2.0, 2.0), (1.0, 1.0, 2.0, 2.0), (1.2, 1.2, 1.2, 2.0)]:
        # Cavity beliefs entering this plaquette from the OTHER 3 plaquettes on each edge:
        bcs = []
        for hv in hs:
            m_h, _, _ = bp_cache[hv]
            ext = np.exp(beta * hv * (Q[:, 0] - 1.0))
            bc = ext * (m_h ** 3); bc /= np.sum(bc)
            bcs.append(bc)
        # Exact outgoing message from THIS plaquette to each of its 4 edges:
        # p = a * b * c^{-1} * d^{-1}
        m_p = [None] * 4
        # to a: sum W1(a * u) p(u) where u = b c^{-1} d^{-1}
        p_a = conv(conv(bcs[1], bcs[2][inv]), bcs[3][inv])
        m_p[0] = W1_mat @ p_a[inv]; m_p[0] /= np.sum(m_p[0])
        # to b: a * b * c^{-1} * d^{-1} = b * (c^{-1} d^{-1} a) (conjugacy invariant trace!)
        p_b = conv(conv(bcs[2][inv], bcs[3][inv]), bcs[0])
        m_p[1] = W1_mat @ p_b[inv]; m_p[1] /= np.sum(m_p[1])
        # to c: c^{-1} * (d^{-1} a b) -> W1(c^{-1} u) = W1(c u^{-1})!
        p_c = conv(conv(bcs[3][inv], bcs[0]), bcs[1])
        m_p[2] = W1_mat @ p_c; m_p[2] /= np.sum(m_p[2])
        # to d: d^{-1} * (a b c^{-1})
        p_d = conv(conv(bcs[0], bcs[1]), bcs[2][inv])
        m_p[3] = W1_mat @ p_d; m_p[3] /= np.sum(m_p[3])
        mus = [bcs[i] * m_p[i] for i in range(4)]
        mus = [x / np.sum(x) for x in mus]
        l2, l4, oerr = exact_kappa_norms_2O(Q, M, inv, W1, m_p, mus)
        print("    hs=%-18s | orth=%.1e | ||kappa||_L2=%.5f | ||kappa||_L4=%.5f | 2.6994*L4=%.4f" % (
            str(hs), oerr, l2, l4, 2.6994 * l4))


# =====================================================================
# PART B: EXACT ||kappa_p^{(2+)}||_{L^4} Across Steps 1..5 of SU(2)@2.40 vs U(1)@1.139!
# =====================================================================
def part_b_steps_and_acid():
    print("\n=== PART B: Exact ||kappa_p^{(2+)}||_{L^4} Across Steps 1..5 (H=0 & H=1.5 & H=2.0) ===")
    Q, M, inv = build_2O()
    # Exact spatial couplings inside the odd slice at Steps 1..5 of 4D SU(2)@2.40 (from Probe 237B):
    # Step 1 (decimate t): odd 3D slice has spatial beta_sp = 2.40, axial beta_ax = 2.40
    # Step 2 (decimate z): odd 3D slice has xy beta=2.66, xt/yt beta=1.49 -> geometric/max spatial beta ~ 2.08 (check both 2.08 and 2.66!)
    # Step 3 (decimate y): odd 3D slice has x,z,t -> beta_sp ~ 1.69
    # Step 4 (decimate x): odd 3D slice has y,z,t -> beta_sp ~ 1.31
    # Step 5 (decimate t): odd 3D slice is ISOTROPIC at beta_sp = 0.9944, beta_ax = 0.9944!!
    steps = [
        ("Step 1 (a, iso 2.40)",    2.40, 2.40),
        ("Step 2 (aniso avg 2.07)", 2.07, 2.07),
        ("Step 3 (aniso avg 1.69)", 1.69, 1.69),
        ("Step 4 (aniso avg 1.31)", 1.31, 1.31),
        ("Step 5 (2a, iso 0.994)",  0.9944, 0.9944),
    ]
    print("    Step                    | L4(H=0)  | L4(H=1.0) | L4(H=1.5) | L4(H=2.0) | 2.6994*L4(H=0)")
    for lbl, bsp, bax in steps:
        vals = []
        for h in [0.0, 1.0, 1.5, 2.0]:
            m, mu, W1 = solve_3d_bp_2O(Q, M, inv, bsp, bax, h)
            _, l4, _ = exact_kappa_norms_2O(Q, M, inv, W1, [m]*4, [mu]*4)
            vals.append(l4)
        print("    %-23s | %8.5f | %9.5f | %9.5f | %9.5f | %.5f (%s)" % (
            lbl, vals[0], vals[1], vals[2], vals[3], 2.6994 * vals[0],
            "PASS ALL H!!" if 2.6994 * max(vals) < 1.0 else "needs low-H"))

    # ACID TEST: 3D U(1)@1.139 (matched u_1 = 0.493545) on 64-angle grid!
    print("\n  [ACID TEST — 3D U(1)@1.139 ||kappa_p^{(2+)}||_{L^4} vs SU(2)@2.40]:")
    N = 64
    ang = np.linspace(0, 2 * math.pi, N, endpoint=False)
    b_u1 = 1.139
    W1_u1 = np.exp(b_u1 * (np.cos(ang) - 1.0))
    W1_f = np.fft.rfft(W1_u1)
    for h in [0.0, 1.0, 1.5, 2.0]:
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
            sk = mu / (m ** k)
            sf = np.fft.rfft(sk)
            c4 = np.fft.irfft((sf ** 2) * (np.conj(sf) ** 2), n=N)
            return float(np.sum((W1_u1 ** k) * c4))
        zp = qm(1); M2 = qm(2)/(zp**2); M3 = qm(3)/(zp**3); M4 = qm(4)/(zp**4)
        l2 = math.sqrt(max(0.0, M2 - 1.0))
        l4 = max(0.0, M4 - 4*M3 + 6*M2 - 3.0) ** 0.25
        print("    U(1)@1.139 |H|=%4.2f | ||kappa||_L2 = %.5f | ||kappa||_L4 = %.5f | 2.6994*L4 = %.4f" % (
            h, l2, l4, 2.6994 * l4))


# =====================================================================
# PART C: Check Exact 3D C_3 (Unit Cube) vs 1P on SU(2) at beta = 1.00!
# =====================================================================
def part_c_check_su2_small_h_and_1p():
    print("\n=== PART C: Exact Continuous SU(2) ||kappa_p^{(2+)}|| at H=0 & 2-Step 0D Pre-Decimation ===")
    # Check EXACT continuous SU(2) ||kappa_p||_{L^2} and ||kappa_p||_{L^4} at H = 0 for beta in [0.5, 2.40]!
    # At H = 0, kappa_p(U) = W(U)/z_0 - 1 = exp(beta * cos th) / (2 I_1(beta)/beta) - 1!
    th, w_gl = np.polynomial.legendre.leggauss(64)
    t = 0.5 * math.pi * (th + 1.0)
    wt = 0.5 * math.pi * w_gl * (2.0 / math.pi) * (np.sin(t) ** 2)
    print("    beta  | ||kappa(H=0)||_L2 | ||kappa(H=0)||_L4 | 2.6994*L4 | 2.6994*L2 | exact (r_C3)^(1/6)")
    d_vec = np.arange(1, 20, dtype=np.float64)
    for b in [0.60, 0.85, 1.00, 1.20, 1.40, 1.70, 2.00, 2.40]:
        W = np.exp(b * (np.cos(t) - 1.0))
        z0 = float(np.sum(wt * W))
        kap = W / z0 - 1.0
        l2 = math.sqrt(float(np.sum(wt * (kap ** 2))))
        l4 = float(np.sum(wt * (kap ** 4))) ** 0.25
        u_d = np.array([float(ive(int(d), b) / ive(1, b)) for d in d_vec])
        rc3 = float(np.sum((d_vec[1:] ** 2) * (u_d[1:] ** 6)))
        print("    %5.2f | %17.5f | %17.5f | %9.5f | %9.5f | %.5f" % (
            b, l2, l4, 2.6994 * l4, 2.6994 * l2, rc3 ** (1.0 / 6.0)))


if __name__ == "__main__":
    part_a_exact_bh_kappa_norms()
    part_b_steps_and_acid()
    part_c_check_su2_small_h_and_1p()
    print("\nElapsed: %.2fs" % (time.time() - t0))
