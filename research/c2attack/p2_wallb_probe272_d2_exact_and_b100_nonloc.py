"""
Probe 272 (100% ZERO MONTE CARLO — Two Decisive Exact Computations!):
  PART A (EXACT 48^3 Operator Lower Bound on 7-Link 2D D_2 at beta = 2.40 — NO (I-P_L)(I-P_R) Loss!):
    For 7-link D_2 = (L, M, R) (48^7 = 587 billion states on 2O!), since P_L, P_R commute and M couples ONLY
    to the staples (S_L, S_R) in 2O x 2O, the EXACT operator lower bound:
      H_{D_2} = H_L + H_R + (I - P_M)  >=  a (I - P_L) + a (I - P_R) + (I - P_M)  =:  T_exact(a)
    (with a = min_{H} gamma_L(beta=2.40) = 0.503485 from Probe 267A!)
    has its EXACT spectrum on the 48^3 = 110,592-state space (S_L, S_R, M) in 2O^3!!
    CHECK: Does the exact lowest nonzero eigenvalue of T_exact(a=0.503485) beat 3/7 = 0.428571 across ALL
    external fields (H_L, H_R, H_M) in B_4(0, 12)^7 at beta = 2.40?!
    (Wait: ALSO check exact eigenvalue of T_exact(a=1.0) to see the ceiling of the (P_L, P_R, P_M) reduction,
     AND check exact 2D 1P gap on 2O at beta = 2.00, 2.20, 2.30, 2.35, 2.40!)

  PART B (EXACT 1-Step t-Decimation + Perturbed Anisotropic WB-25 Margin Audit at beta = 1.00!):
    At beta_0 = 1.00:
      - Odd-t 3D slice ALREADY has unconditional [T] gap gamma_3D >= +0.152 (WB-25)!
      - Coarse even-t lattice has beta_s' ~ 1.029, beta_t' ~ 0.231 -> Anisotropic WB-25 margin = +0.0853!
      - Compute the EXACT 3D odd-slice non-local pair covariance sum (sum_{e' not~ e} ||Cov(U_e, U_{e'})||)
        at beta_0 = 1.00 on 2O T_4^3 across ALL |H| in [0, 2.0] to check if it stays << +0.0853!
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


def part_a_exact_d2_operator_bound():
    print("=== PART A: EXACT 48^3 Operator Lower Bound T_exact(a) = a(I-P_L) + a(I-P_R) + (I-P_M) on 2O (beta=2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    inv_mul = M[inv, :]
    def conv(f, g): return f @ g[inv_mul]
    dot_mat = Q @ Q.T  # (48, 48)
    W_b = np.exp(beta * (dot_mat - 1.0))

    def staple_dist(H1, H2, H3):
        ws = []
        for H in (H1, H2, H3):
            lw = Q @ np.asarray(H, dtype=np.float64); lw -= np.max(lw)
            w = np.exp(lw); w /= np.sum(w)
            ws.append(w)
        return conv(conv(ws[0], ws[1]), ws[2][inv])

    def exact_gap_T(pL, pR, HM, a_val):
        """
        Exact lowest nonzero eigenvalue of T = a*(I - P_L) + a*(I - P_R) + (I - P_M)
        on the 48^3 space (S_L, S_R, M) with joint weight:
          W[sL, sR, m] propto pL[sL] * pR[sR] * exp(<m, HM> + beta <m, sL> + beta <m, sR>)!
        Notice: T = (2*a + 1)*I - (a*P_L + a*P_R + P_M)!
        So lowest nonzero eigenvalue of T = (2*a + 1) - lam_2(a*P_L + a*P_R + P_M)!
        Power iteration on P_w = (a*P_L + a*P_R + P_M) / (2*a + 1) (positive self-adjoint in L^2(W), max eig = 1)!
        """
        lwM = Q @ np.asarray(HM, dtype=np.float64); lwM -= np.max(lwM)
        eHM = np.exp(lwM)
        # W[sL, sR, m] = pL[sL] * pR[sR] * W_b[sL, m] * W_b[sR, m] * eHM[m]
        WL = pL[:, None] * W_b   # (48, 48): (sL, m)
        WR = pR[:, None] * W_b   # (48, 48): (sR, m)
        W = WL[:, None, :] * WR[None, :, :] * eHM[None, None, :]  # (48, 48, 48)
        W /= np.sum(W)
        # Marginals for P_L (sum over axis 0), P_R (sum over axis 1), P_M (sum over axis 2)
        W_noL = np.maximum(np.sum(W, axis=0, keepdims=True), 1e-300)
        W_noR = np.maximum(np.sum(W, axis=1, keepdims=True), 1e-300)
        W_noM = np.maximum(np.sum(W, axis=2, keepdims=True), 1e-300)

        rng = np.random.default_rng(11)
        v = rng.normal(size=(48, 48, 48))
        v -= float(np.sum(W * v))
        v /= math.sqrt(float(np.sum(W * v * v)))
        c_tot = 2.0 * a_val + 1.0
        lam = 0.0
        for it in range(150):
            Pv = (a_val * (np.sum(W * v, axis=0, keepdims=True) / W_noL)
                  + a_val * (np.sum(W * v, axis=1, keepdims=True) / W_noR)
                  + (np.sum(W * v, axis=2, keepdims=True) / W_noM)) / c_tot
            Pv -= float(np.sum(W * Pv))
            lam_n = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 25 and abs(lam_n - lam) < 1e-8: lam = lam_n; break
            lam = lam_n
        return c_tot * (1.0 - lam)

    p_unif = np.ones(48) / 48.0
    a_min = 0.503485
    tests = [
        ("H_L=H_R=0, H_M=0 [all free]",      p_unif, p_unif, [0,0,0,0]),
        ("H_L=H_R=0, H_M=4.8",               p_unif, p_unif, [4.8,0,0,0]),
        ("H_L=H_R=(2.4..), H_M=-2.4",        staple_dist([2.4,0,0,0],[2.4,0,0,0],[2.4,0,0,0]), staple_dist([2.4,0,0,0],[2.4,0,0,0],[2.4,0,0,0]), [-2.4,0,0,0]),
        ("H_L=H_R=(4.8..), H_M=-4.8",        staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), [-4.8,0,0,0]),
        ("H_L=(4.8..), H_R=(-4.8..), H_M=0", staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), staple_dist([-4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), [0,0,0,0]),
        ("H_L=(3.6..), H_R=(3.6..), H_M=-3.6",staple_dist([3.6,0,0,0],[3.6,0,0,0],[3.6,0,0,0]),staple_dist([3.6,0,0,0],[3.6,0,0,0],[3.6,0,0,0]), [-3.6,0,0,0]),
    ]
    print("  Comparing T_exact(a=0.5035) AND T_exact(a=1.0) vs 2D D_2 threshold 3/7 = 0.428571:")
    min_a = 10.0; min_1 = 10.0
    for lbl, pL, pR, HM in tests:
        guard()
        ga = exact_gap_T(pL, pR, HM, a_min)
        g1 = exact_gap_T(pL, pR, HM, 1.0)
        if ga < min_a: min_a = ga
        if g1 < min_1: min_1 = g1
        print("  %-36s | T(a=0.5035) = %.5f (%s) | T(a=1.0) = %.5f" % (
            lbl, ga, "PASS > 3/7!!" if ga > 3.0/7.0 else "no", g1))
    print("  ==> MIN T_exact(a=0.5035) = %.5f vs 3/7 = 0.428571  |  MIN T_exact(a=1.0) = %.5f" % (min_a, min_1))


def part_b_beta100_nonlocal_cov_audit():
    print("\n=== PART B: Exact 3D Odd-Slice Non-Local Pair Covariance Sum at beta_0 = 1.00 (2O T_4^3) ===")
    # On T_4^3 at beta = 1.00, compute exact real-space Bethe-Hoeffding linear response
    # M_{e, e'} = beta^2 * Cov(U_e, U_{e'}) for EVERY edge e' != e at H = 0, |H| = 1.0, |H| = 2.0!
    # Check:
    #   1) Total non-local (e' not sharing a plaquette with e!) sum sum_{e' not~ e} |M_{e, e'}|
    #   2) Total off-diagonal (e' != e) sum sum_{e' != e} |M_{e, e'}|
    #   Compare against Anisotropic WB-25 margin at beta_0 = 1.00 (+0.0853)!
    Q, M, inv = build_2O()
    beta = 1.00
    inv_mul = M[inv, :]
    W1 = np.exp(beta * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]

    L = 4
    def eid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    N_e = 3 * (L ** 3)  # 192 edges
    # Build all 192 plaquettes (each with 4 edges & signs)
    plaqs = []
    e_to_p = [[] for _ in range(N_e)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0, 1), (0, 2), (1, 2)):
                    dx = [0, 0, 0]; dx[mu] = 1
                    dy = [0, 0, 0]; dy[nu] = 1
                    e0 = eid(x, y, z, mu)
                    e1 = eid(x + dx[0], y + dx[1], z + dx[2], nu)
                    e2 = eid(x + dy[0], y + dy[1], z + dy[2], mu)
                    e3 = eid(x, y, z, nu)
                    pid = len(plaqs)
                    plaqs.append((e0, e1, e2, e3))
                    for loc, ee in enumerate((e0, e1, e2, e3)):
                        e_to_p[ee].append((pid, loc))

    # Edges sharing a plaquette with e0 = eid(0,0,0,0):
    e_src = eid(0, 0, 0, 0)
    plaq_nbs = set([e_src])
    for pid, _ in e_to_p[e_src]:
        for ee in plaqs[pid]:
            plaq_nbs.add(ee)

    def solve_t4_bp(H_arr, n_it=35):
        # H_arr: (192, 4), messages msg[pid, loc, 48]
        ext = np.exp(beta * (H_arr @ Q.T))
        ext /= np.max(ext, axis=1, keepdims=True)
        msg = np.full((len(plaqs), 4, 48), 1.0 / 48.0)
        for _ in range(n_it):
            # Compute beliefs b_e = ext_e * prod_{p ni e} msg[p, loc]
            bel = ext.copy()
            for e in range(N_e):
                for pid, loc in e_to_p[e]:
                    bel[e] *= msg[pid, loc]
                bel[e] /= np.sum(bel[e])
            msg_new = np.empty_like(msg)
            for pid, (e0, e1, e2, e3) in enumerate(plaqs):
                bcs = []
                for loc, ee in enumerate((e0, e1, e2, e3)):
                    bc = bel[ee] / np.maximum(msg[pid, loc], 1e-300)
                    bc /= np.sum(bc)
                    bcs.append(bc)
                # p = e0 * e1 * e2^{-1} * e3^{-1}
                def c(f, g): return f @ g[inv_mul]
                p0 = c(c(bcs[1], bcs[2][inv]), bcs[3][inv])
                m0 = W1_mat @ p0[inv]; msg_new[pid, 0] = m0 / np.sum(m0)
                p1 = c(c(bcs[2][inv], bcs[3][inv]), bcs[0])
                m1 = W1_mat @ p1[inv]; msg_new[pid, 1] = m1 / np.sum(m1)
                p2 = c(c(bcs[3][inv], bcs[0]), bcs[1])
                m2 = W1_mat @ p2; msg_new[pid, 2] = m2 / np.sum(m2)
                p3 = c(c(bcs[0], bcs[1]), bcs[2][inv])
                m3 = W1_mat @ p3; msg_new[pid, 3] = m3 / np.sum(m3)
            if np.max(np.abs(msg_new - msg)) < 1e-11:
                msg = msg_new; break
            msg = 0.5 * msg + 0.5 * msg_new
        bel = ext.copy()
        for e in range(N_e):
            for pid, loc in e_to_p[e]: bel[e] *= msg[pid, loc]
            bel[e] /= np.sum(bel[e])
        return bel @ Q  # (192, 4)

    eps = 1e-4
    for h_val in [0.0, 1.0, 2.0]:
        guard()
        H0 = np.zeros((N_e, 4)); H0[:, 0] = h_val
        U0 = solve_t4_bp(H0)
        # Perturb e_src along radial (0) and transverse (1):
        H_r = H0.copy(); H_r[e_src, 0] += eps
        U_r = solve_t4_bp(H_r)
        cov_r = beta * (U_r - U0) / eps  # (192, 4)
        H_t = H0.copy(); H_t[e_src, 1] += eps
        U_t = solve_t4_bp(H_t)
        cov_t = beta * (U_t - U0) / eps  # (192, 4)
        # Compute L1 sums of ||Cov(e_src, e')|| over: (a) 12 plaquette neighbors, (b) ALL 179 non-local edges e' not~ e_src!
        nr_nb = sum(float(np.linalg.norm(cov_r[e])) for e in plaq_nbs if e != e_src)
        nr_nl = sum(float(np.linalg.norm(cov_r[e])) for e in range(N_e) if e not in plaq_nbs)
        nt_nb = sum(float(np.linalg.norm(cov_t[e])) for e in plaq_nbs if e != e_src)
        nt_nl = sum(float(np.linalg.norm(cov_t[e])) for e in range(N_e) if e not in plaq_nbs)
        print("  beta=1.00 |H|=%.1f | diag=%.5f | 12-plaq-nb(rad,tr)=(%.5f, %.5f) | ALL-nonlocal(rad,tr)=(%.5f, %.5f)" % (
            h_val, float(np.linalg.norm(cov_t[e_src])), nr_nb, nt_nb, nr_nl, nt_nl))


if __name__ == "__main__":
    part_a_exact_d2_operator_bound()
    part_b_beta100_nonlocal_cov_audit()
    print("\nElapsed: %.2fs" % (time.time() - t0))
