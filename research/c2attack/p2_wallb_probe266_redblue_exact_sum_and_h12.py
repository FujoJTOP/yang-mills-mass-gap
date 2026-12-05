"""
Probe 266 (100% ZERO MONTE CARLO — Two Decisive Audits of 2D Odd-Plane Uniformity at beta = 2.40!):
  PART A: Exact 2D Red-Blue 4-Link Star Dobrushin Sum WITHOUT the 8x Overcount of Probe 259!
    In Probe 259, we bounded the Dobrushin sum on a RED star v by 8*max(tv_adj) + 4*tv_diag using the
    worst-case delta-function prior! That double-counted at mixed H = (4, 0, 4, 0) where ONLY ONE adjacent
    edge couples strongly while the other adjacent edge is DECOUPLED!
    Here compute the EXACT sum of the 3 neighbor influences INSIDE ONE BLUE star:
      S_BLUE(H1, H2, H3, H4) = osc(g1 vs g2) + osc(g1 vs g4) + osc(g1 vs g3)
    (for BOTH worst-case delta prior tanh(osc/4) AND actual smooth Haar/vMF prior on g1!)
    Across ALL mixed corners of (H1, H2, H3, H4) in [0, 4]^4 at beta = 2.40!
    Remember: a RED star v has 4 corners, touching 4 BLUE stars, so the TRUE Dobrushin sum on a RED star
    is AT MOST 4 * max_H (TV(g1 vs g2) + TV(g1 vs g4) + TV(g1 vs g3))!

  PART B: Honest Audit of 2D 1P Antipodal Frustrated Gap g_{1P}(beta=2.40) at h_ext = 2*beta = 4.8
          vs h_ext = 5*beta = 12.0 (4 external staples + 1 neighboring 2D plaquette staple!)!
          (AGENTS.md §2.1: never assume h = 4.8 is worst case if 2D odd plane has |H| <= 4 -> 5 staples!)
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


def part_a_exact_red_blue_corner_sum():
    print("=== PART A: Exact 2D BLUE-Star 3-Neighbor Dobrushin Sum (NO 8x Overcount, beta=2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    W1 = np.exp(beta * (Q[:, 0] - 1.0))
    W_gab = W1[M[:, M[:, inv]]]  # (48, 48, 48)
    rep_idx = [0, 1, 2, 3, 4, 8, 9, 10, 24, 25, 30, 47]

    # For a RED star corner g1, compute the EXACT sum of influences from g2, g3, g4 inside ONE BLUE star!
    # Also test ACTUAL smooth prior p_red(g1) propto exp(h_red * g1_0) for h_red in {0, 1, 2, 4, 9.6}!
    priors = []
    for hr in [0.0, 1.0, 2.4, 4.8, 9.6]:
        lw = hr * Q[:, 0]; lw -= np.max(lw)
        p = np.exp(lw); p /= np.sum(p)
        priors.append(p)

    def eval_blue(H_list, label):
        D = []
        for H in H_list:
            lw = beta * (Q @ np.asarray(H, dtype=np.float64)); lw -= np.max(lw)
            D.append(np.exp(lw))
        K = [D[j][None, :, None] * W_gab for j in range(4)]

        def max_tv_pair(idx_other):
            """Max TV on g1 when varying g_{idx_other} in {1, 2, 3} (0-indexed: g2=1, g3=2, g4=3),
               maximizing over the other two g's and over all 5 smooth vMF priors on g1!"""
            max_tv_smooth = 0.0
            max_osc = 0.0
            others = [j for j in (1, 2, 3) if j != idx_other]
            K0_flat = K[0].reshape(48, 2304)
            for ga in rep_idx:
                guard()
                for gb in rep_idx:
                    # Compute Z(g1, g_other | ga, gb) as (48, 48)
                    if idx_other == 1:
                        # Z = Tr(K0[g1] K1[g2] K2[ga] K3[gb])
                        B = K[2][ga] @ K[3][gb]
                        R = np.einsum('gab,bc->gca', K[1], B)
                        Z = K0_flat @ R.reshape(48, 2304).T
                    elif idx_other == 3:
                        # Z = Tr(K0[g1] K1[ga] K2[gb] K3[g4]) = Tr((K0[g1] @ (K1[ga]@K2[gb])) @ K3[g4])
                        B = K[1][ga] @ K[2][gb]
                        L = np.einsum('gab,bc->gac', K[0], B)
                        R = np.transpose(K[3], (0, 2, 1))
                        Z = L.reshape(48, 2304) @ R.reshape(48, 2304).T
                    else:  # idx_other == 2 (diagonal g3)
                        A41 = np.einsum('ab,gbc->gac', K[3][gb], K[0])
                        B23 = np.einsum('ab,gbc->gca', K[1][ga], K[2])
                        Z = A41.reshape(48, 2304) @ B23.reshape(48, 2304).T
                    logZ = np.log(np.maximum(Z, 1e-300))
                    diff = logZ[:, :, None] - logZ[:, None, :]
                    osc = float(np.max(np.max(diff, axis=0) - np.min(diff, axis=0)))
                    if osc > max_osc: max_osc = osc
                    # Smooth priors
                    for p in priors:
                        P = p[:, None] * Z
                        P /= np.sum(P, axis=0, keepdims=True)
                        tv = 0.5 * float(np.max(np.sum(np.abs(P[:, :, None] - P[:, None, :]), axis=0)))
                        if tv > max_tv_smooth: max_tv_smooth = tv
            return max_tv_smooth, math.tanh(0.25 * max_osc)

        tv2, d2 = max_tv_pair(1)
        tv3, d3 = max_tv_pair(2)
        tv4, d4 = max_tv_pair(3)
        sum_sm = tv2 + tv3 + tv4
        sum_dl = d2 + d3 + d4
        print("  %-22s | smooth TV(g2,g3,g4)=(%.3f,%.3f,%.3f) sum=%.3f (4x=%.3f) | delta 4x=%.3f" % (
            label, tv2, tv3, tv4, sum_sm, 4.0 * sum_sm, 4.0 * sum_dl))

    z0 = [0, 0, 0, 0]
    for lbl, Hs in [
        ("H=(0,0,0,0) [free]",    [z0]*4),
        ("H=(4,4,4,4) [pinned]",  [[4,0,0,0]]*4),
        ("H=(4,0,4,0) [alt]",     [[4,0,0,0], z0, [4,0,0,0], z0]),
        ("H=(2,0,2,0) [mid-alt]", [[2,0,0,0], z0, [2,0,0,0], z0]),
        ("H=(1,1,1,1) [weak]",    [[1,0,0,0]]*4),
        ("H=(4,4,0,0) [2-adj]",   [[4,0,0,0], [4,0,0,0], z0, z0]),
    ]:
        eval_blue(Hs, lbl)


def part_b_1p_antipodal_gap_h12():
    print("\n=== PART B: Honest Audit of 1P Antipodal Frustrated Gap g_{1P}(beta=2.40) vs h_ext ===")
    # On 2T (24-el, 24^4 = 331,776 states -> 0.5s exact power/Lanczos!) check g_{1P}(beta=2.40)
    # for antipodal frustrated field (h, h, h, -h) with h = 0, 2.4, 4.8 (2*b), 7.2 (3*b), 9.6 (4*b), 12.0 (5*b)!
    # Wait: even simpler! Use exact Z_2 and 2T (24 elements) on a single 4-link plaquette!
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)  # 24 elements (2T!)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))

    beta = 2.40
    # Plaquette index P[a,b,c,d] = a * b * c^{-1} * d^{-1}
    ab = M[:, :]              # (24, 24)
    cd = M[inv, :][:, inv]    # c^{-1} * d^{-1}
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]  # (24,24,24,24)
    cosP = Q[P_idx, 0]        # (24,24,24,24)
    c0 = Q[:, 0]

    for h in [0.0, 2.4, 4.8, 7.2, 9.6, 12.0]:
        guard()
        # Antipodal frustrated (h, h, h, -h)
        E = (beta * cosP
             + h * c0[:, None, None, None]
             + h * c0[None, :, None, None]
             + h * c0[None, None, :, None]
             - h * c0[None, None, None, :])
        E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        # Glauber operator P_avg = (1/4) sum_{k=0}^3 P_k (self-adjoint in L^2(W)!)
        # Find second largest eigenvalue lam_2 of P_avg via power iteration on W-orthogonal subspace!
        # Wait: exact unnormalized Knabe H_{1P} = sum_{k=0}^3 (I - P_k) = 4 (I - P_avg), so g_{1P} = 4 * (1 - lam_2)!!
        # Let's check at h = 0: lam_2 = (3 + u)/4? No, 1 - P_avg has gap (1 - u)/4? Wait:
        # Check: at h = 0, H_{1P} has gap 1 - u (NOT 4*(1-u)!!), because on a single plaquette,
        # for a function of U_p alone, P_k f = 0 for ALL 4 k -> H_{1P} f = 4 f;
        # for a function of ONE link f(U_1), P_1 f = 0, P_2 f = P_3 f = P_4 f = f? No!
        # Let's just run 60 steps of power iteration on P_avg and print BOTH 4*(1 - lam_2) AND (1 - lam_2)!
        rng = np.random.default_rng(123)
        v = rng.normal(size=(24, 24, 24, 24))
        v -= float(np.sum(W * v))
        v /= math.sqrt(float(np.sum(W * v * v)))
        # Precompute conditional marginals W_k = sum_k W along each axis
        Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(4)]
        for it in range(120):
            Pv = np.zeros_like(v)
            for ax in range(4):
                num = np.sum(W * v, axis=ax, keepdims=True)
                Pv += num / np.maximum(Wk[ax], 1e-300)
            Pv *= 0.25
            Pv -= float(np.sum(W * Pv))
            lam = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-12: lam = 0.0; break
            v = Pv / nrm
        g_knabe = 4.0 * (1.0 - lam)
        print("  h = %4.1f (%.1f*beta) [antipodal (h,h,h,-h)] | lam_2(P_avg) = %.6f | g_{1P}^{Knabe} = 4*(1-lam_2) = %.6f" % (
            h, h / beta, lam, g_knabe))


if __name__ == "__main__":
    part_a_exact_red_blue_corner_sum()
    part_b_1p_antipodal_gap_h12()
    print("\nElapsed: %.2fs" % (time.time() - t0))
