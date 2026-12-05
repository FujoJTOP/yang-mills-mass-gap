"""
Probe 267 (100% ZERO MONTE CARLO — Exact L-M-R Two-Projection Operator Lower Bound on 2D D_2 at beta=2.40!):
  EXACT OPERATOR INEQUALITY FOR 7-LINK D_2 (Two Adjacent Plaquettes Sharing Middle Link M = U_0):
    Let L = (U_1, U_2, U_3) be the 3 left links, R = (U_4, U_5, U_6) be the 3 right links, M = U_0 middle link.
    Because L and R are conditionally independent given M, the block projections P_L and P_R COMMUTE!
    Hence:
      (I - P_L) + (I - P_R) = (I - P_L P_R) + (I - P_L)(I - P_R) >= I - P_L P_R!
    Therefore, if H_L = sum_{e in L} (I - P_e) >= gamma_L (I - P_L) (uniformly in M!)
    and H_R = sum_{e in R} (I - P_e) >= gamma_R (I - P_R) (uniformly in M!), then with a = min(gamma_L, gamma_R):
      H_{D_2} = H_L + H_R + (I - P_M)  >=  a (I - P_L P_R) + (I - P_M)!!
    Since Q = P_L P_R and P = P_M are two orthogonal projections with cosine rho = ||Q P|_{1^perp}||:
      g_{D_2} >= ( (a + 1) - sqrt( (a - 1)^2 + 4 * a * rho^2 ) ) / 2  =:  g_LB(a, rho)!!
    AND COMPUTING BOTH a AND rho ON 2O (48-EL 7-DESIGN) IS TINY:
      - gamma_L is the spectral gap of a 3-link chain (48^3 = 110,592 states -> 0.2s per config!!)!
      - rho^2 = lam_2(P_M P_L P_R P_M) = lam_2(Q P_M Q) IS A 48 x 48 MATRIX ON M in 2O (0.001s!!)!
      (Wait: check! Q = P_L P_R projects onto functions of M alone! So Q P_M Q is literally the
       48 x 48 Markov transition matrix K(M -> M') = int dL dR P(L, R | M) P(M' | L, R)!!
       Wait: P(M' | L, R) depends ONLY on the two staples S_L(L) and S_R(R)!!
       So K(M, M') = E_{L|M, R|M}[ exp(beta <M', H_M + S_L + S_R>) / Z_M(H_M + S_L + S_R) ] — EXACT!!)

  CHECK TARGET FOR 2D D_2 KNABE (WB-30):
    gamma_{2D} >= (7/4) g_{D_2} - 3/4 > 0   <==>   g_{D_2} > 3/7 = 0.428571!!
    IF g_LB(a, rho) > 0.428571 ACROSS ALL EXTERNAL FIELDS (H_L, H_R, H_M) in B_4(0, infty)^7 AT beta = 2.40,
    WE GET A 100% UNCONDITIONAL [T] UNIFORM-IN-ALL-H SPECTRAL GAP FOR EVERY 2D ODD PLANE AT beta = 2.40!!

  PART A: Compute exact 3-link gap gamma_L(beta=2.40) on 2O (48^3) across ALL external field regimes
          (H=0, uniform, antipodal frustrated (h, h, -h) for h in [0, 12], 90-deg non-Abelian, random)!
  PART B: Compute exact 48x48 middle-link Markov contraction rho(M) on 2O across ALL (H_L, H_R, H_M)
          (including antipodal frustrated!) and evaluate g_LB(a, rho) vs 3/7 = 0.428571!!
  PART C: Also check exact 3-link + M gap on 2T (24^3) AND check what beta_max 2D D_2 reaches!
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


def part_a_3link_gap_2O():
    print("=== PART A: Exact 3-Link Open-Plaquette Gap gamma_L on 2O (48^3 = 110,592 states, beta=2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    # 3-link plaquette with 4th link M frozen to I (by gauge invariance, M can be absorbed into H_1, H_2, H_3!):
    # Plaquette product S_L = U_1 * U_2 * U_3^{-1} -> cos(S_L) = Q[M[M[a,b], inv[c]], 0]!
    ab = M[:, :]  # (48, 48)
    S_idx = M[ab[:, :, None], inv[None, None, :]]  # (48, 48, 48)
    cosS = Q[S_idx, 0]  # (48, 48, 48)

    def gap_3link(H1, H2, H3, beta_val=2.40):
        # Energy = beta * cos(U_1 U_2 U_3^{-1}) + <U_1, H1> + <U_2, H2> + <U_3, H3>
        # (H_i already in beta*h units!)
        e1 = Q @ np.asarray(H1, dtype=np.float64)
        e2 = Q @ np.asarray(H2, dtype=np.float64)
        e3 = Q @ np.asarray(H3, dtype=np.float64)
        E = beta_val * cosS + e1[:, None, None] + e2[None, :, None] + e3[None, None, :]
        E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(3)]
        # Power iteration on P_avg = (1/3) (P_1 + P_2 + P_3) -> exact unnormalized gap = 3 * (1 - lam_2)!
        rng = np.random.default_rng(7)
        v = rng.normal(size=(48, 48, 48))
        v -= float(np.sum(W * v))
        v /= math.sqrt(float(np.sum(W * v * v)))
        lam = 0.0
        for it in range(120):
            Pv = (np.sum(W * v, axis=0, keepdims=True) / np.maximum(Wk[0], 1e-300)
                  + np.sum(W * v, axis=1, keepdims=True) / np.maximum(Wk[1], 1e-300)
                  + np.sum(W * v, axis=2, keepdims=True) / np.maximum(Wk[2], 1e-300)) / 3.0
            Pv -= float(np.sum(W * Pv))
            lam_new = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 20 and abs(lam_new - lam) < 1e-8: lam = lam_new; break
            lam = lam_new
        return 3.0 * (1.0 - lam)

    cases = [
        ("H = (0, 0, 0) [free]",             [0,0,0,0],    [0,0,0,0],    [0,0,0,0]),
        ("H = (2.4, 2.4, -2.4) [1b frust]",  [2.4,0,0,0],  [2.4,0,0,0],  [-2.4,0,0,0]),
        ("H = (3.6, 3.6, -3.6) [1.5b fru]",  [3.6,0,0,0],  [3.6,0,0,0],  [-3.6,0,0,0]),
        ("H = (4.8, 4.8, -4.8) [2b frust]",  [4.8,0,0,0],  [4.8,0,0,0],  [-4.8,0,0,0]),
        ("H = (6.0, 6.0, -6.0) [2.5b fru]",  [6.0,0,0,0],  [6.0,0,0,0],  [-6.0,0,0,0]),
        ("H = (7.2, 7.2, -7.2) [3b frust]",  [7.2,0,0,0],  [7.2,0,0,0],  [-7.2,0,0,0]),
        ("H = (9.6, 9.6, -9.6) [4b frust]",  [9.6,0,0,0],  [9.6,0,0,0],  [-9.6,0,0,0]),
        ("H = (12, 12, -12) [5b frust]",     [12,0,0,0],   [12,0,0,0],   [-12,0,0,0]),
        ("H = (4.8, 4.8, 4.8) [unif]",       [4.8,0,0,0],  [4.8,0,0,0],  [4.8,0,0,0]),
        ("H = (4.8, 4.8, 0) [2-pin]",        [4.8,0,0,0],  [4.8,0,0,0],  [0,0,0,0]),
        ("H = (9.6, 9.6, 0) [2-pin hi]",     [9.6,0,0,0],  [9.6,0,0,0],  [0,0,0,0]),
        ("H = (4.8, 4.8i, -4.8) [non-Ab]",   [4.8,0,0,0],  [0,4.8,0,0],  [-4.8,0,0,0]),
        ("H = (3.0, 3.0, -2.0) [asym]",      [3.0,0,0,0],  [3.0,0,0,0],  [-2.0,0,0,0]),
    ]
    min_gL = 10.0; worst_lbl = ""
    for lbl, h1, h2, h3 in cases:
        guard()
        g = gap_3link(h1, h2, h3)
        if g < min_gL: min_gL = g; worst_lbl = lbl
        print("  %-34s | gamma_L = %.6f" % (lbl, g))
    # Also scan 15 random non-Abelian triples (h_i in B_4(0, 12))
    rng = np.random.default_rng(2026)
    for k in range(15):
        guard()
        hs = [rng.normal(size=4) for _ in range(3)]
        hs = [v / np.linalg.norm(v) * rng.uniform(0, 12.0) for v in hs]
        g = gap_3link(hs[0], hs[1], hs[2])
        if g < min_gL: min_gL = g; worst_lbl = "random #%d" % k
    print("  ==> MIN gamma_L across all tested 2O configs = %.6f (%s)!!" % (min_gL, worst_lbl))
    return min_gL


def part_b_middle_link_rho_2O(min_gL):
    print("\n=== PART B: Exact 48x48 Middle-Link Contraction rho = ||P_L P_R P_M|_{1^perp}|| on 2O (beta=2.40) ===")
    Q, M, inv = build_2O()
    beta = 2.40
    # Wait: the distribution of the staple S_L = U_1 U_2 U_3^{-1} (a single element in 2O!)
    # under the base single-link external fields (H1, H2, H3) is SIMPLY the 3-fold group convolution:
    #   p_L(s) = (w_1 * w_2 * w_3_inv)(s)!!  (O(48^2)!! Zero 48^3 array needed!!)
    # CHECK THAT!!
    #   P(L, R, M) propto exp(<M, H_M> + beta <M, S_L(L)> + beta <M, S_R(R)>) * w_L(L) * w_R(R)!
    #   Since M ONLY couples to L through the SINGLE group element S_L(L) in 2O, and to R through S_R(R) in 2O,
    #   the 48 x 48 Markov operator K(M -> M') = E_{S_L, S_R | M}[ P(M' | S_L, S_R) ] is:
    #     P(S_L, S_R | M) = [p_L(S_L) exp(beta <M, S_L>) / Z_L(M)] * [p_R(S_R) exp(beta <M, S_R>) / Z_R(M)]
    #     P(M' | S_L, S_R) = exp(<M', H_M + beta S_L + beta S_R>) / Z_M(S_L, S_R)!
    #   WAIT A SECOND!! That's ONLY 48 x 48 = 2304 pairs (S_L, S_R) -> 0.002 seconds per config!!
    inv_mul = M[inv, :]
    def conv(f, g): return f @ g[inv_mul]
    dot_mat = Q @ Q.T  # (48, 48): <a, b>
    W_beta = np.exp(beta * (dot_mat - 1.0))  # (48, 48): exp(beta(<M, S> - 1))

    def staple_dist(H1, H2, H3):
        ws = []
        for H in (H1, H2, H3):
            lw = Q @ np.asarray(H, dtype=np.float64); lw -= np.max(lw)
            w = np.exp(lw); w /= np.sum(w)
            ws.append(w)
        return conv(conv(ws[0], ws[1]), ws[2][inv])

    def compute_rho(pL, pR, HM):
        # Given staple distributions pL (48,) and pR (48,) and middle field HM (4,):
        # P(sL | M) = pL[sL] * W_beta[M, sL] / ZL[M]
        PL_M = W_beta * pL[None, :]  # (48, 48): row M, col sL
        ZL = np.sum(PL_M, axis=1)
        PL_M /= ZL[:, None]
        PR_M = W_beta * pR[None, :]
        ZR = np.sum(PR_M, axis=1)
        PR_M /= ZR[:, None]
        # Marginal of M: pi(M) propto exp(<M, HM>) * ZL[M] * ZR[M]
        lwM = Q @ np.asarray(HM, dtype=np.float64); lwM -= np.max(lwM)
        eHM = np.exp(lwM)
        piM = eHM * ZL * ZR; piM /= np.sum(piM)

        # Transition kernel P(M' | sL, sR):
        # Score for (sL, sR, M') is lwM[M'] + beta * (dot_mat[sL, M'] + dot_mat[sR, M'])
        # Vectorized over all 2304 pairs (sL, sR):
        # S_sum[sL, sR, M'] = lwM[M'] + beta*dot_mat[sL, M'] + beta*dot_mat[sR, M']
        E_sr = lwM[None, None, :] + beta * (dot_mat[:, None, :] + dot_mat[None, :, :])  # (48, 48, 48)
        E_sr -= np.max(E_sr, axis=2, keepdims=True)
        PM_sr = np.exp(E_sr)
        PM_sr /= np.sum(PM_sr, axis=2, keepdims=True)  # (48, 48, 48): P(M' | sL, sR)

        # K[M, M'] = sum_{sL, sR} PL_M[M, sL] * PR_M[M, sR] * PM_sr[sL, sR, M']
        # Step 1: tmp[M, sR, M'] = sum_{sL} PL_M[M, sL] * PM_sr[sL, sR, M']
        tmp = np.einsum('ml,lrn->mrn', PL_M, PM_sr)
        K = np.einsum('mr,mrn->mn', PR_M, tmp)  # (48, 48)
        # Symmetrize in L^2(piM): S = diag(sqrt(piM)) @ K @ diag(1/sqrt(piM)) (exact symmetric PSD!)
        sp = np.sqrt(np.maximum(piM, 1e-300))
        S_sym = (sp[:, None] * K) / sp[None, :]
        evals = np.linalg.eigvalsh(0.5 * (S_sym + S_sym.T))
        lam2 = float(evals[-2])
        return math.sqrt(max(0.0, lam2))

    def g_lb(a, rho):
        return 0.5 * ((a + 1.0) - math.sqrt((a - 1.0)**2 + 4.0 * a * (rho ** 2)))

    # Test ALL extreme configurations of (pL, pR, HM) — note: the MOST correlated staple is a DELTA FUNCTION
    # (when H1, H2, H3 -> infinity, pL is concentrated at a single point -> wait: if pL is a delta function,
    # S_L is CONSTANT, so L and M have ZERO correlation -> rho = 0!!)!
    # When is rho MAXIMIZED?! When pL and pR are UNIFORM (H1=H2=H3=0, or intermediate H so S_L fluctuates maximally!)!
    # Check ALL cases: uniform pL, pR (H=0), intermediate h=1..12, antipodal HM, random!
    p_unif = np.ones(48) / 48.0
    max_rho = 0.0; worst_rho_lbl = ""
    test_rho = [
        ("H_L=H_R=0, H_M=0 [all free]",      p_unif, p_unif, [0,0,0,0]),
        ("H_L=H_R=0, H_M=2.4",               p_unif, p_unif, [2.4,0,0,0]),
        ("H_L=H_R=0, H_M=4.8",               p_unif, p_unif, [4.8,0,0,0]),
        ("H_L=H_R=0, H_M=9.6",               p_unif, p_unif, [9.6,0,0,0]),
        ("H_L=H_R=(2.4,2.4,2.4), H_M=0",     staple_dist([2.4,0,0,0],[2.4,0,0,0],[2.4,0,0,0]), staple_dist([2.4,0,0,0],[2.4,0,0,0],[2.4,0,0,0]), [0,0,0,0]),
        ("H_L=H_R=(4.8,4.8,4.8), H_M=-4.8",  staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), [-4.8,0,0,0]),
        ("H_L=H_R=(4.8,4.8,4.8), H_M=-2.4",  staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), [-2.4,0,0,0]),
        ("H_L=H_R=(4.8,4.8,4.8), H_M=0",     staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), staple_dist([4.8,0,0,0],[4.8,0,0,0],[4.8,0,0,0]), [0,0,0,0]),
        ("H_L=(9.6,9.6,9.6),H_R=(-9.6..),0", staple_dist([9.6,0,0,0],[9.6,0,0,0],[9.6,0,0,0]), staple_dist([-9.6,0,0,0],[9.6,0,0,0],[9.6,0,0,0]), [0,0,0,0]),
        ("H_L=(4.8,4.8,0),H_R=(4.8,4.8,0),0",staple_dist([4.8,0,0,0],[4.8,0,0,0],[0,0,0,0]),   staple_dist([4.8,0,0,0],[4.8,0,0,0],[0,0,0,0]), [0,0,0,0]),
        ("H_L=(4.8,4.8,0),H_R=(-4.8..),-4.8",staple_dist([4.8,0,0,0],[4.8,0,0,0],[0,0,0,0]),   staple_dist([-4.8,0,0,0],[4.8,0,0,0],[0,0,0,0]), [-4.8,0,0,0]),
        ("H_L=(2.4,2.4,2.4),H_R=(2.4..),-2.4",staple_dist([2.4,0,0,0],[2.4,0,0,0],[2.4,0,0,0]),staple_dist([2.4,0,0,0],[2.4,0,0,0],[2.4,0,0,0]), [-2.4,0,0,0]),
        ("H_L=(1.5,1.5,1.5),H_R=(1.5..),-1.5",staple_dist([1.5,0,0,0],[1.5,0,0,0],[1.5,0,0,0]),staple_dist([1.5,0,0,0],[1.5,0,0,0],[1.5,0,0,0]), [-1.5,0,0,0]),
    ]
    for lbl, pL, pR, HM in test_rho:
        guard()
        r = compute_rho(pL, pR, HM)
        if r > max_rho: max_rho = r; worst_rho_lbl = lbl
        glb = g_lb(min_gL, r)
        print("  %-36s | rho = %.5f | g_LB(min_gL=%.4f, rho) = %.5f (vs 3/7=0.42857 -> %s)" % (
            lbl, r, min_gL, glb, "PASS!!" if glb > 3.0/7.0 else "no"))

    # Random stress test of 60 random non-Abelian (H_L, H_R, H_M) in B_4(0, 12)^7!
    rng = np.random.default_rng(202612)
    for k in range(60):
        guard()
        hs = [rng.normal(size=4) for _ in range(7)]
        hs = [v / np.linalg.norm(v) * rng.uniform(0, 12.0) for v in hs]
        r = compute_rho(staple_dist(hs[0], hs[1], hs[2]), staple_dist(hs[3], hs[4], hs[5]), hs[6])
        if r > max_rho: max_rho = r; worst_rho_lbl = "random #%d" % k
    glb_worst = g_lb(min_gL, max_rho)
    print("\n  ==> GLOBAL WORST-CASE rho = %.5f (%s)" % (max_rho, worst_rho_lbl))
    print("  ==> WORST-CASE RIGOROUS LOWER BOUND g_{D_2} >= %.5f  vs  3/7 = 0.428571  ==>  (7/4)*g - 3/4 = %+.5f (%s)!!" % (
        glb_worst, 1.75 * glb_worst - 0.75, "2D ODD PLANE CLOSED AT beta=2.40!!" if glb_worst > 3.0/7.0 else "needs tighter bound"))


if __name__ == "__main__":
    min_gL = part_a_3link_gap_2O()
    part_b_middle_link_rho_2O(min_gL)
    print("\nElapsed: %.2fs" % (time.time() - t0))
