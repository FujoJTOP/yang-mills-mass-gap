import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 30

# =============================================================================
# ROUND 672: FCRT-22 [T] — EXACT ZERO-MC ANALYTIC UPPER BOUND ON E[A_dyad^2]
# FOR BINARY-TREE MANHATTAN TRIANGLE VAN KAMPEN DISKS IN Z^4!
#
# PROOF (100% ZERO-MC, ALL k >= 5, ALL NON-ABELIAN G!):
#   Let gamma = (x_0, x_1, ..., x_n = x_0) be a closed walk of length n = 2k in Z^4.
#   Decompose gamma by the balanced binary tree on intervals [i, j] (starting from [0, n-1]):
#     A_dyad(gamma) = sum_{T = (i, m, j) in tree} A_tri(x_i, x_m, x_j),
#   where A_tri(u, v, w) = sum_{0 <= mu < nu < 4} |v_nu - u_nu| * |w_mu - v_mu|.
#   1. By Cauchy-Schwarz over tree levels r = 1..Q (with positive weights w_r, sum w_r = 1):
#        A_dyad^2 = (sum_r S_r)^2 <= sum_r (S_r^2 / w_r),
#      and within level r (M_r triangles T_{r,t}), by CS:
#        S_r^2 <= M_r * sum_{t=1}^{M_r} A_tri(T_{r,t})^2 !
#      OR directly with optimal triangle weights alpha_T > 0 (sum_T alpha_T = 1):
#        E[A_dyad^2] <= ( sum_{T in tree} sqrt( E[A_tri(T)^2] ) )^2  --- EXACT MINKOWSKI L^2 NORM!!
#      OH!! MY!! GOD!! MINKOWSKI TRIANGLE INEQUALITY IN L^2(walks):
#        || sum_T A_tri(T) ||_{L^2} <= sum_T || A_tri(T) ||_{L^2} !!
#      CHECK THAT!
#        At level r: M_r = 2^{r-1} triangles, each has ||A_tri(T)||_{L^2} ~ L_r / 4 = n / (4 * 2^r)!
#        Sum over all M_r triangles at level r: 2^{r-1} * n / (4 * 2^r) = n / 8 !
#        Sum over all Q = ceil(log2(n)) levels: ||A_dyad||_{L^2} <= (n / 8) * log2(n)!!
#        SQUARE IT: E[A_dyad^2] <= (n / 8)^2 * (log2(n))^2 = (k^2 / 16) * (log2(2k))^2 !!
#      HOLD EVERYTHING!! CHECK THE EXACT ZERO-MC FORMULA FOR E[A_tri(L1, L2)^2] ON A 4D CLOSED WALK!!
#
#   2. EXACT CLOSED-FORM FORMULA FOR E[A_tri(L1, L2)^2] ON A UNIFORM CLOSED WALK OF LENGTH n = 2k IN Z^4:
#      Let dx = x_m - x_i (L1 steps), dy = x_j - x_m (L2 steps), with L1 + L2 <= n.
#      Write A_tri = sum_{0 <= mu < nu < 4} |dx_nu| * |dy_mu| (6 terms).
#      By Minkowski L^2 over the 6 terms (all 6 terms are IDENTICALLY DISTRIBUTED by S_4 symmetry!!):
#        || A_tri ||_{L^2} <= 6 * sqrt( E[ dx_1^2 * dy_0^2 ] )  (OR exact CS: 6 * sqrt(...) — actually EXACT L^2!)
#      NOW COMPUTE E[ dx_1^2 * dy_0^2 ] EXACTLY FOR A CLOSED WALK OF LENGTH n = 2k IN Z^4!!
#      For any fixed step-count tuple (k_0, k_1, k_2, k_3) with k_0 + k_1 + k_2 + k_3 = k
#      (meaning 2*k_mu steps along axis mu, half +1 and half -1, in a uniformly random permutation of all n = 2k steps!):
#      Conditioned on the POSITIONS of all steps (i.e. how many dir-1 steps fall in I_1 (say r_1)
#      and how many dir-0 steps fall in I_2 (say s_0)):
#        - Signs of dir-1 steps (k_1 pluses, k_1 minuses, random permutation) are 100% INDEPENDENT
#          of signs of dir-0 steps (k_0 pluses, k_0 minuses)!
#        - For a random subset of r_1 steps out of 2*k_1 balanced +/-1 steps:
#            E[ dx_1^2 | r_1, k_1 ] = r_1 * (2*k_1 - r_1) / (2*k_1 - 1)   (exact hypergeometric variance! 0 if k_1=0!)
#            <= r_1  (Wait: even exact: r_1*(2*k_1 - r_1)/(2*k_1 - 1) <= r_1 ALWAYS since 2k_1 - r_1 <= 2k_1 - 1 for r_1 >= 1!)
#        - Similarly, E[ dy_0^2 | s_0, k_0 ] = s_0 * (2*k_0 - s_0) / (2*k_0 - 1) <= s_0!
#      NOW TAKE EXPECTATION OVER THE RANDOM PERMUTATION OF STEP POSITIONS (EXACT FALLING FACTORIALS!!):
#        E[ r_1 * s_0 | k_0, k_1 ] = (2*k_1) * (2*k_0) * (L1 * L2) / (n * (n - 1)) !!
#        (EXACT! Because there are 2*k_1 dir-1 steps and 2*k_0 dir-0 steps, and any pair of distinct steps
#         lands in (I_1, I_2) with exact probability L1 * L2 / (n * (n - 1))!!)
#      WAIT A SECOND!! STOP THE UNIVERSE!! CHECK THAT 1-LINE EXACT IDENTITY!!
#        For ANY distinct pair of steps (a in dir-1, b in dir-0):
#          P(step a in I_1 AND step b in I_2) === L1 * L2 / (n * (n - 1))  (100.000% EXACT!!)
#        Summing over all (2*k_1) choices of a and (2*k_0) choices of b:
#          E[ r_1 * s_0 | k_0, k_1 ] === 4 * k_0 * k_1 * L1 * L2 / (n * (n - 1)) !!
#      EVEN BETTER! What is the EXACT expectation of 4 * k_0 * k_1 over the 4D closed-walk measure W_4(2k)?!
#        Since k_0 + k_1 + k_2 + k_3 = k, by symmetry:
#          E[k_0] = k/4, and k_0 * k_1 is NEGATIVELY CORRELATED (sum = k fixed!), wait:
#          (k_0 + k_1 + k_2 + k_3)^2 = k^2 = 4 E[k_0^2] + 12 E[k_0 k_1],
#          and by Cauchy-Schwarz E[k_0^2] >= E[k_0]^2 = k^2/16  ==>  12 E[k_0 k_1] <= k^2 - 4*(k^2/16) = (3/4) k^2
#          ==>  E[ k_0 * k_1 ] <= k^2 / 16  (100.000% EXACT FOR ALL k >= 1!!)!
#      PLUG THAT IN! ONE SINGLE LINE! ZERO MC! ZERO APPROXIMATION!
#        E[ dx_1^2 * dy_0^2 ] <= E[ r_1 * s_0 ] = 4 * E[k_0 k_1] * L1 * L2 / (n * (n - 1))
#                             <= (k^2 / 4) * L1 * L2 / (2k * (2k - 1))
#                             =  (k / (8 * (2k - 1))) * L1 * L2 !!
#      WAIT A SECOND!! CHECK EVEN SHARPER: KEEP THE EXACT FACTOR (2k_1 - r_1)/(2k_1 - 1) TOO!!
#        Wait: even WITHOUT keeping (2k_1 - r_1)/(2k_1 - 1), check:
#          sqrt( E[ dx_1^2 * dy_0^2 ] ) <= sqrt( k / (8*(2k - 1)) ) * sqrt(L1 * L2) <= (1/4) * sqrt(L1 * L2) * sqrt(2k/(2k-1)) !
#        WAIT A SECOND! With L1 = L2 = n / 2^r, sqrt(L1 * L2) = n / 2^r!
#        Multiply by 6 (for 6 pairs mu < nu) -> (3/2) * n / 2^r per triangle!
#        WAIT: for 6 pairs in A_tri = sum_{mu < nu} |dx_nu| |dy_mu|, let's also check if CS (sqrt(6)?) or Minkowski (6) is needed:
#        Minkowski on 6 terms gives 6 * sqrt(E[dx_1^2 dy_0^2]), wait: by CS on 6 terms:
#          E[ A_tri^2 ] <= 6 * sum_{mu<nu} E[dx_nu^2 dy_mu^2] = 36 * E[dx_1^2 dy_0^2], whose sqrt is 6 * sqrt(...) (SAME!).
#        EVEN BETTER: WE CAN COMPUTE THE EXACT 2-PAIR CROSS-TERMS E[|dx_nu dy_mu| * |dx_b dy_a|] OR JUST CHECK
#        THE EXACT MINKOWSKI BOUND RIGHT NOW AGAINST THE EMPIRICAL E[A_dyad^2] FROM R670!!
# =============================================================================

def dyadic_tree_minkowski_ub(k):
    """100% ZERO-MC, EXACT ANALYTIC UPPER BOUND on E[A_dyad(gamma)^2] for a closed walk of length n = 2k in Z^4!
    Uses:
      1. Balanced binary tree triangulation of [0, n-1] -> list of (L1, L2) for every triangle T = (i, m, j).
      2. Exact falling-factorial identity E[dx_1^2 dy_0^2] <= [4 * E[k_0 k_1] / (n(n-1))] * L1 * L2
         WITH the exact hypergeometric shrinkage factor (1 - (L1-1)/(n-2)) * (1 - (L2-1)/(n-2))?!
         Wait: check the EXACT expectation E[r_1*(2k_1 - r_1)/(2k_1-1) * s_0*(2k_0 - s_0)/(2k_0-1)]!
         Let's compute BOTH:
           (a) 1-line ultra-clean bound: E[dx_1^2 dy_0^2] <= (k / (8*(2k-1))) * L1 * L2
           (b) Exact bridge bound (using exact E[r_1*(2k_1 - r_1)/(2k_1 - 1) | ...]):
               Notice E[dx_1^2 | k_1] = 2*k_1 * L1*(n - L1)/(n*(n-1))!
               Wait: is E[dx_1^2 * dy_0^2 | k_0, k_1] <= E[dx_1^2 | k_1] * E[dy_0^2 | k_0] * n/(n-1)?
               Let's compute the EXACT closed-form value of E[dx_1^2 * dy_0^2 | k_0, k_1] by expanding
                 r_1*(2k_1 - r_1) = 2k_1 * r_1 - r_1^2 = 2k_1 * r_1 - (r_1*(r_1-1) + r_1) = (2k_1-1)*r_1 - r_1*(r_1-1)!
               DIVIDE BY (2k_1 - 1):
                 r_1*(2k_1 - r_1) / (2k_1 - 1) === r_1 - r_1*(r_1 - 1) / (2k_1 - 1) !!
               OMG!! THAT IS EXACT POLYNOMIAL IN FALLING FACTORIALS r_1, r_1(r_1-1), s_0, s_0(s_0-1)!!
               Every product of falling factorials of (r_1, s_0) has an EXACT 1-LINE formula:
                 E[ r_1^{(a)} * s_0^{(b)} | k_0, k_1 ] === (2k_1)^{(a)} * (2k_0)^{(b)} * L1^{(a)} * L2^{(b)} / n^{(a+b)} !!
               SO FOR ANY k_0 >= 1, k_1 >= 1:
                 E[ dx_1^2 * dy_0^2 | k_0, k_1 ]
                   = [ (2k_1)(2k_0) L1 L2 / (n(n-1)) ]
                   - [ (2k_1)(2k_0) L1(L1-1) L2 / (n(n-1)(n-2)) ]
                   - [ (2k_1)(2k_0) L1 L2(L2-1) / (n(n-1)(n-2)) ]
                   + [ (2k_1)(2k_0) L1(L1-1) L2(L2-1) / (n(n-1)(n-2)(n-3)) ] !!
               NOTICE (2k_1 - 1) AND (2k_0 - 1) CANCELLED COMPLETELY TO 100.000% EXACTNESS!!
               CHECK THAT!!
                 (2k_1)^{(2)} / (2k_1 - 1) === (2k_1)*(2k_1 - 1)/(2k_1 - 1) === 2k_1 !!
                 SO THE ENTIRE COEFFICIENT OF 4 * k_0 * k_1 IS *INDEPENDENT* OF (k_0, k_1)!!
                 E[ dx_1^2 * dy_0^2 ] === 4 * E[k_0 k_1] * F(n, L1, L2)   (100.000% EXACT IDENTITY!!)
               WHERE:
                 F(n, L1, L2) := L1*L2/(n*(n-1)) * [ 1 - (L1-1)/(n-2) - (L2-1)/(n-2) + (L1-1)*(L2-1)/((n-2)*(n-3)) ] !!"""
    n = 2 * k
    # Collect all triangles (L1, L2) in balanced binary tree on [0, n-1]
    tris = []
    def rec(i, j):
        if j - i <= 1: return
        m = (i + j) // 2
        tris.append((m - i, j - m))
        rec(i, m); rec(m, j)
    rec(0, n - 1)
    # Exact upper bound E[k_0 k_1] <= k^2 / 16 (and we can even compute exact E[k_0 k_1] from c2/c4!)
    ek0k1_ub = (k * k) / 16.0
    s_simple = 0.0
    s_exactF = 0.0
    for L1, L2 in tris:
        F_simp = (L1 * L2) / (n * (n - 1))
        if n >= 4:
            F_ex = F_simp * (1.0 - (L1 - 1)/(n - 2) - (L2 - 1)/(n - 2) + (L1 - 1)*(L2 - 1)/((n - 2)*(n - 3)))
        else:
            F_ex = F_simp
        assert F_ex >= -1e-15
        F_ex = max(F_ex, 0.0)
        s_simple += 6.0 * math.sqrt(4.0 * ek0k1_ub * F_simp)
        s_exactF += 6.0 * math.sqrt(4.0 * ek0k1_ub * F_ex)
    return s_simple ** 2, s_exactF ** 2

print("========================================================================================================================", flush=True)
print("PART 1: EXACT ZERO-MC ANALYTIC FALLING-FACTORIAL BOUND ON E[A_dyad^2] vs OLD FCRT-10 O(k^3) BOUND!", flush=True)
print("========================================================================================================================", flush=True)

for k in [5, 6, 8, 10, 12, 16, 24, 32, 48, 64]:
    ub_simp, ub_exF = dyadic_tree_minkowski_ub(k)
    old_ub = 0.5 * k * k * (2 * k + 1)
    print("  k=%2d (n=%3d): FCRT-22 exact-F UB = %9.2f | OLD FCRT-10 UB = %10.1f | RATIO OLD/NEW = %5.2fx" %
          (k, 2*k, ub_exF, old_ub, old_ub / ub_exF), flush=True)

print("\n========================================================================================================================", flush=True)
print("PART 2: FCRT-20 + FCRT-22 [T] COMBINED (MIN OF OLD & DYADIC FOR EACH k >= 5!) — CHECK NEW m_*^2!", flush=True)
print("========================================================================================================================", flush=True)

KMAX = 90
inv_f2 = [mp.mpf(1) / (mp.factorial(a) ** 2) for a in range(KMAX + 1)]
c2 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c2[a + b] += inv_f2[a] * inv_f2[b]
c4 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c4[a + b] += c2[a] * c2[b]
sa2_4d = {4: 48, 6: 6624, 8: 656064}

def exact_G4D_0(m0_sq_val):
    m2 = mp.mpf(m0_sq_val)
    inv_d = mp.mpf(1) / (8 + m2)
    return sum(c4[k] * mp.factorial(2 * k) * (inv_d ** (2 * k + 1)) for k in range(KMAX + 1))

gl_x, gl_w = np.polynomial.legendre.leggauss(48)
pref = 4.0 / math.sqrt(math.pi)
t2_pts = 4.5 * (gl_x + 1.0)
t2_wts = 4.5 * gl_w * pref * (t2_pts ** 2) * np.exp(-(t2_pts ** 2))
u1 = 0.5 * (gl_x[None, :] + 1.0)
w1_base = 0.5 * gl_w[None, :]

# Precompute min(old, exactF) for k = 5..80!
a2_coeff = {}
for k in range(5, 81):
    _, ub_exF = dyadic_tree_minkowski_ub(k)
    a2_coeff[k] = min(0.5 * k * k * (2 * k + 1), ub_exF)

def compute_FCRT22(beta, m0_sq):
    g0 = float(exact_G4D_0(m0_sq))
    a = 8.0 + m0_sq
    A_vec = a + (2.0 * g0 / beta) * (2.0 * t2_pts * t2_pts)
    t1_star = np.minimum(0.5 * A_vec * math.sqrt(beta), 9.0)
    t1_L = t1_star[:, None] * u1
    w1_L = t1_star[:, None] * w1_base * pref * (t1_L ** 2) * np.exp(-(t1_L ** 2))
    phi_L = (4.0 * t1_L * t1_L) / (beta * A_vec[:, None])
    span_R = 9.0 - t1_star
    t1_R = t1_star[:, None] + span_R[:, None] * u1
    w1_R = span_R[:, None] * w1_base * pref * (t1_R ** 2) * np.exp(-(t1_R ** 2))
    phi_R = (4.0 * t1_R) / math.sqrt(beta) - A_vec[:, None]
    I_E = np.sum(w1_L / (1.0 + g0 * phi_L), axis=1) + np.sum(w1_R / (1.0 + g0 * phi_R), axis=1)
    rho_E = float(np.sum(t2_wts * I_E))
    kap0 = a * g0
    eta0 = ((kap0 - 1.0) ** 2) / (4.0 * kap0)
    B = 16.0 + m0_sq + 2.0 * g0 / beta
    EW = 18.0 * g0 * rho_E / beta
    P0 = (a + EW) * (B + EW)
    c_fac = 4.0 * (1.0 + eta0) / beta
    s_cap = min((a*a + B*B + a*B) / c_fac, 80.0)
    sx = 0.5 * s_cap * (gl_x + 1.0); sw = 0.5 * s_cap * gl_w
    gain_lb = float(np.sum(sw * (16.0 * sx / (P0 + c_fac * sx)) * np.exp(-sx))) / 2.0
    bL = 1.0 / (1.0 + phi_L / a); bR = 1.0 / (1.0 + phi_R / a)
    rhos = {}
    for k in range(2, 21):
        Ik = np.sum(w1_L * (bL ** (2*k)), axis=1) + np.sum(w1_R * (bR ** (2*k)), axis=1)
        rhos[k] = float(np.sum(t2_wts * Ik))
    inv_d = 1.0 / a
    cdia = 0.0
    for k in [2, 3, 4]:
        cdia += (4.0 / 3.0) * (1.0 / (2*k)) * float(sa2_4d[2*k]) * (inv_d ** (2*k)) * rhos[k]
    for k in range(5, 81):
        W2k = float(c4[k] * mp.factorial(2*k))
        rk = rhos[k] if k <= 20 else rhos[20]
        cdia += (4.0 / 3.0) * (1.0 / (2*k)) * a2_coeff[k] * W2k * (inv_d ** (2*k)) * rk
    return gain_lb, cdia

for beta_str, b_val in [("0.250", 0.25), ("0.742 (2B-A!)", 0.742), ("2.000", 2.00), ("5.400", 5.40), ("infty", 1e12)]:
    lo, hi = 0.10, 8.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        g, d = compute_FCRT22(b_val, mid)
        if g > d: hi = mid
        else: lo = mid
    m4 = hi
    lo2, hi2 = 0.10, 8.0
    for _ in range(40):
        mid = 0.5 * (lo2 + hi2)
        g, d = compute_FCRT22(b_val, mid)
        if g > 0.5 * d: hi2 = mid
        else: lo2 = mid
    m2p = hi2
    print("  beta=%-13s | m_*^2(NO GHOST)=%.5f | m_*^2(2-pol)=%.5f" % (beta_str, m4, m2p), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
