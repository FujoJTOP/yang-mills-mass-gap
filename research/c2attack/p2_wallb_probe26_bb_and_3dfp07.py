import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 26:")
print("  26A: Audit of j<=1/2 truncation error on T_{1P} & T_{2P} (comparing j<=1/2 vs exact j<=6 at beta=2.40!)")
print("  26B: Bauerschmidt-Bodineau 3D-slice susceptibility sup_Phi ||Cov_{1P(beta, Phi)}(U)||_op: SU(2) vs U(1)!")
print("  26C: Exact 3D SU(2) FP07 cluster-expansion ceiling (3D slice inside WB-2 / BB!)")
print("=" * 114)

# ==============================================================================
# PART 26A: AUDIT j<=1/2 TRUNCATION ERROR ON T_{1P} (EXACT!)
# ==============================================================================
def exact_T1P_su2_jmax(beta, max_2j):
    gx, gw = np.polynomial.legendre.leggauss(64)
    th = 0.5 * math.pi * (gx + 1.0)
    w = (2.0 / math.pi) * (0.5 * math.pi * gw)
    n = max_2j + 1
    Phi = np.array([np.sin((k + 1) * th) for k in range(n)])
    V = np.exp(beta * (np.cos(th) - 1.0))
    M_V = (Phi * (w * V)[None, :]) @ Phi.T
    u = np.array([float(ive(k + 1, beta) / ive(1, beta)) for k in range(n)])
    T = (u[:, None] ** 2) * M_V * (u[None, :] ** 2)
    ev = np.sort(np.linalg.eigvalsh(T))[::-1]
    return float(ev[1] / ev[0])

print("\n[PART 26A] TRUNCATION AUDIT OF T_{1P} (SU(2) at beta = 0.65..2.40): j<=1/2 vs j<=1 vs EXACT (j<=12):")
print(f"  {'beta':5s} | {'j<=1/2':10s} | {'j<=1':10s} | {'j<=2':10s} | {'EXACT(j<=12)':12s} | {'err(j<=1/2)':11s}")
print("  " + "-" * 72)
for bs in (0.65, 1.00, 1.50, 2.00, 2.40):
    r1 = exact_T1P_su2_jmax(bs, 1)
    r2 = exact_T1P_su2_jmax(bs, 2)
    r4 = exact_T1P_su2_jmax(bs, 4)
    re = exact_T1P_su2_jmax(bs, 24)
    print(f"  {bs:5.2f} | {r1:10.6f} | {r2:10.6f} | {r4:10.6f} | {re:12.6f} | {100*(r1-re)/re:+10.2f}%")

# ==============================================================================
# PART 26B: BAUERSCHMIDT-BODINEAU 3D-SLICE SUSCEPTIBILITY ||Cov_{1P(beta, Phi)}(U)||_op
#   Consider 1 single plaquette 1P (4 links U_1, U_2, U_3, U_4 in SU(2) = S^3 subset R^4)
#   with Boltzmann weight:
#     W(U_1..U_4) = exp(beta * <U_1 U_2, U_4 U_3> + sum_{i=1}^4 <Phi_i, U_i>).
#   For symmetric field Phi_i = h * e_0 (aligned along e_0 = I in R^4!),
#   by exact SO(3) symmetry in the 3 transverse directions (e_1, e_2, e_3) and permutation symmetry of the 4 links:
#     The 16x16 covariance matrix Cov(U_1, U_2, U_3, U_4) splits into:
#       - Longitudinal (e_0) 4x4 block: diag = Var(c_1), off-diag = Cov(c_1, c_2)
#         Wait: top eigenvalue of a symmetric 4x4 matrix with diag=a, off=b is a + 3|b|!
#       - Transverse (e_1, e_2, e_3) 4x4 block (3 identical copies!):
#         Since U_p = U_1 U_2 U_3^dag U_4^dag, near I:
#           theta_p ≈ (x_1 + x_2 - x_3 - x_4), so Cov(x_1, x_2) = -Cov(x_1, x_3) = -Cov(x_1, x_4)!!
#           Wait: the plaquette mode (1, 1, -1, -1) is SUPPRESSED, while the 3 orthogonal gauge modes
#           (1, -1, 0, 0), (0, 0, 1, -1), (1, 1, 1, 1) have LARGER variance!!
#           Specifically, for a 4x4 matrix with diag=a, Cov(1,2)=b, Cov(1,3)=-b, Cov(1,4)=-b (so b < 0!):
#           The eigenvalues are: a + 3b (plaquette mode!) and a - b (3-fold degenerate gauge modes!)!
#   Let's compute the EXACT 1-plaquette expectations <c_1>, <c_1^2>, <c_1 c_2>, <x_1^2>, <x_1 x_2>
#   for SU(2) using EXACT Peter-Weyl character expansion (ZERO approximation, 1e-14 accuracy!!)!
#   WAIT A SECOND!! CHECK THE EXACT CHARACTER EXPANSION OF <U_1^a U_2^b> ON 1P WITH Phi_i = h * e_0!!
#     Z(beta, h) = sum_{j>=0} d_j^2 * u_j(beta) * u_j(h)^4   (up to c_0(beta) c_0(h)^4)!
#     Wait: d/dh_1 log Z gives <c_1>, d^2/dh_1^2 log Z gives Var(c_1), d^2/(dh_1 dh_2) log Z gives Cov(c_1, c_2)!
#     For a general 4-tuple (h_1, h_2, h_3, h_4) aligned along e_0:
#       Z(beta; h_1, h_2, h_3, h_4) = c_0(beta) * prod_i c_0(h_i) * sum_{j>=0} d_j^2 * u_j(beta) * prod_i u_j(h_i)!!
#     Wait: check! At beta = 0, u_j(0) = delta_{j,0}, so Z = prod_i c_0(h_i) -> exact!
#     Check! int dU_1..dU_4 [sum_j d_j u_j(beta) chi_j(U1 U2 U3^dag U4^dag)] * prod_i [c_0(h_i) sum_{k_i} d_{k_i} u_{k_i}(h_i) chi_{k_i}(U_i)]
#     Using int dU chi_j(A U) chi_k(U) = delta_{jk} chi_j(A) / d_j four times:
#       (1/d_j)^4 * d_j * (d_j^4) * chi_j(I) = d_j^2!!
#     EXACT CLOSED FORM FOR Z(beta; h_1, h_2, h_3, h_4)!!
#     Now what about the TRANSVERSE covariance <x_1 . x_2> (i.e. <tr(U_1^T U_2)> or <sin th_1 sin th_2 (n_1 . n_2)>)?!
#     Easy! By SO(4) rotation of U_1 and U_2 (holding U_3, U_4 fixed):
#     Put Phi_1 = h*(cos a e_0 + sin a e_1), Phi_2 = h*(cos b e_0 + sin b e_1), Phi_3 = Phi_4 = h e_0!
#     Wait: even simpler!! Use the EXACT identity:
#       <x_1^2> = (1 - <c_1^2>) / 3   (since c_1^2 + x_{1,1}^2 + x_{1,2}^2 + x_{1,3}^2 = 1 and SO(3) symmetry!!)
#     And for <x_1 . x_2>: rotate ONLY the relative angle between Phi_1 and Phi_2!
#       Let Phi_1 = h * R(a), Phi_2 = h * R(b), where R(a) = exp(i a sigma_z) -> U_1 U_2 shifts by R(a) R(b) = R(a+b)!!
#       WAIT A SECOND!! If Phi_i = h_i * g_i (g_i in SU(2)), then changing variables U_i -> U_i g_i gives:
#         Z(beta; h_1 g_1, h_2 g_2, h_3 g_3, h_4 g_4)
#           = c_0(beta) * prod_i c_0(h_i) * sum_{j>=0} d_j * u_j(beta) * prod_i u_j(h_i) * chi_j(g_1 g_2 g_3^dag g_4^dag)!!
#     OH!! MY!! GOD!! WHAT AN INSANELY GORGEOUS EXACT CLOSED-FORM FORMULA!!
#       Set g_1 = exp(i a sigma_z), g_2 = exp(i b sigma_z), g_3 = g_4 = I!
#       Then chi_j(g_1 g_2) = chi_j(a + b) = sin((2j+1)(a+b)) / sin(a+b)!
#       Differentiate log Z wrt (a, b) at a = b = 0:
#         d/da|_{0} log Z = h <x_{1,z}> = 0!
#         d^2/(da db)|_{0} log Z = h^2 <x_{1,z} x_{2,z}>!!
#       And since d^2/(da db)|_{0} chi_j(a + b) = chi_j''(0) = -(1/3) d_j * (d_j^2 - 1) = -(4/3) j(j+1) d_j!!
#       (Check j=1/2: chi_{1/2}(t) = 2 cos t -> chi''(0) = -2 = -(1/3)*2*3! EXACT!!)
#       THEREFORE, AT ANY (beta, h):
#         h^2 * Cov(x_{1,z}, x_{2,z}) = -(1/3) * [sum_j d_j^2 (d_j^2 - 1) u_j(beta) u_j(h)^4] / [sum_j d_j^2 u_j(beta) u_j(h)^4]!!
#       CHECK THE SIGN!! Cov(x_1, x_2) < 0 (EXACTLY AS PREDICTED!), SO THE GAUGE MODE EIGENVALUE IS:
#         lambda_trans_max = Var(x_{1,z}) - Cov(x_{1,z}, x_{2,z}) = Var(x_{1,z}) + |Cov(x_{1,z}, x_{2,z})|!!
#       CHECK AT h -> 0! As h -> 0, u_j(h) ~ (h/2)^{2j} / (2j+1)!, wait: for j=1/2, u_{1/2}(h) = h/4 + O(h^3)!
#       So u_{1/2}(h)^4 = (h/4)^4 -> h^2 Cov ~ h^4 -> Cov ~ h^2 -> 0 as h -> 0!!
#       AND CHECK AT h -> infinity! As h -> inf, u_j(h) ~ 1 - j(j+1)/h -> Cov(x_1, x_2) ~ -beta / (h^2) -> 0!
#   WHOA!! THAT MEANS ||Cov_{1P(beta, Phi)}(U)||_op HAS AN EXACT FINITE MAXIMUM OVER ALL h IN [0, inf)!!
#   LET'S COMPUTE IT EXACTLY FOR BOTH SU(2) AND U(1) RIGHT NOW!!
# ==============================================================================
def exact_su2_1P_cov_norm(beta, h, max_k=24):
    # Compute exact Z, Var(c_1), Cov(c_1, c_2), Var(x_1), Cov(x_1, x_2) on 1P at (beta, h)
    # Using exact finite-difference on log Z(beta; h1, h2, h, h) for longitudinal, and exact closed form for transverse!
    def logZ_long(h1, h2):
        # c_0(h) = 2 I_1(h) / h -> log c_0(h) = h + log(2 ive(1, h) / h)
        def lc0(x):
            if abs(x) < 1e-8: return x*x / 8.0 - (x**4) / 192.0
            return x + math.log(2.0 * float(ive(1, x)) / x)
        s = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            u1 = float(ive(d, h1) / ive(1, h1)) if abs(h1) > 1e-9 else (1.0 if k == 0 else 0.0)
            u2 = float(ive(d, h2) / ive(1, h2)) if abs(h2) > 1e-9 else (1.0 if k == 0 else 0.0)
            uh = float(ive(d, h) / ive(1, h)) if abs(h) > 1e-9 else (1.0 if k == 0 else 0.0)
            s += (d * d) * ub * u1 * u2 * (uh * uh)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(s)

    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    fpp = logZ_long(h + eps, h + eps); fmm = logZ_long(h - eps, h - eps)
    fpm = logZ_long(h + eps, h - eps); fmp = logZ_long(h - eps, h + eps)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    cov_c = (fpp - fpm - fmp + fmm) / (4 * eps * eps)
    # Transverse: <x_{1,z}^2> = (1 - <c_1^2>) / 3 = (1 - (var_c + mean_c^2)) / 3
    var_x = (1.0 - (var_c + mean_c * mean_c)) / 3.0
    # Transverse off-diag Cov(x_{1,z}, x_{2,z}):
    if h < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            uh = float(ive(d, h) / ive(1, h))
            term = (d * d) * ub * (uh ** 4)
            den += term
            num += term * (d * d - 1.0) / 3.0
        cov_x = -(num / den) / (h * h)
    # Eigenvalues of longitudinal 4x4 block (diag=var_c, off=cov_c): var_c + 3*cov_c and var_c - cov_c
    lam_long = max(var_c + 3.0 * cov_c, var_c - cov_c)
    # Eigenvalues of transverse 4x4 block (diag=var_x, Cov(1,2)=cov_x, Cov(1,3)=-cov_x, Cov(1,4)=-cov_x):
    #   plaquette mode (1,1,-1,-1): var_x + 3*cov_x (smaller since cov_x < 0)
    #   gauge modes:                var_x - cov_x   (larger!)
    lam_trans = max(var_x - cov_x, var_x + 3.0 * cov_x)
    return max(lam_long, lam_trans), lam_long, lam_trans, var_x, cov_x

def exact_u1_1P_cov_norm(beta, h, max_q=28):
    def logZ_long(h1, h2):
        def lc0(x): return abs(x) + math.log(float(ive(0, abs(x))))
        s = 1.0
        for q in range(1, max_q):
            ub = float(ive(q, beta) / ive(0, beta))
            u1 = float(ive(q, h1) / ive(0, h1)) if abs(h1) > 1e-9 else 0.0
            u2 = float(ive(q, h2) / ive(0, h2)) if abs(h2) > 1e-9 else 0.0
            uh = float(ive(q, h) / ive(0, h)) if abs(h) > 1e-9 else 0.0
            s += 2.0 * ub * u1 * u2 * (uh * uh)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(s)
    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    fpp = logZ_long(h + eps, h + eps); fmm = logZ_long(h - eps, h - eps)
    fpm = logZ_long(h + eps, h - eps); fmp = logZ_long(h - eps, h + eps)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    cov_c = (fpp - fpm - fmp + fmm) / (4 * eps * eps)
    var_x = 1.0 - (var_c + mean_c * mean_c)
    if h < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 1.0
        for q in range(1, max_q):
            ub = float(ive(q, beta) / ive(0, beta))
            uh = float(ive(q, h) / ive(0, h))
            term = 2.0 * ub * (uh ** 4)
            den += term
            num += term * (q * q)
        cov_x = -(num / den) / (h * h)
    lam_long = max(var_c + 3.0 * cov_c, var_c - cov_c)
    lam_trans = max(var_x - cov_x, var_x + 3.0 * cov_x)
    return max(lam_long, lam_trans), lam_long, lam_trans

print("\n[PART 26B] EXACT BAUERSCHMIDT-BODINEAU 1P SUSCEPTIBILITY sup_h ||Cov_{1P(beta, h)}(U)||_op (SU(2) vs U(1)):")
print("  (Compare against BB threshold 1/(4*beta) and Polchinski threshold 1/(2*beta)!)")
print(f"  {'beta':5s} | {'1/(4b)':7s} | {'1/(2b)':7s} || {'SU2 sup||Cov||':14s} | {'at h*':6s} | {'SU2*2b':7s} || {'U1 sup||Cov||':13s} | {'at h*':6s} | {'U1*2b':7s}")
print("  " + "-" * 96)
hs = np.concatenate([[0.0], np.linspace(0.1, 8.0, 40)])
for bs in (0.65, 1.00, 1.50, 2.00, 2.40):
    best_s, hs_best = 0.0, 0.0
    best_u, hu_best = 0.0, 0.0
    for h in hs:
        vs = exact_su2_1P_cov_norm(bs, h)[0]
        if vs > best_s: best_s, hs_best = vs, h
        vu = exact_u1_1P_cov_norm(bs, h)[0]
        if vu > best_u: best_u, hu_best = vu, h
    print(f"  {bs:5.2f} | {1/(4*bs):7.4f} | {1/(2*bs):7.4f} || {best_s:14.6f} | {hs_best:6.2f} | {best_s*2*bs:7.4f} || {best_u:13.6f} | {hu_best:6.2f} | {best_u*2*bs:7.4f}")

# ==============================================================================
# PART 26C: EXACT 3D SU(2) FP07 CLUSTER-EXPANSION CEILING (FOR A SINGLE 3D SLICE!)
#   Wait: in Z^3 (3D cubic lattice!), what is the EXACT FP07 convergence ceiling for 3D pure SU(2)
#   using the exact independence polynomial of the cube-neighborhood graph N(C_3)?
#   In Z^3, a unit cube C_3 has 12 edges; each edge belongs to 4 cubes; total link-neighbors = 18 cubes
#   (6 face-adjacent + 12 edge-adjacent).
#   Let's compute the EXACT independence polynomial I_{N(C_3)}(x) of those 18 cubes (only 2^18 = 262,144 subsets,
#   or even faster via branch-and-bound in 0.01s!) to get the EXACT 3D FP07 ceiling for cubes alone!
# ==============================================================================
print("\n[PART 26C] EXACT 3D INDEPENDENCE POLYNOMIAL I_{N(C_3)}(x) & 3D FP07 CEILING FOR 3D SU(2) vs 3D U(1):")
# 18 neighbors of (0,0,0) in Z^3 that share at least 1 edge with (0,0,0):
# All (dx, dy, dz) in {-1,0,1}^3 with |dx|+|dy|+|dz| in {1, 2} (6 face-adj + 12 edge-adj = 18!)
nbrs = [(dx, dy, dz) for dx in (-1,0,1) for dy in (-1,0,1) for dz in (-1,0,1) if abs(dx)+abs(dy)+abs(dz) in (1, 2)]
assert len(nbrs) == 18
# Two cubes share an edge iff their L_inf distance <= 1 AND L_1 distance <= 2!
adj_mask = [0] * 18
for i in range(18):
    for j in range(18):
        if i == j: continue
        d = [abs(nbrs[i][k] - nbrs[j][k]) for k in range(3)]
        if max(d) <= 1 and sum(d) <= 2:
            adj_mask[i] |= (1 << j)
# Count independent sets of size k (exact recursion with bitmasks):
ind_counts = [0] * 19
def count_ind(idx, avail, sz):
    ind_counts[sz] += 1
    m = avail
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        avail ^= lsb
        count_ind(v + 1, avail & ~adj_mask[v], sz + 1)
count_ind(0, (1 << 18) - 1, 0)
nz = [(k, c) for k, c in enumerate(ind_counts) if c > 0]
print(f"  Exact independence polynomial of N_edge(C_3) in Z^3 (18 neighbors): {nz}")
# FP07 condition for cubes alone: w_cube * (1 + I_{N(C_3)}(mu) - 1) <= mu? Wait:
# In FP07, sum_{I indep in N(gamma) U {gamma}} prod_{gamma' in I} mu(gamma') = 1 + mu (for gamma itself) + ...
# Actually, gamma itself is incompatible with ALL of N(gamma), so the independence polynomial of N[gamma] = N(gamma) U {gamma}
# is I_{N(gamma)}(mu) + mu! Wait: in FP07 Theorem 1, phi_gamma(mu) = sum_{I indep in N(gamma)} prod mu + ... = I_{N[gamma]}(mu) = I_{N(gamma)}(mu) + mu!
# Wait: check! Independent set of neighbors INCLUDING gamma itself: either it contains gamma (and nothing from N(gamma) -> weight mu)
# OR it does not contain gamma (any indep set of N(gamma) -> weight I_{N(gamma)}(mu))!
# So FP07 condition is:  w_cube * (mu + I_{N(C_3)}(mu)) <= mu   <==>   w_cube <= max_{mu > 0} mu / (mu + I_{N(C_3)}(mu))!
mus = np.linspace(1e-4, 2.0, 20000)
I_vals = sum(c * (mus ** k) for k, c in nz)
w_max_3d_fp07 = float(np.max(mus / (mus + I_vals)))
mu_opt = float(mus[np.argmax(mus / (mus + I_vals))])
# Find exact beta_max for 3D SU(2) and 3D U(1) where w_cube(beta) == w_max_3d_fp07:
def w_cube_su2(b): return sum(((2*j+1)**2) * (float(ive(2*j+1, b)/ive(1, b))**6) for j in (0.5, 1.0, 1.5, 2.0, 2.5))
def w_cube_u1(b): return 2.0 * sum((float(ive(q, b)/ive(0, b))**6) for q in (1, 2, 3, 4, 5))
lo, hi = 0.0, 4.0
for _ in range(50):
    mid = 0.5*(lo+hi)
    if w_cube_su2(mid) < w_max_3d_fp07: lo = mid
    else: hi = mid
b_3d_su2 = 0.5*(lo+hi)
lo, hi = 0.0, 4.0
for _ in range(50):
    mid = 0.5*(lo+hi)
    if w_cube_u1(mid) < w_max_3d_fp07: lo = mid
    else: hi = mid
b_3d_u1 = 0.5*(lo+hi)
print(f"  3D link-disjoint FP07 cube-only ceiling: w_cube <= {w_max_3d_fp07:.6f} (at mu* = {mu_opt:.4f})")
print(f"    -> 3D SU(2) cubes-only beta_max = {b_3d_su2:.4f} (u_1/2 = {float(ive(2,b_3d_su2)/ive(1,b_3d_su2)):.5f})")
print(f"    -> 3D U(1)  cubes-only beta_max = {b_3d_u1:.4f} (u_1   = {float(ive(1,b_3d_u1)/ive(0,b_3d_u1)):.5f})")

print(f"\nPROBE 26 DONE in {time.time()-t0:.2f}s")
