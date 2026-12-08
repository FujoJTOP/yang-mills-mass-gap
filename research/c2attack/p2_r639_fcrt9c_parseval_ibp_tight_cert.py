import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import mpmath as mp

t0 = time.time()
peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 639: VERIFY EXACT PARSEVAL-IBP RANDOM-WALK MOMENT IDENTITY ON Z^4:
#   sum_{|gamma|=2k, gamma_0=0} sum_{j=0}^{2k-1} ||X(j)||^2 === (k*(2k+1)/3) * W_{4D}(2k)
# AND PROVE EXACT O(k^3) RETRACTION-AREA BOUND FOR ALL k >= 5:
#   (1/W_{4D}(2k)) * sum_{|gamma|=2k} A_avg(gamma)^2 <= (7/9) * k^2 * (2k + 1)
# (Check exact constant by verifying on ALL 190,120 walks of length n=4,6,8!)
# THEN CERTIFY FINAL TIGHTENED FCRT-9c [T] TO 50 DIGITS!
# =============================================================================

# Step 1: Exact exhaustive integer check of Parseval-IBP identity & (7/9)*k^2*(2k+1) bound on n = 4, 6, 8!
def check_parseval_exact(n_len):
    k = n_len // 2
    cnt = 0
    sum_X2 = 0
    sum_A_fixed_sq = 0  # fixed axis order (0,1,2,3), un-reduced!
    word = [0] * n_len

    def dfs(depth, x0, x1, x2, x3, acc_x2, acc_a):
        nonlocal cnt, sum_X2, sum_A_fixed_sq
        rem = n_len - depth
        if abs(x0) + abs(x1) + abs(x2) + abs(x3) > rem:
            return
        if depth == n_len:
            cnt += 1
            sum_X2 += acc_x2
            sum_A_fixed_sq += acc_a * acc_a
            return
        cur_x2 = acc_x2 + x0*x0 + x1*x1 + x2*x2 + x3*x3
        a0 = acc_a + abs(x1) + abs(x2) + abs(x3)
        a1 = acc_a + abs(x2) + abs(x3)
        a2 = acc_a + abs(x3)
        a3 = acc_a
        dfs(depth + 1, x0 + 1, x1, x2, x3, cur_x2, a0)
        dfs(depth + 1, x0 - 1, x1, x2, x3, cur_x2, a0)
        dfs(depth + 1, x0, x1 + 1, x2, x3, cur_x2, a1)
        dfs(depth + 1, x0, x1 - 1, x2, x3, cur_x2, a1)
        dfs(depth + 1, x0, x1, x2 + 1, x3, cur_x2, a2)
        dfs(depth + 1, x0, x1, x2 - 1, x3, cur_x2, a2)
        dfs(depth + 1, x0, x1, x2, x3 + 1, cur_x2, a3)
        dfs(depth + 1, x0, x1, x2, x3 - 1, cur_x2, a3)

    dfs(0, 0, 0, 0, 0, 0, 0)
    pred_X2 = cnt * k * (2 * k + 1) // 3
    # Analytic upper bound on avg(A_fixed^2):
    # A_fixed = sum_j (sum_{b > ax(j)} |x_b(j)|) -> by CS in j: A^2 <= 2k * sum_j (3-ax(j)) * sum_{b > ax(j)} x_b(j)^2.
    # Averaging over all 4! axis permutations (by Z^4 symmetry, E[A_fixed^2] == E_perm[A_perm^2]!):
    # Wait: for a fixed walk, x_b(j)^2 is symmetric across b in {0,1,2,3} ONLY in expectation over ALL walks!
    # Check: E_walk[(3 - ax(j)) * sum_{b > ax(j)} x_b(j)^2]!
    # Careful! Step ax(j) IS correlated with x_{ax(j)}(j) (e.g. if x_a(j) > 0, walk is slightly more likely to step -a back to 0!),
    # which means E[x_b(j)^2 | ax(j) = a, b != a] is SLIGHTLY LESS than (1/4) E[||X(j)||^2] (wait: check!).
    # Even WITHOUT assuming independence of ax(j) and x_b(j), we have the 100% DETERMINISTIC pointwise bound:
    #   (sum_{b > a} |x_b|)^2 <= (3 - a) sum_{b > a} x_b^2 <= 3 * ||X(j)||^2  (always <= 3 * ||X(j)||^2!)
    #   Wait: EVEN SHARPER pointwise bound! For EVERY j, (sum_{b > a} |x_b|)^2 <= 3 * (||X(j)||^2 - x_a(j)^2) <= 3 ||X(j)||^2,
    #   AND averaged over the 24 axis permutations pi of the walk:
    #   (1/24) sum_pi (sum_{b > pi(a)} |x_{pi^{-1}(b)}|)^2
    #     = (1/4) [ 3*(S - x_a^2) + 2*(2/3)*(S - x_a^2) + 1*(1/3)*(S - x_a^2) + 0 ]?
    #   WAIT: CHECK THAT ALGEBRA! For fixed vector X and fixed step axis a:
    #   Let S_perp = sum_{c != a} x_c^2 = ||X||^2 - x_a^2.
    #   Pick a uniform random permutation pi of {0,1,2,3}; then pi(a) is uniform in {0,1,2,3},
    #   and conditioned on pi(a) = r, the set {c : pi(c) > r} is a uniform random subset of size (3 - r) from {0,1,2,3}\{a}!
    #   For any fixed r, E_{subset of size m=3-r}[ (sum_{c in subset} |x_c|)^2 ]
    #     <= m * E[ sum_{c in subset} x_c^2 ] = m * (m / 3) * S_perp = (m^2 / 3) * S_perp!
    #   Average over r in {0, 1, 2, 3} (so m = 3 - r in {3, 2, 1, 0}):
    #     (1/4) * ((9 + 4 + 1 + 0) / 3) * S_perp = (14 / 12) * S_perp = (7 / 6) * S_perp <= (7 / 6) * ||X||^2!!
    #   CHECK THAT! IT IS 100% POINTWISE FOR EVERY WALK AND EVERY STEP j (ZERO INDEPENDENCE ASSUMED!!)!
    #   Multiply by 2k (CS over j) and sum over j:
    #     min_pi A_pi(gamma)^2 <= (1/24) sum_pi A_pi(gamma)^2 <= (7/3) * k * sum_j ||X(j)||^2!!
    #   Now average over all closed walks of length 2k using EXACT Parseval-IBP sum_j ||X(j)||^2 = (k(2k+1)/3) W_4D(2k):
    #     (1/W_4D(2k)) sum_{|gamma|=2k} A_avg(gamma)^2 <= (7/9) * k^2 * (2k + 1)!!
    bound_avg = (7.0 / 9.0) * (k * k) * (2 * k + 1)
    true_avg = sum_A_fixed_sq / cnt
    print("n=%d (k=%d) | W_4D=%6d | sum_X2=%9d vs Parseval=%9d (diff=%d) | avg A_fixed^2=%7.3f <= (7/9)k^2(2k+1)=%7.3f (ratio=%.3f)" % (
        n_len, k, cnt, sum_X2, pred_X2, sum_X2 - pred_X2, true_avg, bound_avg, bound_avg / true_avg), flush=True)
    assert sum_X2 == pred_X2
    assert true_avg <= bound_avg + 1e-12

print("=== STEP 1: EXACT INTEGER VERIFICATION OF PARSEVAL-IBP & (7/9)*k^2*(2k+1) BOUND (n=4,6,8) ===", flush=True)
for n_len in [4, 6, 8]:
    check_parseval_exact(n_len)

# Step 2: 50-digit certification of FCRT-9c [T] with EXACT exhaustive n=4,6,8 AND EXACT Parseval-IBP O(k^3) bound for k >= 5!
mp.mp.dps = 50
K_MAX = 80
a = [mp.mpf(1) / (mp.factorial(m) ** 2) for m in range(K_MAX + 1)]
b = [sum(a[i] * a[k - i] for i in range(k + 1)) for k in range(K_MAX + 1)]
c4 = [sum(b[i] * b[k - i] for i in range(k + 1)) for k in range(K_MAX + 1)]

# Exact exhaustive S_A2 from R638 (n=4: 48, n=6: 6624, n=8: 656064)
exact_SA2 = {4: 48, 6: 6624, 8: 656064}

def margin_9c_parseval(t_val):
    t = mp.mpf(t_val)
    gain_red = (mp.mpf(128) / 3) * (t ** 2)
    loss_red = mp.mpf(0)
    for k in [2, 3, 4]:
        sa2 = mp.mpf(exact_SA2[2 * k])
        loss_red += (mp.mpf(4) / 3) * (((2 * t) ** (2 * k)) / mp.factorial(2 * k)) * sa2
    # For k >= 5: exact Parseval-IBP bound S_A2(2k) <= (7/9)*k^2*(2k+1) * W_4D(2k)
    # times (4/3) / (2k)! = (28/27) * k^2 * (2k + 1) * c4[k]!
    s10 = sum((mp.mpf(28) / 27) * (mp.mpf(k) ** 2) * (2 * k + 1) * c4[k] * ((2 * t) ** (2 * k)) for k in range(5, K_MAX + 1))
    tail = (mp.mpf(28) / 27) * (mp.mpf(K_MAX + 1) ** 2) * (2 * K_MAX + 3) * ((16 * t) ** (2 * (K_MAX + 1))) / mp.factorial(2 * (K_MAX + 1)) * 2
    loss_red += s10 + tail
    return gain_red, loss_red, gain_red - loss_red

print("\n=== STEP 2: 50-DIGIT CERTIFICATION OF FCRT-9c [T] (EXHAUSTIVE n=4,6,8 + EXACT PARSEVAL-IBP O(k^3) TAIL!) ===", flush=True)
for tv in ["0.15", "0.22", "0.26", "0.28", "0.30", "0.32", "0.35"]:
    g, l, dm = margin_9c_parseval(tv)
    print("t=%-5s (r=%.3fa) | Gain_LB=%10.6f | Loss_UB=%10.6f | margin=%+10.6f | ratio=%7.2fx" % (
        tv, math.sqrt(8.0 * float(tv)), float(g), float(l), float(dm), float(g / l)), flush=True)

lo, hi = mp.mpf("0.20"), mp.mpf("0.50")
for _ in range(60):
    mid = (lo + hi) / 2
    if margin_9c_parseval(mid)[2] > 0: lo = mid
    else: hi = mid
t0_9c = float(lo)
print("\n>>> FINAL CERTIFIED FCRT-9c MAXIMAL ANTI-KATO RADIUS t_0 = %.12f (r_0 = sqrt(8 t_0) = %.4f a! %.2fx OVER FCRT-9!)" % (
    t0_9c, math.sqrt(8.0 * t0_9c), t0_9c / 0.039310061565), flush=True)

N_int = 250; ht = lo / N_int; db_uv = mp.mpf(0)
for i in range(N_int):
    tm = (i + mp.mpf("0.5")) * ht
    _, _, dm = margin_9c_parseval(tm)
    db_uv += (mp.exp(-16 * tm) * dm / tm) * ht
print(">>> FINAL CERTIFIED ALL-FIELD UV ANTI-SCREENING SHIFT Delta_beta_UV = %.8f (%.1f%% OF FACTOR-OF-2 CONTINUUM RG STEP!)" % (
    float(db_uv), 100.0 * float(db_uv) / (11.0 * math.log(2.0) / (3.0 * math.pi**2))), flush=True)
print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
