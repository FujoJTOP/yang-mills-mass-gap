import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import itertools
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate per AGENTS.md §7.1
peak_bytes = 64 * 1024 * 1024  # <= 64 MB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R541 M4-6w: EXACT MULTI-SLAB Z2 TANH-PRODUCT REPRESENTATION & ALL-BETA0 FINITE-VOLUME ELECTRIC GAP ===")

violations = 0
rng = np.random.default_rng(54101)

# ---------------------------------------------------------------------------
# PART 1: EXACT 2^N Z2 SLAB-AVERAGING IDENTITY (N = 1..8)
#         (sum_{tau in {+-1}^N} (prod tau_b) exp(sum tau_b h_b)) / (sum exp(sum tau_b h_b)) == prod tanh(h_b)
# ---------------------------------------------------------------------------
max_z2_err = 0.0
for N in [1, 2, 3, 4, 6, 8]:
    guard()
    h = rng.uniform(-2.5, 2.5, size=N)
    num = 0.0
    den = 0.0
    for tau in itertools.product((-1.0, 1.0), repeat=N):
        prod_t = 1.0
        dot_th = 0.0
        for t_i, h_i in zip(tau, h):
            prod_t *= t_i
            dot_th += t_i * h_i
        w = math.exp(dot_th)
        num += prod_t * w
        den += w
    lhs = num / den
    rhs = 1.0
    for h_i in h:
        rhs *= math.tanh(h_i)
    err = abs(lhs - rhs)
    max_z2_err = max(max_z2_err, err)
print("[PART 1] Exact 2^N Z2 slab-averaging identity (N=1..8): max_err = %.2e" % max_z2_err)
if max_z2_err > 1e-13:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: EXACT l-SLAB TRANSFER-MATRIX KERNEL TANH(Delta F_l / 2) PRODUCT IDENTITY
#         ON ENTRYWISE-POSITIVE PSD T > 0 COMMUTING WITH CENTER-FLIP V!
# ---------------------------------------------------------------------------
N_half = 4
N_st = 2 * N_half
B_m = rng.normal(size=(N_half, N_half))
T_m = 0.55 * (B_m.T @ B_m) / float(np.linalg.eigvalsh(B_m.T @ B_m)[-1]) + 0.12 * np.eye(N_half)
C_q = rng.uniform(0.05, 0.15, size=(N_half, N_half))
Q_blk = 0.5 * (C_q + C_q.T) + 0.08 * np.ones((N_half, N_half))
min_off = float(np.min(T_m + Q_blk))
if min_off <= 0.02:
    Q_blk = Q_blk + (0.04 - min_off) * np.ones((N_half, N_half))
P_blk = Q_blk + T_m
T_mat = np.block([[P_blk, Q_blk], [Q_blk, P_blk]])
# V swaps u <-> (u + N_half) % N_st
V_idx = np.array([(u + N_half) % N_st for u in range(N_st)], dtype=int)
# Random Z2-odd observable O(u) in [-1, 1] with O(V u) = -O(u)
o_half = rng.uniform(-1.0, 1.0, size=N_half)
O_vec = np.concatenate([o_half, -o_half])

print("\n[PART 2] Exact l-slab transfer-matrix kernel tanh-product identity (N_slabs=3, l=1,2,3,4):")
print("  l |  <O(0)O(3l)>_exact |  E[O0*O3*prod tanh] |   abs_err   | E[prod |tanh|] | sup|tanh|^3 | sup|tanh(dF_l/2)|")
for ell in [1, 2, 3, 4]:
    guard()
    K = np.linalg.matrix_power(T_mat, ell)  # entrywise > 0!
    assert float(np.min(K)) > 0.0
    # Exact open-cylinder correlator with uniform boundary weights 1:
    # Z_open = sum_{u0, u1, u2, u3} K(u0, u1) K(u1, u2) K(u2, u3)
    # <O(0) O(3l)> = (1/Z_open) sum O(u0) O(u3) K(u0, u1) K(u1, u2) K(u2, u3)
    K3 = K @ K @ K
    Z_open = float(np.sum(K3))
    corr_exact = float(O_vec @ (K3 @ O_vec)) / Z_open

    # Compute exact tanh(Delta F_l(u, v) / 2) = (K(u, v) - K(u, V v)) / (K(u, v) + K(u, V v))
    K_flip = K[:, V_idx]
    th_mat = (K - K_flip) / (K + K_flip)
    sup_th = float(np.max(np.abs(th_mat)))

    # Exact expectation under open-chain measure over (u0, u1, u2, u3) in {0..N_st-1}^4:
    # sum_{u0,u1,u2,u3} O(u0) O(u3) [K(u0,u1) th(u0,u1)] [K(u1,u2) th(u1,u2)] [K(u2,u3) th(u2,u3)] / Z_open
    M_th = K * th_mat
    M_abs = K * np.abs(th_mat)
    corr_th = float(O_vec @ ((M_th @ M_th @ M_th) @ O_vec)) / Z_open
    abs_bd = float(np.sum(M_abs @ M_abs @ M_abs)) / Z_open
    err_k = abs(corr_exact - corr_th)
    print("  %d |     %+.8f    |     %+.8f     |   %.2e  |   %.8f   |  %.8f |     %.8f" %
          (ell, corr_exact, corr_th, err_k, abs_bd, sup_th ** 3, sup_th))
    if err_k > 1e-13 or abs(corr_exact) > abs_bd + 1e-13 or abs_bd > sup_th ** 3 + 1e-13:
        violations += 1

# ---------------------------------------------------------------------------
# PART 3: LIVE 4D SU(2) OPEN-CYLINDER [0, T] x T_2^3 EXACT MULTI-SEAM TANH VERIFICATION
#         VERIFY <P1(0)P1(T)> == E[P1(0)P1(T) * prod_{t=0}^{T-1} tanh(beta0 * Q_wall(t))]
#         AND |<P1(0)P1(T)>| <= E[prod |tanh(beta0 * Q_wall(t))|] <= tanh(beta0 * Ls^2)^T!
# ---------------------------------------------------------------------------
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def run_open_cyl_4d_mc(T, Ls, beta0, n_therm=100, n_meas=300, seed=1):
    r = np.random.default_rng(seed)
    # Free (open) temporal BCs at t=0 and t=T:
    # Spatial links U[t, x1, x2, x3, j] for t in 0..T, j in 1..3
    # Temporal links U[t, x1, x2, x3, 0] for t in 0..T-1
    # Spatial plaquettes at t=0..T (with weight 1/2 at t=0 and t=T, or weight 1 everywhere —
    # BOTH preserve the exact Z2 seam identity because V_t leaves ALL spatial plaquettes 100% invariant!).
    U = np.zeros((T + 1, Ls, Ls, Ls, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0

    def hb(st, b):
        nv = float(np.linalg.norm(st))
        if nv < 1e-12:
            v = r.normal(size=4); return v / np.linalg.norm(v)
        vh = st / nv
        a_hb = b * nv
        while True:
            r1 = max(r.random(), 1e-15); r2 = max(r.random(), 1e-15); r3 = r.random()
            l2 = -(math.log(r1) + (math.cos(2.0 * math.pi * r3) ** 2) * math.log(r2)) / (2.0 * a_hb)
            if l2 > 1.0:
                continue
            if r.random() ** 2 <= 1.0 - l2:
                x0 = 1.0 - 2.0 * l2; break
        v3 = r.normal(size=3); v3 /= np.linalg.norm(v3)
        s = math.sqrt(max(0.0, 1.0 - x0 * x0))
        x = np.array([x0, s * v3[0], s * v3[1], s * v3[2]], dtype=np.float64)
        return qmul(x, qconj(vh))

    def sweep():
        # Update temporal links t = 0..T-1
        for t in range(T):
            for x1 in range(Ls):
                for x2 in range(Ls):
                    for x3 in range(Ls):
                        st = np.zeros(4, dtype=np.float64)
                        for j in (1, 2, 3):
                            nx = [x1, x2, x3]; nx[j - 1] = (nx[j - 1] + 1) % Ls
                            px = [x1, x2, x3]; px[j - 1] = (px[j - 1] - 1) % Ls
                            st += qmul(U[t + 1, x1, x2, x3, j],
                                       qconj(qmul(U[t, x1, x2, x3, j], U[t, nx[0], nx[1], nx[2], 0])))
                            st += qmul(qconj(U[t + 1, px[0], px[1], px[2], j]),
                                       qmul(qconj(U[t, px[0], px[1], px[2], 0]), U[t, px[0], px[1], px[2], j]))
                        U[t, x1, x2, x3, 0] = hb(st, beta0)
        # Update spatial links t = 0..T
        for t in range(T + 1):
            for x1 in range(Ls):
                for x2 in range(Ls):
                    for x3 in range(Ls):
                        for j in (1, 2, 3):
                            st = np.zeros(4, dtype=np.float64)
                            nj = [x1, x2, x3]; nj[j - 1] = (nj[j - 1] + 1) % Ls
                            if t < T:
                                st += qmul(U[t, nj[0], nj[1], nj[2], 0],
                                           qconj(qmul(U[t, x1, x2, x3, 0], U[t + 1, x1, x2, x3, j])))
                            if t > 0:
                                st += qmul(qconj(U[t - 1, nj[0], nj[1], nj[2], 0]),
                                           qmul(qconj(U[t - 1, x1, x2, x3, j]), U[t - 1, x1, x2, x3, 0]))
                            for k in (1, 2, 3):
                                if k == j:
                                    continue
                                nk = [x1, x2, x3]; nk[k - 1] = (nk[k - 1] + 1) % Ls
                                pk = [x1, x2, x3]; pk[k - 1] = (pk[k - 1] - 1) % Ls
                                pknj = list(pk); pknj[j - 1] = (pknj[j - 1] + 1) % Ls
                                st += qmul(U[t, nj[0], nj[1], nj[2], k],
                                           qconj(qmul(U[t, x1, x2, x3, k], U[t, nk[0], nk[1], nk[2], j])))
                                st += qmul(qconj(U[t, pknj[0], pknj[1], pknj[2], k]),
                                           qmul(qconj(U[t, pk[0], pk[1], pk[2], j]), U[t, pk[0], pk[1], pk[2], k]))
                            U[t, x1, x2, x3, j] = hb(st, beta0)

    for _ in range(n_therm):
        sweep()

    raw_c, rb_c, abs_b = [], [], []
    for m in range(n_meas):
        if m % 25 == 0:
            guard()
        sweep()
        # Measure P_1(0) and P_1(T)
        def poly1(t_sl):
            s_p = 0.0
            for x2 in range(Ls):
                for x3 in range(Ls):
                    pr = np.array([1.0, 0.0, 0.0, 0.0])
                    for x1 in range(Ls):
                        pr = qmul(pr, U[t_sl, x1, x2, x3, 1])
                    s_p += pr[0]
            return s_p / (Ls * Ls)
        p0 = poly1(0)
        pT = poly1(T)
        # Measure prod_{t=0}^{T-1} tanh(beta0 * Q_wall(t)) at x1 = Ls - 1
        prod_th = 1.0
        prod_abs = 1.0
        for t in range(T):
            qw = 0.0
            for x2 in range(Ls):
                for x3 in range(Ls):
                    # P_{01}(t, Ls-1, x2, x3)
                    u1 = U[t, Ls - 1, x2, x3, 0]
                    u2 = U[t + 1, Ls - 1, x2, x3, 1]
                    u3 = U[t, 0, x2, x3, 0]
                    u4 = U[t, Ls - 1, x2, x3, 1]
                    pq = qmul(qmul(u4, u3), qconj(qmul(u1, u2)))
                    qw += pq[0]
            th = math.tanh(beta0 * qw)
            prod_th *= th
            prod_abs *= abs(th)
        raw_c.append(p0 * pT)
        rb_c.append(p0 * pT * prod_th)
        abs_b.append(prod_abs)
    def st_mean(arr):
        a = np.array(arr)
        return float(np.mean(a)), float(np.std(a, ddof=1) / math.sqrt(len(a)))
    return st_mean(raw_c), st_mean(rb_c), st_mean(abs_b)

print("\n[PART 3] Live 4D SU(2) open-cylinder [0, T] x T_2^3 exact Z2 multi-seam tanh-product audit:")
print("  beta0 | T | <P1(0)P1(T)>_raw +- err | E[P0*PT*prod tanh] +- err | E[prod|tanh|] | tanh(beta0*4)^T | agree_3sig")
for beta0 in [0.7, 1.0, 1.5]:
    for T in [2, 4]:
        guard()
        (rm, re), (rbm, rbe), (am, ae) = run_open_cyl_4d_mc(
            T, 2, beta0, n_therm=90, n_meas=280, seed=int(54100 + 100 * beta0 + T))
        univ_bd = math.tanh(beta0 * 4.0) ** T
        diff = abs(rm - rbm)
        comb_err = math.sqrt(re * re + rbe * rbe)
        agree = (diff <= 3.5 * comb_err + 1e-6) and (abs(rbm) <= am + 3.0 * (rbe + ae) + 1e-6) and (am <= univ_bd + 1e-9)
        print("   %4.1f | %d |   %+.4f +- %.4f      |    %+.4f +- %.4f        |    %.5f    |     %.5f     |     %s" %
              (beta0, T, rm, re, rbm, rbe, am, univ_bd, "OK" if agree else "FAIL"))
        if not agree:
            violations += 1

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.1fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
