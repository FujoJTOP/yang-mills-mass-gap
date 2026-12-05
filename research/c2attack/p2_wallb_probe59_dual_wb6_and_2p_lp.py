import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, expm
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 285 * 285 * 8 * 20
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 59: DUAL SPIN-NETWORK WB-6 BELLMAN-LIPSCHITZ CONTRACTION ON 1P & 2P (SU(2) vs U(1)!)")
print("                      + EXACT 1-STEP vs 2-STEP (T^2) BELLMAN CONTRACTION & DUAL DRIFT AUDIT!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def w1_1d_weighted_tree(p, q, edge_weights):
    # Exact W_1 on a path graph 0 - 1 - 2 - ... - (N-1) with step lengths edge_weights[i] = d(i, i+1):
    # W_1(p, q) = sum_{i=0}^{N-2} edge_weights[i] * |sum_{k=0}^i (p[k] - q[k])|!
    cdf_diff = np.cumsum(p - q)[:-1]
    return float(np.sum(np.abs(cdf_diff) * edge_weights))

# --------------------------------------------------------------------------------------
# PART 59A: EXACT DUAL SPIN-NETWORK WB-6 ON 1P (SU(2) vs FULL U(1))!
# In dual (representation) space on 1P:
#   SU(2): states are two_j = 0, 1, 2, ..., 2*Jmax (a half-line Z_>=0!).
#     K_1P = diag(u_j(beta)^4),  V = exp((beta/2) * M_1), where M_1[i, i+-1] = 1 (entrywise >= 0!!)!
#     Dual transfer matrix: T_dual = K^{1/2} V K^{1/2} (ENTRYWISE STRICTLY POSITIVE!!).
#     Its Markov kernel (Doob h-transform by psi_0) is:
#       P_dual[i, j] = T_dual[i, j] * psi_0[j] / (lam1 * psi_0[i])!
#     Wait: EVEN WITHOUT psi_0 (for ANY v in dual Bellman cone):
#       T_tilde_dual = V K  (or K V),  P_v[i, j] propto V[i, j] * K[j] * exp(v[j])!
#   U(1): states are n = -Nmax, ..., 0, ..., +Nmax (a full line Z!).
#     K_1P = diag(u_n(beta_u1)^4),  V = exp((beta_u1/2) * M_1), where M_1[n, n+-1] = 1 (entrywise >= 0!!)!
#   Test exact W_1 contraction of P_dual on Z_>=0 (SU(2)) vs Z (U(1)) with:
#     (a) Uniform metric d(i, i+1) = 1
#     (b) Natural spectral / exponential metric (or optimal Lyapunov-weighted metric d(i, i+1) = w_i)!
# --------------------------------------------------------------------------------------
print("\n[PART 59A] EXACT DUAL SPIN-NETWORK WB-6 ON 1P: SU(2) (Z>=0) vs U(1) (Z)!")
print(f"  {'beta_SU2':>8s} {'u_1/2':>7s} | {'SU2 lam2':>9s} {'SU2 dW1(v*)':>11s} {'SU2 dW1(0)':>10s} | {'b_U1':>6s} {'U1 lam2':>9s} {'U1 dW1(v*)':>10s} {'U1 dW1(0)':>10s} | {'U1/SU2':>7s}")
print("  " + "-" * 108)

J2_max = 18
N_u1 = 14
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00]:
    guard()
    # SU(2) dual 1P
    dim_s = J2_max + 1
    M_s = np.diag(np.ones(dim_s - 1), 1) + np.diag(np.ones(dim_s - 1), -1)
    V_s = expm(0.5 * beta * M_s)
    K_s = np.array([u_su2(0.5 * tj, beta) ** 4 for tj in range(dim_s)])
    sK_s = np.sqrt(K_s)
    T_s = (sK_s[:, None] * V_s) * sK_s[None, :]
    ev_s, U_s = eigh(T_s)
    lam1_s, lam2_s = ev_s[-1], ev_s[-2]
    psi0_s = np.abs(U_s[:, -1])
    # Doob Markov kernel of T_s (exact Bellman derivative at fixed point!)
    P_s_star = (T_s * psi0_s[None, :]) / (lam1_s * psi0_s[:, None])
    # Also at v = 0 for T_tilde = K^{1/2} V K^{1/2} -> P_0[i, j] = T_s[i, j] / sum_k T_s[i, k]
    P_s_0 = T_s / T_s.sum(axis=1, keepdims=True)
    # Wait: ALSO check T_tilde = V K (where K is on the right, so P_0[i, j] propto V[i, j] * K[j]!)
    VK_s = V_s * K_s[None, :]
    P_s_vk0 = VK_s / VK_s.sum(axis=1, keepdims=True)
    w_unif_s = np.ones(dim_s - 1)
    th_s_star = max(w1_1d_weighted_tree(P_s_star[i], P_s_star[i + 1], w_unif_s) for i in range(dim_s - 1))
    th_s_0 = max(w1_1d_weighted_tree(P_s_vk0[i], P_s_vk0[i + 1], w_unif_s) for i in range(dim_s - 1))

    # U(1) dual 1P
    u_val = u_su2(0.5, beta)
    b_u1 = solve_b_u1_matched(u_val)
    ns = np.arange(-N_u1, N_u1 + 1)
    dim_u = len(ns)
    M_u = np.diag(np.ones(dim_u - 1), 1) + np.diag(np.ones(dim_u - 1), -1)
    V_u = expm(0.5 * b_u1 * M_u)
    K_u = np.array([u_u1(n, b_u1) ** 4 for n in ns])
    sK_u = np.sqrt(K_u)
    T_u = (sK_u[:, None] * V_u) * sK_u[None, :]
    ev_u, U_u = eigh(T_u)
    lam1_u, lam2_u = ev_u[-1], ev_u[-2]
    psi0_u = np.abs(U_u[:, -1])
    P_u_star = (T_u * psi0_u[None, :]) / (lam1_u * psi0_u[:, None])
    VK_u = V_u * K_u[None, :]
    P_u_vk0 = VK_u / VK_u.sum(axis=1, keepdims=True)
    w_unif_u = np.ones(dim_u - 1)
    th_u_star = max(w1_1d_weighted_tree(P_u_star[i], P_u_star[i + 1], w_unif_u) for i in range(dim_u - 1))
    th_u_0 = max(w1_1d_weighted_tree(P_u_vk0[i], P_u_vk0[i + 1], w_unif_u) for i in range(dim_u - 1))

    print(f"  {beta:8.2f} {u_val:7.4f} | {lam2_s/lam1_s:9.5f} {th_s_star:11.5f} {th_s_0:10.5f} | {b_u1:6.3f} {lam2_u/lam1_u:9.5f} {th_u_star:10.5f} {th_u_0:10.5f} | {th_u_star/th_s_star:6.2f}x")

# --------------------------------------------------------------------------------------
# PART 59B: EXACT DUAL SPIN-NETWORK WB-6 ON 2P (SU(2) vs U(1))!
# WAIT A SECOND! Look at the dual Markov kernel P_dual(x -> y) on 2P:
#   In U(1) 2P: states are (n1, n2) in Z^2, K = diag(u_{n1}^3 u_{n2}^3 u_{n1-n2}), V = exp((b_u1/2)(M1+M2))!
#   In SU(2) 2P: states are (tj1, tj2, tk) with K = diag(u_{j1}^3 u_{j2}^3 u_k), V = exp((beta/2)(M1+M2))!
#   LOOK AT THE DUAL DRIFT (LYAPUNOV FUNCTION Phi(state) = TOTAL SPIN LENGTH L = 3*j1 + 3*j2 + k)!
#   Wait: in dual space, for ANY non-trivial state s != 0 (vacuum):
#     What is the EXACT return-to-vacuum / drift rate of P_dual(s -> s') on 2P for SU(2) vs U(1)?!
#   EVEN BETTER: Check the EXACT dual W_1 contraction (with metric d = |tj1-tj1'| + |tj2-tj2'| + alpha*|tk-tk'|)
#   AND check the **1-STEP DUAL ROW-SUM RATIO** (Perron-Frobenius / Lyapunov contraction on the excited subspace!)
#   Wait: recall the classic **Frobenius / Foster-Lyapunov** bound for ANY entrywise positive operator T!
#   If T >= 0 and we have a positive test vector h > 0 (with h[0] = 1) such that:
#     (T h)[s] <= theta * (T h)[0] * h[s]   for all s != 0 ???
#   No! Even cleaner — **Birkhoff–Hopf / Hilbert Projective Metric** OR **Exact Dobrushin Ergodicity Coefficient**
#   OR **Exact 1-step W_1 contraction in dual space**!
#   Let's compute the EXACT dual W_1 contraction (via exact Kantorovich LP on the 2P spin-network graph!)
#   for BOTH SU(2) and U(1) at beta = 1.50, 2.00, 2.40!
# --------------------------------------------------------------------------------------
print("\n[PART 59B] EXACT DUAL SPIN-NETWORK WB-6 ON 2P (SU(2) vs MATCHED-u U(1)):")
from sympy.physics.wigner import wigner_6j

def build_2p_su2_dual(beta, Jmax=3):
    states = []
    for tj1 in range(0, 2 * Jmax + 1):
        for tj2 in range(0, 2 * Jmax + 1):
            for tk in range(abs(tj1 - tj2), tj1 + tj2 + 1, 2):
                states.append((tj1, tj2, tk))
    idx_map = {st: i for i, st in enumerate(states)}
    dim = len(states)
    M1 = np.zeros((dim, dim), dtype=np.float64)
    for i, (tj1, tj2, tk) in enumerate(states):
        j1, j2, k = 0.5 * tj1, 0.5 * tj2, 0.5 * tk
        for tj1p in (tj1 - 1, tj1 + 1):
            if 0 <= tj1p <= 2 * Jmax:
                j1p = 0.5 * tj1p
                for tkp in (tk - 1, tk + 1):
                    st_p = (tj1p, tj2, tkp)
                    if st_p in idx_map:
                        kp = 0.5 * tkp
                        w6 = float(wigner_6j(0.5, j1, j1p, j2, kp, k))
                        M1[idx_map[st_p], i] = np.sqrt((tj1 + 1) * (tj1p + 1) * (tk + 1) * (tkp + 1)) * (w6 ** 2)
    P_swap = np.zeros((dim, dim), dtype=np.float64)
    for i, (tj1, tj2, tk) in enumerate(states):
        P_swap[idx_map[(tj2, tj1, tk)], i] = 1.0
    M2 = P_swap @ M1 @ P_swap.T
    K = np.array([
        (u_su2(0.5 * tj1, beta) ** 3) * (u_su2(0.5 * tj2, beta) ** 3) * u_su2(0.5 * tk, beta)
        for (tj1, tj2, tk) in states
    ], dtype=np.float64)
    V = expm(0.5 * beta * (M1 + M2))
    sK = np.sqrt(K)
    T = (sK[:, None] * V) * sK[None, :]
    ev, U = eigh(T)
    lam1, lam2 = ev[-1], ev[-2]
    psi0 = np.abs(U[:, -1])
    P_star = (T * psi0[None, :]) / (lam1 * psi0[:, None])
    # Exact graph edges from nonzero entries of M1 + M2 (each step is a single plaquette shift!)
    adj = (M1 + M2) > 1e-12
    edges = []
    for i in range(dim):
        for j in range(i + 1, dim):
            if adj[i, j]:
                edges.append((i, j))
    # Build LP constraint matrix once
    m = len(edges)
    A_ub = lil_matrix((2 * m, dim), dtype=np.float64)
    b_ub = np.ones(2 * m, dtype=np.float64)
    for e_i, (i, j) in enumerate(edges):
        A_ub[2 * e_i, i] = 1.0; A_ub[2 * e_i, j] = -1.0
        A_ub[2 * e_i + 1, j] = 1.0; A_ub[2 * e_i + 1, i] = -1.0
    A_csc = A_ub.tocsc()
    bounds = [(0.0, 0.0)] + [(None, None)] * (dim - 1)

    # Check W_1 over ALL graph edges (only up to interior states tj1,tj2 <= 2*Jmax-1 to avoid artificial truncation wall)
    w1_max = 0.0
    w1_vac = 0.0
    worst_edge = None
    for (i, j) in edges:
        if max(states[i][0], states[i][1], states[j][0], states[j][1]) > 2 * Jmax - 1:
            continue
        res = linprog(-(P_star[i] - P_star[j]), A_ub=A_csc, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success
        val = float(-res.fun)
        if val > w1_max:
            w1_max = val
            worst_edge = (states[i], states[j])
        if i == 0 and val > w1_vac:
            w1_vac = val
    # Also check TV contraction (Dobrushin ergodicity coefficient = max_{i~j} TV(P_i, P_j)!)
    tv_max = max(0.5 * float(np.sum(np.abs(P_star[i] - P_star[j]))) for (i, j) in edges
                 if max(states[i][0], states[i][1], states[j][0], states[j][1]) <= 2 * Jmax - 1)
    return dim, lam2 / lam1, w1_vac, w1_max, tv_max, worst_edge

def build_2p_u1_dual(b_u1, Nmax=4):
    ns = np.arange(-Nmax, Nmax + 1)
    states = [(n1, n2) for n1 in ns for n2 in ns]
    idx_map = {st: i for i, st in enumerate(states)}
    dim = len(states)
    M1 = np.zeros((dim, dim), dtype=np.float64)
    M2 = np.zeros((dim, dim), dtype=np.float64)
    for i, (n1, n2) in enumerate(states):
        for dn in (-1, 1):
            if (n1 + dn, n2) in idx_map:
                M1[idx_map[(n1 + dn, n2)], i] = 1.0
            if (n1, n2 + dn) in idx_map:
                M2[idx_map[(n1, n2 + dn)], i] = 1.0
    K = np.array([
        (u_u1(n1, b_u1) ** 3) * (u_u1(n2, b_u1) ** 3) * u_u1(n1 - n2, b_u1)
        for (n1, n2) in states
    ], dtype=np.float64)
    V = expm(0.5 * b_u1 * (M1 + M2))
    sK = np.sqrt(K)
    T = (sK[:, None] * V) * sK[None, :]
    ev, U = eigh(T)
    lam1, lam2 = ev[-1], ev[-2]
    psi0 = np.abs(U[:, -1])
    P_star = (T * psi0[None, :]) / (lam1 * psi0[:, None])
    # Graph edges: 1-step in n1 or n2 (distance = 1)
    edges = []
    for i in range(dim):
        for j in range(i + 1, dim):
            if M1[i, j] > 0.5 or M2[i, j] > 0.5:
                edges.append((i, j))
    m = len(edges)
    A_ub = lil_matrix((2 * m, dim), dtype=np.float64)
    b_ub = np.ones(2 * m, dtype=np.float64)
    for e_i, (i, j) in enumerate(edges):
        A_ub[2 * e_i, i] = 1.0; A_ub[2 * e_i, j] = -1.0
        A_ub[2 * e_i + 1, j] = 1.0; A_ub[2 * e_i + 1, i] = -1.0
    A_csc = A_ub.tocsc()
    bounds = [(0.0, 0.0)] + [(None, None)] * (dim - 1)
    vac_idx = idx_map[(0, 0)]
    w1_max = 0.0
    w1_vac = 0.0
    for (i, j) in edges:
        if max(abs(states[i][0]), abs(states[i][1]), abs(states[j][0]), abs(states[j][1])) > Nmax - 1:
            continue
        res = linprog(-(P_star[i] - P_star[j]), A_ub=A_csc, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success
        val = float(-res.fun)
        if val > w1_max:
            w1_max = val
        if (i == vac_idx or j == vac_idx) and val > w1_vac:
            w1_vac = val
    return dim, lam2 / lam1, w1_vac, w1_max

print(f"  {'beta':>6s} | {'SU2 lam2':>9s} {'SU2 W1(vac)':>11s} {'SU2 W1(MAX)':>11s} {'SU2 TV_max':>10s} | {'b_U1':>6s} {'U1 lam2':>9s} {'U1 W1(vac)':>10s} {'U1 W1(MAX)':>10s}")
print("  " + "-" * 102)
for beta in [1.00, 1.50, 2.00, 2.40]:
    guard()
    dim_s, l2_s, wv_s, wm_s, tv_s, we_s = build_2p_su2_dual(beta, Jmax=2)
    b_u1 = solve_b_u1_matched(u_su2(0.5, beta))
    dim_u, l2_u, wv_u, wm_u = build_2p_u1_dual(b_u1, Nmax=3)
    print(f"  {beta:6.2f} | {l2_s:9.5f} {wv_s:11.5f} {wm_s:11.5f} {tv_s:10.5f} | {b_u1:6.3f} {l2_u:9.5f} {wv_u:10.5f} {wm_u:10.5f}  (worst={we_s})")

# --------------------------------------------------------------------------------------
# PART 59C: EXACT 1-STEP (T) vs 2-STEP (T^2) vs k-STEP BELLMAN-LIPSCHITZ CONTRACTION ON Z_2 C_3 & 1P!
#   Verify exact sub-multiplicativity and see how fast W_1(T^k) drops!
# --------------------------------------------------------------------------------------
print("\n[PART 59C] 1-STEP vs 2-STEP vs 4-STEP DUAL BELLMAN W_1 CONTRACTION ON 1P SU(2) AT beta = 2.40:")
beta = 2.40
dim_s = 19
M_s = np.diag(np.ones(dim_s - 1), 1) + np.diag(np.ones(dim_s - 1), -1)
V_s = expm(0.5 * beta * M_s)
K_s = np.array([u_su2(0.5 * tj, beta) ** 4 for tj in range(dim_s)])
sK_s = np.sqrt(K_s)
T_s = (sK_s[:, None] * V_s) * sK_s[None, :]
ev_s, U_s = eigh(T_s)
lam1_s, lam2_s = ev_s[-1], ev_s[-2]
psi0_s = np.abs(U_s[:, -1])
P_s = (T_s * psi0_s[None, :]) / (lam1_s * psi0_s[:, None])
w_unif = np.ones(dim_s - 1)
Pk = np.eye(dim_s)
for k in [1, 2, 3, 4]:
    Pk = Pk @ P_s
    th_k = max(w1_1d_weighted_tree(Pk[i], Pk[i + 1], w_unif) for i in range(dim_s - 1))
    print(f"  k={k}: (lam2/lam1)^k = {(lam2_s/lam1_s)**k:.6e} | dual_W1(P^k) = {th_k:.6e} | ratio = {th_k / ((lam2_s/lam1_s)**k):.3f}")

print("\nPROBE 59 DONE in %.2fs" % (time.time() - t0))
