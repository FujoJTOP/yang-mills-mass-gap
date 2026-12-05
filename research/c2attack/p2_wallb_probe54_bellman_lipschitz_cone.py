import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 54: INVARIANT BELLMAN-LIPSCHITZ CONE B(u) = log(T_Lambda e^u) ON EXACT TRANSFER MATRIX!")
print("  Zero unknown psi_0! Zero adversarial boundary U_2! Zero slack at Free Maxwell (=1.000) & Proca (=e^{-m})!")
print("  54A: Exact Bellman trajectory u_0=0 -> u_*=log(psi_0): local log-oscillation M_n & Lipschitz norm theta_n")
print("       on 1x1, 2x1, 2x2, 3x2, 3x3, C_3, 2-cube for Z_2 at b = 0.4407, 0.5410, 0.7614, 1.0000!")
print("  54B: Exact 1P Bellman-Lipschitz W_1 contraction theta_*(W_1) for SU(2) vs matched-u U(1) across [0.65, 3.00]!")
print("  54C: Test whether M_* (plaquette log-oscillation of log psi_0) stays UNIFORM IN VOLUME (1x1 -> 3x3, C_3 -> 2C)!")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

def u1_u(beta, n):
    return ive(n, beta) / ive(0, beta)

def match_u1_beta(u_target):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if u1_u(mid, 1) < u_target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def fwht_matrix(P):
    H = np.array([[1.0]])
    s2 = 1.0 / np.sqrt(2.0)
    for _ in range(P):
        H = s2 * np.block([[H, H], [H, -H]])
    return H

def build_planar_z2(mx, my, b):
    P = mx * my
    edge_masks = []
    for y in range(my + 1):
        for x in range(mx):
            m = 0
            if y > 0: m |= (1 << ((y - 1) * mx + x))
            if y < my: m |= (1 << (y * mx + x))
            edge_masks.append(m)
    for y in range(my):
        for x in range(mx + 1):
            m = 0
            if x > 0: m |= (1 << (y * mx + (x - 1)))
            if x < mx: m |= (1 << (y * mx + x))
            edge_masks.append(m)
    n = 1 << P
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for m in edge_masks:
        b1 = m & -m
        b2 = m ^ b1
        if b2 == 0:
            dA += ((A & b1) != 0).astype(np.int32)
        else:
            dA += (((A & b1) != 0) ^ ((A & b2) != 0)).astype(np.int32)
    H = fwht_matrix(P)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    pop = np.array([bin(i).count("1") for i in range(n)], dtype=np.float64)
    w_half = np.exp(0.5 * b * (P - 2.0 * pop))
    S_idx = np.arange(n, dtype=np.int32)
    S_mat = np.column_stack([np.where((S_idx & (1 << p)) == 0, 1.0, -1.0) for p in range(P)])
    return P, n, K, w_half, S_mat

def build_c3_z2(b):
    cube_edges = [
        (0, 2), (0, 3), (0, 4), (0, 5),
        (1, 2), (1, 3), (1, 4), (1, 5),
        (2, 4), (2, 5), (3, 4), (3, 5),
    ]
    n = 32
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for f1, f2 in cube_edges:
        b1 = ((A >> f1) & 1) if f1 < 5 else 0
        b2 = ((A >> f2) & 1) if f2 < 5 else 0
        dA += (b1 ^ b2)
    H = fwht_matrix(5)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    S_idx = np.arange(n, dtype=np.int32)
    bits = np.array([(S_idx >> f) & 1 for f in range(5)], dtype=np.int32)
    b5 = bits[0] ^ bits[1] ^ bits[2] ^ bits[3] ^ bits[4]
    all_bits = np.vstack([bits, b5[None, :]])
    w_half = np.exp(0.5 * b * (6.0 - 2.0 * all_bits.sum(axis=0)))
    S_mat = np.where(all_bits.T == 0, 1.0, -1.0)
    return 6, n, K, w_half, S_mat

def build_2cube_z2(b):
    indep_faces = [0, 1, 2, 3, 4, 6, 7, 8, 9]
    face_to_bit = {f: idx for idx, f in enumerate(indep_faces)}
    edges_2c = [
        (0, 2), (0, 3), (0, 4), (0, 5),
        (2, 4), (2, 5), (3, 4), (3, 5),
        (1, 2, 7), (1, 3, 8), (1, 4, 9), (1, 5, 10),
        (7, 9), (7, 10), (8, 9), (8, 10),
        (6, 7), (6, 8), (6, 9), (6, 10),
    ]
    n = 512
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for etup in edges_2c:
        par = np.zeros(n, dtype=np.int32)
        for f in etup:
            if f in face_to_bit:
                par ^= ((A >> face_to_bit[f]) & 1)
        dA += par
    H = fwht_matrix(9)
    u = np.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    S_idx = np.arange(n, dtype=np.int32)
    bits = np.array([(S_idx >> k) & 1 for k in range(9)], dtype=np.int32)
    b5 = bits[0] ^ bits[1] ^ bits[2] ^ bits[3] ^ bits[4]
    b10 = bits[5] ^ bits[1] ^ bits[6] ^ bits[7] ^ bits[8]
    all_bits = np.vstack([bits, b5[None, :], b10[None, :]])
    w_half = np.exp(0.5 * b * (11.0 - 2.0 * all_bits.sum(axis=0)))
    S_mat = np.where(all_bits.T == 0, 1.0, -1.0)
    return 11, n, K, w_half, S_mat

def bellman_lipschitz_audit_z2(P, n, K, w_half, S_mat):
    """Run exact Bellman iteration f_{k+1} = T f_k (normalized) to ground state psi_0!
    Compute:
      1) Exact lam2(T) = ev[-2] / ev[-1]
      2) Local plaquette log-oscillation M_* = max_{s, g} |log psi_0(s^g) - log psi_0(s)| / (2 * d_min)
         (note: for independent plaquettes exp((b/2) sum s_p), log psi_0 changes by b per flipped plaquette,
          so |Delta log psi_0| / (2 * d_min) == b / 2!Wait: let's report M_* = max |Delta log psi_0| / d_min!)
      3) Exact Bellman-Lipschitz contraction norm of P_T = D B_{log psi_0}:
           theta_* = max_{s, g} sum_q |E_{P_T(.|s)}[s'_q] - E_{P_T(.|s^g)}[s'_q]| / (2 * d_min)
         AND theta_0 (at u_0 = 0, i.e., BEFORE knowing psi_0!)!
      4) Notice: if theta_* < 1, then lam2(T) <= theta_* < 1! Check theta_* >= lam2(T)!
    """
    T = (w_half[:, None] * K) * w_half[None, :]
    evals, evecs = eigh(T)
    lam2 = float(evals[-2] / evals[-1])
    psi0 = np.abs(evecs[:, -1])
    log_psi0 = np.log(psi0)

    # Minimal Bianchi-preserving generators g
    h0 = np.sum(S_mat != S_mat[0:1, :], axis=1)
    d_min = int(np.min(h0[1:]))
    gen_xor = np.where(h0 == d_min)[0]

    # Exact Markov kernel P_u(s -> s') proportional to K[s, s'] * w_half[s'] * exp(u[s'])
    # At u = 0: P_0(s -> s') prop to K[s, s'] * w_half[s']
    # At u = log_psi0: P_*(s -> s') prop to K[s, s'] * w_half[s'] * psi0[s']
    def eval_cone_and_theta(u_vec):
        # First compute M(u) = max_{s, g} |u[s^g] - u[s]| / d_min (per flipped plaquette)
        M_u = 0.0
        for g in gen_xor:
            val = float(np.max(np.abs(u_vec[np.arange(n) ^ int(g)] - u_vec))) / d_min
            if val > M_u: M_u = val
        # Compute E_{P_u(.|s)}[S'] for ALL s in 0..n-1 simultaneously! (Matrix multiply!)
        wt = w_half * np.exp(u_vec - u_vec.max())
        P_mat = K * wt[None, :]
        P_mat /= P_mat.sum(axis=1, keepdims=True)
        means = P_mat @ S_mat  # (n, P)
        # Max L1 shift over ALL s in 0..n-1 and ALL minimal generators g!
        theta_max = 0.0
        theta_I = 0.0
        for g in gen_xor:
            g = int(g)
            diff_l1 = np.sum(np.abs(means[np.arange(n) ^ g] - means), axis=1) / (2.0 * d_min)
            if diff_l1[0] > theta_I: theta_I = float(diff_l1[0])
            mx = float(np.max(diff_l1))
            if mx > theta_max: theta_max = mx
        return M_u, theta_I, theta_max

    M0, th0_I, th0_max = eval_cone_and_theta(np.zeros(n))
    Ms, ths_I, ths_max = eval_cone_and_theta(log_psi0)
    return d_min, lam2, Ms, th0_max, ths_I, ths_max

print("\n[PART 54A & 54C] EXACT BELLMAN-LIPSCHITZ CONE (M_* = log-osc/plaq, theta_*(I) & theta_*(MAX ALL s!) vs lam2(T)):")
print("  (NOTE: Needs theta_* < 1.000! Free Maxwell = 1.000, Proca m=0.95 = 0.3867! ZERO adversarial U_2!)")
for b, lbl in [(0.4407, "b_c^4D (u=0.414)"), (0.5410, "SU(2)@2.40 (u=0.494)"), (0.7614, "b_c^3D (u=0.642)"), (1.0000, "DEEP ORDERED (WB-4 died!)")]:
    print(f"\n  --- Z_2 at b = {b:.4f} [{lbl}] ---")
    print("  model   |  N  | lam2(T) | M_* (osc/plaq) | theta_0(MAX) | theta_*(I) | theta_*(MAX ALL s!) | < 1.000?")
    print("  " + "-" * 100)
    for name, builder in [
        ("1x1", lambda bb: build_planar_z2(1, 1, bb)),
        ("2x1", lambda bb: build_planar_z2(2, 1, bb)),
        ("2x2", lambda bb: build_planar_z2(2, 2, bb)),
        ("3x2", lambda bb: build_planar_z2(3, 2, bb)),
        ("3x3", lambda bb: build_planar_z2(3, 3, bb)),
        ("C_3", build_c3_z2),
        ("2-cube", build_2cube_z2),
    ]:
        guard()
        P, n, K, wh, Sm = builder(b)
        dmin, l2, Ms, th0, thsI, thsM = bellman_lipschitz_audit_z2(P, n, K, wh, Sm)
        print(f"  {name:7s} | {n:3d} | {l2:.5f} |      {Ms:.5f}   |     {th0:.5f}  |   {thsI:.5f}  |           {thsM:.5f}   | {str(thsM < 1.0)}")

# --------------------------------------------------------------------------------------
# PART 54B: EXACT 1P BELLMAN-LIPSCHITZ W_1 CONTRACTION theta_*(W_1) FOR SU(2) vs MATCHED-u U(1)!
# On 1P, exact ground state psi_0(th) of T_{1P}: P_T(th -> th') prop to K(th, th') * e^{(b/2) cos th'} * psi_0(th').
# Compute EXACT Wasserstein-1 Lipschitz contraction sup_{th} W_1(P_T(th, .), P_T(th + dth, .)) / dth!
# --------------------------------------------------------------------------------------
def exact_1P_bellman_w1_su2(beta, jmax=10):
    M = 80
    th = np.arange(1, M + 1) * np.pi / (M + 1)
    dth = np.pi / (M + 1)
    w_haar = (2.0 / (M + 1)) * np.sin(th)**2
    dims = np.arange(1, 2 * jmax + 2)
    chi = np.sin(np.outer(dims, th)) / np.sin(th)[None, :]
    u_vec = np.array([ive(d, beta) / ive(1, beta) for d in dims])
    K = (chi.T * (u_vec**4)[None, :]) @ chi
    ehalf = np.exp(0.5 * beta * np.cos(th))
    sw = np.sqrt(w_haar)
    T = np.outer(sw * ehalf, sw * ehalf) * K
    ev, U = eigh(T)
    lam2 = float(ev[-2] / ev[-1])
    psi0 = np.abs(U[:, -1]) / sw  # density wrt Haar!
    # Markov kernel P_T(i -> j) prop to K[i, j] * w_haar[j] * ehalf[j] * psi0[j]
    P = K * (w_haar * ehalf * psi0)[None, :]
    P /= P.sum(axis=1, keepdims=True)
    # Exact 1D W_1 contraction between adjacent rows i and i+1
    max_w1 = 0.0
    for i in range(M - 1):
        Fdiff = np.cumsum(P[i] - P[i + 1])
        w1 = float(np.sum(np.abs(Fdiff[:-1])))
        if w1 > max_w1: max_w1 = w1
    M_osc = float(np.max(np.abs(np.diff(np.log(psi0)))) / dth)
    return lam2, max_w1, M_osc

def exact_1P_bellman_w1_u1(beta_u1, nmax=18):
    M = 80
    th = np.linspace(0, 2 * np.pi, M, endpoint=False)
    dth = 2 * np.pi / M
    ns = np.arange(-nmax, nmax + 1)
    u_vec = np.array([ive(abs(n), beta_u1) / ive(0, beta_u1) for n in ns])
    diff = th[:, None] - th[None, :]
    K = np.zeros((M, M))
    for n, un in zip(ns, u_vec):
        K += (un**4) * np.cos(n * diff)
    ehalf = np.exp(0.5 * beta_u1 * np.cos(th))
    T = np.outer(ehalf, ehalf) * K / M
    ev, U = eigh(T)
    lam2 = float(ev[-2] / ev[-1])
    psi0 = np.abs(U[:, -1])
    P = K * (ehalf * psi0)[None, :]
    P /= P.sum(axis=1, keepdims=True)
    max_w1 = 0.0
    for i in range(M // 2):
        Fdiff = np.cumsum(P[i] - P[(i + 1) % M])
        c = np.median(Fdiff)
        w1 = float(np.sum(np.abs(Fdiff - c)))
        if w1 > max_w1: max_w1 = w1
    M_osc = float(np.max(np.abs(np.diff(np.log(psi0)))) / dth)
    return lam2, max_w1, M_osc

print("\n[PART 54B] EXACT 1P BELLMAN-LIPSCHITZ W_1 CONTRACTION theta_*(W_1): SU(2) vs MATCHED-u U(1) (NEED < 1.000!):")
print("  b_SU2 | u_1/2  | b_U1   | SU(2): lam2, theta_W1, |d log psi| | U(1): lam2, theta_W1, |d log psi| | U1/SU2")
print("  " + "-" * 106)
for bs in [1.00, 1.50, 2.00, 2.11, 2.40, 3.00]:
    guard()
    u = su2_u(bs, 0.5)
    bu = match_u1_beta(u)
    ls, ws, ms = exact_1P_bellman_w1_su2(bs)
    lu, wu, mu = exact_1P_bellman_w1_u1(bu)
    print(f"  {bs:5.2f} | {u:.4f} | {bu:6.3f} | {ls:.5f}, {ws:.5f},   {ms:.4f}    | {lu:.5f}, {wu:.5f},   {mu:.4f}    | {wu/ws:6.3f}x")

print(f"\nPROBE 54 DONE in {time.time() - t0:.2f}s")
