"""Round 498 Track 1 Probe: Exact eta_3 = rho_mu(W_{-1}, W_{-2}) and Analytic Bound on S^3 & S_3/2T.
Checks:
1. Exact Hilbert-space inequality: sum_{i=1}^4 ||(P_i* - P_0) g||^2 <= (1 + 3*eta_3) ||g||^2
   and exact spectral norm lambda_max(sum (P_i* - P_0)|_{V_rest}) vs 1 + 3*eta_3 on S_3.
2. Exact rho_mu(W_{-1}, W_{-2}) under Vol I Heat-Kernel on 2T (24 elements) and continuous S^3
   via analytic bound:
     rho_mu(W_{-1}, W_{-2}) <= analytic formula from pi-Markov chain + K(U1 U2 Z) perturbation
   and how far beta_eff pushes past 0.6000 -> 0.6250 -> 0.66+!
"""
import os, time, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np

peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# --- Part A: Exact finite-group check on S_3 (|G|=6, |G|^4=1296) ---
# Build S_3 multiplication table
from itertools import permutations
perms = list(permutations([0, 1, 2]))
p2i = {p: i for i, p in enumerate(perms)}
nG = 6
mul = np.zeros((nG, nG), dtype=int)
inv = np.zeros(nG, dtype=int)
for i, p in enumerate(perms):
    for j, q in enumerate(perms):
        r = tuple(p[q[k]] for k in range(3))
        mul[i, j] = p2i[r]
        if r == (0, 1, 2):
            inv[i] = j

# Character chi_2 (trace of 2D irrep): id->2, 3-cycles->-1, transpositions->0
def s3_chi(idx):
    p = perms[idx]
    fixed = sum(1 for k in range(3) if p[k] == k)
    return fixed - 1  # id:2, 3-cyc:-1, trans:0

chi_vec = np.array([s3_chi(i) for i in range(nG)], dtype=float)

def test_s3_eta3(beta, h_scales):
    # Plaquette kernel K(w) = exp(beta * chi(w))
    # Single-link densities pi_k(u) = exp(h_k * chi(u * g_k^-1))
    rng = np.random.default_rng(42)
    N = nG ** 4
    idx = np.arange(N)
    u1 = (idx // (nG**3)) % nG
    u2 = (idx // (nG**2)) % nG
    u3 = (idx // nG) % nG
    u4 = idx % nG
    w12 = mul[u1, u2]
    w34 = mul[u3, u4]
    w1234 = mul[w12, w34]
    # W_{-i}:
    # i=0 (u1): W_{-1} = u2 u3 u4
    # i=1 (u2): W_{-2} = u3 u4 u1
    # i=2 (u3): W_{-3} = u4 u1 u2
    # i=3 (u4): W_{-4} = u1 u2 u3
    W = [
        mul[u2, w34],
        mul[w34, u1],
        mul[u4, w12],
        mul[w12, u3],
    ]
    K = np.exp(beta * chi_vec[w1234])
    pi_all = np.ones(N)
    g_ext = [0, 1, 2, 3]
    for k, hs in enumerate(h_scales):
        uk = [u1, u2, u3, u4][k]
        # chi(uk * g_ext^-1)
        pi_all *= np.exp(hs * chi_vec[mul[uk, inv[g_ext[k]]]])
    mu = K * pi_all
    mu /= mu.sum()
    sq = np.sqrt(mu)

    # Exact rho_mu(W_{-i}, W_{-j}) via 6x6 joint matrix
    eta_pairs = []
    for i in range(4):
        for j in range(i + 1, 4):
            P = np.zeros((nG, nG))
            np.add.at(P, (W[i], W[j]), mu)
            p_i = P.sum(axis=1)
            p_j = P.sum(axis=0)
            M = P / np.sqrt(np.outer(p_i, p_j))
            sv = np.linalg.svd(M, compute_uv=False)
            eta_pairs.append(sv[1])
    eta3 = max(eta_pairs)

    # Also compute rho_pi(W_{-i}, W_{-j}) under product measure pi
    pi_n = pi_all / pi_all.sum()
    eta_pi = []
    for i in range(4):
        for j in range(i + 1, 4):
            P = np.zeros((nG, nG))
            np.add.at(P, (W[i], W[j]), pi_n)
            p_i = P.sum(axis=1)
            p_j = P.sum(axis=0)
            M = P / np.sqrt(np.outer(p_i, p_j))
            sv = np.linalg.svd(M, compute_uv=False)
            eta_pi.append(sv[1])

    # Compute exact lambda_max(sum Q_i) on L_0^2(mu) and on V_rest
    # Build orthonormal basis for each Q_i = P_i* - P_0 in L^2(mu)
    # In L^2(mu) with weight mu, map f -> sqrt(mu) f in R^N.
    Q_sum = np.zeros((N, N))
    one = sq.copy()
    for i in range(4):
        # Indicator vectors of W[i] == a
        for a in range(nG):
            mask = (W[i] == a)
            w_a = mu[mask].sum()
            if w_a > 0:
                v = np.zeros(N)
                v[mask] = sq[mask] / math.sqrt(w_a)
                Q_sum += np.outer(v, v)
        Q_sum -= np.outer(one, one)
    ev_all = np.linalg.eigvalsh(Q_sum)
    lam_max_all = ev_all[-1]

    # Project onto V_rest = orthogonal complement of 1 and all f_k(u_k)
    cols = [one]
    for uk in [u1, u2, u3, u4]:
        for a in range(nG):
            v = np.zeros(N)
            m = (uk == a)
            v[m] = sq[m]
            cols.append(v)
    B = np.column_stack(cols)
    U_add, s_add, _ = np.linalg.svd(B, full_matrices=False)
    U_add = U_add[:, s_add > 1e-10]
    P_rest = np.eye(N) - U_add @ U_add.T
    Q_rest = P_rest @ Q_sum @ P_rest
    lam_max_rest = np.linalg.eigvalsh(Q_rest)[-1]
    return eta3, max(eta_pi), lam_max_all, lam_max_rest, 1.0 + 3.0 * eta3

print("=== Part A: S_3 Exact Audit of sum(P_i* - P_0) <= 1 + 3*eta_3 ===")
for beta, hs in [(0.15, [0.3, 0.3, 0.3, 0.3]), (0.25, [0.5, 0.4, 0.3, 0.2]), (0.4, [0.6, 0.6, 0.6, 0.6])]:
    guard()
    e3, epi, lall, lrest, ub = test_s3_eta3(beta, hs)
    print(f"beta={beta:.2f} hs={hs}: eta3={e3:.5f} (pi:{epi:.5f}) | lam_all={lall:.5f} lam_rest={lrest:.5f} <= 1+3*eta3={ub:.5f} (OK={lall <= ub + 1e-12})")

# --- Part B: Analytic S^3 Vol I Heat-Kernel bound for eta_3 = rho_mu(W_{-1}, W_{-2}) ---
# Wait: how does the joint density of (W_{-1}, W_{-2}) behave under mu?
# Let Z = U_3 U_4, so W1 = U_2 Z, W2 = Z U_1, and plaquette U_1 U_2 Z = Z^{-1} W2 W1 (up to cyclic trace:
# tr(U_1 U_2 U_3 U_4) = tr(U_1 U_2 Z) = tr(Z^{-1} W2 W1 Z^{-1} Z) = tr(Z^{-1} W2 W1)! Wait:
# Check algebra carefully!
# W1 = U_2 Z => U_2 = W1 Z^{-1}
# W2 = Z U_1 => U_1 = Z^{-1} W2
# U_1 U_2 Z = (Z^{-1} W2) (W1 Z^{-1}) Z = Z^{-1} W2 W1 !!
# WAIT A SECOND! Look at the class function K(U_1 U_2 Z) = K(Z^{-1} W2 W1) = K(W1 Z^{-1} W2)!
# Now what if we compare the joint measure mu(W1, W2) against the PRODUCT of its marginals?
# Even simpler: we can write K(U_1 U_2 Z) = c_0 + c_1 cos(psi) + r(psi) on S^3, OR use
# Holley-Stroock / Cauchy-Schwarz relative to pi!
# Wait: under pi, W1 = U_2 Z and W2 = Z U_1 are conditionally independent given Z!
# What is the exact operator norm rho_pi(W1, W2) on continuous S^3?
# Let's compute BOTH:
# (1) Exact rho_mu(W_{-1}, W_{-2}) for Vol I Heat-Kernel on continuous S^3 using SU(2) / 2T!
#     Actually for SU(2), let's test the worst-case external fields on 2T (24 elements -> 24^4=331776 too big for dense,
#     but for W1, W2 we only need the 24x24 joint matrix P(W1, W2)!! Computing P(W1, W2) is O(24^3) = 13,824 ops!!)

# Build 2T (binary tetrahedral group, 24 quaternions in S^3)
q2T = []
for s in [-1.0, 1.0]:
    for axis in range(4):
        v = [0.0, 0.0, 0.0, 0.0]
        v[axis] = s
        q2T.append(tuple(v))
for s0 in [-0.5, 0.5]:
    for s1 in [-0.5, 0.5]:
        for s2 in [-0.5, 0.5]:
            for s3 in [-0.5, 0.5]:
                q2T.append((s0, s1, s2, s3))
q2T = np.array(q2T)  # (24, 4)

def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2,
    ])

def qinv(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])

n2T = 24
mul2T = np.zeros((n2T, n2T), dtype=int)
inv2T = np.zeros(n2T, dtype=int)
for i in range(n2T):
    qi = qinv(q2T[i])
    inv2T[i] = int(np.argmin(np.linalg.norm(q2T - qi, axis=1)))
    for j in range(n2T):
        p = qmul(q2T[i], q2T[j])
        mul2T[i, j] = int(np.argmin(np.linalg.norm(q2T - p, axis=1)))

def hk_kernel_vec(beta_eff, dots):
    # Vol I Menotti-Onofri Heat-Kernel on SU(2):
    # t = 1/(2*beta_eff), K_t(psi) = sum_{n>=1} n * exp(-t*(n^2-1)) * sin(n*psi)/sin(psi)
    # dots = cos(psi) in [-1, 1]
    t = 1.0 / (2.0 * beta_eff)
    psi = np.arccos(np.clip(dots, -1.0, 1.0))
    res = np.zeros_like(psi)
    for n in range(1, 25):
        c = n * math.exp(-t * (n * n - 1.0))
        # sin(n*psi)/sin(psi)
        val = np.where(np.abs(np.sin(psi)) > 1e-10,
                       np.sin(n * psi) / np.where(np.abs(np.sin(psi)) > 1e-10, np.sin(psi), 1.0),
                       n * np.where(dots >= 0, 1.0, (-1.0) ** (n - 1)))
        res += c * val
    return res

def compute_2T_eta3(beta_eff, h_dirs):
    # Exact 24x24 joint distribution of (W_{-1}, W_{-2}) = (U_2 Z, Z U_1)
    # where Z = U_3 U_4 has distribution pi_3 * pi_4!
    # pi_k(u) = prod_{m=1}^5 K(u * V_{k,m}) or for extremal single-link tilt:
    # single-link density at beta_eff with 5 aligned staples (worst case!)
    # Wait: single link has 5 external plaquettes in 4D (6 total, 1 is the active plaquette)!
    K_vec = hk_kernel_vec(beta_eff, q2T[:, 0])  # K(g)
    pis = []
    for g0_idx, mult in h_dirs:
        # mult copies of K(u * g0^-1)
        u_rel = mul2T[:, inv2T[g0_idx]]
        pk = K_vec[u_rel] ** mult
        pk /= pk.sum()
        pis.append(pk)
    # Convolve pi3 * pi4 to get pi_Z(z) = sum_{u3} pi3(u3) pi4(u3^-1 z)
    piZ = np.zeros(n2T)
    for u3 in range(n2T):
        for u4 in range(n2T):
            piZ[mul2T[u3, u4]] += pis[2][u3] * pis[3][u4]
    # Joint P_mu(W1, W2) = sum_z K(z^-1 W2 W1) pi1(z^-1 W2) pi2(W1 z^-1) piZ(z)
    P_mu = np.zeros((n2T, n2T))
    P_pi = np.zeros((n2T, n2T))
    for w1 in range(n2T):
        for w2 in range(n2T):
            w21 = mul2T[w2, w1]
            # vectorize over z
            z_inv = inv2T
            u1_arr = mul2T[z_inv, w2]
            u2_arr = mul2T[w1, z_inv]
            plaq_arr = mul2T[z_inv, w21]
            w_pi = pis[0][u1_arr] * pis[1][u2_arr] * piZ
            P_pi[w1, w2] = w_pi.sum()
            P_mu[w1, w2] = (K_vec[plaq_arr] * w_pi).sum()
    P_mu /= P_mu.sum()
    P_pi /= P_pi.sum()

    def rho_of(P):
        p1 = P.sum(axis=1)
        p2 = P.sum(axis=0)
        M = P / np.sqrt(np.outer(p1, p2))
        return np.linalg.svd(M, compute_uv=False)[1]

    # Also compute rho_c = rho_mu(U1, W_{-1})
    P_c = np.zeros((n2T, n2T))
    for u1 in range(n2T):
        for w1 in range(n2T):
            # P_pi(w1) = (pi2 * piZ)(w1)
            pass
    piW1 = np.zeros(n2T)
    for u2 in range(n2T):
        for z in range(n2T):
            piW1[mul2T[u2, z]] += pis[1][u2] * piZ[z]
    for u1 in range(n2T):
        for w1 in range(n2T):
            P_c[u1, w1] = K_vec[mul2T[u1, w1]] * pis[0][u1] * piW1[w1]
    P_c /= P_c.sum()
    return rho_of(P_mu), rho_of(P_pi), rho_of(P_c)

print("\n=== Part B: 2T Vol I Heat-Kernel Exact eta_3 = rho_mu(W_{-1}, W_{-2}) ===")
for beff in [0.56, 0.60, 0.64, 0.68, 0.72, 0.76, 0.80]:
    guard()
    # Worst case: all 5 staples aligned to id (0), vs 0 staples (free)
    e3_al, epi_al, rc_al = compute_2T_eta3(beff, [(0, 5), (0, 5), (0, 5), (0, 5)])
    e3_fr, epi_fr, rc_fr = compute_2T_eta3(beff, [(0, 0), (0, 0), (0, 0), (0, 0)])
    # Also mixed: u1,u2 free, u3,u4 aligned (concentrates Z!)
    e3_mz, epi_mz, rc_mz = compute_2T_eta3(beff, [(0, 0), (0, 0), (0, 5), (0, 5)])
    # Mixed: u1,u2 aligned, u3,u4 free (spreads Z!)
    e3_m12, epi_m12, rc_m12 = compute_2T_eta3(beff, [(0, 5), (0, 5), (0, 0), (0, 0)])
    print(f"beff={beff:.2f} | aligned: eta3={e3_al:.4f}(pi:{epi_al:.4f}) rc={rc_al:.4f} | "
          f"free: eta3={e3_fr:.4f}(pi:{epi_fr:.4f}) | "
          f"Z-al: eta3={e3_mz:.4f} | U12-al: eta3={e3_m12:.4f}(pi:{epi_m12:.4f})")
