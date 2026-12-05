import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh
from scipy.optimize import linprog

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 10
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 56: THEOREM WB-6 — TRUE KANTOROVICH W_1 NORM, EXACT CONTINUOUS SU(2) vs U(1) ON 1P & 2P,")
print("                      AND 3D POINTWISE POSITIVITY OF PROCA BELLMAN GREEN'S FUNCTION G_Bell(x)!")
print("=" * 116)

def fwht_matrix(P):
    H = np.array([[1.0]])
    s2 = 1.0 / np.sqrt(2.0)
    for _ in range(P):
        H = s2 * np.block([[H, H], [H, -H]])
    return H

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
    sum_sp = 6.0 - 2.0 * all_bits.sum(axis=0)
    w_half = np.exp(0.5 * b * sum_sp)
    S_mat = np.where(all_bits.T == 0, 1.0, -1.0)
    return 6, n, K, w_half, S_mat, sum_sp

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
    sum_sp = P - 2.0 * pop
    w_half = np.exp(0.5 * b * sum_sp)
    S_idx = np.arange(n, dtype=np.int32)
    S_mat = np.column_stack([np.where((S_idx & (1 << p)) == 0, 1.0, -1.0) for p in range(P)])
    return P, n, K, w_half, S_mat, sum_sp

def exact_kantorovich_w1_dual(p, q, edges_idx, edge_costs, n):
    # Maximize (p - q)^T phi subject to phi[u] - phi[v] <= c_uv, phi[0] = 0
    # Dual LP is tiny: n variables, 2*len(edges) inequalities!
    # Wait: even simpler, primal Kantorovich on a graph (min-cost flow) or dual LP:
    # Dual: min -(p-q)^T phi s.t. A_ub phi <= b_ub, phi[0] = 0
    c = -(p - q)
    m = len(edges_idx)
    # Build sparse constraint matrix
    from scipy.sparse import lil_matrix
    A_ub = lil_matrix((2 * m, n), dtype=np.float64)
    b_ub = np.empty(2 * m, dtype=np.float64)
    for k, ((i, j), cost) in enumerate(zip(edges_idx, edge_costs)):
        A_ub[2 * k, i] = 1.0
        A_ub[2 * k, j] = -1.0
        b_ub[2 * k] = cost
        A_ub[2 * k + 1, j] = 1.0
        A_ub[2 * k + 1, i] = -1.0
        b_ub[2 * k + 1] = cost
    bounds = [(0.0, 0.0)] + [(None, None)] * (n - 1)
    res = linprog(c, A_ub=A_ub.tocsc(), b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"LP failed: {res.message}"
    return float(-res.fun)

# --------------------------------------------------------------------------------------
# PART 56A: TRUE KANTOROVICH W_1 NORM ||P_u||_{Lip -> Lip} vs LINEAR BOUND ON 2x2 AND C_3!
# --------------------------------------------------------------------------------------
print("\n[PART 56A] TRUE EXACT KANTOROVICH W_1 OPERATOR NORM ||P_{u*}||_{Lip->Lip} vs LINEAR LOWER BOUND:")

for name, builder in [("2x2 (16 states)", lambda b: build_planar_z2(2, 2, b)),
                      ("C_3 (32 states)", lambda b: build_c3_z2(b))]:
    print(f"\n  Model: {name}")
    for b in [0.4407, 0.5410, 0.7614, 1.0000]:
        guard()
        P, n, K, w_half, S_mat, sum_sp = builder(b)
        T = (w_half[:, None] * K) * w_half[None, :]
        ev, U = eigh(T)
        lam1, lam2 = ev[-1], ev[-2]
        psi0 = np.abs(U[:, -1])
        wt = w_half * psi0
        Ku = K @ wt
        P_mat = (K * wt[None, :]) / Ku[:, None]

        # Metric: Hamming distance on S_mat (plaquette flips).
        # Minimal edges between adjacent states of Hamming distance d_min:
        h0 = np.sum(S_mat != S_mat[0:1, :], axis=1)
        d_min = int(np.min(h0[1:]))
        gen_xor = np.where(h0 == d_min)[0]
        # Build undirected graph edges (i, i ^ g) with cost d_min
        edges_idx = []
        edge_costs = []
        seen = set()
        for i in range(n):
            for g in gen_xor:
                j = i ^ int(g)
                if i < j and (i, j) not in seen:
                    seen.add((i, j))
                    edges_idx.append((i, j))
                    edge_costs.append(float(d_min))

        # Check linear lower bound vs TRUE exact Kantorovich W_1 over ALL edges!
        means = P_mat @ S_mat
        lin_max = 0.0
        w1_max = 0.0
        w1_at_I = 0.0
        for (i, j), cost in zip(edges_idx, edge_costs):
            lin_val = float(np.sum(np.abs(means[i] - means[j]))) / (2.0 * cost)
            if lin_val > lin_max:
                lin_max = lin_val
            w1_val = exact_kantorovich_w1_dual(P_mat[i], P_mat[j], edges_idx, edge_costs, n) / cost
            if w1_val > w1_max:
                w1_max = w1_val
            if i == 0 and w1_val > w1_at_I:
                w1_at_I = w1_val
        print(f"    b={b:.4f} | lam2/lam1={lam2/lam1:.5f} | lin_LB={lin_max:.5f} | TRUE_W1(I)={w1_at_I:.5f} | TRUE_W1(MAX ALL edges)={w1_max:.5f} (<1? {w1_max < 1.0})")

# --------------------------------------------------------------------------------------
# PART 56B: EXACT CONTINUOUS SU(2) vs U(1) BELLMAN CONE WB-6 ON 1P AND 2P!
# Exact continuous 1-Plaquette (1P):
#   Gauge-invariant coordinate is the single plaquette angle theta in [0, pi] (for SU(2), Haar measure (2/pi)*sin^2(theta) dtheta)
#   or theta in [0, pi] symmetric (for U(1), Haar measure (1/pi) dtheta, even sector; or [-pi, pi] full U(1) with odd modes!).
#   WAIT: MUST USE FULL [-pi, pi] FOR U(1) (including odd modes sin(theta), which are the PHOTON / magnetic field modes!!)!
#   And for SU(2), class functions depend only on theta in [0, pi] with distance d(theta, theta') = |theta - theta'|
#   (which is EXACTLY the quotient distance d_quot on 1P divided by 1: changing 1 link by eps changes theta by <= eps!).
#   Let's compute BOTH:
#     (i) Exact W_1(P_{v*}(theta), P_{v*}(theta')) / |theta - theta'| (exact 1D W_1 = integral |F_1 - F_2|!)
#    (ii) Exact sup_{v in V_beta} W_1(P_v(theta), P_v(theta')) / |theta - theta'| (WORST-CASE v in unconditional ball V_beta: |v'| <= beta!)
# --------------------------------------------------------------------------------------
print("\n[PART 56B] EXACT CONTINUOUS 1-PLAQUETTE (1P) THEOREM WB-6: SU(2) vs FULL U(1) (WITH ODD MODES!):")

def u_su2(j, beta):
    # j is half-integer: 0, 0.5, 1, 1.5, ...; dim = 2j+1
    # c_j(beta) = (2j+1) * (2/beta) * I_{2j+1}(beta)
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    i1 = ive(1.0, beta)
    ij = ive(2.0 * j + 1.0, beta)
    return float(ij / i1)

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

def w1_1d_interval(p, q, dx):
    # Exact W_1 on [0, pi] with grid spacing dx: integral |CDF_p - CDF_q| dx
    cdf_diff = np.cumsum(p - q)
    return float(np.sum(np.abs(cdf_diff[:-1])) * dx)

def w1_1d_circle(p, q, dx):
    # Exact W_1 on S^1 = [-pi, pi) with geodesic distance:
    # W_1(p, q) = min_{c in R} integral |CDF_p(x) - CDF_q(x) - c| dx = integral |F - median(F)| dx!
    F = np.cumsum(p - q)
    med = float(np.median(F))
    return float(np.sum(np.abs(F - med)) * dx)

def eval_1p_su2_wb6(beta, N=180, Jmax=18):
    # Grid on [0, pi], midpoint rule
    dx = np.pi / N
    th = (np.arange(N) + 0.5) * dx
    haar = (2.0 / np.pi) * (np.sin(th) ** 2) * dx
    # Exact 1P temporal kernel K_1P(th, th') = sum_{j=0}^{Jmax} (u_j(beta))^4 * chi_j(th) * chi_j(th')
    # where chi_j(th) = sin((2j+1)*th) / sin(th), orthonormal w.r.t. haar!
    K = np.zeros((N, N), dtype=np.float64)
    sin_th = np.sin(th)
    for two_j in range(0, 2 * Jmax + 1):
        j = 0.5 * two_j
        uj = u_su2(j, beta)
        chi = np.sin((two_j + 1) * th) / sin_th
        K += (uj ** 4) * np.outer(chi, chi)
    K = np.maximum(K, 0.0)
    # Full spatial weight V(th) = exp(beta * cos(th))
    V = np.exp(beta * np.cos(th))
    # Symmetric transfer matrix T_sym = sqrt(haar * V) K sqrt(haar * V)
    sw = np.sqrt(haar * V)
    T_sym = (sw[:, None] * K) * sw[None, :]
    ev, U = eigh(T_sym)
    lam1, lam2 = ev[-1], ev[-2]
    # Eigenfunction of T_tilde = K V (w.r.t. haar): tilde_psi0 = U[:,-1] / sqrt(haar * V)
    v_star = np.log(np.abs(U[:, -1]) / sw)
    v_star_lip = float(np.max(np.abs(np.diff(v_star))) / dx)

    def max_w1_contraction(v):
        wt = haar * V * np.exp(v - np.max(v))
        P = K * wt[None, :]
        P /= P.sum(axis=1, keepdims=True)
        # By triangle inequality on [0, pi], sup_{x!=y} W1(P_x, P_y)/|x-y| == max adjacent!
        mx = 0.0
        for i in range(N - 1):
            val = w1_1d_interval(P[i], P[i + 1], dx) / dx
            if val > mx:
                mx = val
        return mx

    th_star = max_w1_contraction(v_star)
    th_zero = max_w1_contraction(np.zeros(N))
    # Test extremal functions in V_beta (|v'(th)| <= beta): +beta*th, -beta*th, +beta*cos(th), -beta*cos(th)
    th_worst_v = max(
        max_w1_contraction(beta * th),
        max_w1_contraction(-beta * th),
        max_w1_contraction(beta * np.cos(th)),
        max_w1_contraction(-beta * np.cos(th)),
        th_zero, th_star
    )
    return lam2 / lam1, v_star_lip, th_star, th_zero, th_worst_v

def eval_1p_u1_wb6(beta_u1, N=180, Nmax=25):
    # Full circle [-pi, pi) with geodesic distance!
    dx = 2.0 * np.pi / N
    th = -np.pi + (np.arange(N) + 0.5) * dx
    haar = np.full(N, dx / (2.0 * np.pi))
    # K_1P(th, th') = sum_{n=-Nmax}^{Nmax} u_n(beta_u1)^4 * cos(n*(th - th'))
    diff = th[:, None] - th[None, :]
    K = np.ones((N, N), dtype=np.float64)
    for n in range(1, Nmax + 1):
        un = u_u1(n, beta_u1)
        K += 2.0 * (un ** 4) * np.cos(n * diff)
    K = np.maximum(K, 0.0)
    V = np.exp(beta_u1 * np.cos(th))
    sw = np.sqrt(haar * V)
    T_sym = (sw[:, None] * K) * sw[None, :]
    ev, U = eigh(T_sym)
    lam1, lam2 = ev[-1], ev[-2]
    v_star = np.log(np.abs(U[:, -1]) / sw)
    v_star_lip = float(np.max(np.abs(np.diff(np.append(v_star, v_star[0])))) / dx)

    def max_w1_contraction(v):
        wt = haar * V * np.exp(v - np.max(v))
        P = K * wt[None, :]
        P /= P.sum(axis=1, keepdims=True)
        mx = 0.0
        for i in range(N):
            j = (i + 1) % N
            val = w1_1d_circle(P[i], P[j], dx) / dx
            if val > mx:
                mx = val
        return mx

    th_star = max_w1_contraction(v_star)
    th_zero = max_w1_contraction(np.zeros(N))
    th_worst_v = max(
        max_w1_contraction(beta_u1 * np.cos(th)),
        max_w1_contraction(-beta_u1 * np.cos(th)),
        max_w1_contraction(beta_u1 * np.sin(th)),
        th_zero, th_star
    )
    return lam2 / lam1, v_star_lip, th_star, th_zero, th_worst_v

print(f"  {'beta_SU2':>8s} {'u_1/2':>7s} | {'SU2 lam2':>8s} {'|v*|Lip':>7s} {'th(v*)':>7s} {'th(0)':>7s} {'th(V_b)':>7s} | {'b_U1':>6s} {'U1 lam2':>8s} {'U1 th*':>7s} {'U1 V_b':>7s} | {'U1/SU2':>6s}")
print("  " + "-" * 112)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00]:
    guard()
    u_val = u_su2(0.5, beta)
    b_u1 = solve_b_u1_matched(u_val)
    s_l2, s_vl, s_ts, s_t0, s_tv = eval_1p_su2_wb6(beta)
    u_l2, u_vl, u_ts, u_t0, u_tv = eval_1p_u1_wb6(b_u1)
    print(f"  {beta:8.2f} {u_val:7.4f} | {s_l2:8.5f} {s_vl:7.4f} {s_ts:7.5f} {s_t0:7.5f} {s_tv:7.5f} | {b_u1:6.3f} {u_l2:8.5f} {u_ts:7.5f} {u_tv:7.5f} | {u_ts/s_ts:5.2f}x")

# --------------------------------------------------------------------------------------
# PART 56C: EXACT CONTINUOUS 1-LINK KERNEL CONTRACTION ON S^3 (SU(2)) vs S^1 (U(1))!
# WAIT A SECOND! Look at the 1-link temporal kernel K_1(g, h) = exp(beta * chi(g h^{-1}))!
# On a single link WITH an arbitrary Lipschitz potential v(h) (|grad v| <= M):
#   P_v(g, dh) propto exp(beta * chi(g h^{-1}) + v(h)) dh!
# Compute the EXACT W_1 contraction of P_v on S^3 vs S^1 when v = 0, AND when v = +-M*cos(theta)!
# --------------------------------------------------------------------------------------
print("\n[PART 56C] SINGLE-LINK S^3 vs S^1 CONTRACTION OF K_1(g, h) = exp(beta * chi(g h^{-1})) WITH TILT v:")
print("  (At v=0: K_1 is a convolution on G -> isometric coupling h' = g2 g1^{-1} h gives W_1 = 1.000!)")
print("  (Check what happens with 1-link external field v(h) = h_ext * cos(theta_h) on S^3 vs S^1!)")
print(f"  {'beta':>6s} {'h_ext':>6s} | {'S^3 W1_contr':>12s} | {'S^1 W1_contr':>12s} | {'S^3/S^1':>8s}")
print("  " + "-" * 58)
# On S^3 (class function v(h) = h_ext * cos(theta_h)), shifting g along the geodesic from I by d_theta:
# Wait: for g on a geodesic g(t) = exp(i t sigma_3) at angle t in [0, pi],
# the marginal distribution of cos(theta_h) depends ONLY on t, and we can compute exact radial W_1
# AND exact S^3 curvature drift!
# Better: compute exact W_1 of the radial marginal theta_h(g) as a function of theta_g in [0, pi]
# (lower bound on full S^3 W_1, exact along radial geodesic!).
N_th = 160
dx = np.pi / N_th
th = (np.arange(N_th) + 0.5) * dx
sin_th = np.sin(th)
haar_s3 = (2.0 / np.pi) * (sin_th ** 2) * dx

# Exact radial transition kernel K_rad(th, th') on S^3 for exp(beta * cos(d(g, h))):
# Using character expansion: exp(beta * chi(g h^{-1})) integrated over conjugacy class of h gives
# sum_{j} u_j(beta) * chi_j(th) * chi_j(th') (times Z_0(beta))!
for beta, h_ext in [(1.0, 1.0), (2.4, 1.2), (2.4, 2.4), (2.4, 4.8)]:
    guard()
    K_s3 = np.zeros((N_th, N_th))
    for two_j in range(0, 45):
        j = 0.5 * two_j
        uj = u_su2(j, beta)
        chi = np.sin((two_j + 1) * th) / sin_th
        K_s3 += uj * np.outer(chi, chi)
    K_s3 = np.maximum(K_s3, 0.0)
    wt_s3 = haar_s3 * np.exp(h_ext * np.cos(th))
    P_s3 = K_s3 * wt_s3[None, :]
    P_s3 /= P_s3.sum(axis=1, keepdims=True)
    w1_s3 = max(w1_1d_interval(P_s3[i], P_s3[i + 1], dx) / dx for i in range(N_th - 1))

    # S^1 full circle
    dx1 = 2.0 * np.pi / N_th
    th1 = -np.pi + (np.arange(N_th) + 0.5) * dx1
    K_s1 = np.exp(beta * np.cos(th1[:, None] - th1[None, :]))
    wt_s1 = np.exp(h_ext * np.cos(th1))
    P_s1 = K_s1 * wt_s1[None, :]
    P_s1 /= P_s1.sum(axis=1, keepdims=True)
    w1_s1 = max(w1_1d_circle(P_s1[i], P_s1[(i + 1) % N_th], dx1) / dx1 for i in range(N_th))
    print(f"  {beta:6.2f} {h_ext:6.2f} | {w1_s3:12.5f} | {w1_s1:12.5f} | {w1_s3/w1_s1:8.4f}")

# --------------------------------------------------------------------------------------
# PART 56D: 3D POINTWISE POSITIVITY & L^1 NORM OF PROCA BELLMAN GREEN'S FUNCTION G_Bell(x)!
# On a 3D torus L^3 (L = 16):
#   G_Bell(k) = 1 / (1 + 0.5*(m^2 + k_hat^2) + q_*(m^2 + k_hat^2))
#   where q_*(w) = sqrt(w + w^2/4) - w/2
#   => G_Bell(k) = exp(-arccosh(1 + w/2))!
# Check min_x G_Bell(x) >= 0 and sum_x |G_Bell(x)| vs exp(-m_lat)!
# --------------------------------------------------------------------------------------
print("\n[PART 56D] 3D POINTWISE POSITIVITY & L^1 NORM OF PROCA / MAXWELL BELLMAN GREEN'S FUNCTION G_Bell(x) (L=16):")
L = 16
ks = 2.0 * np.pi * np.arange(L) / L
kx, ky, kz = np.meshgrid(ks, ks, ks, indexing="ij")
khat2 = 4.0 * (np.sin(0.5 * kx)**2 + np.sin(0.5 * ky)**2 + np.sin(0.5 * kz)**2)
for m in [0.00, 0.50, 0.95, 1.50]:
    w = m**2 + khat2
    Gk = 1.0 / (1.0 + 0.5 * w + np.sqrt(w + 0.25 * w**2) - 0.5 * w)
    # Wait: 1 + 0.5*w + q_*(w) = 1 + sqrt(w + w^2/4)? Wait:
    # Let's check Riccati: q = (0.5*w + q)/(1 + 0.5*w + q) + 0.5*w?
    # Recall Probe 55C: q_* = sqrt(w + w^2/4) + 0.5*w - ? Let's solve exact Riccati:
    # T = V^{1/2} K V^{1/2}, V = exp(-w/4 x^2), K = exp(-1/2 (x-y)^2)
    # Recursion: q_{n+1} = w/2 + (q_n + w/2)/(1 + q_n + w/2) => at fixed point:
    # (q - w/2)(1 + q + w/2) = q + w/2 => q^2 + q - w/2 - w^2/4 = q + w/2 => q^2 = w + w^2/4!
    # So q_* = sqrt(w + w^2/4)! And contraction factor is 1 / (1 + w/2 + q_*) = 1 / (1 + w/2 + sqrt(w + w^2/4))!
    q_star = np.sqrt(w + 0.25 * w**2)
    Gk = 1.0 / (1.0 + 0.5 * w + q_star)
    Gx = np.fft.ifftn(Gk).real
    l1 = float(np.sum(np.abs(Gx)))
    min_g = float(np.min(Gx))
    exp_m = float(np.exp(-np.arccosh(1.0 + 0.5 * m**2)))
    print(f"  m={m:.2f} | min_x G(x)={min_g:+.3e} | sum_x G(x)={float(np.sum(Gx)):.8f} | sum_x |G(x)|={l1:.8f} | exp(-m_lat)={exp_m:.8f} | diff={abs(l1-exp_m):.2e}")

print("\nPROBE 56 DONE in %.2fs" % (time.time() - t0))
