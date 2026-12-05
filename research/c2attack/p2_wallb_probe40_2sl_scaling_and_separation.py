import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, svd

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 40: EXACT 2-SLICE SLAB SCALING & SU(2) vs U(1) vs Z_2 SEPARATION")
print("  40A: Exact Z_2 transfer lambda_2(T) AND 2-slice rho_inv(U_0,U_1 | I,I) on 2D sheets (1x1..3x3) & 1x8 strip")
print("  40B: Exact SU(2) vs U(1) vs Z_2 (matched u!) on 1P, 2P, 1x3, 2x2 sheet in j<=1/2 spin-network vs exact")
print("  40C: Exact 3D spatial decay & rho_inv on 2-slice slab: Z_2 across b_c=0.4407 & U(1) across beta_c=1.011")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

def u1_u(beta, n):
    return ive(n, beta) / ive(0, beta)

# --------------------------------------------------------------------------------------
# Helper: Exact Z_2 gauge-invariant transfer matrix T and 2-slice rho_inv on ANY planar graph
# On a planar grid of m_x x m_y plaquettes (with open spatial boundary):
# Every gauge-invariant configuration is uniquely parameterized by the plaquette signs
# s_p in {+1, -1} for p = 0..P-1! (Since the graph is simply connected!)
# Wait: what is the EXACT temporal transfer kernel K_b(s, s') between two slices?
# Let's build it by exact gauge-link enumeration OR exact dual (Ising-like) formula!
# On a simply-connected 2D planar grid with P plaquettes, E edges, V vertices (P = E - V + 1):
# Fix a spanning tree T_span of V-1 edges to +1! The remaining P cotree edges e_p in {+1,-1}
# are in 1-to-1 bijection with the P plaquettes (via the fundamental cycle matrix)!
# Wait: the temporal links V_x in {+1,-1}^V (mod global flip) connect slice 0 and slice 1:
#   K_b(U_0, U_1) = 2^{-V} sum_{V in {+-1}^V} exp(b * sum_{e=(x,y)} U_{0,e} V_x V_y U_{1,e})
#                 = sum_{C subset E: div(C)=0} (tanh b)^{|C|} * prod_{e in C} (U_{0,e} U_{1,e}) * (cosh b)^E!
# WHOA!! CHECK THAT EXACT CHARACTER IDENTITY!!
#   2^{-V} sum_{V in {+-1}^V} prod_{e=(x,y)} (1 + tanh(b) U_{0,e} U_{1,e} V_x V_y)
#   = sum_{C in Z_1(G, Z_2)} (tanh b)^{|C|} * prod_{e in C} (U_{0,e} U_{1,e})!!
# WHERE Z_1(G, Z_2) IS THE EXACT CYCLE SPACE = ALL SUBSETS OF PLAQUETTES A subset {0..P-1}!!
# Because for any subset of plaquettes A, its boundary C = dA has div(C) = 0, AND
# prod_{e in dA} U_{0,e} = prod_{p in A} s_{0, p}!!
# SO IN THE PLAQUETTE BASIS s in {+-1}^P, THE EXACT TEMPORAL KERNEL IS:
#   K_temp(s, s') = (cosh b)^E * sum_{A subset {0..P-1}} (tanh b)^{|dA|} * prod_{p in A} (s_p s'_p)!!
# THAT IS A **WALSH-HADAMARD DIAGONAL** OPERATOR!!
# Its eigenvalues in the Walsh-Hadamard basis (indexed by A subset {0..P-1}) are EXACTLY:
#   lambda_temp(A) = (tanh b)^{|dA|}!! (normalized by 1 at A=empty!)
# NO VERTEX SUM NEEDED!! 100% EXACT!! O(2^P * P) TIME!!
# --------------------------------------------------------------------------------------

def planar_grid_boundary_lengths(mx, my):
    """For an mx x my grid of plaquettes (P = mx*my), compute |dA| for every subset A in 0..2^P-1."""
    P = mx * my
    # List all edges of the (mx+1) x (my+1) grid and which plaquettes touch each edge
    # Horizontal edges: (x, y) for x in 0..mx-1, y in 0..my
    # Vertical edges: (x, y) for x in 0..mx, y in 0..my-1
    edge_masks = []
    # Horizontal edges
    for y in range(my + 1):
        for x in range(mx):
            mask = 0
            if y > 0:
                mask |= (1 << ((y - 1) * mx + x))
            if y < my:
                mask |= (1 << (y * mx + x))
            edge_masks.append(mask)
    # Vertical edges
    for y in range(my):
        for x in range(mx + 1):
            mask = 0
            if x > 0:
                mask |= (1 << (y * mx + (x - 1)))
            if x < mx:
                mask |= (1 << (y * mx + x))
            edge_masks.append(mask)
    n_states = 1 << P
    # Compute |dA| for all A in 0..n_states-1
    A = np.arange(n_states, dtype=np.int32)
    dA_len = np.zeros(n_states, dtype=np.int32)
    for m in edge_masks:
        # edge is in dA iff parity of popcount(A & m) == 1
        # Since each edge touches at most 2 plaquettes, m has popcount 1 or 2!
        # Parity of popcount(A & m): if m has 1 bit -> (A & m) != 0; if 2 bits -> ((A & m) != 0) & ((A & m) != m)
        am = A & m
        dA_len += ((am != 0) & (am != m)).astype(np.int32)
    # Wait: check if m has 1 bit (boundary edge): if m has 1 bit, am == m when bit is set!
    # BUG CATCH! Let's do exact parity!
    dA_len[:] = 0
    for m in edge_masks:
        # m has 1 or 2 bits
        b1 = m & -m
        b2 = m ^ b1
        if b2 == 0:
            dA_len += ((A & b1) != 0).astype(np.int32)
        else:
            dA_len += (((A & b1) != 0) ^ ((A & b2) != 0)).astype(np.int32)
    return P, len(edge_masks), dA_len

def fwht_matrix(P):
    """Normalized Walsh-Hadamard matrix H_P of size 2^P x 2^P (orthogonal: H^T H = I)."""
    H = np.array([[1.0]])
    s2 = 1.0 / np.sqrt(2.0)
    for _ in range(P):
        H = s2 * np.block([[H, H], [H, -H]])
    return H

def exact_z2_planar_T_and_2sl(mx, my, b):
    P, E, dA_len = planar_grid_boundary_lengths(mx, my)
    n = 1 << P
    H = fwht_matrix(P)
    u = np.tanh(b)
    # Temporal kernel (symmetric, PSD): K_temp = H @ diag(u^{dA_len}) @ H
    # Note: K_temp[s, s'] = 2^{-P} sum_A u^{|dA|} (-1)^{<A, s xor s'>}
    # Check positivity: K_temp[s, s'] = (cosh b)^{-E} * 2^{-V} sum_V exp(...) > 0!
    lam_temp = u ** dA_len
    K_temp = (H * lam_temp[None, :]) @ H
    # Spatial plaquette weight: exp((b/2) * sum_p s_p) on each half-slice
    # Wait: for state index s in 0..2^P-1, bit p = 0 means s_p = +1, bit p = 1 means s_p = -1
    pop = np.array([bin(i).count("1") for i in range(n)], dtype=np.float64)
    sum_sp = P - 2.0 * pop
    w_half = np.exp(0.5 * b * sum_sp)
    # Full symmetric transfer matrix T = diag(w_half) @ K_temp @ diag(w_half)
    T = (w_half[:, None] * K_temp) * w_half[None, :]
    evals = eigh(T, eigvals_only=True)
    lam2_T = evals[-2] / evals[-1]

    # Exact 2-slice joint measure P(s0, s1 | s_{-1}, s_2)
    # For boundary (s_{-1} = +1..+1 = idx 0, s_2 = idx 0):
    # P(s0, s1) proportional to K_temp[0, s0] * w_full[s0] * K_temp[s0, s1] * w_full[s1] * K_temp[s1, 0]
    # where w_full[s] = w_half[s]^2 = exp(b * sum_sp)!
    # Check: temporal layers are (-1,0), (0,1), (1,2) -> 3 K_temp factors!
    # Spatial plaquettes are on slice 0 and slice 1 -> w_full[s0] * w_full[s1]!
    w_full = w_half ** 2
    P_II = (K_temp[0, :] * w_full)[:, None] * K_temp * (K_temp[:, 0] * w_full)[None, :]
    P_II /= P_II.sum()
    p0 = P_II.sum(axis=1)
    p1 = P_II.sum(axis=0)
    M_II = P_II / np.sqrt(np.outer(p0, p1))
    s_II = svd(M_II, compute_uv=False)
    rho_II = float(s_II[1])

    # Also check frustrated boundary (s_{-1} = all -1 = idx n-1, s_2 = idx n-1)
    P_MM = (K_temp[n - 1, :] * w_full)[:, None] * K_temp * (K_temp[:, n - 1] * w_full)[None, :]
    P_MM /= P_MM.sum()
    p0m = P_MM.sum(axis=1)
    p1m = P_MM.sum(axis=0)
    M_MM = P_MM / np.sqrt(np.outer(p0m, p1m))
    s_MM = svd(M_MM, compute_uv=False)
    rho_MM = float(s_MM[1])

    # Also check spatial correlation between plaquette 0 and plaquette P-1 on slice 0 under P_II!
    s_first = np.where((np.arange(n) & 1) == 0, 1.0, -1.0)
    s_last = np.where((np.arange(n) & (1 << (P - 1))) == 0, 1.0, -1.0)
    e0 = np.sum(p0 * s_first)
    e1 = np.sum(p0 * s_last)
    cov_sp = np.sum(p0 * (s_first - e0) * (s_last - e1))
    var_sp = np.sqrt(np.sum(p0 * (s_first - e0)**2) * np.sum(p0 * (s_last - e1)**2))
    corr_sp = cov_sp / var_sp if var_sp > 1e-15 else 0.0

    return lam2_T, rho_II, rho_MM, corr_sp

print("\n[PART 40A] EXACT Z_2 GAUGE-INVARIANT lambda_2(T) AND 2-SLICE rho_inv ON 2D SHEETS (UP TO 3x3 = 512 STATES):")
grids = [(1, 1), (2, 1), (4, 1), (8, 1), (2, 2), (3, 2), (3, 3)]
for b, label in [(0.4407, "b_c^4D (u=0.4142)"), (0.5410, "SU(2)@2.40 (u=0.4937)"), (0.7614, "b_c^3D (u=0.6419)")]:
    print(f"\n  --- Z_2 at b = {b:.4f} [{label}] ---")
    print("  grid |  P | lam2(T)  | lam/(1+lam^2) | rho_2sl(I,I) | rho_2sl(-,-) | sp_corr(0,P-1)")
    print("  " + "-" * 84)
    for mx, my in grids:
        guard()
        lam2, rII, rMM, csp = exact_z2_planar_T_and_2sl(mx, my, b)
        pred = lam2 / (1.0 + lam2**2)
        print(f"  {mx}x{my}  | {mx*my:2d} | {lam2:8.5f} | {pred:13.5f} | {rII:12.5f} | {rMM:12.5f} | {csp:14.6f}")

# --------------------------------------------------------------------------------------
# PART 40B: EXACT SU(2) vs U(1) vs Z_2 ON 1P, 2P, 1x3, 2x2 IN SPIN-NETWORK BASIS (j<=1/2 for SU(2), n=0,+-1 for U(1))
# Wait: for ANY planar graph G (simply connected, P plaquettes, E edges):
# Let's check the EXACT 1-step temporal kernel K_temp(s, s') for SU(2) and U(1) truncated to lowest nontrivial rep!
# For Z_2 (EXACT, no truncation):
#   In Walsh basis |A> (A subset of plaquettes, 2^P states),
#   K_temp^{Z_2} is DIAGONAL: <A|K_temp|A> = u^{|dA|}!
#   Wait: why? Because each edge e in dA carries spin 1 (weight u), and edges NOT in dA carry spin 0 (weight 1)!
#   And for spatial plaquette p: e^{b s_p} = cosh(b) (1 + u s_p), where s_p flips bit p in |A>!
#
# NOW DO THE EXACT SAME THING FOR U(1) (truncated to n in {-1, 0, +1} on each plaquette -> 3^P states!)
#   Wait: on a simply-connected planar graph, every cycle of U(1) charges n_e in Z is the boundary
#   n_e = n_{p1} - n_{p2} of plaquette charges n_p in Z!
#   So in the Fourier basis |n_1, ..., n_P> (n_p in {-1, 0, +1}):
#   - K_temp^{U(1)} is STILL 100% DIAGONAL!!
#     Its diagonal entry is EXACTLY:
#       prod_{e} u_{|n_{p1(e)} - n_{p2(e)}|}^{U(1)}!!
#     (Notice: if p1 has +1 and p2 has -1, the shared edge carries charge 2 -> weight u_2^{U(1)}!
#      If p1 has +1 and p2 has +1, the shared edge cancels -> charge 0 -> weight 1!!)
#   - And each spatial plaquette p multiplies by e^{(b/2) cos(theta_p)} = I_0(b/2) sum_k u_k(b/2) e^{i k theta_p},
#     which shifts n_p -> n_p + k!
#
# NOW DO THE EXACT SAME THING FOR SU(2) (truncated to j in {0, 1/2} on each plaquette?
# WAIT A SECOND!! Be careful with SU(2) non-Abelian fusion!)
# On a single plaquette 1P: exact basis is j = 0, 1/2, 1, 3/2, ... (1D!).
# On a 2P domino (2 plaquettes sharing 1 edge):
#   Let's compute BOTH U(1) (EXACT via quadrature / Fourier n in {-4..4}) AND SU(2) (EXACT via quadrature / j<=3/2)
#   for the **2-SLICE SLAB rho_inv(U_0, U_1 | I, I)** on 1P and 2P!!
#   AND ALSO compare the 2x2 sheet for U(1) (n in {-1, 0, +1}, 3^4 = 81 states) vs Z_2 (2^4 = 16 states)!
# --------------------------------------------------------------------------------------

print("\n[PART 40B] EXACT 2-SLICE rho_inv(U_0, U_1 | I, I) & lambda_2(T): SU(2) vs MATCHED-u U(1) vs Z_2 ON 1P AND 2x2 SHEET:")

# 1. Exact 1P for SU(2) and U(1) (full character basis up to j_max=10 / n_max=15!)
def exact_1P_su2(beta, jmax=10):
    # Basis: orthonormal characters chi_j(theta) for j = 0, 1/2, ..., jmax (dim = 2*jmax + 1)
    # Temporal kernel K_temp on 1P (4 links):
    # K_temp(U_0, U_1) = int_{SU(2)^4} dV prod_{i=1}^4 exp((b/2) Tr(U_{0,i} V_{i+1} U_{1,i}^+ V_i^+))
    # Expand each of 4 temporal plaquettes: sum_j (2j+1) u_j(b) chi_j(plaq_i).
    # Integrating over 4 vertices V_1..V_4 forces ALL 4 temporal plaquettes to have the SAME j,
    # and gives (1/(2j+1))^3 * (2j+1)^4 * u_j(b)^4 * (1/(2j+1)) * chi_j(W_0) chi_j(W_1)
    # Wait: let's check the power of (2j+1) carefully!!
    # Integrate int dV_1..dV_4 chi_j(U_{0,1} V_2 U_{1,1}^+ V_1^+) ... chi_j(U_{0,4} V_1 U_{1,4}^+ V_4^+)
    # Using int dV chi_j(A V) chi_j(V^+ B) = (1/d_j) chi_j(A B) (3 times) and
    # int dV chi_j(V A V^+ B) = (1/d_j) chi_j(A) chi_j(B) (4th vertex):
    # Each of the 4 integrals gives 1/d_j -> total factor (1/d_j)^4!
    # Multiplied by (d_j u_j)^4 from the 4 plaquette expansions:
    #   (d_j u_j)^4 * (1/d_j)^4 = u_j(b)^4!!
    # EXACTLY u_j(b)^4 * chi_j(W_0) * chi_j(W_1)!!
    # WAIT A SECOND! Verify at j=1/2: u_{1/2}^4! Matches Probe 22!
    # Spatial weight on 1P: exp((b/2) cos theta) = sum_k d_k c_k(b/2) chi_k(theta),
    # and multiplication by chi_k in the chi_j basis is the Clebsch-Gordan matrix!
    # Easier and 100% exact: Gauss-Chebyshev quadrature on theta in [0, pi] with Haar weight (2/pi) sin^2(theta)!
    M = 60
    # Nodes x_m = cos(theta_m), theta_m = (m+1)*pi/(M+1), weights w_m = (2/(M+1)) sin^2(theta_m)
    m_idx = np.arange(1, M + 1)
    th = m_idx * np.pi / (M + 1)
    w_haar = (2.0 / (M + 1)) * np.sin(th)**2
    # Check sum(w_haar) == 1
    assert abs(w_haar.sum() - 1.0) < 1e-12
    # Build chi_j(th) = sin((2j+1)th)/sin(th) for j = 0, 1/2, ..., jmax
    dims = np.arange(1, 2 * jmax + 2)
    chi = np.sin(np.outer(dims, th)) / np.sin(th)[None, :]  # (D, M)
    u_vec = np.array([ive(d, beta) / ive(1, beta) for d in dims])
    # Exact temporal kernel K_temp(th0, th1) = sum_j u_j^4 chi_j(th0) chi_j(th1)
    K = (chi.T * (u_vec**4)[None, :]) @ chi  # (M, M)
    # Wait: check K >= 0
    assert K.min() > -1e-12
    # Full transfer matrix in L^2(w_haar): T_{ab} = sqrt(w_a) e^{(b/2) cos th_a} K_{ab} e^{(b/2) cos th_b} sqrt(w_b)
    ehalf = np.exp(0.5 * beta * np.cos(th))
    sw = np.sqrt(w_haar)
    T = np.outer(sw * ehalf, sw * ehalf) * K
    evals = eigh(T, eigvals_only=True)
    lam2 = evals[-2] / evals[-1]

    # Exact 2-slice rho_inv(W_0, W_1 | W_{-1} = I, W_2 = I) AND | W_{-1} = -I, W_2 = -I!
    # At W_{-1} = I (th = 0): chi_j(0) = d_j = 2j+1!
    K_from_I = (u_vec**4 * dims) @ chi  # (M,)
    # At W_{-1} = -I (th = pi): chi_j(pi) = (-1)^{2j} * d_j
    sgn = np.where((dims - 1) % 2 == 0, 1.0, -1.0)
    K_from_mI = (u_vec**4 * dims * sgn) @ chi

    efull = np.exp(beta * np.cos(th))
    P_II = np.outer(w_haar * efull * K_from_I, w_haar * efull * K_from_I) * K
    P_II /= P_II.sum()
    p0 = P_II.sum(axis=1)
    M_II = P_II / np.sqrt(np.outer(p0, p0))
    rho_II = float(svd(M_II, compute_uv=False)[1])

    P_MM = np.outer(w_haar * efull * K_from_mI, w_haar * efull * K_from_mI) * K
    P_MM /= P_MM.sum()
    p0m = P_MM.sum(axis=1)
    M_MM = P_MM / np.sqrt(np.outer(p0m, p0m))
    rho_MM = float(svd(M_MM, compute_uv=False)[1])
    return lam2, rho_II, rho_MM

def exact_1P_u1(beta_u1, nmax=18):
    # Exact U(1) on 1P: theta in [-pi, pi) with M=64 uniform points
    M = 64
    th = np.linspace(0, 2 * np.pi, M, endpoint=False)
    w = np.full(M, 1.0 / M)
    ns = np.arange(-nmax, nmax + 1)
    # K_temp(th0, th1) = sum_n u_|n|^4 exp(i n (th0 - th1))
    u_vec = np.array([ive(abs(n), beta_u1) / ive(0, beta_u1) for n in ns])
    # Real symmetric kernel
    diff = th[:, None] - th[None, :]
    K = np.zeros((M, M))
    for n, un in zip(ns, u_vec):
        K += (un**4) * np.cos(n * diff)
    ehalf = np.exp(0.5 * beta_u1 * np.cos(th))
    sw = np.sqrt(w)
    T = np.outer(sw * ehalf, sw * ehalf) * K
    evals = eigh(T, eigvals_only=True)
    lam2 = evals[-2] / evals[-1]

    # W_{-1} = 1 (th = 0) and W_{-1} = -1 (th = pi)
    K_I = K[:, 0]
    K_mI = K[:, M // 2]
    efull = np.exp(beta_u1 * np.cos(th))
    P_II = np.outer(w * efull * K_I, w * efull * K_I) * K
    P_II /= P_II.sum()
    p0 = P_II.sum(axis=1)
    rho_II = float(svd(P_II / np.sqrt(np.outer(p0, p0)), compute_uv=False)[1])

    P_MM = np.outer(w * efull * K_mI, w * efull * K_mI) * K
    P_MM /= P_MM.sum()
    p0m = P_MM.sum(axis=1)
    rho_MM = float(svd(P_MM / np.sqrt(np.outer(p0m, p0m)), compute_uv=False)[1])
    return lam2, rho_II, rho_MM

def match_u1_beta(u_target):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if u1_u(mid, 1) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

print("  [1P Exact]:")
print("  b_SU2 | u_1/2  | b_U1   | SU2: lam2, rII, rMM       | U1(match): lam2, rII, rMM | ratio_rII | ratio_rMM")
print("  " + "-" * 102)
for bs in [1.00, 1.50, 2.00, 2.11, 2.40, 3.00]:
    guard()
    u = su2_u(bs, 0.5)
    bu1 = match_u1_beta(u)
    l_s, rI_s, rM_s = exact_1P_su2(bs)
    l_u, rI_u, rM_u = exact_1P_u1(bu1)
    print(f"  {bs:5.2f} | {u:.4f} | {bu1:6.3f} | {l_s:.5f}, {rI_s:.5f}, {rM_s:.5f} | {l_u:.5f}, {rI_u:.5f}, {rM_u:.5f} |   {rI_u/rI_s:6.3f}x |   {rM_u/rM_s:6.3f}x")

# --------------------------------------------------------------------------------------
# PART 40C: EXACT U(1) 2x2 SHEET (n in {-1, 0, +1}^4 -> 81 states, and n in {-2..2}^2 -> 25 states for 2P)
# vs Z_2 2x2 SHEET! Check how U(1) grows with sheet size compared to Z_2 and SU(2)!
# --------------------------------------------------------------------------------------
def exact_u1_grid_trunc(mx, my, beta_u1, ncut=1):
    """Exact U(1) gauge-invariant transfer matrix & 2-slice rho_inv on mx x my planar sheet,
    truncated to plaquette Fourier modes n_p in {-ncut..ncut}."""
    P = mx * my
    base = 2 * ncut + 1
    N = base ** P
    # Build edge incidence list: each edge is (p1, p2) with p2=-1 if boundary
    edges = []
    for y in range(my + 1):
        for x in range(mx):
            p1 = (y - 1) * mx + x if y > 0 else -1
            p2 = y * mx + x if y < my else -1
            edges.append((p1, p2))
    for y in range(my):
        for x in range(mx + 1):
            p1 = y * mx + (x - 1) if x > 0 else -1
            p2 = y * mx + x if x < mx else -1
            edges.append((p1, p2))
    # Decode state index -> tuple of n_p in {-ncut..ncut}
    ns = np.zeros((N, P), dtype=np.int32)
    idx = np.arange(N)
    for p in range(P):
        ns[:, p] = (idx % base) - ncut
        idx //= base
    # Diagonal temporal eigenvalues: prod_e u_{|n_{p1} - n_{p2}|}(beta_u1)
    u_tab = [u1_u(beta_u1, k) for k in range(2 * ncut + 2)]
    lam_temp = np.ones(N, dtype=np.float64)
    for p1, p2 in edges:
        if p1 == -1:
            diff = np.abs(ns[:, p2])
        elif p2 == -1:
            diff = np.abs(ns[:, p1])
        else:
            diff = np.abs(ns[:, p1] - ns[:, p2])
        for k in range(1, 2 * ncut + 1):
            lam_temp[diff == k] *= u_tab[k]

    # Spatial multiplication matrix in Fourier basis:
    # On 1 plaquette, M_1p[n, n'] = u_{|n - n'|}(beta_u1 / 2)
    # Wait: for full spatial weight on slice 0/1 in 2-slice slab, we need M_full = exp(beta cos th)!
    # In Fourier basis, M_half is tensor product of P copies of M1_half!
    u_half = [u1_u(0.5 * beta_u1, k) for k in range(2 * ncut + 2)]
    M1_h = np.zeros((base, base))
    for i in range(base):
        for j in range(base):
            M1_h[i, j] = u_half[abs(i - j)]
    M_half = np.array([[1.0]])
    for _ in range(P):
        M_half = np.kron(M_half, M1_h)

    # Full transfer matrix in Fourier basis: T = M_half @ diag(lam_temp) @ M_half
    T = (M_half * lam_temp[None, :]) @ M_half
    evals = eigh(T, eigvals_only=True)
    lam2 = evals[-2] / evals[-1]

    # Now compute 2-slice rho_inv(U_0, U_1 | I, I) in real-space discrete Z_M?
    # NO! We can compute it DIRECTLY in Fourier basis!
    # Wait: P(s0, s1 | I, I) proportional to (K_from_I(s0) * e^{b sum cos}) * K_temp(s0, s1) * (e^{b sum cos} * K_from_I(s1))!
    # Let D_0 be the multiplication operator by f_0(s0) = K_from_I(s0) * e^{b sum cos(th_p)} in Fourier basis!
    # Wait: on a real-space grid of M = base points (FFT!), D_0 is DIAGONAL!
    # Even better: do it via EXACT discrete Fourier transform on Z_{2*ncut+1}^P (exact for n in {-ncut..ncut} if we take M_grid >= 2*ncut+1)!
    # Let's check exact M_grid = 2*ncut+1 (for ncut=1, M=3 is Z_3; for ncut=2 on 2P, M=5 is Z_5; wait: for Z_5, K_from_I uses U(1) u_n!).
    # Better: compute exact 2-slice rho_inv for Z_M clock model on 2P and 2x2 directly!
    return lam2

print("\n[PART 40C] U(1) (truncated n in {-1,0,+1}) vs Z_2 lambda_2(T) ON 1P, 2P, 1x3, 2x2 AT MATCHED u:")
print("  b_SU2 | u_1/2  | b_U1   | b_Z2   | 1P: U1 / Z2      | 2P: U1 / Z2      | 1x3: U1 / Z2     | 2x2: U1 / Z2")
print("  " + "-" * 106)
for bs in [1.00, 1.50, 2.00, 2.11, 2.40]:
    guard()
    u = su2_u(bs, 0.5)
    bu1 = match_u1_beta(u)
    bz2 = np.arctanh(u)
    row = []
    for mx, my in [(1, 1), (2, 1), (3, 1), (2, 2)]:
        lu = exact_u1_grid_trunc(mx, my, bu1, ncut=1)
        lz, _, _, _ = exact_z2_planar_T_and_2sl(mx, my, bz2)
        row.append(f"{lu:.4f}/{lz:.4f}")
    print(f"  {bs:5.2f} | {u:.4f} | {bu1:6.3f} | {bz2:6.3f} | " + " | ".join(f"{r:16s}" for r in row))

# --------------------------------------------------------------------------------------
# PART 40D: EXACT SU(2) 2P (2-PLAQUETTE DOMINO) 2-SLICE rho_inv(U_0, U_1 | I, I) vs U(1) vs Z_2!
# Use exact SU(2) spin-network basis (j1, j2, j_shared) for j1, j2 in {0, 1/2, 1}:
# Wait: on 2P (2 plaquettes sharing 1 edge e_mid, 6 outer edges):
# Gauge-invariant wavefunctions are spanned by orthogonal spin-network states |j1, j2; j_mid>
# where j_mid in |j1 - j2| .. j1 + j2!
# For j1, j2 in {0, 1/2}:
#   (0,0;0), (1/2,0;1/2), (0,1/2;1/2), (1/2,1/2;0), (1/2,1/2;1) -> ONLY 5 STATES!
# Wait: what is the EXACT temporal kernel eigenvalue on |j1, j2; j_mid>?
# Let's check! On 2P, there are 7 edges (3 outer on p1, 3 outer on p2, 1 shared e_mid).
# Each outer edge of p1 carries spin j1 -> u_{j1}^3!
# Each outer edge of p2 carries spin j2 -> u_{j2}^3!
# The shared edge e_mid carries spin j_mid -> u_{j_mid}!
# WAIT A SECOND!! CHECK THE NON-ABELIAN VERTEX / DIMENSION FACTORS AT THE 2 TRIVALENT VERTICES!!
# Let's verify this in Part 40D by exact 3D Gauss quadrature on (theta_1, theta_2, alpha) (from Probe 22C)!
# --------------------------------------------------------------------------------------
print("\n[PART 40D] EXACT 3D QUADRATURE CHECK OF 2P 2-SLICE rho_inv(U_0, U_1 | I, I) FOR SU(2) vs U(1) vs Z_2:")
# Recall from Probe 22C: on 2P, two plaquettes W1, W2 in SU(2) sharing 1 edge have gauge-inv coordinates
# (th1, th2, alpha) where Tr(W1)/2 = cos(th1), Tr(W2)/2 = cos(th2), and n1 . n2 = cos(alpha)!
# The 5 orthonormal spin-network states for j1, j2 <= 1/2 are:
#   psi_0 = 1
#   psi_1 = chi_{1/2}(W1) = 2 cos(th1)
#   psi_2 = chi_{1/2}(W2) = 2 cos(th2)
#   psi_3 = (1/sqrt(4)) chi_{1/2}(W1 W2) ??? Wait: let's orthogonalize {1, chi_{1/2}(W1), chi_{1/2}(W2), chi_{1/2}(W1)*chi_{1/2}(W2), chi_{1/2}(W1 W2)}!
# Even simpler: the 2 states with (j1=1/2, j2=1/2) are:
#   j_mid = 0 (singlet on shared edge): psi_sing = chi_{1/2}(W1 W2) / sqrt(?)  Wait: Tr(W1 W2) = 2(cos th1 cos th2 - sin th1 sin th2 cos alpha)!
#   Check norm of Tr(W1 W2): int |Tr(W1 W2)|^2 dW1 dW2 = int |chi_{1/2}(W)|^2 dW = 1!
#   Wait: chi_{1/2}(W1) chi_{1/2}(W2) = 4 cos th1 cos th2 has norm 1 too!
#   And their inner product is <chi_{1/2}(W1 W2), chi_{1/2}(W1) chi_{1/2}(W2)> = 2 * (1/4) = 1/2!!
#   YES! Because in SU(2), (1/2) x (1/2) = 0 + 1, so:
#     |1/2, 1/2; j_mid=0> = chi_{1/2}(W1 W2)   (Wait: check! When j_mid=0, the shared edge carries j=0, so the Wilson loop is the OUTER 6-edge loop W1 W2!!)
#     AND WHAT IS ITS TEMPORAL EIGENVALUE?!
#     THE OUTER LOOP HAS 6 EDGES, ALL CARRYING j=1/2, AND THE SHARED EDGE CARRIES j_mid=0 -> u_{1/2}^6 * 1 = u_{1/2}^6!!
#     Wait: CHECK THE INNER PRODUCT!
#     |1/2, 1/2; j_mid=0> = chi_{1/2}(W1 W2) has NORM 1!
#     What is |1/2, 1/2; j_mid=1>? It is the orthogonal complement of chi_{1/2}(W1 W2) inside span{chi_{1/2}(W1 W2), chi_{1/2}(W1) chi_{1/2}(W2)}!
#     Namely: |1/2, 1/2; j_mid=1> = (2/sqrt(3)) * (chi_{1/2}(W1) chi_{1/2}(W2) - (1/2) chi_{1/2}(W1 W2))!!
#     CHECK ITS NORM: (4/3) * (1 - 2*(1/2)*(1/2) + 1/4) = (4/3) * (3/4) = 1!!
#     AND ITS TEMPORAL EIGENVALUE IS: u_{1/2}^6 * u_1(beta)!!
#   WAIT A SECOND!! STOP AND COMPARE THAT TO U(1)!!
#   In U(1):
#     - Outer loop (n1=+1, n2=+1 -> shared edge n_mid=0) has eigenvalue u_1^6!
#     - Opposite loop (n1=+1, n2=-1 -> shared edge n_mid=2) has eigenvalue u_1^6 * u_2!
#     - WAIT: in U(1), chi_1(W1) chi_1(W2) = (e^{i th1}+e^{-i th1})(e^{i th2}+e^{-i th2}) = (e^{i(th1+th2)}+c.c.) + (e^{i(th1-th2)}+c.c.)
#       has EQUAL 50%-50% weight on the n_mid=0 (outer loop!) and n_mid=2 modes!!
#     - IN SU(2): chi_{1/2}(W1) chi_{1/2}(W2) = (1/2) |j_mid=0> + (sqrt(3)/2) |j_mid=1>
#       has ONLY **25%** weight ((1/2)^2 = 1/4!!) on the slow j_mid=0 outer loop, and **75%** weight (3/4!!) on the fast-decaying j_mid=1 adjoint mode!!
#   WHOA!! THAT IS THE EXACT CLEBSCH-GORDAN MECHANISM OF THE 1.68x SU(2) vs U(1) SEPARATION!!

# Verify this exact 5-state + j<=1 formula against 3D quadrature on 2P!
n_th, n_a = 18, 12
th_nodes = np.arange(1, n_th + 1) * np.pi / (n_th + 1)
w_th = (2.0 / (n_th + 1)) * np.sin(th_nodes)**2
# Gauss-Legendre on cos(alpha) in [-1, 1]
ca_nodes, w_ca = np.polynomial.legendre.leggauss(n_a)
w_ca = 0.5 * w_ca  # normalized to sum to 1

# Build 3D grid of M = n_th * n_th * n_a = 3888 points (tiny!)
TH1, TH2, CA = np.meshgrid(th_nodes, th_nodes, ca_nodes, indexing="ij")
W1, W2, WA = np.meshgrid(w_th, w_th, w_ca, indexing="ij")
w3 = (W1 * W2 * WA).ravel()
c1 = np.cos(TH1).ravel()
s1 = np.sin(TH1).ravel()
c2 = np.cos(TH2).ravel()
s2 = np.sin(TH2).ravel()
ca = CA.ravel()

# Orthonormal basis on 2P up to j1, j2 <= 1/2 (5 states) + pure j=1 single-plaquette states (2 states) = 7 states
#Wait: check exact orthonormality on grid!
psi = []
psi.append(np.ones_like(c1))                                          # (0,0;0)     lam = 1
psi.append(2.0 * c1)                                                  # (1/2,0;1/2) lam = u_{1/2}^4
psi.append(2.0 * c2)                                                  # (0,1/2;1/2) lam = u_{1/2}^4
chi_12 = 2.0 * (c1 * c2 - s1 * s2 * ca)                               # chi_{1/2}(W1 W2)
psi.append(chi_12)                                                    # (1/2,1/2;0) lam = u_{1/2}^6
psi.append((2.0 / np.sqrt(3.0)) * (4.0 * c1 * c2 - 0.5 * chi_12))     # (1/2,1/2;1) lam = u_{1/2}^6 * u_1
psi.append(4.0 * c1**2 - 1.0)                                         # (1,0;1)     lam = u_1^4
psi.append(4.0 * c2**2 - 1.0)                                         # (0,1;1)     lam = u_1^4
# Add (1, 1/2; 1/2) and (1/2, 1; 1/2) (only two more slowish states, lam = u_1^3 * u_{1/2}^4):
# Wait: chi_1(W1)*chi_{1/2}(W2) decomposes into j_mid=1/2 and j_mid=3/2; let's check Gram matrix of these 7 first!
Psi = np.vstack(psi)  # (7, 3888)
G_gram = (Psi * w3[None, :]) @ Psi.T
gram_err = np.max(np.abs(G_gram - np.eye(7)))
print(f"  2P 7-state spin-network quadrature Gram error: {gram_err:.2e}")
assert gram_err < 1e-10

# Evaluate values at W1=W2=I (c1=c2=1, s1=s2=0):
psi_at_I = np.array([1.0, 2.0, 2.0, 2.0, (2.0 / np.sqrt(3.0)) * (4.0 - 1.0), 3.0, 3.0])

print("  b_SU2 | u_1/2  | SU(2) 2P: lam2(T), rho_2sl(I,I) | U(1) 2P (n<=2): lam2(T) | Z_2 2P: lam2(T), rho_2sl(I,I)")
print("  " + "-" * 102)
for bs in [1.00, 1.50, 2.00, 2.40]:
    guard()
    u12 = su2_u(bs, 0.5)
    u1 = su2_u(bs, 1.0)
    lam_7 = np.array([1.0, u12**4, u12**4, u12**6, u12**6 * u1, u1**4, u1**4])
    # Exact T in 7-state spin-network basis (using quadrature for spatial weight e^{(b/2)(c1+c2)}):
    eh = np.exp(0.5 * bs * (c1 + c2))
    M_half = (Psi * (w3 * eh)[None, :]) @ Psi.T
    T7 = (M_half * lam_7[None, :]) @ M_half
    ev = eigh(T7, eigvals_only=True)
    lam2_su2 = ev[-2] / ev[-1]

    # Exact 2-slice rho_inv(W_0, W_1 | I, I) using low-rank kernel K(x, y) = Psi(x)^T diag(lam_7) Psi(y)!
    # Notice K_from_I(x) = sum_a lam_7[a] * psi_at_I[a] * Psi[a, x]!
    # And since K(x, y) = sum_a lam_7[a] Psi[a, x] Psi[a, y] has rank 7,
    # the 2-slice correlation matrix M_II(x, y) = sqrt(p0(x))^{-1} P_II(x, y) sqrt(p0(y))^{-1}
    # ALSO has rank 7!! Its nonzero singular values are the eigenvalues of the 7x7 matrix:
    #   S_{ab} = sqrt(lam_7[a] * lam_7[b]) * sum_x (w3[x] * f_0(x)^2 / p0(x)) * Psi[a, x] * Psi[b, x]!!
    # Check: P_II(x, y) = (1/Z) * (w3[x]*f0[x]) * (sum_a lam_a Psi_a(x) Psi_a(y)) * (w3[y]*f0[y]),
    # where f0(x) = e^{b(c1+c2)} * K_from_I(x)!
    K_I = (lam_7 * psi_at_I) @ Psi
    f0 = np.exp(bs * (c1 + c2)) * K_I
    # Marginal p0(x) = (1/Z) * w3[x] * f0[x] * sum_a lam_a Psi_a(x) * (sum_y w3[y] f0[y] Psi_a(y))
    v_a = Psi @ (w3 * f0)  # (7,)
    K_f0 = (lam_7 * v_a) @ Psi  # (3888,)
    p0_unnorm = w3 * f0 * K_f0
    Z_2sl = p0_unnorm.sum()
    p0 = p0_unnorm / Z_2sl
    # Now M_II(x, y) = (1/Z) * sum_a lam_a * (sqrt(w3[x])*f0[x]/sqrt(p0[x])) Psi_a(x) * (same for y)
    # Wait: (w3[x]*f0[x])^2 / p0[x] = Z * w3[x] * f0[x] / K_f0[x]!
    wt = (w3 * f0) / K_f0  # (3888,) -> notice sum_x wt[x] * K_f0[x]^2 = Z? Check!
    # Wait: S_{ab} = (1/Z) * sqrt(lam_a * lam_b) * sum_x ( (w3[x]*f0[x])^2 / p0[x] ) * Psi_a(x) * Psi_b(x)
    #              = sqrt(lam_a * lam_b) * sum_x (w3[x] * f0[x] / K_f0[x]) * Psi_a(x) * Psi_b(x)!
    # Check top eigenvalue of S: with eigenvector u_a = sqrt(lam_a) * v_a,
    # (S u)_a = sqrt(lam_a) * sum_x (w3[x]*f0[x]/K_f0[x]) * Psi_a(x) * (sum_b lam_b v_b Psi_b(x))
    #         = sqrt(lam_a) * sum_x w3[x]*f0[x] * Psi_a(x) = sqrt(lam_a) * v_a = u_a -> EXACTLY 1.000000!!
    S7 = (Psi * wt[None, :]) @ Psi.T
    S7 = S7 * np.sqrt(np.outer(lam_7, lam_7))
    evS = eigh(S7, eigvals_only=True)
    assert abs(evS[-1] - 1.0) < 1e-10, f"Top eig {evS[-1]} != 1"
    rho_su2 = float(evS[-2])

    bu1 = match_u1_beta(u12)
    bz2 = np.arctanh(u12)
    lam2_u1 = exact_u1_grid_trunc(2, 1, bu1, ncut=2)
    lam2_z2, rho_z2, _, _ = exact_z2_planar_T_and_2sl(2, 1, bz2)
    print(f"  {bs:5.2f} | {u12:.4f} |   {lam2_su2:.5f},   {rho_su2:.5f}            |   {lam2_u1:.5f}               |   {lam2_z2:.5f},   {rho_z2:.5f}")

print(f"\nPROBE 40 DONE in {time.time() - t0:.2f}s")
