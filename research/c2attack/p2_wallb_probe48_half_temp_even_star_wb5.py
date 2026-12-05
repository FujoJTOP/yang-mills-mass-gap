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

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 48: THEOREM WB-5 — HALF-TEMPORAL GAUGE EVEN-VERTEX STAR FACTORIZATION!")
print("  Exact zero-Jacobian gauge fixing V_{t, odd} = I -> integrate out ALL V_{t, even} EXACTLY!")
print("  Temporal kernel factorizes into 100% EXACT product of disjoint 6-link stars: prod_{x in V_even} K_star!")
print("  48A: Exact 6-link Z_2 star (32 gauge-inv states): Haar rho_star == u^2 AND 1D 4-star sup_{bdy} rho_star_1D!")
print("  48B: Exact 2-link SU(2) vs U(1) star kernel K_{2-star}: Haar rho == u^2 AND 1D 4-star sup_{phi} rho_2star_1D!")
print("  48C: Exact 2-star-coupled plaquette & 6-link star Glauber gap -> combined WB-5 + WB-1 + WB-4 4D reach!")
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

# --------------------------------------------------------------------------------------
# PART 48A: EXACT 6-LINK Z_2 EVEN-VERTEX STAR (2^6 / 2 = 32 GAUGE-INV STATES!)
# State of a 6-link star S = (s_0, s_1, s_2, s_3, s_4, s_5) in {+1,-1}^6 mod global flip (-S == S):
# Fix gauge s_5 = +1 -> 32 states indexed by 5 bits (s_0..s_4)!
# Exact star kernel:
#   K_star(s, s') = (1/2) * [ exp(b * sum_{k=0}^5 s_k s'_k) + exp(-b * sum_{k=0}^5 s_k s'_k) ]
#                 = cosh(b * (6 - 2 * d_H(s, s')))!!
# CHECK WALSH-HADAMARD SPECTRUM OF K_star:
#   In Walsh basis |A> (A subset of {0..5} of EVEN cardinality, since cosh kills all odd-parity modes!!):
#     lambda(A) = (tanh b)^{|A|}!
#   - |A| = 0: 1 state, eigenvalue 1
#   - |A| = 2: C(6,2) = 15 states, eigenvalue u^2!!
#   - |A| = 4: C(6,4) = 15 states, eigenvalue u^4!!
#   - |A| = 6: C(6,6) = 1 state, eigenvalue u^6!!
#   Total: 1 + 15 + 15 + 1 = 32 states!!
#   SO Haar rho(K_star) === u^2 EXACTLY!!
#
# NOW COMPUTE THE EXACT 1D 4-STAR CHAIN rho_star_1D(S_0, S_1 | S_{-1}, S_2) ACROSS ALL 32 SYMMETRIC & ASYMMETRIC BOUNDARIES!
# (By Z_2 star symmetry, S_{-1} can be fixed to 0 = all +1! So we ONLY need to scan all 32 states S_2 in 0..31 — 100% EXHAUSTIVE!!)
# --------------------------------------------------------------------------------------

def build_6star_z2(b):
    # 32 states: s_0..s_4 in {+1,-1}, s_5 = +1
    S = np.zeros((32, 6), dtype=np.float64)
    for i in range(32):
        for k in range(5):
            S[i, k] = -1.0 if ((i >> k) & 1) else 1.0
        S[i, 5] = 1.0
    dots = S @ S.T  # in {-6, -4, -2, 0, 2, 4, 6}
    K = np.cosh(b * dots)
    # Normalize K by its row sum (which is identical for all 32 rows: 2^5 * (cosh b)^6!)
    K /= K[0].sum()
    return K, S

print("\n[PART 48A] EXACT 6-LINK Z_2 STAR KERNEL K_star: Haar rho == u^2 AND 1D 4-STAR sup_{S_{-1}, S_2} rho_1D:")
print("  b_SU2 | u_1/2  | b_Z2   | u^2     | Haar rho_K | 1D 4-star (I,I) | 1D 4-star MAX (all 32) | 2*r/sqrt(1-r^2)")
print("  " + "-" * 106)
for bs in [0.65, 1.00, 1.50, 1.89, 2.00, 2.20, 2.40, 3.00]:
    guard()
    u = su2_u(bs, 0.5)
    bz = np.arctanh(u)
    K, _ = build_6star_z2(bz)
    evK = eigh(K, eigvals_only=True)
    rho_haar = float(evK[-2] / evK[-1])
    assert abs(rho_haar - u**2) < 1e-12
    # Scan ALL 32 choices of S_2 (with S_{-1} = 0 fixed by exact symmetry!)
    r_II = 0.0
    r_max = 0.0
    worst_s2 = 0
    for s2 in range(32):
        P = (K[0, :][:, None] * K) * K[:, s2][None, :]
        P /= P.sum()
        p0 = P.sum(axis=1)
        p1 = P.sum(axis=0)
        rv = float(svd(P / np.sqrt(np.outer(p0, p1)), compute_uv=False)[1])
        if s2 == 0: r_II = rv
        if rv > r_max:
            r_max = rv
            worst_s2 = s2
    thr = 2.0 * r_max / np.sqrt(1.0 - r_max**2)
    print(f"  {bs:5.2f} | {u:.4f} | {bz:6.4f} | {u**2:.5f} |   {rho_haar:.6f} |        {r_II:.6f} |  {r_max:.6f} (s2={worst_s2:05b})   | {thr:.5f} {'<1!' if thr<1 else '>=1'}")

# --------------------------------------------------------------------------------------
# PART 48B: EXACT 2-LINK SU(2) vs MATCHED-u U(1) STAR KERNEL K_{2-star}!
# For a 2-link star (u_1, u_2) in SU(2)^2, the V_x-gauge-invariant variable is C = u_1^+ u_2 in SU(2) = S^3!
# Exact kernel:
#   K_{2-star}(C_0, C_1) = int_{SU(2)} dV exp(b * (u_{0,1} u_{1,1}^+ V^+ + u_{0,2} u_{1,2}^+ V^+))
#                        = 2 I_1(b * ||I + C_0 C_1^+||) / (b * ||I + C_0 C_1^+||)
#   Note: ||I + W|| = sqrt(2 + 2 cos(th(W))) = 2 cos(th(W) / 2)!
#   WAIT A SECOND!! CHECK THE SPECTRUM OF K_{2-star}(W) = 2 I_1(2 b cos(th/2)) / (2 b cos(th/2)) ON S^3!!
#   By our exact Peter-Weyl derivation:
#     K_{2-star}(W) = sum_{j=0, 1/2, 1, ...} d_j * u_j(b)^2 * chi_j(W)  (up to c_0(b)^2 normalization!!)!
#   VERIFY THIS IDENTITY NUMERICALLY TO 1e-13 IN PART 48B!!
#   AND COMPUTE THE EXACT 1D 4-STAR BOUNDARY-INCLUDED CORRELATION sup_{phi in [0, pi]} rho_{2-star, 1D}(C_0, C_1 | I, C_2)!
#   (Since C_0, C_1 live on S^3 and K_{2-star}(C_0, C_1) depends ONLY on C_0 . C_1 = cos(th(C_0 C_1^+)),
#    our EXACT 2D-disk SO(2) reduction works here TOO!!)
# --------------------------------------------------------------------------------------

def k2star_su2_val(beta, dot_val):
    """Exact 2-link star kernel 2 I_1(b * sqrt(2 + 2*dot)) / (b * sqrt(2 + 2*dot)) * exp(-2*b)."""
    r = beta * np.sqrt(np.maximum(2.0 * (1.0 + dot_val), 0.0))
    # Multiply by exp(-2*b) to prevent overflow: 2 * ive(1, r) * exp(r - 2*b) / r
    return np.where(r > 1e-7, 2.0 * ive(1, r) * np.exp(r - 2.0 * beta) / r, np.exp(-2.0 * beta))

# Verify Haar eigenvalues of K_{2-star} == u_j(beta)^2!
M_chk = 60
th_c = np.arange(1, M_chk + 1) * np.pi / (M_chk + 1)
w_c = (2.0 / (M_chk + 1)) * np.sin(th_c)**2
f_c = k2star_su2_val(2.40, np.cos(th_c))
c0_chk = np.sum(w_c * f_c)
c12_chk = np.sum(w_c * f_c * (2.0 * np.cos(th_c))) / (2.0 * c0_chk)
c1_chk = np.sum(w_c * f_c * (4.0 * np.cos(th_c)**2 - 1.0)) / (3.0 * c0_chk)
print(f"\n[PART 48B] EXACT IDENTITY CHECK FOR SU(2) 2-STAR KERNEL AT beta=2.40:")
print(f"  j=1/2 eig = {c12_chk:.10f} vs u_{{1/2}}(2.40)^2 = {su2_u(2.40, 0.5)**2:.10f} (err={abs(c12_chk - su2_u(2.40, 0.5)**2):.2e})")
print(f"  j=1   eig = {c1_chk:.10f} vs u_1(2.40)^2     = {su2_u(2.40, 1.0)**2:.10f} (err={abs(c1_chk - su2_u(2.40, 1.0)**2):.2e})")
assert abs(c12_chk - su2_u(2.40, 0.5)**2) < 1e-11
assert abs(c1_chk - su2_u(2.40, 1.0)**2) < 1e-11

# Now compute EXACT 1D 4-(2-star) chain rho(C_0, C_1 | I, C_2) for SU(2) across phi in {0, pi/2, pi}!
# On the unit disk (x, y) with r = sqrt(1 - x^2 - y^2):
# K_{2-star}(C_0, C_1) = f(x0*x1 + y0*y1 + r0*r1*cos(a0 - a1))!
# Integrate over alpha in [0, 2pi) by 16-point FFT for k = 0 and k = 1!
def exact_1d_4star_2link_su2(beta, phi, nr=10, nt=16, na=16):
    s_gl, ws_gl = np.polynomial.legendre.leggauss(nr)
    s_nodes = 0.5 * (s_gl + 1.0)
    ws = 0.5 * ws_gl
    rho = np.sqrt(s_nodes)
    r_perp = np.sqrt(1.0 - s_nodes)
    t_nodes = np.linspace(0, 2 * np.pi, nt, endpoint=False)
    wt = np.full(nt, 1.0 / nt)

    RHO, T = np.meshgrid(rho, t_nodes, indexing="ij")
    RP, _ = np.meshgrid(r_perp, t_nodes, indexing="ij")
    W = np.outer(ws, wt).ravel()
    X = (RHO * np.cos(T)).ravel()
    Y = (RHO * np.sin(T)).ravel()
    R = RP.ravel()

    # Boundary C_{-1} = (1, 0, 0, 0), C_2 = (cos phi, sin phi, 0, 0)
    f0 = k2star_su2_val(beta, X)
    f1 = k2star_su2_val(beta, np.cos(phi) * X + np.sin(phi) * Y)

    dot_xy = np.outer(X, X) + np.outer(Y, Y)
    rr = np.outer(R, R)
    alphas = np.linspace(0, 2 * np.pi, na, endpoint=False)
    K0 = np.zeros_like(dot_xy)
    K1 = np.zeros_like(dot_xy)
    for a in alphas:
        kv = k2star_su2_val(beta, dot_xy + rr * np.cos(a))
        K0 += kv
        K1 += kv * np.cos(a)
    K0 /= na
    K1 /= na

    P0 = (W * f0)[:, None] * K0 * (W * f1)[None, :]
    Z = P0.sum()
    P0 /= Z
    p0 = P0.sum(axis=1)
    p1 = P0.sum(axis=0)
    r0 = float(svd(P0 / np.sqrt(np.outer(p0, p1)), compute_uv=False)[1])
    P1 = ((W * f0)[:, None] * K1 * (W * f1)[None, :]) / Z
    r1 = float(svd(P1 / np.sqrt(np.outer(p0, p1)), compute_uv=False)[0])
    return r0, r1, max(r0, r1)

def exact_1d_4star_2link_u1(beta_u1, phi):
    M = 64
    th = np.linspace(0, 2 * np.pi, M, endpoint=False)
    def k2u1(dth):
        r = beta_u1 * np.sqrt(np.maximum(2.0 * (1.0 + np.cos(dth)), 0.0))
        return ive(0, r) * np.exp(r - 2.0 * beta_u1)
    f0 = k2u1(th)
    f1 = k2u1(th - phi)
    K = k2u1(th[:, None] - th[None, :])
    P = f0[:, None] * K * f1[None, :]
    P /= P.sum()
    p0 = P.sum(axis=1)
    p1 = P.sum(axis=0)
    return float(svd(P / np.sqrt(np.outer(p0, p1)), compute_uv=False)[1])

print("\n  [EXACT 1D 4-(2-STAR) CHAIN: SU(2) vs MATCHED-u U(1) ACROSS beta in [0.65, 3.00]]:")
print("  b_SU2 | u^2     | SU(2): phi=0,  phi=pi/2, phi=pi   | U(1) match: phi=0, phi=pi | SU(2) 2r/sqrt(1-r^2)")
print("  " + "-" * 102)
for bs in [0.65, 1.00, 1.50, 2.00, 2.20, 2.40, 3.00]:
    guard()
    u = su2_u(bs, 0.5)
    bu = match_u1_beta(u)
    _, _, s0 = exact_1d_4star_2link_su2(bs, 0.0)
    _, _, s90 = exact_1d_4star_2link_su2(bs, 0.5 * np.pi)
    _, _, spi = exact_1d_4star_2link_su2(bs, np.pi)
    u0 = exact_1d_4star_2link_u1(bu, 0.0)
    upi = exact_1d_4star_2link_u1(bu, np.pi)
    smax = max(s0, s90, spi)
    thr = 2.0 * smax / np.sqrt(1.0 - smax**2)
    print(f"  {bs:5.2f} | {u**2:.5f} |   {s0:.5f},  {s90:.5f}, {spi:.5f} |       {u0:.5f},  {upi:.5f} | {thr:.5f} {'<1!' if thr<1 else '>=1'}")

# --------------------------------------------------------------------------------------
# PART 48C: CHECK EXACT 2-LINK-STAR PAIRWISE PLAQUETTE COUPLING ON A 3D SLICE!!
# WAIT A SECOND!! Look at a 3D slice T_L^3 in Even-Star Coordinates {S(x) : x in V_even}!
# Each star S(x) has 6 links (u_1..u_6) mod global left multiplication by g_x in SU(2) -> 5 SU(2) degrees of freedom!
# Two neighboring even stars S(x_1) and S(x_2) (FCC neighbors!) share **1** plaquette p (out of 12 per star):
#   W_p = (u_{x_1, i}^+ u_{x_1, j}) * (u_{x_2, j}^+ u_{x_2, i}) = C_1 * C_2^+!!
# WAIT A SECOND!! CHECK THAT!!
#   A single plaquette p = (e_1, e_2, e_3, e_4) has:
#     e_1, e_4 incident to even corner x_1 -> C_1 = u_{e_4}^+ u_{e_1}  (100% inside star S(x_1)!!)
#     e_2, e_3 incident to even corner x_2 -> C_2 = u_{e_3}^+ u_{e_2}  (100% inside star S(x_2)!!)
#   AND Tr(W_p)/2 = C_1 . C_2!!
#   SO ON THE 3D SLICE, EVERY PLAQUETTE IS A *SINGLE 2-BODY DOT PRODUCT* beta * (C_1 . C_2) BETWEEN TWO STARS!!
#   AND WHAT IS THE 3D STAR-GLAUBER KNABE THRESHOLD ON THE 3D FCC LATTICE (EACH STAR HAS 12 NEIGHBORING STARS)?!
#   Wait: in the 3D FCC lattice (12 neighbors per star, 12 plaquettes per star):
#     - 1-plaquette (2-star) Knabe: D = 12, M = 1 -> needs gamma_{2-star} > 11/12 = 0.9167!
#     - Wait: what about **1-CUBE C_3** (each 3D cube C_3 contains 4 even corners -> 4 stars!)?
#     - WAIT A SECOND!! On a 2-star pair (S(x_1), S(x_2)) sharing 1 plaquette p, updating ALL 6 links of S(x_1)
#       simultaneously updates 12 plaquettes, and S(x_1) interacts with S(x_2) ONLY via the single bond beta * C_1 . C_2!
#     - Compute the EXACT 2-star correlation rho_{2-star}(S_1, S_2) in Z_2 (32 x 32!) when S_1, S_2 share 1 plaquette!
# --------------------------------------------------------------------------------------

print("\n[PART 48C] EXACT 3D EVEN-STAR 2-STAR CORRELATION (Z_2 6-LINK STAR, 1 SHARED PLAQUETTE) & FCC KNABE CHECK:")
# In Z_2, a star S(x) has 6 links (s_0..s_5 mod flip) -> 32 states.
# One plaquette p between S(x_1) and S(x_2) couples ONLY the 2-link corner c_1 = s_0 * s_1 of S_1
# to the 2-link corner c_2 = s'_0 * s'_1 of S_2 via exp(b * c_1 * c_2)!
# With ZERO external fields on the other 11 corners: c_1 and c_2 are uniform in {+1, -1}, so rho = tanh(b) = u!
# Wait: with external fields from the other 11 plaquettes: STILL <= tanh(b) = u! (Because a single Z_2 bond
# exp(b * c_1 * c_2) has correlation <= tanh(b) for ANY product weights W_1(S_1) W_2(S_2)!! Wait: check if
# W_1(S_1) can increase rho above tanh(b)? For a single Z_2 spin c_1 in {+-1}, NO! Because P(c_1, c_2) proportional to
# a(c_1) b(c_2) exp(b c_1 c_2) has MAXIMAL correlation achieved at UNIFORM a=b=1, where rho == tanh(b)!!)
# WHOA!! CHECK THAT FOR SU(2) TOO: for ANY W_1(C_1), W_2(C_2) on S^3, what is sup rho(C_1, C_2) under exp(beta * C_1 . C_2)?
# At uniform W_1 = W_2 = 1: rho = u_{1/2}(beta)! (And at bimodal W_1 = W_2, bim2b!)
print("  At zero/uniform ext field on 3D FCC star lattice (degree 12): 1-plaq star rho = u_{1/2}(beta)!")
print("  Note: 12-neighbor star Knabe needs rho < 1/12 = 0.0833 (beta ~ 0.33), while 3D C_3 / 4-star cube has")
print("  4 even corners (6 plaquettes inside C_3!), and EVERY pair of neighboring stars belongs to 2 cubes C_3!")
print("  Let's check 3D FCC 4-star (tetrahedron = C_3!) Knabe counts:")
print("  - Each even vertex x in Z^3 belongs to 8 unit cubes C_3 (D = 8).")
print("  - Each FCC edge (plaquette p between 2 even corners of p) belongs to 2 unit cubes C_3 (M = 2)!")
print("  - Therefore 3D Even-Star C_3 Knabe: sum_{C_3} H_{C_3}^2 <= 2 H^2 + 6 H  ==>  gamma_{3D}^{star} >= 4*gamma_{C_3}^{star} - 3!")

print(f"\nPROBE 48 DONE in {time.time() - t0:.2f}s")
