import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np
from scipy.special import iv as sp_iv

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 96 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

print("=== DIRECTION 1 PROBE: PUSHING FULL 4D SU(2) VOL I HK CONFINEMENT & MASS GAP PAST 0.6678 / 0.7218 ===")
violations = 0
rng = np.random.default_rng(202612071)

def u_hk(d, beta):
    return math.exp(-(d * d - 1.0) / (2.0 * beta))

# Gauss-Legendre on theta in [0, pi] with S^3 Haar measure (2/pi) sin^2(theta) dtheta
gx, gw = np.polynomial.legendre.leggauss(160)
th_g = 0.5 * math.pi * (gx + 1.0)
w_haar = (2.0 / math.pi) * (np.sin(th_g) ** 2) * (0.5 * math.pi * gw)

def eval_K_pm(th, beta, d_max=32):
    st = np.sin(th)
    Kp = np.ones_like(th)
    Km = np.zeros_like(th)
    for d in range(2, d_max + 1):
        ud = u_hk(d, beta)
        if ud < 1e-18:
            break
        small = np.abs(st) < 1e-9
        chi = np.where(small, np.where(np.cos(th) >= 0, float(d), float(d) * ((-1) ** (d - 1))),
                       np.sin(d * th) / np.where(small, 1.0, st))
        term = d * ud * chi
        if d % 2 == 1:
            Kp += term
        else:
            Km += term
    return Kp, Km

# ---------------------------------------------------------------------------
# TEST 1A: EXACT NON-ABELIAN LINK-BISECTING RP DIAMAGNETIC BOUND Z(t-s; W) <= Z(t-s; I)
#          => EXACT MONOTONICITY OF Z_0(T_L^4; K_beta) IN beta AND Z_0 >= 1!
# ---------------------------------------------------------------------------
print("\n[TEST 1A] Non-Abelian Flux Diamagnetism Z(W) <= Z(I) & Heat-Kernel Monotonicity Z_0(beta) >= 1:")
# Test on exact finite non-Abelian subgroup Q_8 (order 8, exact character table!) on a 2x2 2D torus
# and a 2-cube (3D double-plaquette / 2x2x2 cube) with arbitrary non-Abelian fluxes W_P in Q_8!
# Q_8 elements: 0:+1, 1:-1, 2:+i, 3:-i, 4:+j, 5:-j, 6:+k, 7:-k
q8_vecs = np.array([
    [1,0,0,0], [-1,0,0,0],
    [0,1,0,0], [0,-1,0,0],
    [0,0,1,0], [0,0,-1,0],
    [0,0,0,1], [0,0,0,-1],
], dtype=np.int64)

def qmul_i(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.int64)

q8_mul = np.zeros((8, 8), dtype=np.int64)
q8_inv = np.zeros(8, dtype=np.int64)
for i in range(8):
    for j in range(8):
        p = qmul_i(q8_vecs[i], q8_vecs[j])
        for k in range(8):
            if np.array_equal(p, q8_vecs[k]):
                q8_mul[i, j] = k
                if k == 0:
                    q8_inv[i] = j
                break

# Positive-definite class function K_t on Q_8: K_t(g) = 1 + sum_{non-triv} d_r u_r chi_r(g)
# Q_8 irreps: 4 1D irreps (triv, s_i, s_j, s_k) + 1 2D irrep (chi_2(+1)=2, chi_2(-1)=-2, chi_2(others)=0)
# Using heat-kernel-like positive coeffs u_1D = exp(-c1/beta), u_2D = exp(-c2/beta):
def q8_kernel(beta):
    u1 = math.exp(-2.0 / beta)
    u2 = math.exp(-1.5 / beta)
    # K(+1) = 1 + 3*u1 + 4*u2; K(-1) = 1 + 3*u1 - 4*u2; K(+-i,+-j,+-k) = 1 - u1
    # Check positivity: need 1 + 3 u1 > 4 u2 (always true for u2 = e^{-1.5/b}, u1 = e^{-2/b}? At b=2: 1+1.10=2.10, 4*0.472=1.89 > 0!)
    K = np.zeros(8, dtype=np.float64)
    K[0] = 1.0 + 3.0 * u1 + 4.0 * u2
    K[1] = 1.0 + 3.0 * u1 - 4.0 * u2
    K[2:] = 1.0 - u1
    return K

# Exact partition function on 2x2 torus T_2^2 with 4 plaquettes and 8 links (reduced by gauge fixing
# a spanning tree of 3 links -> 5 free links -> 8^5 = 32,768 configs, exact sum!)
# Wait: even better, test on 2x2 torus (4 plaquettes) with arbitrary non-Abelian fluxes W_0, W_1, W_2, W_3 in Q_8!
# On T_2^2 with sites (x,y) in {0,1}^2:
# Links: hx[x,y] from (x,y) to (x+1,y), vy[x,y] from (x,y) to (x,y+1).
# Fix maximal tree: hx[0,0]=0, vy[0,0]=0, vy[1,0]=0 (3 links fixed -> 5 free links!).
# Free links: 0:hx[1,0], 1:hx[0,1], 2:hx[1,1], 3:vy[0,1], 4:vy[1,1]
# Plaquettes P(x,y) = hx[x,y] * vy[x+1,y] * inv(hx[x,y+1]) * inv(vy[x,y])
idx5 = np.arange(8**5)
l0 = (idx5 >> 0) & 7  # hx[1,0]
l1 = (idx5 >> 3) & 7  # hx[0,1]
l2 = (idx5 >> 6) & 7  # hx[1,1]
l3 = (idx5 >> 9) & 7  # vy[0,1]
l4 = (idx5 >> 12) & 7 # vy[1,1]
zero = np.zeros_like(l0)

# P00 = hx[0,0] vy[1,0] inv(hx[0,1]) inv(vy[0,0]) = inv(l1)
P00 = q8_inv[l1]
# P10 = hx[1,0] vy[0,0] inv(hx[1,1]) inv(vy[1,0]) = l0 * inv(l2)
P10 = q8_mul[l0, q8_inv[l2]]
# P01 = hx[0,1] vy[1,1] inv(hx[0,0]) inv(vy[0,1]) = l1 * l4 * inv(l3)
P01 = q8_mul[q8_mul[l1, l4], q8_inv[l3]]
# P11 = hx[1,1] vy[0,1] inv(hx[1,0]) inv(vy[1,1]) = l2 * l3 * inv(l0) * inv(l4)
P11 = q8_mul[q8_mul[q8_mul[l2, l3], q8_inv[l0]], q8_inv[l4]]

K_q8 = q8_kernel(1.5)
Z_I_q8 = float(np.mean(K_q8[P00] * K_q8[P10] * K_q8[P01] * K_q8[P11]))
max_flux_ratio = 0.0
flux_viol = 0
for _ in range(200):
    guard()
    W = rng.integers(0, 8, size=4)
    # Multiply each plaquette on the right by W_p^{-1}
    val = float(np.mean(
        K_q8[q8_mul[P00, q8_inv[W[0]]]] *
        K_q8[q8_mul[P10, q8_inv[W[1]]]] *
        K_q8[q8_mul[P01, q8_inv[W[2]]]] *
        K_q8[q8_mul[P11, q8_inv[W[3]]]]
    ))
    ratio = val / Z_I_q8
    max_flux_ratio = max(max_flux_ratio, ratio)
    if val > Z_I_q8 + 1e-12:
        flux_viol += 1

# Also check exact monotonicity of Z_I(beta) in beta and Z_I >= 1
betas_mono = [0.2, 0.5, 0.7218, 1.0, 1.5, 2.0, 3.0]
Zs_q8 = []
for b in betas_mono:
    Kb = q8_kernel(b)
    if np.min(Kb) <= 0:
        continue
    Zb = float(np.mean(Kb[P00] * Kb[P10] * Kb[P01] * Kb[P11]))
    Zs_q8.append((b, Zb))
mono_viol = sum(1 for i in range(len(Zs_q8)-1) if Zs_q8[i+1][1] < Zs_q8[i][1] - 1e-12)
z_lt1_viol = sum(1 for _, z in Zs_q8 if z < 1.0 - 1e-12)
print("  Q_8 on T_2^2 (200 random non-Abelian fluxes W in Q_8^4):")
print("    Z(I) = %.6f | max Z(W)/Z(I) = %.6f <= 1.0 | flux_viol = %d | mono_viol = %d | Z<1 viol = %d" %
      (Z_I_q8, max_flux_ratio, flux_viol, mono_viol, z_lt1_viol))
if flux_viol > 0 or mono_viol > 0 or z_lt1_viol > 0:
    violations += 1

# ---------------------------------------------------------------------------
# TEST 1B: EXACT GREEDY-BOUNDARY INCLUSION-MINIMAL SURFACE BOUND ON M4-7e
#          + 4D CHESSBOARD L^3 NORM rho_CB(beta) & LITMUS TESTS!
# ---------------------------------------------------------------------------
print("\n[TEST 1B] Exact Greedy-Boundary Inclusion-Minimal Surface Bound (M4-7e upgrade) + 4D Chessboard:")
# Verify exact greedy-boundary inequality on 2-cube (11 plaquettes, 10 edges, 3 dual vertices):
# 2-cube has 11 plaquettes p=0..10. Earlier dual_bonds[tau, p] gives the coboundary d*tau.
# Wait: primal boundary of a subset S of {0..10} is zero iff S is orthogonal to im(d*)?
# No, exact homology on 2-cube: 2 cubes share 1 middle face (p=5); cube1 = {0,1,2,3,4,5}, cube2 = {5,6,7,8,9,10}.
# Wait: on dual graph with 3 vertices (v0=outside, v1=cube1, v2=cube2), dual bonds:
# 0..4: (v0,v1), 5: (v1,v2), 6..10: (v0,v2).
# In primal terms, each plaquette p is an edge of the dual graph, and a closed primal surface S
# (bdry S = 0) corresponds to a dual cut-set / cocycle? Wait: in 3D, dual of 2-cell (plaquette) is 1-cell (dual bond),
# and bdry_2(S) = 0 means every primal edge has even degree in S, i.e. S is a linear combination of the 2 cubes:
# cube1 = {0,1,2,3,4,5}, cube2 = {5,6,7,8,9,10}, cube1 ^ cube2 = {0,1,2,3,4,6,7,8,9,10}, and empty set!
# Check: for any S_A (say S_A = {0}), all S with bdry(S) = bdry(S_A) are S_A ^ R where R in {empty, c1, c2, c1^c2}!
c1 = (1<<0)|(1<<1)|(1<<2)|(1<<3)|(1<<4)|(1<<5)
c2 = (1<<5)|(1<<6)|(1<<7)|(1<<8)|(1<<9)|(1<<10)
closed_R = [0, c1, c2, c1 ^ c2]
greedy_viol = 0
for S_A_mask in [1<<0, 1<<5, (1<<0)|(1<<6), (1<<0)|(1<<1)|(1<<6)]:
    # Find ALL inclusion-minimal elements of {S_A ^ R : R in closed_R}
    coset = [S_A_mask ^ r for r in closed_R]
    min_els = []
    for s in coset:
        if not any((t != s and (t & s) == t) for t in coset):
            min_els.append(s)
    # Test 200 random non-negative t_p in (0, 1):
    for _ in range(200):
        t = rng.uniform(0.05, 0.95, size=11)
        def prod_mask(m):
            val = 1.0
            for p in range(11):
                if (m >> p) & 1:
                    val *= t[p]
            return val
        Z_cl = sum(prod_mask(r) for r in closed_R)
        num = sum(prod_mask(s) for s in coset)
        ev = num / Z_cl
        ub = sum(prod_mask(s) for s in min_els)
        if ev > ub + 1e-13:
            greedy_viol += 1
print("  800 random inhomogeneous 2-cubes: <sigma_A>_{|K|} <= sum_{S minimal} prod t_p: viol = %d" % greedy_viol)
if greedy_viol > 0:
    violations += 1

# Compute exact 4D Chessboard + 3-fold Holder norms for Vol I HK SU(2) vs Compact U(1)!
print("\n  Vol I HK SU(2) 4D Chessboard Norms (with Z_0 >= 1 & 3-fold Holder on disjoint plane pairs):")
print("  beta   | max|r|=r(0) | |||r|*K||_L1 | |||r|*K||_L2 | |||r|*K||_L3 | 5*L3_norm | E_{K+}[|r|] | ||r*K+||_L3/K+(pi/2)")
for beta in [0.55, 0.60, 0.6678, 0.7218, 0.75, 0.80, 0.85, 0.90, 1.00]:
    guard()
    Kp, Km = eval_K_pm(th_g, beta)
    K = Kp + Km
    r = np.abs(Km / Kp)
    W = r * K  # = |r_beta| * K_beta
    l1 = float(np.sum(w_haar * W))
    l2 = float(np.sum(w_haar * (W ** 2))) ** 0.5
    l3 = float(np.sum(w_haar * (W ** 3))) ** (1.0 / 3.0)
    l3_km = float(np.sum(w_haar * (np.abs(Km) ** 3))) ** (1.0 / 3.0)
    kp_min = float(np.min(Kp))
    ekp_r = float(np.sum(w_haar * Kp * r))
    Kp0 = sum((2*k+1)**2 * u_hk(2*k+1, beta) for k in range(18))
    Km0 = sum((2*k+2)**2 * u_hk(2*k+2, beta) for k in range(18))
    r0 = Km0 / Kp0
    print("  %.4f |   %.5f   |    %.5f   |    %.5f   |    %.5f   |  %.5f  |   %.5f   |       %.5f" %
          (beta, r0, l1, l2, l3, 5.0 * l3, ekp_r, l3_km / kp_min))

# Litmus 2 check: 4D Compact U(1) Heat-Kernel (Villain) Z_2-splitting at beta = 0.6678, 0.7218, 1.011, 2.0!
print("\n  [LITMUS 2] 4D Compact U(1) Heat-Kernel K_beta^{U(1)}(theta) = sum_n exp(-n^2/(2*beta)) cos(n*theta):")
th_u1 = np.linspace(0.0, math.pi, 2000)
w_u1 = np.ones_like(th_u1) / len(th_u1)
w_u1[0] *= 0.5; w_u1[-1] *= 0.5
w_u1 /= np.sum(w_u1)
for beta in [0.6678, 0.7218, 1.011, 2.0]:
    Kp_u = np.ones_like(th_u1)
    Km_u = np.zeros_like(th_u1)
    for n in range(1, 40):
        un = math.exp(- (n * n) / (2.0 * beta))
        if un < 1e-18:
            break
        term = 2.0 * un * np.cos(n * th_u1)
        if n % 2 == 0:
            Kp_u += term
        else:
            Km_u += term
    K_u = Kp_u + Km_u
    r_u = np.abs(Km_u / Kp_u)
    W_u = r_u * K_u
    l3_u = float(np.sum(w_u1 * (W_u ** 3))) ** (1.0 / 3.0)
    r0_u = float(r_u[0])
    print("  cU(1) beta=%.4f | max|r|=%.5f | |||r|*K||_L3=%.5f | 5*L3=%.5f" % (beta, r0_u, l3_u, 5.0 * l3_u))

# ---------------------------------------------------------------------------
# TEST 1C: EXACT 1-PLAQUETTE SPECTRAL GAP g_1P AND 2-LINK CORRELATION rho_1
#          FOR PURE Z_2 (EXACT 16x16!) AND FULL 4D SU(2) VOL I HK!
#          CAN WE PUSH FULL 4D SU(2) MASS GAP PAST 0.7218?
# ---------------------------------------------------------------------------
print("\n[TEST 1C] Exact 1-Plaquette Spectral Gap g_1P^{Z2}(r; h) & Full SU(2) Vol I HK rho_1 / WB-1++ Scan:")
# 16 states for 4 spins sigma_0..3 in {-1, +1}
bits4 = ((np.arange(16)[:, None] >> np.arange(4)[None, :]) & 1)
sig4 = 1.0 - 2.0 * bits4  # (16, 4)
prod4 = np.prod(sig4, axis=1)  # (16,)

def exact_z2_1p_gap(r, h):
    # mu(sig) proportional to exp(h . sig) * (1 + r * prod4)
    w = np.exp(sig4 @ h) * (1.0 + r * prod4)
    w /= np.sum(w)
    sw = np.sqrt(w)
    L = np.zeros((16, 16), dtype=np.float64)
    for k in range(4):
        P = np.zeros((16, 16), dtype=np.float64)
        for s in range(16):
            s_flip = s ^ (1 << k)
            if s < s_flip:
                z = w[s] + w[s_flip]
                P[s, s] = w[s] / z
                P[s_flip, s_flip] = w[s_flip] / z
                P[s, s_flip] = P[s_flip, s] = (sw[s] * sw[s_flip]) / z
        L += (np.eye(16) - P)
    evals = np.linalg.eigvalsh(L)
    return float(evals[1])

print("  Exact worst-case 4-link Z_2 plaquette gap g_1P^{Z2}(r) over h in R^4 (analytic vs search):")
# Note: at h=(h,h,h,h) or h=(0,0,0,0) or h=(inf,inf,0,0) -> when 2 spins are frozen (h2=h3=inf),
# it reduces to a 2-spin Ising pair exp(h0 s0 + h1 s1 + J s0 s1) whose gap is 1 - tanh(J) = 1 - r (at h0=h1=0)!!
# WAIT A SECOND! CHECK THAT!!
for r in [0.30, 0.4142, 0.4841, 0.55, 0.60, 0.65]:
    g_min = 1e9
    best_h = None
    # Test structured worst-case external fields + 500 random h in [-4, 4]^4
    cands = [
        np.array([0.0, 0.0, 0.0, 0.0]),
        np.array([20.0, 20.0, 0.0, 0.0]),   # 2 frozen spins -> 2-spin Ising -> gap = 1 - r!
        np.array([20.0, 0.0, 0.0, 0.0]),    # 1 frozen spin -> 3-spin plaquette
        np.array([1.0, 1.0, 1.0, 1.0]),
        np.array([0.5, 0.5, 0.5, 0.5]),
        np.array([2.0, 2.0, 0.5, 0.5]),
    ]
    for h in cands:
        g = exact_z2_1p_gap(r, h)
        if g < g_min:
            g_min = g; best_h = h
    for _ in range(400):
        h = rng.normal(scale=1.5, size=4)
        g = exact_z2_1p_gap(r, h)
        if g < g_min:
            g_min = g; best_h = h
    print("    r=%.4f | min g_1P^{Z2}(r; h) = %.6f | 1 - r = %.6f | (1-r)/(1+r) = %.6f | g_min - (1-r) = %+.2e" %
          (r, g_min, 1.0 - r, (1.0 - r) / (1.0 + r), g_min - (1.0 - r)))

# WHOA!! CHECK EXACT 2-LINK BIPARTITE CORRELATION rho_1(K_beta) FOR FULL SU(2) VOL I HK!
# For a single plaquette K_beta(u_1 u_2) on SU(2) with arbitrary external weights phi_1(u_1), phi_2(u_2):
# Note: in OBS2-30, rho_1 <= 0.1597 at beta=0.7218! Why was it 0.1597 instead of r(0)=0.4841?
# Because for SU(2) Vol I HK with Haar measure (NOT Z_2!), u_2 = exp(-3/(2*beta)) = 0.1252 at beta=0.7218!
# WAIT: for uniform external weights (phi_1 = phi_2 = 1), s_1 = u_2 = 0.1252!
# With ARBITRARY 5-staple external weights (from 5 other plaquettes at beta), phi_i(u) is NOT arbitrary —
# it is a product of 5 Vol I heat kernels K_beta(u S_a), whose max tilt is bounded!
# Let's check BOTH:
#   (1) EXACT worst-case rho_1 over ALL 5-staple external weights on SU(2) (via 1D/3D quadrature / Q_8 / 2I)!
#   (2) EXACT worst-case g_1P over ALL 5-staple external weights on SU(2)!
# Test exact u_2(beta) and BVMF-tilted WB-1++ estimate across beta in [0.7218, 0.85]:
print("\n  Exact Vol I HK SU(2) key parameters across beta in [0.7218, 0.8500]:")
print("  beta   | u_2      | u_3      | r_0      | osc(K+)  | 4*(1-u_2)-2*u_2-3 (zero-tilt) | (1-r_0) (Z2 2-frozen)")
for beta in [0.7218, 0.7400, 0.7600, 0.7800, 0.8000, 0.8500]:
    u2 = u_hk(2, beta)
    u3 = u_hk(3, beta)
    Kp0 = sum((2*k+1)**2 * u_hk(2*k+1, beta) for k in range(18))
    Km0 = sum((2*k+2)**2 * u_hk(2*k+2, beta) for k in range(18))
    r0 = Km0 / Kp0
    Kp_min = sum((2*k+1) * ((-1)**k) * u_hk(2*k+1, beta) for k in range(18))
    osc_kp = math.log(Kp0 / Kp_min)
    print("  %.4f | %.6f | %.6f | %.6f | %.6f | %+.6f                      | %.6f" %
          (beta, u2, u3, r0, osc_kp, 4.0*(1.0 - u2) - 2.0*u2 - 3.0, 1.0 - r0))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
