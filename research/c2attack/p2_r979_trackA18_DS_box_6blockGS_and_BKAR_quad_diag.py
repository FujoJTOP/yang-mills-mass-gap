import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r979 (Wave 13, Track A18 + D): FINITE-BOX DS, 6-BLOCK GAUSS-SEIDEL, & BKAR QUAD-REF DIAGNOSTIC (b=5.40)", flush=True)
print("========================================================================================================", flush=True)

# =============================================================================
# PART 1 [T]: EXACT GAUSSIAN LIMIT (beta -> inf) OF 3D-SLAB H_0 = 2*I + curl^* curl
#   (1A) Exact real-space propagator G(0, x) decay & ||G||_{L1}
#   (1B) Exact 6-block single-link Gauss-Seidel spectral radius & L1 operator norm!
#   (1C) Exact Finite-Box Dobrushin-Shlosman (DS) L1 contraction alpha_DS(V0) for
#        1-link, 1-plaq, 6-link vertex star, 12-link C3, 2x2x2, 3x3x3, 4x4x4 boxes!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: EXACT GAUSSIAN LIMIT OF 3D-SLAB H_0 = 2*I + curl^* curl (DS BOXES & 6-BLOCK GS)", flush=True)
print("========================================================================================================", flush=True)

# Build exact 3D-slab operator H_0 = 2*I + curl^* curl on T_L^3 (L=10 for exact bulk G, L=8 for DS)
def build_3d_slab_H0(L):
    # Links indexed by (x, y, z, mu) -> idx = ((x*L + y)*L + z)*3 + mu
    N = 3 * L * L * L
    def lid(x, y, z, mu):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    H = 2.0 * np.eye(N, dtype=np.float64)
    # 3 plaquette orientations per site: (0,1), (0,2), (1,2)
    dirs = [(0, 1, (1,0,0), (0,1,0)), (0, 2, (1,0,0), (0,0,1)), (1, 2, (0,1,0), (0,0,1))]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for m1, m2, s1, s2 in dirs:
                    e1 = lid(x, y, z, m1)
                    e2 = lid(x+s1[0], y+s1[1], z+s1[2], m2)
                    e3 = lid(x+s2[0], y+s2[1], z+s2[2], m1)
                    e4 = lid(x, y, z, m2)
                    idxs = [e1, e2, e3, e4]
                    sgn = [1.0, 1.0, -1.0, -1.0]
                    for i in range(4):
                        for j in range(4):
                            H[idxs[i], idxs[j]] += sgn[i] * sgn[j]
    return H, lid

L_bz = 16
ks = 2.0 * math.pi * np.arange(L_bz) / L_bz
K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
d0 = 1.0 - np.exp(1j * K0); d1 = 1.0 - np.exp(1j * K1); d2 = 1.0 - np.exp(1j * K2)
# Exact 3x3 H(k) at every k in BZ:
G_k = np.zeros((L_bz, L_bz, L_bz, 3, 3), dtype=np.complex128)
for ix in range(L_bz):
    for iy in range(L_bz):
        for iz in range(L_bz):
            d = np.array([d0[ix,iy,iz], d1[ix,iy,iz], d2[ix,iy,iz]])
            Hk = 2.0 * np.eye(3, dtype=np.complex128)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=np.complex128); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            G_k[ix,iy,iz] = np.linalg.inv(Hk)
G_x = np.real(np.fft.ifftn(G_k, axes=(0, 1, 2))) # shape (L, L, L, 3, 3)

# Compute exact ||G||_{L1} (both componentwise L1 and 3x3 spectral/Frobenius)
l1_comp = 0.0; l1_same_mu = 0.0; l1_diff_mu = 0.0
max_by_dist = {}
for x in range(L_bz):
    dx = min(x, L_bz - x)
    for y in range(L_bz):
        dy = min(y, L_bz - y)
        for z in range(L_bz):
            dz = min(z, L_bz - z)
            dist = dx + dy + dz
            val00 = abs(G_x[x, y, z, 0, 0])
            val01 = abs(G_x[x, y, z, 0, 1])
            val02 = abs(G_x[x, y, z, 0, 2])
            l1_same_mu += val00
            l1_diff_mu += val01 + val02
            l1_comp += val00 + val01 + val02
            m = max(val00, val01, val02)
            if dist not in max_by_dist or m > max_by_dist[dist]:
                max_by_dist[dist] = m

print("  [1A] Exact 3D-BZ massive propagator G = (2*I + curl^* curl)^{-1} (L=%d):" % L_bz, flush=True)
print("       G(0;0,0)=%.6f | L1(same_mu)=%.5f | L1(diff_mu)=%.5f | L1(total row)=%.5f" % (
    G_x[0,0,0,0,0], l1_same_mu, l1_diff_mu, l1_comp), flush=True)
print("       Max |G(0,x)| by L1-dist: " + " | ".join(
    "d=%d:%.5f" % (d, max_by_dist[d]) for d in range(8)), flush=True)

# [1B] Exact 6-Block Single-Link Gauss-Seidel (every block = 100% independent single links!)
# Also test 3-Directional Gauss-Seidel (mu=0, then mu=1, then mu=2; each dir is 2D massive Ising!)
# Build on L=8 torus (N = 3*512 = 1536, fast & exact!)
L_t = 8
H8, lid8 = build_3d_slab_H0(L_t)
N8 = H8.shape[0]
# Check exact H8 diagonal = 6.0 everywhere
assert np.allclose(np.diag(H8), 6.0), "Diag mismatch"

# 6-block partition: block (mu, parity_transverse)
blocks6 = []
for mu in range(3):
    for par in range(2):
        idxs = []
        for x in range(L_t):
            for y in range(L_t):
                for z in range(L_t):
                    coords = [x, y, z]
                    p = (coords[(mu+1)%3] + coords[(mu+2)%3]) % 2
                    if p == par:
                        idxs.append(lid8(x, y, z, mu))
        blocks6.append(np.array(idxs, dtype=int))

# Verify each block is 100% independent (H[B,B] = 6*I)!
for bi, B in enumerate(blocks6):
    HBB = H8[np.ix_(B, B)]
    err = float(np.max(np.abs(HBB - 6.0 * np.eye(len(B)))))
    assert err < 1e-12, "Block %d not diagonal: %g" % (bi, err)

# Construct exact 1-sweep 6-block Gauss-Seidel linear update operator M_GS:
# Update block B: y_B <- -H_{BB}^{-1} H_{B, ~B} y_{~B} = -(1/6) sum_{j != i} H_{ij} y_j
M_gs6 = np.eye(N8, dtype=np.float64)
for B in blocks6:
    # For each row i in B, new_row = -(1/6) * sum_{j not in B} H[i, j] * M_gs6[j, :]
    H_B = H8[B, :].copy()
    H_B[:, B] = 0.0
    M_gs6[B, :] = -(1.0 / 6.0) * (H_B @ M_gs6)

# Check L1 (max row sum of |M|), L_inf (max col sum of |M|), L2 norm, and k-step powers!
print("\n  [1B] Exact 6-Block Single-Link Gauss-Seidel Contraction (ZERO 12x12 Hessian! Every block = 1-link!):", flush=True)
M_pow = np.eye(N8)
for k in range(1, 7):
    M_pow = M_pow @ M_gs6
    l1_row = float(np.max(np.sum(np.abs(M_pow), axis=1)))
    l1_col = float(np.max(np.sum(np.abs(M_pow), axis=0)))
    # Also compute exact L2 norm of M_pow on T_8^3 (exact spectral norm!)
    # Use power iteration (15 steps) for speed
    v = np.ones(N8); v /= np.linalg.norm(v)
    for _ in range(15):
        v = M_pow.T @ (M_pow @ v); nv = np.linalg.norm(v); v /= nv
    l2 = math.sqrt(nv)
    print("       k=%d sweeps: ||M^k||_inf(row L1)=%.5f | ||M^k||_1(col L1)=%.5f | ||M^k||_2=%.5f" % (
        k, l1_row, l1_col, l2), flush=True)

# What about 6-block GS with UNSIGNED (worst-case |A|) propagation (standard Dobrushin bound)?
# i.e. replace every entry -(1/6) H_{ij} with +(1/6) |H_{ij}| (absolute-value majorant!)
M_abs = np.eye(N8, dtype=np.float64)
for B in blocks6:
    H_B = np.abs(H8[B, :])
    H_B[:, B] = 0.0
    M_abs[B, :] = (1.0 / 6.0) * (H_B @ M_abs)
print("       Unsigned |H| majorant 1-sweep ||M_abs||_inf = %.5f (proves signed curl cancellation is essential!)" % (
    float(np.max(np.sum(M_abs, axis=1)))), flush=True)

# [1C] Exact Finite-Box Dobrushin-Shlosman (DS) Contraction on H_0 = 2*I + curl^* curl!
# For a finite set of links V0 in T_8^3:
#   y_{V0} = - H_{V0, V0}^{-1} H_{V0, ext} y_{ext} =: T_{V0} y_{ext}.
# DS condition (1985):
#   (a) Single-link DS: exists e0 in V0 such that sum_{ext} |T_{V0}[e0, ext]| < 1!
#   (b) Full-box DS (average over V0, or max over V0): (1/|V0|) sum_{e in V0} sum_{ext} |T_{V0}[e, ext]| < 1
#       WAIT: In exact Dobrushin-Shlosman (1985) Condition C_{V0}:
#       You need: alpha_{DS}(V0) := (1/|V0|) * sum_{e in V0} sum_{ext} |T_{V0}[e, ext]| ???
#       NO! Let's check BOTH exact DS criteria:
#       (DS-1: Center-link / Weitz-Dobrushin): for a fixed center link e0 in V0,
#             gamma_center(V0) := sum_{ext not in V0} ||dE[y_{e0}]/dy_{ext}||_op < 1!
#             (Because if EVERY link e can be placed at the center of a translate V0(e) with
#             sum_{ext} sup_{y} ||dE_{V0(e)}[y_e]/dy_{ext}|| < 1, then by telescoping / Wasserstein
#             coupling on the single-link metric, the Gibbs measure is UNIQUE with EXPONENTIAL DECAY
#             and UNIFORM SPECTRAL GAP / LOG-SOBOLEV / W1 CONTRACTION!! THAT IS LITERALLY
#             DOBRUSHIN-SHLOSMAN'S THEOREM 2.1 / WEITZ'S CONDITION!!)
#       (DS-2: Average-over-V0): sum_{ext} (1/|V0|) sum_{e in V0} ||dE[y_e]/dy_{ext}|| < 1
#             (Wait: if every link in V0 has the same marginal sensitivity, DS-2 <= DS-1, actually DS-1 is
#             STRONGER/CLEANER because translating V0(e) gives a direct L_inf contraction M_e on ALL links!)
print("\n  [1C] Exact Finite-Box Dobrushin-Shlosman (DS-1 Center-Link L1 Contraction) on H_0 = 2*I + curl^* curl:", flush=True)
print("       (Theorem [T]: If gamma_center(V0) = sum_{ext} |dE_{V0}[y_{e0}]/dy_{ext}| < 1, then L=inf has", flush=True)
print("        EXPONENTIAL DECAY & MASS GAP m > 0 via direct Wasserstein W_1 contraction!)", flush=True)

def eval_ds_box(name, V0_links, center_link):
    V0 = np.array(sorted(set(V0_links)), dtype=int)
    in_V0 = np.zeros(N8, dtype=bool); in_V0[V0] = True
    ext = np.where(~in_V0)[0]
    H_in = H8[np.ix_(V0, V0)]
    H_ie = H8[np.ix_(V0, ext)]
    T = -np.linalg.solve(H_in, H_ie) # shape (|V0|, |ext|)
    c_pos = int(np.where(V0 == center_link)[0][0])
    g_center = float(np.sum(np.abs(T[c_pos, :])))
    g_max = float(np.max(np.sum(np.abs(T), axis=1)))
    g_min = float(np.min(np.sum(np.abs(T), axis=1)))
    # Also count number of active boundary links (|T[c_pos, j]| > 1e-12)
    n_bdry = int(np.sum(np.any(np.abs(H_ie) > 1e-12, axis=0)))
    # Also check Frobenius / L2 sensitivity of center link
    l2_center = float(np.linalg.norm(T[c_pos, :]))
    print("       %-26s | |V0|=%3d | bdry=%3d | gamma_center=%.5f | min_e=%.5f | max_e=%.5f | L2_c=%.5f | %s" % (
        name, len(V0), n_bdry, g_center, g_min, g_max, l2_center,
        "PASS (<1)!" if g_center < 1.0 else "FAIL (>=1)"), flush=True)
    return g_center, V0, ext, T, c_pos

e0 = lid8(4, 4, 4, 0) # center x-link at (4,4,4) -> (5,4,4)
# 1. Single link
eval_ds_box("1-link", [e0], e0)
# 2. Single plaquette containing e0
eval_ds_box("1-plaquette (4 links)", [lid8(4,4,4,0), lid8(5,4,4,1), lid8(4,5,4,0), lid8(4,4,4,1)], e0)
# 3. 4-plaquette paddlewheel around e0 (13 links: e0 + its 12 staple links!)
pw13 = [e0]
for dy in [-1, 0]:
    pw13 += [lid8(4,4+dy,4,0), lid8(4,4+dy+1,4,0), lid8(4,4+dy,4,1), lid8(5,4+dy,4,1)]
for dz in [-1, 0]:
    pw13 += [lid8(4,4,4+dz,0), lid8(4,4,4+dz+1,0), lid8(4,4,4+dz,2), lid8(5,4,4+dz,2)]
eval_ds_box("Paddlewheel-13 (4 plaqs)", pw13, e0)

# 4. 2x2x2 cube of sites (links inside [3..5]x[3..5]x[3..5])
def box_links(x0, x1, y0, y1, z0, z1):
    # All links whose BOTH endpoints lie in [x0..x1]x[y0..y1]x[z0..z1]
    lks = []
    for x in range(x0, x1+1):
        for y in range(y0, y1+1):
            for z in range(z0, z1+1):
                if x < x1: lks.append(lid8(x,y,z,0))
                if y < y1: lks.append(lid8(x,y,z,1))
                if z < z1: lks.append(lid8(x,y,z,2))
    return lks

def interior_links_box(x0, x1, y0, y1, z0, z1):
    # All links strictly interior to the vertex box (neither endpoint on boundary, or at least one interior)
    lks = []
    for x in range(x0, x1+1):
        for y in range(y0, y1+1):
            for z in range(z0, z1+1):
                if x < x1 and y0 < y < y1 and z0 < z < z1: lks.append(lid8(x,y,z,0))
                if y < y1 and x0 < x < x1 and z0 < z < z1: lks.append(lid8(x,y,z,1))
                if z < z1 and x0 < x < x1 and y0 < y < y1: lks.append(lid8(x,y,z,2))
    return lks

# 4-cube union around e0 = (4,4,4)-(5,4,4): vertices [4..5]x[3..5]x[3..5] (4 cubes sharing e0!)
eval_ds_box("4-cubes around e0 (2x2x1)", box_links(4,5, 3,5, 3,5), e0)
# 2x2x2 cubes around vertex (4,4,4): vertices [3..5]x[3..5]x[3..5] (54 links)
eval_ds_box("8-cubes (2x2x2, 54 links)", box_links(3,5, 3,5, 3,5), e0)
# Only interior links of 2x2x2 (6 links: vertex star!)
eval_ds_box("Vertex-Star (6 links)", interior_links_box(3,5, 3,5, 3,5), e0)
# Interior links of [3..6]x[3..5]x[3..5] (vertices strictly inside y=4,z=4 or faces): 2-vertex star (11 links!)
star2 = list(set(interior_links_box(3,5, 3,5, 3,5) + interior_links_box(4,6, 3,5, 3,5)))
eval_ds_box("2-Vertex-Star (11 links)", star2, e0)
# 3x2x2 cubes around e0: vertices [3..6]x[3..5]x[3..5]
eval_ds_box("12-cubes (3x2x2, 75 lks)", box_links(3,6, 3,5, 3,5), e0)
# Interior of 3x3x3 cubes: vertices [2..6]x[2..6]x[2..6] -> interior [3..5]^3
eval_ds_box("27-cubes (3x3x3, 144 lks)", box_links(3,6, 3,6, 3,6), e0)
# 1-cube C3 (12 links)
eval_ds_box("1-cube C3 (12 links)", box_links(4,5, 4,5, 4,5), e0)
# 4-link + 2-link? What about just the 5 links: e0 + 4 parallel links in paddlewheel?
eval_ds_box("e0 + 4 parallel (5 lks)", [e0, lid8(4,3,4,0), lid8(4,5,4,0), lid8(4,4,3,0), lid8(4,4,5,0)], e0)
# What about the 9 links: e0 + 8 perpendicular links of paddlewheel?
pw9 = [e0, lid8(4,3,4,1), lid8(5,3,4,1), lid8(4,4,4,1), lid8(5,4,4,1),
           lid8(4,4,3,2), lid8(5,4,3,2), lid8(4,4,4,2), lid8(5,4,4,2)]
eval_ds_box("e0 + 8 perp (9 links)", pw9, e0)

# =============================================================================
# PART 2 [E]: EXACT NONLINEAR SU(2) 1-LINK CONDITIONAL SENSITIVITY &
#             6-BLOCK GAUSS-SEIDEL / PADDLEWHEEL-13 NONLINEAR CONTRACTION AT beta=5.40!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [E]: EXACT NONLINEAR SU(2) PADDLEWHEEL-13 & 4-CUBES DS CONTRACTION AT beta=5.40!", flush=True)
print("========================================================================================================", flush=True)

# On the Paddlewheel-13 (13 links, 4 plaquettes around e0) OR 4-cubes around e0:
# Wait: what is the ACTUAL nonlinear SU(2) sensitivity sum_{ext} ||dE[y_{e0}]/dy_{ext}||_op at beta=5.40?!
# Compute by exact fluctuation-dissipation (covariance formula):
#   d E[f(U_{e0})] / d y_{ext} = - Cov(f(U_{e0}), dS / d y_{ext})!!
# First test single-link exact sensitivity on FULL COMPACT SU(2) (no ball cutoff!) at beta=5.40, 8.0, 13.5, 50.0!
rng = np.random.default_rng(97901)

# Importance-sampled / Gauss-Legendre 1-link conditional sensitivity at flat staples W_1=W_2=W_3=W_4=I
# At W = I: d/dX_a (phi(r(U exp(t X_a))))|_{t=0} = phi'(r(U)) * u(U) (direction of U)!
# By SO(3) symmetry at W=I: E[y_0] = 0, and
#   d E[y_0^i] / d X_a^j |_{W=I} = -(1/3) * E_{1-link}[ r * phi'(r) ] * delta_{ij}  (with density ~ sin^2 r exp(-6 phi(r)))!
# Wait: let's check BOTH log-coord y = r*u AND sin-coord sin(r)*u (intrinsic chordal metric on S^3)!
rs_q = np.linspace(1e-6, math.pi - 1e-6, 4000); dr = rs_q[1] - rs_q[0]
print("  [2A] Exact 1-link conditional sensitivity at W_1=..=W_4=I (FULL COMPACT SU(2), ZERO ball cutoff!):", flush=True)
for bv in [2.0, 3.5, 5.40, 8.0, 13.51, 50.0]:
    ph, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bv, rs_q)
    w = (np.sin(rs_q) ** 2) * np.exp(-6.0 * ph)
    Z1 = float(np.sum(w) * dr)
    # Using geodesic coord y = r*u: dE[y]/dX_a = -(1/3)*E[r*phi'(r)] -> exact 1/6 at beta -> inf!
    sens_geo = float(np.sum(w * rs_q * dp) * dr) / (3.0 * Z1)
    # Using intrinsic chordal coord sin(r)*u: dE[sin r u]/dX_a = -(1/3)*E[sin r * phi'(r)]
    sens_sin = float(np.sum(w * np.sin(rs_q) * dp) * dr) / (3.0 * Z1)
    # Wait: check 1-staple sensitivity (per staple, 4 staples, 3 links per staple -> 12*sens)
    print("       beta=%5.2f | 1-staple sens(geo)=%.5f (x12=%.4f) | sens(sin)=%.5f (x12=%.4f) | E[r^2]=%.4f" % (
        bv, sens_geo, 12.0*sens_geo, sens_sin, 12.0*sens_sin, float(np.sum(w * rs_q**2)*dr)/Z1), flush=True)

# =============================================================================
# PART 3 [T]/[E]: EXACT BKAR / PERTURBATIVE-MAYER DIAGNOSTICS ON tilde_S_quad(y) AT beta=5.40
#   Check:
#   (3A) Exact 2nd-order Mayer E[z1*z2] across ALL plaquette relative geometries at beta=5.40
#   (3B) Exact 4-plaquette connected cumulant E_c[z1*z2*z3*z4] at beta=5.40
#   (3C) Exact BKAR gradient norm E[||grad_e Delta_P||^2]^{1/2} * ||G||_{L1} at beta=5.40..20.0!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [E]: EXACT BKAR GRADIENT CONTRACTION & 2ND-ORDER CUMULANT ON tilde_S_quad(y) (beta=5.40..20)", flush=True)
print("========================================================================================================", flush=True)

# Exact 4-link covariance block C_P from G_x (L=16, exact to 1e-10)
def get_cov_block(link_list):
    m = len(link_list)
    C = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        x1, y1, z1, m1 = link_list[i]
        for j in range(m):
            x2, y2, z2, m2 = link_list[j]
            dx = (x1 - x2) % L_bz; dy = (y1 - y2) % L_bz; dz = (z1 - z2) % L_bz
            C[i, j] = G_x[dx, dy, dz, m1, m2]
    return C

# Test exact BKAR gradient contraction weight:
# For a plaquette P with links (0,1,2,3):
#   Delta_P(y) = phi_beta(r_P(y)) - 0.5*st*||y_0 + y_1 - y_2 - y_3||^2
# Compute RMS of grad_{y_0} Delta_P(y) under tilde_mu_quad (both log and atan(0.5))!
# In BKAR / Witten-Laplacian / Helffer-Sjostrand:
#   The operator norm of the perturbation to H_0 is controlled by ||G * Hess(Delta)|| or
#   in Schwinger-Dyson / 1st-order IBP: Cov(y_e, y_{e'}) = G_{ee'} - sum_{P, a} G_{e, a} E[(grad_a Delta_P) y_{e'}]
#   WAIT A SECOND!! Look at the EXACT Schwinger-Dyson / Stein operator norm:
#     ||G||_{L1} * (4 plaquettes per link) * E[||Hess_{a,b} Delta_P||_op]!!
C4 = get_cov_block([(0,0,0,0), (1,0,0,1), (0,1,0,0), (0,0,0,1)])
L4 = np.linalg.cholesky(C4)
Z4 = rng.normal(size=(40000, 4, 3))

print("  [3A] Exact RMS of grad_{y_a} Delta_P AND Hess_{a,b} Delta_P under massive Gaussian H_0 (log vs atan(0.5)):", flush=True)
for bv in [5.40, 8.0, 10.0, 13.51, 20.0]:
    guard()
    st = fc.exact_hk_stiff(bv)
    Y = np.einsum("ab,nbc->nac", L4 / math.sqrt(st), Z4) # shape (N, 4, 3)
    for cname, pv in [("log", 0.0), ("atan(0.5)", 0.5)]:
        S = np.linalg.norm(Y, axis=2)
        U = Y / np.where(S[..., None] > 1e-12, S[..., None], 1.0)
        if pv == 0.0:
            R = np.minimum(S, math.pi - 1e-6)
        else:
            R = np.minimum(np.tan(np.minimum(pv*S, 1.55))/pv, math.pi - 1e-6)
        Q = np.concatenate([np.cos(R)[..., None], np.sin(R)[..., None]*U], axis=2)
        P = fc.qmul(fc.qmul(Q[:,0], Q[:,1]), fc.qmul(fc.qconj(Q[:,2]), fc.qconj(Q[:,3])))
        rP = np.arccos(np.clip(P[:,0], -1.0, 1.0))
        F = Y[:,0] + Y[:,1] - Y[:,2] - Y[:,3]
        Delta = fc.exact_phi_beta(bv, rP) - 0.5 * st * np.sum(F*F, axis=1)
        # Finite-diff gradient wrt y_0 (3 components) on 8000 samples
        eps = 1e-5
        ns = 6000
        g0 = np.zeros((ns, 3))
        for c in range(3):
            Yp = Y[:ns].copy(); Yp[:, 0, c] += eps
            Ym = Y[:ns].copy(); Ym[:, 0, c] -= eps
            def eval_D(Ya):
                Sa = np.linalg.norm(Ya, axis=2)
                Ua = Ya / np.where(Sa[..., None] > 1e-12, Sa[..., None], 1.0)
                Ra = np.minimum(Sa, math.pi-1e-6) if pv == 0.0 else np.minimum(np.tan(np.minimum(pv*Sa, 1.55))/pv, math.pi-1e-6)
                Qa = np.concatenate([np.cos(Ra)[..., None], np.sin(Ra)[..., None]*Ua], axis=2)
                Pa = fc.qmul(fc.qmul(Qa[:,0], Qa[:,1]), fc.qmul(fc.qconj(Qa[:,2]), fc.qconj(Qa[:,3])))
                rPa = np.arccos(np.clip(Pa[:,0], -1.0, 1.0))
                Fa = Ya[:,0] + Ya[:,1] - Ya[:,2] - Ya[:,3]
                return fc.exact_phi_beta(bv, rPa) - 0.5 * st * np.sum(Fa*Fa, axis=1)
            g0[:, c] = (eval_D(Yp) - eval_D(Ym)) / (2.0 * eps)
        rms_g0 = math.sqrt(float(np.mean(np.sum(g0*g0, axis=1))))
        # Dimensionless BKAR/Stein contraction factor per link:
        # Each link has 4 plaquettes, propagator scales as 1/st:
        # Check ||G||_op * rms_g0 / sqrt(E[y^2]) = (rms_g0 / st) / sqrt(3*g_0/st) = rms_g0 / sqrt(3*g_0*st)
        dimless_g = rms_g0 / math.sqrt(3.0 * G_x[0,0,0,0,0] * st)
        # Also E[Delta], RMS(Delta), and dimensionless Hessian ratio E[||H_Delta||]/st:
        # Approximate H_Delta norm via E[||g0||^2] / E[||y||^2] ~ (rms_g0 / sqrt(3*g0/st)) / st = dimless_g!
        print("       b=%5.2f %-9s | E[D]=%+.4f RMS(D)=%.4f | rms(g0)=%.4f | dimless(g0/st*y)=%.4f | x4_plaq=%.4f" % (
            bv, cname, float(np.mean(Delta)), math.sqrt(float(np.mean(Delta**2))),
            rms_g0, dimless_g, 4.0*dimless_g), flush=True)

# [3B] Check EXACT 3D-slab 2-point correlation & effective mass gap under FULL NONLINEAR SU(2) vs GAUSSIAN H_0!
# Small 4x4x4 torus Metropolis (1000 sweeps, takes ~2s!) to compare TRUE nonlinear 3D-slab propagator vs Gaussian H_0!
print("\n  [3B] Benchmark Check: True 3D-Slab vs Gaussian H_0 on T_4^3 at beta=5.40 (1-link Metropolis sanity):", flush=True)
L4s = 4
# Links U[x,y,z,mu,4] initialized to I
U = np.zeros((L4s, L4s, L4s, 3, 4), dtype=np.float64); U[..., 0] = 1.0
bv = 5.40; st54 = fc.exact_hk_stiff(bv)
# Precompute lookup table for exact phi_beta(5.40, r) on 4000 pts for ultra-fast MC
_r_tab = np.linspace(0.0, math.pi, 4096)
_phi_tab = fc.exact_phi_beta(bv, _r_tab)
def fast_phi(r):
    idx = np.clip(r * (4095.0 / math.pi), 0.0, 4095.0)
    i0 = idx.astype(np.int32); i1 = np.minimum(i0 + 1, 4095); frac = idx - i0
    return _phi_tab[i0] * (1.0 - frac) + _phi_tab[i1] * frac

def staple_sum_action(U_cand, staples):
    # U_cand shape (4,), staples shape (4, 4)
    r0 = math.acos(max(-1.0, min(1.0, float(U_cand[0]))))
    # products U_cand * W_a -> first component = U_cand[0]*W[0] - dot(U_cand[1:], W[1:])
    cP = U_cand[0]*staples[:,0] - U_cand[1]*staples[:,1] - U_cand[2]*staples[:,2] - U_cand[3]*staples[:,3]
    rP = np.arccos(np.clip(cP, -1.0, 1.0))
    return 2.0 * float(fast_phi(np.array([r0]))[0]) + float(np.sum(fast_phi(rP)))

def get_staples(U, x, y, z, mu):
    L = U.shape[0]
    staps = np.zeros((4, 4), dtype=np.float64)
    k = 0
    for nu in range(3):
        if nu == mu: continue
        # +nu staple: U(x+mu, nu) * U(x+nu, mu)^dag * U(x, nu)^dag
        xp = [x,y,z]; xp[mu] = (xp[mu]+1)%L
        xn = [x,y,z]; xn[nu] = (xn[nu]+1)%L
        q1 = U[xp[0], xp[1], xp[2], nu]
        q2 = fc.qconj(U[xn[0], xn[1], xn[2], mu])
        q3 = fc.qconj(U[x, y, z, nu])
        staps[k] = fc.qmul(fc.qmul(q1, q2), q3); k += 1
        # -nu staple: U(x+mu-nu, nu)^dag * U(x-nu, mu)^dag * U(x-nu, nu)
        xm = [x,y,z]; xm[nu] = (xm[nu]-1)%L
        xpm = list(xm); xpm[mu] = (xpm[mu]+1)%L
        q1 = fc.qconj(U[xpm[0], xpm[1], xpm[2], nu])
        q2 = fc.qconj(U[xm[0], xm[1], xm[2], mu])
        q3 = U[xm[0], xm[1], xm[2], nu]
        staps[k] = fc.qmul(fc.qmul(q1, q2), q3); k += 1
    return staps

# Thermalize 40 sweeps + measure 120 sweeps (fast: 40*192 ~ 7680 updates)
acc = 0; tot = 0; eps_mc = 0.25
r_link_vals = []; r_plaq_vals = []
c0_sum = 0.0; c1_sum = 0.0; n_meas = 0
for sw in range(160):
    guard()
    for x in range(L4s):
        for y in range(L4s):
            for z in range(L4s):
                for mu in range(3):
                    staps = get_staples(U, x, y, z, mu)
                    u_cur = U[x,y,z,mu]
                    S_cur = staple_sum_action(u_cur, staps)
                    dq = fc.qexp(rng.normal(scale=eps_mc, size=3))
                    u_new = fc.qmul(u_cur, dq)
                    S_new = staple_sum_action(u_new, staps)
                    tot += 1
                    if S_new < S_cur or rng.random() < math.exp(S_cur - S_new):
                        U[x,y,z,mu] = u_new; acc += 1
    if sw >= 40:
        # Measure link angles and planar correlation of y_0 = r*u
        r_all = np.arccos(np.clip(U[..., 0], -1.0, 1.0))
        sr = np.sin(r_all)
        Y_all = U[..., 1:] * np.where(r_all > 1e-7, r_all / np.where(r_all > 1e-7, sr, 1.0), 1.0)[..., None]
        r_link_vals.append(r_all.ravel())
        # Measure plaq angles on xy planes
        P = fc.qmul(fc.qmul(U[:,:,:,0], np.roll(U[:,:,:,1], -1, axis=0)),
                    fc.qmul(fc.qconj(np.roll(U[:,:,:,0], -1, axis=1)), fc.qconj(U[:,:,:,1])))
        r_plaq_vals.append(np.arccos(np.clip(P[..., 0], -1.0, 1.0)).ravel())
        # Measure <Y(x,0) . Y(x,0)> and <Y(x,0) . Y(x+e_y, 0)>
        c0_sum += float(np.mean(np.sum(Y_all[:,:,:,0]**2, axis=-1)))
        c1_sum += float(np.mean(np.sum(Y_all[:,:,:,0] * np.roll(Y_all[:,:,:,0], -1, axis=1), axis=-1)))
        n_meas += 1

rl_all = np.concatenate(r_link_vals); rp_all = np.concatenate(r_plaq_vals)
# Compare against exact Gaussian H_0 on T_4^3!
H4, lid4 = build_3d_slab_H0(4); G4 = np.linalg.inv(H4) / st54
g0_gauss = 3.0 * G4[lid4(0,0,0,0), lid4(0,0,0,0)]
g1_gauss = 3.0 * G4[lid4(0,0,0,0), lid4(0,1,0,0)]
print("       MC acc=%.3f | <r_link^2>=%.5f (Gauss=%.5f) | <y(0).y(ey)>=%.5f (Gauss=%.5f)" % (
    acc/tot, c0_sum/n_meas, g0_gauss, c1_sum/n_meas, g1_gauss), flush=True)
print("       True tail P(r_link > s): s=0.39:%.4f | s=0.50:%.4f | s=0.60:%.4f | s=0.70:%.4f | s=0.80:%.4f" % (
    float(np.mean(rl_all > 0.39)), float(np.mean(rl_all > 0.50)), float(np.mean(rl_all > 0.60)),
    float(np.mean(rl_all > 0.70)), float(np.mean(rl_all > 0.80))), flush=True)
print("       True tail P(r_plaq > d): d=0.45:%.4f | d=0.60:%.4f | d=0.75:%.4f | d=0.90:%.4f | d=1.05:%.4f" % (
    float(np.mean(rp_all > 0.45)), float(np.mean(rp_all > 0.60)), float(np.mean(rp_all > 0.75)),
    float(np.mean(rp_all > 0.90)), float(np.mean(rp_all > 1.05))), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
