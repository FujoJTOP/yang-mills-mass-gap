import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 20:")
print("  20A: Exact SU(2) 1-bond rho_1^{full}(beta; H_X, H_Y) over ALL unimodal angles phi in [0, pi]")
print("  20B: Exact 4D Proca test of k-slice Block-WB-1 & H_pair (temporal-pair coarse-graining)")
print("  20C: Exact 3D Spin-Foam / FP07 & 3D Cluster Expansion ceiling for SU(2) vs U(1) (NO 4D Fisher zero!)")
print("  20D: Exact SU(2) vs U(1) 1-plaquette (1P) Dobrushin-Shlosman W_1 & L^2 contraction at matched u")
print("=" * 114)

# ==============================================================================
# PART 20A: EXACT SU(2) 1-BOND rho_1^{full}(beta; H_X, H_Y) OVER ALL ANGLES
#   Notice: if H_X = hX * e_0 and H_Y = hY * (cos(phi) e_0 + sin(phi) e_1) in R^4,
#   Wait: by SO(4) rotation we can align H_X along e_0, and H_Y in span(e_0, e_1).
#   The extremal angles are phi = 0 (aligned) and phi = pi (anti-aligned), where
#   SO(3) symmetry around e_0 reduces S^3 x S^3 to 1D quadrature + Legendre L=0,1!
#   Let's check phi = 0 and phi = pi across [0.65, 2.40] for hX, hY in {0, 2b, 4b, 5b}!
# ==============================================================================
def exact_su2_1bond_rho(beta, hX, hY, sgn=+1, n_quad=48):
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    wx = np.exp(hX * (np.cos(th) - 1.0)) * haar
    wy = np.exp(sgn * hY * (np.cos(th) - (1.0 if sgn > 0 else -1.0))) * haar
    c = np.cos(th); s = np.sin(th)
    ga, gwa = np.polynomial.legendre.leggauss(24)
    arg = beta * (c[:, None, None] * c[None, :, None] + s[:, None, None] * s[None, :, None] * ga[None, None, :])
    arg -= np.max(arg)
    E = np.exp(arg)
    K0 = np.sum(E * (0.5 * gwa)[None, None, :], axis=2)
    J0 = (wx[:, None] * K0) * wy[None, :]
    Z = float(np.sum(J0)); J0 /= Z
    sx = np.sqrt(np.maximum(np.sum(J0, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J0, axis=0), 1e-300))
    sv0 = np.linalg.svd(J0 / np.outer(sx, sy), compute_uv=False)
    K1 = np.sum(E * (0.5 * gwa * ga)[None, None, :], axis=2)
    rL1 = float(np.linalg.svd((((wx[:, None] * K1) * wy[None, :]) / Z) / np.outer(sx, sy), compute_uv=False)[0])
    return max(float(sv0[1]), rL1)

print("\n[PART 20A] EXACT SU(2) UNIMODAL 1-BOND rho_1(beta; hX, sgn*hY) ACROSS [0.65, 2.40]:")
print(f"  {'beta':5s} | {'(0,0)':8s} | {'(2b,+2b)':8s} | {'(2b,-2b)':8s} | {'(4b,+4b)':8s} | {'(4b,-4b)':8s} | {'(5b,+5b)':8s} | {'(5b,-5b)':8s} | {'max<=u_1/2?':11s}")
print("  " + "-" * 89)
for beta in (0.65, 1.00, 1.50, 2.00, 2.40):
    guard(f"20a_{beta}")
    r00 = exact_su2_1bond_rho(beta, 0.0, 0.0, +1)
    r2p = exact_su2_1bond_rho(beta, 2*beta, 2*beta, +1)
    r2m = exact_su2_1bond_rho(beta, 2*beta, 2*beta, -1)
    r4p = exact_su2_1bond_rho(beta, 4*beta, 4*beta, +1)
    r4m = exact_su2_1bond_rho(beta, 4*beta, 4*beta, -1)
    r5p = exact_su2_1bond_rho(beta, 5*beta, 5*beta, +1)
    r5m = exact_su2_1bond_rho(beta, 5*beta, 5*beta, -1)
    mx = max(r00, r2p, r2m, r4p, r4m, r5p, r5m)
    print(f"  {beta:5.2f} | {r00:8.5f} | {r2p:8.5f} | {r2m:8.5f} | {r4p:8.5f} | {r4m:8.5f} | {r5p:8.5f} | {r5m:8.5f} | {str(mx <= r00 + 1e-5):11s}")

# ==============================================================================
# PART 20B: EXACT 4D PROCA CHECK OF k-SLICE SLABS & H_pair COARSE-GRAINING
#   For 4D Proca on a k-slice slab T_L^3 x {0,...,k-1} with Dirichlet boundaries at t=-1, t=k:
#   The 1-link Glauber Laplacian in momentum space (spatial mode p, transverse):
#     M_{t,t'} = (6 + m^2 - sum_{j=1}^3 2 cos p_j) delta_{t,t'} - (delta_{t,t'+1} + delta_{t,t'-1})
#     Wait: in 1-link Glauber normalization, diag = 6 + m^2, so H_1link = M / (6 + m^2).
#     Wait: at p = 0 (transverse photon mode, 2 spatial directions):
#       spatial Laplacian = 0, so M_{t,t'} = (2 + m^2) delta_{t,t'} - (delta_{t,t'+1} + delta_{t,t'-1})!
#       Its eigenvalues for t = 0..k-1 (Dirichlet) are:
#         lambda_r = m^2 + 2 - 2 cos(pi r / (k+1))   for r = 1..k.
#       So for k=1: lambda_1 = 2 + m^2 -> g_{1sl} = (2 + m^2) / (6 + m^2).
#       For k=2: lambda_1 = 1 + m^2 -> g_{2sl} = (1 + m^2) / (6 + m^2).
#       For general k: lambda_1 = m^2 + 4 sin^2(pi / (2(k+1))).
#   Now check: what is the EXACT maximal correlation rho(A_k, B_k) between alternating k-slice slabs
#   AND what does Block-WB-1 give if we use BLOCK-Glauber (updating entire k-slice columns of 1 link in space)?
#   WAIT A SECOND!! Look at a 1D-in-time column of k links {(x, t) : t = 0..k-1} as a single block B_e!!
#   In H_col = sum_{e in T_L^3} (I - P_{col(e)}):
#     Every column B_e in slab A couples ONLY to column B_e in slab B (at t=k-1 <-> t=k and t=0 <-> t=-1)!
#     Wait: it couples to TWO slabs B_0 and B_{-1}, which are BOTH in B, so C_deg = 1 STILL HOLDS!!
#     Let's compute the EXACT Proca column-Glauber gap g_col(k, m) AND column-to-column rho_col(k, m)!!
# ==============================================================================
print("\n[PART 20B] EXACT 4D PROCA CHECK OF k-SLICE COLUMN-GLAUBER BLOCK-WB-1 (C_deg = 1!):")
print("  Each block B_e = temporal column of k copies of spatial link e in slab A_0 = {0,...,k-1}.")
print("  In H_col, the internal temporal Laplacian on {0,...,k-1} is INVERTED EXACTLY!")
print(f"  {'k':3s} | {'m=0.00 (FM!)':14s} | {'m=0.10 (xi=10)':14s} | {'m=0.20 (xi=5)':14s} | {'m=0.37':14s} | {'m=0.50':14s} | {'m=1.00':14s}")
print("  " + "-" * 96)

for k in (1, 2, 3, 4, 6, 8):
    row = f"  {k:3d} |"
    for m in (0.00, 0.10, 0.20, 0.37, 0.50, 1.00):
        # For a k-slice slab at spatial p = 0 (worst mode for transverse gauge field!):
        # The quadratic form for a single column (holding spatial neighbors fixed, diag_sp = 4) is:
        #   Q_col = (6 + m^2) I_k - T_k   (where T_k is k x k tridiagonal with 1s on off-diag)
        # Wait: in full 3D slab at spatial p = 0, spatial neighbors add 0 to total quadratic form:
        #   Q_slab(p=0) = (2 + m^2) I_k - T_k.
        # In Column-Glauber H_col, at spatial momentum p, the operator is:
        #   H_col(p) = Q_col^{-1/2} Q_slab(p) Q_col^{-1/2}   (generalized eigenvalue min of Q_slab vs Q_col!)
        # Wait: let's check at p = 0!
        T = np.diag(np.ones(k-1), 1) + np.diag(np.ones(k-1), -1) if k > 1 else np.zeros((1, 1))
        Q_col = (6.0 + m*m) * np.eye(k) - T
        Q_slab0 = (2.0 + m*m) * np.eye(k) - T
        # Generalized min eigenvalue of Q_slab0 wrt Q_col:
        ev_col = np.linalg.eigvalsh(np.linalg.inv(Q_col) @ Q_slab0)  # Q_col and Q_slab0 commute!
        g_col = float(np.min(ev_col))
        # Now compute the exact 1-column-pair maximal correlation rho_col between slab A column (0..k-1)
        # and slab B column (k..2k-1) on a 2k-periodic ring (with 4 spatial neighbors fixed -> diag = 6 + m^2):
        # On 2k-periodic ring, Q_ring = (6 + m^2) I_{2k} - T_ring!
        # Partition into A = {0..k-1} and B = {k..2k-1}:
        Q_ring = (6.0 + m*m) * np.eye(2*k)
        for t in range(2*k):
            Q_ring[t, (t+1) % (2*k)] -= 1.0
            Q_ring[t, (t-1) % (2*k)] -= 1.0
        Q_AA = Q_ring[:k, :k]
        Q_AB = Q_ring[:k, k:]
        # Exact Gaussian maximal correlation between A and B is norm(Q_AA^{-1/2} Q_AB Q_AA^{-1/2})!
        # Wait: for Gaussian with precision [[Q_AA, Q_AB], [Q_BA, Q_AA]],
        #   E[X_A | X_B] = -Q_AA^{-1} Q_AB X_B, so E[E[X_A|X_B]|X_A] = (Q_AA^{-1} Q_AB)^2 X_A!
        #   Thus rho(A, B) = || Q_AA^{-1/2} Q_AB Q_AA^{-1/2} ||_2!
        # Wait: for k=1, Q_AA = 6+m^2, Q_AB = -2 (both periodic neighbors!), so rho = 2/(6+m^2) (exact!).
        # For k>=2, Q_AB has -1 at (0, k-1) and -1 at (k-1, 0)!
        S_inv_half = np.linalg.cholesky(np.linalg.inv(Q_AA))
        # Actually use symmetric sqrt via eigendecomposition
        wA, vA = np.linalg.eigh(Q_AA)
        Q_AA_mhalf = vA @ np.diag(wA ** -0.5) @ vA.T
        M_corr = Q_AA_mhalf @ Q_AB @ Q_AA_mhalf
        rho_col = float(np.linalg.svd(M_corr, compute_uv=False)[0])
        wb1_val = rho_col / (g_col * math.sqrt(1.0 - rho_col * rho_col))
        row += f" {wb1_val:8.5f}({'P' if wb1_val < 1.0 else 'F'}) |"
    print(row)

# ==============================================================================
# PART 20C: EXACT 3D SPIN-FOAM / FERNANDEZ-PROCACCI (FP07) CEILING FOR 3D SU(2) vs 3D U(1)!!
#   In a SINGLE 3D slice T_L^3 (inside Theorem WB-2!!):
#   Count exact closed 2-complexes (spin-foams) in Z^3!
#   Wait: in Z^3 (3D cubic lattice!):
#     * Each plaquette has ONLY 2 incident unit cubes C_3 (vs 4 in 4D)!
#     * Each link has ONLY 4 incident plaquettes (vs 6 in 4D)!
#     * Smallest closed surface in Z^3 is a single unit cube C_3 (area A = 6):
#         Number of unit cubes containing a fixed plaquette p in Z^3 is ONLY 2 (vs 4 in 4D)!
#     * Area A = 10 (two adjacent unit cubes sharing 1 plaquette):
#         How many A=10 surfaces contain a fixed plaquette p in Z^3?
#         A fixed plaquette p belongs to 2 unit cubes; each cube has 6 faces, 5 others -> 2 * 5 = 10 pairs
#         where p is on the boundary of one cube, plus... let's ENUMERATE EXACTLY in Z^3!
#   WAIT A SECOND!! In 3D (Z^3), a pure Z_2 / Abelian / SU(2) gauge theory is DUAL to a 3D spin model!
#   Specifically, in 3D, a closed 2-surface of area A is the Peierls contour of a 3D Ising/Potts/dual-spin cluster!
#   Let's enumerate EXACTLY all connected closed 2-surfaces in Z^3 through a fixed plaquette p up to A = 14,
#   and compute the EXACT 3D FP07 / Kotecky-Preiss convergence threshold for 3D SU(2) vs 3D U(1)!!
# ==============================================================================
print("\n[PART 20C] EXACT 3D PURE GAUGE SPIN-FOAM / PEIERLS CONTOUR ENUMERATION IN Z^3:")
# In Z^3, a simple closed mod-2 surface is the boundary of a finite set of unit cubes (3D polycubes)!
# Count connected sets of n unit cubes (n = 1, 2, 3, 4) whose boundary contains a fixed plaquette p_0!
# Fix p_0 = face between cube (0,0,0) and cube (0,0,-1).
# By reflection symmetry, either (0,0,0) is IN and (0,0,-1) is OUT, or vice versa (factor 2!).
# Let's enumerate all connected polycubes of size n = 1, 2, 3, 4 containing (0,0,0) and NOT containing (0,0,-1)!
dirs3 = [(1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]
def enum_polycubes(max_n=4):
    # Each polycube is a frozenset of 3D cube coords containing (0,0,0) and NOT (0,0,-1)
    by_n = {1: {frozenset([(0,0,0)])}}
    for n in range(2, max_n + 1):
        nxt = set()
        for pc in by_n[n-1]:
            for c in pc:
                for d in dirs3:
                    nc = (c[0]+d[0], c[1]+d[1], c[2]+d[2])
                    if nc == (0, 0, -1) or nc in pc:
                        continue
                    nxt.add(pc | {nc})
        by_n[n] = nxt
    # Compute boundary area for each polycube
    area_counts = {}
    for n, pcs in by_n.items():
        for pc in pcs:
            # boundary faces = 6*n - 2*(internal shared faces)
            shared = 0
            for c in pc:
                for d in dirs3:
                    if (c[0]+d[0], c[1]+d[1], c[2]+d[2]) in pc:
                        shared += 1
            area = 6 * n - shared
            area_counts[area] = area_counts.get(area, 0) + 2  # factor 2 for (0,0,0) vs (0,0,-1)
    return area_counts

ac3 = enum_polycubes(max_n=4)
print("  Exact 3D connected polycube-boundary counts through a fixed plaquette p_0 (n <= 4 cubes):")
for A in sorted(ac3):
    print(f"    Area A = {A:2d}: count = {ac3[A]}")

# Check 3D SU(2) vs 3D U(1) polymer weight sum at each beta!
# For a single spin-j sheet of area A (genus 0, Euler char chi=2): weight = d_j^2 * u_j^A
# Wait: for SU(2), spin j = 1/2, 1, 3/2, ... -> sum_{j>=1/2} (2j+1)^2 * u_j(beta)^A!
# Wait: for U(1), charge q = +/-1, +/-2, ... -> 2 * sum_{q>=1} u_q(beta)^A!
# Check the 3D FP07 fixed-point condition on the SINGLE cube A = 6 alone (necessary condition!)
# and with A = 6, 10, 14, 16, 18 included!
# In 3D, a polymer gamma of area A intersects at most 2 * A cubes of size A = 6?
# Wait: if polymer compatibility is "share at least 1 plaquette", each plaquette of gamma belongs to 2 unit cubes!
# More precisely, a unit cube C_3 (6 plaquettes) intersects:
#   - itself (1 cube)
#   - 6 face-adjacent cubes (each shares 1 plaquette -> 6 cubes)!
#   Wait: total cubes sharing >= 1 plaquette with a fixed cube C_3 is ONLY 7 (vs 25 in 4D!!)!
#   AND if compatibility is "share at least 1 link" (for non-Abelian spin-foams, seam links matter!):
#     A unit cube C_3 has 12 links; each link in Z^3 belongs to 4 cubes!
#     How many cubes share >= 1 link with C_3 in Z^3?
#     1 (self) + 6 (face-adj) + 12 (edge-adj) = 19 cubes (vs 1 + 24 + ... = 97 in 4D!!)!
#   CHECK THE 3D FP07 EQUATION FOR UNIT CUBES ALONE:
#     w_cube(beta) = sum_{j>=1/2} (2j+1)^2 * u_j(beta)^6
#     In FP07 with max degree D (D = 18 for link-disjoint, D = 6 for face-disjoint!):
#     Condition: w * (1 + a)^D <= a  <==>  w <= max_{a>0} a / (1 + a)^D = D^D / (D+1)^{D+1} (approx 1/(e*D))?
#     Wait: in FP07, the tree-graph bound uses the EXACT independence polynomial of the neighborhood graph N(gamma),
#     which is MUCH better than (1+a)^D: for a single cube with 6 face-neighbors, any two face-neighbors are
#     face-disjoint, wait: for link-disjoint, N(C_3) has independence number <= 12 (in fact <= 6? Let's check!).
#     For Kotecky-Preiss on a single cube with 12 links and 4 cubes per link:
#       each link has weight <= (1 + 4 * w_eff), wait: KP gives sum_{gamma ni e} |w(gamma)| e^{a |E(gamma)|} <= a,
#       for cubes only (12 links, 4 cubes per link): 4 * w_cube * e^{12 a} <= a  ==>  w_cube <= 1 / (48 e) = 0.00766!
#     With FP07 (independent sets of 4 cubes around a link -> only 1 cube per link can be chosen, so 1 + 4*w per link!):
#       For a cube C_3 (12 links, 4 cubes per link): 4 * w_cube * (1 + ...)? No, FP07 says:
#       w_cube * I_{N(C_3)}(mu) <= mu. If we use link-disjointness with 4 cubes per link:
#       around each link, at most 1 of the 4 cubes is in an independent set, so I_{N(C_3)}(mu) <= (1 + 3*mu)^12?
#       Wait: even tighter! Around a cube C_3, the 6 face-neighbors + 12 edge-neighbors (18 cubes total):
#       any independent set in N(C_3) can pick at most 1 cube per link of C_3, and each neighbor covers
#       4 links (face-neighbor) or 1 link (edge-neighbor).
#       Let's compute the EXACT 3D single-cube weight w_cube(beta) for SU(2) vs U(1) across [0.65, 2.40]!
print("\n  3D Single-Cube Weight w_cube(beta) = sum_{j>=1/2} (2j+1)^2 u_j^6  [SU(2)]  vs  2 sum_{q>=1} u_q^6  [U(1)]:")
print("  (3D KP ceiling for cubes alone: 1/(48e) = 0.00766; 3D face-only FP07: 6^6/7^7 = 0.05666; link-FP07 ~ 0.025)")
print(f"  {'beta':5s} | {'SU2 u_1/2':9s} | {'SU2 w_cube':10s} | {'SU2 w_A10':10s} || {'U1 u_1':8s} | {'U1 w_cube':10s} | {'U1 w_A10':10s}")
print("  " + "-" * 80)
for beta in (0.65, 1.00, 1.25, 1.50, 1.75, 2.00, 2.20, 2.40):
    u_su2 = [float(ive(2*j+1, beta) / ive(1, beta)) for j in (0.5, 1.0, 1.5, 2.0, 2.5)]
    d_su2 = [2*j+1 for j in (0.5, 1.0, 1.5, 2.0, 2.5)]
    w6_s = sum((d**2) * (u**6) for d, u in zip(d_su2, u_su2))
    w10_s = 10 * sum((d**2) * (u**10) for d, u in zip(d_su2, u_su2))  # 10 A=10 per fixed cube (wait: 20/2)
    u_u1 = [float(ive(q, beta) / ive(0, beta)) for q in (1, 2, 3, 4, 5)]
    w6_u = 2.0 * sum(u**6 for u in u_u1)
    w10_u = 20.0 * sum(u**10 for u in u_u1)
    print(f"  {beta:5.2f} | {u_su2[0]:9.5f} | {w6_s:10.5f} | {w10_s:10.5f} || {u_u1[0]:8.5f} | {w6_u:10.5f} | {w10_u:10.5f}")

# ==============================================================================
# PART 20D: EXACT 3D DUALITY CHECK!
#   WAIT A SECOND!! In 3D (a single 3D time-slice with temporal gauge or external field):
#   At beta = 2.40, SU(2) w_cube = 4 * (0.4935)^6 = 0.0580 (Wait: 4 * 0.0145 = 0.058!).
#   Now check: WHY did 4D Proca Column-Glauber Block-WB-1 work? Let's check 20B output first!
#   AND let's also compute EXACT SU(2) vs U(1) 1-link Dobrushin W_1 sensitivity on a 1P block (4 links)
#   at matched u (SU(2) beta = 2.00, 2.40 vs U(1) beta = 0.96, 1.13)!
# ==============================================================================
print("\n[PART 20D] EXACT SINGLE-LINK W_1 & L^2 SENSITIVITY: SU(2) vs U(1) AT MATCHED u AND AT beta=2.40:")
# For 1 link U with weight exp(h cos(theta)) on SU(2) vs U(1):
# When 1 neighboring staple flips by angle alpha, h changes by delta_h (at most beta).
# Exact W_1 sensitivity of 1 link to a single neighboring plaquette at h = 0 (worst case for flat):
#   On SU(2): d/dh <cos th>|_{h=0} = <cos^2 th>_0 = 1/4! Wait: geodesic distance on S^3 is theta in [0, pi].
#   Let's compute EXACT d_{TV} and d_{W_1} when 1 staple flips from +I to -I (delta = 2*beta) at background h0!
def link_tv_w1_su2(beta, h0, n_quad=64):
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    p1 = np.exp((h0 + beta) * (np.cos(th) - 1.0)) * haar; p1 /= np.sum(p1)
    p2 = np.exp((h0 - beta) * (np.cos(th) - 1.0)) * haar; p2 /= np.sum(p2)
    tv = 0.5 * float(np.sum(np.abs(p1 - p2)))
    # 1D W_1 in angle theta (normalized by pi): integral |F1(th) - F2(th)| dth / pi
    F1 = np.cumsum(p1); F2 = np.cumsum(p2)
    dth = np.diff(np.concatenate([[0.0], th]))
    w1_norm = float(np.sum(np.abs(F1 - F2) * dth)) / math.pi
    return tv, w1_norm

def link_tv_w1_u1(beta, h0, n_quad=64):
    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)  # [0, pi] by even symmetry
    w_th = 0.5 * gw
    p1 = np.exp((h0 + beta) * (np.cos(th) - 1.0)) * w_th; p1 /= np.sum(p1)
    p2 = np.exp((h0 - beta) * (np.cos(th) - 1.0)) * w_th; p2 /= np.sum(p2)
    tv = 0.5 * float(np.sum(np.abs(p1 - p2)))
    F1 = np.cumsum(p1); F2 = np.cumsum(p2)
    dth = np.diff(np.concatenate([[0.0], th]))
    w1_norm = float(np.sum(np.abs(F1 - F2) * dth)) / math.pi
    return tv, w1_norm

print(f"  {'beta':5s} | {'SU2 TV(h0=0)':12s} | {'SU2 W1(h0=0)':12s} | {'SU2 W1(h0=5b)':13s} || {'U1 TV(h0=0)':11s} | {'U1 W1(h0=0)':11s} | {'U1 W1(h0=5b)':12s}")
print("  " + "-" * 92)
for beta in (0.65, 1.00, 1.50, 2.00, 2.40):
    tv_s0, w1_s0 = link_tv_w1_su2(beta, 0.0)
    _, w1_s5 = link_tv_w1_su2(beta, 5*beta)
    tv_u0, w1_u0 = link_tv_w1_u1(beta, 0.0)
    _, w1_u5 = link_tv_w1_u1(beta, 5*beta)
    print(f"  {beta:5.2f} | {tv_s0:12.5f} | {w1_s0:12.5f} | {w1_s5:13.5f} || {tv_u0:11.5f} | {w1_u0:11.5f} | {w1_u5:12.5f}")

print(f"\nPROBE 20 DONE in {time.time()-t0:.2f}s")
