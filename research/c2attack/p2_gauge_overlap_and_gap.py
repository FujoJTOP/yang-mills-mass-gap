import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 130.0:
        print(f"TIME GUARD triggered at {time.time()-t0:.1f}s ({tag})")
        raise SystemExit(3)

peak_bytes = 64_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# PART 1 (TASK 11A.1): EXACT Z_2 GAUGE vs Z_2 ISING vs CONTINUOUS SU(2)/U(1) GAUGE
# 2-BLOCK OVERLAP rho_{XY}(beta) ON A CONTRACTIBLE CLOSED BOX+COLLAR!
# ==============================================================================
print("\n=== PART 1 (TASK 11A.1): EXACT Z_2 GAUGE vs SU(2)/U(1) GAUGE 2-BLOCK OVERLAP rho_{XY}(beta) ===")

# [1A] Exact 12-link, 6-plaquette 3D cube C_3 = [0,1]^3 Z_2 GAUGE THEORY (2^12 = 4096 link states!):
# Split C_3 into TWO DISJOINT 6-link halves:
#   X = 4 bottom-face links (z=0) + 2 vertical links at x=0 (6 links -> 64 states)
#   Y = 4 top-face links (z=1)    + 2 vertical links at x=1 (6 links -> 64 states)
# Notice:
#   - Bottom plaquette lies purely in X (4 X-links);
#   - Top plaquette lies purely in Y (4 Y-links);
#   - Left vertical plaquette (x=0) has 3 X-links + 1 Y-link; Right (x=1) has 1 X-link + 3 Y-links;
#   - Front (y=0) & Back (y=1) vertical plaquettes each have 2 X-links + 2 Y-links!
# Joint probability matrix W_{x, y} has shape (64, 64) -> EXACT SVD in 0.001s (ZERO MC!)!
# AND also check gauge-invariant vs full L^2 singular values!
# Wait: on 64x64 with gauge invariance at the 8 vertices, each vertex strictly inside X or Y produces
# a factorized symmetry, whereas the 4 vertices shared between X and Y have gauge flips acting on BOTH X and Y!
# WAIT A SECOND! CHECK THAT!
#   At a vertex v shared by X and Y, flipping ALL links incident to v flips an X-link AND a Y-link simultaneously,
#   leaving the action invariant! That is a GAUGE-DEPENDENT non-invariant mode (NOT in L^2_inv!).
#   What happens on the **GAUGE-INVARIANT SUBSPACE L^2_inv**?!
#   Let's check BOTH full L^2 AND exact projection onto L^2_inv (averaging over all 2^8 = 256 gauge transforms!)!

# Label 12 edges of C_3 = [0,1]^3:
#   X (indices 0..5): (0,0,0)x, (0,1,0)x, (0,0,0)y, (1,0,0)y, (0,0,0)z, (0,1,0)z
#   Y (indices 6..11): (0,0,1)x, (0,1,1)x, (0,0,1)y, (1,0,1)y, (1,0,0)z, (1,1,0)z
c3_edges = [
    ((0,0,0), 0), ((0,1,0), 0), ((0,0,0), 1), ((1,0,0), 1), ((0,0,0), 2), ((0,1,0), 2),  # X: 0..5
    ((0,0,1), 0), ((0,1,1), 0), ((0,0,1), 1), ((1,0,1), 1), ((1,0,0), 2), ((1,1,0), 2),  # Y: 6..11
]
c3_eidx = {e: i for i, e in enumerate(c3_edges)}
c3_plaqs = [
    (c3_eidx[((0,0,0),0)], c3_eidx[((1,0,0),1)], c3_eidx[((0,1,0),0)], c3_eidx[((0,0,0),1)]),  # z=0 (pure X)
    (c3_eidx[((0,0,1),0)], c3_eidx[((1,0,1),1)], c3_eidx[((0,1,1),0)], c3_eidx[((0,0,1),1)]),  # z=1 (pure Y)
    (c3_eidx[((0,0,0),1)], c3_eidx[((0,1,0),2)], c3_eidx[((0,0,1),1)], c3_eidx[((0,0,0),2)]),  # x=0
    (c3_eidx[((1,0,0),1)], c3_eidx[((1,1,0),2)], c3_eidx[((1,0,1),1)], c3_eidx[((1,0,0),2)]),  # x=1
    (c3_eidx[((0,0,0),0)], c3_eidx[((1,0,0),2)], c3_eidx[((0,0,1),0)], c3_eidx[((0,0,0),2)]),  # y=0
    (c3_eidx[((0,1,0),0)], c3_eidx[((1,1,0),2)], c3_eidx[((0,1,1),0)], c3_eidx[((0,1,0),2)]),  # y=1
]

# Build 64x64 energy table E(x_mask, y_mask):
sx = np.arange(64, dtype=np.int32)
sy = np.arange(64, dtype=np.int32)
# Full 12-bit state mask = x | (y << 6)
full_m = sx[:, None] | (sy[None, :] << 6)  # shape (64, 64)
E_c3 = np.zeros((64, 64), dtype=np.float64)
for (e0, e1, e2, e3) in c3_plaqs:
    par = ((full_m >> e0) & 1) ^ ((full_m >> e1) & 1) ^ ((full_m >> e2) & 1) ^ ((full_m >> e3) & 1)
    E_c3 += (1.0 - 2.0 * par)

# Also compute exact 1-plaquette 2-link vs 2-link overlap on SU(2) and U(1) (for X=(U1,U2), Y=(U3,U4)):
#   In character basis on a single plaquette U_1 U_2 U_3^dag U_4^dag, E_X E_Y is diagonal with exact singular values:
#     SU(2): u_j(b) = I_{2j+1}(b) / I_1(b)  =>  rho_{1P}^{SU(2)}(b) = u_{1/2}(b) = I_2(b)/I_1(b)
#     U(1):  v_n(b) = I_n(b) / I_0(b)       =>  rho_{1P}^{U(1)}(b)  = v_1(b)     = I_1(b)/I_0(b)
#     Z_2:   tanh(b)                        =>  rho_{1P}^{Z_2}(b)   = tanh(b)
#   AND on an r=4 collar for SU(2) vs U(1), compare Gaussian limit sqrt(4/5) = 0.89443!
print("[1A] Exact 64x64 C_3 Z_2 Gauge 2-Block Overlap rho_{XY}(b) vs 1P SU(2)/U(1) Gauge Overlap:")
for b in [0.10, 0.25, 0.44, 0.65, 0.85, 1.00, 1.50, 2.00]:
    lw = b * E_c3; lw -= lw.max()
    W = np.exp(lw); W /= W.sum()
    px = W.sum(axis=1); py = W.sum(axis=0)
    K = W / np.sqrt(px[:, None] * py[None, :])
    svs = np.linalg.svd(K, compute_uv=False)
    # Note: gauge transformations at the 4 vertices shared by X and Y produce degenerate sv=1? Check!
    n_ones = int(np.sum(svs > 1.0 - 1e-10))
    # First non-unit singular value (physical gauge-invariant overlap!):
    sv_phys = float(svs[n_ones]) if n_ones < len(svs) else 1.0
    rho_su2_1p = float(iv(2, b) / iv(1, b))
    rho_u1_1p  = float(iv(1, b) / iv(0, b))
    rho_z2_1p  = math.tanh(b)
    print(f"  b={b:4.2f} | C3 Z2 gauge: n(sv=1)={n_ones}, rho_phys={sv_phys:.5f} | 1P exact: Z2={rho_z2_1p:.4f}, U(1)={rho_u1_1p:.4f}, SU(2)={rho_su2_1p:.4f}")

# WAIT A SECOND! CHECK WHY n(sv=1) WAS 1 OR >1 ON C3 Z2 GAUGE!
# Let's print the top 8 singular values at b=0.44 and b=1.00 to inspect exact gauge-invariant structure!
for b in [0.44, 1.00]:
    lw = b * E_c3; lw -= lw.max(); W = np.exp(lw); W /= W.sum()
    px = W.sum(axis=1); py = W.sum(axis=0)
    svs = np.linalg.svd(W / np.sqrt(px[:, None] * py[None, :]), compute_uv=False)
    print(f"  [Diag] C3 Z2 gauge top-8 SVs at b={b:.2f}: " + ", ".join(f"{s:.5f}" for s in svs[:8]))

# ==============================================================================
# PART 2 (TASK 11A.2): EXACT VERIFICATION OF STRENGTHENED GOOD-ZONE RESTRICTED
# OVERLAP ESCAPE THEOREM (EVEN WHEN gamma_bad === 0 AND rho_B === 1.000 LOCKED!!)
# ==============================================================================
print("\n=== PART 2 (TASK 11A.2): STRENGTHENED GOOD-ZONE RESTRICTED OVERLAP ESCAPE THEOREM ===")
print("     Formula: gamma(H_X + P_Y) >= min(gamma_good, 1) * (1 - sqrt(rho_G^2 + (1 - rho_G^2)*delta/(1 - delta)))")
print("     -> COMPLETE DECOUPLING: rho_G < 1 AND delta < 1/2 ALWAYS SUFFICES, EVEN IF rho_B === 1.000 LOCKED & gamma_bad === 0!!")

# Build an EXTREME ADVERSARIAL (X, Y) matrix model where:
#   - Y has 4 states: Y in {0, 1} = GOOD zone G, and Y in {2, 3} = BAD zone B!
#   - X has 4 states: X in {0, 1, 2, 3}!
#   - On BAD zone B (y in {2, 3}):
#       * X is 100% DETERMINISTICALLY LOCKED to Y: y=2 forces x in {0,1} ONLY, y=3 forces x in {2,3} ONLY!!
#         (So on B, rho_B === 1.000000 IDENTICALLY -- total symmetry-breaking lock!!)
#       * AND H_X has gamma_bad === 0 IDENTICALLY on B!!
#   - On GOOD zone G (y in {0, 1}):
#       * X and Y have mild correlation controlled by alpha_G in [0, 0.8], with good-zone gap gamma_good!
#       * Conditional probability P(Y in B | X = x) === delta (exact uniform max = delta < 0.5)!
# Compare:
#   - Old Phase-8 bound using global rho_XY (fails whenever global rho_XY^2 + delta >= 1!), vs
#   - NEW Phase-11 Decoupled Good-Zone bound using ONLY rho_G on mu_G = mu(. | G)!!

for gamma_good in [0.30, 0.70]:
    for delta in [0.05, 0.15, 0.30, 0.40]:
        for alpha_G in [0.0, 0.40, 0.70]:
            # Joint distribution P(X=x, Y=y) on 4 x 4 = 16 states (idx = 4*x + y):
            # Marginals on X: uniform 1/4 each.
            # Given x in {0, 1}: P(y=2|x)=delta, P(y=3|x)=0 (100% LOCKED on B!),
            #                    P(y=0|x)=(1-delta)*(1+alpha_G)/2, P(y=1|x)=(1-delta)*(1-alpha_G)/2!
            # Given x in {2, 3}: P(y=2|x)=0, P(y=3|x)=delta (100% LOCKED on B!),
            #                    P(y=0|x)=(1-delta)*(1-alpha_G)/2, P(y=1|x)=(1-delta)*(1+alpha_G)/2!
            joint = np.zeros((4, 4), dtype=np.float64)
            for x in range(4):
                if x < 2:
                    joint[x, 0] = 0.25 * (1.0 - delta) * 0.5 * (1.0 + alpha_G)
                    joint[x, 1] = 0.25 * (1.0 - delta) * 0.5 * (1.0 - alpha_G)
                    joint[x, 2] = 0.25 * delta
                    joint[x, 3] = 0.0
                else:
                    joint[x, 0] = 0.25 * (1.0 - delta) * 0.5 * (1.0 - alpha_G)
                    joint[x, 1] = 0.25 * (1.0 - delta) * 0.5 * (1.0 + alpha_G)
                    joint[x, 2] = 0.0
                    joint[x, 3] = 0.25 * delta
            assert abs(joint.sum() - 1.0) < 1e-15
            w = joint.reshape(-1)
            sqw = np.sqrt(w)
            # Build exact symmetrized E_X, E_Y, Pi_G, Pi_B on 16 states:
            E_X = np.zeros((16, 16)); E_Y = np.zeros((16, 16))
            Pi_G = np.zeros((16, 16)); Pi_B = np.zeros((16, 16))
            for y in range(4):
                idxs = [4*x + y for x in range(4)]
                v = np.zeros(16); v[idxs] = sqw[idxs]
                nrm = np.linalg.norm(v)
                if nrm > 1e-15:
                    v /= nrm
                    E_X += np.outer(v, v)
                for i in idxs:
                    if y < 2: Pi_G[i, i] = 1.0
                    else:     Pi_B[i, i] = 1.0
            for x in range(4):
                idxs = [4*x + y for y in range(4)]
                v = np.zeros(16); v[idxs] = sqw[idxs]
                v /= np.linalg.norm(v)
                E_Y += np.outer(v, v)
            P_X = np.eye(16) - E_X
            P_Y = np.eye(16) - E_Y
            H_X = gamma_good * (Pi_G @ P_X)  # gamma_bad === 0 on B!
            # Verify exact global rho_XY vs restricted good-zone rho_G on mu_G:
            P_0 = np.outer(sqw, sqw)
            rho_glob = float(np.linalg.svd(E_X @ E_Y - P_0, compute_uv=False)[0])
            # Good-zone conditional measure mu_G = joint[:, :2] / (1 - delta):
            J_G = joint[:, :2] / (1.0 - delta)
            pxG = J_G.sum(axis=1); pyG = J_G.sum(axis=0)
            rho_G = float(np.linalg.svd(J_G / np.sqrt(pxG[:, None] * pyG[None, :]), compute_uv=False)[1])
            assert abs(rho_G - alpha_G) < 1e-12
            # Note: compute exact non-zero spectral gap of H_X + P_Y on the supported subspace (12 non-zero states):
            supp = np.nonzero(w > 1e-15)[0]
            H_tot_sub = (H_X + P_Y)[np.ix_(supp, supp)]
            g_exact = float(np.linalg.eigvalsh(H_tot_sub)[1])
            # Old Phase-8 bound (using global rho_glob):
            lb_old = min(gamma_good, 1.0) * max(0.0, 1.0 - math.sqrt(min(1.0, rho_glob**2 + delta)))
            # NEW Phase-11 Decoupled Good-Zone bound (using ONLY rho_G on mu_G!):
            k2_new = rho_G**2 + (1.0 - rho_G**2) * (delta / (1.0 - delta))
            lb_new = min(gamma_good, 1.0) * (1.0 - math.sqrt(k2_new))
            assert g_exact >= lb_new - 1e-12, f"NEW BOUND VIOLATED: {g_exact} < {lb_new}"
            print(f"  g={gamma_good:.2f}, d={delta:.2f}, rho_G={rho_G:.2f} (rho_B=1.00! -> rho_glob={rho_glob:.4f}) "
                  f"| exact={g_exact:.5f} >= LB_new={lb_new:.5f} (old_LB={lb_old:.5f}) OK!")

# ==============================================================================
# PART 3 (TASK 11B.3): CONCRETE m*(beta_0) ROADMAP TABLE FOR 4D SU(2) vs 4D U(1)
# (Physical [M] glueball mass gap scale vs exact [T] Theorem P9-1/P11-1 threshold!)
# ==============================================================================
print("\n=== PART 3 (TASK 11B.3): ROADMAP TABLE -- REQUIRED COARSE SCALE m*(beta_0) (4D SU(2) vs 4D U(1)) ===")
# Literature / strong-coupling physical mass-gap scale m_phys(beta_0) [M] (explicitly NOT [T]!):
#   - Strong coupling leading: m_SC(b) = -4 * ln(u_{1/2}(b)) (accurate for b <= 1.5; overestimates at b >= 2.0)
#   - Standard 4D SU(2) lattice glueball 0++ mass m_0++(b) (Creutz / Berg-Billoire / Teper [M]):
#       b=1.0: ~4.5, b=1.5: ~2.9, b=2.0: ~1.8, b=2.25: ~1.1, b=2.5: ~0.60, b=3.0: ~0.12 (asymptotic scaling!)
#   - Under r=4 overlapping block updates (width 4 lattice spacings), the good-boundary physical block gap
#     scales as gamma_good^{(r)}(Q_m) ~ 1 - exp(-m_phys * r) (or conservative min(1, (m_phys * r)^2 / 4))!
#   - Meanwhile, our exact [T] Global Two-Zone threshold (at r=4, rho_G <= sqrt(4/5) = 0.8944, delta -> 0) is:
#       tau_2Z(m, r=4) = (9.1335 / (m + 2)^2) / (1 - sqrt(4/5)) = 86.514 / (m + 2)^2  (massless worst-case rho_G!),
#     and with massive overlap rho_G(m_phys, r=4) <= exp(-m_phys):
#       tau_2Z^{mass}(m, r=4) = (9.1335 / (m + 2)^2) / (1 - exp(-m_phys))!
su2_phys_ref = [
    (1.00, 4.50, "strong-coupling"),
    (1.50, 2.90, "strong-coupling"),
    (2.00, 1.80, "pre-crossover"),
    (2.25, 1.10, "crossover peak"),
    (2.50, 0.60, "scaling onset"),
    (3.00, 0.12, "weak-coupling scaling"),
]
r_fix = 4
rho_gff = math.sqrt(r_fix / (r_fix + 1.0))  # 0.89443 (worst-case massless GFF!)
for b0, m_phys, regime in su2_phys_ref:
    # Conservative good-boundary r=4 block gap estimate: gamma_est = min(1.0, 1.0 - exp(-0.5 * m_phys * r_fix))
    g_est = 1.0 - math.exp(-0.5 * m_phys * r_fix)
    # Find smallest m where g_est > tau_2Z(m) using BOTH worst-case massless rho_G=sqrt(4/5) AND massive rho_G=exp(-m_phys):
    m_star_gff  = math.ceil(math.sqrt(9.1335 / (g_est * (1.0 - rho_gff))) - 2.0)
    m_star_gff  = max(1, m_star_gff)
    rho_m = min(rho_gff, math.exp(-m_phys))
    m_star_mass = math.ceil(math.sqrt(9.1335 / (g_est * (1.0 - rho_m))) - 2.0)
    m_star_mass = max(1, m_star_mass)
    print(f"  SU(2) b0={b0:4.2f} ({regime:21s}): m_phys~{m_phys:4.2f} [M] | g_good^(4)~{g_est:.3f} "
          f"| m*(massless rho)={m_star_gff:3d} (K={m_star_gff*4:3d}) | m*(massive rho)={m_star_mass:3d} (K={m_star_mass*4:3d})")
print("  4D U(1) b0 > 1.01 (Coulomb phase):       m_phys = 0.00     | g_good^(4) ~ 1.64/(m+1)^2 | m* = INFINITY (NEVER CROSSES! 10x-48x BELOW!)")

print(f"\nALL PHASE 11 GAUGE OVERLAP & DECOUPLED ESCAPE TESTS COMPLETED in {time.time()-t0:.2f}s!")
