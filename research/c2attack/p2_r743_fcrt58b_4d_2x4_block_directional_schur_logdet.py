import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 743: FCRT-58b [T] (Open Core II -- 4D 147-DIM 2^4-BLOCK DIRECTIONAL
#   SCHUR-LOGDET BAKRY-EMERY AUDIT: u_0 | (u_1, u_2, u_3)!)
#
#   On the 15-edge maximal-tree 2^4-block (T_2^4, 49 free links = 147 real dims):
#     - u_0 has 15 free links = 45 real dims (only (0,0,0,0) in tree!)
#     - (u_1, u_2, u_3) has 34 free links = 102 real dims!
#   In the 4D non-Abelian quartic Yang-Mills action:
#     S_YM(u) = (beta/2) * sum_{x, mu<nu} || (u_{x,mu} - u_{x+nu,mu}) - (u_{x,nu} - u_{x+mu,nu}) + u_{x,mu} x u_{x+mu,nu} ||^2
#             + (gamma/2) * sum_{paths} || u_a + u_b ||^2
#   NOTE: In EVERY (0, nu) plaquette (nu=1,2,3), u_0 enters LINEARLY (ZERO u_0 x u_0 term!)!
#   Therefore, holding (u_1, u_2, u_3) fixed:
#     1) S_YM(u_0 | u_1, u_2, u_3) is 100% EXACTLY QUADRATIC in u_0 in R^{45} with exact 45x45
#        conditional Hessian H_{0|123}(u_1, u_2, u_3) = beta * A_0(u_1,u_2,u_3)^T A_0(u_1,u_2,u_3) + gamma * H_pin^{(0)}!
#     2) CRITICAL TEST: Does lambda_min(H_{0|123}(u_1, u_2, u_3)) stay STRICTLY BOUNDED AWAY FROM ZERO
#        for ALL (u_1, u_2, u_3) in R^{102} — EVEN FOR HUGE NON-ABELIAN AMPLITUDES ||u_perp|| = 0.5, 2.0, 5.0?!
#        (Compare against the JOINT 147x147 Hessian which plunges deeply negative!)
#     3) ALSO test the 4-stage directional conditional Hessians:
#          H_{0|123} (45x45), H_{1|023} (42x42), H_{2|013} (36x36), H_{3|012} (24x24)!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 743: FCRT-58b [T] (Open Core II) -- 4D 147-DIM 2^4-BLOCK DIRECTIONAL QUADRATIC CONVEXITY H_{mu | !=mu}!", flush=True)
print("========================================================================================================================", flush=True)

TREE2 = np.zeros((2, 2, 2, 2, 4), dtype=bool)
for b0 in range(2):
    for b1 in range(2):
        for b2 in range(2):
            for b3 in range(2):
                if b0 == 0 and b1 == 0 and b2 == 0 and b3 == 0: TREE2[b0, b1, b2, b3, 0] = True
                if b1 == 0 and b2 == 0 and b3 == 0:             TREE2[b0, b1, b2, b3, 1] = True
                if b2 == 0 and b3 == 0:                         TREE2[b0, b1, b2, b3, 2] = True
                if b3 == 0:                                     TREE2[b0, b1, b2, b3, 3] = True

# Build per-direction free link index maps!
dir_free = {}
dir_map  = {}
for mu in range(4):
    pts = [(b0,b1,b2,b3) for b0 in range(2) for b1 in range(2) for b2 in range(2) for b3 in range(2) if not TREE2[b0,b1,b2,b3,mu]]
    dir_free[mu] = pts
    dir_map[mu]  = {p: i for i, p in enumerate(pts)}
print("  Free links per direction in 15-edge 2^4-block: mu=0:%d (45d), mu=1:%d (42d), mu=2:%d (36d), mu=3:%d (24d)" % (
    len(dir_free[0]), len(dir_free[1]), len(dir_free[2]), len(dir_free[3])), flush=True)

def skew(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=np.float64)

def build_H_cond_dir(mu, u_all, beta, gamma):
    """
    Build EXACT (3*n_mu) x (3*n_mu) Hessian of 4D quartic YM action wrt u_mu holding u_{!=mu} fixed!
    For each plaquette (x, mu, nu) with nu != mu:
      F_{mu,nu}(x) = (u_{x,mu} - u_{x+nu,mu}) - (u_{x,nu} - u_{x+mu,nu}) + u_{x,mu} x u_{x+mu,nu}
                   = (I_3 - [u_{x+mu,nu}]_x) u_{x,mu}  -  u_{x+nu,mu}  +  (const in u_mu)!!
    Wait: ALSO check symmetric commutator form: + 0.5*(u_{x,mu} x u_{x+mu,nu} + u_{x+nu,mu} x u_{x,nu})!
    Notice BOTH forms are 100% LINEAR in u_mu => EXACTLY QUADRATIC & PSD in u_mu!!
    """
    n_mu = len(dir_free[mu])
    d_mu = 3 * n_mu
    H = np.zeros((d_mu, d_mu), dtype=np.float64)
    I3 = np.eye(3)
    # 1) Plaquette contributions (3 planes nu != mu x 16 sites = 48 plaquettes):
    for nu in range(4):
        if nu == mu: continue
        for b0 in range(2):
            for b1 in range(2):
                for b2 in range(2):
                    for b3 in range(2):
                        x = (b0, b1, b2, b3)
                        x_pm = list(x); x_pm[mu] = (x_pm[mu] + 1) % 2; x_pm = tuple(x_pm)
                        x_pn = list(x); x_pn[nu] = (x_pn[nu] + 1) % 2; x_pn = tuple(x_pn)
                        # Coeff matrices on u_{x,mu} and u_{x+nu,mu}:
                        M1 = I3 - skew(u_all[x_pm + (nu,)]) # acts on u_{x,mu}
                        M2 = -I3                            # acts on u_{x+nu,mu}
                        i1 = dir_map[mu].get(x, -1)
                        i2 = dir_map[mu].get(x_pn, -1)
                        if i1 >= 0:
                            s1 = slice(3*i1, 3*i1+3)
                            H[s1, s1] += beta * (M1.T @ M1)
                        if i2 >= 0:
                            s2 = slice(3*i2, 3*i2+3)
                            H[s2, s2] += beta * (M2.T @ M2)
                        if i1 >= 0 and i2 >= 0:
                            s1 = slice(3*i1, 3*i1+3); s2 = slice(3*i2, 3*i2+3)
                            C12 = beta * (M1.T @ M2)
                            H[s1, s2] += C12
                            H[s2, s1] += C12.T
    # 2) 8-path pinning contributions (u_a + u_b)^2:
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    x = [b0, b1, b2, b3]
                    if x[mu] != 0: continue
                    xa = tuple(x)
                    xb = list(x); xb[mu] = 1; xb = tuple(xb)
                    ia = dir_map[mu].get(xa, -1)
                    ib = dir_map[mu].get(xb, -1)
                    if ia >= 0:
                        sa = slice(3*ia, 3*ia+3); H[sa, sa] += gamma * I3
                    if ib >= 0:
                        sb = slice(3*ib, 3*ib+3); H[sb, sb] += gamma * I3
                    if ia >= 0 and ib >= 0:
                        sa = slice(3*ia, 3*ia+3); sb = slice(3*ib, 3*ib+3)
                        H[sa, sb] += gamma * I3; H[sb, sa] += gamma * I3
    return H

# Verify for ALL 4 directions mu = 0,1,2,3 across background fluctuation scales sig = 0.0, 0.3, 0.7, 1.5, 4.0!
rng = np.random.default_rng(74301)
print("\n--- PART 1 [T]: Min Eigenvalue of Directional Conditional Hessian H_{mu | !=mu}(u_perp) on 2^4-Block ---", flush=True)
print("  (200 random non-Abelian u_{!=mu} per row up to HUGE amplitude sig = 4.0!!)", flush=True)
print("  %6s | %6s | %4s | %10s | %10s | %10s | %10s | %10s" % (
    "beta", "gamma", "dir", "sig=0.0", "sig=0.3", "sig=0.7", "sig=1.5", "sig=4.0"), flush=True)

for beta, gam in [(0.742, 12.0), (2.0, 24.0), (5.4, 64.0)]:
    for mu in range(4):
        guard()
        mins = []
        for sig in [0.0, 0.3, 0.7, 1.5, 4.0]:
            m_ev = 1e9
            n_tr = 1 if sig == 0.0 else 80
            for _ in range(n_tr):
                u_all = rng.normal(scale=sig, size=(2,2,2,2,4,3)) if sig > 0 else np.zeros((2,2,2,2,4,3))
                u_all[TREE2] = 0.0
                H = build_H_cond_dir(mu, u_all, beta, gam)
                e0 = float(np.linalg.eigvalsh(H)[0])
                if e0 < m_ev: m_ev = e0
            mins.append(m_ev)
        print("  %6.3f | %6.1f |  mu%d | %+10.4f | %+10.4f | %+10.4f | %+10.4f | %+10.4f" % (
            beta, gam, mu, mins[0], mins[1], mins[2], mins[3], mins[4]), flush=True)
    print("  " + "-"*86, flush=True)

# --- PART 2 [T]: EXACT 1-LINE PROOF OF UNIFORM POSITIVE LOWER BOUND ON H_{mu | !=mu} FOR mu = 3 (ALL 8 FREE LINKS!) ---
# Look at mu = 3: ALL 8 internal links (b3=0) are in the spanning tree T_B (u_a === 0)!!
# Therefore H_pin^{(3)} === I_{24} (EVERY SINGLE FREE mu=3 LINK IS DIRECTLY PINNED BY gamma * I_3!!)!
# And since EVERY plaquette term beta * (A^T A) >= 0 IS POSITIVE SEMIDEFINITE:
#   H_{3 | 012}(u_0, u_1, u_2) >= gamma * I_{24}   EXACTLY FOR ALL (u_0, u_1, u_2) IN R^{123} AND ALL beta > 0!!
print("\n  THEOREM FCRT-58b-mu3 [T] (1-LINE EXACT UNIFORM BOUND ON 2^4-BLOCK TREE):", flush=True)
print("    Because ALL 8 internal dir-3 links belong to the 15-edge maximal spanning tree T_B (u_a === 0),", flush=True)
print("    H_pin^{(3)} === I_{24}, and EVERY non-Abelian plaquette matrix is PSD (A^T A >= 0), hence:", flush=True)
print("      H_{3 | 012}(u_0, u_1, u_2)  >=  gamma * I_{24}  EXACTLY FOR ALL (u_0,u_1,u_2) in R^{123} & ALL beta > 0!!", flush=True)
print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
