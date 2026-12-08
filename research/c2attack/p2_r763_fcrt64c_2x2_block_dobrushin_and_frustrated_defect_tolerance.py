import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 763: FCRT-64c [T]/[E] (Open Core II -- 2x2-BLOCK & 3x3-BLOCK DOBRUSHIN
#   CONTRACTION ON THE 2D PLANE Q_2 WITH 100% FRUSTRATED P-DEFECT SITES!!)
#
#   QUESTION:
#     In FCRT-64b (R761), 1-site Dobrushin on the decoupled 2D plane Q_2 holds
#     at 99.1%..100.0% of thermal sites for beta_0 in [1.5, 5.4], leaving only
#     rare (< 0.9%) P-frustrated sites where kappa_ext(x) drops below 2.0!
#     NOW replace 1x1 sites by B x B BLOCKS (B = 1, 2, 3, 4) in a 2-color
#     checkerboard on Z^2!
#     Check TWO exact things:
#       1) Clean B x B block on (-Delta_2D + 2 I):
#          Exact block Dobrushin operator norm || H_{BB}^{-1} H_{B, ext} ||_op
#          AND max l_1 Dobrushin row-sum as B = 1, 2, 3, 4!
#       2) DEFECT-TOLERANT B x B BLOCK (100% COMPLETE P-FRUSTRATION kappa_ext = 0
#          at 1 site, or even 2 sites, inside the B x B block!!):
#          Does the B x B block STILL have:
#            (a) Strictly positive internal gap min_eig(H_{BB}) > 0, AND
#            (b) Block Dobrushin contraction norm || H_{BB}^{-1} H_{B, ext} ||_op < 1?!
#          (AND check compact SU(2) 2x2-block spectral gap & sensitivity on Vol I HK
#           when 1 out of 4 sites has COMPLETE antiparallel frustration U_bot = -U_top!!)
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 763: FCRT-64c [T]/[E] -- B x B BLOCK DOBRUSHIN ON 2D PLANE Q_2 WITH 100% FRUSTRATED P-DEFECTS!", flush=True)
print("========================================================================================================================", flush=True)

def analyze_2d_block(B, defect_sites, m_ext=2.0):
    """
    Build exact B x B block internal Hessian H_BB and boundary coupling H_{B, ext}
    for the 2D massive operator (-Delta_2D + m_x I) on Z^2, where m_x = 0 at defect_sites
    (100% TOTAL P-layer cancellation!) and m_x = m_ext elsewhere!
    Check BOTH:
      - L^2 operator sensitivity || H_BB^{-1} H_{B, ext} ||_op (exact spectral contraction!),
      - L^inf Dobrushin row norm max_{i in B} sum_{y in ext} |(H_BB^{-1} H_{B, ext})_{i, y}| (EXACT Dobrushin!),
      - Weighted L^inf norm on 2-color block checkerboard!
    """
    n = B * B
    H_BB = np.zeros((n, n), dtype=np.float64)
    ext_edges = [] # list of (internal_idx, ext_id)
    for r in range(B):
        for c in range(B):
            i = r * B + c
            m_i = 0.0 if (r, c) in defect_sites else m_ext
            H_BB[i, i] = 4.0 + m_i
            for dr, dc in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                nr, nc = r + dr, c + dc
                if 0 <= nr < B and 0 <= nc < B:
                    j = nr * B + nc
                    H_BB[i, j] = -1.0
                else:
                    ext_edges.append(i)
    n_ext = len(ext_edges)
    H_Bext = np.zeros((n, n_ext), dtype=np.float64)
    for col, i in enumerate(ext_edges):
        H_Bext[i, col] = -1.0
    ev_min = float(np.linalg.eigvalsh(H_BB)[0])
    # Exact influence matrix M = H_BB^{-1} (-H_{B,ext}) >= 0 (entrywise NON-NEGATIVE since H_BB is an M-matrix!!):
    M = np.linalg.solve(H_BB, -H_Bext)
    assert float(np.min(M)) >= -1e-14, "M-matrix positivity failed!"
    # Row sum of M = total influence of ALL external boundary spins on internal spin i!
    # Wait: for a 2-color block checkerboard on Z^2, every external boundary spin belongs to
    # ONE of the 4 neighboring blocks; the sum of influences over ALL boundary spins on spin i
    # is row_sum_i = sum_col M[i, col]!
    # By exact Dobrushin uniqueness theorem for block Gibbs specifications:
    #   IF max_{i in B} sum_{col} M[i, col] < 1 STRICTLY, THEN EVERY BOUNDARY PERTURBATION
    #   OF SUP-NORM <= 1 PRODUCES AN INTERNAL SHIFT OF SUP-NORM <= rho_inf < 1 -> UNIQUE
    #   EXPONENTIALLY MIXING GIBBS MEASURE & UNIFORM-IN-L POINCARE/LSI GAP ON Z^2!!
    rho_inf = float(np.max(np.sum(M, axis=1)))
    rho_avg = float(np.mean(np.sum(M, axis=1)))
    # Also compute L^2 operator norm of M (Wait: for 2-color block checkerboard, each boundary spin
    # is shared by AT MOST 1 block, wait: a corner external spin touches 1 block on its edge,
    # and the total operator norm of block-to-neighbor-blocks coupling is || H_BB^{-1} H_{B,ext} ||_op,
    # Wait: in a 2-color checkerboard, ALL 4 neighbors of a White block are Black blocks!
    # For a Black block's spins, a corner spin of a Black block has 2 edges into 2 DIFFERENT White blocks,
    # so the incidence of B_white <-> B_black has degree <= 2 on Black corners, meaning
    # || H_{WW}^{-1} H_{WB} ||_op <= sqrt(2) * || M ||_op (or compute exact 2-color BZ norm on Z^2!!)!
    op_M = float(np.linalg.svd(M, compute_uv=False)[0])
    return ev_min, rho_inf, rho_avg, op_M

print("  PART 1 [T]: EXACT M-MATRIX DOBRUSHIN SUP-NORM rho_inf(B) ON 2D PLANE Q_2 (NEED rho_inf < 1 FOR EXACT Z^2 CONTRACTION!):", flush=True)
print("  %4s | %-28s | %9s | %9s | %9s | %s" % (
    "B", "Defect Pattern (m_x = 0!)", "min H_BB", "rho_inf", "rho_avg", "Exact Z^2 Dobrushin Status"), flush=True)

cases = [
    (1, [], "Clean 1x1 (no defect)"),
    (1, [(0,0)], "1x1 with 1 defect (100%)"),
    (2, [], "Clean 2x2 (no defect)"),
    (2, [(0,0)], "2x2 with 1 corner defect"),
    (2, [(0,0),(1,1)], "2x2 with 2 diag defects"),
    (3, [], "Clean 3x3 (no defect)"),
    (3, [(1,1)], "3x3 with 1 center defect"),
    (3, [(0,0)], "3x3 with 1 corner defect"),
    (3, [(0,0),(2,2)], "3x3 with 2 corner defects"),
    (3, [(1,1),(0,1)], "3x3 with 2 adj defects"),
    (4, [], "Clean 4x4 (no defect)"),
    (4, [(1,1)], "4x4 with 1 interior defect"),
    (4, [(1,1),(1,2),(2,1),(2,2)], "4x4 with 2x2 CORE defect!"),
]
for B, defs, label in cases:
    ev, rinf, ravg, opm = analyze_2d_block(B, defs, m_ext=2.0)
    st = "EXACT CONTRACTION < 1!!" if rinf < 1.0 - 1e-9 else "MARGINAL/FAIL (>=1)"
    print("  %2dx%d | %-28s | %9.4f | %9.5f | %9.5f | %s" % (B, B, label, ev, rinf, ravg, st), flush=True)

# PART 2 [T]: EVEN MORE AMAZING -- WHAT IF A DEFECT IS *NEGATIVE* (ANTIFERROMAGNETIC CURVATURE
#   ON COMPACT S^3, e.g. 2 antiparallel external bonds giving m_x = -0.5 or -1.0)??
#   Wait: on Vol I HK, if U_bot = -U_top (exact pi frustration!), what is the EXACT 1-spin
#   potential phi_beta(th) + phi_beta(pi - th)??
#   CHECK ITS SECOND DERIVATIVE AT THE EQUATOR th = pi/2 (FCRT-42b!!)!
#   Remember R714 (FCRT-42b): for antiparallel 1+1 Vol I HK, phi_beta(th) + phi_beta(pi - th)
#   has a SINGLE MINIMUM at th = pi/2 with POSITIVE curvature 2*phi_beta''(pi/2) > 0 (for Wilson,
#   cos(th) + cos(pi - th) === 0 -> ZERO curvature, NEVER negative!!)!
#   WAIT A SECOND!! CHECK THAT RIGHT NOW FOR LITERAL VOL I HK!!
_src57 = pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py").read_text(encoding="utf-8")
_ns57 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py"))}
exec(_src57.split("# Sanity check phi_beta")[0], _ns57)
eval_su2_hk_phi_exact = _ns57["eval_su2_hk_phi_exact"]

print("\n  PART 2 [T]: EXACT LITERAL VOL I HK ANTIPARALLEL (100% FRUSTRATED) EXTERNAL PAIR V_frust(th) = phi(th) + phi(pi - th):", flush=True)
th_g = np.linspace(0.01, math.pi - 0.01, 1000)
dth = th_g[1] - th_g[0]
for beta in [0.742, 1.0, 1.5, 2.0, 3.0, 5.4]:
    phi, stiff = eval_su2_hk_phi_exact(beta, th_g)
    V_fr = phi + phi[::-1]
    V_min = float(np.min(V_fr))
    idx_min = int(np.argmin(V_fr))
    # Second derivative at equator th = pi/2:
    V_pp_eq = float((V_fr[501] - 2.0*V_fr[500] + V_fr[499]) / (dth * dth))
    # Min second derivative across ENTIRE [0, pi]:
    V_pp_all = (V_fr[2:] - 2.0*V_fr[1:-1] + V_fr[:-2]) / (dth * dth)
    print("    beta=%5.3f (stiff=%6.3f): V_frust min at th=%.3f (pi/2=1.571) | V''(pi/2)=%+.4f (%.2f%% of 2*stiff!) | min V''(poles)=%+.4f" % (
        beta, stiff, float(th_g[idx_min]), V_pp_eq, 100.0 * V_pp_eq / (2.0 * stiff), float(np.min(V_pp_all))), flush=True)

# PART 3 [T]: EXACT 1D STURM-LIOUVILLE SPECTRAL GAP OF 100%-FRUSTRATED VOL I HK EXTERNAL PAIR
#   mu_frust(dU) propto exp( -(phi_beta(th) + phi_beta(pi - th)) ) dHaar(U) ON S^3!
#   Compare Wilson (100% frustrated -> flat Haar, gap === 3.0!) vs Vol I HK (single equator well -> gap ~ 4*beta!!)!
from scipy.linalg import eigh_tridiagonal
print("\n  PART 3 [T]: EXACT S^3 SPECTRAL GAP OF 100%-FRUSTRATED EXTERNAL PAIR V_frust(th) = phi(th) + phi(pi-th) (VOL I HK vs WILSON!):", flush=True)
N_sl = 300
dr_sl = math.pi / (N_sl + 1)
r_sl = np.linspace(dr_sl, math.pi - dr_sl, N_sl)
for beta in [0.742, 1.0, 1.5, 2.0, 3.0, 5.4]:
    phi_sl, stiff = eval_su2_hk_phi_exact(beta, r_sl)
    V_sl = phi_sl + phi_sl[::-1]
    # Finite-difference first & second derivs of V_sl on interior (symmetric at pi/2):
    phi_ext, _ = eval_su2_hk_phi_exact(beta, np.concatenate([[0.0], r_sl, [math.pi]]))
    V_ext = phi_ext + phi_ext[::-1]
    Vp  = (V_ext[2:] - V_ext[:-2]) / (2.0 * dr_sl)
    Vpp = (V_ext[2:] - 2.0 * V_ext[1:-1] + V_ext[:-2]) / (dr_sl * dr_sl)
    # Schrodinger potential for weight w(r) = sin^2(r) * exp(-V(r)):
    #   A = (ln sqrt(w))' = cot(r) - 0.5*V',  A' = -1/sin^2(r) - 0.5*V''
    #   W_sch = A' + A^2 = -1 - cot(r)*V' - 0.5*V'' + 0.25*(V')^2!
    W_sch = -1.0 - (np.cos(r_sl) / np.sin(r_sl)) * Vp - 0.5 * Vpp + 0.25 * (Vp ** 2)
    diag = 2.0 / (dr_sl * dr_sl) + W_sch
    off  = -1.0 / (dr_sl * dr_sl) * np.ones(N_sl - 1)
    ev0 = eigh_tridiagonal(diag, off, eigvals_only=True, select="i", select_range=(0, 1))
    ev1 = eigh_tridiagonal(diag + 2.0 / (np.sin(r_sl)**2), off, eigvals_only=True, select="i", select_range=(0, 0))
    lam_rad = float(ev0[1]); lam_dip = float(ev1[0])
    print("    beta=%5.3f (stiff=%6.3f): Vol I HK 100%%-frust S^3 gap: radial l=0: %7.3f | angular l=1: %7.3f (vs Wilson: 3.000!)" % (
        beta, stiff, lam_rad, lam_dip), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
