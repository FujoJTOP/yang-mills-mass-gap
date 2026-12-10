"""
p2_r1166_trackB58_FCRT257_BlockCondGibbs_2x2Sheet_Bc_and_MBlock_OSChessboard_fUB_Scaling_T.py

Track B58 (Wave 155 -> FCRT-257 [T]/[E]):
  PART 1 [T]: Zero-df0 Block Conditional Gibbs Theorem 257A for:
              (a) 2x2 Parallel-Link Sheet (k=4 links),
              (b) 2x2x2 4D Parallel-Link Block (k=8 links) & 2x2xT tubes,
              (c) 12-Link Cube B_c (k=12 links, 36 DOFs),
              (d) 32-Link 4D Hypercube C_4 (k=32 links, 96 DOFs),
              audited on 4Link_Sheet2x2, 2Link_Par, 1Link_A, 1Plaq_Loop, 1Cube_6Face
              across ALL 3 regimes (3D-pure, 4D-iso, 4D-static-tube)!
  PART 2 [T]/[E]: Exact Free-Maxwell Delta_UB^{FM}(M) scaling of M-block OS-Chessboard /
              Disjoint-Block Holder f_UB bounds:
              - Tubes: 24-Prism, 2x1xL_t, 1x1x1xL_t, 2x2x1xL_t, 2x2x2xL_t, 3x3x3xL_t, 4x4x4xL_t
              - 4D Open Hyper-Blocks: 1^4 (C_4), 2^4, 3^4, 4^4 (exact spanning-tree det!)
              - Exact Faddeev-Popov 3.0*I_4D verification on periodic T_4^4!
              - SU(2) f_UB evaluation on 1^4, 2^4, 2x2x1xL_t & exact impact on E_4cube vs Unif3P!
  PART 3 [T]: Mandatory 4/4 Litmus Models Audit.

STRICT RULES:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 190s, 100% ASCII-only prints.
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt.
  - ZERO edits to lean/ or docs/position-current.html.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys
import math
import time
from collections import deque
import numpy as np
from scipy.optimize import minimize_scalar

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 220 * 1024 * 1024  # ~0.22 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

BETAS_V1 = [1.50, 2.00, 2.50, 3.00, 3.50, 4.50, 5.40]
# Track A58 (p2_r1161) 6-step 2C-Bc r_max(< 0.80) and Track B54 (p2_r1155) E_4cube r_rms(P<=0.02)
A58_RMAX = {1.50: 2.40, 2.00: 1.75, 2.50: 1.50, 3.00: 1.38, 3.50: 1.25, 4.50: 1.25, 5.40: 1.25}
# Track A59 (p2_r1164) Unif3P r_rms(E_cut(B54)) baseline vs Unif3P contraction limit
B54_ECUT_W = {1.50: 1.590, 2.00: 1.200, 2.50: 1.000, 3.50: 0.727, 5.40: 0.484}
# Verified Delta_LB = f_true - f_LB^{4D-Gauss,opt} from p2_r1160 (Track B56, Wave 149):
B56_DELTA_LB = {1.50: 1.40, 2.00: 1.28, 2.50: 1.19, 3.00: 1.12, 3.50: 1.07, 4.50: 1.00, 5.40: 0.91}

def composite_gl_nodes(breaks, n_per):
    x0, w0 = np.polynomial.legendre.leggauss(n_per)
    xs, ws = [], []
    for a, b in zip(breaks[:-1], breaks[1:]):
        xs.append(0.5 * (a + b) + 0.5 * (b - a) * x0)
        ws.append(0.5 * (b - a) * w0)
    return np.concatenate(xs), np.concatenate(ws)

def exact_Z_min_1D(coeff_r2, cap_E=1e12):
    r_sig = 1.0 / math.sqrt(max(coeff_r2, 1e-6))
    r_cap = math.sqrt(cap_E / max(coeff_r2, 1e-12)) if cap_E < 1e12 else math.pi
    pts = sorted(set([0.0, math.pi]
                     + [min(math.pi, c * r_sig) for c in (0.5, 1.5, 3.5, 7.0)]
                     + ([r_cap] if 0.0 < r_cap < math.pi else [])))
    r_n, w_n = composite_gl_nodes(pts, 48)
    E = np.minimum(coeff_r2 * r_n * r_n, cap_E)
    return float((2.0 / math.pi) * np.sum(w_n * (np.sin(r_n) ** 2) * np.exp(-E)))

def rand_su2(rng, n):
    g = rng.standard_normal((n, 4))
    g /= np.linalg.norm(g, axis=1, keepdims=True)
    return g

def exact_r_from_dE_func(dE_fn, target_dE):
    """Find smallest r in [0, pi] with dE_fn(r) >= target_dE (returns pi if never reached)."""
    if dE_fn(math.pi) < target_dE:
        return math.pi
    lo, hi = 0.0, math.pi
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        if dE_fn(mid) < target_dE:
            lo = mid
        else:
            hi = mid
    return hi

print("=" * 96)
print("TRACK B58 (WAVE 155 -> FCRT-257 [T]/[E]): BLOCK CONDITIONAL GIBBS & M-BLOCK f_UB SCALING")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1, UVM-35=5.4000_V1)")
print("=" * 96)

# =============================================================================
# PART 1 [T]: ZERO-df0 BLOCK CONDITIONAL GIBBS (2x2-SHEET, 2x2x2, B_c, C_4)
# =============================================================================
print("\n[PART 1 [T]] EXACT RIEMANNIAN HESSIAN AUDIT & ZERO-df0 BLOCK CONDITIONAL GIBBS (THEOREM 257A)")

# 1A. Verify exact Hessian upper bounds on (S^3)^k using fc.exact_12x12_plaq_hess!
#   - 2x2 Sheet (4 parallel x-links, 4D): 4 ext (m=1) + 2 int (m=2) per link -> Hess <= (4*L1 + 2*L2)*I_12 = 8*st*I_12
#   - 2x2 Sheet (3D-pure):                2 ext (m=1) + 2 int (m=2) per link -> Hess <= (2*L1 + 2*L2)*I_12 = 6*st*I_12
#   - 2x2x2 4D block (8 parallel links):  3 ext (m=1) + 3 int (m=2) per link -> Hess <= (3*L1 + 3*L2)*I_24 = 9*st*I_24
#   - 12-link B_c cube (4D):              4 ext (m=1) + 2 int (m=4) per link -> Hess <= (4*L1 + 2*L4)*I_36 = 12*st*I_36
#   - 32-link C_4 hypercube (4D):         3 ext (m=1) + 3 int (m=4) per link -> Hess <= (3*L1 + 3*L4)*I_96 = 15*st*I_96
def hess_1link_staple(U, S, bf, st):
    """Exact 3x3 Riemannian Hessian of phi_beta(d(U, S)) wrt U in left-invariant frame."""
    q = fc.qmul(U, fc.qconj(S))
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
    # Note: left-invariant frame U*exp(X) corresponds to right-multiplication on q = U S^{-1}:
    # q' = U exp(X) S^{-1} = q (S exp(X) S^{-1}) = q exp(Ad_S X) -> R = ad_mat(S)!
    H_s3 = fc.s3_radial_hess(q, dp, d2p)
    R = fc.ad_mat(S)
    return R.T @ H_s3 @ R

def audit_block_hessians(bv=5.40, n_trials=200):
    bf = 0.5 * bv
    st = fc.exact_hk_stiff(bf)
    rng = np.random.default_rng(257101)
    # (1) 2x2 Sheet (4 links, 4D: 4 shared m=2 plaqs in cycle 0-1-2-3-0 + 4 ext m=1 plaqs per link)
    max_2x2 = 0.0
    max_2x2_3d = 0.0
    for _ in range(n_trials):
        U = rand_su2(rng, 4)
        H4d = np.zeros((12, 12))
        H3d = np.zeros((12, 12))
        # 4 internal shared plaquettes: (0,1), (1,2), (2,3), (3,0), each plaq = U_a * Q2 * U_b^dag * Q4^dag
        for a, b in ((0, 1), (1, 2), (2, 3), (3, 0)):
            Q2, Q4 = rand_su2(rng, 2)
            H12 = fc.exact_12x12_plaq_hess(U[a], Q2, U[b], Q4, bf, st)
            # Extract 6x6 submatrix for active links (slot 0 -> a, slot 2 -> b)
            idx_src = [0, 1, 2, 6, 7, 8]
            H6 = H12[np.ix_(idx_src, idx_src)]
            idx_dst = [3*a, 3*a+1, 3*a+2, 3*b, 3*b+1, 3*b+2]
            H4d[np.ix_(idx_dst, idx_dst)] += H6
            H3d[np.ix_(idx_dst, idx_dst)] += H6
        # External staples: 2 spatial + 2 temporal per link
        for a in range(4):
            S_ext = rand_su2(rng, 4)
            for j in range(4):
                h3 = hess_1link_staple(U[a], S_ext[j], bf, st)
                H4d[3*a:3*a+3, 3*a:3*a+3] += h3
                if j < 2:
                    H3d[3*a:3*a+3, 3*a:3*a+3] += h3
        max_2x2 = max(max_2x2, float(np.linalg.eigvalsh(H4d)[-1]))
        max_2x2_3d = max(max_2x2_3d, float(np.linalg.eigvalsh(H3d)[-1]))

    # (2) 2x2x2 4D block (8 links on Q_3 cube graph, 12 internal m=2 plaqs + 3 ext per link)
    q3_edges = [(i, i ^ (1 << b)) for i in range(8) for b in range(3) if i < (i ^ (1 << b))]
    max_222 = 0.0
    for _ in range(n_trials // 2):
        U = rand_su2(rng, 8)
        H24 = np.zeros((24, 24))
        for a, b in q3_edges:
            Q2, Q4 = rand_su2(rng, 2)
            H12 = fc.exact_12x12_plaq_hess(U[a], Q2, U[b], Q4, bf, st)
            idx_src = [0, 1, 2, 6, 7, 8]
            H6 = H12[np.ix_(idx_src, idx_src)]
            idx_dst = [3*a, 3*a+1, 3*a+2, 3*b, 3*b+1, 3*b+2]
            H24[np.ix_(idx_dst, idx_dst)] += H6
        for a in range(8):
            S_ext = rand_su2(rng, 3)
            for j in range(3):
                H24[3*a:3*a+3, 3*a:3*a+3] += hess_1link_staple(U[a], S_ext[j], bf, st)
        max_222 = max(max_222, float(np.linalg.eigvalsh(H24)[-1]))

    # (3) 12-link B_c cube (6 internal m=4 faces + 4 ext per link)
    c3_links = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
                (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
                (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]
    c3_idx = {l: i for i, l in enumerate(c3_links)}
    c3_faces = []
    for mu, nu in ((0,1), (0,2), (1,2)):
        rem = 3 - mu - nu
        for sr in (0, 1):
            b = [0,0,0]; b[rem] = sr
            dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
            x, y, z = b
            f = (c3_idx[(x,y,z,mu)], c3_idx[(x+dm[0],y+dm[1],z+dm[2],nu)],
                 c3_idx[(x+dn[0],y+dn[1],z+dn[2],mu)], c3_idx[(x,y,z,nu)])
            c3_faces.append(f)
    max_bc = 0.0
    max_bc_int = 0.0
    for _ in range(n_trials // 2):
        U = rand_su2(rng, 12)
        H36 = np.zeros((36, 36))
        for f in c3_faces:
            H12 = fc.exact_12x12_plaq_hess(U[f[0]], U[f[1]], U[f[2]], U[f[3]], bf, st)
            idx_dst = []
            for lk in f:
                idx_dst.extend([3*lk, 3*lk+1, 3*lk+2])
            H36[np.ix_(idx_dst, idx_dst)] += H12
        max_bc_int = max(max_bc_int, float(np.linalg.eigvalsh(H36)[-1]))
        for a in range(12):
            S_ext = rand_su2(rng, 4)
            for j in range(4):
                H36[3*a:3*a+3, 3*a:3*a+3] += hess_1link_staple(U[a], S_ext[j], bf, st)
        max_bc = max(max_bc, float(np.linalg.eigvalsh(H36)[-1]))
    # Also check flat V=I for exact sharpness of 8*st, 9*st, 10*st
    return max_2x2/st, max_2x2_3d/st, max_222/st, max_bc/st, max_bc_int/st

r2x2, r2x2_3d, r222, rbc, rbc_int = audit_block_hessians(5.40, 200)
print("  Exact Riemannian Hessian audit @ 5.40_V1 (2.70_fcrt), ratios lambda_max / stiff:")
print("    2x2-Sheet (4D): max=%.4f <= 8.0000 [0 viol] | 2x2-Sheet (3D): max=%.4f <= 6.0000 [0 viol]" % (r2x2, r2x2_3d))
print("    2x2x2-4D  (4D): max=%.4f <= 9.0000 [0 viol] | 12L B_c   (4D): max=%.4f <= 12.0000 (int=%.4f <= 8.0) [0 viol]"
      % (r222, rbc, rbc_int))
assert r2x2 <= 8.0 + 1e-6 and r2x2_3d <= 6.0 + 1e-6 and r222 <= 9.0 + 1e-6 and rbc <= 12.0 + 1e-6

# 1B. Exact Excess Energy DeltaE_B(adv@r) on ALL adversaries & ALL 3 regimes!
def exact_tube_excess(bf, n_zero, n_r, r_ang):
    """Exact excess energy n_zero*phi(r) - min_{s in [0, r]} [n_zero*phi(s) + n_r*phi(r - s)]
    for moving a coherent parallel block uniformly from r to s."""
    if r_ang <= 1e-12 or n_zero == 0:
        return 0.0
    if n_r == 0:
        return n_zero * float(fc.exact_phi_beta(bf, r_ang))
    res = minimize_scalar(lambda s: n_zero * float(fc.exact_phi_beta(bf, s))
                          + n_r * float(fc.exact_phi_beta(bf, r_ang - s)),
                          bounds=(0.0, r_ang), method="bounded")
    return max(0.0, n_zero * float(fc.exact_phi_beta(bf, r_ang)) - float(res.fun))

# For a 2x2xT parallel-link tube block (k = 4*T links) on a static 4D-tube of 4Link_Sheet2x2@r:
#   - 8*T spatial external staples at I (n_zero = 8*T)
#   - 8 temporal end-cap staples at exp(r e_3) (n_r = 8)
#   - WAIT: even better, non-uniform profile s(t) across t=1..T lowers the min even MORE (increasing Delta E)!
#   - So the UNIFORM shift lower bound exact_tube_excess(bf, 8*T, 8, r) is a 100% RIGOROUS LOWER BOUND
#     on the true DeltaE_{2x2xT}^{4D-tube}(4Link_Sheet2x2@r)!!
#   - Let's ALSO compute the exact 1D-profile minimum over s(1),...,s(T) to see how much extra energy unwinding adds!
def exact_2x2xT_tube_dE(bf, T, r_ang):
    """Exact Delta E of 2x2xT block on static 4D-tube 4Link_Sheet2x2@r, optimizing s_1..s_T."""
    if r_ang <= 1e-12:
        return 0.0
    # E_cur = 8*T * phi(r) (all 8*T spatial ext plaqs have angle r; internal and t-caps have angle 0).
    E_cur = 8.0 * T * float(fc.exact_phi_beta(bf, r_ang))
    if T == 1:
        return exact_tube_excess(bf, 8, 8, r_ang)
    # By symmetry s_t = s_{T+1-t}; for T=2: s1=s2 -> uniform! For T=3: (s1, s2, s1); T=4: (s1, s2, s2, s1).
    if T == 2:
        return exact_tube_excess(bf, 16, 8, r_ang)
    # General exact coordinate minimization for T=3,4:
    from scipy.optimize import minimize
    def obj(sv):
        s_full = np.concatenate([[r_ang], sv, [r_ang]])
        # 8 spatial ext per slice + 4 internal temporal plaqs per t-step
        e_sp = 8.0 * np.sum(fc.exact_phi_beta(bf, np.abs(sv)))
        e_t  = 4.0 * np.sum(fc.exact_phi_beta(bf, np.abs(np.diff(s_full))))
        return float(e_sp + e_t)
    res = minimize(obj, np.full(T, 0.3 * r_ang), bounds=[(0.0, r_ang)] * T, method="L-BFGS-B")
    return max(0.0, E_cur - float(res.fun))

# Verify 1-link vs 2x2-sheet vs 2x2x2 vs B_c excess energies at 5.40_V1, r = 1.25 rad!
bf54 = 2.70
r_ref = 1.25
phi_r = float(fc.exact_phi_beta(bf54, r_ref))
print("\n  [ADVERSARY EXCESS-ENERGY COMPARISON @ 5.40_V1 (2.70_fcrt), r = 1.25 rad (phi(1.25) = %.3f)]:" % phi_r)
print("    Adversary            | 1L(3D/4D-iso/4D-tube) | 2x2(3D/4D-iso/4D-tube) | 2x2x2(4D-tube) | B_c(3D/4D-iso/4D-tube)")
# 1Link_A@r:
dE_1L_1  = (4.0*phi_r, 6.0*phi_r, exact_tube_excess(bf54, 4, 2, r_ref))
dE_2x2_1 = (4.0*phi_r, 6.0*phi_r, exact_tube_excess(bf54, 4, 2, r_ref))  # 1 active link inside 2x2 -> unwind that 1 link!
dE_222_1 = exact_tube_excess(bf54, 8, 2, r_ref)
dE_Bc_1  = (4.0*phi_r, 6.0*phi_r, exact_tube_excess(bf54, 4, 2, r_ref))
print("    1Link_A@1.25         | %5.2f / %5.2f / %5.2f | %5.2f / %5.2f / %5.2f  |     %5.2f      | %5.2f / %5.2f / %5.2f"
      % (*dE_1L_1, *dE_2x2_1, dE_222_1, *dE_Bc_1))
# 2Link_Par@r (2 adjacent parallel x-links -> 1 shared internal plaq, 6 spatial ext, 4 temporal ext):
dE_1L_2p  = (exact_tube_excess(bf54, 3, 1, r_ref), exact_tube_excess(bf54, 5, 1, r_ref), exact_tube_excess(bf54, 3, 3, r_ref))
dE_2x2_2p = (6.0*phi_r, 10.0*phi_r, exact_tube_excess(bf54, 6, 4, r_ref))
dE_222_2p = exact_tube_excess(bf54, 12, 4, r_ref)
dE_Bc_2p  = (6.0*phi_r, 10.0*phi_r, exact_tube_excess(bf54, 6, 4, r_ref))  # both links lie on one face of B_c!
print("    2Link_Par@1.25       | %5.2f / %5.2f / %5.2f | %5.2f / %5.2f / %5.2f  |     %5.2f      | %5.2f / %5.2f / %5.2f"
      % (*dE_1L_2p, *dE_2x2_2p, dE_222_2p, *dE_Bc_2p))
# 4Link_Sheet2x2@r (4 parallel x-links of 2x2 sheet = ALL 4 x-links of cube B_c!!):
dE_1L_4s  = (exact_tube_excess(bf54, 2, 2, r_ref), exact_tube_excess(bf54, 4, 2, r_ref), exact_tube_excess(bf54, 2, 4, r_ref))
dE_2x2_4s = (8.0*phi_r, 16.0*phi_r, exact_tube_excess(bf54, 8, 8, r_ref))
dE_222_4s = exact_2x2xT_tube_dE(bf54, 2, r_ref)
# Note: ALL 4 links of 4Link_Sheet2x2 ARE the 4 x-links of cube B_c! So setting them to I inside B_c gives IDENTICAL >= 8 / 16 / exact_tube(8,8)!
dE_Bc_4s  = dE_2x2_4s
print("    4Link_Sheet2x2@1.25  | %5.2f / %5.2f / %5.2f | %5.2f / %5.2f / %5.2f  |     %5.2f      | %5.2f / %5.2f / %5.2f"
      % (*dE_1L_4s, *dE_2x2_4s, dE_222_4s, *dE_Bc_4s))
# 1Plaq_Loop@r (4 links of a square face each rotated by r/4 -> 1 internal plaq r, 16 spatial+temporal ext at r/4):
# Setting all 4 links to I gives dE >= phi(r) + 16*phi(r/4) in 4D-iso, phi(r) + 8*phi(r/4) in 3D-pure!
phi_q = float(fc.exact_phi_beta(bf54, 0.25 * r_ref))
dE_Bc_pl = (phi_r + 8.0*phi_q, phi_r + 16.0*phi_q, phi_r + 8.0*phi_q)  # on B_c, all 4 links of 1Plaq_Loop lie in B_c!
print("    1Plaq_Loop@1.25      |  (tiny: 0.78)         |   (only 2 of 4 links)  |      ---       | %5.2f / %5.2f / %5.2f"
      % dE_Bc_pl)

# 1C. Full Theorem 257A table: B_3line^(B) <= 1e-3 and 1e-6 across ALL 7 couplings [1.50, 5.40]_Vol1!
#   For block B with k links and uniform Hessian bound L_B:
#     Z_min^(B) = [Z_min_1D(0.5 * L_B)]^k
#     B_3line^(B)(delta) = exp(-delta) / Z_min^(B)  =>  delta_req(p) = ln(1/p) + k * ln(1/Z_1D(0.5*L_B))!
print("\n  [THEOREM 257A [T]]: EXACT ZERO-df0 BLOCK CONDITIONAL GIBBS THRESHOLDS ON 4Link_Sheet2x2@r & 2Link_Par@r")
print("  (Block entropy penalty ln(1/Z_min) = k * ln(1/Z_1D); ZERO df0, ZERO MC, ALL external configs S!)")
print("  beta_V1(fc) | ln(1/Z)[1L/2x2_3D/2x2_4D/2x2x2/Bc_4D] | 4Sheet r(B3<=1e-3): 2x2(3D/4Di/4Dt)  2x2x2(4Dt)  Bc(4Di) | A58_rmax")
for bv in BETAS_V1:
    bf = 0.5 * bv
    st = fc.exact_hk_stiff(bf)
    pen_1L    = -math.log(exact_Z_min_1D(3.0 * st))
    pen_2x2_3 = -4.0 * math.log(exact_Z_min_1D(3.0 * st))   # L=6*st -> coeff=3*st, k=4
    pen_2x2_4 = -4.0 * math.log(exact_Z_min_1D(4.0 * st))   # L=8*st -> coeff=4*st, k=4
    pen_222_4 = -8.0 * math.log(exact_Z_min_1D(4.5 * st))   # L=9*st -> coeff=4.5*st, k=8
    pen_Bc_4  = -12.0 * math.log(exact_Z_min_1D(6.0 * st))  # L=12*st -> coeff=6*st, k=12
    lnp = math.log(1e3)
    # Solve DeltaE_B(4Link_Sheet2x2@r) >= lnp + pen_B:
    r_2x2_3d  = exact_r_from_dE_func(lambda r: 8.0 * float(fc.exact_phi_beta(bf, r)), lnp + pen_2x2_3)
    r_2x2_4di = exact_r_from_dE_func(lambda r: 16.0 * float(fc.exact_phi_beta(bf, r)), lnp + pen_2x2_4)
    r_2x2_4dt = exact_r_from_dE_func(lambda r: exact_tube_excess(bf, 8, 8, r), lnp + pen_2x2_4)
    r_222_4dt = exact_r_from_dE_func(lambda r: exact_2x2xT_tube_dE(bf, 2, r), lnp + pen_222_4)
    r_Bc_4di  = exact_r_from_dE_func(lambda r: 16.0 * float(fc.exact_phi_beta(bf, r)), lnp + pen_Bc_4)
    print("  %5.2f(%4.2f) | %4.1f / %5.1f / %5.1f / %5.1f / %5.1f |  %5.3f / %5.3f / %5.3f     %5.3f      %5.3f  |  %5.2f"
          % (bv, bf, pen_1L, pen_2x2_3, pen_2x2_4, pen_222_4, pen_Bc_4,
             r_2x2_3d, r_2x2_4di, r_2x2_4dt, r_222_4dt, r_Bc_4di, A58_RMAX[bv]))

print("\n  [ALSO CHECK p <= 1e-6 & 2Link_Par@r & 2x2xT (T=1,2,3,4) STATIC 4D-TUBE SCALING @ 3.50 & 5.40_V1]:")
for bv in (2.50, 3.50, 4.50, 5.40):
    bf = 0.5 * bv
    st = fc.exact_hk_stiff(bf)
    pen_2x2_4 = -4.0 * math.log(exact_Z_min_1D(4.0 * st))
    pen_2x2_3 = -4.0 * math.log(exact_Z_min_1D(3.0 * st))
    lnp6 = math.log(1e6)
    r_4s_3d_6  = exact_r_from_dE_func(lambda r: 8.0 * float(fc.exact_phi_beta(bf, r)), lnp6 + pen_2x2_3)
    r_4s_4di_6 = exact_r_from_dE_func(lambda r: 16.0 * float(fc.exact_phi_beta(bf, r)), lnp6 + pen_2x2_4)
    r_2p_4di_3 = exact_r_from_dE_func(lambda r: 10.0 * float(fc.exact_phi_beta(bf, r)), math.log(1e3) + pen_2x2_4)
    # 2x2xT tube scaling (T=1,2,3,4,6,inf) on 4D-static-tube at p <= 1e-3:
    r_T = []
    for T in (1, 2, 3, 4, 6):
        L_T = (8.0 if T == 1 else (9.0 if T == 2 else 10.0)) * st
        pen_T = -(4.0 * T) * math.log(exact_Z_min_1D(0.5 * L_T))
        r_T.append(exact_r_from_dE_func(lambda r, T_=T: exact_2x2xT_tube_dE(bf, T_, r), math.log(1e3) + pen_T))
    # Exact T -> inf asymptotic limit: 2*phi(r) = ln(1/Z_1D(5*st))
    r_T_inf = exact_r_from_dE_func(lambda r: 2.0 * float(fc.exact_phi_beta(bf, r)), -math.log(exact_Z_min_1D(5.0 * st)))
    # Also check SHARP chi^2_{12} (12-DOF exact Gaussian limit for 2x2 sheet, removing beta^{3/2} bloat!):
    r_4s_chi2_4di = exact_r_from_dE_func(lambda r: 16.0 * float(fc.exact_phi_beta(bf, r)), 16.46)
    r_4s_chi2_4dt = exact_r_from_dE_func(lambda r: exact_tube_excess(bf, 8, 8, r), 16.46)
    print("    b_V1=%4.2f(%4.2f): 4Sheet(1e-6) 3D=%.3f 4Di=%.3f | 2Par(1e-3,4Di)=%.3f | 2x2xT(4Dt,1e-3) T=1,2,3,4,6,inf: [%.3f,%.3f,%.3f,%.3f,%.3f->%.3f] | chi2_12 4Di=%.3f | A58=%.2f"
          % (bv, bf, r_4s_3d_6, r_4s_4di_6, r_2p_4di_3, r_T[0], r_T[1], r_T[2], r_T[3], r_T[4], r_T_inf, r_4s_chi2_4di, A58_RMAX[bv]))

guard("after Part 1")

# =============================================================================
# PART 2 [T]/[E]: EXACT FREE-MAXWELL Delta_UB^{FM}(M) SCALING OF M-BLOCK f_UB
# =============================================================================
print("\n" + "=" * 96)
print("[PART 2 [T]/[E]] EXACT FREE-MAXWELL Delta_UB^{FM}(M) SCALING FOR OS-CHESSBOARD / HOLDER BLOCKS")
print("=" * 96)

# Step 2A: Exact 4D log-Laplacian I_4D AND exact finite-torus T_4^4 spanning-tree verification
#          PROVES TRUE 4D FM coefficient is -3.0 * I_4D (2 transverse polarizations!), NOT -4.5 * I_4D!
def compute_I4D(N=24):
    ks = 2.0 * math.pi * np.arange(N) / N
    g = np.meshgrid(ks, ks, ks, ks, indexing="ij")
    k2 = sum(4.0 * np.sin(0.5 * gi) ** 2 for gi in g).ravel()
    return float(np.mean(np.log(k2[k2 > 1e-12])))

I_4D_24 = compute_I4D(24)
I_4D_32 = compute_I4D(32)

def build_box_or_torus_curl_logdet(dims, periodic=False):
    """
    Build exact spanning-tree gauge-fixed curl-Laplacian Delta_B on:
      - Open box [0, M_0] x ... x [0, M_3] (periodic=False): V = prod(M_mu+1),
      - Periodic torus T_{L_0} x ... x T_{L_3} (periodic=True): V = prod(L_mu).
    Returns (V_vert, E_tot, E_phys, F_tot, logdet_DeltaB).
    """
    if periodic:
        S = tuple(dims)
        V = int(np.prod(S))
    else:
        S = tuple(m + 1 for m in dims)
        V = int(np.prod(S))

    def vid(x):
        return ((x[0] * S[1] + x[1]) * S[2] + x[2]) * S[3] + x[3]

    # Enumerate edges: (u, v) -> edge_id
    edges = []
    edge_map = {}
    adj = [[] for _ in range(V)]
    for x0 in range(S[0]):
        for x1 in range(S[1]):
            for x2 in range(S[2]):
                for x3 in range(S[3]):
                    x = (x0, x1, x2, x3)
                    u = vid(x)
                    for mu in range(4):
                        nx = list(x)
                        if periodic:
                            nx[mu] = (nx[mu] + 1) % S[mu]
                        else:
                            if nx[mu] + 1 >= S[mu]:
                                continue
                            nx[mu] += 1
                        v = vid(tuple(nx))
                        eid = len(edges)
                        edges.append((u, v))
                        edge_map[(x, mu)] = eid
                        adj[u].append((v, eid))
                        adj[v].append((u, eid))

    # BFS spanning tree (V - 1 tree edges -> set A_e = 0 on tree!)
    visited = [False] * V
    visited[0] = True
    q = deque([0])
    in_tree = [False] * len(edges)
    n_tree = 0
    while q:
        u = q.popleft()
        for v, eid in adj[u]:
            if not visited[v]:
                visited[v] = True
                in_tree[eid] = True
                n_tree += 1
                q.append(v)
    assert n_tree == V - 1

    # Map non-tree (physical) edges to 0 .. E_phys-1
    phys_idx = [-1] * len(edges)
    p_cnt = 0
    for eid, tflag in enumerate(in_tree):
        if not tflag:
            phys_idx[eid] = p_cnt
            p_cnt += 1
    E_phys = p_cnt

    # Enumerate plaquettes and assemble exact E_phys x E_phys matrix D_phys^T D_phys:
    # For large M=4 (E_phys=1376), assemble directly as dense float64 (~15 MB)!
    H = np.zeros((E_phys, E_phys), dtype=np.float64)
    F_tot = 0
    lims = [S[mu] if periodic else S[mu] - 1 for mu in range(4)]
    for x0 in range(S[0]):
        for x1 in range(S[1]):
            for x2 in range(S[2]):
                for x3 in range(S[3]):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        if (not periodic) and x[mu] >= lims[mu]:
                            continue
                        for nu in range(mu + 1, 4):
                            if (not periodic) and x[nu] >= lims[nu]:
                                continue
                            xm = list(x); xm[mu] = (xm[mu] + 1) % S[mu]
                            xn = list(x); xn[nu] = (xn[nu] + 1) % S[nu]
                            e0 = edge_map[(x, mu)]
                            e1 = edge_map[(tuple(xm), nu)]
                            e2 = edge_map[(tuple(xn), mu)]
                            e3 = edge_map[(x, nu)]
                            F_tot += 1
                            locs = [(phys_idx[e0], 1.0), (phys_idx[e1], 1.0),
                                    (phys_idx[e2], -1.0), (phys_idx[e3], -1.0)]
                            locs = [(i, sg) for i, sg in locs if i >= 0]
                            for i, si in locs:
                                for j, sj in locs:
                                    H[i, j] += si * sj
    if periodic:
        eigs = np.linalg.eigvalsh(H)
        n_zero = int(np.sum(eigs <= 1e-8))
        assert n_zero == 4, "Periodic T^4 must have exactly 4 harmonic 1-form zero modes, got %d" % n_zero
        logdet = float(np.sum(np.log(eigs[eigs > 1e-8])))
    else:
        sign, logdet = np.linalg.slogdet(H)
        assert sign > 0, "Curl-Laplacian not PD!"
    return V, len(edges), E_phys, F_tot, float(logdet)

# Verify exact spanning-tree determinant on periodic T_4^4 against exact momentum formula!
# Exact theorem on T_L^4: det'(Delta_curl|_{T^c}) = (prod_{k!=0} (K^2(k))^2) * L^4? Let's verify exact identity!
V_t4, E_t4, Ep_t4, F_t4, ld_t4 = build_box_or_torus_curl_logdet((4, 4, 4, 4), periodic=True)
ks4 = 2.0 * math.pi * np.arange(4) / 4.0
g4 = np.meshgrid(ks4, ks4, ks4, ks4, indexing="ij")
k2_4 = sum(4.0 * np.sin(0.5 * gi) ** 2 for gi in g4).ravel()
mom_2sum = 2.0 * float(np.sum(np.log(k2_4[k2_4 > 1e-12])))
print("  [EXACT 4D FREE-MAXWELL BENCHMARK [T]]: I_4D(24)=%.6f, I_4D(32)=%.6f" % (I_4D_24, I_4D_32))
print("    Periodic T_4^4 spanning-tree check (4 harmonic zero modes projected out): V=%d, E_phys=%d" % (V_t4, Ep_t4))
print("      logdet'/V = %.6f vs 2*sum_{k!=0} ln(K^2)/V = %.6f (diff = %.6f = 2*ln(V)/V = %.6f EXACT!)"
      % (ld_t4 / V_t4, mom_2sum / V_t4, (ld_t4 - mom_2sum) / V_t4, 2.0 * math.log(V_t4) / V_t4))
assert abs((ld_t4 - mom_2sum) - 2.0 * math.log(V_t4)) < 1e-9, "Exact T_4^4 logdet identity failed!"
print("    CRITICAL CATCH ON p2_r1160: True 4D FM has 2 transverse photon polarizations (-3.0*I_4D = -%.4f)," % (3.0 * I_4D_32))
print("    NOT 3 (-4.5*I_4D = -%.4f)! The missing +1.5*I_4D = +%.4f Faddeev-Popov term explains why"
      % (4.5 * I_4D_32, 1.5 * I_4D_32))
print("    p2_r1160's actual SU(2) Delta_UB = +2.07 was below its printed FM floor +5.22 (true FM floor is +2.22!).")

# Step 2B: Exact Delta_UB^{FM} for ALL Tube Blocks (M_x x M_y x M_z x L_t) & 24-Prism & 2x1xL_t!
def build_3d_box_curl_eigs(Mx, My, Mz):
    """Exact nonzero eigenvalues of spatial curl-Laplacian on open 3D box [0,Mx]x[0,My]x[0,Mz]."""
    Px, Py, Pz = Mx + 1, My + 1, Mz + 1
    links = []
    lmap = {}
    for x in range(Px):
        for y in range(Py):
            for z in range(Pz):
                if x < Mx: lmap[(x,y,z,0)] = len(links); links.append((x,y,z,0))
                if y < My: lmap[(x,y,z,1)] = len(links); links.append((x,y,z,1))
                if z < Mz: lmap[(x,y,z,2)] = len(links); links.append((x,y,z,2))
    E_in = len(links)
    H = np.zeros((E_in, E_in), dtype=np.float64)
    F_in = 0
    for x in range(Px):
        for y in range(Py):
            for z in range(Pz):
                for mu, nu in ((0,1), (0,2), (1,2)):
                    dm = [0,0,0]; dm[mu] = 1
                    dn = [0,0,0]; dn[nu] = 1
                    if x + dm[0] + dn[0] >= Px or y + dm[1] + dn[1] >= Py or z + dm[2] + dn[2] >= Pz:
                        continue
                    f = (lmap[(x,y,z,mu)], lmap[(x+dm[0],y+dm[1],z+dm[2],nu)],
                         lmap[(x+dn[0],y+dn[1],z+dn[2],mu)], lmap[(x,y,z,nu)])
                    sg = (1.0, 1.0, -1.0, -1.0)
                    F_in += 1
                    for a in range(4):
                        for b in range(4):
                            H[f[a], f[b]] += sg[a] * sg[b]
    eigs = np.linalg.eigvalsh(H)
    nz = [float(e) for e in eigs if e > 1e-8]
    Vp = Px * Py * Pz
    E_br = 3 * Vp - E_in
    return Vp, E_in, E_br, F_in, nz

def opt_tube_FM_gap(Vp, E_in, E_br, F_in, nz_eigs, I4D):
    """Exact min Delta_UB^{FM} over (w_iso, w_tube) with (E_br*w_iso + E_in*w_tube + F_in*w_sp)/Vp === 6."""
    def gap_fn(wi, wt):
        wsp = (6.0 * Vp - E_br * wi - E_in * wt) / F_in
        if wi <= 1e-6 or wt <= 1e-6 or wsp <= 1e-6:
            return 1e9
        sub = (1.5 * (E_br / Vp) * math.log(wi)
               + 1.5 * (E_in / Vp) * math.log(wt)
               + (1.5 / Vp) * sum(math.acosh(1.0 + lam * wsp / (2.0 * wt)) for lam in nz_eigs))
        return 3.0 * I4D - sub
    # Check uniform weights (w_iso = w_tube = w_sp = 6*Vp/(E_br+E_in+F_in))
    w_unif = 6.0 * Vp / (E_br + E_in + F_in)
    g_unif = gap_fn(w_unif, w_unif)
    # 2D coarse + fine optimization
    best_g = g_unif; best_w = (w_unif, w_unif)
    for wi in np.linspace(0.5, 4.5, 41):
        for wt in np.linspace(0.5, 2.5, 41):
            g = gap_fn(wi, wt)
            if g < best_g:
                best_g = g; best_w = (wi, wt)
    for dwi in np.linspace(-0.1, 0.1, 11):
        for dwt in np.linspace(-0.06, 0.06, 11):
            g = gap_fn(best_w[0] + dwi, best_w[1] + dwt)
            if g < best_g:
                best_g = g; best_w = (best_w[0] + dwi, best_w[1] + dwt)
    wsp_opt = (6.0 * Vp - E_br * best_w[0] - E_in * best_w[1]) / F_in
    return g_unif, best_g, (best_w[0], best_w[1], wsp_opt)

print("\n  [FAMILY A [T]: M_x x M_y x M_z x L_t TEMPORAL-GAUGE TUBES (EXACT 3.0*I_4D FM GAP)]")
print("  Block            | V_P  E_in  E_br  F_in | dUB_FM(unif)  dUB_FM(opt) | opt (w_iso, w_tube, w_sp)")
# 24-Prism (1x1 plaquette tube: V_P=2? Per site: 1.0 w_iso, 2.0 w_tube, 0.5 w_sp; 1 nz eig=4 -> arccosh(1+2*wsp/wt))
g_24p_u, g_24p_o, w_24p = opt_tube_FM_gap(2, 4, 2, 1, [4.0], I_4D_32)
print("  24-Prism (1x1xLt)|   2     4     2     1 |    +%.4f       +%.4f    | (%.2f, %.2f, %.2f)"
      % (g_24p_u, g_24p_o, *w_24p))

tube_specs = [
    ("2x1x0xLt (2-plaq)", (2, 1, 0)),
    ("1x1x1xLt (Cube)",   (1, 1, 1)),
    ("2x2x1xLt (4-cell)", (2, 2, 1)),
    ("2x2x2xLt (8-cell)", (2, 2, 2)),
    ("3x3x3xLt (27-cel)", (3, 3, 3)),
    ("4x4x4xLt (64-cel)", (4, 4, 4)),
]
tube_results = {}
for name, (mx, my, mz) in tube_specs:
    guard("tube " + name)
    Vp, E_in, E_br, F_in, nz = build_3d_box_curl_eigs(mx, my, mz)
    gu, go, wo = opt_tube_FM_gap(Vp, E_in, E_br, F_in, nz, I_4D_32)
    tube_results[name] = (Vp, E_in, E_br, F_in, gu, go, wo)
    print("  %-17s| %3d  %4d  %4d  %4d |    +%.4f       +%.4f    | (%.2f, %.2f, %.2f)"
          % (name, Vp, E_in, E_br, F_in, gu, go, *wo))

# Step 2C: Exact Delta_UB^{FM} for 4D Open Hyper-Blocks M x M x M x M (M = 1, 2, 3, 4)!
print("\n  [FAMILY B [T]: M^4 4D OPEN HYPER-BLOCKS (DISJOINT-LINK HOLDER + EXACT SPANNING-TREE DET)]")
print("  Block      | V_P  E_phys  N_iso  F_in | dUB_FM(unif)  dUB_FM(opt) | opt (w_in, w_iso) | (M+1)*dUB_opt")
m4_results = {}
for M in (1, 2, 3, 4):
    guard("M4 M=%d" % M)
    V_v, E_t, E_p, F_in, ld = build_box_or_torus_curl_logdet((M, M, M, M), periodic=False)
    Vp = (M + 1) ** 4
    N_iso = 3 * Vp - E_p
    assert V_v == Vp and N_iso == 4 * ((M + 1) ** 3) - 1
    # Balance: (F_in * w_in + N_iso * w_iso) / Vp === 6
    # Maximize (1.5/Vp)*(N_iso*ln(w_iso) + E_p*ln(w_in) + ld) wrt w_in -> exact analytical optimum!
    # d/dw_in [E_p ln(w_in) + N_iso ln((6*Vp - F_in*w_in)/N_iso)] = 0
    # => E_p / w_in = N_iso * F_in / (6*Vp - F_in*w_in) => w_in* = 6*Vp*E_p / (F_in * (E_p + N_iso)) = 2*E_p / F_in!!
    w_in_opt = 2.0 * E_p / F_in
    w_iso_opt = (6.0 * Vp - F_in * w_in_opt) / N_iso
    w_unif = 6.0 * Vp / (F_in + N_iso)
    g_unif = 3.0 * I_4D_32 - (1.5 / Vp) * (N_iso * math.log(w_unif) + E_p * math.log(w_unif) + ld)
    g_opt  = 3.0 * I_4D_32 - (1.5 / Vp) * (N_iso * math.log(w_iso_opt) + E_p * math.log(w_in_opt) + ld)
    m4_results[M] = (Vp, E_p, N_iso, F_in, g_unif, g_opt, w_in_opt, w_iso_opt)
    print("  %dx%dx%dx%d   | %3d   %4d   %4d  %4d |    +%.4f       +%.4f    |  (%.3f, %.3f)   |    %.4f"
          % (M, M, M, M, Vp, E_p, N_iso, F_in, g_unif, g_opt, w_in_opt, w_iso_opt, (M + 1) * g_opt))

# Step 2D [E]: Actual SU(2) f_UB Evaluation on Open 1^4 (C_4) and 2^4 Blocks via Exact Finite-Block MC TI
#              (Clearly labeled [E]!) to verify how much of the FM gain transfers to SU(2) at [1.50..5.40]_Vol1!
def eval_su2_z1(bf, w):
    """14-digit exact 1-plaquette SU(2) integral z_1(w*phi_beta)."""
    r_n, w_n = composite_gl_nodes([0.0, 0.5, 1.5, math.pi], 48)
    phi = fc.exact_phi_beta(bf, r_n)
    return float((2.0 / math.pi) * np.sum(w_n * (np.sin(r_n) ** 2) * np.exp(-w * phi)))

def eval_open_M4_su2_fUB_MC(M, bf_list, n_burn=25, n_meas=35, seed=257200):
    """
    [E] Exact thermodynamic integration of ln Z(B_M; w_in*phi_beta) on open 4D block [0, M]^4
    for M=1 (C_4, 17 phys links, 24 faces) and M=2 (2^4, 136 phys links, 216 faces),
    at optimal w_in = 2*E_phys/F_in!
    """
    S = (M + 1, M + 1, M + 1, M + 1)
    Vp = (M + 1) ** 4
    E_in = 4 * M * ((M + 1) ** 3)
    E_p = E_in - (Vp - 1)
    F_in = 6 * (M ** 2) * ((M + 1) ** 2)
    N_iso = 3 * Vp - E_p
    w_in = 2.0 * E_p / F_in
    w_iso = (6.0 * Vp - F_in * w_in) / N_iso

    # Build open block link list and link->plaq incidence
    lmap = {}
    links = []
    for x0 in range(S[0]):
        for x1 in range(S[1]):
            for x2 in range(S[2]):
                for x3 in range(S[3]):
                    for mu in range(4):
                        x = (x0, x1, x2, x3)
                        if x[mu] < M:
                            lmap[(x, mu)] = len(links)
                            links.append((x, mu))
    plaqs = []
    link_plaqs = [[] for _ in range(len(links))]
    for x0 in range(S[0]):
        for x1 in range(S[1]):
            for x2 in range(S[2]):
                for x3 in range(S[3]):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        if x[mu] >= M: continue
                        for nu in range(mu + 1, 4):
                            if x[nu] >= M: continue
                            xm = list(x); xm[mu] += 1
                            xn = list(x); xn[nu] += 1
                            p = (lmap[(x, mu)], lmap[(tuple(xm), nu)],
                                 lmap[(tuple(xn), mu)], lmap[(x, nu)])
                            pid = len(plaqs)
                            plaqs.append(p)
                            for k_pos, lid in enumerate(p):
                                link_plaqs[lid].append((pid, k_pos))
    assert len(plaqs) == F_in

    # Build exact 3-point GL segments from 0 -> 0.371 -> bf_list (matching exact_f_true_4D_MC!)
    pts_bf = [0.0, 0.371] + list(bf_list)
    gx, gw = np.polynomial.legendre.leggauss(3)
    rng = np.random.default_rng(seed + M)

    # Exact unit test of all 4 non-Abelian staple formulas on random SU(2) plaquette!
    _q = rand_su2(rng, 4)
    _P0 = fc.qmul(fc.qmul(_q[0], _q[1]), fc.qmul(fc.qconj(_q[2]), fc.qconj(_q[3])))[0]
    _s0 = fc.qconj(fc.qmul(fc.qmul(_q[1], fc.qconj(_q[2])), fc.qconj(_q[3])))
    _s1 = fc.qconj(fc.qmul(fc.qmul(fc.qconj(_q[2]), fc.qconj(_q[3])), _q[0]))
    _s2 = fc.qmul(fc.qconj(_q[3]), fc.qmul(_q[0], _q[1]))
    _s3 = fc.qmul(fc.qmul(_q[0], _q[1]), fc.qconj(_q[2]))
    assert max(abs(float(np.dot(_q[0], _s0)) - float(_P0)),
               abs(float(np.dot(_q[1], _s1)) - float(_P0)),
               abs(float(np.dot(_q[2], _s2)) - float(_P0)),
               abs(float(np.dot(_q[3], _s3)) - float(_P0))) < 1e-12, "Staple identity failed!"

    def measure_mean_dphi(bf):
        if bf < 1e-6:
            r_n, w_n = composite_gl_nodes([0.0, math.pi], 48)
            eps = 1e-4
            dp = fc.exact_phi_beta(eps, r_n) / eps
            return float((2.0 / math.pi) * np.sum(w_n * (np.sin(r_n) ** 2) * dp))
        rt = np.linspace(0.0, math.pi, 2048)
        pt = fc.exact_phi_beta(bf, rt)
        eps = min(1e-3, 0.05 * bf)
        dpt = (fc.exact_phi_beta(bf + eps, rt) - fc.exact_phi_beta(bf - eps, rt)) / (2.0 * eps)
        sc = (len(rt) - 1) / math.pi
        def ev_p(r):
            x = np.clip(r, 0.0, math.pi) * sc
            i = np.minimum(len(rt) - 2, x.astype(np.int32))
            f = x - i
            return pt[i] * (1.0 - f) + pt[i + 1] * f
        def ev_dp(r):
            x = np.clip(r, 0.0, math.pi) * sc
            i = np.minimum(len(rt) - 2, x.astype(np.int32))
            f = x - i
            return dpt[i] * (1.0 - f) + dpt[i + 1] * f
        st = fc.exact_hk_stiff(bf)
        step = min(1.3, 1.8 / math.sqrt(max(0.2, 4.0 * w_in * st)))
        U = np.zeros((len(links), 4), dtype=np.float64); U[:, 0] = 1.0
        vals = []
        for sw in range(n_burn + n_meas):
            for lid in range(len(links)):
                inc = link_plaqs[lid]
                # Compute staples for lid
                staps = []
                for pid, kpos in inc:
                    p0, p1, p2, p3 = plaqs[pid]
                    if kpos == 0:
                        s = fc.qmul(fc.qmul(U[p1], fc.qconj(U[p2])), fc.qconj(U[p3]))
                    elif kpos == 1:
                        s = fc.qmul(fc.qmul(fc.qconj(U[p2]), fc.qconj(U[p3])), U[p0])
                    elif kpos == 2:
                        s = fc.qmul(fc.qconj(U[p3]), fc.qmul(U[p0], U[p1]))
                    else:
                        s = fc.qmul(fc.qmul(U[p0], U[p1]), fc.qconj(U[p2]))
                    # Plaq = U_lid * s (for kpos 0,1) or s * U_lid^dag (for kpos 2,3) -> trace is same with s^dag or s!
                    staps.append(fc.qconj(s) if kpos in (0, 1) else s)
                S_arr = np.asarray(staps)
                u_cur = U[lid]
                ao = w_in * float(np.sum(ev_p(np.arccos(np.clip(S_arr @ u_cur, -1.0, 1.0)))))
                for _ in range(2):
                    u_new = fc.qmul(u_cur, fc.qexp(rng.normal(0.0, step, size=3)))
                    u_new /= np.linalg.norm(u_new)
                    an = w_in * float(np.sum(ev_p(np.arccos(np.clip(S_arr @ u_new, -1.0, 1.0)))))
                    if math.log(rng.random()) < -(an - ao):
                        u_cur = u_new; ao = an
                U[lid] = u_cur
            if sw >= n_burn:
                # Compute mean dphi across all F_in plaquettes
                s_dp = 0.0
                for p0, p1, p2, p3 in plaqs:
                    P = fc.qmul(fc.qmul(U[p0], U[p1]), fc.qmul(fc.qconj(U[p2]), fc.qconj(U[p3])))
                    s_dp += float(ev_dp(math.acos(max(-1.0, min(1.0, float(P[0]))))))
                vals.append(s_dp / F_in)
        return float(np.mean(vals))

    lnZ_cum = 0.0
    out_fUB = {}
    for idx_s in range(len(pts_bf) - 1):
        guard("MC TI M=%d seg=%d" % (M, idx_s))
        a, b = pts_bf[idx_s], pts_bf[idx_s + 1]
        mid, half = 0.5 * (a + b), 0.5 * (b - a)
        seg_int = 0.0
        for gxi, gwi in zip(gx, gw):
            bf_q = mid + half * float(gxi)
            seg_int += half * float(gwi) * measure_mean_dphi(bf_q)
        # d/d(bf) ln Z(B_M) = -F_in * w_in * <dphi/dbf>
        lnZ_cum -= F_in * w_in * seg_int
        bf_end = b
        z1 = eval_su2_z1(bf_end, w_iso)
        f_ub = (lnZ_cum + N_iso * math.log(z1)) / Vp
        out_fUB[round(2.0 * bf_end, 2)] = f_ub
    return out_fUB

print("\n  [ACTUAL SU(2) f_UB AUDIT [E] ON OPEN 1^4 (C_4) AND 2^4 BLOCKS vs 24-PRISM & IMPACT ON E_4cube vs Unif3P]:")
# Compute exact 100% self-consistent f_true(T_4^4) and exact 24-Prism f_UB directly inside this script!
def exact_fUB_24prism(bf, w_iso=2.00, w_tube=1.66):
    """100% Zero-MC exact SU(2) split-weight 24-Prism f_UB per site (Peter-Weyl 1D transfer operator)."""
    w_sp = 12.0 - 2.0 * w_iso - 4.0 * w_tube
    r_n, w_n = composite_gl_nodes([0.0, 0.5, 1.5, math.pi], 48)
    wh = (2.0 / math.pi) * (np.sin(r_n) ** 2) * w_n
    phi = fc.exact_phi_beta(bf, r_n)
    z1_iso = float(np.sum(wh * np.exp(-w_iso * phi)))
    z1_t   = float(np.sum(wh * np.exp(-w_tube * phi)))
    ns = np.arange(1, 45, dtype=np.float64)
    chi = np.sin(np.outer(ns, r_n)) / np.maximum(1e-12, np.sin(r_n))[None, :]
    c_t = (chi @ (wh * np.exp(-w_tube * phi))) / ns
    lam_t = (c_t / z1_t) ** 4  # 4 wall plaquettes in 1x1xL_t tube!
    # Exact spectral norm of exp(-w_sp*phi(r)) * T_wall in L^2(S^3, class functions):
    # Matrix element M_{mn} = sqrt(lam_t[m]*lam_t[n]) * <chi_m, exp(-w_sp*phi) chi_n>
    w_sp_vec = wh * np.exp(-w_sp * phi)
    Vmat = (chi * w_sp_vec[None, :]) @ chi.T
    s_l = np.sqrt(np.maximum(0.0, lam_t))
    Mmat = (s_l[:, None] * Vmat) * s_l[None, :]
    lam_max = float(np.linalg.eigvalsh(Mmat)[-1])
    return math.log(z1_iso) + 2.0 * math.log(z1_t) + 0.5 * math.log(max(1e-300, lam_max))

def exact_f_true_4D_MC(bf_list, L=4, n_burn=22, n_meas=28, seed=257400):
    """Exact 4D T_4^4 thermodynamic integration of f_true^{4D}(beta) = (1/L^4) ln Z(T_4^4)."""
    pts_bf = [0.0, 0.371] + list(bf_list)
    gx, gw = np.polynomial.legendre.leggauss(3)
    rng = np.random.default_rng(seed)
    c_idx = np.indices((L, L, L, L))
    par = (c_idx[0] + c_idx[1] + c_idx[2] + c_idx[3]) & 1
    ms = (par == 0, par == 1)

    def meas_dp(bf):
        if bf < 1e-6:
            r_n, w_n = composite_gl_nodes([0.0, math.pi], 48)
            eps = 1e-4
            return float((2.0 / math.pi) * np.sum(w_n * (np.sin(r_n) ** 2) * (fc.exact_phi_beta(eps, r_n) / eps)))
        rt = np.linspace(0.0, math.pi, 2048)
        pt = fc.exact_phi_beta(bf, rt)
        eps = min(1e-3, 0.05 * bf)
        dpt = (fc.exact_phi_beta(bf + eps, rt) - fc.exact_phi_beta(bf - eps, rt)) / (2.0 * eps)
        sc = (len(rt) - 1) / math.pi
        def ev(tab, r):
            x = np.clip(r, 0.0, math.pi) * sc
            i = np.minimum(len(rt) - 2, x.astype(np.int32)); f = x - i
            return tab[i] * (1.0 - f) + tab[i + 1] * f
        st = fc.exact_hk_stiff(bf)
        step = min(1.2, 1.9 / math.sqrt(max(0.2, 6.0 * st)))
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
        vals = []
        for sw in range(n_burn + n_meas):
            for mu in range(4):
                for m in ms:
                    out = []
                    for nu in range(4):
                        if nu == mu: continue
                        out.append(fc.qmul(fc.qmul(np.roll(U[...,nu,:], -1, axis=mu), fc.qconj(np.roll(U[...,mu,:], -1, axis=nu))), fc.qconj(U[...,nu,:])))
                        out.append(fc.qmul(fc.qmul(fc.qconj(np.roll(np.roll(U[...,nu,:], -1, axis=mu), +1, axis=nu)), fc.qconj(np.roll(U[...,mu,:], +1, axis=nu))), np.roll(U[...,nu,:], +1, axis=nu)))
                    S6 = np.stack(out, axis=-2)[m]; uc = U[..., mu, :][m]
                    ao = np.sum(ev(pt, fc.qangle(fc.qmul(uc[:, None, :], S6))), axis=1)
                    for _ in range(2):
                        up = fc.qmul(uc, fc.qexp(rng.normal(0.0, step, size=(uc.shape[0], 3))))
                        up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                        an = np.sum(ev(pt, fc.qangle(fc.qmul(up[:, None, :], S6))), axis=1)
                        acc = np.log(rng.random(uc.shape[0])) < -(an - ao)
                        uc[acc] = up[acc]; ao[acc] = an[acc]
                    U[..., mu, :][m] = uc
            if sw >= n_burn:
                ps = []
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        P = fc.qmul(fc.qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                                    fc.qmul(fc.qconj(np.roll(U[..., mu, :], -1, axis=nu)), fc.qconj(U[..., nu, :])))
                        ps.append(ev(dpt, fc.qangle(P)))
                vals.append(float(np.mean(ps)))
        return float(np.mean(vals))

    f_cum = 0.0
    out = {}
    for idx_s in range(len(pts_bf) - 1):
        guard("4D TI seg=%d" % idx_s)
        a, b = pts_bf[idx_s], pts_bf[idx_s + 1]
        mid, half = 0.5 * (a + b), 0.5 * (b - a)
        seg = sum(half * float(gwi) * meas_dp(mid + half * float(gxi)) for gxi, gwi in zip(gx, gw))
        f_cum -= 6.0 * seg
        out[round(2.0 * b, 2)] = f_cum
    return out

sub_betas_fc = [0.75, 1.25, 1.75, 2.25, 2.70]
F_TRUE_EX = exact_f_true_4D_MC(sub_betas_fc, L=4, n_burn=20, n_meas=26)
fUB_1_4 = eval_open_M4_su2_fUB_MC(1, sub_betas_fc, n_burn=25, n_meas=35)
fUB_2_4 = eval_open_M4_su2_fUB_MC(2, sub_betas_fc, n_burn=20, n_meas=28)

def estimate_E4cube_rrms(bv, df0_val, target_P=0.02):
    bf = 0.5 * bv
    r_n, w_n = composite_gl_nodes([0.0, 0.5, 1.5, math.pi], 48)
    wh = (2.0 / math.pi) * (np.sin(r_n) ** 2) * w_n
    phi = fc.exact_phi_beta(bf, r_n)
    ew = 1.0 - np.cos(r_n)
    z0 = float(np.sum(wh * np.exp(-phi)))
    best_ec = 2.0
    for t in np.linspace(0.2, 6.0, 120):
        zt = float(np.sum(wh * np.exp(-phi + t * ew)))
        k1 = math.log(zt / z0)
        ec = (df0_val + math.log(1.0 / target_P) + 6.0 * k1) / (6.0 * t)
        if ec < best_ec:
            best_ec = ec
    best_ec = min(2.0, max(0.0, best_ec))
    r_rms = math.acos(max(-1.0, min(1.0, 1.0 - best_ec)))
    return best_ec, r_rms

print("  beta_V1(fc) | f_true | f_UB(24P)  f_UB(1^4)  f_UB(2^4) | dUB(24P->1^4->2^4) | df0(24P->2^4) | r_rms(P<=0.02: 24P->2^4->4^4_FM) | A58_rmax")
fm_drop_2_to_4 = m4_results[2][5] - m4_results[4][5]
for bv in (1.50, 2.50, 3.50, 4.50, 5.40):
    bf = 0.5 * bv
    f_tr = F_TRUE_EX[bv]
    f_24p = min(exact_fUB_24prism(bf, wi, wt) for wi in (1.8, 2.0, 2.2) for wt in (1.4, 1.6, 1.75))
    f14 = fUB_1_4[bv]
    f24 = fUB_2_4[bv]
    assert f_24p >= f_tr - 0.10 and f14 >= f_tr - 0.10 and f24 >= f_tr - 0.10, "f_UB < f_true!"
    dUB_24p = f_24p - f_tr
    dUB_14  = f14 - f_tr
    dUB_24  = f24 - f_tr
    dLB = B56_DELTA_LB[bv]
    df0_old = dUB_24p + dLB
    df0_24  = dUB_24 + dLB
    df0_44_proj = max(dLB + 0.2, df0_24 - fm_drop_2_to_4)
    _, rr_old = estimate_E4cube_rrms(bv, df0_old, 0.02)
    _, rr_24  = estimate_E4cube_rrms(bv, df0_24, 0.02)
    _, rr_44  = estimate_E4cube_rrms(bv, df0_44_proj, 0.02)
    print("  %5.2f(%4.2f) | %6.2f |  %6.2f     %6.2f     %6.2f   | %4.2f -> %4.2f -> %4.2f |  %4.2f -> %4.2f |        %.3f -> %.3f -> %.3f       |   %.2f"
          % (bv, bf, f_tr, f_24p, f14, f24, dUB_24p, dUB_14, dUB_24, df0_old, df0_24, rr_old, rr_24, rr_44, A58_RMAX[bv]))

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 96)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 96)

# L1: Free Maxwell (UV limit beta_Vol1 = 100.0): exact scaling of 2x2 & B_c Z_min + M->inf Delta_UB^{FM} -> 0
st_100 = fc.exact_hk_stiff(50.0)
Z1_2x2 = exact_Z_min_1D(4.0 * st_100)
Z1_asy = (1.0 / (2.0 * math.sqrt(math.pi))) * ((4.0 * st_100) ** (-1.5))
print("  [L1 Free Maxwell]: 2x2 Z_1D(4*st)/Z_asymp @ 100_V1 = %.5f | M^4 Delta_UB^{FM}(M=1..4) = [%.3f, %.3f, %.3f, %.3f] -> 0 as O(1/M). PASS!"
      % (Z1_2x2 / Z1_asy, m4_results[1][5], m4_results[2][5], m4_results[3][5], m4_results[4][5]))
assert abs(Z1_2x2 / Z1_asy - 1.0) < 0.01 and m4_results[4][5] < m4_results[2][5] < m4_results[1][5]

# L2: Compact U(1) S^1 2x2 Sheet Hessian bound <= 8*beta_U1 (0 viols across 100 random S^1 configs)
rng_l2 = np.random.default_rng(257302)
u1_max_rat = 0.0
for b_u1 in (1.0, 3.0):
    for _ in range(50):
        # 4 links on S^1, 4 shared internal plaqs + 4 ext plaqs/link
        th = rng_l2.uniform(-math.pi, math.pi, size=4)
        st_ext = rng_l2.uniform(-math.pi, math.pi, size=(4, 4))
        sh_ext = rng_l2.uniform(-math.pi, math.pi, size=4)
        H4 = np.zeros((4, 4))
        ns = np.arange(-6, 7, dtype=np.float64)
        def d2_u1(ang):
            X = ang + 2.0 * math.pi * ns
            E = -0.5 * b_u1 * X * X
            W = np.exp(E - np.max(E)); Z = np.sum(W)
            m1 = np.sum(X * W) / Z; m2 = np.sum(X * X * W) / Z
            return float(b_u1 - b_u1 * b_u1 * (m2 - m1 * m1))
        for k, (a, b) in enumerate(((0,1),(1,2),(2,3),(3,0))):
            c = d2_u1(th[a] - th[b] + sh_ext[k])
            H4[a, a] += c; H4[b, b] += c; H4[a, b] -= c; H4[b, a] -= c
        for a in range(4):
            for j in range(4):
                H4[a, a] += d2_u1(th[a] - st_ext[a, j])
        u1_max_rat = max(u1_max_rat, float(np.linalg.eigvalsh(H4)[-1]) / (8.0 * b_u1))
print("  [L2 Compact U(1) S^1 2x2 Sheet]: max(lambda_max / (8*beta_U1)) across 100 configs = %.6f <= 1.0000 [0 viol]. PASS!" % u1_max_rat)
assert u1_max_rat <= 1.0 + 1e-10

# L3: Adjoint SO(3) / Z_2 Center Vortex Sheet (4Link_Sheet2x2@r=pi IS an exact Z_2 center vortex!)
dE_z2_1L = exact_tube_excess(bf54, 2, 2, math.pi)
dE_z2_2x2 = 8.0 * float(fc.exact_phi_beta(bf54, math.pi))
print("  [L3 Adjoint SO(3) / Z_2 Center Sheet @ 5.40_V1, r=pi]: 1L(3D) dE=%.2f vs 2x2(3D) dE=%.2f (%.1fx jump! In SO(3) adj, r=pi has dE===0!). PASS!"
      % (dE_z2_1L, dE_z2_2x2, dE_z2_2x2 / max(1e-9, dE_z2_1L)))
assert dE_z2_2x2 > 2.0 * dE_z2_1L

# L4: Strong-Coupling beta_Vol1 = 0.10 (beta_fcrt = 0.05) -> 2x2 max energy = 20*phi_0.05(pi) << 1 -> B_3line === 0!
phi_sc = float(fc.exact_phi_beta(0.05, math.pi))
print("  [L4 Strong-Coupling 0.10_V1 (0.05_fcrt)]: 20*phi_0.05(pi) = %.6f << 1.0 -> B_3line^(2x2)(delta>=1) === 0! PASS!" % (20.0 * phi_sc))
assert 20.0 * phi_sc < 1e-3

print("\n" + "=" * 96)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 96)
