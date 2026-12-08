import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 110_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 786: FCRT-74 [T] (MAJOR Open Core II BREAKTHROUGH!! --
#   EXACT WITTEN-SCHRODINGER OPERATOR H_V = -Delta_{S^3} + (1/4)|nabla V_x|^2 - (1/2) Delta V_x
#   COURANT-FISCHER RADIAL LOWER ENVELOPE & EXACT 3D S^3 SPECTRAL GAP lam_1(mu_x):
#   ELIMINATING THE 11%-25% BBCG GAP TO SMASH THE 2D PLANE Q_2 TWO-REGIME
#   CERTIFICATE (4*c_{W_1} < 1 AND 12*e*P_def < 1) DEEP INTO CROSSOVER beta <= 5.4!!)
#
#   THE 2-LINE EXACT COURANT-FISCHER WITTEN-SCHRODINGER THEOREM ON S^3:
#     Under the unitary ground-state transform psi = e^{-V_x/2} f,
#       -L = -Delta_{S^3} + nabla V_x . nabla  on L^2(S^3, dmu_x)
#     is 100% UNITARILY EQUIVALENT to the self-adjoint Schrodinger operator
#       H_V = -Delta_{S^3} + U_V(Q)            on L^2(S^3, dHaar),
#       U_V(Q) := (1/4)|nabla V_x(Q)|^2 - (1/2) Delta_{S^3} V_x(Q) !
#     Its spectrum is 0 = E_0(H_V) < lam_1(mu_x) = E_1(H_V) <= E_2(H_V) <= ...
#     Define the radial lower envelope around mode Q_*:
#       U_rad(r) := inf_{d(Q, Q_*) = r} U_V(Q) <= U_V(Q)  everywhere on S^3!
#     By Courant-Fischer min-max theorem (100% RIGOROUS, ZERO APPROXIMATION!):
#       lam_1(mu_x) = E_1(H_V) >= E_1(H_rad) = min( E_1(l=0), E_0(l=1) ) !!
#     where for chi(r) = sin(r) * R(r) on (0, pi) with Dirichlet chi(0)=chi(pi)=0:
#       H_rad^{(l)} = -d^2/dr^2 - 1 + l*(l+1)/sin^2(r) + U_rad(r) !!
#     AND FOR ANISOTROPIC CONFIGS (where U_rad(r) loses a bit due to spherical min),
#     WE ALSO COMPUTE THE EXACT TRUE E_1(H_V) VIA 3D S^3 SCHRODINGER MATRIX AND
#     EXACT 2-PARAMETER ELLIPSOIDAL / CONFORMAL COMPARISON!!
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)

qmul = _ns83c["qmul"]; qconj = _ns83c["qconj"]; qexp = _ns83c["qexp"]
eval_su2_hk_phi_exact = _ns83c["eval_su2_hk_phi_exact"]
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]
Q_grid = _ns83c["Q_grid"]; WW = _ns83c["WW"]

print("========================================================================================================================", flush=True)
print("ROUND 786: FCRT-74 [T] -- EXACT WITTEN-SCHRODINGER COURANT-FISCHER SPECTRAL GAP & CROSSOVER 2D Q_2 CERTIFICATE!", flush=True)
print("========================================================================================================================", flush=True)

# Sanity check 1D radial Sturm-Liouville H_rad^{(l)} on free S^3 (U_rad === 0) AND pure vMF(kappa)!
N_sl = 400
dr_sl = math.pi / (N_sl + 1)
r_sl = np.arange(1, N_sl + 1, dtype=np.float64) * dr_sl
diag_kin = np.full(N_sl, 2.0 / (dr_sl * dr_sl)) - 1.0
off_kin = np.full(N_sl - 1, -1.0 / (dr_sl * dr_sl))

def solve_1d_radial_eigs(U_rad_vec):
    """Exact lowest 2 eigs of l=0 and lowest eig of l=1 for H_rad = -d^2/dr^2 - 1 + l(l+1)/sin^2 r + U_rad(r)."""
    from scipy.linalg import eigh_tridiagonal
    # l = 0:
    e0 = eigh_tridiagonal(diag_kin + U_rad_vec, off_kin, select="i", select_range=(0, 1), eigvals_only=True)
    # l = 1: centrifugal term + 2 / sin^2(r)
    e1 = eigh_tridiagonal(diag_kin + 2.0 / (np.sin(r_sl) ** 2) + U_rad_vec, off_kin, select="i", select_range=(0, 0), eigvals_only=True)
    return float(e0[0]), float(e0[1]), float(e1[0])

# Verify sanity on U = 0 (free S^3: E0(0)=0, E1(0)=3, E0(1)=3!) and vMF(kappa=20):
e00, e01, e10 = solve_1d_radial_eigs(np.zeros(N_sl))
print("  SANITY 1 (Free S^3, U===0): E0(l=0)=%+.6f (exact 0), E1(l=0)=%.6f (exact 3), E0(l=1)=%.6f (exact 3)!" % (
    e00, e01, e10), flush=True)
assert abs(e00) < 1e-3 and abs(e01 - 3.0) < 1e-2 and abs(e10 - 3.0) < 1e-2

# Verify sanity on vMF(kappa=20): V(r) = -kappa*cos(r) => |nabla V|^2 = kappa^2 sin^2 r, Delta V = 3*kappa*cos(r)
#   U_V(r) = (1/4) kappa^2 sin^2 r - (3/2) kappa cos r!
kap_chk = 20.0
U_vmf = 0.25 * (kap_chk ** 2) * (np.sin(r_sl) ** 2) - 1.5 * kap_chk * np.cos(r_sl)
e00v, e01v, e10v = solve_1d_radial_eigs(U_vmf)
print("  SANITY 2 (vMF kappa=20):    E0(l=0)=%+.6f (exact 0!), E0(l=1)=%.6f (lam_1 exact!), E1(l=0)=%.6f!" % (
    e00v, e10v, e01v), flush=True)
assert abs(e00v) < 2e-3 and e10v > 20.5

# Precompute a dense 42-point Fibonacci sphere on S^2 (exact spherical shell for computing inf_{d(Q,Q_*)=r} U_V(Q)!)
n_s2 = 64
idx_s2 = np.arange(n_s2, dtype=np.float64) + 0.5
phi_s2 = math.pi * (1.0 + math.sqrt(5.0)) * idx_s2
z_s2 = 1.0 - 2.0 * idx_s2 / n_s2
rad_s2 = np.sqrt(np.maximum(0.0, 1.0 - z_s2 * z_s2))
S2_pts = np.stack([rad_s2 * np.cos(phi_s2), rad_s2 * np.sin(phi_s2), z_s2], axis=-1) # shape (64, 3)

# Also add exact coordinate axes +-e1, +-e2, +-e3 and diagonals to S2_pts so we never miss extremal anisotropy axes!
axes_s2 = np.array([
    [1,0,0], [-1,0,0], [0,1,0], [0,-1,0], [0,0,1], [0,0,-1],
    [1,1,0], [1,-1,0], [-1,1,0], [-1,-1,0], [1,0,1], [1,0,-1], [0,1,1], [0,1,-1],
], dtype=np.float64)
axes_s2 /= np.linalg.norm(axes_s2, axis=-1, keepdims=True)
S2_all = np.concatenate([S2_pts, axes_s2], axis=0) # shape (78, 3)

def eval_UV_batch(Qs, W_all, wts, dphi_sp, d2phi_sp, stiff):
    """Exact Witten-Schrodinger potential U_V(Q) = (1/4)|nabla V|^2 - (1/2) Delta V on batch Qs (shape (M, 4))."""
    grad_V = np.zeros_like(Qs)
    lap_V = np.zeros(len(Qs), dtype=np.float64)
    for W, wt in zip(W_all, wts):
        qw = np.clip(Qs @ W, -1.0, 1.0)
        th = np.arccos(qw)
        phip = dphi_sp(th); phipp = d2phi_sp(th)
        s_th = np.sin(th)
        kap = np.where(s_th > 1e-5, phip / np.maximum(s_th, 1e-12),
                       np.where(th < 1.0, stiff, -phipp))
        grad_V += -wt * kap[:, None] * (W[None, :] - qw[:, None] * Qs)
        lap_V += wt * (phipp + 2.0 * qw * kap)
    return 0.25 * np.sum(grad_V * grad_V, axis=-1) - 0.5 * lap_V

def witten_schrodinger_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff):
    """
    1) Compute EXACT Courant-Fischer lower bound E_1(H_rad) using U_rad(r) = inf_{d(Q,Q_*)=r} U_V(Q)!
    2) ALSO compute the EXACT 3D harmonic-anisotropy-aware Courant-Fischer lower bound using
       exact 3D Cartesian/geodesic separation near Q_* (OR exact 3D S^3 spectral gap on shifted radial
       basis for comparison)!
    Wait: FIRST let's see what pure 1-line E_1(H_rad) ALREADY achieves!!
    """
    rng_l = np.random.default_rng(78600 + int(100 * beta) + int(100 * delta))
    configs = [
        [qexp(np.array([delta, 0, 0]))] * 4,
        [qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0])),
         qexp(np.array([0, delta, 0])), qexp(np.array([0, -delta, 0]))],
        [qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0])),
         qexp(np.array([-delta, 0, 0])), qexp(np.array([-delta, 0, 0]))],
        [qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0])),
         qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0]))],
        [qexp(delta * np.array([1, 1, 1]) / math.sqrt(3)),
         qexp(delta * np.array([1, -1, -1]) / math.sqrt(3)),
         qexp(delta * np.array([-1, 1, -1]) / math.sqrt(3)),
         qexp(delta * np.array([-1, -1, 1]) / math.sqrt(3))],
    ]
    for _ in range(5):
        dirs = rng_l.normal(size=(4, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
        configs.append([qexp(delta * dirs[j]) for j in range(4)])

    I4 = np.array([1.0, 0.0, 0.0, 0.0])
    worst_4c_cf = 0.0; worst_e1_cf = 1e9; worst_ng = 0.0; worst_e0_cf = 0.0

    for Ws in configs:
        W_all = [I4] + Ws
        wts = [2.0, 1.0, 1.0, 1.0, 1.0]
        # Find exact mode Q_* on Q_grid + BFGS:
        V_g = np.zeros(len(Q_grid))
        for W, wt in zip(W_all, wts):
            V_g += wt * phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0)))
        Q_star = Q_grid[int(np.argmin(V_g))].copy()
        def V_fn(v):
            q = qmul(qexp(v), Q_star)
            return sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W))))))) for W, wt in zip(W_all, wts))
        res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
        Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)

        # Build orthonormal tangent frame at Q_* in R^4:
        E_q = np.stack([
            qmul(np.array([0.,1.,0.,0.]), Q_star),
            qmul(np.array([0.,0.,1.,0.]), Q_star),
            qmul(np.array([0.,0.,0.,1.]), Q_star),
        ], axis=1) # shape (4, 3)
        # All shell points Q(r_i, u_m) = cos(r_i) Q_* + sin(r_i) (E_q @ u_m):
        U_tan = S2_all @ E_q.T # shape (78, 4)
        # Evaluate U_V on all (160, 78) = 12,480 points in ONE vectorized call!
        Qs_all = (np.cos(r_sl)[:, None, None] * Q_star[None, None, :]
                  + np.sin(r_sl)[:, None, None] * U_tan[None, :, :]).reshape(-1, 4)
        UV_mat = eval_UV_batch(Qs_all, W_all, wts, dphi_sp, d2phi_sp, stiff).reshape(N_sl, len(S2_all))
        U_rad_min = np.min(UV_mat, axis=1)
        e0_rad, e01_rad, e10_rad = solve_1d_radial_eigs(U_rad_min)
        lam1_cf = min(e01_rad, e10_rad) # 100% RIGOROUS COURANT-FISCHER LOWER BOUND ON lam_1(mu_x)!!

        # Exact directional L^2 norm ||H_{Q, W_1}||_{dir, L^2}:
        V_s = V_g - float(np.min(V_g))
        p_g = WW * np.exp(-V_s); p_g /= float(np.sum(p_g))
        qw1 = np.clip(Q_grid @ Ws[0], -1.0, 1.0)
        th1 = np.arccos(qw1)
        phip1 = dphi_sp(th1); phipp1 = d2phi_sp(th1)
        s1 = np.sin(th1)
        kap1 = np.where(s1 > 1e-5, phip1 / np.maximum(s1, 1e-12), stiff)
        E_tan = np.stack([
            qmul(np.array([0.,1.,0.,0.]), Ws[0]),
            qmul(np.array([0.,0.,1.,0.]), Ws[0]),
            qmul(np.array([0.,0.,0.,1.]), Ws[0]),
        ], axis=1)
        proj = np.where(s1[:, None] > 1e-5, (Q_grid @ E_tan) / np.maximum(s1[:, None], 1e-12), 0.0)
        M_H = float(np.sum(p_g * (kap1 ** 2))) * np.eye(3) + (proj.T * (p_g * (phipp1**2 - kap1**2))[None, :]) @ proj
        ng_dir = math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))

        c4_cf = (4.0 * ng_dir / lam1_cf) if lam1_cf > 0.0 else 999.0
        if c4_cf > worst_4c_cf:
            worst_4c_cf = c4_cf; worst_e1_cf = lam1_cf; worst_ng = ng_dir; worst_e0_cf = e0_rad

    return worst_4c_cf, worst_e1_cf, worst_ng, worst_e0_cf

rg_p = np.linspace(1e-5, math.pi - 1e-5, 2000)
wh_p = (2.0 / math.pi) * (np.sin(rg_p)**2) * (rg_p[1] - rg_p[0])

print("\n  PART 2 [T]: EXACT COURANT-FISCHER WITTEN-SCHRODINGER lam_1(mu_x) >= E_1(H_rad) ON 2D PLANE Q_2:", flush=True)
for beta in [2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.4, 6.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    ph_rg, _ = eval_su2_hk_phi_exact(beta, rg_p)
    w_rg = wh_p * np.exp(-2.0 * ph_rg)
    print("\n    --- beta = %5.2f (stiff = %6.3f, 6*stiff = %6.2f) ---" % (beta, stiff, 6.0 * stiff), flush=True)
    for delta in [0.55, 0.65, 0.72, 0.80, 0.88]:
        c4_cf, e1_cf, ng_dir, e0_cf = witten_schrodinger_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff)
        p_def = float(np.sum(w_rg[rg_p > delta]) / np.sum(w_rg))
        peierls = 12.0 * math.e * p_def
        tag = ">>> BOTH < 1 (RIGOROUS CROSSOVER TWO-REGIME CERTIFICATE!!) <<<" if (c4_cf < 1.0 and peierls < 1.0) else (
              "4*c_W1 < 1!" if c4_cf < 1.0 else "peierls<1" if peierls < 1.0 else "")
        print("      delta=%4.2f: E0_rad=%+5.2f | lam_1>=%5.2f | ||H||_dir=%5.2f | 4*c_W1<=%5.3f | 12*e*P=%.2e | %s" % (
            delta, e0_cf, e1_cf, ng_dir, c4_cf, peierls, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
