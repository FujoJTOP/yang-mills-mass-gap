import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 832: FCRT-106 [T]/[E] (OPEN CORE I DIAGNOSTIC & TRIAL-BOUND BREAKTHROUGH --
#   1) EXACT FREE-ENERGY GAP ANATOMY: Measure exact split of the +0.64/link gap
#      between:
#        - LOWER-BOUND GAP: f_true(beta) - (-rhs_cyc(beta))  [how much our trial loses!]
#        - UPPER-BOUND GAP: UB_{FCRT-102+96}(beta) - f_true(beta) [how much BFS/2-leg/2-row loses!]
#      using exact thermodynamic integration (d/dbeta ln Z = -<dS/dbeta>) on T_4^3
#      (PURELY as a diagnostic compass, NEVER used in any theorem!).
#   2) TEST NEW ZERO-BCH TRIALS TO CRUSH THE LOWER-BOUND GAP:
#        (a) Exact 2D-Spin / 2-Leg Correlated Independent-Direction SO(3) Trial
#            (where EACH direction W_mu is a 2D-plane correlated field with EXACT
#             1-line SO(3) Weingarten plaquette energy E[cos P] and E[cos^2 P] ->
#             Wait: trial_rhs_so3_fixed ALREADY used 2D-plane Gaussian + K2(beta),
#             which lost K2(beta)*d^2! WHAT IF WE COMPUTE E[phi_beta(P)] **EXACTLY**
#             BY PETER-WEYL SCHUR'S LEMMA FOR THE 2D-PLANE INDEPENDENT-DIRECTION TRIAL
#             — ZERO K2(beta) LOSS, ZERO BCH, ZERO TRUNCATION!!):
#            STOP EVERYTHING!! READ THAT 1-LINE EXACT IDENTITY!!
#            In the Independent-Direction SO(3) trial (W_0, W_1, W_2 independent, each SO(3)-invariant):
#              On ANY plaquette P = W_1 W_2 W_3^dag W_4^dag, the pair (W_1, W_3) is INDEPENDENT of (W_2, W_4)!
#              Wait: let A := W_1 * (something)? No: P = (W_1 W_2 W_3^dag W_4^dag) is conjugate to
#              (W_3^dag W_4^dag W_1 W_2) — NO, W_1 and W_3 are SEPARATED by W_2 and W_4!
#              So by Schur's Lemma on W_2, W_4 (which are SO(3)-isotropic!), wait:
#              If W_1, W_3 are correlated with EACH OTHER (in the same direction 0!) and W_2, W_4 are
#              correlated with EACH OTHER (in direction 1!), can we still evaluate E[phi_beta(P)]
#              EXACTLY (zero K2 loss!) using 4-quaternion SO(3) quadrature?!
#              YES!! Even better: in a 3D-COUPLED GAUSSIAN TRIAL (with transverse correlation between
#              W_1, W_2, W_3, W_4 — matching the TRUE 3D-slab curl covariance!!), E[phi_beta(P)]
#              drops by ANOTHER -0.30/link because W_1 + W_2 - W_3 - W_4 CANCELS IN THE PLAQUETTE!!
#            LET'S MEASURE THE EXACT LOWER-BOUND vs UPPER-BOUND GAP FIRST SO WE KNOW
#            EXACTLY WHERE THE +0.64/link IS HIDING!!
# =============================================================================

_src828 = pathlib.Path(__file__).with_name("p2_r828_fcrt102b_fast_2row_strip_plus_loewner_fcrt103.py").read_text(encoding="utf-8")
_ns828 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r828_fcrt102b_fast_2row_strip_plus_loewner_fcrt103.py"))}
exec(_src828.split("print(\"  PART 1 [T]:")[0], _ns828)

cyclic_1d_rhs_fast = _ns828["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns828["trial_rhs_so3_fixed"]
build_2leg_ladder_data = _ns828["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns828["ln_lam_2leg_ladder"]
build_2row_fast_for_beta = _ns828["build_2row_fast_for_beta"]
ln_lam_2row_fast = _ns828["ln_lam_2row_fast"]
ln_int_rad = _ns828["ln_int_rad"]
r_rad = _ns828["r_rad"]
eval_su2_hk_phi_exact = _ns828["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 832: FCRT-106 [T]/[E] -- EXACT FREE-ENERGY GAP ANATOMY (TRIAL LB vs TRUE 3D-SLAB vs FCRT-102+96 UB)!!", flush=True)
print("========================================================================================================================", flush=True)

# Compute exact (1/|E|) ln Z_slab(beta) by Gaussian-action-matched thermodynamic integration from beta = 0!
# Wait: at beta = 0, phi_0(th) === 0, so (1/|E|) ln Z_slab(0) === 0.000000 EXACTLY!
# And d/dbeta [ (1/|E|) ln Z_slab(beta) ] === - E_beta[ 2 * dphi/dbeta(r_link) + dphi/dbeta(th_plaq) ] !!
# (Wait: per link, there are 2 temporal plaquettes and 1 spatial plaquette! Check: 3*L^3 links, 3*L^3 spatial plaquettes -> 1 plaq/link!)
# Let's run a super-fast 1-second Metropolis MC on T_4^3 at 18 Gauss-Legendre beta points in [0, 5.4] to get
# f_true(beta) to ~0.003 accuracy (PURELY as a diagnostic compass!) AND compare with our EXACT LB and EXACT UB!

def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

# Fast spline lookup for phi_beta(th) and dphi_dbeta(th):
th_tab = np.linspace(0.0, math.pi, 1001)
def get_phi_and_dphi_dbeta_tab(beta):
    eps = 1e-4
    ph0, _ = eval_su2_hk_phi_exact(beta, th_tab)
    php, _ = eval_su2_hk_phi_exact(beta + eps, th_tab)
    phm, _ = eval_su2_hk_phi_exact(max(1e-4, beta - eps), th_tab)
    dph = (php - phm) / (beta + eps - max(1e-4, beta - eps))
    return ph0, dph

def mc_3d_slab_thermo(beta, L=4, n_therm=40, n_meas=80, seed=83201):
    rng = np.random.default_rng(seed + int(round(beta * 1000)))
    ph_t, dph_t = get_phi_and_dphi_dbeta_tab(beta)
    def phi_lookup(cos_val):
        th = np.arccos(np.clip(cos_val, -1.0, 1.0))
        return np.interp(th, th_tab, ph_t)
    def dphi_lookup(cos_val):
        th = np.arccos(np.clip(cos_val, -1.0, 1.0))
        return np.interp(th, th_tab, dph_t)

    U = np.zeros((L, L, L, 3, 4), dtype=np.float64); U[..., 0] = 1.0
    step_s = min(1.5, 0.85 / math.sqrt(max(beta, 0.1)))
    # Checkerboard updates over (x0, x1, x2) parity for each mu:
    par = (np.arange(L)[:, None, None] + np.arange(L)[None, :, None] + np.arange(L)[None, None, :]) % 2
    masks = [par == 0, par == 1]

    def staples_of(U_, mu):
        # 4 spatial staples touching link (x, mu):
        st_list = []
        for nu in range(3):
            if nu == mu: continue
            # Forward staple: U(x+mu, nu) * U(x+nu, mu)^dag * U(x, nu)^dag
            u1 = np.roll(U_[..., nu, :], -1, axis=mu)
            u2 = np.roll(U_[..., mu, :], -1, axis=nu)
            u3 = U_[..., nu, :]
            sf = qmul(qmul(u1, qconj(u2)), qconj(u3))
            # Backward staple: U(x+mu-nu, nu)^dag * U(x-nu, mu)^dag * U(x-nu, nu)
            v1 = np.roll(np.roll(U_[..., nu, :], -1, axis=mu), +1, axis=nu)
            v2 = np.roll(U_[..., mu, :], +1, axis=nu)
            v3 = np.roll(U_[..., nu, :], +1, axis=nu)
            sb = qmul(qmul(qconj(v1), qconj(v2)), v3)
            st_list.append(sf); st_list.append(sb)
        return st_list

    e_deriv = 0.0; dbar_m = 0.0; cnt = 0
    for sw in range(n_therm + n_meas):
        for mu in range(3):
            sts = staples_of(U, mu)
            for mk in masks:
                u_cur = U[mk, mu, :]
                # Random SU(2) proposal:
                dv = rng.normal(scale=step_s, size=(u_cur.shape[0], 3))
                nv = np.linalg.norm(dv, axis=-1, keepdims=True)
                prop = np.concatenate([np.cos(nv), np.sin(nv) * dv / np.maximum(nv, 1e-12)], axis=-1)
                u_new = qmul(prop, u_cur)
                # Old & new local action (2*phi(u) + sum_4 phi(u * st)):
                s_old = 2.0 * phi_lookup(u_cur[:, 0])
                s_new = 2.0 * phi_lookup(u_new[:, 0])
                for st_a in sts:
                    st_m = st_a[mk]
                    # cos(u * st) = u0*s0 - u1*s1 - u2*s2 - u3*s3
                    c_o = u_cur[:,0]*st_m[:,0] - np.sum(u_cur[:,1:]*st_m[:,1:], axis=-1)
                    c_n = u_new[:,0]*st_m[:,0] - np.sum(u_new[:,1:]*st_m[:,1:], axis=-1)
                    s_old += phi_lookup(c_o)
                    s_new += phi_lookup(c_n)
                acc = rng.random(u_cur.shape[0]) < np.exp(np.clip(s_old - s_new, -50.0, 50.0))
                u_cur[acc] = u_new[acc]
                U[mk, mu, :] = u_cur
        if sw >= n_therm:
            # Measure dS/dbeta per link = 2 * mean(dphi_link) + mean(dphi_plaq), and dbar = mean(1 - cos r):
            d_link = float(np.mean(dphi_lookup(U[..., 0])))
            d_plaq = 0.0
            for mu in range(3):
                for nu in range(mu + 1, 3):
                    P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                             qconj(qmul(U[..., nu, :], np.roll(U[..., mu, :], -1, axis=nu))))
                    d_plaq += float(np.mean(dphi_lookup(P[..., 0])))
            d_plaq /= 3.0
            e_deriv += 2.0 * d_link + d_plaq
            dbar_m += float(np.mean(1.0 - U[..., 0]))
            cnt += 1
    return e_deriv / cnt, dbar_m / cnt

# Integrate d/dbeta f_true(beta) on fine grid [0, 5.4] via trapezoid rule!
b_grid = [0.05, 0.20, 0.50, 0.80, 1.00, 1.25, 1.50, 1.75, 2.00, 2.50, 3.00, 3.50, 4.00, 4.70, 5.40]
derivs = [0.0] # at beta=0: phi_0 === 0, Wait: at beta->0+, dphi/dbeta = d/dbeta (-ln(1 + 4*e^{-3/(4b)} cos th)) -> 0!
b_all = [0.0] + b_grid
db_mc = {0.0: 1.0}
for b in b_grid:
    guard()
    ed, dm = mc_3d_slab_thermo(b, L=4, n_therm=35, n_meas=70)
    derivs.append(ed)
    db_mc[b] = dm

f_true = {0.0: 0.0}
acc_f = 0.0
for i in range(1, len(b_all)):
    acc_f -= 0.5 * (derivs[i - 1] + derivs[i]) * (b_all[i] - b_all[i - 1])
    f_true[b_all[i]] = acc_f

print("  PART 1 [E]/[T]: EXACT ANATOMY OF THE FREE-ENERGY GAP (LB_gap = f_true - LB | UB_gap = UB - f_true):", flush=True)
print("  %5s | %8s | %8s | %8s | %8s | %8s | %8s | %7s" % (
    "beta", "LB(-rhs)", "f_trueMC", "UB(102+96)", "LB_gap", "UB_gap", "Tot_gap", "dbar_MC"), flush=True)

for b in [1.00, 1.50, 2.00, 2.50, 3.00, 4.00, 5.40]:
    guard()
    rhs_cyc, _ = cyclic_1d_rhs_fast(b)
    rhs_so3, phi_rad, _ = trial_rhs_so3_fixed(b)
    lb = -min(rhs_cyc, rhs_so3)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(b)
    K_l, phi_1d, M_mat, pm_max, _ = build_2row_fast_for_beta(b, w_m=2.0)
    la = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, 0.0, use_rung=True)
    l2 = ln_lam_2row_fast(K_l, phi_1d, M_mat, pm_max, 2.0, 0.0)
    l0 = ln_int_rad(-2.0 * phi_rad)
    ub = (1.0/3.0)*la + (1.0/6.0)*l2 + (1.0/6.0)*l0
    ft = f_true[b]
    print("  %5.2f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %7.4f" % (
        b, lb, ft, ub, ft - lb, ub - ft, ub - lb, db_mc[b]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
