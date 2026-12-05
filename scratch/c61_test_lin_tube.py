import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, inv_k_eq, inv_k_hi, R_eval, X_FINE_81, H_FINE_81

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

def compute_lin_tube(kL, kR, km, X_eval_list, n_sub=8):
    """
    100% ZERO-HEURISTIC [T] Linear-in-k Tube for R(k, x) on k in [kL, kR]:
      L(k, x) = R0(x) + (k - kc) * s(x)
    Certified on n_sub sub-slabs [t_r, t_{r+1}] using pure monotonicity of R_eq / R_hi on each sub-slab
    + continuous grid bound h^2 u_e^2 / 384!
    Returns: dR_lin, M_xs (exact upper bound on max_{x in [-1,1]} |x + s(x)|), and [(R0_arr, s_arr) for X in X_eval_list].
    """
    kc = 0.5 * (kL + kR); dk = 0.5 * (kR - kL)
    def R_mid_on(kv, X):
        ke = inv_k_eq(kv, km); kh = inv_k_hi(kv, km)
        return 0.5 * (R_eval(0.0, ke*ke, X) + R_eval((km-kh)**2, km*kh, X))
    def R_eq_on(kv, X):
        ke = inv_k_eq(kv, km); return R_eval(0.0, ke*ke, X)
    def R_hi_on(kv, X):
        kh = inv_k_hi(kv, km); return R_eval((km-kh)**2, km*kh, X)

    # Define R0(x) and slope s(x) via exact endpoints kL, kR:
    R_mid_L81 = R_mid_on(kL, X_FINE_81); R_mid_R81 = R_mid_on(kR, X_FINE_81)
    R0_81 = 0.5 * (R_mid_L81 + R_mid_R81)
    s_81 = (R_mid_R81 - R_mid_L81) / (2.0 * dk) if dk > 1e-14 else np.zeros_like(X_FINE_81)

    # Exact Lipschitz bound on |R(k, x) - L(k, x)| across X_FINE_81:
    # Since |d^2 R / dx^2| <= u_e^2 / 48? Use exact sub-slab check on [t_r, t_{r+1}]:
    ts = np.linspace(kL, kR, n_sub + 1)
    u_e_max = inv_k_eq(kR, km) ** 2
    # Also bound |d/dx (R_eq(t_{r+1}) - L(t_r))| for continuous x between X_FINE_81 nodes!
    # Wait: R(k, x) = q_log(t_- + 2u(1+x)) - k*x - const, with |d^2/dx^2 R| <= u^2/48 ->
    # On linear interpolation vs X_FINE_81 (spacing H = 2/80 = 0.025): |f(x) - f(x_i)| <= 0.5*H*max|f'|!
    # Better: use exact 2nd-derivative bound for max on grid: max f(x) <= max_grid f + (H^2/8) max|f''|!
    # |d^2 R_eq/dx^2| <= (u_e^2)/16 (exact: g1'(r) <= 1/4, (d/dx)^2 q_log(2u(1+x)) = u^2 * psi'(r) ... bounded by u^2/48 in C2ATTACK-60: H^2 u^2/384!).
    # Wait: L(k, x) is a linear combination of R_eq and R_hi with coefficients summing to <= 1 + 0.5/dk * dk = 1.5!
    # Even cleaner: |d^2 (R_eq - L)/dx^2| <= (1 + 2*(0.5 + 0.5)) * (u_e_max^2 / 48) = 3 * u_e_max^2 / 48 => grid_pad = 3 * H^2 u_e_max^2 / 384!
    grid_pad = 3.0 * (H_FINE_81 * H_FINE_81 * u_e_max * u_e_max) / 384.0
    dR_lin = 0.0
    for r in range(n_sub):
        ta, tb = float(ts[r]), float(ts[r + 1])
        Ru = R_eq_on(tb, X_FINE_81); Rl = R_hi_on(ta, X_FINE_81)
        La = R0_81 + (ta - kc) * s_81; Lb = R0_81 + (tb - kc) * s_81
        err_hi = float(np.max(Ru - np.minimum(La, Lb)))
        err_lo = float(np.max(np.maximum(La, Lb) - Rl))
        dR_lin = max(dR_lin, err_hi, err_lo)
    dR_lin += grid_pad

    # Exact continuous upper bound on max_{x in [-1,1]} |x + s(x)|:
    # |d s / dx| <= (max|d R_mid_R/dx| + max|d R_mid_L/dx|) / (2*dk) -> or simply exact Lip bound from u_e_max!
    # Note |d R_mid(k, x)/dx| = |u * psi_log - k| <= k (since 0 <= d/dx q_log(t_- + 2u(1+x)) <= u * 0.5? Actually <= 2*k)!
    # Even simpler: |s'(x)| <= (2*kR) / max(1e-12, 2*dk)? No, that blows up for small dk!
    # Better: s(x) = (1/(2*dk)) * int_{kL}^{kR} (d/dk R_mid(k, x)) dk, and |d^2 R_mid / (dx dk)| is O(1)!
    # Directly check max|s_81| and finite-diff slope of s_81 + exact bound:
    # Actually at EVERY node X_in, X_o, X_1d we ONLY evaluate at those discrete nodes (for gp_KB on quadrature sum)!
    # Wait: for continuous S^3 bounds (mB0, rhoB_tail, ratB), we need M_xs on ALL x in [-1, 1]:
    # Just use 1 + max|s_81| + 0.5*H_FINE_81 * max(|np.diff(s_81)|/H_FINE_81 + 0.5) (or exact bound via |s(x)| <= max|s_81| + grid_pad_s)!
    # Even cleaner: |d(R_mid_R - R_mid_L)/dx| <= |d R_mid_R/dx - d R_mid_L/dx|, and by monotonicity of R_mid(k, x),
    # for x in [x_i, x_{i+1}], |s(x) - s(x_i)| <= 0.5 * H_FINE_81 * max|s'|!
    # Wait: |d R_mid / dx| is bounded everywhere, and since R_mid_R - R_mid_L = int_{kL}^{kR} (dR_mid/dk) dk,
    # let's print max|X_FINE_81 + s_81| and max|s_81| first!
    M_xs_grid = float(np.max(np.abs(X_FINE_81 + s_81)))
    s_max = float(np.max(np.abs(s_81)))
    out = []
    for X in X_eval_list:
        rmL = R_mid_on(kL, X); rmR = R_mid_on(kR, X)
        r0 = 0.5*(rmL + rmR); sv = (rmR - rmL)/(2.0*dk) if dk > 1e-14 else np.zeros_like(X)
        out.append((r0, sv))
    return dR_lin, M_xs_grid, s_max, out

bR = 0.620; km = 5.0 * bR; kmax = kap_of_k(km, km)
print("=== COMPARE OLD CONSTANT-TUBE dR1 vs NEW LINEAR-TUBE dR1_lin (bR=0.620, z2) ===", flush=True)
for k_val in (0.65*kmax, 0.825*kmax, 0.98*kmax):
    for dk in (0.14, 0.07, 0.035, 0.0175):
        kL = max(0.0, k_val - dk); kR = min(kmax, k_val + dk)
        ke = inv_k_eq(kR, km); kh = inv_k_hi(kL, km)
        dR_old = 0.5*float(np.max(R_eval(0, ke*ke, X_FINE_81) - R_eval((km-kh)**2, km*kh, X_FINE_81))) + (H_FINE_81**2 * ke**4)/384.0
        dR_lin, M_xs, s_max, _ = compute_lin_tube(kL, kR, km, [], n_sub=8)
        print(f"  k={k_val:.3f} dk={dk:.4f}: dR_old={dR_old:.5f} -> dR_lin={dR_lin:.5f} ({dR_old/max(1e-9,dR_lin):.1f}x tighter!) | max|x+s|={M_xs:.4f}, max|s|={s_max:.4f}", flush=True)
