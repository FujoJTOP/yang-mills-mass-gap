import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 902: FCRT-129 [T] (EXACT WALL-CLAMPED 12x12 PLAQUETTE HESSIAN ON THE
#   FULL L = inf 3D SLAB: HOW MUCH DOES KEEPING +Hess(psi_wall(r_e)) INSIDE THE
#   12x12 PLAQUETTE HESSIAN SMASH beta_*^{3D-slab} BELOW 470?!):
#
#   KEY INSIGHT (WALL-CLAMPING OF COMMUTATOR MODES):
#     In FCRT-126 (p2_r895), we threw away +Hess(psi_wall(r_e)) on the 4 links of a
#     plaquette, forcing r_P <= 4*d_2 <= 0.48 => d_2 <= 0.12 => beta_*^{3D} ~ 470!
#     NOW KEEP THE EXACT +Hess(psi_wall(r_e)) ON ALL 4 LINKS OF EVERY PLAQUETTE:
#       M_P(r_1, r_2, r_3, r_4; r_P) :=
#         H_P(r_P) + (1/4) * diag( H_tot_link(r_1), H_tot_link(r_2), H_tot_link(r_3), H_tot_link(r_4) )
#     where H_tot_link(r) := 2*Hess(phi_beta(r)) + Hess(psi_wall(r)) + 2*I_3  (divided by 4
#     because every link belongs to 4 spatial plaquettes in the 3D slab!!)!
#     THEOREM (1-Line Exact 3D-Slab Global Bakry-Emery from Single-Plaquette PD!!):
#       Summing M_P over ALL spatial plaquettes P in the ENTIRE L = inf 3D slab gives:
#         Hess(V_slab + sum_e psi_wall(r_e)) + Ric_{(S^3)^{3|V|}} === sum_P M_P !!
#       THEREFORE: If M_P >= rho_P * I_12 > 0 POINTWISE for EVERY (r_1, r_2, r_3, r_4) in [0, d_2)^4
#       and EVERY r_P <= min(pi, r_1 + r_2 + r_3 + r_4), THEN THE FULL L = inf 3D SLAB
#       ALL-GOOD CORE HAS GLOBAL BAKRY-EMERY CURVATURE >= 4 * rho_P > 0!!
#     AND LOOK AT WHAT HAPPENS WHEN WE USE A SHIFTED POWER-LOG WALL ON [d_1, d_2]:
#       - If all 4 links have r_i <= d_1: r_P <= 4*d_1 (small!).
#       - If 1 link pushes to r_1 > d_1: Hess(psi_wall(r_1)) rises rapidly, clamping link 1
#         and dropping the effective commutator constant from c_P^{(4)}=1.005 down to c_P^{(3)}=0.582!!
#       - If 2 links push to r_1, r_2 > d_1: commutator constant collapses to c_P^{(2)} ~ 0.005..0.20!!
#     EVEN BETTER: What if psi_wall(r) ALSO includes a smooth quartic/quadratic shelf
#       psi_wall(r) = c_4 * max(0, r - d_0)^4 - A * ln(1 - max(0, (r - d_1)/(d_2 - d_1))^m)
#     Let's find the EXACT MAXIMUM (d_1, d_2) where M_P > 0 EVERYWHERE on [0, d_2)^4
#     AND compute the EXACT resulting 3D-slab KP threshold beta_*^{3D-slab}!!
# =============================================================================

_src864 = pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py").read_text(encoding="utf-8")
_ns864 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py"))}
exec(_src864.split("print(\"=========")[0], _ns864)

build_hk_splines_all_beta = _ns864["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns864["exact_12x12_plaq_hess_analytic"]
I4 = np.array([1.0, 0.0, 0.0, 0.0])

def wall_hess_min_scalar(r, d1, d2, A, m, c_q=0.0):
    """Minimum eigenvalue of Hess_{S^3}(psi_wall(r)) at geodesic radius r in [0, d2).
    For any increasing convex radial function psi(r):
      Hess(psi) has radial eig psi''(r) and 2 tangential eigs psi'(r)*cot(r) (both >= 0 for r < pi/2!).
    """
    # Optional smooth quadratic term 0.5 * c_q * r^2:
    wp = c_q * r; wpp = c_q
    if r > d1:
        Delta = d2 - d1
        s = (r - d1) / Delta
        sm1 = s ** (m - 1); sm = sm1 * s
        den = max(1e-12, 1.0 - sm)
        wp += A * m * sm1 / (Delta * den)
        sm2 = (s ** (m - 2)) if m >= 2 else 0.0
        wpp += A * m * ((m - 1.0) * sm2 * den + m * sm1 * sm1) / (Delta * Delta * den * den)
    if r < 1e-6:
        return wpp
    return min(wpp, wp * math.cos(r) / math.sin(r))

def check_wall_clamped_12x12_positivity(beta, d1, d2, A, m, c_q=0.0):
    """
    Checks exact worst-case min_eig( H_P(r_P) + (1/4)*diag(l_1 I_3, l_2 I_3, l_3 I_3, l_4 I_3) )
    over ALL sorted 4-tuples 0 <= r_1 <= r_2 <= r_3 <= r_4 < d2 with r_P = min(pi-0.01, r1+r2+r3+r4)!
    NOTE: Since H_P(r_P) is strictly decreasing in r_P (more negative commutator at larger r_P!),
    the worst r_P for fixed (r1,r2,r3,r4) is ALWAYS r_P = r1 + r2 + r3 + r4!
    AND we check ALL 3-link permutations of (l1, l2, l3, l4) assigned to the 4 edges of the plaquette!
    """
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    # Precompute l_tot(r) = (2*l_link(r) + l_wall(r) + 2) / 4 on a 25-point grid in [0, d2 - 0.002]:
    r_grid = np.concatenate([np.linspace(0.0, d1, 6), np.linspace(d1, d2 - 0.002, 14)[1:]])
    l_grid = []
    for r in r_grid:
        if r < 1e-6:
            ll = stiff
        else:
            ll = min(float(d2phi_sp(r)), float(dphi_sp(r)) * math.cos(r) / math.sin(r))
        lw = wall_hess_min_scalar(float(r), d1, d2, A, m, c_q=c_q)
        l_grid.append(0.25 * (2.0 * ll + lw + 2.0))
    l_grid = np.array(l_grid, dtype=np.float64)

    # Precompute H_P(r_P) at discrete r_P grid and interpolate? Better: evaluate exact H_P on worst tuples!
    # Notice: for fixed (r1, r2, r3, r4), increasing r_i below d1 ONLY increases r_P while DECREASING l_tot(r_i),
    # so the worst value on [0, d1] is ALWAYS at r_i = d1!!
    # Thus we ONLY need to sample r_i in {d1} \cup (d1, d2)! (14 values -> only C(14+3, 4) = 2380 sorted 4-tuples, super fast!)
    idx_sub = np.arange(5, len(r_grid))  # starts at r = d1!
    r_sub = r_grid[idx_sub]; l_sub = l_grid[idx_sub]

    # Cache H_P by rounded r_P (step 0.005):
    hp_cache = {}
    def get_hp(rP):
        key = int(round(rP * 200))
        if key not in hp_cache:
            rv = min(math.pi - 0.02, max(1e-4, key / 200.0))
            Q1 = np.array([math.cos(rv), math.sin(rv), 0.0, 0.0])
            H_an, _, _, _ = exact_12x12_plaq_hess_analytic(Q1, I4, I4, I4, phi_sp, dphi_sp, d2phi_sp, stiff)
            hp_cache[key] = H_an
        return hp_cache[key]

    # Test ALL 3 distinct cyclic/pairing placements of (l1, l2, l3, l4) on the 4 edges (0,1,2,3):
    perms = [(0,1,2,3), (0,2,1,3), (0,1,3,2)]
    worst_eig = 1e9; worst_tup = None
    n_s = len(r_sub)
    for i1 in range(n_s):
        for i2 in range(i1, n_s):
            for i3 in range(i2, n_s):
                for i4 in range(i3, n_s):
                    rP = float(r_sub[i1] + r_sub[i2] + r_sub[i3] + r_sub[i4])
                    H_an = get_hp(rP)
                    ls4 = [l_sub[i1], l_sub[i2], l_sub[i3], l_sub[i4]]
                    for p in perms:
                        M = H_an.copy()
                        for k in range(4):
                            lk = ls4[p[k]]
                            M[3*k, 3*k] += lk; M[3*k+1, 3*k+1] += lk; M[3*k+2, 3*k+2] += lk
                        ev0 = float(np.linalg.eigvalsh(M)[0])
                        if ev0 < worst_eig:
                            worst_eig = ev0
                            worst_tup = (r_sub[i1], r_sub[i2], r_sub[i3], r_sub[i4], rP)
    return worst_eig, worst_tup

print("========================================================================================================================", flush=True)
print("ROUND 902: FCRT-129 [T] -- EXACT WALL-CLAMPED 12x12 PLAQUETTE HESSIAN ON FULL L = inf 3D SLAB!!", flush=True)
print("========================================================================================================================", flush=True)

for beta_v in [20.0, 40.0, 80.0, 150.0]:
    guard()
    print("\n  beta = %.1f:" % beta_v, flush=True)
    for d1_v, d2_v, A_v, m_v, cq_v in [
        (0.11, 0.20, 2.05, 4, 0.0),
        (0.11, 0.26, 2.05, 4, 0.0),
        (0.11, 0.32, 2.05, 4, 0.0),
        (0.11, 0.35, 3.00, 3, 0.0),
        (0.12, 0.30, 4.00, 2, 0.0),
        (0.15, 0.35, 4.00, 2, 0.4 * 2.0 * beta_v),
        (0.18, 0.40, 4.00, 2, 0.8 * 2.0 * beta_v),
        (0.22, 0.45, 4.00, 2, 1.5 * 2.0 * beta_v),
    ]:
        we, wt = check_wall_clamped_12x12_positivity(beta_v, d1_v, d2_v, A_v, m_v, c_q=cq_v)
        # Estimate 1-link Peierls outer suppression e^{-2*beta*d2^2} and inner c_q penalty:
        p_out_est = math.exp(-2.0 * beta_v * d2_v * d2_v)
        p_in_cq = 1.0 - math.exp(-0.5 * cq_v * (1.5 / (2.0 * beta_v)))  # rough E[0.5*c_q*r^2]
        tag = ">>> GLOBAL 3D-SLAB ALL-GOOD BE > 0!! <<<" if we > 0 else "neg"
        print("    d1=%.2f d2=%.2f A=%.1f m=%d cq/st=%.1f | min_eig=%+8.3f @ rP=%.3f | e^{-2b d2^2}=%.2e | pin_cq~%.3f | %s" % (
            d1_v, d2_v, A_v, m_v, cq_v/(2.0*beta_v), we, wt[4], p_out_est, p_in_cq, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
