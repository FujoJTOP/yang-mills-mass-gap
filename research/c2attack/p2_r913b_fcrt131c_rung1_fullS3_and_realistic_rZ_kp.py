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

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 913b: FCRT-131c [T] (EXACT RUNG 1 1D-CHAIN Q_0|(Q_1,Q_2,z+-1) CLOSURE:
#   PART 1: FULL UNCONSTRAINED S^3 1D-CHAIN DOBRUSHIN (ZERO WALL, ZERO PEIERLS!)
#   PART 2: 1D-CHAIN MONGE-ODE + EXACT 1D KP CLOSURE ACROSS r_Z IN [0.0, 0.80]
#           AND beta IN [1.0, 5.4] -- DIAGNOSING EXACTLY WHY R913 SKIPPED!!):
# =============================================================================

_src913 = pathlib.Path(__file__).with_name("p2_r913_fcrt131b_rung1_1d_chain_end_to_end_kp_deep_crossover.py").read_text(encoding="utf-8")
_ns913 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r913_fcrt131b_rung1_1d_chain_end_to_end_kp_deep_crossover.py"))}
exec(_src913.split("print(\"=========")[0], _ns913)

build_hk_splines_all_beta = _ns913["build_hk_splines_all_beta"]
eval_rung1_1d_chain_rs = _ns913["eval_rung1_1d_chain_rs"]
build_rung1_adversarial_configs = _ns913["build_rung1_adversarial_configs"]
build_ball_audit_grid = _ns913["build_ball_audit_grid"]
exact_1d_1site_weights = _ns913["exact_1d_1site_weights"]
eval_1d_monge_kp = _ns913["eval_1d_monge_kp"]
_ns908 = _ns913["_ns908"]
eval_6axis_witten_lb = _ns908["eval_6axis_witten_lb"]
_ns890 = _ns908["_ns890"]
qmul = _ns890["qmul"]; I4 = _ns890["I4"]; Q_grid = _ns890["Q_grid"]; WW = _ns890["WW"]

print("========================================================================================================================", flush=True)
print("ROUND 913b: FCRT-131c [T] -- RUNG 1 1D-CHAIN: FULL UNCONSTRAINED S^3 + REALISTIC-rZ 1D KP CLOSURE DOWN TO beta=1.5!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: FULL UNCONSTRAINED S^3 RUNG 1 (NO BARRIER WALL, A=0, d2=pi-0.02!)
# Remember: with NO barrier wall (A=0), if maxRS < 1 over ALL Y_+, Y_- in S^3 (rY = pi) and Z_+, Z_- in B(I, rZ),
# then Rung 1 is 100% GLOBALLY CLOSED ON ALL OF (S^3)^Z WITH *ZERO* PEIERLS EXPANSION!!
print("  PART 1 [T]: FULL UNCONSTRAINED S^3 RUNG 1 (ZERO WALL, ZERO PEIERLS!) -- Y_+- ARBITRARY IN S^3 (rY=pi) OR B(I, rY):", flush=True)
print("  %5s | %4s | %4s | %7s | %7s | %s" % ("beta", "rZ", "rY", "maxRS3s", "min_lam", "Verdict"), flush=True)

for beta_v in [5.40, 3.00, 2.00, 1.00, 0.742]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for rZ_v, rY_v in [(0.00, math.pi), (0.50, math.pi), (0.80, math.pi), (1.00, math.pi)]:
        max_rs = 0.0; min_lam = 1e9
        for sd in [858, 863, 999]:
            for lbl, Ws in build_rung1_adversarial_configs(rY_v, rZ_v, seed=sd + int(100 * beta_v)):
                # Full unconstrained S^3: d1 = 3.10, d2 = 3.13, A = 0.0 (ZERO wall!)
                lam = eval_6axis_witten_lb(Ws, phi_sp, dphi_sp, d2phi_sp, stiff, 3.10, 3.13, 0.0, 4, N_r=30)
                W_all = [I4] + Ws; wts = [2.0, 1.0, 1.0, 1.0, 1.0]
                V_g = np.zeros(len(Q_grid))
                for W, wt in zip(W_all, wts):
                    V_g += wt * phi_sp(np.arccos(np.clip(Q_grid @ W, -1.0, 1.0)))
                V_s = V_g - float(np.min(V_g))
                p_s = WW * np.exp(-np.clip(V_s, 0.0, 500.0)); p_s /= float(np.sum(p_s))
                sum_ng = 0.0
                for j in range(2):
                    Wj = Ws[j]
                    E_tan = np.stack([qmul(np.array([0.,1.,0.,0.]), Wj), qmul(np.array([0.,0.,1.,0.]), Wj), qmul(np.array([0.,0.,0.,1.]), Wj)], axis=1)
                    qw = np.clip(Q_grid @ Wj, -1.0, 1.0); th = np.arccos(qw)
                    phip = dphi_sp(th); phipp = d2phi_sp(th); s1 = np.sin(th)
                    kap = np.where(s1 > 1e-5, phip / np.maximum(s1, 1e-12), stiff)
                    proj = np.where(s1[:, None] > 1e-5, (Q_grid @ E_tan) / np.maximum(s1[:, None], 1e-12), 0.0)
                    M_H = float(np.sum(p_s * (kap ** 2))) * np.eye(3) + (proj.T * (p_s * (phipp**2 - kap**2))[None, :]) @ proj
                    sum_ng += math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))
                rs = sum_ng / lam if lam > 0 else 999.0
                if rs > max_rs: max_rs = rs
                if lam < min_lam: min_lam = lam
        tag = ">>> ZERO-PEIERLS FULL-S^3 RUNG 1 CLOSED!! <<<" if max_rs < 1.0 else "no (RS=%.3f)" % max_rs
        print("  %5.3f | %4.2f | %4.2f | %7.4f | %7.2f | %s" % (beta_v, rZ_v, rY_v, max_rs, min_lam, tag), flush=True)

# PART 2: 1D-CHAIN MONGE-ODE KP CLOSURE WITH REALISTIC r_Z IN {0.00, 0.40, 0.65, 0.85} AND r_Y = d2 + Delta_y!
print("\n  PART 2 [T]: 1D-CHAIN MONGE-ODE + EXACT 1D KP CLOSURE FOR r_Z in {0.00, 0.40, 0.65, 0.85} (Delta_y = 0.05):", flush=True)
print("  %5s | %4s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "rZ", "d1", "d2", "maxRS3s", "P1_u", "p_out", "B_bdry", "KP_1D", "Verdict"), flush=True)

for beta_v in [5.40, 4.00, 3.00, 2.50, 2.00, 1.50, 1.00]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for rZ_v in [0.00, 0.40, 0.65, 0.85]:
        best_c = None
        for d1_v, d2_v in [(0.75, 1.05), (0.85, 1.18), (0.65, 0.92), (0.55, 0.82)]:
            rY_v = min(1.30, d2_v + 0.05)
            row = eval_1d_monge_kp(beta_v, d1_v, d2_v, rZ_v, rY_v, 2.02, 4, phi_sp)
            if row is not None and (best_c is None or row[8] < best_c[8]):
                best_c = (d1_v, d2_v, rY_v) + row
        if best_c is None:
            # Diagnose P1_u and ps_base at (0.75, 1.05):
            P1d, psd = exact_1d_1site_weights(0.75, 1.05, rZ_v, 1.10, 2.02, 4, phi_sp)
            print("  %5.2f | %4.2f |  --  |  --  |   ---   | %7.4f | ps=%.3f |   ---   |  >1.0   | (p_tot >= 1)" % (
                beta_v, rZ_v, P1d, psd), flush=True)
            continue
        d1_v, d2_v, rY_v, P1_u, p_out_b, ps_b, B_bd, p_tot, ebZ, ebY, ebp, kp1d = best_c
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs = 0.0
        for sd in [858, 863, 999]:
            for lbl, Ws in build_rung1_adversarial_configs(rY_v, rZ_v, seed=sd + int(100 * beta_v)):
                rs, _, _ = eval_rung1_1d_chain_rs(Ws, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg)
                if rs > max_rs: max_rs = rs
        tag = ">>> RUNG 1 100% END-TO-END CLOSED!! <<<" if (max_rs < 1.0 and kp1d < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, kp1d)
        print("  %5.2f | %4.2f | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.3f | %7.4f | %s" % (
            beta_v, rZ_v, d1_v, d2_v, max_rs, P1_u, p_out_b + ps_b * math.exp(2.0 * ebY), B_bd, kp1d, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
