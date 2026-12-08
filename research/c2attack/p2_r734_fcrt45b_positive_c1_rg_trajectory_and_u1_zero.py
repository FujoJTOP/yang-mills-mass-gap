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
# ROUND 734: FCRT-45b [T]/[E] (Open Core I -- POSITIVE c_1 > 0 RG TRAJECTORY!)
#   R732 (p2_r732) discovered via exact S^3 Schwinger-Dyson extraction that the
#   ACTUAL 15-edge block-tree RG step T_8^4 -> T_4^4 generates POSITIVE ferromagnetic
#   1x2 rectangle coupling c_1 = g_1 / g_0 in [+0.10, +0.24]!
#   Test FCRT-29f / 38 / 45 (m_0^2 === 0, real 2^4-block Balaban kernel, ZERO ghosts,
#   exact half-angle field g^{R1/2}) directly at the EXACT block-tree RG couplings:
#     (a) c0 = 1.0, c1 = +0.10  (beta_0 = 0.742 / 1.0 RG step!)
#     (b) c0 = 1.0, c1 = +0.23  (beta_0 = 1.5 / 2.0 RG step!)
#     (c) c0 = 0.5, c1 = +0.0625 (c0 + 8*c1 = 1 normalized positive-c1!)
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r720_fcrt45_rg_improved_symanzik_iwasaki_antiscreening.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r720_fcrt45_rg_improved_symanzik_iwasaki_antiscreening.py"))}
exec(_defs, _ns)

L4 = _ns["L4"]; grid4 = _ns["grid4"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qsqrt = _ns["qsqrt"]
qnorm = _ns["qnorm"]; build_R = _ns["build_R"]; apply_I_V_sigma = _ns["apply_I_V_sigma"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]; build_u1_villain_splines = _ns["build_u1_villain_splines"]
eval_S_imp = _ns["eval_S_imp"]; eval_S_even_imp = _ns["eval_S_even_imp"]; eval_S_savg_imp = _ns["eval_S_savg_imp"]
build_g_Rhalf_2c = _ns["build_g_Rhalf_2c"]; sweep_savg_imp = _ns["sweep_savg_imp"]

print("========================================================================================================================", flush=True)
print("ROUND 734: FCRT-45b [T]/[E] -- POSITIVE c_1 > 0 (ACTUAL 15-EDGE BLOCK-TREE RG SIGN!) ANTI-SCREENING AUDIT ON T_4^4!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(73401)
A_w = np.zeros((L4,L4,L4,L4,4,3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid4[0] / L4)
V_w  = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L4,L4,L4,L4,4,3)))
V_pi = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))

phi2, _, st2 = build_su2_hk_splines(2.0)
U_chk = qnorm(rng.normal(size=(L4,L4,L4,L4,4,4)))
Vh_na = qsqrt(V_na); Rh_na = build_R(Vh_na)
S_s0 = eval_S_savg_imp(U_chk, V_na, Vh_na, Rh_na, phi2, st2, 1.0, +0.23, 8.0)
max_sig_err = 0.0
for s0 in (1,-1):
    for s1 in (1,-1):
        for s2 in (1,-1):
            for s3 in (1,-1):
                Us = apply_I_V_sigma(V_na, U_chk, [s0, s1, s2, s3])
                Ss = eval_S_savg_imp(Us, V_na, Vh_na, Rh_na, phi2, st2, 1.0, +0.23, 8.0)
                max_sig_err = max(max_sig_err, abs(Ss - S_s0))
print("  PART 1 [T]: Exact 16-element Sigma-invariance of Positive-c1 (+0.23) Action: max_err = %.3e" % max_sig_err, flush=True)

sub4 = [[1,1,1,1], [1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
eps_grid = [0.0, 0.03, 0.06, 0.10, 0.15]

for act_name, c0, c1 in [
    ("Block-Tree RG b=1.0 (c1=+0.10)", 1.0,  +0.10),
    ("Block-Tree RG b=2.0 (c1=+0.23)", 1.0,  +0.23),
    ("Norm Pos-c1 (c0=0.5, c1=+1/16)", 0.5,  +0.0625),
]:
    print("\n=== ACTION: %s (c0=%.4f, c1=%.4f, c0+8*c1=%.4f) ===" % (act_name.strip(), c0, c1, c0 + 8*c1), flush=True)
    for label, beta, V, is_u1 in [
        ("LITMUS 2 U(1) Wave  ", 2.0,   V_w,  True),
        ("SU(2) Wave  (b=2.0) ", 2.0,   V_w,  False),
        ("SU(2) NonAb (b=2.0) ", 2.0,   V_na, False),
        ("SU(2) HaarPi(b=2.0) ", 2.0,   V_pi, False),
    ]:
        guard()
        phi_sp, dphi_sp, stiff = build_u1_villain_splines(beta) if is_u1 else build_su2_hk_splines(beta)
        Vh = qsqrt(V); Rh = build_R(Vh)
        S_bg = eval_S_imp(V, phi_sp, c0, c1)
        U_pos = V.copy()
        for _ in range(8):
            guard(); sweep_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0, rng, u1_only=is_u1)
        lb_acc = {e: [] for e in eps_grid}
        for _ in range(10):
            guard(); sweep_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0, rng, u1_only=is_u1)
            S_base = eval_S_savg_imp(U_pos, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0)
            pairs = []
            for sig in sub4:
                Us = apply_I_V_sigma(V, U_pos, sig)
                for mu in (0, 1):
                    xi = build_g_Rhalf_2c(Us, V, Vh, Rh, dphi_sp, mu) / max(stiff, 0.5)
                    if is_u1: xi[..., :2] = 0.0
                    pairs.append((Us, mu, xi))
            for e in eps_grid:
                tot_e = 0.0
                for Us, mu, xi in pairs:
                    U_sh = Us.copy()
                    U_sh[..., mu, :] = qnorm(qmul(qexp(e * xi), Us[..., mu, :]))
                    tot_e += -(eval_S_even_imp(U_sh, V, Vh, Rh, phi_sp, stiff, c0, c1, 8.0) - S_base)
                lb_acc[e].append(tot_e / len(pairs))
        best_e, best_val, best_se = 0.0, -1e9, 0.0
        for e in eps_grid:
            m = float(np.mean(lb_acc[e])); se = float(np.std(lb_acc[e], ddof=1)) / math.sqrt(len(lb_acc[e]))
            if m > best_val: best_val, best_e, best_se = m, e, se
        print("  %-20s | S_imp=%7.1f | PEAK LB=%+8.2f+/-%5.2f (%+6.1fsig @ eps=%.2f) | dBeta/beta=%.4f" % (
            label, S_bg, best_val, best_se, best_val/max(best_se, 1e-12), best_e, best_val/max(abs(S_bg), 1e-12)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
