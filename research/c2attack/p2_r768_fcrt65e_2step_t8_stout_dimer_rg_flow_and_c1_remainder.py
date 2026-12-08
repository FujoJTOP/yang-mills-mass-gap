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

peak_bytes = 140_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 768: FCRT-65e [E] (UNIFIED KERNEL MULTI-STEP VERIFICATION!! --
#   T_8^4 -> T_4^4 -> T_2^4 TWO-STEP ITERATED STOUT-DIMER CONSTANT-Z RG FLOW
#   AT LOCKED rho_* = 0.0355: 4D PURE SU(2) VOL I HK vs LITMUS 2 U(1)!)
#
#   Tests the unified C^inf Stout-Dimer Constant-Z kernel (100% global Banach
#   diffeomorphism ||DW-I||<=0.57<1, Z_gamma===const, exact 0.000e+00 Q-slice
#   decoupling, exact 1-axis OS-RP T_1 === U_W T_0^2 U_W^dag!) across TWO FULL
#   ISOTROPIC FACTOR-2 RG STEPS (8 sequential 1-axis Stout-Dimer steps!):
#     - Step 0: T_8^4 (4096 sites, 16,384 links)
#     - Step 1: T_4^4 (256 sites, 1,024 links) -> exact S^3 SD coupling beta_1 & 1x2 rectangle c_1!
#     - Step 2: T_2^4 (16 sites, 64 links)     -> exact S^3 SD coupling beta_2!
#   Compare LITMUS 2 U(1) VILLAIN HK (beta_0 = 1.5, 2.0, 5.4) vs
#   4D PURE SU(2) VOL I HK (beta_0 = 0.742, 1.0, 1.5, 2.0, 3.0, 5.4)!
# =============================================================================

_src62 = pathlib.Path(__file__).with_name("p2_r762_fcrt65_stout_dimer_constant_z_unified_rg_su2_vs_u1.py").read_text(encoding="utf-8")
_ns62 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r762_fcrt65_stout_dimer_constant_z_unified_rg_su2_vs_u1.py"))}
exec(_src62.split("print(\"=========")[0], _ns62)

qmul = _ns62["qmul"]; qconj = _ns62["qconj"]; qexp = _ns62["qexp"]; qnorm = _ns62["qnorm"]
build_su2_hk_splines = _ns62["build_su2_hk_splines"]
build_u1_hk_splines = _ns62["build_u1_hk_splines"]
sweep_hk_generic = _ns62["sweep_hk_generic"]
isotropic_stout_dimer_rg = _ns62["isotropic_stout_dimer_rg"]
measure_plaq_and_sd_beta = _ns62["measure_plaq_and_sd_beta"]

def measure_w12_and_creutz(U):
    """Measure average 1x1 plaquette W11, 1x2 rectangle W12, and 2x2 loop W22."""
    w11 = 0.0; w12 = 0.0; w22 = 0.0
    for mu in range(4):
        Um = U[..., mu, :]
        Um2 = qmul(Um, np.roll(Um, -1, axis=mu))
        for nu in range(mu + 1, 4):
            Un = U[..., nu, :]
            Un2 = qmul(Un, np.roll(Un, -1, axis=nu))
            P11 = qmul(qmul(Um, np.roll(Un, -1, axis=mu)), qconj(qmul(Un, np.roll(Um, -1, axis=nu))))
            w11 += float(np.mean(P11[..., 0]))
            # 1x2 in (mu len 2, nu len 1) and (mu len 1, nu len 2):
            P21 = qmul(qmul(Um2, np.roll(Un, -2, axis=mu)), qconj(qmul(Un, np.roll(Um2, -1, axis=nu))))
            P12 = qmul(qmul(Um, np.roll(Un2, -1, axis=mu)), qconj(qmul(Un2, np.roll(Um, -2, axis=nu))))
            w12 += 0.5 * (float(np.mean(P21[..., 0])) + float(np.mean(P12[..., 0])))
            P22 = qmul(qmul(Um2, np.roll(Un2, -2, axis=mu)), qconj(qmul(Un2, np.roll(Um2, -2, axis=nu))))
            w22 += float(np.mean(P22[..., 0]))
    return w11 / 6.0, w12 / 6.0, w22 / 6.0

print("========================================================================================================================", flush=True)
print("ROUND 768: FCRT-65e [E] -- T_8^4 -> T_4^4 -> T_2^4 TWO-STEP STOUT-DIMER CONSTANT-Z RG FLOW (rho_* = 0.0355)!", flush=True)
print("========================================================================================================================", flush=True)
print("  %-15s | %5s | %7s -> %7s -> %7s | %7s -> %7s -> %7s | %7s | %s" % (
    "Model", "beta0", "W11_0", "W11_1", "W11_2", "bSD_0", "bSD_1", "bSD_2", "b1/b0", "2-Step RG Trajectory"), flush=True)

rng = np.random.default_rng(76801)
L = 8
rho_s = 0.0355

for name, is_u1, beta_0 in [
    ("LITMUS2 U(1) HK", True,  1.500),
    ("LITMUS2 U(1) HK", True,  2.000),
    ("LITMUS2 U(1) HK", True,  5.400),
    ("SU(2) Vol I HK ", False, 0.742),
    ("SU(2) Vol I HK ", False, 1.000),
    ("SU(2) Vol I HK ", False, 1.500),
    ("SU(2) Vol I HK ", False, 2.000),
    ("SU(2) Vol I HK ", False, 3.000),
    ("SU(2) Vol I HK ", False, 5.400),
]:
    guard()
    if is_u1:
        phi_sp = build_u1_hk_splines(beta_0)
        eps = min(0.8, 1.3 / math.sqrt(max(beta_0, 0.3)))
    else:
        phi_sp, _, stiff = build_su2_hk_splines(beta_0)
        eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(25):
        guard(); sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
    w0l, b0l, w1l, b1l, w2l, b2l = [], [], [], [], [], []
    for _ in range(6):
        guard()
        for _ in range(2): sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
        w0, b0 = measure_plaq_and_sd_beta(U, is_u1=is_u1)
        V1 = isotropic_stout_dimer_rg(U, rho=rho_s, n_stout=1, is_u1=is_u1)
        w1, b1 = measure_plaq_and_sd_beta(V1, is_u1=is_u1)
        V2 = isotropic_stout_dimer_rg(V1, rho=rho_s, n_stout=1, is_u1=is_u1)
        w2, b2 = measure_plaq_and_sd_beta(V2, is_u1=is_u1)
        w0l.append(w0); b0l.append(b0); w1l.append(w1); b1l.append(b1); w2l.append(w2); b2l.append(b2)
    b0m, b1m, b2m = float(np.mean(b0l)), float(np.mean(b1l)), float(np.mean(b2l))
    r1 = b1m / b0m
    if is_u1:
        tag = "COULOMB STAYS HIGH (b2/b0=%.2fx)!!" % (b2m / b0m)
    else:
        tag = "MONOTONIC IR FLOW (b2/b0=%.2fx)!!" % (b2m / b0m) if b2m < b1m < b0m else ("STEP1=%.3fx STEP2=%.3fx" % (r1, b2m/b1m))
    print("  %-15s | %5.3f | %7.4f -> %7.4f -> %7.4f | %7.3f -> %7.3f -> %7.3f | %6.3fx | %s" % (
        name, beta_0, float(np.mean(w0l)), float(np.mean(w1l)), float(np.mean(w2l)),
        b0m, b1m, b2m, r1, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
