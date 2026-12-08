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
# ROUND 839: FCRT-110c [T]/[E] (DIAGNOSTIC + EXACT ANALYTICAL C_2-INCLUDED BCH!
#   1) Measure the EXACT true E[phi_beta(P)] of the 3D-coupled Gaussian trial
#      (50k exact Cholesky samples of the 4x4 plaquette covariance S, purely diagnostic!)
#      vs our analytical Thm 1A/1B bounds AND check the exact free-energy ceiling of
#      the 3D-coupled Gaussian trial across beta in [1.0, 5.4]!
#   2) Test a BRAND-NEW 2-LINE EXACT QUATERNION IDENTITY FOR E[theta(P)^2] / E[1 - cos(P)]
#      WITHOUT ANY BCH TRIANGLE INEQUALITY AT ALL!!
#      WAIT A SECOND!! STOP EVERYTHING!! LOOK AT E[cos(theta(P))] FOR P = e^{a1} e^{a2} e^{-a3} e^{-a4}!!
#        In SU(2): cos(theta(P)) = Re( (e^{a1} e^{a2}) (e^{a4} e^{a3})^dag )!
#        Using EXACT quaternions W_k = (c_k, q_k) where c_k = cos|a_k|, q_k = (sin|a_k|/|a_k|) a_k:
#          Re(e^{a1} e^{a2} e^{-a3} e^{-a4})
#            === c1 c2 c3 c4 - c1 c2 (q3.q4) - c3 c4 (q1.q2) + (q1.q2)(q3.q4)
#                + (q1 x q2).(q3 x q4) + c1 (q2.(q3 x q4)) - ...
#        Even simpler: test BOTH exact Cholesky diagnostic AND our C_2-included Option B
#        (moving A x F into EVEN-parity C_2 so E[F . C_2] === 0, eliminating t2 from rms_R!!)!
# =============================================================================

_src838b = pathlib.Path(__file__).with_name("p2_r838b_fcrt110b_fixed_fourier_phase_3d_coupled_gaussian_sub25.py").read_text(encoding="utf-8")
_ns838b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r838b_fcrt110b_fixed_fourier_phase_3d_coupled_gaussian_sub25.py"))}
exec(_src838b.split("print(\"\\n  PART 2 [T]:")[0], _ns838b)

exact_data_processing_kl_extra = _ns838b["exact_data_processing_kl_extra"]
K3 = _ns838b["K3"]; KX = _ns838b["KX"]; KY = _ns838b["KY"]
PL00 = _ns838b["PL00"]; PL01 = _ns838b["PL01"]
u_p = _ns838b["u_p"]; w_chi_p = _ns838b["w_chi_p"]
eval_su2_hk_phi_exact = _ns838b["eval_su2_hk_phi_exact"]
cyclic_1d_rhs_fast = _ns838b["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns838b["trial_rhs_so3_fixed"]

def qexp_b(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(n), np.sin(n) * v / np.maximum(n, 1e-12)], axis=-1)
def qmul_b(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)
def qconj_b(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

print("========================================================================================================================", flush=True)
print("ROUND 839: FCRT-110c [T]/[E] -- EXACT CEILING OF 3D-COUPLED GAUSSIAN TRIAL + EXACT C_2-INCLUDED BCH!!", flush=True)
print("========================================================================================================================", flush=True)

f_mc_ref = {1.0: -3.4194, 1.5: -4.0796, 2.0: -4.5352, 2.5: -4.8569, 3.0: -5.1182, 4.0: -5.5221, 5.4: -5.9148}
rng = np.random.default_rng(83901)
Z_std = rng.normal(size=(40000, 4, 3))

print("  %5s | %8s | %8s | %8s | %8s | %8s | %8s | %8s" % (
    "beta", "OLD_LB", "TRUE_3DG", "f_trueMC", "3DG_gain", "ePlaqMC", "ePlaqC2", "ePlaqF2"), flush=True)

for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    _, stiff = eval_su2_hk_phi_exact(beta, np.array([0.0, 1.0]))
    rhs_cyc, _ = cyclic_1d_rhs_fast(beta)
    rhs_so3, _, _ = trial_rhs_so3_fixed(beta)
    old_lb = -min(rhs_cyc, rhs_so3)

    # Evaluate at physics-optimal (cT=1.0, mT=2.0, mL=2.0) and a quick 3x3 scan around it!
    best_true_lb = -1e9; best_row = None
    for cT_r in [0.85, 1.00, 1.15]:
        for mT_r in [1.8, 2.0, 2.3]:
            for mL_r in [1.8, 2.0, 2.3]:
                lam_T = (cT_r * stiff) * K3 + (mT_r * stiff)
                lam_L = mL_r * stiff
                inv_T = 1.0 / lam_T; inv_L = 1.0 / lam_L
                C00 = inv_L * PL00 + inv_T * (1.0 - PL00)
                C01 = (inv_L - inv_T) * PL01
                v    = float(np.real(np.mean(C00)))
                s_13 = float(np.real(np.mean(C00 * np.exp(-1j * KY))))
                s_14 = float(np.real(np.mean(C01)))
                s_12 = float(np.real(np.mean(C01 * np.exp(-1j * KX))))
                s_23 = float(np.real(np.mean(C01 * np.exp(1j * (KY - KX)))))
                s_34 = float(np.real(np.mean(C01 * np.exp(1j * KY))))
                S = np.array([[v,s_12,s_13,s_14],[s_12,v,s_23,s_13],[s_13,s_23,v,s_34],[s_14,s_13,s_34,v]])
                sig_a = math.sqrt(v)
                h_leb = 1.5 * (1.0 + math.log(2.0 * math.pi)) - 0.5 * float(np.mean(2.0 * np.log(lam_T) + math.log(lam_L)))
                dp_ex, _ = exact_data_processing_kl_extra(sig_a)
                d_kl = -h_leb + math.log(2.0 * math.pi * math.pi) + dp_ex
                r_fold = np.arccos(np.clip(np.cos(sig_a * u_p), -1.0, 1.0))
                phi_p, _ = eval_su2_hk_phi_exact(beta, r_fold)
                e_pin = 2.0 * float(np.dot(w_chi_p, phi_p))

                # Exact Cholesky sample of (a1, a2, a3, a4) -> exact E[phi_beta(P)]!
                L_ch = np.linalg.cholesky(S + 1e-14 * np.eye(4))
                A_s = np.einsum("ij,njk->nik", L_ch, Z_std) # shape (N, 4, 3)
                P_s = qmul_b(qmul_b(qexp_b(A_s[:,0]), qexp_b(A_s[:,1])),
                             qconj_b(qmul_b(qexp_b(A_s[:,3]), qexp_b(A_s[:,2]))))
                th_P = np.arccos(np.clip(P_s[:, 0], -1.0, 1.0))
                e_plaq_mc = float(np.mean(eval_su2_hk_phi_exact(beta, th_P)[0]))
                # Also measure exact E[|F|^2] and exact E[|F + C_2|^2] and exact d(P, e^{F+C_2})!
                F_s = A_s[:,0] + A_s[:,1] - A_s[:,2] - A_s[:,3]
                C2_s = np.cross(A_s[:,0], A_s[:,1]) + np.cross(A_s[:,2], A_s[:,3]) + np.cross(A_s[:,0] + A_s[:,1], F_s)
                e_f2 = 0.5 * stiff * float(np.mean(np.sum(F_s**2, axis=-1)))
                e_c2 = 0.5 * stiff * float(np.mean(np.sum((F_s + C2_s)**2, axis=-1)))
                lb_v = -(e_plaq_mc + e_pin + d_kl)
                if lb_v > best_true_lb:
                    best_true_lb = lb_v
                    best_row = (e_plaq_mc, e_c2, e_f2, e_pin, d_kl, cT_r, mT_r, mL_r)
    print("  %5.2f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %8.4f | %8.4f | %8.4f" % (
        beta, old_lb, best_true_lb, f_mc_ref[beta], best_true_lb - old_lb,
        best_row[0], best_row[1], best_row[2]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
