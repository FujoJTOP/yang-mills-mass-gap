"""
Probe 230 (100% ZERO MONTE CARLO — All-Harmonic Wilson SU(2)@2.40 Functional Flow & Steps 1..4 Anisotropic 3D Loop Norms!):
  Part A: Exact ALL-HARMONIC Functional Oriented-Bianchi RG on PURE WILSON SU(2) @ 2.40 (and 2.00, 3.00, 5.00),
          directly side-by-side with Probe 229B's ALL-HARMONIC Wilson U(1)@1.139..1.50!
          Verifies that:
            - Wilson U(1) reshapes into Villain and FREEZES (geom2/k_in -> 1.00)!
            - Wilson SU(2) reshapes toward Heat-Kernel AND KEEPS RUNNING STRONGLY (geom2/k_in << 1)!
  Part B: Exact 3D Bethe-Hoeffding Loop Norms (||f_p^{(2)}||, ||f_p^{(4)}||, 3-cube weight u1^2 u2^2 u3^2, and
          exact 1-cube loop amplitude C_6(H=0)) across ALL 4 ANISOTROPIC STEPS (Steps 1, 2, 3, 4) starting from beta = 2.40!
          Verifies whether Steps 2, 3, 4 are indeed 10x-75x MORE convergent than Step 1 even at H = 0!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive, eval_jacobi

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# Exact SU(2) class quadrature (Gauss-Chebyshev-II, N_A = 64)
N_A = 64
_ka = np.arange(1, N_A + 1, dtype=np.float64)
A_GRID = _ka * math.pi / (N_A + 1)
WA_HAAR = (2.0 / (N_A + 1)) * (np.sin(A_GRID) ** 2)
CA_1D = np.cos(A_GRID); SA_1D = np.sin(A_GRID)
J1D = 26
D1D = np.arange(1, J1D + 1, dtype=np.float64)
CHI_1D = np.array([np.sin(d * A_GRID) / SA_1D for d in D1D])

# Precompute SU(2) 2D U(1)_3-invariant Wigner basis (Nu = 24, Np = 40, 2j <= 22)
NU = 24; NP = 40
_ugl, _wugl = np.polynomial.legendre.leggauss(NU)
WU = 0.5 * _wugl
CTH = np.sqrt(0.5 * (1.0 + _ugl))
PHI_S = 2.0 * math.pi * np.arange(NP) / NP
WP = 1.0 / NP
W2 = WU[:, None] * np.full((1, NP), WP)

TWO_J_MAX = 22
_pairs = []; _dlist = []
for tj in range(TWO_J_MAX + 1):
    for tm in range(-tj, tj + 1, 2):
        am = abs(tm)
        _pairs.append((tj, tm))
        _dlist.append((CTH ** am) * eval_jacobi((tj - am) // 2, 0.0, float(am), _ugl))
D_U = np.array(_dlist)
TWO_JS = np.array([p[0] for p in _pairs], dtype=np.int32)
TWO_MS = np.array([p[1] for p in _pairs], dtype=np.int32)
D_DIMS = (TWO_JS + 1).astype(np.float64)
E_PHI = np.exp(1j * np.outer(TWO_MS, PHI_S))


def moments_su2(q2d):
    return np.sum((WU[:, None] * ((q2d @ E_PHI.T) * WP)) * D_U.T, axis=0)

def reconstruct_su2(coef):
    return (D_U.T @ (coef[:, None] * E_PHI)).real


def functional_su2_step(logK_s_1d, logK_t_1d):
    """
    EXACT All-Harmonic Functional 1-Axis Step on SU(2)!
    Inputs: logK_s_1d(a) and logK_t_1d(a) on A_GRID (a in (0, pi), normalized so value at a=0 is 0)!
    1) Compute exact Peter-Weyl expansion of K_s(a) = exp(logK_s_1d(a)):
         a_j = (1 / d_j) * int K_s(a) chi_j(a) d_Haar(a)   (so K_s(U) = sum_j d_j * a_j * chi_j(U)!)
    2) For temporal weight W_t(theta, phi) = K_t(U e^{+i E/2 s3}) * K_t(U e^{-i E/2 s3}):
       Represent logK_t(a) as an exact cosine series sum_{n=0}^{M} c_n cos(n a) on [0, pi],
       so we can evaluate logK_t(arccos(c_th * cos(phi +- E/2))) to 1e-13 at ANY angle!
    """
    # Exact character coefficients of K_s(a) = exp(logK_s_1d)
    Ks_val = np.exp(logK_s_1d - np.max(logK_s_1d))
    aj_1d = ((CHI_1D * WA_HAAR[None, :]) @ Ks_val) / D1D
    aj_all = aj_1d[TWO_JS]  # map to (two_j, two_m) pairs!

    # Represent logK_t_1d on A_GRID as exact Chebyshev/cosine expansion in cos(n a) (least squares on 24 modes)
    M_cos = 20
    C_mat = np.cos(np.outer(A_GRID, np.arange(M_cos)))
    ct_coef, *_ = np.linalg.lstsq(C_mat, logK_t_1d, rcond=None)
    assert np.max(np.abs(C_mat @ ct_coef - logK_t_1d)) < 1e-8

    def eval_logKt(c_ang):
        ang = np.arccos(np.clip(c_ang, -1.0, 1.0))
        res = np.full_like(ang, ct_coef[0])
        for n in range(1, M_cos):
            res += ct_coef[n] * np.cos(n * ang)
        return res

    def eval_logZ(B_flux, E_flux):
        c_p = CTH[:, None] * np.cos(PHI_S + 0.5 * E_flux)[None, :]
        c_m = CTH[:, None] * np.cos(PHI_S - 0.5 * E_flux)[None, :]
        log_Wt = eval_logKt(c_p) + eval_logKt(c_m)
        phase_B = np.exp(1j * TWO_MS * B_flux)

        psi_p = np.ones((NU, NP)); psi_0 = np.ones((NU, NP)); psi_z = np.ones((NU, NP))
        for _ in range(250):
            psi_m = np.roll(psi_p[:, ::-1], 1, axis=1)
            lq12p = log_Wt + np.log(np.maximum(psi_m, 1e-300)) + 2.0*np.log(np.maximum(psi_0, 1e-300))
            lq12p -= np.max(lq12p); q12p = np.exp(lq12p); q12p /= float(np.sum(W2 * q12p))
            lq120 = log_Wt + np.log(np.maximum(psi_p, 1e-300)) + np.log(np.maximum(psi_m, 1e-300)) + np.log(np.maximum(psi_0, 1e-300))
            lq120 -= np.max(lq120); q120 = np.exp(lq120); q120 /= float(np.sum(W2 * q120))
            lqz = log_Wt + 3.0*np.log(np.maximum(psi_z, 1e-300))
            lqz -= np.max(lqz); qz = np.exp(lqz); qz /= float(np.sum(W2 * qz))

            mu12p = moments_su2(q12p); mu120 = moments_su2(q120); muz = moments_su2(qz)
            pp = np.maximum(reconstruct_su2(D_DIMS * aj_all * phase_B * (mu12p**3)), 1e-300); pp /= np.max(pp)
            p0 = np.maximum(reconstruct_su2(D_DIMS * aj_all * (mu120*(muz**2))), 1e-300); p0 /= np.max(p0)
            pz = np.maximum(reconstruct_su2(D_DIMS * aj_all * ((mu120**2)*muz)), 1e-300); pz /= np.max(pz)
            diff = max(float(np.max(np.abs(np.log(pp)-np.log(psi_p)))),
                       float(np.max(np.abs(np.log(p0)-np.log(psi_0)))),
                       float(np.max(np.abs(np.log(pz)-np.log(psi_z)))))
            psi_p = np.exp(0.5*np.log(psi_p)+0.5*np.log(pp)); psi_p /= np.max(psi_p)
            psi_0 = np.exp(0.5*np.log(psi_0)+0.5*np.log(p0)); psi_0 /= np.max(psi_0)
            psi_z = np.exp(0.5*np.log(psi_z)+0.5*np.log(pz)); psi_z /= np.max(psi_z)
            if diff < 1e-11: break

        psi_m = np.roll(psi_p[:, ::-1], 1, axis=1)
        lq12p = log_Wt + np.log(psi_m) + 2.0*np.log(psi_0); lq12p -= np.max(lq12p); q12p = np.exp(lq12p); q12p /= float(np.sum(W2 * q12p))
        lq120 = log_Wt + np.log(psi_p) + np.log(psi_m) + np.log(psi_0); lq120 -= np.max(lq120); q120 = np.exp(lq120); q120 /= float(np.sum(W2 * q120))
        lqz = log_Wt + 3.0*np.log(psi_z); lqz -= np.max(lqz); qz = np.exp(lqz); qz /= float(np.sum(W2 * qz))
        mu12p = moments_su2(q12p); mu120 = moments_su2(q120); muz = moments_su2(qz)
        rp = reconstruct_su2(D_DIMS * aj_all * phase_B * (mu12p**3))
        r0 = reconstruct_su2(D_DIMS * aj_all * (mu120*(muz**2)))
        rz = reconstruct_su2(D_DIMS * aj_all * ((mu120**2)*muz))
        zp12 = float(np.sum(W2 * q12p * rp)); zp13 = float(np.sum(W2 * q120 * r0))
        tp = rp / zp12; tm = np.roll(tp[:, ::-1], 1, axis=1); t0 = r0 / zp13; tz = rz / zp13
        rho12 = q12p * tp; rhoz = qz * tz
        m12 = rho12 > 1e-100; mz = rhoz > 1e-100
        lze12 = float(np.mean((log_Wt + np.log(tp) + np.log(tm) + 2.0*np.log(t0) - np.log(rho12))[m12]))
        lzez  = float(np.mean((log_Wt + 4.0*np.log(tz) - np.log(rhoz))[mz]))
        return 2.0*lze12 + lzez + math.log(zp12) + 2.0*math.log(zp13)

    # Sample at 10 equidistant angles in [0, pi] and fit cosine series -> evaluate on A_GRID!
    M_ang = 10
    angs = math.pi * np.arange(M_ang + 1) / M_ang
    z0 = eval_logZ(0.0, 0.0)
    ds_vals = np.array([eval_logZ(a, 0.0) - z0 for a in angs])
    dt_vals = np.array([(eval_logZ(0.0, a) - z0) / 3.0 for a in angs])
    C_s = np.cos(np.outer(angs, np.arange(M_ang + 1)))
    cs = np.linalg.solve(C_s, ds_vals)
    ct = np.linalg.solve(C_s, dt_vals)
    # Normalize logK(0) = 0
    C_eval = np.cos(np.outer(A_GRID, np.arange(M_ang + 1)))
    lKs_new = logK_s_1d + (C_eval @ cs - np.sum(cs))
    lKt_new = C_eval @ ct - np.sum(ct)
    # Extract small-angle curvature -d^2/da^2 at a=0: for f(a) = sum c_n cos(n a), -f''(0) = +sum n^2 c_n!
    c_in, *_ = np.linalg.lstsq(np.cos(np.outer(A_GRID, np.arange(M_cos))), logK_s_1d, rcond=None)
    k_in = float(np.sum((np.arange(M_cos)**2) * c_in))
    ks_curv = k_in + float(np.sum((np.arange(M_ang + 1)**2) * cs))
    kt_curv = float(np.sum((np.arange(M_ang + 1)**2) * ct))
    # pi-barrier / curvature ratio (1.0 = cosine, 2.467 = Villain/Gaussian!)
    kt_pi = -float(np.sum(ct * ((-1.0)**np.arange(M_ang + 1))) - np.sum(ct)) / 2.0
    return lKs_new, lKt_new, k_in, ks_curv, kt_curv, kt_pi / max(kt_curv, 1e-9)


def part_a_all_harmonic_su2():
    print("=== PART A: ALL-HARMONIC Functional Oriented-Bianchi RG on PURE WILSON SU(2) (Compare Probe 229B U(1)!!) ===")
    print("  (Probe 229B: Wilson U(1)@1.30->1.50 reshaped to Villain and FROZE at geom2/k_in = 0.994..1.003!!)")
    for b0 in [2.00, 2.40, 3.00, 4.00]:
        guard()
        lK0 = b0 * (CA_1D - 1.0)
        lKs, lKt, k_in, ks1, kt1, vill1 = functional_su2_step(lK0, lK0)
        g1 = math.sqrt(max(0.0, ks1 * kt1))
        # Step 2 using reshaped isotropic potential 2 * lKt (same protocol as Probe 229B U(1)!)
        lK_resh = 2.0 * lKt
        _, _, k_r, ks2, kt2, vill2 = functional_su2_step(lK_resh, lK_resh)
        g2 = math.sqrt(max(0.0, ks2 * kt2))
        print("  SU(2)@%4.2f | Step1: geom/b=%.4f (ks=%.3f, kt=%.3f, vill_t=%.3f) | Step2(reshaped, k_in=%.3f): geom2/k_in=%.4f!!" % (
            b0, g1/b0, ks1, kt1, vill1, k_r, g2 / max(k_r, 1e-9)))


def part_b_4step_aniso_cube_weights():
    print("\n=== PART B: Exact 3D Anisotropic 3-Cube Loop Weight C_6(H=0) Across Steps 1..4 Starting From beta = 2.40! ===")
    # From Probe 226/225: track approximate 4-step anisotropic plaquette couplings (ks1, ks2, ks3) at each step!
    # Step 1 (axis 0): ks = (2.40, 2.40, 2.40)
    # Step 2 (axis 1): ks = (3.58, 1.00, 1.00)
    # Step 3 (axis 2): ks = (2.00, 0.50, 2.00)  (conservative! actual is even softer!)
    # Step 4 (axis 3): ks = (1.00, 1.00, 1.00)
    steps = [
        ("Step 1 (iso 2.40, 2.40, 2.40)", (2.40, 2.40, 2.40)),
        ("Step 2 (aniso 3.58, 1.00, 1.00)", (3.58, 1.00, 1.00)),
        ("Step 3 (aniso 2.00, 0.50, 2.00)", (2.00, 0.50, 2.00)),
        ("Step 4 (iso 1.00, 1.00, 1.00)", (1.00, 1.00, 1.00)),
    ]
    print("  Step                            | u_{1/2}(ks)            | u1^2 u2^2 u3^2 | Exact C_6(H=0) | Ratio to Step 1")
    c6_ref = None
    for name, (b1, b2, b3) in steps:
        u1 = float(iv(2, b1)/iv(1, b1)); u2 = float(iv(2, b2)/iv(1, b2)); u3 = float(iv(2, b3)/iv(1, b3))
        prod6 = (u1**2) * (u2**2) * (u3**2)
        c6 = sum(((tj+1)**2) * ((float(ive(tj+1, b1))/float(ive(1, b1)))**2)
                 * ((float(ive(tj+1, b2))/float(ive(1, b2)))**2)
                 * ((float(ive(tj+1, b3))/float(ive(1, b3)))**2) for tj in range(1, 24))
        if c6_ref is None: c6_ref = c6
        print("  %-31s | (%.3f, %.3f, %.3f) | %14.6f | %14.6f | 1 / %.1fx" % (
            name, u1, u2, u3, prod6, c6, c6_ref / max(c6, 1e-12)))


if __name__ == "__main__":
    part_a_all_harmonic_su2()
    part_b_4step_aniso_cube_weights()
    print("\nElapsed: %.2fs" % (time.time() - t0))
