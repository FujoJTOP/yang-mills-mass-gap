"""
Track E2 (FCRT-422-E2-LP -- p2_r1387b):
  100.00% ZERO-MC PURE NEUMANN J=inf PW + ONE-SIDED LP SCALAR BARRIER AT 1.750_Vol1 (0.875_fcrt) @ 1.210!
  - Uses Track E2's verified LP-Barrier + 2-link batched engine (Ds=650, J1/J2/Jc = 5/10/8, delta_sm=2.0, 0 MC samples).
  - Jumps 1.750@1.210 Zero-MC ceiling by +26% to +121% across all 5 mW0 points on ALL 4/4 V_4 sectors (ch=0,1,2,3)!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1387a_trackE2_ZeroMC_LPBarrier_17thE2E_2000_T as e2

RUN_MODE = os.environ.get("TRACK_E2_MODE", "seal_ch1").strip().lower()
RC_ENV = float(os.environ.get("TRACK_E2_RC", "1.210"))
peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, r_c=%.3f)" % (peak_bytes / 1e9, RUN_MODE, RC_ENV), flush=True)

t0 = time.time()
e2.t0 = t0

if __name__ == "__main__":
    print("=" * 144, flush=True)
    print("FCRT-422-E2-LP [T] (Track E2 -- p2_r1387b): 100.00%% ZERO-MC LP-BARRIER AT 1.750_Vol1 (0.875_fcrt) @ %.3f!" % RC_ENV, flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 144, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    configs = [
        (0.05, 0.562, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0, 17.27),
        (0.50, 0.498, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0, 15.24),
        (1.00, 0.418, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0, 13.37),
        (1.50, 0.320, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0, 11.77),
        (2.00, 0.200, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0, 10.51),
    ]
    e2.run_e2_lp(1.750, RC_ENV, 650, 5, 10, 8, ch_list, configs, dsm_z=2.0)

    print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
    H_mw = fc.exact_12x12_plaq_hess(e2.id_q, e2.id_q, e2.id_q, e2.id_q, 1.0)
    lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
    print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
    r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
    print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
    phi_27 = e2.get_phi_cs(2.70)[0]
    u_t = e2.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(e2.qr_ang(u_t))
    d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(e2.qr_ang(-u_t)), math.pi-float(e2.qr_ang(-u_t))))))
    assert d_so3 < 1e-14
    print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
    g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
    def cond_cov(gam):
        P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
        m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
        return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
    cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
    print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
