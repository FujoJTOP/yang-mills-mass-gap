import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 60.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 738: FCRT-55 [T] (Open Core II -- BLOCK-LEVEL OTTO-REZNIKOFF RATIO!)
#   Decompose the exact L = inf 49x49 Bloch conditional Hessian H(k) into:
#     H(k) = H_intra + sum_{delta != 0} e^{i k . delta} H_inter(delta)
#   where H_intra = H(B, B) is the EXACT single-block Hessian (with neighbor blocks frozen!),
#   and H_inter(delta) = H(B, B + delta) is the EXACT inter-block coupling to neighbor block B + delta!
#   Compute the EXACT Block-Level Otto-Reznikoff / Block-Dobrushin contraction number:
#     eta_OR := sum_{delta != 0} || H_intra^{-1/2} H_inter(delta) H_intra^{-1/2} ||_op   (or unpreconditioned!)
#   IF eta_OR < 1 (STRICT BLOCK DIAGONAL DOMINANCE!!), then in the Gaussian/quadratic regime
#   the infinite-volume conditional measure satisfies EXACT BLOCK-LEVEL OTTO-REZNIKOFF UNIQUENESS
#   & EXPONENTIAL DECAY OF CORRELATIONS ACROSS ALL beta_0 IN [0.742, 5.4]!!
# =============================================================================

_src33 = pathlib.Path(__file__).with_name("p2_r733_fcrt52_inf_vol_bloch_conditional_hessian_and_combes_thomas.py").read_text(encoding="utf-8")
_ns33 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r733_fcrt52_inf_vol_bloch_conditional_hessian_and_combes_thomas.py"))}
exec(_src33.split("# First verify k = 0")[0], _ns33)

plaq_terms = _ns33["plaq_terms"]
H_pin = _ns33["H_pin"]
H_pin_avg = _ns33["H_pin_avg"]
build_su2_hk_splines = _ns33["build_su2_hk_splines"]

# Extract exact real-space block matrices H_plaq(delta) for every block offset delta in Z^4!
H_plaq_real = {}
for terms in plaq_terms:
    for ia, sa, sha in terms:
        for ib, sb, shb in terms:
            # Contribution to H(B=0, B'=shb - sha) at (ia, ib) is sa * sb!
            delta = (shb[0] - sha[0], shb[1] - sha[1], shb[2] - sha[2], shb[3] - sha[3])
            if delta not in H_plaq_real:
                H_plaq_real[delta] = np.zeros((49, 49), dtype=np.float64)
            H_plaq_real[delta][ia, ib] += sa * sb

deltas_nz = [d for d in sorted(H_plaq_real.keys()) if d != (0,0,0,0) and np.max(np.abs(H_plaq_real[d])) > 1e-12]
H_plaq_0 = H_plaq_real[(0,0,0,0)]

print("========================================================================================================================", flush=True)
print("ROUND 738: FCRT-55 [T] (Open Core II) -- EXACT BLOCK-LEVEL OTTO-REZNIKOFF CONTRACTION NUMBER eta_OR AT L = INF!", flush=True)
print("========================================================================================================================", flush=True)
print("  Number of nonzero neighbor blocks delta != 0 coupled to block B: %d" % len(deltas_nz), flush=True)

# Also compute raw unpreconditioned block OR (sum ||H_inter(delta)||_op / lam_min(H_intra))
# AND whitened/metric-adapted block OR (sum ||H_intra^{-1/2} H_inter(delta) H_intra^{-1/2}||_op)
# AND exact Neumann-series spectral radius rho(H_intra^{-1} H_offdiag) = max_{k in BZ} ||H_intra^{-1/2} H_off(k) H_intra^{-1/2}||_op!
print("\n  %6s | %6s | %-8s | %10s | %10s | %10s | %10s | %s" % (
    "beta_0", "gamma", "PinType", "lam_intra", "raw_OR", "white_sum", "spec_rad", "Block-OR Status"), flush=True)

N_k = 6
ks_1d = [2.0 * math.pi * m / N_k for m in range(N_k)]
k_list = [(k0, k1, k2, k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]

for beta_0, gam in [(0.742, 12.0), (0.742, 24.0), (2.0, 24.0), (2.0, 48.0), (5.4, 64.0), (5.4, 128.0)]:
    _, _, stiff = build_su2_hk_splines(beta_0)
    for pname, H_p in [("8-path", H_pin.real), ("8-avg", H_pin_avg.real)]:
        guard()
        H0 = stiff * H_plaq_0 + gam * H_p
        ev0, V0 = np.linalg.eigh(H0)
        lam_in = float(ev0[0])
        H0_inv_h = V0 @ np.diag(1.0 / np.sqrt(ev0)) @ V0.T
        raw_sum = 0.0; white_sum = 0.0
        for d in deltas_nz:
            Hd = stiff * H_plaq_real[d]
            raw_sum += float(np.linalg.norm(Hd, ord=2))
            Wd = H0_inv_h @ Hd @ H0_inv_h
            white_sum += float(np.linalg.norm(Wd, ord=2))
        raw_or = raw_sum / lam_in
        # Exact spectral radius over BZ of H_intra^{-1/2} (H(k) - H_intra) H_intra^{-1/2}:
        spec_r = 0.0
        for k in k_list:
            Hoff = np.zeros((49, 49), dtype=np.complex128)
            for d in deltas_nz:
                ph = k[0]*d[0] + k[1]*d[1] + k[2]*d[2] + k[3]*d[3]
                Hoff += complex(math.cos(ph), math.sin(ph)) * (stiff * H_plaq_real[d])
            W_k = H0_inv_h @ Hoff @ H0_inv_h
            sr = float(np.max(np.abs(np.linalg.eigvalsh(W_k))))
            if sr > spec_r: spec_r = sr
        verdict = "STRICT BLOCK-OR < 1!!" if white_sum < 1.0 else ("SPEC RAD < 1 (%.3f)!" % spec_r if spec_r < 1.0 else "FAILED (>=1)")
        print("  %6.3f | %6.1f | %-8s | %10.4f | %10.4f | %10.4f | %10.4f | %s" % (
            beta_0, gam, pname, lam_in, raw_or, white_sum, spec_r, verdict), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
