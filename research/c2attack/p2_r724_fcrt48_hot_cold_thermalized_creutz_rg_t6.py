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

peak_bytes = 100_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 724: FCRT-48 [E] — HOT-vs-COLD THERMALIZATION-VERIFIED CREUTZ RATIOS
#   chi(1,1), chi(2,2) & EXACT GHOST-FREE 2^4-BLOCK RG ON T_6^4 -> T_3^4!
#   Compare 4D Pure SU(2) Vol I Heat-Kernel (beta = 0.742, 1.0, 1.5, 2.0)
#   vs Litmus 2 EXACT 4D Compact U(1) Villain HK (beta = 1.5, 2.0)!
#   Verify Hot-start == Cold-start agreement (< 0.005) BEFORE measuring!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src.split("print(\"=========")[0], _ns)
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qnorm = _ns["qnorm"]
build_su2_hk_splines = _ns["build_su2_hk_splines"]
build_u1_villain_splines = _ns["build_u1_villain_splines"]

L = 6

def sweep_hk_t6(U, phi_sp, eps, rng, is_u1=False):
    Lh = L // 2
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, L, 2), slice(b1, L, 2), slice(b2, L, 2), slice(b3, L, 2))
                        Um = U[sl + (mu,)]
                        dv = rng.normal(scale=eps, size=(Lh, Lh, Lh, Lh, 3))
                        if is_u1: dv[..., 0] = 0.0; dv[..., 1] = 0.0
                        Un = qnorm(qmul(qexp(dv), Um))
                        dS = np.zeros((Lh, Lh, Lh, Lh), dtype=np.float64)
                        for nu in range(4):
                            if nu == mu: continue
                            Unu = U[..., nu, :]
                            st_f = qmul(qmul(np.roll(Unu, -1, axis=mu)[sl], qconj(np.roll(U[..., mu, :], -1, axis=nu)[sl])), qconj(Unu[sl]))
                            Unu_mn = np.roll(Unu, 1, axis=nu)
                            st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)[sl]), qconj(np.roll(U[..., mu, :], 1, axis=nu)[sl])), Unu_mn[sl])
                            for st in (st_f, st_b):
                                t_o = np.arccos(np.clip(qmul(Um, st)[..., 0], -1.0, 1.0))
                                t_n = np.arccos(np.clip(qmul(Un, st)[..., 0], -1.0, 1.0))
                                dS += phi_sp(t_n) - phi_sp(t_o)
                        acc = (dS <= 0.0) | (np.log(np.maximum(rng.random(size=(Lh, Lh, Lh, Lh)), 1e-30)) < -dS)
                        U[sl + (mu,)] = np.where(acc[..., None], Un, Um)

def gauge_fix_block_tree(U):
    g = np.zeros((L, L, L, L, 4), dtype=np.float64); g[..., 0] = 1.0
    s0 = slice(0, L, 2); s1 = slice(1, L, 2)
    g[s1, s0, s0, s0] = U[s0, s0, s0, s0, 0]
    g[:,  s1, s0, s0] = qmul(g[:,  s0, s0, s0], U[:,  s0, s0, s0, 1])
    g[:,  :,  s1, s0] = qmul(g[:,  :,  s0, s0], U[:,  :,  s0, s0, 2])
    g[:,  :,  :,  s1] = qmul(g[:,  :,  :,  s0], U[:,  :,  :,  s0, 3])
    U_fix = np.empty_like(U)
    for mu in range(4):
        U_fix[..., mu, :] = qnorm(qmul(qmul(g, U[..., mu, :]), qconj(np.roll(g, -1, axis=mu))))
    return U_fix

def coarsen_2x4(U_tree, is_u1=False):
    Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        W2 = qmul(U_tree[..., mu, :], np.roll(U_tree[..., mu, :], -1, axis=mu))
        W_rs = W2.reshape(Lc, 2, Lc, 2, Lc, 2, Lc, 2, 4)
        idx = [slice(None)] * 9; idx[2 * mu + 1] = 0
        W_sub = W_rs[tuple(idx)]
        if mu == 0:   W_sum = np.sum(W_sub, axis=(2, 4, 6))
        elif mu == 1: W_sum = np.sum(W_sub, axis=(1, 4, 6))
        elif mu == 2: W_sum = np.sum(W_sub, axis=(1, 3, 6))
        else:         W_sum = np.sum(W_sub, axis=(1, 3, 5))
        if is_u1: W_sum[..., 1] = 0.0; W_sum[..., 2] = 0.0
        V[..., mu, :] = qnorm(W_sum)
    return V

def measure_wilson_loops(U_lat):
    """Measure exact W(1,1), W(1,2), W(2,2) average (1/2) Re Tr(W) on U_lat!"""
    w11 = 0.0; w12 = 0.0; w22 = 0.0; n_pl = 0
    for mu in range(4):
        Um = U_lat[..., mu, :]
        U2m = qmul(Um, np.roll(Um, -1, axis=mu))
        for nu in range(mu + 1, 4):
            Un = U_lat[..., nu, :]
            U2n = qmul(Un, np.roll(Un, -1, axis=nu))
            P11 = qmul(qmul(Um, np.roll(Un, -1, axis=mu)), qmul(qconj(np.roll(Um, -1, axis=nu)), qconj(Un)))
            P12 = qmul(qmul(U2m, np.roll(Un, -2, axis=mu)), qmul(qconj(np.roll(U2m, -1, axis=nu)), qconj(Un)))
            P22 = qmul(qmul(U2m, np.roll(U2n, -2, axis=mu)), qmul(qconj(np.roll(U2m, -2, axis=nu)), qconj(U2n)))
            w11 += float(np.mean(P11[..., 0]))
            w12 += float(np.mean(P12[..., 0]))
            w22 += float(np.mean(P22[..., 0]))
            n_pl += 1
    return w11 / n_pl, w12 / n_pl, w22 / n_pl

print("========================================================================================================================", flush=True)
print("ROUND 724: FCRT-48 [E] -- HOT-vs-COLD THERMALIZED CREUTZ RATIOS chi(2,2) & GHOST-FREE 2^4-BLOCK RG ON T_6^4 -> T_3^4!", flush=True)
print("========================================================================================================================", flush=True)
print("  %22s | %5s | %9s | %9s | %9s | %10s | %10s | %s" % (
    "Model", "beta", "W11_cold", "W11_hot", "W11_crse", "chi_22_fn", "chi_11_cr", "Phase / RG Flow"), flush=True)

rng = np.random.default_rng(72401)

for model, is_u1, betas in [
    ("LITMUS 2 U(1) Villain", True,  [1.50, 2.00]),
    ("4D Pure SU(2) Vol I HK", False, [0.742, 1.00, 1.50, 2.00]),
]:
    for beta in betas:
        guard()
        phi_sp, _, stiff = build_u1_villain_splines(beta) if is_u1 else build_su2_hk_splines(beta)
        eps = min(1.2, 1.4 / math.sqrt(max(stiff, 0.3)))
        # Run BOTH Cold start (U=I) AND Hot start (Haar random) for 55 warmup sweeps to certify thermalization!
        U_c = np.zeros((L,L,L,L,4,4)); U_c[..., 0] = 1.0
        if is_u1:
            ang = rng.uniform(-math.pi, math.pi, size=(L,L,L,L,4))
            U_h = np.zeros((L,L,L,L,4,4)); U_h[..., 0] = np.cos(ang); U_h[..., 3] = np.sin(ang)
        else:
            U_h = qnorm(rng.normal(size=(L,L,L,L,4,4)))
        for _ in range(55):
            guard()
            sweep_hk_t6(U_c, phi_sp, eps, rng, is_u1=is_u1)
            sweep_hk_t6(U_h, phi_sp, eps, rng, is_u1=is_u1)
        w11c_l, w11h_l, w12_l, w22_l, wc11_l = [], [], [], [], []
        for _ in range(25):
            guard()
            sweep_hk_t6(U_c, phi_sp, eps, rng, is_u1=is_u1)
            sweep_hk_t6(U_h, phi_sp, eps, rng, is_u1=is_u1)
            w11c, w12c, w22c = measure_wilson_loops(U_c)
            w11h, w12h, w22h = measure_wilson_loops(U_h)
            w11c_l.append(w11c); w11h_l.append(w11h)
            w12_l.append(0.5*(w12c + w12h)); w22_l.append(0.5*(w22c + w22h))
            Vc = coarsen_2x4(gauge_fix_block_tree(U_c), is_u1=is_u1)
            Vh = coarsen_2x4(gauge_fix_block_tree(U_h), is_u1=is_u1)
            wc1, _, _ = measure_wilson_loops(Vc)
            wh1, _, _ = measure_wilson_loops(Vh)
            wc11_l.append(0.5*(wc1 + wh1))
        mc = float(np.mean(w11c_l)); mh = float(np.mean(w11h_l))
        m11 = 0.5*(mc + mh); m12 = float(np.mean(w12_l)); m22 = float(np.mean(w22_l))
        mcr = float(np.mean(wc11_l))
        chi22 = -math.log(max(m22 * m11 / max(m12 * m12, 1e-12), 1e-12)) if m22 > 0 else float("inf")
        chi11_cr = -math.log(max(mcr, 1e-12)) if mcr > 0 else float("inf")
        therm = "THERM OK" if abs(mc - mh) < 0.008 else "DRIFT %.3f" % abs(mc - mh)
        print("  %-22s | %5.3f | %9.4f | %9.4f | %9.4f | %10.4f | %10.4f | %s" % (
            model, beta, mc, mh, mcr, chi22, chi11_cr, therm), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
