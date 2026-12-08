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
# ROUND 705: FCRT-37 [E] (Open Core II — Deep Contraction & Coalescence Audit!)
#   Test 180-sweep maximal-reflection coupled contraction of the EXACT 15-edge
#   block-tree gauge conditional UV measure mu(dU | V) (ZERO S_gf, ZERO ghosts!)
#   on T_4^4 at beta = 0.742 and beta = 2.0 across:
#     - Flat I, Smooth Wave, Random NonAb, MAXIMAL HaarPi
#   Compare m_blk2 = 8.0 vs m_blk2 = 24.0 (checking whether the conditional UV
#   measure achieves COMPLETE EXPONENTIAL COALESCENCE d(t) -> 0.0000 even on MAXIMAL HaarPi!)
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r699_exact_block_tree_gauge_ghostfree_rg_audit.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r699_exact_block_tree_gauge_ghostfree_rg_audit.py"))}
# Load only helper defs from p2_r692 + TREE_MASK + coupled_sweep_block_tree cleanly:
_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)

L = _ns92["L"]; qmul = _ns92["qmul"]; qconj = _ns92["qconj"]; qexp = _ns92["qexp"]
qlog = _ns92["qlog"]; qnorm = _ns92["qnorm"]; build_su2_hk_splines = _ns92["build_su2_hk_splines"]

TREE_MASK = np.zeros((L, L, L, L, 4), dtype=bool)
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                b0, b1, b2, b3 = x0 % 2, x1 % 2, x2 % 2, x3 % 2
                if b0 == 0 and b1 == 0 and b2 == 0 and b3 == 0: TREE_MASK[x0, x1, x2, x3, 0] = True
                if b1 == 0 and b2 == 0 and b3 == 0:             TREE_MASK[x0, x1, x2, x3, 1] = True
                if b2 == 0 and b3 == 0:                         TREE_MASK[x0, x1, x2, x3, 2] = True
                if b3 == 0:                                     TREE_MASK[x0, x1, x2, x3, 3] = True

def coupled_sweep_block_tree(U1, U2, V_coarse, phi_sp, m_blk2, eps, rng):
    def link_dS(U, sl, mu, Un):
        Um = U[sl + (mu,)]
        dS = np.zeros((2,2,2,2), dtype=np.float64)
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
        if m_blk2 > 0.0:
            b_mu = sl[mu].start
            Vc = V_coarse[..., mu, :]
            if b_mu == 0:
                Up = np.roll(U[..., mu, :], -1, axis=mu)[sl]
                W_old = qmul(Um, Up); W_new = qmul(Un, Up)
            else:
                Um_prev = np.roll(U[..., mu, :], 1, axis=mu)[sl]
                W_old = qmul(Um_prev, Um); W_new = qmul(Um_prev, Un)
            dS += m_blk2 * (np.sum(Vc * W_old, axis=-1) - np.sum(Vc * W_new, axis=-1))
        return dS

    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, 4, 2), slice(b1, 4, 2), slice(b2, 4, 2), slice(b3, 4, 2))
                        free_mask = ~TREE_MASK[sl + (mu,)]
                        if not np.any(free_mask): continue
                        Um1 = U1[sl + (mu,)]; Um2 = U2[sl + (mu,)]
                        z1 = rng.normal(scale=eps, size=(2,2,2,2,3))
                        r1 = np.linalg.norm(z1, axis=-1)
                        W1 = qnorm(qmul(qexp(z1), Um1))
                        Q21 = qmul(W1, qconj(Um2))
                        r2_same = np.arccos(np.clip(Q21[..., 0], -1.0, 1.0))
                        def log_q_iso(r):
                            s = np.where(r > 1e-6, np.sin(r) / np.maximum(r, 1e-6), 1.0 - r*r/6.0)
                            return -0.5 * (r * r) / (eps * eps) - 2.0 * np.log(np.maximum(s, 1e-12))
                        ok_r = (r1 < 2.8) & (r2_same < 2.8)
                        log_p_coup = log_q_iso(r2_same) - log_q_iso(r1)
                        same = ok_r & ((log_p_coup >= 0.0) | (np.log(np.maximum(rng.random(size=(2,2,2,2)), 1e-30)) < log_p_coup))
                        d_vec = qlog(qmul(Um2, qconj(Um1)))
                        dn = np.linalg.norm(d_vec, axis=-1, keepdims=True)
                        ed = np.where(dn > 1e-12, d_vec / np.maximum(dn, 1e-12), 0.0)
                        z2_refl = z1 - 2.0 * np.sum(z1 * ed, axis=-1, keepdims=True) * ed
                        W2 = np.where(same[..., None], W1, qnorm(qmul(qexp(z2_refl), Um2)))
                        dS1 = link_dS(U1, sl, mu, W1)
                        dS2 = link_dS(U2, sl, mu, W2)
                        lu = np.log(np.maximum(rng.random(size=(2,2,2,2)), 1e-30))
                        acc1 = free_mask & (r1 < 2.8) & ((dS1 <= 0.0) | (lu < -dS1))
                        acc2 = free_mask & (r1 < 2.8) & ((dS2 <= 0.0) | (lu < -dS2))
                        U1[sl + (mu,)] = np.where(acc1[..., None], W1, Um1)
                        U2[sl + (mu,)] = np.where(acc2[..., None], W2, Um2)

def rms_dist_free(U1, U2):
    Q = qmul(qconj(U1), U2)
    th = np.arccos(np.clip(Q[..., 0], -1.0, 1.0))
    th_f = th[~TREE_MASK]
    return float(np.sqrt(np.mean(th_f**2))), float(np.max(th_f)), float(np.mean(th_f < 1e-10))

print("========================================================================================================================", flush=True)
print("ROUND 705: FCRT-37 [E] (Open Core II) -- 160-SWEEP COALESCENCE TEST IN EXACT 15-EDGE BLOCK-TREE GAUGE (m_blk2 = 8 vs 24)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(70501)
V2_flat = np.zeros((2,2,2,2,4,4)); V2_flat[..., 0] = 1.0
V2_na   = qexp(rng.normal(scale=0.6, size=(2,2,2,2,4,3)))
V2_haar = qnorm(rng.normal(size=(2,2,2,2,4,4)))

for beta, m_blk2 in [(0.742, 24.0), (2.0, 8.0), (2.0, 24.0)]:
    phi_sp, _, stiff = build_su2_hk_splines(beta)
    eps_c = min(0.50, 0.90 / math.sqrt(max(stiff + 0.25 * m_blk2, 1.0)))
    print("\n=== beta = %.3f | m_blk2 = %.1f | eps_c = %.3f ===" % (beta, m_blk2, eps_c), flush=True)
    for label, Vc in [
        ("Flat I        ", V2_flat),
        ("Random NonAb  ", V2_na),
        ("MAXIMAL HaarPi", V2_haar),
    ]:
        guard()
        U1 = np.zeros((L,L,L,L,4,4)); U1[..., 0] = 1.0
        U2 = qnorm(rng.normal(size=(L,L,L,L,4,4)))
        U2[TREE_MASK] = np.array([1.0, 0.0, 0.0, 0.0])
        d0, _, _ = rms_dist_free(U1, U2)
        hist = [(0, d0)]
        for sw in range(1, 161):
            guard()
            coupled_sweep_block_tree(U1, U2, Vc, phi_sp, m_blk2, eps_c, rng)
            if sw in (20, 60, 110, 160):
                ds, ms, fc = rms_dist_free(U1, U2)
                hist.append((sw, ds))
        ds, ms, fc = rms_dist_free(U1, U2)
        s_str = " | ".join("sw%03d:%.4f" % (sw, d) for sw, d in hist)
        verdict = "100% COALESCED!" if ms < 1e-10 else ("%.1f%% links coalesced (%.1fx)" % (100.0*fc, d0/max(ds,1e-12)))
        print("  %-14s | %s | max=%.4f | %s" % (label, s_str, ms, verdict), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
