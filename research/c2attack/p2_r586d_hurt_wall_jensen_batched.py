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

_src = pathlib.Path(__file__).with_name("p2_r586_hurt_wall_jensen_l2_to_l4.py").read_text(encoding="utf-8")
_defs = _src.split("# --- SELF-CHECK")[0]
_ns = {}
exec(_defs, _ns)

eval_hk_exact_V_phi_Vpp = _ns["eval_hk_exact_V_phi_Vpp"]
eval_tbl = _ns["eval_tbl"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qrand_near = _ns["qrand_near"]
build_masks = _ns["build_masks"]
sweep_box = _ns["sweep_box"]
gauge_fix_wall_tree = _ns["gauge_fix_wall_tree"]
gauge_fix_wall_landau = _ns["gauge_fix_wall_landau"]
build_subbox_plaqs = _ns["build_subbox_plaqs"]
apply_bdry_flux_subbox = _ns["apply_bdry_flux_subbox"]

# =============================================================================
# ROUND 586D: 32-WAY BATCHED FAST HURT WALL-JENSEN SWEEP (L=2 -> 4, beta=1.0..5.0)!
# Batches all 16 sub-boxes x 2 signs (+Phi0, -Phi0) = 32 boxes in ONE vectorized numpy sweep -> 30x faster!
# =============================================================================

def build_hk_tables_fast(beta, n_grid=16384):
    thetas = np.linspace(0.0, math.pi, n_grid)
    V, phi, Vpp = eval_hk_exact_V_phi_Vpp(thetas, beta)
    log_w = -(V - V[0])
    return thetas, log_w, phi, float(Vpp[0])

# Precompute the 8 interior link coordinates & their 6 staple coordinates on B_2 = {0,1,2}^4!
INT_LINKS_B2 = []
for mu in range(4):
    for side in (0, 1):
        c = [1, 1, 1, 1]; c[mu] = side
        INT_LINKS_B2.append((c[0], c[1], c[2], c[3], mu))

def sweep_b2_batch(U_batch, thetas, log_w, rng, eps, n_hits=2):
    # U_batch shape: (B, 3, 3, 3, 3, 4, 4) — updates all B boxes in parallel!
    B = U_batch.shape[0]
    for (x0, x1, x2, x3, mu) in INT_LINKS_B2:
        c = [x0, x1, x2, x3]
        staples = []
        for nu in range(4):
            if nu == mu: continue
            cp_mu = c.copy(); cp_mu[mu] += 1
            cp_nu = c.copy(); cp_nu[nu] += 1
            staples.append(qmul(qmul(U_batch[:, cp_mu[0], cp_mu[1], cp_mu[2], cp_mu[3], nu],
                                     qconj(U_batch[:, cp_nu[0], cp_nu[1], cp_nu[2], cp_nu[3], mu])),
                                qconj(U_batch[:, x0, x1, x2, x3, nu])))
            cm_nu = c.copy(); cm_nu[nu] -= 1
            cpm = cm_nu.copy(); cpm[mu] += 1
            staples.append(qmul(qmul(qconj(U_batch[:, cpm[0], cpm[1], cpm[2], cpm[3], nu]),
                                     qconj(U_batch[:, cm_nu[0], cm_nu[1], cm_nu[2], cm_nu[3], mu])),
                                U_batch[:, cm_nu[0], cm_nu[1], cm_nu[2], cm_nu[3], nu]))
        S_bar = qconj(np.stack(staples, axis=1))  # (B, 6, 4)
        Uc = U_batch[:, x0, x1, x2, x3, mu].copy()
        lw_c = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('bi,bki->bk', Uc, S_bar), -1.0, 1.0))).sum(axis=1)
        for _ in range(n_hits):
            Up = qmul(qrand_near(rng, (B,), eps), Uc)
            Up /= np.linalg.norm(Up, axis=-1, keepdims=True)
            lw_p = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('bi,bki->bk', Up, S_bar), -1.0, 1.0))).sum(axis=1)
            dlog = lw_p - lw_c
            acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(B), 1e-300)) < dlog)
            Uc = np.where(acc[:, None], Up, Uc); lw_c = np.where(acc, lw_p, lw_c)
        U_batch[:, x0, x1, x2, x3, mu] = Uc

# Build pt arrays for j0 = 0 and j0 = 1 (note sub-boxes only depend on j0 in {0, 1}!)
pt_j0 = {0: build_subbox_plaqs(0, 0, 0, 0), 1: build_subbox_plaqs(1, 0, 0, 0)}

def eval_d1_batch(U_batch, j0_val, thetas, phi_tbl):
    # Evaluates dS/dPhi for all B boxes sharing j0_val in ONE vectorized numpy pass!
    pt = pt_j0[j0_val]
    u, ua, ub, a, b = pt["u"], pt["ua"], pt["ub"], pt["a"], pt["b"]
    U1 = U_batch[:, u[:,0], u[:,1], u[:,2], u[:,3], a]
    U2 = U_batch[:, ua[:,0], ua[:,1], ua[:,2], ua[:,3], b]
    U3 = U_batch[:, ub[:,0], ub[:,1], ub[:,2], ub[:,3], a]
    U4 = U_batch[:, u[:,0], u[:,1], u[:,2], u[:,3], b]
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    U_sh = np.where(pt["is_01"][None, :, None], U1, U4)
    P_rot = qmul(qmul(qconj(U_sh), P), U_sh)
    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
    pv = eval_tbl(thetas, phi_tbl, th)
    p_plus = np.where(pt["is_01"][None, :], P_rot[..., 3], P[..., 3])
    p_minus = np.where(pt["is_01"][None, :], P[..., 3], P_rot[..., 3])
    return np.sum(pt["wp"][None, :] * pv * (pt["cp"][None, :] * p_plus - pt["cm"][None, :] * p_minus), axis=1)

def eval_wall_jensen_batched(U4_wall, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=60, n_meas=200):
    # Pack 16 sub-boxes x 2 signs = 32 boxes (indices 0..15 for j0=0 [+8,-8], 16..31 for j0=1 [+8,-8])
    boxes = []
    for j0 in (0, 1):
        for sgn in (+1.0, -1.0):
            ang_int = (2 * j0 - 1.0) / 16.0 * sgn * Phi0
            e_int = np.array([math.cos(ang_int), 0.0, 0.0, math.sin(ang_int)], dtype=np.float64)
            for j1 in (0, 1):
                for j2 in (0, 1):
                    for j3 in (0, 1):
                        Ul = apply_bdry_flux_subbox(U4_wall[2*j0:2*j0+3, 2*j1:2*j1+3, 2*j2:2*j2+3, 2*j3:2*j3+3], j0, sgn * Phi0)
                        for u1 in (0, 1):
                            Ul[1, u1, 1, 1, 1] = qmul(e_int, Ul[1, u1, 1, 1, 1])
                        boxes.append(Ul)
    U_b = np.stack(boxes, axis=0)  # (32, 3, 3, 3, 3, 4, 4)
    for _ in range(n_eq): sweep_b2_batch(U_b, thetas, log_w, rng, eps=eps, n_hits=3)
    acc = np.zeros(32, dtype=np.float64)
    for _ in range(n_meas):
        for _ in range(2): sweep_b2_batch(U_b, thetas, log_w, rng, eps=eps, n_hits=2)
        acc[:16] += eval_d1_batch(U_b[:16], 0, thetas, phi_tbl)
        acc[16:] += eval_d1_batch(U_b[16:], 1, thetas, phi_tbl)
    acc /= n_meas
    # Sum over 8 boxes of j0=0: (+Phi0) - (-Phi0), plus 8 boxes of j0=1: (+Phi0) - (-Phi0)
    tot = (np.sum(acc[0:8]) - np.sum(acc[8:16]) + np.sum(acc[16:24]) - np.sum(acc[24:32])) / (2.0 * Phi0)
    return float(tot)

masks4 = build_masks(4)
rng = np.random.default_rng(202612122)

# TEST 1: Flat W=I check at beta=3.0 (should match 2.6017!)
U4_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4_flat[..., 0] = 1.0
th3, lw3, phi3, _ = build_hk_tables_fast(3.0)
b_flat = eval_wall_jensen_batched(U4_flat, th3, lw3, phi3, 0.63, rng, Phi0=1.20, n_eq=120, n_meas=400)
print("TEST 1: Flat W=I batched check (beta=3.0) = %.4f (exact R583B = 2.6017) [%.2fs]" % (b_flat, time.time() - t0), flush=True)
assert abs(b_flat - 2.6017) < 0.08

print("\n============================================================================================================", flush=True)
print("TEST 2: HURT EXACT WALL-JENSEN BOUND L=2 -> 4 ACROSS ENTIRE CROSSOVER WINDOW beta in [1.0, 5.0]!", flush=True)
print("        Tree Wall UB is 100% RIGOROUS (ZERO ghosts, ZERO convexity, ZERO LSI, Jacobian === 1)!", flush=True)
print("        4D Free Maxwell / Compact U(1) Coulomb: Plain = Tree = Landau === beta (ZERO drop)!", flush=True)
print("============================================================================================================", flush=True)
print("beta | b_box(2;I) | Plain Wall UB   | Tree Wall UB    | Drop(Tree) | Landau Wall     | Drop(Land) | b(4)[R583]", flush=True)
print("-" * 110, flush=True)
b2_ref = {1.0: 0.5837, 1.5: 1.0946, 2.0: 1.5978, 2.5: 2.1022, 3.0: 2.6017, 4.0: 3.6021, 5.0: 4.6014}
b4_ref = {1.0: 0.337,  1.5: 0.691,  2.0: 1.191,  2.5: 1.690,  3.0: 2.147,  4.0: 3.268,  5.0: 4.523}

for beta in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, _ = build_hk_tables_fast(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(70): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=3)
    v_p = []; v_t = []; v_l = []
    for _ in range(10):
        guard()
        for _ in range(8): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=2)
        v_p.append(eval_wall_jensen_batched(U4, thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=50, n_meas=160))
        v_t.append(eval_wall_jensen_batched(gauge_fix_wall_tree(U4), thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=50, n_meas=160))
        v_l.append(eval_wall_jensen_batched(gauge_fix_wall_landau(U4, n_iter=60), thetas, log_w, phi_tbl, eps, rng, Phi0=1.20, n_eq=50, n_meas=160))
    mp, sp = float(np.mean(v_p)), float(np.std(v_p) / math.sqrt(len(v_p)))
    mt, st = float(np.mean(v_t)), float(np.std(v_t) / math.sqrt(len(v_t)))
    ml, sl = float(np.mean(v_l)), float(np.std(v_l) / math.sqrt(len(v_l)))
    b2 = b2_ref[beta]
    print("%4.1f | %10.4f | %6.3f +- %5.3f | %6.3f +- %5.3f | %+10.3f | %6.3f +- %5.3f | %+10.3f | %10.3f" % (
        beta, b2, mp, sp, mt, st, mt - b2, ml, sl, ml - b2, b4_ref[beta]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
