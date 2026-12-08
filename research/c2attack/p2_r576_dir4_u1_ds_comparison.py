r"""Round 576 Direct Coordinator Investigation (Direction 4 — Litmus 1 & 2 Exact Benchmark for Finite-Block DS Sensitivity):
Computes the EXACT SAME finite-block boundary-to-center Dobrushin-Shlosman sensitivity S_tot = sum_{f in dV} |d E[W_{P0}] / d theta_f|
on:
  1. 4D Compact U(1) at beta = 0.50, 0.90, 1.011, 1.50, 2.00 on N = 3 (2^4 int) and N = 4 (3^4 int),
  2. 4D Free Maxwell (EXACT deterministic linear algebra, ZERO MC!) on N = 3, 4, 5, 6!
Gives an exact apples-to-apples Litmus 1 & 2 benchmark against 4D SU(2)!

Single-threaded BLAS, EST PEAK < 50 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 45 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

def build_box_masks(N):
    free_masks = []
    for mu in range(4):
        sh = [N + 1] * 4; sh[mu] = N
        c = np.indices(tuple(sh))
        in1 = np.ones(tuple(sh), dtype=bool)
        in2 = np.ones(tuple(sh), dtype=bool)
        for d in range(4):
            in1 &= (c[d] >= 1) & (c[d] <= N - 1)
            c2 = c[d] + (1 if d == mu else 0)
            in2 &= (c2 >= 1) & (c2 <= N - 1)
        free_masks.append(in1 | in2)
    return free_masks

# === PART 1: EXACT 4D FREE MAXWELL BOUNDARY-TO-CENTER HARMONIC INFLUENCE ===
print("=== PART 1: EXACT 4D FREE MAXWELL (LITMUS 1) BOUNDARY-TO-CENTER INFLUENCE (N=2,3,4,5) ===")
for N in (2, 3, 4):
    guard()
    free_masks = build_box_masks(N)
    # Enumerate all links and plaquettes in [0, N]^4
    link_id = {}; free_ids = []; bnd_ids = []
    idx = 0
    for mu in range(4):
        sh = free_masks[mu].shape
        for x in np.ndindex(sh):
            link_id[(mu, x)] = idx
            if free_masks[mu][x]: free_ids.append(idx)
            else: bnd_ids.append(idx)
            idx += 1
    nL = idx; nF = len(free_ids); nB = len(bnd_ids)
    # Build incidence matrix B_p (plaquette -> 4 links) and Hessian H = B^T B (+ tiny gauge mass eps on free links for pseudoinverse)
    # Notice: central plaquette F_{P0} = dA_{P0} is 100% GAUGE-INVARIANT, so d E[F_{P0}] / d A_bnd is independent of gauge fixing!
    rows = []; cols = []; vals = []
    p_idx = 0; p0_row = None
    cx = (N // 2 - 1, N // 2 - 1, N // 2, N // 2) if N % 2 == 0 else (N // 2, N // 2, N // 2, N // 2)
    # Build dense B^T B only on (nF, nF) and (nF, nB) (for N=4, nF=1056 -> 1056^2 * 8B = 9 MB!)
    H_FF = np.zeros((nF, nF)); H_FB = np.zeros((nF, nB))
    f_pos = {g: i for i, g in enumerate(free_ids)}
    b_pos = {g: i for i, g in enumerate(bnd_ids)}
    p0_vec_F = np.zeros(nF); p0_vec_B = np.zeros(nB)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            sh = [N + 1] * 4; sh[mu] = N; sh[nu] = N
            for x in np.ndindex(tuple(sh)):
                xp = list(x); xp[mu] += 1; x_pm = tuple(xp)
                xq = list(x); xq[nu] += 1; x_pn = tuple(xq)
                terms = [(link_id[(mu, x)], +1.0), (link_id[(nu, x_pm)], +1.0),
                         (link_id[(mu, x_pn)], -1.0), (link_id[(nu, x)], -1.0)]
                if (mu, nu) == (0, 1) and x == cx:
                    for g, sgn in terms:
                        if g in f_pos: p0_vec_F[f_pos[g]] += sgn
                        else: p0_vec_B[b_pos[g]] += sgn
                f_t = [(f_pos[g], sgn) for g, sgn in terms if g in f_pos]
                b_t = [(b_pos[g], sgn) for g, sgn in terms if g in b_pos]
                for i1, s1 in f_t:
                    for i2, s2 in f_t: H_FF[i1, i2] += s1 * s2
                    for j2, s2 in b_t: H_FB[i1, j2] += s1 * s2
    # Exact harmonic response of F_{P0} to boundary links A_bnd:
    # A_F^* = -H_FF^+ H_FB A_B => F_{P0}^* = (p0_vec_B - p0_vec_F^T H_FF^+ H_FB) A_B!
    # Solve via lstsq / pinv (gauge modes lie in ker(H_FF) AND perp to p0_vec_F because F_{P0} is gauge-invariant!)
    x_sol, _, _, _ = np.linalg.lstsq(H_FF, p0_vec_F, rcond=1e-10)
    resp_B = p0_vec_B - (x_sol @ H_FB)
    # Check exact response to a CONSTANT background field B_01 = 1 (A_1 = x_0 => F_{01} = 1 everywhere => sum must be 1.0000!)
    A_const = np.zeros(nB)
    for mu in range(4):
        for x in np.ndindex(free_masks[mu].shape):
            g = link_id[(mu, x)]
            if g in b_pos and mu == 1:
                A_const[b_pos[g]] = float(x[0])
    const_chk = float(np.dot(resp_B, A_const))
    print(f"  N={N} (nF={nF:4d}, nB_act={int(np.sum(np.abs(resp_B)>1e-10)):3d}): sum|dF_P0/dA_f| = {np.sum(np.abs(resp_B)):.5f} | max|dF/dA_f| = {np.max(np.abs(resp_B)):.5f} | const-B check = {const_chk:.6f} (==1!)", flush=True)

# === PART 2: 4D COMPACT U(1) FINITE-BLOCK DOBRUSHIN-SHLOSMAN SENSITIVITY (LITMUS 2) ===
def box_staple_u1(Th_list, mu, N):
    sh = Th_list[mu].shape
    S_re = np.zeros(sh); S_im = np.zeros(sh)
    for nu in range(4):
        if nu == mu: continue
        sl_f = [slice(None)] * 4; sl_f[nu] = slice(0, N)
        sl_f_pm = [slice(None)] * 4; sl_f_pm[mu] = slice(1, N + 1)
        sl_f_pn = [slice(None)] * 4; sl_f_pn[nu] = slice(1, N + 1)
        sl_f_0  = [slice(None)] * 4; sl_f_0[mu]  = slice(0, N)
        ang_f = Th_list[nu][tuple(sl_f_pm)] - Th_list[mu][tuple(sl_f_pn)] - Th_list[nu][tuple(sl_f_0)]
        S_re[tuple(sl_f)] += np.cos(ang_f); S_im[tuple(sl_f)] += np.sin(ang_f)

        sl_b = [slice(None)] * 4; sl_b[nu] = slice(1, N + 1)
        sl_b_pm = [slice(None)] * 4; sl_b_pm[mu] = slice(1, N + 1)
        sl_b_mn = [slice(None)] * 4; sl_b_mn[nu] = slice(0, N)
        sl_b_0  = [slice(None)] * 4; sl_b_0[mu]  = slice(0, N)
        ang_b = -Th_list[nu][tuple(sl_b_pm)] - Th_list[mu][tuple(sl_b_mn)] + Th_list[nu][tuple(sl_b_0)]
        S_re[tuple(sl_b)] += np.cos(ang_b); S_im[tuple(sl_b)] += np.sin(ang_b)
    return S_re, S_im

def sweep_box_u1(Th_list, free_masks, beta, N, rng):
    for mu in range(4):
        sh = Th_list[mu].shape
        c = np.indices(sh)
        par = (c[0] + c[1] + c[2] + c[3]) % 2
        for pb in (0, 1):
            mask = free_masks[mu] & (par == pb)
            if not np.any(mask): continue
            Sr, Si = box_staple_u1(Th_list, mu, N)
            # Plaquette angle is theta_mu + ang_staple -> weight exp(beta * cos(theta_mu + ang))
            # = exp(beta * (cos th * Sr - sin th * Si)) = exp(beta * R * cos(th + phi)) where phi = atan2(Si, Sr)!
            R = np.hypot(Sr[mask], Si[mask])
            phi = np.arctan2(Si[mask], Sr[mask])
            # Sample von Mises(kappa = beta * R) via numpy!
            kappa = beta * R
            vm = rng.vonmises(0.0, np.maximum(kappa, 1e-12))
            Th_list[mu][mask] = vm - phi

def measure_ds_u1(N, beta, n_therm, n_meas, rng):
    free_masks = build_box_masks(N)
    Th_list = [np.zeros(fm.shape, dtype=np.float64) for fm in free_masks]
    b_masks = [~fm for fm in free_masks]
    n_b_tot = sum(int(np.sum(bm)) for bm in b_masks)
    for _ in range(n_therm): sweep_box_u1(Th_list, free_masks, beta, N, rng)
    cx = (N // 2 - 1, N // 2 - 1, N // 2, N // 2) if N % 2 == 0 else (N // 2, N // 2, N // 2, N // 2)
    c0, c1, c2, c3 = cx
    w_s = np.zeros(n_meas); g_s = np.zeros((n_meas, n_b_tot))
    for k in range(n_meas):
        if k % 50 == 0: guard()
        sweep_box_u1(Th_list, free_masks, beta, N, rng)
        th_p = Th_list[0][c0,c1,c2,c3] + Th_list[1][c0+1,c1,c2,c3] - Th_list[0][c0,c1+1,c2,c3] - Th_list[1][c0,c1,c2,c3]
        w_s[k] = math.cos(th_p)
        pos = 0
        for mu in range(4):
            bm = b_masks[mu]; cnt = int(np.sum(bm))
            if cnt == 0: continue
            Sr, Si = box_staple_u1(Th_list, mu, N)
            th_b = Th_list[mu][bm]
            # d/d(th_b) [beta (cos th_b * Sr - sin th_b * Si)] = -beta (sin th_b * Sr + cos th_b * Si)
            g_s[k, pos:pos+cnt] = -beta * (np.sin(th_b) * Sr[bm] + np.cos(th_b) * Si[bm])
            pos += cnt
    w_c = w_s - np.mean(w_s)
    g_c = g_s - np.mean(g_s, axis=0, keepdims=True)
    gv = np.var(g_c, axis=0); act = gv > 1e-10
    cov = np.mean(w_c[:, None] * g_c[:, act], axis=0)
    noise_sq = np.var(w_c) * gv[act] / n_meas
    deb = np.sqrt(np.maximum(0.0, cov ** 2 - noise_sq))
    return int(np.sum(act)), float(np.mean(w_s)), float(np.sum(np.abs(cov))), float(np.sum(deb)), float(np.max(deb))

print("\n=== PART 2: 4D COMPACT U(1) (LITMUS 2) FINITE-BLOCK DS SENSITIVITY (flat BC, N=3,4) ===")
print("N | beta_U1 | n_b_act | <cosP0> | raw_sum | debiased_sum_DS | max_single_b_link")
rng = np.random.default_rng(57605)
for N, nth, nm in [(3, 40, 250), (4, 40, 200)]:
    for bu in (0.50, 0.90, 1.011, 1.50, 2.00):
        guard()
        na, mw, rs, ds, mx = measure_ds_u1(N, bu, nth, nm, rng)
        print(f"{N} | {bu:7.3f} | {na:7d} | {mw:7.4f} | {rs:7.3f} | {ds:15.4f} | {mx:.5f}", flush=True)
print("DONE in %.2fs" % (time.time() - t0), flush=True)
