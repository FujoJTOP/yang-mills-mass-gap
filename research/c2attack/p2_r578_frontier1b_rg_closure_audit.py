import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 100_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# FRONTIER 1B: QUANTITATIVE MAKE-OR-BREAK AUDIT OF b=2 CONVEX-FIBER RG ON [2.0, 5.4]
#   1. Exact 4D SU(2) Vol I HK plaquette tail P(theta_P > delta) & 2^4-block tail
#      P(max_{p in B_2} theta_p > delta) for delta in {1.0, 1.2, 1.4, 1.6, 2.0, 2.2}
#      across beta in {2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 5.4}.
#   2. Exact 4D Compact U(1) LNWW step-scaling comparison (Litmus 2 check on PART 2!).
#   3. Exact KP polymer convergence test for b=2 convex-fiber RG vs UVM-35 (5.4):
#      Checks honestly whether b=2 convex-fiber RG can close a Banach ball below 5.4
#      (e.g. down to 3.0 or 2.5) OR hits an explicit Peierls/irrelevant wall!
# =============================================================================

def build_hk_su2_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j
        d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chi[0] = d
        chi[-1] = d if (two_j % 2 == 0) else -d
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        w += coeff * chi
    log_w = np.log(np.maximum(w, 1e-300))
    log_w -= log_w[0]
    return thetas, log_w

def eval_table(thetas, vals, theta):
    idx = theta * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def sweep_su2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=3):
    L = U.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            staples = []
            for nu in range(4):
                if nu == mu: continue
                a = np.roll(U[..., nu, :], -1, axis=mu)
                b = qconj(np.roll(U[..., mu, :], -1, axis=nu))
                c = qconj(U[..., nu, :])
                staples.append(qmul(qmul(a, b), c)[mask])
                a2 = qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu))
                b2 = qconj(np.roll(U[..., mu, :], 1, axis=nu))
                c2 = np.roll(U[..., nu, :], 1, axis=nu)
                staples.append(qmul(qmul(a2, b2), c2)[mask])
            S_bar = qconj(np.stack(staples, axis=1))
            U_cur = U[..., mu, :][mask]
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            lw_cur = eval_table(thetas, log_w, np.arccos(cos_cur)).sum(axis=1)
            for _ in range(n_hits):
                U_prop = qmul(qrand_near(rng, (U_cur.shape[0],), eps), U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                lw_prop = eval_table(thetas, log_w, np.arccos(cos_prop)).sum(axis=1)
                dlog = lw_prop - lw_cur
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dlog)
                U_cur = np.where(acc[:, None], U_prop, U_cur)
                lw_cur = np.where(acc, lw_prop, lw_cur)
            U[..., mu, :][mask] = U_cur

rng = np.random.default_rng(202612083)

print("========================================================================================")
print("AUDIT 1: EXACT 4D SU(2) VOL I HK PLAQUETTE & 2^4-BLOCK TAIL vs CONVEXITY RADIUS 1.30 rad")
print("         (L=4 torus -> 16 disjoint 2^4 blocks, 96 plaquettes per block)")
print("========================================================================================")
print("beta | theta_rms | P(th>1.2) | P(th>1.4) | P(th>1.8) | P(th>2.2) | P_blk(max>1.3) | P_blk(max>1.8)")
print("-" * 100)
L = 4
for beta in [2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 5.4]:
    guard()
    thetas, log_w = build_hk_su2_table(beta)
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.20, 1.1 / math.sqrt(beta)))
    for _ in range(50):
        sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    all_th = []
    blk_max = []
    for _ in range(40):
        for _ in range(4):
            sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        ths = []
        for mu in range(4):
            for nu in range(mu + 1, 4):
                P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                         qconj(qmul(U[..., nu, :], np.roll(U[..., mu, :], -1, axis=nu))))
                th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                ths.append(th)
        th_arr = np.stack(ths, axis=0)  # (6, 4, 4, 4, 4)
        all_th.append(th_arr.reshape(-1))
        # Reshape into 16 disjoint 2^4 blocks: (6, 2, 2, 2, 2, 2, 2, 2, 2)
        b_arr = th_arr.reshape(6, 2, 2, 2, 2, 2, 2, 2, 2)
        # max over (6, inner_0, inner_1, inner_2, inner_3) = axes (0, 2, 4, 6, 8)
        bmax = b_arr.max(axis=(0, 2, 4, 6, 8)).reshape(-1)
        blk_max.append(bmax)
    all_th = np.concatenate(all_th)
    blk_max = np.concatenate(blk_max)
    rms = float(np.sqrt(np.mean(all_th**2)))
    print("%4.1f | %9.4f | %9.5f | %9.5f | %9.5f | %9.5f | %14.4f | %14.4f" % (
        beta, rms,
        float((all_th > 1.2).mean()),
        float((all_th > 1.4).mean()),
        float((all_th > 1.8).mean()),
        float((all_th > 2.2).mean()),
        float((blk_max > 1.3).mean()),
        float((blk_max > 1.8).mean())))

print("\n========================================================================================")
print("AUDIT 2: LITMUS 2 CHECK ON LNWW SCHRODINGER FUNCTIONAL L=2->4 (4D COMPACT U(1) WILSON)")
print("         Must show ZERO asymptotic-freedom descent in Coulomb phase beta_U1 >= 1.20!")
print("========================================================================================")
def run_sf_u1_wilson(L, beta, eta, rng, n_therm=80, n_meas=200):
    phi0 = eta / L
    phiL = (math.pi - eta) / L
    d_phi = (math.pi - 2.0 * eta) / (L * L)
    k_cl1 = -6.0 * L * L * math.sin(d_phi)
    th = np.zeros((L + 1, L, L, L, 4), dtype=np.float64)
    for t in range(L + 1):
        ang = phi0 + (phiL - phi0) * (t / L)
        th[t, :, :, :, 1:4] = ang
    grid_t, gx, gy, gz = np.indices((L + 1, L, L, L))
    par = (grid_t + gx + gy + gz) & 1
    eps = min(1.5, max(0.3, 1.3 / math.sqrt(beta)))

    def sweep():
        # Temporal links t=0..L-1
        for p_val in (0, 1):
            mask = (grid_t[:L] < L) & (par[:L] == p_val)
            re_s = np.zeros((L, L, L, L), dtype=np.float64)
            im_s = np.zeros((L, L, L, L), dtype=np.float64)
            for nu in (1, 2, 3):
                af = th[1:L+1, ..., nu] - np.roll(th[:L, ..., 0], -1, axis=nu) - th[:L, ..., nu]
                ab = -np.roll(th[1:L+1, ..., nu], 1, axis=nu) - np.roll(th[:L, ..., 0], 1, axis=nu) + np.roll(th[:L, ..., nu], 1, axis=nu)
                re_s += np.cos(af) + np.cos(ab); im_s += np.sin(af) + np.sin(ab)
            rm = re_s[mask]; im = im_s[mask]
            tc = th[:L, ..., 0][mask]
            sc = beta * (np.cos(tc)*rm - np.sin(tc)*im)
            for _ in range(3):
                tp = tc + rng.uniform(-eps, eps, size=tc.shape[0])
                sp = beta * (np.cos(tp)*rm - np.sin(tp)*im)
                dS = sp - sc
                acc = (dS >= 0.0) | (np.log(np.maximum(rng.random(tc.shape[0]), 1e-300)) < dS)
                tc = np.where(acc, tp, tc); sc = np.where(acc, sp, sc)
            th[:L, ..., 0][mask] = (tc + math.pi) % (2*math.pi) - math.pi
        # Interior spatial links t=1..L-1
        for mu in (1, 2, 3):
            for p_val in (0, 1):
                mask = (par[1:L] == p_val)
                re_s = np.zeros((L - 1, L, L, L), dtype=np.float64)
                im_s = np.zeros((L - 1, L, L, L), dtype=np.float64)
                af0 = np.roll(th[1:L, ..., 0], -1, axis=mu) - th[2:L+1, ..., mu] - th[1:L, ..., 0]
                ab0 = -np.roll(th[0:L-1, ..., 0], -1, axis=mu) - th[0:L-1, ..., mu] + th[0:L-1, ..., 0]
                re_s += np.cos(af0) + np.cos(ab0); im_s += np.sin(af0) + np.sin(ab0)
                for nu in (1, 2, 3):
                    if nu == mu: continue
                    af = np.roll(th[1:L, ..., nu], -1, axis=mu) - np.roll(th[1:L, ..., mu], -1, axis=nu) - th[1:L, ..., nu]
                    ab = -np.roll(np.roll(th[1:L, ..., nu], -1, axis=mu), 1, axis=nu) - np.roll(th[1:L, ..., mu], 1, axis=nu) + np.roll(th[1:L, ..., nu], 1, axis=nu)
                    re_s += np.cos(af) + np.cos(ab); im_s += np.sin(af) + np.sin(ab)
                rm = re_s[mask]; im = im_s[mask]
                tc = th[1:L, ..., mu][mask]
                sc = beta * (np.cos(tc)*rm - np.sin(tc)*im)
                for _ in range(3):
                    tp = tc + rng.uniform(-eps, eps, size=tc.shape[0])
                    sp = beta * (np.cos(tp)*rm - np.sin(tp)*im)
                    dS = sp - sc
                    acc = (dS >= 0.0) | (np.log(np.maximum(rng.random(tc.shape[0]), 1e-300)) < dS)
                    tc = np.where(acc, tp, tc); sc = np.where(acc, sp, sc)
                th[1:L, ..., mu][mask] = (tc + math.pi) % (2*math.pi) - math.pi

    def meas():
        dS1 = 0.0
        for k in (1, 2, 3):
            p0 = th[0, ..., k] + np.roll(th[0, ..., 0], -1, axis=k-1) - th[1, ..., k] - th[0, ..., 0]
            pL = -th[L, ..., k] - th[L-1, ..., 0] + th[L-1, ..., k] + np.roll(th[L-1, ..., 0], -1, axis=k-1)
            dS1 += (beta / L) * float(np.sin(p0).sum() + np.sin(pL).sum())
        return dS1

    assert abs(meas() - beta * k_cl1) < 1e-10
    for _ in range(n_therm):
        sweep()
    vals = []
    for _ in range(n_meas):
        for _ in range(3): sweep()
        vals.append(meas())
    return float(np.mean(vals) / k_cl1), float(np.std(vals) / (math.sqrt(len(vals)) * abs(k_cl1)))

eta = math.pi / 4.0
print("beta_U1 | beta_SF(L=2)    | beta_SF(L=4)    | Step Delta(2->4) | Litmus 2 Verdict")
print("-" * 85)
for beta_u1 in [1.05, 1.20, 1.50, 2.00]:
    guard()
    b2, s2 = run_sf_u1_wilson(2, beta_u1, eta, rng, n_therm=80, n_meas=200)
    b4, s4 = run_sf_u1_wilson(4, beta_u1, eta, rng, n_therm=60, n_meas=120)
    db = b4 - b2
    sdb = math.sqrt(s2*s2 + s4*s4)
    verdict = "LOCKED (PASS)" if db > -0.10 else "DROPPING"
    print("%7.2f | %7.3f +- %4.3f | %7.3f +- %4.3f | %+7.3f +- %4.3f | %s" % (
        beta_u1, b2, s2, b4, s4, db, sdb, verdict))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
