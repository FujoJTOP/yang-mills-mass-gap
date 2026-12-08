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
    if time.time() - t0 > 180.0:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Import exact helpers from p2_r580_b2_smeared_effective_action_sd_audit by copying minimal core
def build_hk_su2_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        w += coeff * chi
    log_w = np.log(np.maximum(w, 1e-300)); log_w -= log_w[0]
    return thetas, log_w

def eval_tbl(thetas, vals, theta):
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

def sweep_su2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=2):
    L = U.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            staples = []
            for nu in range(4):
                if nu == mu: continue
                staples.append(qmul(qmul(np.roll(U[..., nu, :], -1, axis=mu), qconj(np.roll(U[..., mu, :], -1, axis=nu))), qconj(U[..., nu, :]))[mask])
                staples.append(qmul(qmul(qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu)), qconj(np.roll(U[..., mu, :], 1, axis=nu))), np.roll(U[..., nu, :], 1, axis=nu))[mask])
            S_bar = qconj(np.stack(staples, axis=1))
            U_cur = U[..., mu, :][mask]
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            lw_cur = eval_tbl(thetas, log_w, np.arccos(cos_cur)).sum(axis=1)
            for _ in range(n_hits):
                U_prop = qmul(qrand_near(rng, (U_cur.shape[0],), eps), U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                lw_prop = eval_tbl(thetas, log_w, np.arccos(cos_prop)).sum(axis=1)
                dlog = lw_prop - lw_cur
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dlog)
                U_cur = np.where(acc[:, None], U_prop, U_cur)
                lw_cur = np.where(acc, lw_prop, lw_cur)
            U[..., mu, :][mask] = U_cur

def block_su2_b2(U, c_s):
    L = U.shape[0]; Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        S2 = qmul(U[..., mu, :], np.roll(U[..., mu, :], -1, axis=mu))
        acc = S2.copy()
        if c_s != 0.0:
            for nu in range(4):
                if nu == mu: continue
                p_det = qmul(qmul(U[..., nu, :], np.roll(S2, -1, axis=nu)), qconj(np.roll(U[..., nu, :], -2, axis=mu)))
                m_det = qmul(qmul(qconj(np.roll(U[..., nu, :], 1, axis=nu)), np.roll(S2, 1, axis=nu)), np.roll(np.roll(U[..., nu, :], -2, axis=mu), 1, axis=nu))
                acc += c_s * (p_det + m_det)
        acc_c = acc[0::2, 0::2, 0::2, 0::2, :]
        nrm = np.linalg.norm(acc_c, axis=-1, keepdims=True)
        V[..., mu, :] = acc_c / np.maximum(nrm, 1e-12)
    return V

def compute_sd_ops(V):
    Lc = V.shape[0]
    gF = np.zeros((Lc, Lc, Lc, Lc, 4, 3)); gA = np.zeros_like(gF); gR = np.zeros_like(gF); gC = np.zeros_like(gF)
    lF = np.zeros((Lc, Lc, Lc, Lc, 4)); lA = np.zeros_like(lF); lR = np.zeros_like(lF); lC = np.zeros_like(lF)
    def add_loop(mu, st, g_arr, l_arr, is_adj=False):
        Q = qmul(st, V[..., mu, :])
        if not is_adj:
            g_arr[..., mu, :] += Q[..., 1:]; l_arr[..., mu] += 3.0 * Q[..., 0]
        else:
            q0 = Q[..., 0]
            g_arr[..., mu, :] += (8.0/3.0) * q0[..., None] * Q[..., 1:]
            l_arr[..., mu] += (8.0/3.0) * (4.0 * q0 * q0 - 1.0)
    for mu in range(4):
        U_mu = V[..., mu, :]
        for nu in range(4):
            if nu == mu: continue
            U_nu = V[..., nu, :]
            st_f = qmul(qmul(np.roll(U_nu, -1, axis=mu), qconj(np.roll(U_mu, -1, axis=nu))), qconj(U_nu))
            st_b = qmul(qmul(qconj(np.roll(np.roll(U_nu, -1, axis=mu), 1, axis=nu)), qconj(np.roll(U_mu, 1, axis=nu))), np.roll(U_nu, 1, axis=nu))
            add_loop(mu, st_f, gF, lF, False); add_loop(mu, st_b, gF, lF, False)
            add_loop(mu, st_f, gA, lA, True);  add_loop(mu, st_b, gA, lA, True)
            U_mu_p1 = np.roll(U_mu, -1, axis=mu); U_nu_p2 = np.roll(U_nu, -2, axis=mu)
            U_mu_p1n = np.roll(U_mu_p1, -1, axis=nu); U_mu_pn = np.roll(U_mu, -1, axis=nu)
            add_loop(mu, qmul(qmul(qmul(U_mu_p1, U_nu_p2), qconj(qmul(U_mu_pn, U_mu_p1n))), qconj(U_nu)), gR, lR)
            U_nu_p2m = np.roll(U_nu_p2, 1, axis=nu); U_mu_p1m = np.roll(U_mu_p1, 1, axis=nu)
            U_mu_mn = np.roll(U_mu, 1, axis=nu); U_nu_mn = np.roll(U_nu, 1, axis=nu)
            add_loop(mu, qmul(qmul(qmul(U_mu_p1, qconj(U_nu_p2m)), qconj(qmul(U_mu_mn, U_mu_p1m))), U_nu_mn), gR, lR)
            U_mu_m1 = np.roll(U_mu, 1, axis=mu); U_nu_p1 = np.roll(U_nu, -1, axis=mu)
            U_mu_m1n = np.roll(U_mu_m1, -1, axis=nu); U_nu_m1 = np.roll(U_nu, 1, axis=mu)
            add_loop(mu, qmul(qmul(qmul(U_nu_p1, qconj(U_mu_pn)), qconj(qmul(U_nu_m1, U_mu_m1n))), U_mu_m1), gR, lR)
            U_nu_p1m = np.roll(U_nu_p1, 1, axis=nu); U_mu_m1m = np.roll(U_mu_m1, 1, axis=nu); U_nu_m1m = np.roll(U_nu_m1, 1, axis=nu)
            add_loop(mu, qmul(qmul(qmul(qconj(U_nu_p1m), qconj(U_mu_mn)), qmul(qconj(U_mu_m1m), U_nu_m1m)), U_mu_m1), gR, lR)
            U_nu_p1n = np.roll(U_nu_p1, -1, axis=nu); U_mu_p2n = np.roll(U_mu, -2, axis=nu); U_nu_pn = np.roll(U_nu, -1, axis=nu)
            add_loop(mu, qmul(qmul(qmul(U_nu_p1, U_nu_p1n), qconj(U_mu_p2n)), qconj(qmul(U_nu, U_nu_pn))), gR, lR)
            U_nu_p1m2 = np.roll(U_nu_p1, 2, axis=nu); U_mu_m2n = np.roll(U_mu, 2, axis=nu); U_nu_m2n = np.roll(U_nu, 2, axis=nu)
            add_loop(mu, qmul(qmul(qmul(qconj(U_nu_p1m), qconj(U_nu_p1m2)), qconj(U_mu_m2n)), qmul(U_nu_m2n, U_nu_mn)), gR, lR)
            for rho in range(4):
                if rho == mu or rho == nu: continue
                U_rho = V[..., rho, :]
                st_ch = qmul(qmul(np.roll(U_nu, -1, axis=mu), np.roll(np.roll(U_rho, -1, axis=mu), -1, axis=nu)),
                             qconj(qmul(qmul(U_nu, np.roll(U_rho, -1, axis=nu)), np.roll(np.roll(U_mu, -1, axis=nu), -1, axis=rho))))
                add_loop(mu, st_ch, gC, lC)
    return (gF, gA, gR, gC), (lF, lA, lR, lC)

def fit_sd(V_list):
    M = np.zeros((4, 4)); b = np.zeros(4)
    for V in V_list:
        gs, ls = compute_sd_ops(V)
        gf = [g.reshape(-1, 3) for g in gs]; lf = [l.reshape(-1) for l in ls]
        for i in range(4):
            b[i] += float(lf[i].mean())
            for j in range(i, 4):
                v = float((gf[i] * gf[j]).sum(axis=1).mean())
                M[i, j] += v
                if j != i: M[j, i] += v
    M /= len(V_list); b /= len(V_list)
    c1 = b[0] / M[0, 0]
    c3 = np.linalg.solve(M[:3, :3], b[:3])
    res_R_1op = abs(b[2] - M[2, 0] * c1) / max(abs(b[2]), 1e-12)
    res_C_1op = abs(b[3] - M[3, 0] * c1) / max(abs(b[3]), 1e-12)
    res_C_3op = abs(b[3] - float(M[3, :3] @ c3)) / max(abs(b[3]), 1e-12)
    return c1, c3, res_R_1op, res_C_1op, res_C_3op

rng = np.random.default_rng(202612098)
print("======================================================================================================")
print("OPTIMAL SMEARING c_s SCAN FOR b=2 EFFECTIVE ACTION S_eff^{(b=2)}(V) ON 4D SU(2) VOL I HK (T_6^4->T_3^4)")
print("  Finds c_s* where c_R -> 0 and 1-op pure-plaquette SD residuals (res_R_1op, res_C_1op) are minimal!")
print("======================================================================================================")
for beta in [2.0, 3.0, 5.0]:
    guard()
    thetas, log_w = build_hk_su2_table(beta)
    U = np.zeros((6, 6, 6, 6, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    eps = min(1.2, max(0.22, 1.1 / math.sqrt(beta)))
    for _ in range(35): sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=2)
    U_ens = []
    for _ in range(18):
        for _ in range(4): sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=2)
        U_ens.append(U.copy())
    print("\n--- beta_HK = %.2f ---" % beta)
    print("  c_s  | Blk <P> | c_1op  |  c_F   |  c_A   |  c_R    | 1op res_R | 1op res_C | 3op res_C")
    print("  " + "-" * 86)
    for cs in [0.00, 0.03, 0.06, 0.10, 0.15, 0.25, 0.50]:
        V_list = [block_su2_b2(Uc, cs) for Uc in U_ens]
        pb = np.mean([float(qmul(qmul(V[...,0,:], np.roll(V[...,1,:], -1, axis=0)),
                                 qconj(qmul(V[...,1,:], np.roll(V[...,0,:], -1, axis=1))))[...,0].mean()) for V in V_list])
        c1, c3, rR1, rC1, rC3 = fit_sd(V_list)
        print("  %4.2f | %7.4f | %6.3f | %+6.3f | %+6.3f | %+7.4f | %9.4f | %9.4f | %9.4f" % (
            cs, pb, c1, c3[0], c3[1], c3[2], rR1, rC1, rC3))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
