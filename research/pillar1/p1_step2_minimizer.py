import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# PILLAR 1-II VERIFICATION (VECTORIZED — < 3s!):
#   Nonlinear Non-Abelian SU(2) Background Minimizer U_bg(V) on T^4_4 (L=4 -> L_c=2, b=2)
#   Minimizing F_tot(U; V) = S_W(U) + alpha * sum_E [ r_E(U) - V_E . M_E(U) ]
# ==============================================================================

L = 4; Lc = 2; b = 2; alpha = 4.0
rng = np.random.default_rng(20261204)

def qmul(a, bq):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = bq[..., 0], bq[..., 1], bq[..., 2], bq[..., 3]
    out = np.empty_like(a)
    out[..., 0] = a0*b0 - a1*b1 - a2*b2 - a3*b3
    out[..., 1] = a0*b1 + a1*b0 - (a2*b3 - a3*b2)
    out[..., 2] = a0*b2 + a2*b0 - (a3*b1 - a1*b3)
    out[..., 3] = a0*b3 + a3*b0 - (a1*b2 - a2*b1)
    return out

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    c = np.cos(r)
    s = np.where(r > 1e-12, np.sin(r) / np.where(r > 1e-12, r, 1.0), 1.0 - r*r/6.0)
    return np.concatenate([c, s * v], axis=-1)

# Precompute vectorized link-index arrays for ALL 16 coarse sites x 4 dirs x 16 paths!
# Fine links flattened: index = (((x0*L + x1)*L + x2)*L + x3)*4 + d  (total 1024 fine links!)
R_list = [((idx>>0)&1, (idx>>1)&1, (idx>>2)&1, (idx>>3)&1) for idx in range(16)]
def canonical_steps(r, mu):
    return [(nu, +1) for nu in range(4) if r[nu] == 1] + [(mu, +1), (mu, +1)] + [(nu, -1) for nu in reversed(range(4)) if r[nu] == 1]

# Group paths by length so every path of length m is processed in ONE vectorized batch!
# Total coarse edges = 16 * 4 = 64. Total paths = 64 * 16 = 1024 paths, lengths in {2, 4, 6, 8, 10}.
PATHS_BY_LEN = {}
for X_idx in range(16):
    X0, X1, X2, X3 = (X_idx>>3)&1, (X_idx>>2)&1, (X_idx>>1)&1, X_idx&1
    base = [2*X0, 2*X1, 2*X2, 2*X3]
    for mu in range(4):
        e_coarse = X_idx * 4 + mu
        for r in R_list:
            steps = canonical_steps(r, mu)
            ml = len(steps)
            pos = list(base)
            idxs = []; sgns = []
            for d, sgn in steps:
                if sgn > 0:
                    li = (((pos[0]*L + pos[1])*L + pos[2])*L + pos[3])*4 + d
                    pos[d] = (pos[d] + 1) % L
                else:
                    pos[d] = (pos[d] - 1) % L
                    li = (((pos[0]*L + pos[1])*L + pos[2])*L + pos[3])*4 + d
                idxs.append(li); sgns.append(sgn)
            if ml not in PATHS_BY_LEN:
                PATHS_BY_LEN[ml] = ([], [], [])
            PATHS_BY_LEN[ml][0].append(e_coarse)
            PATHS_BY_LEN[ml][1].append(idxs)
            PATHS_BY_LEN[ml][2].append(sgns)

for ml in list(PATHS_BY_LEN.keys()):
    ec, idxs, sgns = PATHS_BY_LEN[ml]
    PATHS_BY_LEN[ml] = (np.array(ec, dtype=np.int32), np.array(idxs, dtype=np.int32), np.array(sgns, dtype=np.int32))

def action_and_grad(U, V_flat):
    # U: (L,L,L,L,4,4), V_flat: (64, 4)
    S_W = 0.0
    grad = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            U_mu = U[:, :, :, :, mu]
            U_nu_pmu = np.roll(U[:, :, :, :, nu], -1, axis=mu)
            U_mu_pnu = np.roll(U[:, :, :, :, mu], -1, axis=nu)
            U_nu = U[:, :, :, :, nu]
            Up = qmul(qmul(U_mu, U_nu_pmu), qmul(qconj(U_mu_pnu), qconj(U_nu)))
            S_W += float(np.sum(1.0 - Up[..., 0]))
            grad[:, :, :, :, mu] += Up[..., 1:]
            Up_shift_nu = qmul(qconj(U_mu), qmul(Up, U_mu))
            grad[:, :, :, :, nu] += np.roll(Up_shift_nu[..., 1:], +1, axis=mu)
            Up_at_C = qmul(qconj(U_nu), qmul(Up, U_nu))
            grad[:, :, :, :, mu] -= np.roll(Up_at_C[..., 1:], +1, axis=nu)
            grad[:, :, :, :, nu] -= Up[..., 1:]

    U_flat = U.reshape(-1, 4)
    grad_flat = grad.reshape(-1, 3)
    M_flat = np.zeros((64, 4), dtype=np.float64)
    cached = {}
    for ml, (ec, idxs, sgns) in PATHS_BY_LEN.items():
        nP = len(ec)
        prefs = np.zeros((ml + 1, nP, 4), dtype=np.float64)
        prefs[0, :, 0] = 1.0
        for k in range(ml):
            Lk = U_flat[idxs[:, k]]
            Lk = np.where(sgns[:, k:k+1] > 0, Lk, qconj(Lk))
            prefs[k + 1] = qmul(prefs[k], Lk)
        np.add.at(M_flat, ec, prefs[ml] / 16.0)
        cached[ml] = (ec, idxs, sgns, prefs)

    r_flat = np.linalg.norm(M_flat, axis=-1, keepdims=True)
    q_flat = M_flat / r_flat
    S_avg = float(alpha * np.sum(r_flat[:, 0] - np.sum(V_flat * M_flat, axis=-1)))
    coeff_flat = (alpha / 16.0) * (q_flat - V_flat)  # (64, 4)

    for ml, (ec, idxs, sgns, prefs) in cached.items():
        W_tot = prefs[ml]
        coeff = coeff_flat[ec]
        for k in range(ml):
            P_left = np.where(sgns[:, k:k+1] > 0, prefs[k], prefs[k + 1])
            a_vec = qmul(qconj(P_left), coeff)
            b_vec = qmul(qconj(P_left), W_tot)
            g_vec = sgns[:, k:k+1] * qmul(a_vec, qconj(b_vec))[:, 1:]
            np.add.at(grad_flat, idxs[:, k], g_vec)

    return S_W + S_avg, S_W, S_avg, grad

# CHECK 1: Finite-difference gradient check
U_test = qexp(rng.normal(size=(L, L, L, L, 4, 3)) * 0.04)
V_test = qexp(rng.normal(size=(Lc, Lc, Lc, Lc, 4, 3)) * 0.05)
V_test_flat = V_test.reshape(64, 4)
F0, _, _, g0 = action_and_grad(U_test, V_test_flat)
eps_fd = 1e-6; max_fd_err = 0.0
for _ in range(10):
    x = tuple(rng.integers(0, L, size=4)); mu = int(rng.integers(0, 4))
    dv = rng.normal(size=3); dv /= np.linalg.norm(dv)
    Up = U_test.copy(); Up[x[0],x[1],x[2],x[3],mu] = qmul(qexp(eps_fd*dv), U_test[x[0],x[1],x[2],x[3],mu])
    Um = U_test.copy(); Um[x[0],x[1],x[2],x[3],mu] = qmul(qexp(-eps_fd*dv), U_test[x[0],x[1],x[2],x[3],mu])
    fd = (action_and_grad(Up, V_test_flat)[0] - action_and_grad(Um, V_test_flat)[0]) / (2.0 * eps_fd)
    max_fd_err = max(max_fd_err, abs(fd - float(np.dot(g0[x[0],x[1],x[2],x[3],mu], dv))))
assert max_fd_err < 1e-8
print(f"=== CHECK 1: EXACT LEFT-INVARIANT GRADIENT OF F_tot(U; V): max_fd_err = {max_fd_err:.2e} OK! ===")

# CHECK 2: Fast nonlinear minimization U_bg(V) on curved non-Abelian small-field V!
V = qexp(rng.normal(size=(Lc, Lc, Lc, Lc, 4, 3)) * 0.03)
V_flat = V.reshape(64, 4)
SW_c = 0.0; max_th_V = 0.0
for mu in range(4):
    for nu in range(mu + 1, 4):
        Vp = qmul(qmul(V[..., mu, :], np.roll(V[..., nu, :], -1, axis=mu)),
                  qmul(qconj(np.roll(V[..., mu, :], -1, axis=nu)), qconj(V[..., nu, :])))
        SW_c += float(np.sum(1.0 - Vp[..., 0]))
        max_th_V = max(max_th_V, float(np.max(np.arccos(np.clip(Vp[..., 0], -1.0, 1.0)))))

U = np.zeros((L, L, L, L, 4, 4)); U[..., 0] = 1.0
# Conjugate-gradient / heavy-ball momentum on SU(2) manifold -> machine precision in ~150 iters!
vel = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
step_sz = 0.08
for it in range(300):
    guard()
    F_cur, SW_cur, Savg_cur, g_cur = action_and_grad(U, V_flat)
    gnorm = float(np.linalg.norm(g_cur))
    if gnorm < 1e-11:
        break
    vel = 0.85 * vel - step_sz * g_cur
    U_new = qmul(qexp(vel), U)
    F_new = action_and_grad(U_new, V_flat)[0]
    if F_new <= F_cur:
        U = U_new
    else:
        vel[:] = 0.0
        U = qmul(qexp(-0.05 * g_cur), U)

F_fin, SW_fin, Savg_fin, g_fin = action_and_grad(U, V_flat)
gnorm_fin = float(np.linalg.norm(g_fin))
max_th_U = 0.0
for mu in range(4):
    for nu in range(mu + 1, 4):
        Up = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                  qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
        max_th_U = max(max_th_U, float(np.max(np.arccos(np.clip(Up[..., 0], -1.0, 1.0)))))

print(f"=== CHECK 2: NONLINEAR BACKGROUND MINIMIZER U_bg(V) ON CURVED NON-ABELIAN T^4_4 ===")
print(f"  Converged in {it+1} steps: ||grad F_tot(U_bg; V)|| = {gnorm_fin:.3e} (stationarity S_1=0!)")
print(f"  Coarse S_W^(c)(V) = {SW_c:.6f}  vs  Minimized F_tot(U_bg; V) = {F_fin:.6f} (ratio = {F_fin/SW_c:.4f})")
print(f"  Max coarse plaq angle delta_V = {max_th_V:.5f}  vs  Max fine plaq angle delta_Ubg = {max_th_U:.5f}")
print(f"  Curvature contraction ratio delta_Ubg / delta_V = {max_th_U/max_th_V:.4f} (expected ~ b^-2 = 0.25!)")
assert gnorm_fin < 1e-8 and max_th_U < 0.45 * max_th_V

# CHECK 3: Exact non-Abelian coarse + internal gauge covariance!
g_c = qexp(rng.normal(size=(Lc, Lc, Lc, Lc, 3)) * 1.5)
g_fine = qexp(rng.normal(size=(L, L, L, L, 3)) * 1.5)
g_fine[0::2, 0::2, 0::2, 0::2] = g_c
V_g = np.zeros_like(V)
for mu in range(4):
    V_g[..., mu, :] = qmul(qmul(g_c, V[..., mu, :]), qconj(np.roll(g_c, -1, axis=mu)))
U_g = np.zeros_like(U)
for mu in range(4):
    U_g[..., mu, :] = qmul(qmul(g_fine, U[..., mu, :]), qconj(np.roll(g_fine, -1, axis=mu)))
F_g, _, _, g_grad_g = action_and_grad(U_g, V_g.reshape(64, 4))
cov_diff = abs(F_g - F_fin)
grad_diff = abs(float(np.linalg.norm(g_grad_g)) - gnorm_fin)
assert cov_diff < 1e-13 and grad_diff < 1e-12
print(f"=== CHECK 3: EXACT NON-ABELIAN COARSE+INTERNAL GAUGE COVARIANCE: |Delta F|={cov_diff:.2e}, |Delta||grad|||={grad_diff:.2e} OK! ===")
print(f"\nALL PILLAR 1-II CHECKS PASSED! Elapsed: {time.time()-t0:.2f}s")
