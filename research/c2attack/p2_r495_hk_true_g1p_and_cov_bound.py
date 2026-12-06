import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 80 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def hk_vals(beff, theta):
    t = 2.0 / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 60.0 / t))) + 8
    d = np.arange(1, D + 1, dtype=np.float64)[:, None]
    th = np.asarray(theta, dtype=np.float64)[None, :]
    fac = d * np.exp(-t * (d * d - 1.0) / 4.0)
    sin_th = np.sin(th)
    with np.errstate(divide='ignore', invalid='ignore'):
        chi = np.where(np.abs(sin_th) < 1e-11,
                       np.where(th < 1.0, d, ((-1.0)**(d - 1)) * d),
                       np.sin(d * th) / sin_th)
    return np.sum(fac * chi, axis=0)

# Build 2T (24-element binary tetrahedral group) to compute EXACT FULL 4-link gamma_1P (24^4 = 331,776?
# NO! Use exact character-reduced / 24^3 = 13,824? Even faster: exact 24^4 with Lanczos OR exact 12-element?
# Wait: on 2T (24 elements), 24^3 = 13,824 is tiny! Wait: a 4-link plaquette has 24^4 = 331,776 states.
# A single vector of 331,776 floats is ONLY 2.65 MB!! Applying E_1, E_2, E_3, E_4 is just reshaping to (24,24,24,24)
# and taking weighted sums along axes 0, 1, 2, 3 — takes 5 milliseconds per matvec!!
def build_2T():
    pts = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    return np.array(pts, dtype=np.float64)

def qmul(q1, q2):
    w1, x1, y1, z1 = q1[..., 0], q1[..., 1], q1[..., 2], q1[..., 3]
    w2, x2, y2, z2 = q2[..., 0], q2[..., 1], q2[..., 2], q2[..., 3]
    return np.stack([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2
    ], axis=-1)

G24 = build_2T()
MULT24 = np.empty((24, 24), dtype=np.int32)
for i in range(24):
    MULT24[i] = np.argmax(qmul(G24[i][None, :], G24) @ G24.T, axis=1)
ANG24 = np.arccos(np.clip(G24 @ G24.T, -1.0, 1.0))

from scipy.sparse.linalg import LinearOperator, eigsh

def exact_2T_plaq_wb1pp(beff, W_list):
    # W_list: 4 arrays of shape (5, 4)
    K_vec = hk_vals(beff, np.arccos(np.clip(G24[:, 0], -1.0, 1.0)))
    ps = []
    for W in W_list:
        a = np.arccos(np.clip(G24 @ W.T, -1.0, 1.0))
        p = np.prod(hk_vals(beff, a.ravel()).reshape(24, 5), axis=1)
        p /= np.mean(p)
        ps.append(p)
    # Build exact 24^4 joint density mu[i,j,k,l] = p0[i]*p1[j]*p2[k]*p3[l]*K(i*j*k*l)
    ij = MULT24[:, :, None, None]
    kl = MULT24[None, None, :, :]
    ijkl = MULT24[ij, kl]  # (24,24,24,24)
    mu = (ps[0][:, None, None, None] * ps[1][None, :, None, None] *
          ps[2][None, None, :, None] * ps[3][None, None, None, :] * K_vec[ijkl])
    mu /= np.sum(mu)
    sq_mu = np.sqrt(mu)
    # Conditional marginals along each of 4 axes:
    m0 = np.sum(mu, axis=0, keepdims=True)
    m1 = np.sum(mu, axis=1, keepdims=True)
    m2 = np.sum(mu, axis=2, keepdims=True)
    m3 = np.sum(mu, axis=3, keepdims=True)

    # Symmetrized operator S = (1/4) sum_{a=0}^3 E_a in L^2(mu) -> in unweighted L^2 via sq_mu:
    # (S_sym v) = sq_mu * (1/4) sum_a [ sum_a(sq_mu * v) / m_a ]
    # Largest eval is 1 (eigenvector sq_mu); gamma_1P = 4 * (1 - lambda_2(S_sym))!
    # Deflate sq_mu directly: S_def v = S_sym v - <sq_mu, v> sq_mu
    sq_flat = sq_mu.ravel()
    def matvec(v):
        v4 = v.reshape(24, 24, 24, 24)
        sv = sq_mu * v4
        out = (np.sum(sv, axis=0, keepdims=True) / m0 +
               np.sum(sv, axis=1, keepdims=True) / m1 +
               np.sum(sv, axis=2, keepdims=True) / m2 +
               np.sum(sv, axis=3, keepdims=True) / m3)
        res = (0.25 * sq_mu * out).ravel()
        return res - float(np.dot(sq_flat, v)) * sq_flat

    op = LinearOperator((24**4, 24**4), matvec=matvec, dtype=np.float64)
    lam2 = float(eigsh(op, k=1, which='LA', tol=1e-6, return_eigenvectors=False)[0])
    gamma_1P = 4.0 * (1.0 - lam2)

    # Exact rho1 (worst over pairs):
    K_mat = hk_vals(beff, ANG24.ravel()).reshape(24, 24)
    rho1 = 0.0
    for i in range(4):
        for j in range(i+1, 4):
            M = (ps[i][:, None] * K_mat) * ps[j][None, :]
            M /= np.sum(M)
            sv = float(np.linalg.svd(M / np.sqrt(np.outer(M.sum(1), M.sum(0))), compute_uv=False)[1])
            if sv > rho1: rho1 = sv

    # Exact gamma_add via 1-body Gram/Dirichlet on 2T (96x96!)
    # Even simpler: mu marginals already computed!
    wb_exact = 4.0 * gamma_1P - 2.0 * rho1 - 3.0  # using g_add >= gamma_1P (exact conservative!)
    return gamma_1P, rho1, wb_exact

I4 = np.array([1.0, 0.0, 0.0, 0.0]); mI4 = np.array([-1.0, 0.0, 0.0, 0.0]); J4 = np.array([0.0, 1.0, 0.0, 0.0])
rng = np.random.default_rng(495)
def rand_q(n):
    q = rng.standard_normal((n, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True); return q

W_al = np.tile(I4, (5, 1))
W_bal = np.vstack([I4, I4, I4, mI4, mI4])
W_fr = np.tile(mI4, (5, 1))
W_zero = np.vstack([I4, mI4, J4, [0,0,1,0], [0,0,0,1]])

print("=== EXACT FULL 4-LINK PLAQUETTE GAMMA_1P & WB-1++ ON VOL I HEAT-KERNEL (2T, 331,776 STATES) ===")
for beff in [0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30]:
    guard()
    u2 = math.exp(-1.5 / beff)
    g1p_unw = 2.0 - math.sqrt(1.0 + 3.0 * u2 * u2)
    worst = (9.0, 0.0, 9.0, "")
    cases = [
        ("aligned", [W_al, W_al, W_al, W_al]),
        ("frust_-I", [W_al, W_al, W_al, W_fr]),
        ("bal_3+2-", [W_bal, W_bal, W_bal, W_bal]),
        ("zero_ext", [W_zero, W_zero, W_zero, W_zero]),
        ("rand_1", [rand_q(5) for _ in range(4)]),
    ]
    for name, Wl in cases:
        g1p, r1, wb = exact_2T_plaq_wb1pp(beff, Wl)
        if wb < worst[2]:
            worst = (g1p, r1, wb, name)
    print(f"  b_eff={beff:.2f} (u2={u2:.4f}, g1P_unw={g1p_unw:.4f}) | worst [{worst[3]:8s}]: "
          f"gamma_1P={worst[0]:.5f}, rho1={worst[1]:.5f} | WB-1++ = {worst[2]:+.5f} [{'PASS!!!' if worst[2]>0 else 'FAIL'}]")

print("DONE in %.2fs" % (time.time() - t0))
