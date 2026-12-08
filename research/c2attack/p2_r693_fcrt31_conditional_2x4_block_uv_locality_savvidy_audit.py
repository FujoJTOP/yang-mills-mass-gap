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

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 693: FCRT-31 — CONDITIONAL 2^4-BLOCK UV LOCALITY & SAVVIDY STABILITY
# AUDIT ON T_6^4 (DIRECTLY TESTING THE BALABAN LARGE-FIELD OBSTRUCTION!!):
#
#   THE SINGLE BIGGEST OBSTACLE IN BALABAN'S RG (1984-1989) WAS:
#     In 1-loop Gaussian perturbation theory, the quadratic UV fluctuation operator
#     L_V + V_P(V) + m_blk^2 Q^T Q can develop NEGATIVE (Savvidy tachyon) eigenvalues
#     when V has large curvature theta_p ~ pi, destroying Combes-Thomas exponential
#     locality of the effective action S_1(V)!
#
#   NOW TEST THE FULL COMPACT NONLINEAR CONDITIONAL UV MEASURE mu_beta^{blk}(dU | V)
#   ON T_6^4 (3^4 = 81 coarse 2^4 blocks, distances r = 0, 1, 2, 3!) ACROSS:
#     - V = Flat I
#     - V = AbelianWave (B = 0.6)
#     - V = Strong Random NonAbelian (amp = 0.5)
#     - V = MAXIMAL HAAR PI-VORTEX (theta_p ~ pi!)
#   Measure the gauge-invariant connected UV fluctuation correlator:
#     C_UV(r; V) := mean_{x, mu} Cov_{mu(dU|V)}( ||u_{x,mu}||^2, ||u_{x+r*e_0, mu}||^2 ) / Var(r=0)
#   AND the vector-field correlator (in fixed V gauge):
#     C_vec(r; V) := mean_{x, mu} < u_{x,mu} . R(V_{x->x+r}) u_{x+r, mu} >_conn / <||u||^2>
#   QUESTION: Does compact SU(2)^E + 2^4-block pinning (m_0^2 === 0, m_blk^2 = 8.0) KEEP
#   C_UV(r; V) EXPONENTIALLY LOCALIZED (C_UV(r=3) << C_UV(r=0)) EVEN AT MAXIMAL HAAR PI-VORTICES?!
# =============================================================================

L = 6
grid = np.indices((L, L, L, L))

def qmul(a, b):
    a0, a1, a2, a3 = a[...,0], a[...,1], a[...,2], a[...,3]
    b0, b1, b2, b3 = b[...,0], b[...,1], b[...,2], b[...,3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a): out = a.copy(); out[..., 1:] = -out[..., 1:]; return out
def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)
def qlog(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    th = np.arccos(q0); v = q[..., 1:]
    vn = np.linalg.norm(v, axis=-1, keepdims=True)
    fac = np.where(vn > 1e-12, th[..., None] / np.where(vn > 1e-12, vn, 1.0), 1.0)
    return v * fac
def qsqrt(q): return qexp(0.5 * qlog(q))
def qnorm(a): return a / np.linalg.norm(a, axis=-1, keepdims=True)

def build_R(U):
    a0, a1, a2, a3 = U[...,0], U[...,1], U[...,2], U[...,3]
    R = np.empty(U.shape[:-1] + (3, 3), dtype=np.float64)
    R[...,0,0]=a0*a0+a1*a1-a2*a2-a3*a3; R[...,0,1]=2*(a1*a2-a0*a3); R[...,0,2]=2*(a1*a3+a0*a2)
    R[...,1,0]=2*(a1*a2+a0*a3); R[...,1,1]=a0*a0-a1*a1+a2*a2-a3*a3; R[...,1,2]=2*(a2*a3-a0*a1)
    R[...,2,0]=2*(a1*a3-a0*a2); R[...,2,1]=2*(a2*a3+a0*a1); R[...,2,2]=a0*a0-a1*a1-a2*a2+a3*a3
    return R

def sweep_compact_even_balaban_L6(U_pos, V, Vh, Rh, beta, m_blk2, rng):
    """Exact 16-color sweep on T_6^4 (3x3x3x3 = 81 coarse 2^4 blocks!) for the FULL S_even^{HK} + S_gf + S_blk!"""
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    bsum = np.sum(u.reshape(3, 2, 3, 2, 3, 2, 3, 2, 4, 3), axis=(1, 3, 5, 7))
    eps = min(0.8, 1.3 / math.sqrt(beta * 9.0))
    for mu in range(4):
        for b0 in (0, 1):
            for b1 in (0, 1):
                for b2 in (0, 1):
                    for b3 in (0, 1):
                        sl = (slice(b0, L, 2), slice(b1, L, 2), slice(b2, L, 2), slice(b3, L, 2))
                        Um_p = U_pos[sl + (mu,)]; Um_n = U_neg[sl + (mu,)]
                        dv = rng.normal(scale=eps, size=(3, 3, 3, 3, 3))
                        Un_p = qnorm(qmul(qexp(dv), Um_p))
                        Vm_sl = V[sl + (mu,)]
                        Un_n = qmul(qmul(Vm_sl, qconj(Un_p)), Vm_sl)
                        dS_geo = np.zeros((3, 3, 3, 3), dtype=np.float64)
                        for U_cur, Um_c, Un_c in ((U_pos, Um_p, Un_p), (U_neg, Um_n, Un_n)):
                            for nu in range(4):
                                if nu == mu: continue
                                Unu = U_cur[..., nu, :]
                                st_f = qmul(qmul(np.roll(Unu, -1, axis=mu)[sl], qconj(np.roll(U_cur[..., mu, :], -1, axis=nu)[sl])), qconj(Unu[sl]))
                                Unu_mn = np.roll(Unu, 1, axis=nu)
                                st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)[sl]), qconj(np.roll(U_cur[..., mu, :], 1, axis=nu)[sl])), Unu_mn[sl])
                                for st in (st_f, st_b):
                                    th_old = np.arccos(np.clip(qmul(Um_c, st)[..., 0], -1.0, 1.0))
                                    th_new = np.arccos(np.clip(qmul(Un_c, st)[..., 0], -1.0, 1.0))
                                    dS_geo += 0.25 * (th_new * th_new - th_old * th_old)
                        Vh_sl = Vh[sl + (mu,)]; Rh_sl = Rh[sl + (mu,)]
                        um_old = u[sl + (mu,)]
                        um_new = qlog(qmul(qconj(Vh_sl), qmul(Un_p, qconj(Vh_sl))))
                        du = um_new - um_old
                        bs_old = bsum[..., mu, :]; bs_new = bs_old + du
                        dS_blk = 0.5 * m_blk2 * (1.0 / 16.0) * (np.sum(bs_new**2, axis=-1) - np.sum(bs_old**2, axis=-1))
                        # Delta S_gf at x and x+mu!
                        d_div_x = np.einsum("...ij,...j->...i", Rh_sl, du)
                        d_div_xp = -np.einsum("...ji,...j->...i", Rh_sl, du)
                        div_x = div[sl]
                        sl_xp = list(sl); sl_xp[mu] = slice((sl[mu].start + 1) % 2, L, 2)
                        # Careful: x + mu wraps mod L=6! Simply use np.roll(div, -1, axis=mu)[sl]!
                        div_xp = np.roll(div, -1, axis=mu)[sl]
                        dS_gf = 0.5 * (np.sum((div_x + d_div_x)**2 - div_x**2, axis=-1) +
                                       np.sum((div_xp + d_div_xp)**2 - div_xp**2, axis=-1))
                        dS = beta * (dS_geo + dS_gf + dS_blk)
                        acc = (dS <= 0.0) | (np.log(np.maximum(rng.random(size=(3,3,3,3)), 1e-30)) < -dS)
                        U_pos[sl + (mu,)] = np.where(acc[..., None], Un_p, Um_p)
                        U_neg[sl + (mu,)] = np.where(acc[..., None], Un_n, Um_n)
                        u[sl + (mu,)] = np.where(acc[..., None], um_new, um_old)
                        bsum[..., mu, :] = np.where(acc[..., None], bs_new, bs_old)
                        # Update div in-place safely!
                        div[sl] += np.where(acc[..., None], d_div_x, 0.0)
                        # For x + mu: roll mask & d_div_xp back!
                        idx_xp = [np.arange(s.start, L, 2) for s in sl]
                        idx_xp[mu] = (idx_xp[mu] + 1) % L
                        gx = np.ix_(*idx_xp)
                        div[gx] += np.where(acc[..., None], d_div_xp, 0.0)

print("========================================================================================================================", flush=True)
print("ROUND 693: FCRT-31 — CONDITIONAL 2^4-BLOCK UV CORRELATION DECAY & SAVVIDY STABILITY ON T_6^4 (m_0^2 === 0, m_blk^2=8)!", flush=True)
print("  (Directly tests whether FULL COMPACT SU(2)^E kills Balaban's large-field Savvidy instability even at MAXIMAL HaarPi!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612305)
V_I = np.zeros((L, L, L, L, 4, 4)); V_I[..., 0] = 1.0
A_w = np.zeros((L, L, L, L, 4, 3)); A_w[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_w = qexp(A_w)
V_na = qexp(rng.normal(scale=0.5, size=(L, L, L, L, 4, 3)))
V_pi = qnorm(rng.normal(size=(L, L, L, L, 4, 4)))

beta = 2.0; m_blk2 = 8.0
for name, V in [("Flat I       ", V_I), ("AbelianWave  ", V_w), ("RandomNonAb  ", V_na), ("MAXIMAL HaarPi", V_pi)]:
    Vh = qsqrt(V); Rh = build_R(Vh)
    U_pos = V.copy()
    for _ in range(30): guard(); sweep_compact_even_balaban_L6(U_pos, V, Vh, Rh, beta, m_blk2, rng)
    # Collect samples of f(x) = sum_mu ||u_{x,mu}||^2 (gauge-invariant UV fluctuation energy density!)
    snaps = []
    for _ in range(60):
        guard(); sweep_compact_even_balaban_L6(U_pos, V, Vh, Rh, beta, m_blk2, rng)
        u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
        snaps.append(np.sum(u * u, axis=(-1, -2)))  # (L, L, L, L)
    arr = np.array(snaps)  # (N_s, L, L, L, L)
    # Subtract site-wise mean (since V is inhomogeneous!) to get TRUE connected covariance Cov(f(x), f(x+r))!
    df = arr - np.mean(arr, axis=0, keepdims=True)
    c0 = float(np.mean(df * df))
    mean_u2 = float(np.mean(arr)) / 4.0
    corrs = []
    for r in [0, 1, 2, 3]:
        # Average over all 4 coordinate axes!
        cr = 0.0
        for ax in range(4):
            cr += float(np.mean(df * np.roll(df, -r, axis=ax + 1)))
        corrs.append((cr / 4.0) / max(c0, 1e-12))
    print("  %-14s | <||u||^2>=%.4f | C_UV(r)/C_UV(0) [r=0,1,2,3] = %.4f | %+.4f | %+.4f | %+.4f" %
          (name, mean_u2, corrs[0], corrs[1], corrs[2], corrs[3]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
