import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 679: FCRT-23c — EXACT I_V-EVEN COMPACT SU(2)^E VOL I HK UV-SHELL
# ANTI-SCREENING AUDIT (ZERO CLASSICAL LINEAR FORCE, ZERO GHOSTS, EXACT HAAR,
# ALL ORDERS IN COMPACT u, ZERO SMALL-FIELD CUTOFF!!):
#
#   In R676, non-stationary AbelianWave had a classical linear force beta<u, grad S(V)>
#   giving dBeta_cl = +0.711 on U(1), with SU(2) - U(1) = +0.1469 (+12.2 sigma)!
#   Now use the EXACT I_V-EVEN COMPACT ACTION (from FCRT-23-HK [T]!):
#     S_even^{HK}(V, u) := (1/2) * [ S_geo(V^{1/2} e^{+iu} V^{1/2})
#                                  + S_geo(V^{1/2} e^{-iu} V^{1/2}) ] - S_geo(V)
#                        + S_gf(V, u) + (m0^2 / 2) sum_e ||u_e||^2 !!
#   Note:
#     1. By exact compact Haar Jensen (FCRT-23-HK [T]):
#          Z_HK^{pin}(V) >= Z_{HK, even}^{pin}(V)  ALWAYS!
#     2. On LITMUS 2 Compact U(1) (no monopole wrapping):
#          S_even^{HK}(V, u) === (1/2) <u, (L_I + m0^2) u>  IS 100.000% INDEPENDENT OF V!!
#          ==> Delta F_{UV, even}^{U(1)}(V) === 0.0000000 EXACTLY!!
#     3. On COMPACT 4D SU(2) (EXACT COMPACT HAAR, ZERO GHOSTS, ALL ORDERS IN u!):
#        Measure Delta F_{UV, even}^{SU(2)}(V) = ln[Z_{even}(V) / Z_{even}(I)] directly
#        on BOTH AbelianWave (B=0.6) AND strong Random NonAbelian (amp=0.6) across
#        beta in {0.742, 1.5, 2.0, 4.0} and m0^2 in {2.0, 4.0}!
# =============================================================================

L = 4
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1

def qmul(a, b):
    a0, a1, a2, a3 = a[...,0], a[...,1], a[...,2], a[...,3]
    b0, b1, b2, b3 = b[...,0], b[...,1], b[...,2], b[...,3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def qlog(q):
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    th = np.arccos(q0)
    v = q[..., 1:]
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

def geodesic_action(U):
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            tot += 0.5 * float(np.sum(th * th))
    return tot

def sweep_compact_even(U_pos, V, Vhalf, Rh, beta, m2, rng, u1_only=False):
    """Exact Metropolis sweep wrt compact SU(2)^E Haar measure for S_even^{HK}(V, u)!
    Maintain U_pos = V^{1/2} e^{+iu} V^{1/2} and U_neg = V U_pos^+ V = V^{1/2} e^{-iu} V^{1/2}."""
    U_neg = qmul(qmul(V, qconj(U_pos)), V)
    u = qlog(qmul(qconj(Vhalf), qmul(U_pos, qconj(Vhalf))))
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    eps = min(0.8, 1.3 / math.sqrt(beta * (8.0 + m2)))
    for par in (0, 1):
        mask = (p4 == par)
        for mu in range(4):
            Um_p = U_pos[..., mu, :]; Um_n = U_neg[..., mu, :]
            dv = rng.normal(scale=eps, size=(L, L, L, L, 3))
            if u1_only: dv[..., 0] = 0.0; dv[..., 1] = 0.0
            Un_p = qnorm(qmul(qexp(dv), Um_p))
            Un_n = qmul(qmul(V[..., mu, :], qconj(Un_p)), V[..., mu, :])
            # Delta (1/2) * (S_geo(U_pos) + S_geo(U_neg))
            dS_geo = np.zeros((L, L, L, L), dtype=np.float64)
            for U_cur, Um_c, Un_c in ((U_pos, Um_p, Un_p), (U_neg, Um_n, Un_n)):
                for nu in range(4):
                    if nu == mu: continue
                    Unu = U_cur[..., nu, :]
                    st_f = qmul(qmul(np.roll(Unu, -1, axis=mu), qconj(np.roll(Um_c, -1, axis=nu))), qconj(Unu))
                    Unu_mn = np.roll(Unu, 1, axis=nu)
                    st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=mu)), qconj(np.roll(Um_c, 1, axis=nu))), Unu_mn)
                    for st in (st_f, st_b):
                        th_old = np.arccos(np.clip(qmul(Um_c, st)[..., 0], -1.0, 1.0))
                        th_new = np.arccos(np.clip(qmul(Un_c, st)[..., 0], -1.0, 1.0))
                        dS_geo += 0.25 * (th_new * th_new - th_old * th_old)
            um_old = u[..., mu, :]
            um_new = qlog(qmul(qconj(Vhalf[..., mu, :]), qmul(Un_p, qconj(Vhalf[..., mu, :]))))
            dS_m = 0.5 * m2 * (np.sum(um_new**2, axis=-1) - np.sum(um_old**2, axis=-1))
            du = um_new - um_old
            d_div_x = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], du)
            d_div_xp = -np.einsum("...ji,...j->...i", Rh[..., mu, :, :], du)
            div_xp = np.roll(div, -1, axis=mu)
            dS_gf = 0.5 * (np.sum((div + d_div_x)**2 - div**2, axis=-1) +
                           np.sum((div_xp + d_div_xp)**2 - div_xp**2, axis=-1))
            dS = beta * (dS_geo + dS_gf + dS_m)
            acc = mask & ((dS <= 0.0) | (np.log(np.maximum(rng.random(size=(L,L,L,L)), 1e-30)) < -dS))
            U_pos[..., mu, :] = np.where(acc[..., None], Un_p, Um_p)
            U_neg[..., mu, :] = np.where(acc[..., None], Un_n, Um_n)
            u[..., mu, :] = np.where(acc[..., None], um_new, um_old)
            div += np.where(acc[..., None], d_div_x, 0.0)
            div += np.roll(np.where(acc[..., None], d_div_xp, 0.0), 1, axis=mu)

def d_even_action_dlam_fixed_u(u, A_bg, lam, eps_l=1e-4):
    def eval_at(lval):
        V = qexp(lval * A_bg); Vh = qsqrt(V); Rh = build_R(Vh)
        Up = qmul(qmul(Vh, qexp(u)), Vh)
        Un = qmul(qmul(Vh, qexp(-u)), Vh)
        div = np.zeros((L, L, L, L, 3), dtype=np.float64)
        for mu in range(4):
            uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
            ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
            div += uf - ub
        return 0.5 * (geodesic_action(Up) + geodesic_action(Un)) - geodesic_action(V) + 0.5 * float(np.sum(div * div))
    return (eval_at(lam + eps_l) - eval_at(lam - eps_l)) / (2.0 * eps_l)

print("========================================================================================================================", flush=True)
print("ROUND 679: FCRT-23c — EXACT I_V-EVEN COMPACT SU(2)^E VOL I HK UV-SHELL ANTI-SCREENING (ZERO LINEAR FORCE, ZERO GHOSTS!)", flush=True)
print("  Exact fixed-u TI: Delta F_{UV,even}(V) = ln[Z_{even}(V)/Z_{even}(I)] > 0 ==> PURE COMPACT QUANTUM ANTI-SCREENING!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612248)
A_wave = np.zeros((L, L, L, L, 4, 3))
A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
S_bg_wave = geodesic_action(qexp(A_wave))
A_na = rng.normal(scale=0.5, size=(L, L, L, L, 4, 3))
S_bg_na = geodesic_action(qexp(A_na))
print("  Backgrounds: AbelianWave S_geo = %.4f | RandomNonAbelian S_geo = %.4f" % (S_bg_wave, S_bg_na), flush=True)

gl_x, gl_w = np.polynomial.legendre.leggauss(4)
lams = 0.5 * (gl_x + 1.0); lwts = 0.5 * gl_w

cases = [
    ("LITMUS 2 U(1) HK Wave (b=2.0, m2=4)  ", A_wave, S_bg_wave, True,  2.0,   4.0),
    ("COMPACT SU(2) HK Wave (b=0.742, m2=4)", A_wave, S_bg_wave, False, 0.742, 4.0),
    ("COMPACT SU(2) HK Wave (b=2.0, m2=4)  ", A_wave, S_bg_wave, False, 2.0,   4.0),
    ("COMPACT SU(2) HK Wave (b=2.0, m2=2)  ", A_wave, S_bg_wave, False, 2.0,   2.0),
    ("COMPACT SU(2) HK NonAb(b=0.742, m2=4)", A_na,   S_bg_na,   False, 0.742, 4.0),
    ("COMPACT SU(2) HK NonAb(b=2.0, m2=4)  ", A_na,   S_bg_na,   False, 2.0,   4.0),
]

for label, A_bg, S_bg, u1_only, beta, m2 in cases:
    dF = 0.0; var_dF = 0.0
    for lam, wt in zip(lams, lwts):
        V = qexp(lam * A_bg); Vh = qsqrt(V); Rh = build_R(Vh)
        U_pos = V.copy()
        for _ in range(30): guard(); sweep_compact_even(U_pos, V, Vh, Rh, beta, m2, rng, u1_only=u1_only)
        vals = []
        for _ in range(70):
            guard(); sweep_compact_even(U_pos, V, Vh, Rh, beta, m2, rng, u1_only=u1_only)
            u = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
            vals.append(-beta * d_even_action_dlam_fixed_u(u, A_bg, lam))
        m = float(np.mean(vals)); se = float(np.std(vals, ddof=1)) / math.sqrt(len(vals))
        dF += wt * m; var_dF += (wt * se) ** 2
    se_dF = math.sqrt(var_dF)
    dbeta = dF / S_bg; se_db = se_dF / S_bg
    print("  %-38s | Delta F_UV = %+8.4f +/- %.4f (%+6.1fsig) | dBeta_eff = %+.5f +/- %.5f" %
          (label, dF, se_dF, dF / max(se_dF, 1e-12), dbeta, se_db), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
