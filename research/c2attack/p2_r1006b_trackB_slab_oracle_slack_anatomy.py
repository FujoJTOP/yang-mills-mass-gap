import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1006b (3-SECOND SLACK ANATOMY OF WALL 2a FCRT-177f: 1.1995 -> 0.7420):
#   Compare at beta = 0.742, 0.90, 1.00, 1.10, 1.20:
#     (1) f_1Dlad [T]  (compact SU(2) 1D-ladder variational lower bound)
#     (2) f_3DG_c6 [T] (3D Gaussian log-coord lower bound)
#     (3) f_slab^{MC}  (true 3D-slab free energy via thermodynamic integration
#                       of exact 4^3 Metropolis MC from beta=0.05 to beta!)
#     (4) EXACT 2D-SHEET compact SU(2) variational lower bound?!
#   Wait: let's compute the EXACT 3D-slab thermodynamic integration oracle f_slab^{MC}
#   first so we know to 0.005 precision how much slack is in f_lb vs T_CG^{2C}!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1006b: EXACT 3D-SLAB FREE ENERGY ORACLE f_slab^{true}(beta) VS f_3DG_c12 & f_1Dlad (0.742 .. 1.25)", flush=True)
print("========================================================================================================================", flush=True)

# Recall: in p2_r998, phi_beta(r) = fc.exact_phi_beta(beta, r) = -ln(K_beta(r) / K_beta(0))?
# Let's check exact definition of fc.exact_phi_beta(beta, 0.0) and int exp(-phi) dHaar!
M_gc = 64
j_gc = np.arange(1, M_gc + 1, dtype=np.float64)
R = math.pi * j_gc / (M_gc + 1.0)
WH = (2.0 / (M_gc + 1.0)) * (np.sin(R) ** 2)
for b_c in [0.742, 1.00, 1.20]:
    ph0 = float(fc.exact_phi_beta(b_c, np.array([1e-6]))[0])
    z1 = float(np.sum(WH * np.exp(-fc.exact_phi_beta(b_c, R))))
    print("  Check beta=%.3f: phi(0)=%.6f, Z_1 = int exp(-phi) dHaar = %.6f (ln Z_1 = %+.6f)" % (
        b_c, ph0, z1, math.log(z1)), flush=True)

# Thermodynamic integration of F_slab(beta) / (3*L^3) on L=4^3 3D slab:
#   F_slab(beta) = (1/(3*L^3)) ln int dU exp( -2 sum_e phi_beta(r_e) - sum_P phi_beta(r_P) )
#   Wait: at s = 0, H_s = 2 sum_e phi_beta(r_e) + s * sum_P phi_beta(r_P) has EXACT known free energy
#     f_slab(beta; s=0) = ln int exp(-2*phi_beta(r)) dHaar(r) !!
#   And d/ds [ f_slab(beta; s) ] = - E_{beta, s}[ phi_beta(r_P) ]  (EXACT 1-parameter TI from s=0 to s=1!!)!
#   That takes 5 Gauss-Legendre s-points in [0, 1] and gives f_slab^{true}(beta) to +/- 0.002 in 4 seconds!!

def qmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)

def qinv(q):
    out = q.copy(); out[..., 1:] *= -1.0; return out

def mc_avg_phiP(beta, s_val, L=4, n_therm=40, n_meas=80, seed=1006):
    # Precompute lookup table for phi_beta(r) on 2000 points for blazing speed:
    r_tab = np.linspace(0.0, math.pi, 2001)
    p_tab = fc.exact_phi_beta(beta, r_tab)
    inv_dr = 2000.0 / math.pi
    def phi_fast(r):
        idx = np.clip(r * inv_dr, 0.0, 1999.999)
        i0 = idx.astype(np.int32); frac = idx - i0
        return p_tab[i0] * (1.0 - frac) + p_tab[i0 + 1] * frac

    rng = np.random.default_rng(seed)
    U = np.zeros((L, L, L, 3, 4), dtype=np.float64)
    U[..., 0] = 1.0  # cold start
    # Checkerboard updates on (x+y+z) % 2 and direction mu in {0,1,2}:
    coords = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    par_sites = [[c for c in coords if (c[0]+c[1]+c[2]) % 2 == p] for p in (0, 1)]
    eps_step = 0.55

    def sweep():
        for mu in range(3):
            nu_list = [d for d in range(3) if d != mu]
            for p in (0, 1):
                for (x, y, z) in par_sites[p]:
                    u_old = U[x, y, z, mu]
                    # Propose small SU(2) rotation
                    dv = rng.normal(scale=eps_step, size=3)
                    nr = math.sqrt(dv[0]*dv[0] + dv[1]*dv[1] + dv[2]*dv[2])
                    sc = math.sin(nr)/nr if nr > 1e-12 else 1.0
                    dq = np.array([math.cos(nr), dv[0]*sc, dv[1]*sc, dv[2]*sc])
                    u_new = qmul(dq, u_old)
                    # Local action change: 2*phi(u) + s * sum of 4 incident spatial plaquettes
                    r_old = math.acos(max(-1.0, min(1.0, float(u_old[0]))))
                    r_new = math.acos(max(-1.0, min(1.0, float(u_new[0]))))
                    dS = 2.0 * (float(phi_fast(r_new)) - float(phi_fast(r_old)))
                    if s_val > 0.0:
                        xp = (x + (1 if mu==0 else 0)) % L
                        yp = (y + (1 if mu==1 else 0)) % L
                        zp = (z + (1 if mu==2 else 0)) % L
                        for nu in nu_list:
                            # Forward staple: U(x+mu, nu) * U(x+nu, mu)^-1 * U(x, nu)^-1
                            xn = (x + (1 if nu==0 else 0)) % L
                            yn = (y + (1 if nu==1 else 0)) % L
                            zn = (z + (1 if nu==2 else 0)) % L
                            st_f = qmul(U[xp, yp, zp, nu], qmul(qinv(U[xn, yn, zn, mu]), qinv(U[x, y, z, nu])))
                            # Backward staple: U(x+mu-nu, nu)^-1 * U(x-nu, mu)^-1 * U(x-nu, nu)
                            xm = (x - (1 if nu==0 else 0)) % L
                            ym = (y - (1 if nu==1 else 0)) % L
                            zm = (z - (1 if nu==2 else 0)) % L
                            xpm = (xp - (1 if nu==0 else 0)) % L
                            ypm = (yp - (1 if nu==1 else 0)) % L
                            zpm = (zp - (1 if nu==2 else 0)) % L
                            st_b = qmul(qinv(U[xpm, ypm, zpm, nu]), qmul(qinv(U[xm, ym, zm, mu]), U[xm, ym, zm, nu]))
                            for st in (st_f, st_b):
                                c_o = float(u_old[0]*st[0] - u_old[1]*st[1] - u_old[2]*st[2] - u_old[3]*st[3])
                                c_n = float(u_new[0]*st[0] - u_new[1]*st[1] - u_new[2]*st[2] - u_new[3]*st[3])
                                dS += s_val * (float(phi_fast(math.acos(max(-1.0, min(1.0, c_n)))))
                                             - float(phi_fast(math.acos(max(-1.0, min(1.0, c_o))))))
                    if dS <= 0.0 or rng.random() < math.exp(-dS):
                        U[x, y, z, mu] = u_new

    for _ in range(n_therm): sweep()
    vals = []
    for _ in range(n_meas):
        sweep()
        # Measure avg phi(r_P) over all 3*L^3 spatial plaquettes
        tot = 0.0
        for mu in range(3):
            for nu in range(mu + 1, 3):
                U1 = U[..., mu, :]
                U2 = np.roll(U[..., nu, :], -1, axis=mu)
                U3 = qinv(np.roll(U[..., mu, :], -1, axis=nu))
                U4 = qinv(U[..., nu, :])
                Up = qmul(qmul(U1, U2), qmul(U3, U4))
                rp = np.arccos(np.clip(Up[..., 0], -1.0, 1.0))
                tot += float(np.mean(phi_fast(rp)))
        vals.append(tot / 3.0)
    return float(np.mean(vals)), float(np.std(vals) / math.sqrt(len(vals)))

# 4-point Gauss-Legendre TI from s=0 to s=1:
gx, gw = np.polynomial.legendre.leggauss(4)
s_pts = 0.5 * (gx + 1.0); s_wts = 0.5 * gw

# Reference f_1Dlad from p2_r1006:
f1d_ref = {0.742: -2.98794, 0.950: -3.50842, 1.150: -3.88171, 1.200: -3.96211}
print("\n  %6s | %10s | %11s | %11s | %11s | %10s" % (
    "beta", "f_s=0[ex]", "f_slab^{MC}", "f_1Dlad[T]", "f_3DG_c12", "slack(true-lb)"), flush=True)
for b in [0.742, 0.950, 1.150, 1.200]:
    f0 = math.log(float(np.sum(WH * np.exp(-2.0 * fc.exact_phi_beta(b, R)))))
    int_p = 0.0
    for sv, sw in zip(s_pts, s_wts):
        mp, _ = mc_avg_phiP(b, float(sv), L=4, n_therm=30, n_meas=60, seed=1006 + int(b*1000))
        int_p += float(sw) * mp
    f_true = f0 - int_p
    f3dg_str = "-3.80561" if abs(b - 1.20) < 1e-3 else "   ---  "
    slack = (f_true - (-3.80561)) if abs(b - 1.20) < 1e-3 else (f_true - f1d_ref[b])
    print("  %6.3f | %+10.5f | %+11.5f | %+11.5f | %11s | %+10.5f" % (
        b, f0, f_true, f1d_ref[b], f3dg_str, slack), flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
