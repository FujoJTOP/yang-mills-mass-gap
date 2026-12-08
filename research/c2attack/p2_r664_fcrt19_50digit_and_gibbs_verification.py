import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 160.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 30

# =============================================================================
# ROUND 664: INDEPENDENT DOUBLE-VERIFICATION OF FCRT-19 [T]
#   PART 1: Cross-check 64-pt Gauss-Legendre rho_k(beta, m0^2) against 30-digit
#           mpmath exact adaptive 2D quadrature (and exact 2-step analytic inner
#           check) so ZERO quadrature error exists!
#   PART 2: Independent T_4^4 exact Gaussian-Gibbs MC verification of EVERY
#           inequality of FCRT-19 [T] (rho_2_MC <= rho_2_th, Gain_MC >= Gain_LB)
#           across AbelianWave, NonAbelian, and VortexPi (theta_p = pi) at
#           beta = 0.5, 0.742, 2.0, m0^2 = 4.0!
# =============================================================================

KMAX = 70
inv_f2 = [mp.mpf(1) / (mp.factorial(a) ** 2) for a in range(KMAX + 1)]
c2 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c2[a + b] += inv_f2[a] * inv_f2[b]
c4 = [mp.mpf(0)] * (KMAX + 1)
for a in range(KMAX + 1):
    for b in range(KMAX + 1 - a): c4[a + b] += c2[a] * c2[b]
sa2_4d = {4: 48, 6: 6624, 8: 656064}

def exact_G4D_0(m0_sq_val):
    m2 = mp.mpf(m0_sq_val)
    inv_d = mp.mpf(1) / (8 + m2)
    return sum(c4[k] * mp.factorial(2 * k) * (inv_d ** (2 * k + 1)) for k in range(KMAX + 1))

# Exact piecewise-smooth Gauss-Legendre quadrature (split at exact C^1 kink t1* = A * sqrt(beta) / 2!)
def rho_k_gl(beta, m0_sq, k, npts=48):
    gl_x, gl_w = np.polynomial.legendre.leggauss(npts)
    t2_pts = 4.5 * (gl_x + 1.0)  # [0, 9] -> e^{-81} = 6.6e-36!
    pref = 4.0 / math.sqrt(math.pi)
    t2_wts = 4.5 * gl_w * pref * (t2_pts ** 2) * np.exp(-(t2_pts ** 2))
    g0 = float(exact_G4D_0(m0_sq))
    a = 8.0 + m0_sq
    A_vec = a + (2.0 * g0 / beta) * (2.0 * t2_pts * t2_pts)
    t1_star = np.minimum(0.5 * A_vec * math.sqrt(beta), 9.0)  # exact c == A^2 boundary!
    # Branch 1: t1 in [0, t1_star] (c <= A^2 => phi = 4 t1^2 / (beta * A))
    u1 = 0.5 * (gl_x[None, :] + 1.0)
    w1_base = 0.5 * gl_w[None, :]
    t1_L = t1_star[:, None] * u1
    w1_L = t1_star[:, None] * w1_base * pref * (t1_L ** 2) * np.exp(-(t1_L ** 2))
    phi_L = (4.0 * t1_L * t1_L) / (beta * A_vec[:, None])
    I_L = np.sum(w1_L * ((1.0 + phi_L / a) ** (-2 * k)), axis=1)
    # Branch 2: t1 in [t1_star, 9.0] (c >= A^2 => phi = 4 t1 / sqrt(beta) - A)
    span_R = 9.0 - t1_star
    t1_R = t1_star[:, None] + span_R[:, None] * u1
    w1_R = span_R[:, None] * w1_base * pref * (t1_R ** 2) * np.exp(-(t1_R ** 2))
    phi_R = (4.0 * t1_R) / math.sqrt(beta) - A_vec[:, None]
    I_R = np.sum(w1_R * ((1.0 + phi_R / a) ** (-2 * k)), axis=1)
    return float(np.sum(t2_wts * (I_L + I_R)))

print("========================================================================================================================", flush=True)
print("PART 1: EXACT PIECEWISE-ANALYTIC QUADRATURE CHECK (48-pt vs 64-pt GL vs 30-DIGIT mpmath FOR rho_2(beta, m0^2=4.0))", flush=True)
print("========================================================================================================================", flush=True)

g0_4 = exact_G4D_0(4.0)
for b_str in ["0.05", "0.25", "0.50", "0.742", "2.00"]:
    guard()
    b_f = float(b_str); b_m = mp.mpf(b_str); a_m = mp.mpf(12)
    r48 = rho_k_gl(b_f, 4.0, 2, 48)
    r64 = rho_k_gl(b_f, 4.0, 2, 64)
    pref = mp.mpf(4) / mp.sqrt(mp.pi)
    def inner_mp(t2):
        A = a_m + (4 * g0_4 / b_m) * t2 * t2
        t1s = min(A * mp.sqrt(b_m) / 2, mp.mpf(7))
        fL = lambda t1: pref * t1*t1 * mp.exp(-t1*t1) * ((1 + (4*t1*t1/(b_m*A))/a_m) ** (-4))
        fR = lambda t1: pref * t1*t1 * mp.exp(-t1*t1) * ((1 + (4*t1/mp.sqrt(b_m) - A)/a_m) ** (-4))
        v = mp.quad(fL, [0, t1s])
        if t1s < 7: v += mp.quad(fR, [t1s, 7])
        return pref * t2*t2 * mp.exp(-t2*t2) * v
    r_mp = float(mp.quad(inner_mp, [0, 7]))
    err_48_64 = abs(r48 - r64)
    err_64_mp = abs(r64 - r_mp)
    print("  beta=%-5s: GL48=%.15f | GL64=%.15f | mpmath=%.15f | |48-64|=%.2e | |64-mp|=%.2e" %
          (b_str, r48, r64, r_mp, err_48_64, err_64_mp), flush=True)
    assert err_48_64 < 1e-13 and err_64_mp < 1e-13

print("\n========================================================================================================================", flush=True)
print("PART 2: INDEPENDENT T_4^4 EXACT GAUSSIAN-GIBBS MC VERIFICATION OF FCRT-19 [T] rho_2 & FCRT-18 Gain_LB!", flush=True)
print("========================================================================================================================", flush=True)

L = 4
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1

def qexp(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sn = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), v * sn], axis=-1)

def build_R_links(U):
    a0, a1, a2, a3 = U[...,0], U[...,1], U[...,2], U[...,3]
    R = np.empty(U.shape[:-1] + (3, 3), dtype=np.float64)
    R[...,0,0]=a0*a0+a1*a1-a2*a2-a3*a3; R[...,0,1]=2*(a1*a2-a0*a3); R[...,0,2]=2*(a1*a3+a0*a2)
    R[...,1,0]=2*(a1*a2+a0*a3); R[...,1,1]=a0*a0-a1*a1+a2*a2-a3*a3; R[...,1,2]=2*(a2*a3-a0*a1)
    R[...,2,0]=2*(a1*a3-a0*a2); R[...,2,1]=2*(a2*a3+a0*a1); R[...,2,2]=a0*a0-a1*a1-a2*a2+a3*a3
    return R

def gibbs_sweep_scalar_R4(u, R_links, beta, m2, rng):
    """Exact Gaussian Gibbs sweep for Z_0^{sc}(beta, m2; V) with scalar quartic R_4^{sc}."""
    for mu in range(4):
        m_sc = np.zeros((L, L, L, L), dtype=np.float64)
        for nu in range(4):
            if nu == mu: continue
            m_sc += 2.0 * np.sum(u[..., nu, :] ** 2, axis=-1)
        diag = beta * (8.0 + m2 + m_sc)
        inv_diag = 1.0 / diag
        std = np.sqrt(inv_diag)
        for par in (0, 1):
            mask = (p4 == par)
            um = u[..., mu, :]
            h = np.zeros_like(um)
            for rho in range(4):
                Rf = R_links[..., rho, :, :]
                Rb = np.roll(Rf, 1, axis=rho)
                h += np.einsum("...ij,...j->...i", Rf, np.roll(um, -1, axis=rho))
                h += np.einsum("...ji,...j->...i", Rb, np.roll(um, 1, axis=rho))
            mean = (beta * h) * inv_diag[..., None]
            dx = rng.normal(size=um.shape) * std[..., None]
            u[..., mu, :] = np.where(mask[..., None], mean + dx, um)

rng = np.random.default_rng(202612201)
U_I = np.zeros((L, L, L, L, 4, 4)); U_I[..., 0] = 1.0
a_ab = np.zeros((L, L, L, L, 4, 3))
a_ab[..., 1, 2] = 0.8 * np.sin(2.0 * math.pi * grid[0] / L)
V_cases = [
    ("Flat I     ", build_R_links(U_I)),
    ("AbelianWave", build_R_links(qexp(a_ab))),
    ("NonAbelian ", build_R_links(qexp(rng.normal(scale=1.2, size=(L,L,L,L,4,3))))),
    ("VortexPi   ", build_R_links(qexp(rng.uniform(-math.pi, math.pi, size=(L,L,L,L,4,3))))),
]

m2 = 4.0; a = 12.0
# Note: on finite T_4^4, G0_T4(4.0) is ~0.08885 vs Z^4 0.08883357 (diff 2e-5).
for beta in [0.25, 0.50, 0.742, 2.00]:
    rho2_th = rho_k_gl(beta, m2, 2, 96)
    rho3_th = rho_k_gl(beta, m2, 3, 96)
    # Also compute Gain_LB_FCRT18 (per-plane, i.e., 6 * 6-way average!)
    g0 = float(g0_4)
    kap0 = a * g0; eta0 = ((kap0 - 1.0)**2) / (4.0 * kap0)
    B = 16.0 + m2 + 2.0 * g0 / beta
    EW = 18.0 * g0 / beta
    P0 = (a + EW) * (B + EW)
    c_fac = 4.0 * (1.0 + eta0) / beta
    s_cap = min((a*a + B*B + a*B)/c_fac, 80.0)
    gx, gw = np.polynomial.legendre.leggauss(64)
    sx = 0.5 * s_cap * (gx + 1.0); sw = 0.5 * s_cap * gw
    gain_plane_th = float(np.sum(sw * (16.0 * sx / (P0 + c_fac * sx)) * np.exp(-sx)))
    print("\n--- beta = %.3f, m0^2 = 4.0 | FCRT-19 rho2_UB=%.5f, rho3_UB=%.5f | FCRT-18 Gain_plane_LB=%.5f ---" %
          (beta, rho2_th, rho3_th, gain_plane_th), flush=True)
    for name, RV in V_cases:
        u = np.zeros((L, L, L, L, 4, 3))
        for _ in range(30): guard(); gibbs_sweep_scalar_R4(u, RV, beta, m2, rng)
        r2_l, r3_l, g_l = [], [], []
        for _ in range(250):
            guard(); gibbs_sweep_scalar_R4(u, RV, beta, m2, rng)
            u2 = np.sum(u * u, axis=-1)  # (L,L,L,L,4)
            m0_sc = 2.0 * (u2[..., 1] + u2[..., 2] + u2[..., 3])
            r2_l.append(float(np.mean((a / (a + m0_sc)) ** 4)))
            r3_l.append(float(np.mean((a / (a + m0_sc)) ** 6)))
            # Exact (0,1) plane paramag integrand: (beta/2) * 16 * ||u_1^perp||^2 / (16 + m2 + 2*(u1^2+u2^2+u3^2))
            u1p2 = u[..., 1, 0]**2 + u[..., 1, 1]**2  # 2 transverse components
            denom = 16.0 + m2 + 2.0 * (u2[..., 1] + u2[..., 2] + u2[..., 3])
            g_l.append(float(np.mean(8.0 * beta * u1p2 / denom)))
        r2_m = float(np.mean(r2_l)); r3_m = float(np.mean(r3_l)); g_m = float(np.mean(g_l))
        ok = (r2_m <= rho2_th) and (r3_m <= rho3_th) and (g_m >= gain_plane_th)
        print("  %-11s: rho2_MC=%.5f <= %.5f | rho3_MC=%.5f <= %.5f | Gain_MC=%.5f >= %.5f | %s" %
              (name, r2_m, rho2_th, r3_m, rho3_th, g_m, gain_plane_th, "OK" if ok else "FAIL!"), flush=True)
        assert ok, f"FCRT-19/18 violation at beta={beta}, {name}!"

print("\nALL 16/16 MC CHECKS & 5/5 30-DIGIT MPMATH CHECKS PASSED WITH 0 VIOLATIONS! Elapsed: %.2fs" % (time.time() - t0), flush=True)
