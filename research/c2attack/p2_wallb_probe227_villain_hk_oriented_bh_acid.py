"""
Probe 227 (100% ZERO MONTE CARLO — Exact Functional All-Harmonic Heat-Kernel & Wilson Oriented-Bianchi Acid Test!):
  DIAGNOSIS FROM PROBE 226:
    Why did U(1)@1.139 drop to 0.516 -> 0.011 in Probe 226?
    Because Probe 226 projected back onto a PURE COSINE beta*cos(theta) after each step, throwing away the
    Villain/higher-harmonic reshaping that kills U(1)'s cosine tadpole!
  EXACT TEST:
    1) Replace pure cosine Boltzmann factor exp(beta cos theta) by the EXACT HEAT-KERNEL / VILLAIN Boltzmann factor:
         - U(1) Villain:  a_m(beta_V) = exp( -m^2 / (2 * beta_V) )  (EXACTLY ZERO COSINE TADPOLE! beta_V^c ~ 0.64!)
         - SU(2) Heat-Kernel: a_j(beta_HK) = exp( -2*j*(j+1) / beta_HK )  (EXACTLY ZERO COSINE TADPOLE! Note:
           at small angle alpha, -log K_{HK}(alpha) = (beta_HK / 2) * alpha^2 + (1/6)*alpha^2 -> same Gaussian stiffness
           as Wilson beta = beta_HK, since chi_{1/2}(alpha) = cos(alpha) = 1 - alpha^2/2 -> beta*(1 - cos alpha) ~ (beta/2) alpha^2!
           WAIT: CHECK EXACT STIFFNESS NORMALIZATION OF SU(2) HEAT KERNEL!!
           On S^3 with unit radius, Laplace-Beltrami eigenvalue on chi_j is -4*j*(j+1) (check: for j=1/2,
           -d^2/da^2 (2 cos a) - 2 cot(a) d/da (2 cos a) = 2 cos a + 4 cos a = 6 cos a = 3 * (2 cos a) -> eigenvalue = 4*(1/2)*(3/2) = 3!
           Wait: on S^3, K_t(a) = sum_j (2j+1) exp(-4 j(j+1) t) chi_j(a) ~ exp(-a^2 / (4 t))!
           To match Wilson exp(-beta * a^2 / 2), we need 1/(4 t) = beta/2  <==>  t = 1 / (2 * beta)
           ==>  4 j(j+1) t = 2 * j * (j + 1) / beta!!
           CHECK! At j = 1/2: 2*(1/2)*(3/2)/beta = 3 / (2*beta)!
           Check u_{1/2}^{HK}(beta) = exp(-3 / (2*beta))! At beta = 2.40: exp(-3/4.8) = 0.5353 (vs Wilson 0.4935)!
           Check U(1) Villain: u_1^{V}(beta) = exp(-1 / (2*beta))! At beta = 1.139: exp(-1/2.278) = 0.6447 (and matched u = 0.5353 is beta_V = 0.800 > 0.64 massless!!)!
           Check Free Maxwell limit beta -> inf: BOTH U(1) Villain AND SU(2) Heat-Kernel have EXACT ZERO cosine tadpole!)
    2) Run our EXACT Oriented-Bianchi Bethe-Hoeffding 1-step & 4-step flow on:
         - U(1) Villain @ beta_V = 0.80, 1.00, 2.00, 5.00 (MUST FREEZE: Delta_s == 0.0000 at large beta_V!!)
         - SU(2) Heat-Kernel @ beta_HK = 2.40, 4.00, 8.00 (MUST STILL RUN BY PURE NON-ABELIAN W^+- AF!!)
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import eval_jacobi

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# Precompute SU(2) 2D Wigner basis
NU = 28; NP = 48
_ugl, _wugl = np.polynomial.legendre.leggauss(NU)
WU = 0.5 * _wugl
CTH = np.sqrt(0.5 * (1.0 + _ugl))
PHI_S = 2.0 * math.pi * np.arange(NP) / NP
WP = 1.0 / NP
W2 = WU[:, None] * np.full((1, NP), WP)
# Geodesic angle alpha in [0, pi] of U: cos(alpha) = CTH * cos(PHI_S)
Q0 = CTH[:, None] * np.cos(PHI_S)[None, :]
ALPHA_2D = np.arccos(np.clip(Q0, -1.0, 1.0))

TWO_J_MAX = 26
_pairs = []; _dlist = []
for tj in range(TWO_J_MAX + 1):
    for tm in range(-tj, tj + 1, 2):
        am = abs(tm)
        _pairs.append((tj, tm))
        _dlist.append((CTH ** am) * eval_jacobi((tj - am) // 2, 0.0, float(am), _ugl))
D_U = np.array(_dlist)
TWO_JS = np.array([p[0] for p in _pairs], dtype=np.int32)
TWO_MS = np.array([p[1] for p in _pairs], dtype=np.int32)
D_DIMS = (TWO_JS + 1).astype(np.float64)
E_PHI = np.exp(1j * np.outer(TWO_MS, PHI_S))


def moments_su2(q2d):
    return np.sum((WU[:, None] * ((q2d @ E_PHI.T) * WP)) * D_U.T, axis=0)

def reconstruct_su2(coef):
    return (D_U.T @ (coef[:, None] * E_PHI)).real


def step_hk_bh_u1(beta_s, beta_t, B_flux=0.0, E_flux=0.0):
    """
    EXACT Oriented-Bianchi Bethe-Hoeffding for 3D odd slice with U(1) VILLAIN (Heat-Kernel!) action:
      - Spatial plaquette Boltzmann weight: K_V(theta) = sum_{m in Z} exp(-m^2 / (2*beta_s)) * e^{i m (theta + B)}
      - Temporal link Boltzmann weight:     H_V(theta) = K_{V, beta_t}(theta - E/2) * K_{V, beta_t}(theta + E/2)!!
        (Notice! Exact Villain temporal product of 2 links separated by angle E_flux:
         sum_{n1, n2} exp(-beta_t/2 [(theta - E/2 + 2pi n1)^2 + (theta + E/2 + 2pi n2)^2])
         = exp(-beta_t * E^2 / 4) * K_{V, 2*beta_t}(theta)  +  winding terms!!
         Let's compute the EXACT 1D periodic Villain sum directly!)
    """
    N = 128
    th = 2.0 * math.pi * np.arange(N) / N
    # Exact Villain Boltzmann factor K_V(beta, ang) = sum_{n=-6}^6 exp(-0.5 * beta * (ang + 2*pi*n)^2)
    def villain_boltz(beta, ang):
        # ang in any range; sum over integer windings n in [-6, 6]
        val = np.zeros_like(ang)
        for n in range(-6, 7):
            d = ang + 2.0 * math.pi * n
            val += np.exp(-0.5 * beta * d * d)
        return val

    # Temporal weight on each odd-slice link: K_V(beta_t, th - E/2) * K_V(beta_t, th + E/2)!
    W_t = villain_boltz(beta_t, th - 0.5*E_flux) * villain_boltz(beta_t, th + 0.5*E_flux)
    log_Wt = np.log(np.maximum(W_t, 1e-300))

    K_B = villain_boltz(beta_s, th + B_flux)
    K_0 = villain_boltz(beta_s, th)
    KB_hat = np.fft.fft(K_B) / N
    K0_hat = np.fft.fft(K_0) / N

    psi_p = np.ones(N); psi_0 = np.ones(N); psi_z = np.ones(N)
    for it in range(400):
        psi_m = np.roll(psi_p[::-1], 1)
        lq_12p = log_Wt + np.log(np.maximum(psi_m, 1e-300)) + 2.0 * np.log(np.maximum(psi_0, 1e-300))
        lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= np.mean(q_12p)

        lq_120 = log_Wt + np.log(np.maximum(psi_p, 1e-300)) + np.log(np.maximum(psi_m, 1e-300)) + np.log(np.maximum(psi_0, 1e-300))
        lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= np.mean(q_120)

        lq_z = log_Wt + 3.0 * np.log(np.maximum(psi_z, 1e-300))
        lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= np.mean(q_z)

        Q12p = np.fft.fft(q_12p) / N; Q120 = np.fft.fft(q_120) / N; Qz = np.fft.fft(q_z) / N
        pp = np.maximum((np.fft.ifft(KB_hat * np.conj(Q12p ** 3)) * N).real, 1e-300); pp /= np.max(pp)
        p0 = np.maximum((np.fft.ifft(K0_hat * np.conj(Q120 * (Qz ** 2))) * N).real, 1e-300); p0 /= np.max(p0)
        pz = np.maximum((np.fft.ifft(K0_hat * np.conj((Q120 ** 2) * Qz)) * N).real, 1e-300); pz /= np.max(pz)
        diff = max(float(np.max(np.abs(np.log(pp)-np.log(psi_p)))),
                   float(np.max(np.abs(np.log(p0)-np.log(psi_0)))),
                   float(np.max(np.abs(np.log(pz)-np.log(psi_z)))))
        psi_p = np.exp(0.5*np.log(psi_p) + 0.5*np.log(pp)); psi_p /= np.max(psi_p)
        psi_0 = np.exp(0.5*np.log(psi_0) + 0.5*np.log(p0)); psi_0 /= np.max(psi_0)
        psi_z = np.exp(0.5*np.log(psi_z) + 0.5*np.log(pz)); psi_z /= np.max(psi_z)
        if diff < 1e-13: break

    psi_m = np.roll(psi_p[::-1], 1)
    lq_12p = log_Wt + np.log(psi_m) + 2.0 * np.log(psi_0); lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= np.mean(q_12p)
    lq_120 = log_Wt + np.log(psi_p) + np.log(psi_m) + np.log(psi_0); lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= np.mean(q_120)
    lq_z   = log_Wt + 3.0 * np.log(psi_z); lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= np.mean(q_z)
    Q12p = np.fft.fft(q_12p)/N; Q120 = np.fft.fft(q_120)/N; Qz = np.fft.fft(q_z)/N
    raw_p = (np.fft.ifft(KB_hat * np.conj(Q12p ** 3)) * N).real
    raw_0 = (np.fft.ifft(K0_hat * np.conj(Q120 * (Qz ** 2))) * N).real
    raw_z = (np.fft.ifft(K0_hat * np.conj((Q120 ** 2) * Qz)) * N).real
    Zp12 = float(np.mean(q_12p * raw_p)); Zp13 = float(np.mean(q_120 * raw_0))
    tp = raw_p / Zp12; tm = np.roll(tp[::-1], 1); t0 = raw_0 / Zp13; tz = raw_z / Zp13
    rho_12 = q_12p * tp; rho_z = q_z * tz
    # Use safe masking where rho > 1e-200 (since log_Ze is constant in theta!)
    m12 = rho_12 > 1e-100; mz = rho_z > 1e-100
    lze12 = float(np.mean((log_Wt + np.log(tp) + np.log(tm) + 2.0*np.log(t0) - np.log(rho_12))[m12]))
    lzez  = float(np.mean((log_Wt + 4.0*np.log(tz) - np.log(rho_z))[mz]))
    return 2.0 * lze12 + lzez + math.log(Zp12) + 2.0 * math.log(Zp13)


def step_hk_bh_su2(beta_s, beta_t, B_flux=0.0, E_flux=0.0):
    """
    EXACT Oriented-Bianchi Bethe-Hoeffding for 3D odd slice with SU(2) HEAT-KERNEL action!
      - Spatial plaquette Boltzmann weight: K_HK(U) = sum_j (2j+1) * exp(-2*j*(j+1)/beta_s) * chi_j(U)!
      - Temporal link Boltzmann weight: K_HK(U * e^{-i E/2 s3}) * K_HK(U * e^{+i E/2 s3})!
        (Evaluated EXACTLY on our 2D (theta, phi) grid by summing the exact SU(2) heat-kernel character series!)
    """
    # Spatial character coefficients a_j = exp(-2*j*(j+1)/beta_s) = exp(-tj*(tj+2)/(2*beta_s))
    aj_s = np.exp(-TWO_JS * (TWO_JS + 2.0) / (2.0 * beta_s))
    phase_B = np.exp(1j * TWO_MS * B_flux)

    # Temporal weight W_t(theta, phi) = K_HK(beta_t; U e^{-i E/2 s3}) * K_HK(beta_t; U e^{+i E/2 s3})!
    # Notice: for U = (theta, phi), U e^{+-i E/2 s3} simply shifts phi -> phi +- E/2!!
    # And K_HK(beta_t; a) = sum_{tj=0..30} (tj+1) exp(-tj(tj+2)/(2*beta_t)) * sin((tj+1) a)/sin(a)!
    def hk_su2_val(beta, c_ang):
        a = np.arccos(np.clip(c_ang, -1.0, 1.0))
        sa = np.sin(a)
        res = np.zeros_like(a)
        for tj in range(36):
            d = tj + 1
            coef = d * math.exp(-tj * (tj + 2.0) / (2.0 * beta))
            if coef < 1e-16: break
            chi = np.where(sa > 1e-8, np.sin(d * a) / np.where(sa > 1e-8, sa, 1.0),
                           d * np.where(c_ang >= 0, 1.0, (-1.0)**tj))
            res += coef * chi
        return np.maximum(res, 1e-300)

    c_p = CTH[:, None] * np.cos(PHI_S + 0.5 * E_flux)[None, :]
    c_m = CTH[:, None] * np.cos(PHI_S - 0.5 * E_flux)[None, :]
    log_Wt = np.log(hk_su2_val(beta_t, c_p)) + np.log(hk_su2_val(beta_t, c_m))

    psi_p = np.ones((NU, NP)); psi_0 = np.ones((NU, NP)); psi_z = np.ones((NU, NP))
    for it in range(300):
        psi_m = np.roll(psi_p[:, ::-1], 1, axis=1)
        lq_12p = log_Wt + np.log(np.maximum(psi_m, 1e-300)) + 2.0*np.log(np.maximum(psi_0, 1e-300))
        lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= float(np.sum(W2 * q_12p))

        lq_120 = log_Wt + np.log(np.maximum(psi_p, 1e-300)) + np.log(np.maximum(psi_m, 1e-300)) + np.log(np.maximum(psi_0, 1e-300))
        lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= float(np.sum(W2 * q_120))

        lq_z = log_Wt + 3.0*np.log(np.maximum(psi_z, 1e-300))
        lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= float(np.sum(W2 * q_z))

        mu12p = moments_su2(q_12p); mu120 = moments_su2(q_120); muz = moments_su2(q_z)
        pp = np.maximum(reconstruct_su2(D_DIMS * aj_s * phase_B * (mu12p ** 3)), 1e-300); pp /= np.max(pp)
        p0 = np.maximum(reconstruct_su2(D_DIMS * aj_s * (mu120 * (muz ** 2))), 1e-300); p0 /= np.max(p0)
        pz = np.maximum(reconstruct_su2(D_DIMS * aj_s * ((mu120 ** 2) * muz)), 1e-300); pz /= np.max(pz)
        diff = max(float(np.max(np.abs(np.log(pp)-np.log(psi_p)))),
                   float(np.max(np.abs(np.log(p0)-np.log(psi_0)))),
                   float(np.max(np.abs(np.log(pz)-np.log(psi_z)))))
        psi_p = np.exp(0.5*np.log(psi_p) + 0.5*np.log(pp)); psi_p /= np.max(psi_p)
        psi_0 = np.exp(0.5*np.log(psi_0) + 0.5*np.log(p0)); psi_0 /= np.max(psi_0)
        psi_z = np.exp(0.5*np.log(psi_z) + 0.5*np.log(pz)); psi_z /= np.max(psi_z)
        if diff < 1e-12: break

    psi_m = np.roll(psi_p[:, ::-1], 1, axis=1)
    lq_12p = log_Wt + np.log(psi_m) + 2.0*np.log(psi_0); lq_12p -= np.max(lq_12p); q_12p = np.exp(lq_12p); q_12p /= float(np.sum(W2 * q_12p))
    lq_120 = log_Wt + np.log(psi_p) + np.log(psi_m) + np.log(psi_0); lq_120 -= np.max(lq_120); q_120 = np.exp(lq_120); q_120 /= float(np.sum(W2 * q_120))
    lq_z   = log_Wt + 3.0*np.log(psi_z); lq_z -= np.max(lq_z); q_z = np.exp(lq_z); q_z /= float(np.sum(W2 * q_z))
    mu12p = moments_su2(q_12p); mu120 = moments_su2(q_120); muz = moments_su2(q_z)
    raw_p = reconstruct_su2(D_DIMS * aj_s * phase_B * (mu12p ** 3))
    raw_0 = reconstruct_su2(D_DIMS * aj_s * (mu120 * (muz ** 2)))
    raw_z = reconstruct_su2(D_DIMS * aj_s * ((mu120 ** 2) * muz))
    Zp12 = float(np.sum(W2 * q_12p * raw_p)); Zp13 = float(np.sum(W2 * q_120 * raw_0))
    tp = raw_p / Zp12; tm = np.roll(tp[:, ::-1], 1, axis=1); t0 = raw_0 / Zp13; tz = raw_z / Zp13
    rho_12 = q_12p * tp; rho_z = q_z * tz
    m12 = rho_12 > 1e-100; mz = rho_z > 1e-100
    lze12 = float(np.mean((log_Wt + np.log(tp) + np.log(tm) + 2.0*np.log(t0) - np.log(rho_12))[m12]))
    lzez  = float(np.mean((log_Wt + 4.0*np.log(tz) - np.log(rho_z))[mz]))
    return 2.0 * lze12 + lzez + math.log(Zp12) + 2.0 * math.log(Zp13)


def main():
    print("=== EXACT HEAT-KERNEL / VILLAIN ORIENTED-BIANCHI ACID TEST (ZERO COSINE TADPOLE!!) ===")
    print("  (On U(1) Villain, Delta_s MUST -> 0.000000 and geom/beta MUST -> 1.000000 — NO artificial drop!!)")
    print("  (On SU(2) Heat-Kernel, NON-ABELIAN W^+- AF MUST STILL RUN STRONGLY NEGATIVE!!)")
    eps = 0.08
    # For quadratic Villain/Heat-Kernel, S_tree(eps) = (beta/2) * eps^2 (NOT beta*(1 - cos eps)!)
    denom_s = 0.5 * eps * eps
    denom_t = 3.0 * 0.5 * eps * eps

    print("\n  [1] 4D Compact U(1) VILLAIN (beta_V^c ~ 0.64; beta_V = 0.80..5.00 is MASSLESS!):")
    print("      beta_V | b_s_new (vs 2b) | Delta_s  | b_t_new (vs .5b) | Delta_t  | geom/b  ")
    for b in [0.64, 0.80, 1.00, 1.50, 2.50, 5.00]:
        guard()
        z0 = step_hk_bh_u1(b, b, 0.0, 0.0)
        zs = step_hk_bh_u1(b, b, eps, 0.0)
        zt = step_hk_bh_u1(b, b, 0.0, eps)
        # Note: even-slice Villain stiffness is b (up to tiny winding O(e^{-2 pi^2 b}))
        bs_new = b - (zs - z0) / denom_s
        bt_new = -(zt - z0) / denom_t
        g = math.sqrt(max(0.0, bs_new * bt_new))
        print("      %6.2f | %7.4f (%5.2f) | %+8.5f | %7.4f (%5.2f)  | %+8.5f | %.6f" % (
            b, bs_new, 2*b, bs_new - 2*b, bt_new, 0.5*b, bt_new - 0.5*b, g / b))

    print("\n  [2] 4D Pure SU(2) HEAT-KERNEL (CURVED S^3, ZERO COSINE TADPOLE!):")
    print("      beta_HK | b_s_new (vs 2b) | Delta_s  | b_t_new (vs .5b) | Delta_t  | geom/b  ")
    for b in [2.00, 2.40, 3.00, 4.00, 6.00, 8.00]:
        guard()
        z0 = step_hk_bh_su2(b, b, 0.0, 0.0)
        zs = step_hk_bh_su2(b, b, eps, 0.0)
        zt = step_hk_bh_su2(b, b, 0.0, eps)
        # Wait: on SU(2) heat kernel, S_HK(a) = (beta/2) a^2 + (1/6) a^2 (Weyl denominator a/sin a!),
        # so even-slice quadratic stiffness at a=0 is beta + 1/3!
        # Let's extract exact even-slice stiffness numerically from -log(K_HK(eps)/K_HK(0)) / (0.5*eps^2)!
        def hk_stiff(beta):
            k0 = sum((tj+1)**2 * math.exp(-tj*(tj+2.0)/(2*beta)) for tj in range(36))
            ke = sum((tj+1) * (math.sin((tj+1)*eps)/math.sin(eps)) * math.exp(-tj*(tj+2.0)/(2*beta)) for tj in range(36))
            return -math.log(ke / k0) / denom_s
        b_ev = hk_stiff(b)
        bs_new = b_ev - (zs - z0) / denom_s
        bt_new = -(zt - z0) / denom_t
        g = math.sqrt(max(0.0, bs_new * bt_new))
        print("      %7.2f | %7.4f (%5.2f) | %+8.5f | %7.4f (%5.2f)  | %+8.5f | %.6f  (even=%.3f)" % (
            b, bs_new, 2*b_ev, bs_new - 2*b_ev, bt_new, 0.5*b_ev, bt_new - 0.5*b_ev, g / b_ev, b_ev))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
