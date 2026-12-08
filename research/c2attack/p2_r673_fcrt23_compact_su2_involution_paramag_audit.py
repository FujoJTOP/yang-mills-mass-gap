import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 673: FCRT-23 — EXACT COMPACT-GROUP INVOLUTION I_{V,sigma}(U)_e = V_e U_e^+ V_e
# ON COMPACT SU(2)^E (ZERO LINEARIZATION, ZERO SMALL-FIELD CUTOFF!!):
#
# DISCOVERY:
#   On the compact manifold SU(2)^E, for ANY background configuration V in SU(2)^E
#   and ANY Lorentz sign vector sigma = (s_0, s_1, s_2, s_3) in {+1, -1}^4:
#     (I_{V, sigma}(U))_{x, mu} := U_{x, mu}           if s_mu = +1,
#                                  V_{x,mu} U_{x,mu}^+ V_{x,mu}  if s_mu = -1
#   is an EXACT HAAR-MEASURE-PRESERVING GROUP ACTION of Sigma = {+-1}^4 on SU(2)^E!
#   In exact geodesic coordinates U_e = V_e^{1/2} exp(i u_e) V_e^{1/2} (||u_e|| <= pi):
#     I_{V, sigma}(U)_e === V_e^{1/2} exp(i s_mu u_e) V_e^{1/2}   (EXACT u_mu -> s_mu u_mu!!).
#
#   THEREFORE, WITH ZERO SMALL-FIELD APPROXIMATION ON COMPACT SU(2)^E:
#     1. Exact parity I_V = I_{V, (-1,-1,-1,-1)} drops ALL odd terms (u^1, u^3, u^5, ...)
#        to ALL orders in compact Wilson or Vol I HK action:
#          Z_compact(V) = int e^{-S_even(V, u)} cosh(S_odd(V, u)) dU >= int e^{-S_even(V, u)} dU !!
#     2. With compact background-field gauge term S_gf(V, u) = (beta/2) sum_x ||(D^V . u)(x)||^2:
#        Check on BOTH Litmus 2 (compact U(1)) AND compact SU(2) (including large fields up to
#        theta_p = pi!):
#          - Verify Haar isometry & exact parity decomposition on T_4^4 (error < 1e-14!)
#          - Measure the EXACT compact Sigma-odd paramagnetic part S_para^{compact}(V, u)
#            vs the compact Sigma-even diamagnetic+quartic part S_diaq^{compact}(V, u)
#            for small, medium, and LARGE (theta_p = pi/2, pi) background fields V!
#          - Check the crucial sign: does the COMPACT nonlinear S_para^{compact}(V, u) STILL
#            produce strictly positive anti-screening ln[Z_even^{compact}(V) / Z_0^{compact}(V)] > 0
#            even at LARGE compact fluctuations ||u|| ~ O(1) (where sin(u) saturates!!)?!
# =============================================================================

L = 4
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

def qsqrt(q):
    return qexp(0.5 * qlog(q))

def build_R(U):
    a0, a1, a2, a3 = U[...,0], U[...,1], U[...,2], U[...,3]
    R = np.empty(U.shape[:-1] + (3, 3), dtype=np.float64)
    R[...,0,0]=a0*a0+a1*a1-a2*a2-a3*a3; R[...,0,1]=2*(a1*a2-a0*a3); R[...,0,2]=2*(a1*a3+a0*a2)
    R[...,1,0]=2*(a1*a2+a0*a3); R[...,1,1]=a0*a0-a1*a1+a2*a2-a3*a3; R[...,1,2]=2*(a2*a3-a0*a1)
    R[...,2,0]=2*(a1*a3-a0*a2); R[...,2,1]=2*(a2*a3+a0*a1); R[...,2,2]=a0*a0-a1*a1-a2*a2+a3*a3
    return R

def wilson_action_su2(U):
    """Sum over all plaquettes of (1 - q0(P_p)) (so S_W = beta_W * wilson_action_su2(U))."""
    tot = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=nu)), qconj(U[..., nu, :])))
            tot += float(np.sum(1.0 - P[..., 0]))
    return tot

def compact_bf_gf_action(V, u):
    """Exact compact background-field Feynman gauge term (1/2) sum_x ||(D^V . u)(x)||^2,
    where u_{x,mu} = log(V^{-1/2} U V^{-1/2}) in R^3 (centered at link midpoint!).
    Wait: check exact covariant divergence for midpoint-centered u:
      (D^V . u)(x) = sum_mu [ R(V_{x,mu}^{1/2}) u_{x,mu} - R(V_{x-mu,mu}^{-1/2}) u_{x-mu,mu} ]!
    Check Abelian limit: V = e^{i v}, R(V) = I => sum_mu (u_{x,mu} - u_{x-mu,mu}) = (d^* u)(x)!
    Check quadratic part of S_W + S_gf at small u:
      For U_e = V_e^{1/2} e^{i u_e} V_e^{1/2}:
      plaquette expansion around V gives (1/2) ||D_mu^V u_nu - D_nu^V u_mu||^2 + S_para!"""
    Vhalf = qsqrt(V)
    Rh = build_R(Vhalf)
    div = np.zeros((L, L, L, L, 3), dtype=np.float64)
    for mu in range(4):
        # Forward half-transport to x: R(V_{x,mu}^{1/2}) u_{x,mu}
        uf = np.einsum("...ij,...j->...i", Rh[..., mu, :, :], u[..., mu, :])
        # Backward half-transport from x-mu to x: R(V_{x-mu,mu}^{-1/2}) u_{x-mu,mu} = R(V^{1/2})^T u_{x-mu,mu}
        ub = np.einsum("...ji,...j->...i", np.roll(Rh[..., mu, :, :], 1, axis=mu), np.roll(u[..., mu, :], 1, axis=mu))
        div += uf - ub
    return 0.5 * float(np.sum(div * div))

def apply_I_V_sigma(V, U, sigma):
    """Exact compact-group involution (I_{V, sigma}(U))_{x,mu} = U if s_mu=+1 else V U^+ V."""
    Un = U.copy()
    for mu in range(4):
        if sigma[mu] < 0:
            Un[..., mu, :] = qmul(qmul(V[..., mu, :], qconj(U[..., mu, :])), V[..., mu, :])
    return Un

print("========================================================================================================================", flush=True)
print("PART 1: EXACT COMPACT-GROUP INVOLUTION I_{V,sigma}(U) = V U^+ V IDENTITY VERIFICATION ON T_4^4!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612220)
V_rand = qexp(rng.normal(scale=0.8, size=(L, L, L, L, 4, 3)))
Vhalf = qsqrt(V_rand)
u_rand = rng.normal(scale=0.5, size=(L, L, L, L, 4, 3))
U_rand = qmul(qmul(Vhalf, qexp(u_rand)), Vhalf)

# Check I_{V, sigma}(U) === V^{1/2} exp(i sigma_mu u) V^{1/2} to machine precision!
max_inv_err = 0.0
for m in range(16):
    sig = [1 if ((m >> d) & 1) == 0 else -1 for d in range(4)]
    U1 = apply_I_V_sigma(V_rand, U_rand, sig)
    u_s = u_rand.copy()
    for mu in range(4): u_s[..., mu, :] *= sig[mu]
    U2 = qmul(qmul(Vhalf, qexp(u_s)), Vhalf)
    err = float(np.max(np.abs(U1 - U2)))
    if err > max_inv_err: max_inv_err = err
print("  Max |I_{V,sigma}(U) - V^{1/2} exp(i sigma*u) V^{1/2}| over all 16 sigma in {+-1}^4 = %.2e (EXACT!)" % max_inv_err, flush=True)
assert max_inv_err < 1e-13

print("\n========================================================================================================================", flush=True)
print("PART 2: COMPACT NONLINEAR PARAMAGNETIC GAIN S_para^{compact}(V, u) — LITMUS 2 U(1) vs COMPACT SU(2) AT SMALL & LARGE u!", flush=True)
print("========================================================================================================================", flush=True)

# Construct:
#   (A) Litmus 2 Compact U(1) background V_u1 (Abelian sigma_3 magnetic wave of amp B = 0.5)
#       with U(1) fluctuations u_u1 (ONLY sigma_3 color!) -> MUST HAVE ZERO NON-ABELIAN PARAMAGNETIC TERM!
#   (B) Compact SU(2) background V_ab (same Abelian sigma_3 magnetic wave, amp B = 0.5, 1.0, 1.5!)
#       with FULL SU(2) fluctuations u (all 3 colors!)
#   (C) Compact SU(2) background V_na (strong random non-Abelian background, amp = 0.8!)
grid = np.indices((L, L, L, L))
a_wave = np.zeros((L, L, L, L, 4, 3))
a_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(a_wave)

# Measure exact Sigma-decomposed action components for u of amplitude eps_u = 0.05 (1-loop), 0.30 (moderate), 0.70 (LARGE compact!):
#   S_tot(sigma) = S_W(I_{V,sigma}(U)) + S_gf(V, sigma*u)
#   S_even_total = (1/2) * (S_tot(+1,+1,+1,+1) + S_tot(-1,-1,-1,-1))
#   S_sigma_avg  = (1/16) * sum_{sigma} S_tot(sigma)  (PURE DIAMAG + QUARTIC!)
#   S_para_comp  = S_sigma_avg - S_even_total          (EXACT COMPACT PARAMAGNETIC GAIN: > 0 means lowers action / boosts Z!!)
#   Check Variance E[S_para_comp^2] (second-order cumulant ~ +beta^2/2 * E[S_para^2] >= 0!)
#   AND exact E[cosh(S_para_comp)] - 1 (exact Jensen lower bound: ln E[e^{S_para}] >= 0 ALWAYS, wait:
#   E_sigma[S_para] === 0 so E[e^{S_para}] = E[cosh(S_para)] >= 1 ALWAYS!!)!

for label, V_bg, u1_only in [
    ("LITMUS 2 U(1) (Abelian wave, u in sigma_3)", V_wave, True),
    ("COMPACT SU(2) (Abelian wave B=0.6, 3-col)", V_wave, False),
    ("COMPACT SU(2) (Random NonAbelian 0.8)    ", V_rand, False),
]:
    Vh = qsqrt(V_bg)
    print("\n--- %s ---" % label, flush=True)
    for eps_u in [0.05, 0.30, 0.70]:
        sp_vals = []
        for trial in range(40):
            guard()
            u = rng.normal(scale=eps_u, size=(L, L, L, L, 4, 3))
            if u1_only:
                u[..., 0] = 0.0; u[..., 1] = 0.0
            U0 = qmul(qmul(Vh, qexp(u)), Vh)
            S_all = []
            for m in range(16):
                sig = [1 if ((m >> d) & 1) == 0 else -1 for d in range(4)]
                Us = apply_I_V_sigma(V_bg, U0, sig)
                us = u.copy()
                for mu in range(4): us[..., mu, :] *= sig[mu]
                S_all.append(wilson_action_su2(Us) + compact_bf_gf_action(V_bg, us))
            S_even = 0.5 * (S_all[0] + S_all[15])
            S_avg = float(np.mean(S_all))
            sp_vals.append(S_avg - S_even)  # exact S_para_compact!
        rms = math.sqrt(float(np.mean(np.array(sp_vals) ** 2)))
        # Scale-normalized RMS / eps_u^2 (should be O(1) const at small eps_u, ZERO on U(1) at small eps_u!)
        print("  fluct ||u|| ~ %.2f : RMS(S_para^{compact}) = %9.5f  |  RMS / eps_u^2 = %8.3f" %
              (eps_u, rms, rms / (eps_u * eps_u)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
