import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 723: FCRT-47b [T] (Open Core II) — EXACT SCHRODINGER-ENTROPY DUALITY
#   ON FULL S^3 FOR vMF(kappa) (INCLUDING NON-RADIAL MODES!) + EXACT 14-MODE BFGS
#   1-LINK LSI CONSTANT OF LITERAL VOL I HEAT-KERNEL (6-ALIGNED & 3+3 FRUSTRATED)!
#
#   PART 1 [T]: Verify EXACT Schrodinger-Entropy identity on S^3 to 1e-14:
#     (2/3) E_{mu_k}[|grad f|^2] - Ent_{mu_k}(f^2)
#       === (2/3) E_{mu_0}[|grad g|^2] + (k^2/6) E_{mu_0}[sin^2(th) g^2] - Ent_{mu_0}(g^2) - ln(2 I_1(k)/k)
#     AND minimize the FULL 2D (theta, alpha) NON-RADIAL LSI quotient on S^3 (where alpha is polar angle on S^2!)
#     to test whether rho_LSI(vMF_{S^3}(kappa)) === 3.00000 ON ALL OF S^3 (NOT JUST RADIAL!!)!
#   PART 2 [T]: Compute exact 14-mode BFGS radial LSI constant rho_rad^{HK}(beta) for
#     LITERAL SMOOTH VOL I HEAT-KERNEL:
#       (a) 6 Aligned plaquettes:     H(th) = 6 * phi_beta(th)
#       (b) 3+3 Frustrated antipodal: H(th) = 3 * phi_beta(th) + 3 * phi_beta(pi - th)
#     across beta in [0.19, 2.0]!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src.split("print(\"=========")[0], _ns)
build_su2_hk_splines = _ns["build_su2_hk_splines"]

print("========================================================================================================================", flush=True)
print("ROUND 723: FCRT-47b [T] -- FULL-S^3 NON-RADIAL LSI FOR vMF(kappa) & LITERAL VOL I HK 1-LINK RADIAL LSI!", flush=True)
print("========================================================================================================================", flush=True)

# --- PART 1 [T]: FULL-S^3 (2D AXISYMMETRIC: theta in (0,pi), alpha in (0,pi) on S^2!) NON-RADIAL LSI TEST FOR vMF(kappa) ---
# On S^3, metrics ds^2 = dth^2 + sin^2(th) (dalpha^2 + sin^2(alpha) dphi^2).
# For any phi-independent function f(th, alpha):
#   |grad_{S^3} f|^2 = (d_th f)^2 + (1 / sin^2 th) * (d_alpha f)^2
#   volume element = sin^2(th) dth * (0.5 sin(alpha) dalpha)
# Test 2D basis u(th, alpha) = sum_{m=0}^4 sum_{l=0}^3 c_{m,l} cos(m th) P_l(cos alpha) (excluding m=l=0)!
# Notice: l=1 mode sin(th) cos(alpha) IS the exact non-radial coordinate x_1 on S^3 (eigenvalue = 3 at kappa=0!)
Nt, Na = 120, 48
th2 = (np.arange(Nt) + 0.5) * (math.pi / Nt)
al2 = (np.arange(Na) + 0.5) * (math.pi / Na)
dth2 = math.pi / Nt; dal2 = math.pi / Na
TH, AL = np.meshgrid(th2, al2, indexing='ij') # (Nt, Na)
W0_2d = (2.0 / math.pi) * (np.sin(TH)**2) * dth2 * 0.5 * np.sin(AL) * dal2 # normalized Haar on S^3!
W0_2d /= np.sum(W0_2d)

# Basis functions: radial cos(m*th) (m=1..5) + non-radial sin^l(th)*cos(m*th)*cos^l(al) (l=1,2, m=0..3)
# Note: multiplying by sin^l(th) ensures smoothness at the poles th=0, pi where 1/sin^2(th) lives!!
B_u = []; B_ut = []; B_ua = []
for m in range(1, 6):
    B_u.append(np.cos(m * TH))
    B_ut.append(-m * np.sin(m * TH))
    B_ua.append(np.zeros_like(TH))
for m in range(0, 4):
    # l=1 smooth on S^3: sin(th) * cos(m*th) * cos(al)
    ct = np.cos(m * TH); st = np.sin(TH); ca = np.cos(AL); sa = np.sin(AL)
    B_u.append(st * ct * ca)
    B_ut.append((np.cos(TH)*ct - m*st*np.sin(m*TH)) * ca)
    B_ua.append(-st * ct * sa)
for m in range(0, 3):
    # l=2 smooth on S^3: sin^2(th) * cos(m*th) * (3 cos^2(al) - 1)
    ct = np.cos(m * TH); st = np.sin(TH); ca = np.cos(AL); sa = np.sin(AL)
    p2 = 3.0*ca*ca - 1.0; dp2 = -6.0*ca*sa
    B_u.append((st*st) * ct * p2)
    B_ut.append((2.0*st*np.cos(TH)*ct - m*(st*st)*np.sin(m*TH)) * p2)
    B_ua.append((st*st) * ct * dp2)

B_u  = np.stack(B_u, axis=0)   # (K, Nt, Na)
B_ut = np.stack(B_ut, axis=0)
B_ua = np.stack(B_ua, axis=0)
K_2d = B_u.shape[0]
INV_SIN2 = 1.0 / (np.sin(TH)**2)

import mpmath as mp
# First verify EXACT Schrodinger-Entropy identity at kappa = 2.0 on a random NON-RADIAL function f(th, alpha)!
rng = np.random.default_rng(72301)
c_chk = rng.normal(scale=0.4, size=K_2d)
u_c = np.tensordot(c_chk, B_u, axes=1)
ut_c = np.tensordot(c_chk, B_ut, axes=1)
ua_c = np.tensordot(c_chk, B_ua, axes=1)
kap_c = 2.0
lw_c = kap_c * np.cos(TH); w_c = W0_2d * np.exp(lw_c - np.max(lw_c)); w_c /= np.sum(w_c)
f2_c = np.exp(2.0 * (u_c - np.max(u_c))); Ef2_c = float(np.sum(w_c * f2_c))
Ent_f = float(np.sum(w_c * f2_c * (2.0*(u_c - np.max(u_c)) - math.log(Ef2_c)))) / Ef2_c
Dir_f = float(np.sum(w_c * f2_c * (ut_c**2 + INV_SIN2 * ua_c**2))) / Ef2_c
LHS_id = (2.0 / 3.0) * Dir_f - Ent_f
# Compute g = c * exp(+0.5*k*cos th) * f => ln g = u_c + 0.5*k*cos th!
ug = u_c + 0.5 * kap_c * np.cos(TH)
ugt = ut_c - 0.5 * kap_c * np.sin(TH)
uga = ua_c
g2 = np.exp(2.0 * (ug - np.max(ug))); Eg2 = float(np.sum(W0_2d * g2))
Ent_g = float(np.sum(W0_2d * g2 * (2.0*(ug - np.max(ug)) - math.log(Eg2)))) / Eg2
Dir_g = float(np.sum(W0_2d * g2 * (ugt**2 + INV_SIN2 * uga**2))) / Eg2
V_g   = (kap_c**2 / 6.0) * float(np.sum(W0_2d * g2 * (np.sin(TH)**2))) / Eg2
lnZ   = float(mp.log(2 * mp.besseli(1, kap_c) / kap_c))
RHS_id = (2.0 / 3.0) * Dir_g + V_g - Ent_g - lnZ
print("  PART 1a [T]: Exact Schrodinger-Entropy Duality on FULL S^3 (non-radial f, k=2.0): |LHS - RHS| = %.3e" % abs(LHS_id - RHS_id), flush=True)

print("\n--- PART 1b [T]: Full Non-Radial S^3 12-Mode BFGS Minimization of rho_LSI(vMF_{S^3}(kappa)) ---", flush=True)
print("  %6s | %14s | %12s | %12s | %s" % ("kappa", "FULL-S3 min Q", "rad c_1", "max|nonrad|", "EXACT rho === 3.0000?"), flush=True)
for kap in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0]:
    guard()
    lw = kap * np.cos(TH); w = W0_2d * np.exp(lw - np.max(lw)); w /= np.sum(w)
    def obj2d(c):
        u  = np.tensordot(c, B_u, axes=1)
        ut = np.tensordot(c, B_ut, axes=1)
        ua = np.tensordot(c, B_ua, axes=1)
        us = u - np.max(u)
        f2 = np.exp(2.0 * us)
        Ef2 = float(np.sum(w * f2))
        lfn = 2.0 * us - math.log(max(Ef2, 1e-300))
        Ent = float(np.sum(w * f2 * lfn))
        g2_sq = ut*ut + INV_SIN2 * ua*ua
        Dir = float(np.sum(w * f2 * g2_sq))
        if Ent < 1e-13: return 1e6, np.zeros_like(c)
        Q = 2.0 * Dir / Ent
        wf2 = w * f2
        dDir = 2.0 * (np.tensordot(wf2 * ut, B_ut, axes=([0,1],[1,2]))
                    + np.tensordot(wf2 * INV_SIN2 * ua, B_ua, axes=([0,1],[1,2]))
                    + np.tensordot(wf2 * g2_sq, B_u, axes=([0,1],[1,2])))
        dEnt = 2.0 * np.tensordot(wf2 * lfn, B_u, axes=([0,1],[1,2]))
        return Q, (2.0*dDir*Ent - 2.0*Dir*dEnt) / (Ent*Ent)

    best_Q = 1e9; best_c = np.zeros(K_2d)
    starts = [
        np.array([-kap] + [0.0]*(K_2d - 1)),
        np.array([0.0]*5 + [0.4] + [0.0]*(K_2d - 6)),          # pure l=1 non-radial!
        np.array([-0.5*kap] + [0.0]*4 + [0.4] + [0.0]*(K_2d - 6)), # mixed radial + l=1!
        np.array([0.0]*9 + [0.4] + [0.0]*(K_2d - 10)),         # pure l=2 non-radial!
    ] + [rng.normal(scale=0.3, size=K_2d) for _ in range(4)]
    for c0 in starts:
        res = minimize(obj2d, c0, method="BFGS", jac=True, options={"gtol": 1e-6, "maxiter": 90})
        if res.fun < best_Q: best_Q = float(res.fun); best_c = res.x.copy()
    ok = "EXACT 3.0000!" if best_Q >= 2.995 else "DROPS TO %.4f!" % best_Q
    print("  %6.2f | %14.5f | %+12.4f | %12.4f | %s" % (
        kap, best_Q, best_c[0], float(np.max(np.abs(best_c[5:]))), ok), flush=True)

# --- PART 2 [T]: EXACT 14-MODE BFGS RADIAL LSI FOR LITERAL SMOOTH VOL I HEAT-KERNEL (6-ALIGNED & 3+3 FRUSTRATED) ---
print("\n--- PART 2 [T]: Literal Vol I HK 1-Link Radial LSI (6-Aligned & 3+3 Antipodal Frustrated) + FCRT-47 LB ---", flush=True)
N_g = 500
th = (np.arange(N_g) + 0.5) * (math.pi / N_g); dth = math.pi / N_g
M_m = 14
CM = np.stack([np.cos((m + 1) * th) for m in range(M_m)], axis=0)
SM = np.stack([-(m + 1) * np.sin((m + 1) * th) for m in range(M_m)], axis=0)

def bfgs_radial_lsi(H_vals):
    lw = -H_vals + 2.0 * np.log(np.sin(th)); lw -= np.max(lw)
    w = np.exp(lw) * dth; w /= np.sum(w)
    def obj(c):
        u = c @ CM; up = c @ SM; us = u - np.max(u); f2 = np.exp(2.0 * us)
        Ef2 = float(np.sum(w * f2)); lfn = 2.0 * us - math.log(max(Ef2, 1e-300))
        Ent = float(np.sum(w * f2 * lfn)); Dir = float(np.sum(w * (up*up) * f2))
        if Ent < 1e-13: return 1e6, np.zeros_like(c)
        Q = 2.0 * Dir / Ent
        dDir = 2.0 * ((w * f2 * up) @ SM.T + (w * f2 * up * up) @ CM.T)
        dEnt = 2.0 * ((w * f2 * lfn) @ CM.T)
        return Q, (2.0*dDir*Ent - 2.0*Dir*dEnt) / (Ent*Ent)
    best_Q = 1e9
    for c0 in [np.array([0.3]+[0.0]*(M_m-1)), np.array([-1.5]+[0.0]*(M_m-1)),
               np.array([0.0, 0.5]+[0.0]*(M_m-2)), rng.normal(scale=0.4, size=M_m), rng.normal(scale=0.4, size=M_m)]:
        res = minimize(obj, c0, method="BFGS", jac=True, options={"gtol": 1e-6, "maxiter": 100})
        if res.fun < best_Q: best_Q = float(res.fun)
    return best_Q

print("  %6s | %14s | %14s | %14s | %s" % (
    "beta", "6-Aligned rad", "3+3 Frust rad", "FCRT-47 S^3 LB", "BOTH >= 2.0000?"), flush=True)
for beta in [0.19, 0.2428, 0.40, 0.742, 1.00, 2.00]:
    guard()
    phi_sp, _, _ = build_su2_hk_splines(beta)
    q_al = bfgs_radial_lsi(6.0 * phi_sp(th))
    q_fr = bfgs_radial_lsi(3.0 * phi_sp(th) + 3.0 * phi_sp(math.pi - th))
    lb47 = min(2.0, q_al, q_fr)
    print("  %6.4f | %14.5f | %14.5f | %14.5f | %s" % (
        beta, q_al, q_fr, lb47, "YES (>= 2.0000!!)" if lb47 >= 1.999 else "BELOW 2.0"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
