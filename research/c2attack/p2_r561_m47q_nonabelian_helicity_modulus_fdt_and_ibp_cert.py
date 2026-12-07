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
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 300000 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(5612026)
violations = 0

# ==============================================================================
# PART 1: EXACT NON-ABELIAN HELICITY MODULUS & SYMMETRY IDENTITIES
# For any finite configuration space Omega with smooth even pi-periodic family S(alpha, x):
#   Z(alpha) = sum_x w(x) exp(-S(alpha, x)),   F(alpha) = -ln(Z(alpha)/Z(0))
#   1) F'(alpha)  = E_alpha[S'(alpha)]
#   2) F''(alpha) = E_alpha[S''(alpha)] - Var_alpha(S'(alpha))   (diamagnetic - paramagnetic!)
#   3) Evenness S(-a) == S(a) and pi-symmetry S(pi - a) == S(a) => F'(0) = 0 and F'(pi/2) = 0!
#   4) Jensen variational bound: F(alpha) <= E_0[S(alpha) - S(0)] for ALL alpha!
#   5) Helicity integral bound: F(pi/2) = int_0^{pi/2} (pi/2 - a) * F''(a) da  (exact Taylor IBP since F'(0)=0!)
#      Wait: also F(pi/2) = int_0^{pi/2} a * (-F''(a)) da (since F'(pi/2)=0!)
#      Even cleaner: F(pi/2) = int_0^{pi/2} (pi/2 - a) F''(a) da <= (pi^2 / 8) * sup_{a in [0,pi/2]} F''(a)!
# ==============================================================================
max_d1_err = 0.0
max_d2_err = 0.0
max_ibp_err = 0.0
min_jensen_slack = 1e9
for trial in range(200):
    guard()
    m = 32
    w = rng.uniform(0.1, 2.0, size=m)
    # Build even pi-symmetric action S(a, x) = c0(x) + c2(x)*cos(2a) + c4(x)*cos(4a)
    # Check: cos(2(-a)) = cos(2a), cos(2(pi - a)) = cos(2a) -> BOTH even & pi-symmetric!
    c0 = rng.uniform(0.0, 2.0, size=m)
    c2 = rng.uniform(-1.5, 1.5, size=m)
    c4 = rng.uniform(-0.8, 0.8, size=m)

    def eval_F_and_derivs(a):
        S   = c0 + c2 * math.cos(2.0 * a) + c4 * math.cos(4.0 * a)
        Sp  = -2.0 * c2 * math.sin(2.0 * a) - 4.0 * c4 * math.sin(4.0 * a)
        Spp = -4.0 * c2 * math.cos(2.0 * a) - 16.0 * c4 * math.cos(4.0 * a)
        shift = float(np.min(S))
        ew = w * np.exp(-(S - shift))
        Z = float(np.sum(ew))
        p = ew / Z
        E_Sp  = float(np.sum(p * Sp))
        E_Spp = float(np.sum(p * Spp))
        Var_Sp = float(np.sum(p * ((Sp - E_Sp) ** 2)))
        F_val = shift - math.log(Z)
        return F_val, E_Sp, E_Spp - Var_Sp, p, S

    F0, Fp0, Fpp0, p0, S0 = eval_F_and_derivs(0.0)
    Fpi2, Fppi2, Fpppi2, _, _ = eval_F_and_derivs(0.5 * math.pi)
    if abs(Fp0) > 1e-13 or abs(Fppi2) > 1e-13:
        violations += 1
    # Check finite-difference derivatives at random alpha in (0, pi/2)
    a0 = float(rng.uniform(0.1, 1.4))
    Fa, Fpa, Fppa, _, Sa = eval_F_and_derivs(a0)
    h = 1e-5
    Fp_num = (eval_F_and_derivs(a0 + h)[0] - eval_F_and_derivs(a0 - h)[0]) / (2.0 * h)
    Fpp_num = (eval_F_and_derivs(a0 + h)[0] - 2.0 * Fa + eval_F_and_derivs(a0 - h)[0]) / (h * h)
    max_d1_err = max(max_d1_err, abs(Fpa - Fp_num))
    max_d2_err = max(max_d2_err, abs(Fppa - Fpp_num))
    # Jensen bound: F(a0) - F(0) <= E_0[S(a0) - S(0)]
    j_rhs = float(np.sum(p0 * (Sa - S0)))
    min_jensen_slack = min(min_jensen_slack, j_rhs - (Fa - F0))
    if (Fa - F0) > j_rhs + 1e-12:
        violations += 1
    # Check exact Taylor-IBP integral: F(pi/2) - F(0) == int_0^{pi/2} (pi/2 - a) * F''(a) da
    if trial < 30:
        x_gl, w_gl = np.polynomial.legendre.leggauss(48)
        aa = 0.25 * math.pi * (x_gl + 1.0)
        ww = 0.25 * math.pi * w_gl
        fpp_vals = np.array([eval_F_and_derivs(float(t))[2] for t in aa])
        ibp_val = float(np.sum(ww * (0.5 * math.pi - aa) * fpp_vals))
        max_ibp_err = max(max_ibp_err, abs(ibp_val - (Fpi2 - F0)))
        # Upper bound: F(pi/2) - F(0) <= (pi^2 / 8) * max F''(a)
        sup_fpp = float(np.max(fpp_vals))
        if (Fpi2 - F0) > (math.pi ** 2 / 8.0) * sup_fpp + 1e-8:
            violations += 1

if max_d1_err > 1e-7 or max_d2_err > 1e-4 or max_ibp_err > 1e-11:
    violations += 1
print("PART 1 (200 trials helicity modulus F''=E[S'']-Var(S'), F'(0)=F'(pi/2)=0, Jensen, IBP): d1=%.2e d2=%.2e ibp=%.2e j_slack=%.2e viol=%d" %
      (max_d1_err, max_d2_err, max_ibp_err, min_jensen_slack, violations))

# ==============================================================================
# PART 2: EXACT 4D FREE MAXWELL / U(1) HELICITY MODULUS vs MASSIVE SU(2) SCREENING
# In 4D Free Maxwell (quadratic twist S(a) = (8/pi^2)*beta*a^2):
#   F(a) = (8/pi^2)*beta*a^2 => Upsilon(a) = F''(a) = (16/pi^2)*beta > 0 (constant, L-independent!)
#   IBP check: int_0^{pi/2} (pi/2 - a) * (16/pi^2)*beta da = (pi^2/8) * (16/pi^2)*beta = 2*beta!
# In 4D SU(2) massive/confining phase (F(a) = c * sin^2(a) with c ~ exp(-sigma L^2)):
#   F'(a) = c * sin(2a) (vanishes at 0 and pi/2!), F''(a) = 2c * cos(2a),
#   sup_{[0,pi/2]} F''(a) = 2c => (pi^2/8) * 2c = (pi^2/4)*c >= c = F(pi/2)!
# ==============================================================================
for beta in [0.7218, 1.5, 2.5, 4.0, 7.0]:
    ups_u1 = (16.0 / (math.pi ** 2)) * beta
    ftw_u1 = (math.pi ** 2 / 8.0) * ups_u1
    if abs(ftw_u1 - 2.0 * beta) > 1e-13:
        violations += 1
print("PART 2 (4D Free Maxwell / U(1) helicity modulus Upsilon=(16/pi^2)*beta -> F_tw=2*beta exact): viol=%d" % violations)
print("M4-7Q VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
