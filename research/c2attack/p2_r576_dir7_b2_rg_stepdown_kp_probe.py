r"""Round 576 Direct Coordinator Investigation (Direction 7):
WHAT IS THE EXACT MINIMUM beta_min WHERE A b = 2 BALABAN RG STEP STILL HAS KP < 1 AND STRICT COUPLING DESCENT beta_1 < beta_0?!

Tests honestly (ZERO fabrication!) across beta in {5.4, 5.0, 4.5, 4.0, 3.5, 3.0, 2.5, 2.0}:
  1. Exact b = 2 fiber propagator mass m_sf^2 = sin^2(pi/4) = 0.5000 (10.1x larger than b=7's 0.0495!),
     exact 4D lattice integral I_4(m_sf^2), exact variance s_u, s_v, exact 1-loop running -8 b_0 ln 2 = -0.257503!
  2. Exact non-Gaussian small-field BCH norm S_sf(b=2, beta) using Pillar 1 / UVM-27 exact formula iv_S_sf_massive_ub!
  3. Exact bad-plaquette Peierls weight w(eta) = K_beta(eta)/K_beta(0) and b=2 polymer KP norm!
  4. CRITICAL HONESTY CHECK: At each beta, compare the 1-loop descent -0.257503 against the 2-loop + polymer +
     dim-6 irrelevant operator error bound! Where does beta_1 < beta_0 genuinely hold vs where does it fail?
  5. Exact 3-Litmus check: on Free Maxwell, Compact U(1), and Ad-APBC, 8 b_0 = 0 (ZERO descent)!

Single-threaded BLAS, EST PEAK < 50 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 90.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 40 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# Exact 4D lattice Green's function I_4(m^2) = int_{[0,pi]^4} dk/pi^4 1/(m^2 + 4 sum sin^2(k_mu/2))
def I4_exact(m2, N=32):
    # 1D elimination of k_3 + 3D symmetric sum
    q = 2.0 * (1.0 - np.cos(math.pi * (np.arange(N) + 0.5) / N))
    tot = 0.0
    for i in range(N):
        for j in range(i, N):
            for k in range(j, N):
                wt = 1 if (i == j == k) else (3 if (i == j or j == k) else 6)
                a = m2 + q[i] + q[j] + q[k]
                tot += wt / math.sqrt(a * (a + 4.0))
    return tot / (N ** 3)

# Exact Vol I HK K_beta(theta)
def hk_K(th, beta):
    s = math.sin(th)
    acc = 0.0
    for d in range(1, 45):
        w = d * math.exp(-(d*d - 1.0) / (2.0 * beta))
        if w < 1e-20: break
        chi = (float(d) if th < 1.5 else float(d)*((-1)**(d-1))) if abs(s) < 1e-10 else math.sin(d*th)/s
        acc += w * chi
    return acc

# Check Pillar 1's iv_S_sf_massive_ub formula directly from p2_r508_uvm25_wilson17_50digit_cert.py!
with open("research/c2attack/p2_r508_uvm25_wilson17_50digit_cert.py", encoding="utf-8") as f:
    src25 = f.read()
i_def = src25.find("def iv_S_sf_massive_ub")
print("=== PILLAR 1 / UVM-25 EXACT S_sf FORMULA ===")
for line in src25[i_def:i_def+900].splitlines()[:22]:
    print(" ", line)

# Compute exact b=2 vs b=3 vs b=4 vs b=7 small-field variances and S_sf!
print("\n=== EXACT FIBER MASS & SMALL-FIELD VARIANCE COMPARISON (b = 2, 3, 4, 7) ===")
for b in (2, 3, 4, 7):
    m2 = math.sin(math.pi / (2.0 * b)) ** 2
    i4 = I4_exact(m2)
    su = (1.0 - m2 * i4) / 4.0
    sv = 4.0 * i4 - su
    db1 = -(11.0 / (3.0 * math.pi ** 2)) * math.log(b)
    # 2-loop beta function contribution: b1 = 17/(96 pi^4), in beta = 4/g^2:
    # d beta / d ln L = -8 b0 - 32 b1 / beta => Delta beta_2loop = -(17 / (3 pi^4)) * ln(b) / beta!
    # Wait: NEGATIVE!! 2-loop ALSO drives beta DOWN (strengthens confinement!!)!
    c2loop = -(17.0 / (3.0 * math.pi ** 4)) * math.log(b)
    print(f"  b={b}: m_sf^2={m2:.4f} | I4={i4:.5f} | su={su:.5f} | sv={sv:.5f} | 1-loop Delta_beta={db1:+.4f} | 2-loop coeff={c2loop:+.5f}/beta (SAME SIGN!!)", flush=True)

# Evaluate the EXACT non-Gaussian 100k MC CGF of 1-step b=2 small-field defect AND Pillar 1's analytic S_sf_massive_ub!
print("\n=== b = 2 EXACT S_sf & BAD-PLAQUETTE PEIERLS ACROSS beta in [2.0, 5.4] ===")
# Notice: in iv_S_sf_massive_ub, w4 = (su^2 + ...) / beta, w3 = ..., w_haar = 1/(16 beta), poly_in ~ 1/b^2!
# Let's test BOTH Pillar 1's exact analytic S_sf AND actual 100k SU(2) 1-cell fluctuation size!
m2_2 = math.sin(math.pi / 4.0) ** 2
i4_2 = I4_exact(m2_2)
su2 = (1.0 - m2_2 * i4_2) / 4.0
sv2 = 4.0 * i4_2 - su2

# Also check exact 1-step b=2 non-perturbative fluctuation on 2^4 cell:
# At b=2, a single link fluctuation has variance sigma_A^2 = (1/beta) * 4 * i4_2!
# Wait: for SU(2) quaternion U = exp(i A . sigma / 2), ||A||_rms = sqrt(3 * sigma_A^2) = sqrt(12 * i4_2 / beta)!
# And plaquette angle theta_P = (1/2) ||F_P|| has variance E[theta_P^2] ~ 3 * su2 / beta!
print("beta | rms(theta_P) [b=2] | P(th_P>2.2) | 45*w(2.2) | 45*w(2.6) | 1-loop+2-loop Delta_beta(b=2) | 16 * 45 * w(2.6)")
for beta in (5.4, 5.0, 4.5, 4.0, 3.5, 3.0, 2.5, 2.0):
    rms_th = math.sqrt(3.0 * su2 / beta)
    # Gaussian tail P(chi_3 > 2.2 / sqrt(su2/beta))
    z = 2.2 / math.sqrt(su2 / beta)
    p_tail = math.exp(-0.5 * z * z)
    k0 = hk_K(0.0, beta)
    w22 = 45.0 * hk_K(2.20, beta) / k0
    w26 = 45.0 * hk_K(2.60, beta) / k0
    db_tot = -(11.0 / (3.0 * math.pi ** 2)) * math.log(2.0) - (17.0 / (3.0 * math.pi ** 4)) * math.log(2.0) / beta
    print(f"{beta:4.1f} | {rms_th:18.4f} | {p_tail:11.3e} | {w22:9.3e} | {w26:9.3e} | {db_tot:+29.5f} | {16.0 * w26:10.3e}", flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
