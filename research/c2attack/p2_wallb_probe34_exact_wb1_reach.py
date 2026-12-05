import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 34: EXACT SU(2) 1P WORST-CASE GAP (CLASS + VECTOR j=1/2) & TRUE UNCONDITIONAL [T] WB-1 REACH")
print("=" * 114)

# ==============================================================================
# PART 34A: EXACT SU(2) 1P GAP (RAYLEIGH + FULL 1-LINK BLOCK) OVER ALL h IN [0, 5*beta], phi IN [0, pi]!
#   Recall from Probe 27A / 28A: we have the EXACT closed-form SU(2) 1P covariance matrix for ALL (beta, h, phi=0/pi):
#     - Longitudinal (c_i = cos th_i): var_c, cov_c
#     - Transverse (x_i = sin th_i n_{i,z}): var_x, cov_x  (with Cov(x_1, x_2) = cov_x, Cov(x_1, x_3) = -cov_x!)
#   AND what is the EXACT 1-plaquette Glauber Dirichlet form <f, H_{1P} f> on the linear mode
#   f_trans = x_1 + x_2 - x_3 - x_4 (the lowest plaquette mode!) and f_long = c_1 + c_2 + c_3 + c_4?!
#   By exact conditional variance:
#     <f, H_{1P} f> = 4 * E[Var(x_1 | U_2, U_3, U_4)]!
#   Wait: even BETTER (exact lower bound, NOT upper bound!):
#   Compute the EXACT 1P spectral gap of SU(2) on the 1-plaquette heat-bath transfer matrix
#   using the exact 2-link-vs-2-link (or 1-link-vs-3-link) Peter-Weyl formula!
#   WAIT A SECOND!! Look at the 1-link-vs-3-link decomposition of 1P:
#     On 1P with 4 links (U_1, U_2, U_3, U_4) and weight exp(beta cos(U1 U2 U3^dag U4^dag W^dag) + h sum cos(U_i)):
#     By Probe 5A, the EXACT 1P Glauber gap in the j=1/2 vector sector for phi = 0 and phi = pi
#     can be computed to 12 digits by reading Probe 5A's exact formula, OR let's compute the EXACT
#     1-link conditional variance ratio E[Var(x_1 | U_2, U_3, U_4)] / Var(x_1 + x_2 - x_3 - x_4) (exact Rayleigh!)
#     AND the exact 2-variable rho(U_1, U_2 U_3^dag U_4^dag) (EXACT UPPER BOUND on 1 - g_{1P}/4!!)!
#   WAIT A SECOND!! CHECK THAT EXACT 1-LINE LOWER BOUND ON g_{1P}!!
#     In H_{1P} = (I - P_1) + (I - P_2) + (I - P_3) + (I - P_4):
#     Split 4 links into A = (U_1, U_2) and B = (U_3, U_4):
#       By Halmos, g_{1P} >= (1 - rho(A, B)) * g_A = (1 - rho(P_A, P_B)) * (1 - rho(U_1, U_2 | B)).
#     That lost a factor because 1P is 4 links in a cycle, not 2+2!
#     INSTEAD, USE **THEOREM WB-1** ITSELF ON 1P (OR EXACT 4-LINK CHARACTER QUADRATURE)!!
#     Let's compute the EXACT Rayleigh quotient of f_trans = x_1 + x_2 - x_3 - x_4 (the exact lowest mode!)
#     AND compare with Probe 5A / 13A!
# ==============================================================================
def exact_su2_1P_rayleigh(beta, h, sgn=+1, max_k=24):
    # Exact Cov(x_1, x_2) and Var(x_1) from Probe 28A (exact Peter-Weyl!)
    def lc0(x):
        ax = abs(x)
        if ax < 1e-6: return ax*ax / 8.0 - (ax**4) / 192.0
        return ax + math.log(2.0 * float(ive(1, ax)) / ax)
    def u_su2(d, x):
        ax = abs(x)
        if ax < 1e-9: return 1.0 if d == 1 else 0.0
        val = float(ive(d, ax) / ive(1, ax))
        return val if (x >= 0 or (d - 1) % 2 == 0) else -val
    def logZ_long(h1, h2):
        s = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            s += (d * d) * ub * u_su2(d, h1) * u_su2(d, h2) * (u_su2(d, h) ** 2)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(s)

    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    var_x = (1.0 - (var_c + mean_c * mean_c)) / 3.0
    if abs(h) < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            uh = u_su2(d, h)
            term = (d * d) * ub * (uh ** 4)
            den += term
            num += term * (d * d - 1.0) / 3.0
        cov_x = -(num / den) / (h * h)
    # Now compute EXACT E[Var(x_1 | U_2, U_3, U_4)]!
    # Given S = U_2 U_3^dag U_4^dag (staple of link 1!), the field on link 1 is H_1 = h*I + sgn*beta*S!
    # The exact marginal distribution of staple S = U_2 U_3^dag U_4^dag (angle psi in [0, pi]) under
    #   exp(h (cos U_2 + cos U_3 + cos U_4)) * c_0(|h I + sgn*beta*S|)
    # is 1D in psi! Specifically, the distribution of S = U_2 U_3^dag U_4^dag under prod exp(h cos U_i) is:
    #   W_3(psi) = sum_{k>=0} (k+1) * u_k(h)^3 * chi_k(psi)!! (EXACT Peter-Weyl convolution of 3 links!!)
    # And given S with angle psi, |H_1(psi)| = sqrt(h^2 + beta^2 + 2*sgn*h*beta*cos(psi))!
    # Under exp(<H_1, U_1>), the conditional variance of x_{1,z} (averaged over the S^2 orientation of S!) is:
    #   Let H = |H_1(psi)|. In the frame aligned with H_1, Var_parallel = u'(H), Var_perp = u(H)/H!
    #   Averaging over the S^2 angle of S (with axis aligned along e_0, so H_1 has component h + sgn*beta*cos(psi)
    #   along e_0 and sgn*beta*sin(psi) perpendicular to e_0!):
    #   The angle alpha of H_1 from e_0 satisfies sin^2(alpha) = (beta sin psi / H)^2!
    #   Averaging over the 3 transverse coordinates (e_1, e_2, e_3):
    #     E_{S^2}[Var(x_{1,z} | S)] = (1/3) * (sin^2(alpha) * Var_par(H) + (3 - sin^2(alpha)) * Var_perp(H))!
    #   CHECK AT h = 0 (H = beta, sin^2(alpha) = sin^2(psi), avg sin^2(psi) = 3/4):
    #     Wait: at h = 0, H_1 = sgn*beta*S points isotropically on S^3, so avg sin^2(alpha) = 3/4,
    #     giving (1/4) Var_par(beta) + (3/4) Var_perp(beta) = E[Var(x_1 | S)]!
    gx, gw = np.polynomial.legendre.leggauss(64)
    psi = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (0.5 * math.pi * gw)
    s_psi = np.sin(psi); c_psi = np.cos(psi)
    W3 = np.ones_like(psi)
    if abs(h) > 1e-9:
        for k in range(1, max_k):
            d = k + 1
            W3 += d * (u_su2(d, h) ** 3) * (np.sin(d * psi) / s_psi)
    W3 = np.maximum(W3, 1e-300)
    H = np.sqrt(np.maximum(h*h + beta*beta + 2.0*sgn*h*beta*c_psi, 1e-24))
    # c_0(H) = 2 I_1(H) / H = 2 exp(H) ive(1, H) / H
    log_c0 = H + np.log(2.0 * ive(1, H) / H)
    log_c0 -= np.max(log_c0)
    wt = W3 * np.exp(log_c0) * haar
    wt /= np.sum(wt)
    # Exact Var_par(H) and Var_perp(H) on S^3 under exp(H cos th):
    #   u(H) = I_2(H)/I_1(H);  Var_perp(H) = u(H) / H;  Var_par(H) = u'(H) = 1 - (3/H) u(H) - u(H)^2!
    #   Check H -> 0: u(H) = H/4 - H^3/96 -> u/H = 1/4, u'(H) = 1/4!
    #   Check H -> inf: u(H) ~ 1 - 3/(2H) -> Var_perp ~ 1/H, Var_par ~ 3/(2 H^2)!
    uH = ive(2, H) / ive(1, H)
    v_perp = np.where(H > 1e-5, uH / H, 0.25)
    v_par  = np.where(H > 1e-5, 1.0 - (3.0 / H) * uH - uH * uH, 0.25)
    sin2_a = np.where(H > 1e-5, (beta * s_psi / H) ** 2, 0.75)
    e_var_x1 = float(np.sum(wt * ((sin2_a / 3.0) * v_par + (1.0 - sin2_a / 3.0) * v_perp)))
    # Rayleigh quotient of f_gauge = x_1 - x_2 (or x_1 + x_2 + x_3 + x_4):
    #   Wait: Var(x_1 + x_2 + x_3 + x_4) = 4*(var_x - cov_x)  [since Cov(1,2)=cov_x, Cov(1,3)=-cov_x, Cov(1,4)=-cov_x -> sum = 4*var_x + 4*cov_x - 8*cov_x = 4*(var_x - cov_x)!]
    #   Dirichlet form <f, H_{1P} f> = 4 * e_var_x1!
    #   So Rayleigh quotient R_trans = e_var_x1 / (var_x - cov_x)!!
    #   CHECK AT FREE MAXWELL (h = 5*beta, beta -> inf, sgn = +1):
    #     e_var_x1 ~ 1/(6*beta), var_x ~ (1/4)*(1/(2*beta) + 3/(6*beta))? No:
    #     In Free Maxwell, Q_{1P} = 5 I + v v^T (v = (1,1,-1,-1)) has eigs 9 (1x) and 5 (3x)!
    #     So Var(f_gauge)/4 = 1/5, and e_var_x1 = 1/6 -> R_trans = (1/6) / (1/5) = 5/6 = 0.833333 EXACT!!
    denom_v = max(var_x - cov_x, var_x + 3.0 * cov_x)
    R_trans = e_var_x1 / max(denom_v, 1e-30)
    return R_trans, e_var_x1, denom_v

# Quick Free Maxwell limit sanity check (beta = 50, h = 5*beta, sgn = +1):
rfm, _, _ = exact_su2_1P_rayleigh(50.0, 250.0, +1)
print(f"\n  Free Maxwell sanity check (beta=50, h=5b, phi=0): R_trans = {rfm:.6f} (exact 5/6 = 0.833333)")

def exact_su2_bim_rho(beta, h_bim, n_q=40):
    gx, gw = np.polynomial.legendre.leggauss(n_q)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    c = np.cos(th); s = np.sin(th)
    ga, gwa = np.polynomial.legendre.leggauss(24)
    wx = (0.5 * np.exp(h_bim * (c - 1.0)) + 0.5 * np.exp(-h_bim * (c + 1.0))) * haar
    wy = haar.copy()
    arg = beta * (c[:, None, None] * c[None, :, None] + s[:, None, None] * s[None, :, None] * ga[None, None, :])
    arg -= np.max(arg); E = np.exp(arg)
    K0 = np.sum(E * (0.5 * gwa)[None, None, :], axis=2)
    J0 = (wx[:, None] * K0) * wy[None, :]; Z = float(np.sum(J0)); J0 /= Z
    sx = np.sqrt(np.maximum(np.sum(J0, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J0, axis=0), 1e-300))
    sv0 = np.linalg.svd(J0 / np.outer(sx, sy), compute_uv=False)
    K1 = np.sum(E * (0.5 * gwa * ga)[None, None, :], axis=2)
    rL1 = float(np.linalg.svd((((wx[:, None] * K1) * wy[None, :]) / Z) / np.outer(sx, sy), compute_uv=False)[0])
    return max(float(sv0[1]), rL1)

print("\n[PART 34A] EXACT SU(2) 1P VECTOR-SECTOR RAYLEIGH GAP vs THEOREM WB-1 H_4^{TG} THRESHOLD:")
print(f"  {'beta':5s} | {'R(h=0)':8s} | {'R(5b,0)':8s} | {'R(5b,pi)':8s} | {'min(h<=5b,pi)':13s} | {'thr_WB1(1P)':11s} | {'PASS?':6s}")
print("  " + "-" * 74)
for beta in (0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 1.00):
    r0 = exact_su2_1P_rayleigh(beta, 0.0, +1)[0]
    rp = exact_su2_1P_rayleigh(beta, 5*beta, +1)[0]
    rm = exact_su2_1P_rayleigh(beta, 5*beta, -1)[0]
    # Also scan h in [0, 5*beta] at phi = pi!
    mn = min(exact_su2_1P_rayleigh(beta, h, -1)[0] for h in np.linspace(0.0, 5*beta, 21))
    r1 = exact_su2_bim_rho(beta, 2.0*beta)
    thr_1p = 0.75 + 0.5 * r1 / math.sqrt(1.0 - r1*r1)
    print(f"  {beta:5.2f} | {r0:8.5f} | {rp:8.5f} | {rm:8.5f} | {mn:13.5f} | {thr_1p:11.5f} | {str(mn > thr_1p):6s}")

print(f"\nPROBE 34 DONE in {time.time()-t0:.2f}s")
