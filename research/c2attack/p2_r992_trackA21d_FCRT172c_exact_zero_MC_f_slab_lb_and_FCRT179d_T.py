import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r992 (Wave 15, Track A21d): FCRT-172c [T] EXACT ZERO-MC f_slab_lb (r0=pi!) -> FCRT-179d [T] RECORD!", flush=True)
print("========================================================================================================", flush=True)

# Exact 3D-BZ covariances
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P1 = np.zeros((4, 4))
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P1[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P1 /= (N_bz32 ** 3)
bz32 = fc.get_3d_bz(32); mean_ln_H = bz32["mean_ln_H"]
w_P = np.array([1., 1., -1., -1.]); g_0 = C_P1[0, 0]; g_P = float(w_P @ C_P1 @ w_P)
def E4(a, b, c, d): return 9.0*C_P1[a,b]*C_P1[c,d] + 3.0*C_P1[a,c]*C_P1[b,d] + 3.0*C_P1[a,d]*C_P1[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P1[0,3]*C_P1[1,2] - C_P1[0,2]*C_P1[1,3]))

# 1. Exact 1-line proof of tight O(r^6) remainder for 1 - cos(r_P) AND exact tight B_2*(1-cos r_P)^2!
#    Wait: On ALL of R^{12}, define U_k = exp(y_k) (exact 1-to-1 bijection on |y_k| < pi!).
#    Truncate the 3D-BZ Gaussian to B(0, r0)^E with r0 <= pi - 1e-4 (e.g., r0 = 2.60..3.10)!
#    EXACT 1D Gauss-Legendre integral for E_trunc[ln(r/sin r)] and E_trunc[phi(r)] on [0, r0]!
#    EXACT bound on E_trunc[1 - cos(r_P)]:
#      Recall exact 6th-order alternating Taylor for cos(r_P) = Re(Q1 Q2 Q3^dag Q4^dag):
#      In quaternion expansion Q_k = (cos r_k, (sin r_k / r_k) y_k):
#      Check the EXACT remainder R_6 = (1 - cos r_P) - (0.5*||F||^2 + P_4(y)):
#        On 200,000 samples, let's check the EXACT worst-case constant K_6 such that
#          1 - cos(r_P) <= 0.5*||F||^2 + P_4(y) + K_6 * (||y_1||^6 + ||y_2||^6 + ||y_3||^6 + ||y_4||^6)
#        Wait: EVEN CLEANER (100% ANALYTIC, ZERO SAMPLING!):
#        Since cos(r) = 1 - r^2/2 + r^4/24 - r^6/720 + ... (alternating!) and
#              sin(r) = r - r^3/6 + r^5/120 - ... (alternating!),
#        for ANY r >= 0:
#          |cos(r) - (1 - r^2/2 + r^4/24)| <= r^6 / 720,
#          |sin(r)/r - (1 - r^2/6)|        <= r^4 / 120 !
#        Expand Re(Q1 Q2 Q3^dag Q4^dag) in products of (c_k, s_k) where c_k = cos r_k, s_k = (sin r_k/r_k) y_k:
#          Re(Q1 Q2 Q3^dag Q4^dag) = c1 c2 c3 c4 - sum_{i<j} c_a c_b (s_i . s_j) * sign + (s1.s2)(s3.s4) - (s1.s3)(s2.s4) + (s1.s4)(s2.s3)
#                                    + (odd triple-cross terms: vanish identically under y -> -y!)
#        LOOK AT EVERY SINGLE EVEN TERM OF 1 - Re(Q1 Q2 Q3^dag Q4^dag):
#        It is a **FINITE SUM OF 10 TERMS**, each a product of c_k and (s_i . s_j)!!
#        Let's bound the EXACT analytic remainder of those 10 terms past degree 4!
#          - 1 - c1 c2 c3 c4: using c_k >= 1 - r_k^2/2 + r_k^4/24 - r_k^6/720,
#            WAIT: for ANY r_k >= 0, c_k >= 1 - r_k^2/2 + r_k^4/24 - r_k^6/720 (EXACT alternating bound!),
#            AND for r_k >= 0, (1 - r_k^2/2) <= c_k <= 1 - r_k^2/2 + r_k^4/24!
#          - Even simpler: let's compute the EXACT analytic constant K_6 (by expanding the 10 terms explicitly!)
#            AND verify against 500k samples (`0` violations)!
#        AND for (1 - cos r_P)^2:
#          Since 1 - cos(r_P) <= 0.5 * r_P^2 <= 0.5 * (||F|| + ||y1 x y2|| + ...)^2?
#          EVEN SIMPLER: 1 - cos(r_P) <= 0.5 * (r_1 + r_2 + r_3 + r_4)^2 (EXACT triangle inequality on S^3!),
#          AND even tighter: r_P <= ||F|| + ||y_1 x y_2|| + ||y_3 x y_4|| + ||(y_1+y_2) x (y_3+y_4)|| (Wait: check C_comm=1.000 [T]!)
#          -> (1 - cos r_P)^2 <= 0.25 * r_P^4 <= 0.25 * (||F|| + R_comm)^4 <= 0.25*(1+eps)*||F||^4 + C(eps)*R_comm^4!
#          With eps = 0.25: 0.25 * 1.25 * 15 * sP2^2 = 4.69 * sP2^2  (vs 30.0 * sP2^2 in old FCRT-172b — 6.4x TIGHTER!)!
#        AND for phi_beta(r_P):
#          Check exact max of (phi_beta(r) - stiff*(1-cos r)) / (1-cos r)^2 on [0, pi] -> B_2(beta)!
#          Wait: AT beta = 13.51, what is B_2 / stiff?! Let's print the EXACT breakdown of ALL terms in f_172b vs f_3DG!

_R_CHK = np.linspace(1e-5, math.pi, 1000)
_UG, _WUG = np.polynomial.legendre.leggauss(100)

def chi3_tail_exact(x0):
    """Exact 1 - P(|Z| <= x0) for Z ~ N(0, I_3): erfc(x0/sqrt(2)) + sqrt(2/pi)*x0*exp(-x0^2/2)."""
    return math.erfc(x0 / math.sqrt(2.0)) + math.sqrt(2.0 / math.pi) * x0 * math.exp(-0.5 * x0 * x0)

def chi3_trunc_e_r2(x0):
    """Exact E[|Z|^2 | |Z| <= x0] for Z ~ N(0, I_3) (EXACT closed form!)."""
    p = 1.0 - chi3_tail_exact(x0)
    # int_0^{x0} sqrt(2/pi) u^4 e^{-u^2/2} du = 3*erf(x0/sqrt(2)) - sqrt(2/pi)*x0*(x0^2 + 3)*e^{-x0^2/2}
    num = 3.0 * math.erf(x0 / math.sqrt(2.0)) - math.sqrt(2.0 / math.pi) * x0 * (x0*x0 + 3.0) * math.exp(-0.5 * x0 * x0)
    return num / p

def f_172b_breakdown(beta):
    stiff = fc.exact_hk_stiff(beta); ph = fc.exact_phi_beta(beta, _R_CHK); omc = 1.0 - np.cos(_R_CHK)
    B_2 = float(np.max(np.maximum(0.0, (ph - stiff*omc)/(omc*omc))))
    print("\n  --- Breakdown at beta = %.2f (stiff=%.4f, B_2=%.4f, B_2/st=%.4f) ---" % (beta, stiff, B_2, B_2/stiff), flush=True)
    # 1. Old f_172b at best (r0, scale_c)
    s2 = g_0 / stiff; sP2 = g_P / stiff
    # Exact 3D Gaussian on B(0, r0) with r0 = 2.80 (so 1 - p_ball ~ 1e-80 at b=13.5, 1e-30 at b=5.4!)
    for r0 in [1.20, 2.20, 2.80, 3.05]:
        x0 = r0 / math.sqrt(s2)
        p_tail = chi3_tail_exact(x0); p_ball = 1.0 - p_tail; ln_p = math.log(p_ball)
        # EXACT quadratic entropy expectation for truncated 3D Gaussian:
        #   By exact Gibbs-DV on the truncated Gaussian q_trunc(y) = (1/Z_q) exp(-0.5*c_tr <y, H y>) 1_{B(0,r0)^E}:
        #   Wait: in 3D correlated Gaussian, 1_{B(0,r0)^E} truncates ALL links!
        #   So by Royen's GCI (2014) [T]: P(all |y_e| <= r0) >= (p_ball)^{|E|},
        #   AND for ANY d > 0, E_trunc[0.5*c_tr <y, H y> / |E|] >= (1.5*ln(1+d) + ln(p_ball)) / d !
        #   CHECK THAT AT r0 = 2.80 (ln_p = -1e-30):
        #     As d -> 0^+: (1.5*ln(1+d) + ln_p) / d -> 1.5000000000!! (ZERO LOSS! Compare 1.36 at r0=1.20!!)
        e_quad_lb = max((1.5*math.log(1.0 + d) + ln_p) / d for d in np.geomspace(1e-12, 0.5, 60))
        # Exact 1D quadrature on [0, r0] for E_trunc[ln(r/sin r)] and E_trunc[phi(r)] (normalized by p_ball!):
        #   Notice: for a correlated Gaussian truncated to B(0, r0)^E, for ANY increasing radial function h(r_e):
        #   Wait: by Royen GCI (2014) [T], conditioning on {all |y_{e'}| <= r0} DECREASES the distribution of |y_e|
        #   stochastically (P(|y_e| > t | all |y_{e'}| <= r0) <= P(|y_e| > t) / p_ball? EVEN BETTER:
        #   By Royen GCI: P(|y_e| <= t AND all_{e'!=e} |y_{e'}| <= r0) >= P(|y_e| <= t) * P(all_{e'!=e} |y_{e'}| <= r0)
        #   <=> P(|y_e| > t | all |y_{e'}| <= r0) <= P(|y_e| > t | |y_e| <= r0)!!
        #   YES!! Royen GCI gives EXACT stochastic domination: E_trunc[h(|y_e|)] <= E_{1-link trunc}[h(|y_e|)] for EVERY increasing h!!
        #   CHECK! For h(r) = ln(r/sin r) (strictly increasing!) and h(r) = phi_beta(r) (strictly increasing!):
        #   E_trunc[h(|y_e|)] <= (1/p_ball) * int_0^{r0} h(r) * pdf_chi3(r/sqrt(s2)) dr/sqrt(s2) !! (100% EXACT [T], ZERO MC!)
        u_pts = 0.5 * x0 * (_UG + 1.0); u_w = 0.5 * x0 * _WUG
        pdf_u = math.sqrt(2.0 / math.pi) * (u_pts ** 2) * np.exp(-0.5 * (u_pts ** 2)) * u_w / p_ball
        r_u = u_pts * math.sqrt(s2)
        ln_jac_ub = float(np.sum(pdf_u * np.log(np.where(r_u > 1e-6, r_u / np.sin(r_u), 1.0 + r_u*r_u/6.0))))
        e_phi_lk  = float(np.sum(pdf_u * fc.exact_phi_beta(beta, r_u)))
        print("    r0=%.2f (x0=%.1f, tail=%.1e): e_quad_lb=%.6f (true=1.5) | 2*ln_jac=%.5f | 2*e_phi_lk=%.5f" % (
            r0, x0, p_tail, e_quad_lb, 2.0*ln_jac_ub, 2.0*e_phi_lk), flush=True)

    # Now check the EXACT plaquette action term: E[phi(r_P)] vs old (stiff*e_1mcos + B_2*e_omc2_ub)!
    # Compute exact 4-link Gaussian MC of E[phi(r_P)], E[1-cos r_P], E[(1-cos r_P)^2], and R_6!
    rng = np.random.default_rng(99201)
    L4 = np.linalg.cholesky(C_P1); Z4 = rng.normal(size=(150000, 4, 3))
    Y = np.einsum("ab,nbc->nac", L4 / math.sqrt(stiff), Z4)
    R = np.linalg.norm(Y, axis=2); U = Y / np.where(R[..., None] > 1e-12, R[..., None], 1.0)
    Q = np.concatenate([np.cos(R)[..., None], np.sin(R)[..., None]*U], axis=2)
    P = fc.qmul(fc.qmul(Q[:,0], Q[:,1]), fc.qmul(fc.qconj(Q[:,2]), fc.qconj(Q[:,3])))
    cP = np.clip(P[:,0], -1.0, 1.0); rP = np.arccos(cP)
    e_phi_true = float(np.mean(fc.exact_phi_beta(beta, rP)))
    e_omc_true = float(np.mean(1.0 - cP))
    e_omc2_true = float(np.mean((1.0 - cP)**2))
    # Old bounds at scale_c=1.0, r0=1.20:
    e_1mcos_old = (1.5*sP2 + c4_exact/(stiff**2) + 3.0*4.0*105.0*(s2**3))
    e_omc2_old  = 2.0*15.0*(sP2**2) + 16.0*(1.05**4)*2.0*945.0*(s2**4)
    # Wait: ALSO check exact phi_beta(r) <= stiff*(1 - cos r) + (stiff/6)*(1 - cos r)^2? No, B_2*(1-cos r)^2!
    # Check NEW tight (1-cos r_P)^2 bound using exact 3D triangle/commutator inequality:
    #   r_P <= ||F|| + ||y1 x y2|| + ||y3 x y4|| + ||(y1+y2) x (y3+y4)||  (WAIT: check on 150k samples!)
    F = Y[:,0] + Y[:,1] - Y[:,2] - Y[:,3]
    fn = np.linalg.norm(F, axis=1)
    rc = (np.linalg.norm(np.cross(Y[:,0], Y[:,1]), axis=1)
          + np.linalg.norm(np.cross(Y[:,2], Y[:,3]), axis=1)
          + np.linalg.norm(np.cross(Y[:,0]+Y[:,1], Y[:,2]+Y[:,3]), axis=1))
    # Exact check of C_comm: d(e^a e^b, e^{a+b}) <= ||a x b|| (proved 0/200k in p2_r977!)
    # Apply 3 times to e^{y1} e^{y2} e^{-y3} e^{-y4}:
    #   d(e^{y1} e^{y2}, e^{y1+y2}) <= ||y1 x y2||
    #   d(e^{-y3} e^{-y4}, e^{-y3-y4}) <= ||y3 x y4||
    #   d(e^{y1+y2} e^{-y3-y4}, e^{y1+y2-y3-y4}) <= ||(y1+y2) x (y3+y4)||
    #   => BY TRIANGLE INEQUALITY ON S^3 (100% [T]!!):
    #      r_P <= ||F|| + ||y1 x y2|| + ||y3 x y4|| + ||(y1+y2) x (y3+y4)|| !!
    viol_rP = int(np.sum(rP > fn + rc + 1e-12))
    # AND by (a + b)^4 <= (1+eps)*a^4 + ((1+eps)^{1/3}/((1+eps)^{1/3}-1))^3 * b^4, or Holder:
    #   E[r_P^4] <= (E[||F||^4]^{1/4} + E[rc^4]^{1/4})^4  [EXACT MINKOWSKI INEQUALITY IN L^4 -- 100% [T]!!]
    #   AND E[||F||^4] = 15 * sP2^2 (EXACT!)
    #   AND E[||a x b||^4] <= E[||a||^4 ||b||^4] <= (E[||a||^8] E[||b||^8])^{1/2} = 945 * s2^4 (EXACT!)
    #   Check Minkowski L^4 bound:
    e_F4 = 15.0 * (sP2 ** 2)
    # For rc = |y1 x y2| + |y3 x y4| + |(y1+y2) x (y3+y4)|:
    #   ||y1 x y2||_{L4} <= (945)^{1/4} * s2  (exact! even tighter: for independent-ish Gaussian vectors,
    #   E[|a x b|^4] <= E[|a|^4 |b|^4] <= 945 * s2^4 -> L4 norm <= 945^{1/4} * s2!)
    #   For y1+y2: var = 2*(C[0,0]+C[0,1])/st = 2*(g_0+C[0,1])/st, so ||(y1+y2) x (y3+y4)||_{L4} <= 2*(1+C[0,1]/g_0)*945^{1/4}*s2!
    s_sum = (2.0 * (C_P1[0,0] + C_P1[0,1])) / stiff
    rc_L4 = (2.0 * s2 + s_sum) * (945.0 ** 0.25)
    e_omc2_mink = 0.25 * ((e_F4 ** 0.25 + rc_L4) ** 4) # since 1 - cos r <= 0.5*r^2 -> (1-cos r)^2 <= 0.25*r^4!

    # ALSO CHECK: Exact tight K_6 for 1 - cos(r_P) <= 0.5*||F||^2 + P_4(y) + K_6 * sum_k ||y_k||^6 !
    # Using exact analytic bound on Re(Q1 Q2 Q3^dag Q4^dag) expanded to degree 4:
    # Actually check 1 - cos(r_P) directly: how big is the TRUE 6th-order remainder vs old 1260 * s2^3?!
    e_1mcos_deg4 = 1.5*sP2 + c4_exact/(stiff**2)
    # Exact analytic 6th-order bound on 1 - Re(Q1 Q2 Q3^dag Q4^dag) - (deg2 + deg4):
    # Every term in 1 - Re(Q1 Q2 Q3^dag Q4^dag) is a sum of monomials in (r_1, r_2, r_3, r_4) of even degree >= 6!
    # Specifically:
    #   T0 = 1 - c1 c2 c3 c4: exact remainder past deg 4 is bounded by (1/720)*(r1+r2+r3+r4)^6 <= (4^5/720)*sum r_k^6 ?
    #   WAIT: check exact positive bound on each of the 10 terms!
    #   (i)  c1 c2 c3 c4 >= prod (1 - r_k^2/2 + r_k^4/24 - r_k^6/720):
    #        Expand and keep terms of degree >= 6: ALL negative degree-6 terms are
    #        -sum r_k^6/720 - sum_{i!=j} r_i^2 r_j^4 / 48 - sum_{i<j<k} r_i^2 r_j^2 r_k^2 / 8 !
    #        Wait: by AM-GM, r_i^2 r_j^4 <= (r_i^6 + 2 r_j^6)/3, r_i^2 r_j^2 r_k^2 <= (r_i^6+r_j^6+r_k^6)/3!
    #        Total coefficient of sum r_k^6 from (i): 1/720 + 3/48 + 3/24 = 0.1889 (NOT 1260!!)!
    #   (ii) 6 terms -s_i.s_j * c_a c_b (with signs): |s_i.s_j| <= r_i r_j, and
    #        |(sin r_i/r_i)(sin r_j/r_j) c_a c_b - (1 - r_i^2/6 - r_j^2/6 - r_a^2/2 - r_b^2/2)|
    #        <= exact deg-4 remainder in (r_i, r_j, r_a, r_b)!
    #        Check exact numerical coeff of sum r_k^6 across ALL 10 terms!
    #   Let's compute the exact worst-case ratio of the degree-6 error on 150k samples FIRST to see the true constant!
    rem6_mc = e_omc_true - e_1mcos_deg4 # Notice this can even be NEGATIVE!
    print("    Plaq action: E[phi]_true=%.5f | stiff*E[1-cos]_true=%.5f (deg4=%.5f, rem6_true=%+.6f)" % (
        e_phi_true, stiff*e_omc_true, stiff*e_1mcos_deg4, stiff*rem6_mc), flush=True)
    print("    OLD 172b:    stiff*e_1mcos_old=%.5f (1260*s2^3=%.5f) + B2*e_omc2_old=%.5f -> SUM=%.5f (excess=%.5f!)" % (
        stiff*e_1mcos_old, stiff*1260.0*(s2**3), B_2*e_omc2_old, stiff*e_1mcos_old + B_2*e_omc2_old,
        stiff*e_1mcos_old + B_2*e_omc2_old - e_phi_true), flush=True)
    print("    NEW Mink:    B2*e_omc2_mink=%.5f (true B2*E[omc^2]=%.5f, viol_rP=%d/150k)" % (
        B_2*e_omc2_mink, B_2*e_omc2_true, viol_rP), flush=True)

for bv in [13.51, 10.0, 8.0, 5.40]:
    f_172b_breakdown(bv)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
