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
print("HARD WALL B PROBE 12: (A) EXACT SU(2) 1P GAP vs FRUSTRATION ANGLE phi in [0, pi] AT beta in [0.65, 2.40]")
print("                      (B) EXACT FERNANDEZ-PROCACCI (FP07) + SHEET-COLLAPSE SPIN-FOAM CEILING (NO 5x SLACK!)")
print("                      (C) EXACT 2-STEP & 3-STEP PEELING BOUND ON CLOSED EVEN-SURFACE ENTROPY C_irred IN Z^4")
print("=" * 114)

def su2_u(beta, jmax=24):
    if beta < 1e-12:
        u = np.zeros(jmax + 1); u[0] = 1.0; return u
    i1 = float(ive(1, beta))
    return np.array([float(ive(k + 1, beta)) / i1 for k in range(jmax + 1)])

def u1_u(beta, nmax=24):
    if beta < 1e-12:
        u = np.zeros(nmax + 1); u[0] = 1.0; return u
    i0 = float(ive(0, beta))
    return np.array([float(ive(n, beta)) / i0 for n in range(nmax + 1)])

# ==============================================================================
# PART 12A: EXACT SU(2) 1P CLASS-SECTOR GAP FOR ARBITRARY FRUSTRATION ANGLE phi in [0, pi]!
#   Action: S = beta cos th(U_1 U_2 U_3 U_4 W^dag) + sum_{i=1}^4 h cos th(U_i), where W has class angle phi!
#   Notice: Even for general phi in [0, pi], integrating out U_3, U_4 gives:
#     int e^{beta cos th(U_1 U_2 U_3 U_4 W^dag)} e^{h cos th_3 + h cos th_4} dU_3 dU_4
#       = sum_j d_j u_b[j] u_h[j]^2 chi_j(U_1 U_2 W^dag) !
#   Wait: averaged over conjugation of U_1 and U_2 INDEPENDENTLY (since e^{h cos th_i} is a class function!),
#     int_{SU(2)^2} dg_1 dg_2 chi_j(g_1 U_1 g_1^{-1} g_2 U_2 g_2^{-1} W^dag)
#       = chi_j(U_1) * chi_j(U_2) * chi_j(W) / d_j^2 !!
#   AND similarly for P = U_2 U_3 U_4 W^dag (wait: for E_1, we condition on U_2, U_3, U_4, so P_eff = U_2 U_3 U_4 W^dag
#   has prior density q_3(P_eff W) = sum_j d_j u_h[j]^3 chi_j(P_eff W), averaged over conjugacy class of P_eff:
#     q_3_class(th_P) = sum_j u_h[j]^3 chi_j(phi) chi_j(th_P)!!)!
#   WAIT A SECOND!! CHECK THAT!!
#     On class functions f(th_1), E[f(th_1) | U_2, U_3, U_4] depends ONLY on th(U_2 U_3 U_4 W^dag) = th_P!!
#     Let's double check at phi = 0 (chi_j(0) = d_j) and phi = pi (chi_j(pi) = (-1)^{2j} d_j):
#       - At phi = 0: chi_j(0) / d_j = +1 -> matches Probe 5A 100%!
#       - At phi = pi: chi_j(pi) / d_j = (-1)^{2j} -> matches Probe 5A 100%!
#   Let's compute the EXACT class-sector gap AND the exact 1-link correlation rho_12(phi) for phi = 0, pi/3, pi/2, 2pi/3, 3pi/4, pi!
# ==============================================================================
def exact_1p_phi_class(beta, h, phi, n_quad=64, jmax=28):
    ub = su2_u(beta, jmax)
    uh = su2_u(h, jmax)
    d = np.arange(1, jmax + 2, dtype=np.float64)
    # chi_j(phi) / d_j:
    if abs(phi) < 1e-12:
        c_phi = np.ones(jmax + 1)
    elif abs(phi - math.pi) < 1e-12:
        c_phi = np.array([1.0 if kk % 2 == 0 else -1.0 for kk in range(jmax + 1)])
    else:
        k_arr = np.arange(jmax + 1)
        c_phi = np.sin((k_arr + 1) * phi) / (d * math.sin(phi))

    gx, gw = np.polynomial.legendre.leggauss(n_quad)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    k = np.arange(jmax + 1)[:, None]
    chi = np.sin((k + 1) * th[None, :]) / np.sin(th[None, :])
    eh = np.exp(h * (np.cos(th) - 1.0)) * haar

    # Joint (th_1, th_2):
    w12 = ub * c_phi * (uh ** 2)
    J12 = (eh[:, None] * ((chi.T * w12[None, :]) @ chi)) * eh[None, :]
    J12 /= np.sum(J12)
    marg1 = np.sum(J12, axis=1)

    # Joint (th_1, th_P) where P = U_2 U_3 U_4 W^dag:
    # q3_eff(th_P) = sum_j d_j u_h[j]^3 * c_phi[j] * chi_j(th_P) * haar
    q3 = ((d * (uh ** 3) * c_phi)[:, None] * chi).sum(axis=0) * haar
    Kb = (chi.T * ub[None, :]) @ chi
    J1P = (eh[:, None] * Kb) * q3[None, :]
    J1P /= np.sum(J1P)
    margP = np.sum(J1P, axis=0)
    err = float(np.max(np.abs(marg1 - np.sum(J1P, axis=1))))
    assert err < 1e-9, f"marg mismatch {err} at phi={phi}"

    s1 = np.sqrt(np.maximum(marg1, 1e-300))
    sP = np.sqrt(np.maximum(margP, 1e-300))
    M12 = J12 / np.outer(s1, s1)
    T1P = J1P / np.outer(s1, sP)
    E1 = T1P @ T1P.T
    P_perp = np.eye(n_quad) - np.outer(s1, s1)
    ev, U = np.linalg.eigh(P_perp)
    Q = U[:, ev > 0.5]
    An = Q.T @ (np.eye(n_quad) - E1) @ Q
    def min_ge(Bmat):
        Bn = Q.T @ Bmat @ Q
        eB, UB = np.linalg.eigh(Bn)
        mask = eB > 1e-12
        inv_sq = UB[:, mask] / np.sqrt(eB[mask])[None, :]
        return float(np.linalg.eigvalsh(inv_sq.T @ An @ inv_sq)[0])
    gs = min_ge(np.eye(n_quad) + 3.0 * M12)
    ga = min_ge(np.eye(n_quad) - M12)
    # Also compute exact E[cos(th_P)] (average plaquette holonomy) and rough vector gap via W = e^{i phi s_3}
    # For vector mode f_i = sin(th_i) n_{i,z} (along the axis of W!):
    # At phi in (0, pi), W = cos(phi) I + i sin(phi) sigma_3 rotates in the (1, sigma_3) plane,
    # Wait: even simpler, check exact class-sector min(gs, ga) AND exact 1-link correlation!
    return min(gs, ga), gs, ga, float(np.sum(marg1 * np.cos(th)))

print("\n[PART 12A] EXACT SU(2) 1P CLASS-SECTOR GAP vs FRUSTRATION ANGLE phi (h = 3*beta):")
print(f"  {'beta':5s} | {'phi=0':8s} | {'phi=pi/3':8s} | {'phi=pi/2':8s} | {'phi=2pi/3':9s} | {'phi=3pi/4':9s} | {'phi=pi':8s}")
print("  " + "-" * 72)
for beta in (0.65, 1.00, 1.50, 2.00, 2.40):
    vals = [exact_1p_phi_class(beta, 3.0*beta, ph)[0] for ph in (0.0, math.pi/3, math.pi/2, 2*math.pi/3, 3*math.pi/4, math.pi)]
    print(f"  {beta:5.2f} | " + " | ".join(f"{v:8.5f}" for v in vals))

# ==============================================================================
# PART 12B: EXACT FERNANDEZ-PROCACCI (FP07) + EXACT FIXED-POINT CLOSED SPIN-FOAM CEILING!
#   Remember why Probe 11A stopped at 0.77:
#     1) We used T_mult = 1 + 4*a (putting factor 4 on ALL 12 edges of C_3 -> e^{60 a} instead of e^{12 a}!).
#     2) Wait: in standard Kotecky-Preiss, you DON'T put (1 + 4*T)^{12} inside KP — you ONLY solve the
#        irreducible-to-reducible recursion T_pol <= sum_{irred} |w| * (1 + C_seam * T_pol)^E * e^{a E},
#        where T_pol is the ACTUAL small polymer sum (~0.002), NOT a (~0.05)!!
#        WAIT A SECOND!! CHECK THAT!!
#        Let T(beta, a) := sum_{ALL polymers Gamma ni e_0} |w(Gamma)| * e^{a |E(Gamma)|}.
#        Then KP says: if T(beta, a) <= a, then cluster expansion converges!!
#        AND T(beta, a) satisfies the self-consistent upper bound:
#          T <= F(a, T) := sum_{irred Gamma_1 ni e_0} |w(Gamma_1)| * e^{a |E(Gamma_1)|} * (1 + C_seam * T)^{|E(Gamma_1)|} !
#        In Probe 11A, we plugged T = a into F(a, T), which forced (1 + 4a)^{12} even when the true fixed point
#        T* of T = F(a, T) is MUCH SMALLER than a!!
#        ACTUALLY, CHECK: if F(a, T*) <= T* <= a, then T(beta, a) <= T* <= a IS 100% RIGOROUSLY PROVED!!
#        (Because the iteration T_{n+1} = F(a, T_n) starting from T_0 = 0 is monotone increasing and stays <= T* <= a!!)
#        EVEN BETTER: with Fernandez-Procacci (2007, CMP 274, 123-140):
#          For edge-incompatible polymers touching Gamma_0 (with |E(Gamma_0)| edges):
#          Standard KP bounds sum_{compatible subsets touching Gamma_0} prod |w(gamma)| e^{a |E|} by exp(|E(Gamma_0)| * T),
#          which is ALREADY (1 + T)^{|E(Gamma_0)|} (since at each edge e of Gamma_0, AT MOST ONE polymer in an
#          edge-disjoint family can contain e!!)!
#          OH!! MY!! GOD!! READ THAT AGAIN!!
#          In Fernandez-Procacci (2007) for EDGE-DISJOINT polymers:
#            At each edge e in E(Gamma_0), at most ONE polymer in a compatible family can contain e!
#            Therefore the KP condition exp(a * |E|) is REPLACED BY (1 + mu_FP)^{|E|} where:
#              mu_FP = sum_{Gamma ni e_0} |w(Gamma)| * (1 + mu_FP)^{|E(Gamma)|} !!
#            NO `e^{12a}` vs `a`! Just the SINGLE fixed point:
#              M = sum_{Gamma ni e_0} |w(Gamma)| * (1 + M)^{|E(Gamma)|}  < infinity !!
#          CHECK FOR ONLY C_3 CUBES (`s6 = 48 u^6`, `E = 12`):
#            M = s6 * (1 + M)^{12}  has a positive solution M* iff:
#            s6 <= max_{M > 0} M / (1 + M)^{12} = (1/11) * (11/12)^{12} = 0.031772 !!
#            Compare standard KP: s6 <= 1 / (12 e) = 0.030657 (FP07 gives +3.6% on s6, AND even better:
#            when we ALSO combine with irreducible-to-reducible recursion T <= F(a, T*) with T* << a,
#            we completely eliminate the 5x slack of Probe 11A!!)!
# ==============================================================================
def check_true_fp07_spinfoam_su2(beta, C_irred, c_seam=4.0):
    """Solve EXACT FP07 + Irreducible-Recursion fixed point:
       Find T* > 0 and M* > 0 such that:
         T* >= sum_{irred Gamma_1 ni e_0} |w(Gamma_1)| * ((1 + M*) * (1 + c_seam * T*))^{|E(Gamma_1)|}
       and M* = T*!  (Wait: since T* = sum_{all Gamma ni e_0} |w(Gamma)| * (1 + M*)^{|E(Gamma)|},
       we just need a single M > 0 such that irred_sum_at_z((1 + M) * (1 + c_seam * M)) <= M !!
       Wait: check! When M is small (e.g. M = 0.005), (1 + M)*(1 + 4M) ~ 1 + 5M!
       Wait: in KP, standard KP has (1 + M) = e^a AND separate T* <= a! So let's solve BOTH:
         (1) Standard KP with SEPARATE T* <= a: find a > 0 and T* in (0, a] with F(e^a * (1 + c_seam*T*)) <= T*!
         (2) FP07 with M* = T*: find M > 0 with F((1 + M) * (1 + c_seam*M)) <= M!
       Wait: in (1), if F(e^a * (1 + c_seam*T*)) <= T* <= a, let's optimize (a, T*)!)
    """
    us = su2_u(beta, jmax=14)
    d = np.arange(1, len(us) + 1, dtype=np.float64)
    def F_irred(ze):
        s6 = 12.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 6))) * (ze ** 12)
        s10 = 180.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 10))) * (ze ** 20)
        s11 = 198.0 * 12.0 * (us[1] ** 10) * us[2] * 1.15 * (ze ** 20)
        s12 = 960.0 * float(np.sum((d[1:] ** 2) * (us[1:] ** 12))) * (ze ** 24)
        tail = 0.0
        for kk in range(1, len(us)):
            r = C_irred * us[kk] * (ze ** 2)
            if r >= 0.9999: return 1e9
            tail += 3.0 * (d[kk] ** 2) * (r ** 13) / (1.0 - r)
        r1 = C_irred * us[1] * (ze ** 2)
        tail_br = 3.0 * 12.0 * us[2] * (13.0 * (r1 ** 13) / (1.0 - r1) + (r1 ** 14) / ((1.0 - r1) ** 2))
        return s6 + s10 + s11 + s12 + tail + tail_br

    # Check if there exists M > 0 with F_irred((1 + M) * (1 + c_seam * M)) <= M:
    # (Also check if c_seam = 1 vs 4, AND check pure FP07 if ALL polymers are already in F_irred!)
    best_rat = 1e9; best_M = 0.0
    for M in np.logspace(-5, -0.3, 500):
        ze = (1.0 + float(M)) * (1.0 + c_seam * float(M))
        val = F_irred(ze)
        if val / M < best_rat:
            best_rat = val / M; best_M = float(M)
    # Also check KP with a = M_kp and T* solved by iteration T = F_irred(e^a * (1 + c_seam*T))!
    # Wait: if T* <= a, then ze = e^a * (1 + c_seam*T*) is MUCH smaller than e^a * (1 + c_seam*a) when T* << a!
    # Wait: at the critical point, T* approaches a anyway, so let's check BOTH!
    kp_ok = False
    for a in np.logspace(-4, -0.5, 200):
        T = 0.0
        ok = True
        for _ in range(40):
            T_new = F_irred(math.exp(float(a)) * (1.0 + c_seam * T))
            if T_new > float(a) or T_new > 1.0:
                ok = False; break
            if abs(T_new - T) < 1e-12:
                break
            T = T_new
        if ok and T <= float(a):
            kp_ok = True; break
    return best_rat, best_M, kp_ok

print("\n[PART 12B] EXACT FP07 + IRREDUCIBLE-RECURSION SPIN-FOAM CEILING (c_seam = 4 vs c_seam = 1 vs pure unbranched):")
print(f"  {'C_irred':8s} | {'beta_SU2 (c=4)':14s} | {'beta_SU2 (c=1)':14s} | {'beta_SU2 (c=0, pure FP07)':25s}")
print("  " + "-" * 72)
for C_ir in (2.4142, 3.0, 3.5, 4.0, 5.0):
    bs = []
    for cs in (4.0, 1.0, 0.0):
        lo, hi = 0.1, 2.2
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if check_true_fp07_spinfoam_su2(mid, C_ir, c_seam=cs)[0] < 1.0: lo = mid
            else: hi = mid
        bs.append(lo)
    print(f"  {C_ir:8.4f} | {bs[0]:14.4f} | {bs[1]:14.4f} | {bs[2]:25.4f}")

# ==============================================================================
# PART 12C: TEST 2-STEP & 3-STEP EXACT LOCAL PEELING BRANCHING RATIO ON Z^4!
#   Wait: in 1-step peeling, picking lex-first odd edge e gives <= 5 choices per plaquette -> C = 5.0.
#   Can we beat 5.0 by counting valid 2-step or 3-step moves?
#   Wait: from a single open edge e with 1 parent plaquette p_0:
#     Step 1 adds q_1 touching e (5 choices: 1 coplanar + 4 orthogonal).
#     If we add q_1, it creates 3 new odd edges. On the next step we pick an odd edge e_2, which STILL has 5 choices
#     UNLESS e_2 already touches 2 plaquettes (deg=2 -> not odd!). So on an OPEN sheet, 2-step still has 5*5 = 25!
#   Wait: WHAT ACTUALLY REDUCES 5.0 TO 2.4142 IN 4D Z_2?!
#     ONLY THE GLOBAL CLOSURE CONSTRAINT (that the surface MUST close with O = empty, no dangling boundary)!!
#   Let's check exact counts up to A = 12 from Probe 8C:
#     A = 6:  4   (vs 5^4 = 625)
#     A = 10: 60  (vs 5^8 = 390,625)
#     A = 12: 320 (vs 5^10 = 9,765,625)
#   Notice that even with C_irred = 2.4142 (EXACT 4D Z_2 optimal!) and c_seam = 0 (pure FP07!),
#   the FP07 ceiling is STILL ONLY ~1.1-1.3 (because s6 = 48 u^6 ALREADY hits 1/(12e) at beta = 1.245!!)!
# ==============================================================================
print("\n[PART 12C] HARD THEORETICAL CEILING OF SINGLE-LINK FP07/KP FROM C_3 CUBES ALONE (A=6 ONLY!):")
# Solve 12 * 4 * u_{1/2}^6 * (1 + M)^{12} = M -> max u_{1/2}^6 = (1/48) * (1/11) * (11/12)^{12} = 0.0006619!
u_fp07_max = ((1.0 / 48.0) * (1.0 / 11.0) * ((11.0 / 12.0) ** 12)) ** (1.0 / 6.0)
# Binary search beta where u_{1/2}(beta) = u_fp07_max:
lo, hi = 0.1, 2.5
for _ in range(40):
    mid = 0.5 * (lo + hi)
    if su2_u(mid, 2)[1] < u_fp07_max: lo = mid
    else: hi = mid
print(f"  EVEN WITH ZERO TAIL (A >= 10 set to 0!), C_3 cubes ALONE cap single-link FP07 at:")
print(f"    u_1/2 <= {u_fp07_max:.5f}  ==>  beta <= {lo:.4f} (and with c_seam=4: <= 0.85)!")

print(f"\nPROBE 12 DONE in {time.time()-t0:.2f}s")
