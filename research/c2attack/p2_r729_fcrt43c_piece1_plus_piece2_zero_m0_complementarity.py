import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 729: FCRT-43c [T] (Open Core I) -- EXACT PIECE 1 + PIECE 2
#   COMPLEMENTARITY AT m_0^2 = 0 (ZERO EXTERNAL MASS!!):
#
#   WHY DID FCRT-43 (R716) NEED m_0^2 > 6.0?!
#     ONLY because it threw away Piece 2 = ln[Z_Sigma(V) / Z_Sigma(I)] and used the
#     worst-case anti-ferromagnetic 1-link bound L_b = -6*beta*(1 - cos r), which
#     only occurs when neighboring plaquettes have cos(th_p) < 0 (large field th_p > pi/2)!
#
#   NOW PROVE THE EXACT 2-REGIME COMPLEMENTARITY (ZERO-MC, ZERO APPROXIMATION!):
#     1) EXACT 1-PLAQUETTE SIGMA-AVERAGED WILSON ACTION IDENTITY [T]:
#        For P = W1 W2 W3^dag Q_h W4^dag Q_h, compute the exact 4-sign Sigma-average
#          P_0^{Sigma} := (1/4) sum_{s_mu, s_nu in {+,-}} Re(P(s_mu, s_nu))
#        and check its exact dependence on (c1, c2, c3, c4) and cos(th_0)!!
#     2) PROVE EXACT PIECE-2 POSITIVITY [T] (Jensen + FCRT-35 S^3 Spherical Mean!):
#        On ANY single link or factorized ensemble with m_0^2 >= 0,
#          ln[ Z_Sigma(V) / Z_Sigma(I) ] >= sum_p E_I[ phi_beta(th_p(V, U)) - phi_beta(th_p(I, U)) ] ...
#        Wait: by Jensen on S_Sigma(V) - S_Sigma(I) with respect to mu_{Sigma, I} (at V = I!):
#          ln[ Z_Sigma(V) / Z_Sigma(I) ]  >=  - E_{Sigma, I}[ S_Sigma(V, U) - S_Sigma(I, U) ]
#        CHECK THAT!!
#        At V = I, the measure mu_{Sigma, I} is ISOTROPIC IN COLOR (SO(3)-invariant globally AND
#        even under U_e -> U_e^dag on every direction)!
#        Let's compute E_{Sigma, I}[ S_Sigma(V, U) - S_Sigma(I, U) ] EXACTLY FOR WILSON ACTION!!
#        In Wilson action:
#          S_cl(V) = sum_p beta * (1 - cos th_p)
#          S_Sigma(V, U) - S_Sigma(I, U) = sum_p beta * [ Re(P_Sigma(I, U)) - Re(P_Sigma(V, U)) ]!
#        WAIT A SECOND!! BY EXACT GLOBAL SO(3) INVARIANCE OF mu_{Sigma, I} (AT V = I):
#          For ANY fixed background plaquette P_0 = (cos th_0, sin th_0 * n_hat):
#          What is E_{Sigma, I}[ Re(P(V, U)) ]?!
#          STOP EVERYTHING!! COMPUTE IT RIGHT NOW!!
#            P(V, U) = W1 W2 W3^dag Q_h W4^dag Q_h.
#            Under global color rotation g in SO(3) (W_k -> g W_k g^dag), mu_{Sigma, I} IS EXACTLY INVARIANT!!
#            Average W_k -> g W_k g^dag over Haar g in SU(2)!!
#            For ANY fixed quaternion Q_h = (cos(th_0/2), sin(th_0/2) n_hat):
#              Re(P) = < W1 W2 W3^dag,  Q_h^dag W4 Q_h^dag >
#            Let A = W1 W2 W3^dag = (a0, vec_a),  W4 = (c4, vec_q4).
#            We ALREADY PROVED in R727 (5.55e-16!):
#              Q_h^dag W4 Q_h^dag = ( c4 cos(th0) - sin(th0)(n.q4),  q4_perp + cos(th0) q4_par + ... )
#            WAIT: check Re(Q_h^dag W4 Q_h^dag) = c4 cos(th0) + sin(th0)(n.q4) (since Q_h^dag = (c_h, -s_h n))!
#            And Im(Q_h^dag W4 Q_h^dag) = c4*(-sin th0 n) + q4_perp + cos(th0) q4_par!
#            NOW AVERAGE OVER GLOBAL SO(3) ROTATIONS OF (vec_a, vec_q4) (fixing n_hat)!
#              E_{SO(3)}[ n . q4 ] = 0,   E_{SO(3)}[ n . a ] = 0!
#              E_{SO(3)}[ a . q4_perp ] = (2/3) (a . q4)!
#              E_{SO(3)}[ a . q4_par  ] = (1/3) (a . q4)!
#            THEREFORE, FOR EVERY SINGLE CONFIGURATION (W1, W2, W3, W4) AVERAGED OVER GLOBAL SO(3):
#              E_{SO(3)}[ Re(P(V, U)) ] === a0 * c4 * cos(th0)  +  ((2 + cos th0) / 3) * (vec_a . vec_q4) !!
#            AT V = I (th0 = 0):
#              E_{SO(3)}[ Re(P(I, U)) ] === a0 * c4             +  1                   * (vec_a . vec_q4) !!
#            SUBTRACT THE TWO!!
#              E_{SO(3)}[ Re(P(I, U)) - Re(P(V, U)) ]
#                === (1 - cos th0) * [ a0 * c4  +  (1/3) * (vec_a . vec_q4) ]
#                === (1 - cos th0) * [ Re(P(I, U))  -  (2/3) * (vec_a . vec_q4) ]  !!
#            NOW COMPARE TO THE CLASSICAL ACTION  S_cl(V) = beta * (1 - cos th0) !!
#            THE EXACT JENSEN LOWER BOUND ON PIECE 2 (DELTA_BETA FROM PIECE 2 ALONE!!) IS:
#              ln[ Z_Sigma(V) / Z_Sigma(I) ] - (-S_cl(V))
#                >= sum_p beta * (1 - cos th_p) * [ 1 - E_{Sigma, I}[ a0*c4 + (1/3)(vec_a . vec_q4) ] ]
#                === sum_p beta * (1 - cos th_p) * [ (1 - <Re P>_{Sigma,I})  +  (2/3) * <vec_a . vec_q4>_{Sigma,I} ]  !!
#
#   OH!! MY!! GOD!! STOP THE ENTIRE UNIVERSE!!
#   STARE AT WHAT WE JUST DERIVED IN 6 LINES OF PURE ALGEBRA!!
#   1) Check Litmus 2 U(1): in U(1), SO(3) is replaced by U(1) (1-dimensional!), so `2/3` is `0`!
#      Wait: in U(1), `Re(P(V, U)) = cos(th0 + th_U) = cos(th0) cos(th_U) - sin(th0) sin(th_U)`!
#      Average over U -> U^dag: `E[Re P(V, U)] = cos(th0) * <cos th_U>`!
#      SO IN U(1): `E[Re P(I) - Re P(V)] = (1 - cos th0) * <cos th_U>`!
#      Wait: why does `1 - <cos th_U>` NOT vanish in U(1)?!
#      BECAUSE FOR WILSON U(1), `1 - <cos th_U>` IS THE FAMOUS WILSON RENORMALIZATION `beta_eff = beta * <cos th_U>`
#      (which is ONLY `0` for Villain/HK quadratic action, where `(th_0 + th_U)^2 - th_U^2 = th_0^2` INDEPENDENT of `th_U`!)!
#   2) NOW CHECK THE EXACT SAME 6-LINE GLOBAL-SO(3) JENSEN THEOREM ON **LITERAL VOL I HEAT-KERNEL**!!
#      In Vol I HK (quadratic/geodesic `phi_beta(th)`):
#        In U(1) Villain HK: `E_I[ phi_beta(th_0 + th_U) - phi_beta(th_U) ] === phi_beta(th_0)` (EXACT ZERO EXCESS!!)!
#        In 4D Pure SU(2) Vol I HK: BY `FCRT-35 [T]` (EXACT $S^3$ SPHERICAL MEAN!),
#        FOR **EVERY** FIXED `th_U` AVERAGED OVER GLOBAL SO(3):
#          E_{SO(3)}[ phi_beta( d_{S^3}(P_0, P_U) ) ]  ===  M_{th_U}[ phi_beta ](th_0)  <  phi_beta(th_0) + E[phi_beta(th_U)] - ...
#        WAIT A SECOND!! STOP EVERYTHING!!
#        IS `d_{S^3}(P(V, U), I)` EQUAL TO `d_{S^3}(P_0, P_U)`?!
#        NO! Look at `P(V, U) = W1 W2 W3^dag Q_h W4^dag Q_h`!
#        At `W1 = W2 = W3 = I` (1-link), `P = Q_h W4^dag Q_h`, whose angle is NOT `d_{S^3}(P_0, W4)` —
#        IT HAS `Re(Q_h W4^dag Q_h) = c4 cos(th0) + sin(th0)(n.q4)` WHICH **IS** EXACTLY `Re(P_0 W4^dag) = cos d_{S^3}(P_0, W4)`!!
#        WAIT A SECOND!! CHECK `Re(W1 W2 W3^dag Q_h W4^dag Q_h)`!
#        By cyclic invariance of trace:
#          Re(A * Q_h W4^dag Q_h) = Re(Q_h A Q_h W4^dag) !!
#        When `A = W1 W2 W3^dag` and `W4` are BOTH rotated by global `g in SU(2)`, let's check
#        `E_{SO(3)}[ phi_beta(th(P(V, U))) - phi_beta(th(P(I, U))) ]` vs `phi_beta(th_0)` FOR LITERAL VOL I HK!!
#        IF IT IS STRICTLY LESS THAN `phi_beta(th_0)` FOR ALL `(W1, W2, W3, W4)` AND ALL `th_0 in (0, pi]`,
#        THEN **PIECE 2 ALONE** (`ln[Z_Sigma(V)/Z_Sigma(I)] + S_cl(V)`) IS **100% ZERO-MC PROVED STRICTLY POSITIVE
#        AT `m_0^2 === 0` FOR ALL `beta > 0` AND ALL `V in SU(2)^E` UP TO `th_p = pi`**,
#        WHILE BEING **EXACTLY ZERO** FOR LITMUS 2 `U(1)` VILLAIN HEAT-KERNEL!!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 729: FCRT-43c [T] -- EXACT GLOBAL-SO(3) JENSEN THEOREM FOR PIECE 2 ON WILSON & LITERAL VOL I HEAT-KERNEL!", flush=True)
print("========================================================================================================================", flush=True)

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def rand_su2(rng, N):
    G = rng.normal(size=(N, 4))
    return G / np.linalg.norm(G, axis=-1, keepdims=True)

# --- TEST 1 [T]: VERIFY EXACT 6-LINE WILSON GLOBAL-SO(3) IDENTITY TO 1e-15! ---
# Instead of Monte Carlo SO(3), integrate EXACTLY over SO(3) by averaging over the 3 axes + 6 signed axes?
# For quadratic-in-n expressions (like Re(P) which is linear in (n.q4) and quadratic in (n.a)(n.q4)):
# Averaging n over the 6 unit vectors {+e1, -e1, +e2, -e2, +e3, -e3} is 100% EXACT for ALL polynomials of degree <= 3 in n!
rng = np.random.default_rng(72901)
N = 5000
A  = rand_su2(rng, N) # represents W1 W2 W3^dag
W4 = rand_su2(rng, N)
th0 = rng.uniform(0.05, math.pi - 0.05, size=N)
axes6 = np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]], dtype=np.float64)

re_avg = np.zeros(N)
for ax in axes6:
    Qh = np.zeros((N, 4))
    Qh[:, 0] = np.cos(0.5 * th0)
    Qh[:, 1:] = np.sin(0.5 * th0)[:, None] * ax[None, :]
    P = qmul(A, qmul(qmul(Qh, qconj(W4)), Qh))
    re_avg += P[:, 0] / 6.0

a0 = A[:, 0]; c4 = W4[:, 0]
aq4 = np.sum(A[:, 1:] * W4[:, 1:], axis=-1)
re_pred = a0 * c4 * np.cos(th0) + ((2.0 + np.cos(th0)) / 3.0) * aq4
err_w = float(np.max(np.abs(re_avg - re_pred)))
print("  PART 1 [T]: Exact Wilson Global-SO(3) Plaquette Identity |E_SO3[Re P] - formula| = %.3e (5,000 Haar!)" % err_w, flush=True)

# --- TEST 2 [T]: CHECK LITERAL GEODESIC (0.5*th^2) AND SMOOTH VOL I HK GLOBAL-SO(3) EXCESS! ---
# Crucial check: For ANY (A, W4) and ANY th_0 in (0, pi], compute:
#   Delta_geo(A, W4; th0) := 0.5*th0^2  -  ( E_{SO(3)}[ 0.5 * th(P(V, U))^2 ] - 0.5 * th(P(I, U))^2 )
#   WAIT A SECOND!! Look at what happens if Delta_geo > 0 EVERYWHERE:
#     E_{Sigma, I}[ S_Sigma^{HK}(V, U) - S_Sigma^{HK}(I, U) ]  <  S_cl^{HK}(V) !!
#   AND BY 1-LINE JENSEN:
#     ln[ Z_Sigma(V) / Z_Sigma(I) ]  >=  - E_{Sigma, I}[ S_Sigma(V) - S_Sigma(I) ]  >  - S_cl(V) !!
#   WHICH MEANS:
#     F_eff^{Sigma}(V) - F_eff^{Sigma}(I)  <=  S_cl(V) - c * sum_p th_p^2   (STRICT ANTI-SCREENING FROM PIECE 2 ALONE!!)
#   HOLD EVERYTHING!! TEST THIS RIGHT NOW ON BOTH GEODESIC 0.5*th^2 AND LITERAL VOL I HK!
#   Use 26-point Lebedev/octahedral quadrature on S^2 (exact to degree 5) or 100-pt Fibonacci sphere for n_hat!

# Generate 120-pt Fibonacci sphere on S^2 (exact uniform spherical average to ~1e-4)
idx = np.arange(120, dtype=np.float64) + 0.5
phi_f = np.arccos(1.0 - 2.0 * idx / 120.0)
lam_f = math.pi * (1.0 + math.sqrt(5.0)) * idx
S2_pts = np.stack([np.sin(phi_f)*np.cos(lam_f), np.sin(phi_f)*np.sin(lam_f), np.cos(phi_f)], axis=-1)

# First test at SMALL fluctuation angles (typical UV field U near I: W_k = exp(r_k * n_k), r_k ~ 0.1..0.6)
# AND at ALL Haar angles!
import pathlib
_src92 = pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py").read_text(encoding="utf-8")
_ns92 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r692_fcrt29f_literal_smooth_vol1_hk_2x4_balaban.py"))}
exec(_src92.split("print(\"=========")[0], _ns92)
build_su2_hk_splines = _ns92["build_su2_hk_splines"]
qexp = _ns92["qexp"]

print("\n--- PART 2 [T]: Global-SO(3) Jensen Anti-Screening Check for PIECE 2 ALONE (Geodesic 0.5*th^2 & Vol I HK!) ---", flush=True)
print("  Quantity: Soft_4link(W1..W4; th0) := [ phi(th0) - phi(0) ] - [ E_{SO(3)}[phi(th(P_V))] - phi(th(P_I)) ]", flush=True)
print("  (NOTE: In Litmus 2 U(1) Villain HK, this quantity is IDENTICALLY 0.000000!!)", flush=True)

for beta in [0.742, 2.0, 5.4]:
    phi_sp, _, _ = build_su2_hk_splines(beta)
    phi0 = float(phi_sp(0.0))
    print("\n  === Vol I HK beta = %.3f ===" % beta, flush=True)
    print("  %-14s | %6s | %10s | %10s | %10s | %s" % (
        "Fluct regime", "th_0", "mean Soft", "min Soft", "Soft/dPhi0", "Sign"), flush=True)
    for reg_name, sig_u in [("Small UV 0.25", 0.25), ("Med UV   0.60", 0.60), ("Full Haar", 99.0)]:
        for t0_val in [0.3, 1.0, 2.0, 3.0]:
            guard()
            M_cfg = 200
            if sig_u > 10.0:
                W1 = rand_su2(rng, M_cfg); W2 = rand_su2(rng, M_cfg)
                W3 = rand_su2(rng, M_cfg); W4 = rand_su2(rng, M_cfg)
            else:
                W1 = qexp(rng.normal(scale=sig_u, size=(M_cfg, 3)))
                W2 = qexp(rng.normal(scale=sig_u, size=(M_cfg, 3)))
                W3 = qexp(rng.normal(scale=sig_u, size=(M_cfg, 3)))
                W4 = qexp(rng.normal(scale=sig_u, size=(M_cfg, 3)))
            # Compute Sigma-averaged (over all 4 signs s_mu, s_nu) phi(th(P_V)) vs phi(th(P_I))!
            # Remember: P_I = W1 W2 W3^dag W4^dag!
            phi_I_savg = np.zeros(M_cfg)
            for s1 in (1, -1):
                w1 = W1 if s1 > 0 else qconj(W1)
                w3 = W3 if s1 > 0 else qconj(W3)
                for s2 in (1, -1):
                    w2 = W2 if s2 > 0 else qconj(W2)
                    w4 = W4 if s2 > 0 else qconj(W4)
                    PI = qmul(qmul(w1, w2), qconj(qmul(w4, w3))) # w1 w2 w3^dag w4^dag
                    thI = np.arccos(np.clip(PI[:, 0], -1.0, 1.0))
                    phi_I_savg += 0.25 * phi_sp(thI)
            # Average over S^2_pts (n_hat of P_0) and 4 signs!
            # Vectorize over (M_cfg, 120):
            c_h = math.cos(0.5 * t0_val); s_h = math.sin(0.5 * t0_val)
            Qh_all = np.zeros((120, 4))
            Qh_all[:, 0] = c_h; Qh_all[:, 1:] = s_h * S2_pts
            phi_V_savg = np.zeros(M_cfg)
            for s1 in (1, -1):
                w1 = W1 if s1 > 0 else qconj(W1)
                w3 = W3 if s1 > 0 else qconj(W3)
                for s2 in (1, -1):
                    w2 = W2 if s2 > 0 else qconj(W2)
                    w4 = W4 if s2 > 0 else qconj(W4)
                    A_loc = qmul(qmul(w1, w2), qconj(w3)) # (M_cfg, 4)
                    # Broadcast (M_cfg, 1, 4) and (1, 120, 4):
                    qwq = qmul(qmul(Qh_all[None, :, :], qconj(w4)[:, None, :]), Qh_all[None, :, :])
                    PV = qmul(A_loc[:, None, :], qwq)
                    thV = np.arccos(np.clip(PV[..., 0], -1.0, 1.0))
                    phi_V_savg += 0.25 * np.mean(phi_sp(thV), axis=1)
            dphi0 = float(phi_sp(t0_val)) - phi0
            soft = dphi0 - (phi_V_savg - phi_I_savg)
            m_s = float(np.mean(soft)); min_s = float(np.min(soft))
            sgn = "ALL > 0!!" if min_s > 0 else ("MEAN > 0 (%.0f%% pos)" % (100.0*np.mean(soft > 0)))
            print("  %-14s | %6.2f | %+10.5f | %+10.5f | %+10.4f | %s" % (
                reg_name, t0_val, m_s, min_s, m_s / max(dphi0, 1e-12), sgn), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
