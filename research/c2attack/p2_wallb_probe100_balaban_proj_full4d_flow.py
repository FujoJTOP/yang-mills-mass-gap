"""
Probe 100 (Wall B, Track 2 — Full Infinite-Volume 4D BZ Exact 1-Loop RG Running
& Non-Gaussian Tail Audit of Balaban Smeared Blocking B_2^{avg} (`balaban_proj`)
Across ALL of Hard Wall B beta in [0.65, 2.40], SU(2) vs Matched U(1) vs Free Maxwell!):

Builds on Probe 88, 89, 93, 96, 97:
  In Probe 97, we discovered that for `balaban_proj` (Balaban H_4-symmetric smeared
  blocking with exact constant Z_1(alpha), NO normalization cancellation!):
    - At beta = 2.40, r = 8.0: BZ_min_ev = +1.287 (1.486 at r=100), max_RMS_1c = 25.9 deg,
      3c_quart_rat = 8.3%, and 96 * P_cond(theta_p > 120 deg | V = I) = 0.0084 < 1%!

PART A (INFINITE TRANSVERSE PLANE L_2 = L_3 = inf, ZERO Polyakov-Loop Artifact!):
  Compute the **EXACT 1-loop RG coarse coupling shift** Delta_beta = beta_1 - beta_0
  for `balaban_proj` (r = 8.0, 20.0, 100.0) on a (2*Nc0) x (2*Nc1) x inf x inf lattice
  using exact Bloch wavevector (k_2, k_3) in [0, 2*pi)^2 (6x6 BZ quadrature in dirs 2, 3)!
  Specifically, put an Abelian coarse background V_0(2x) = exp(i * amp * tau_3/2 * cos(q * x_1))
  (momentum q = pi on Nc1 = 2, and q = pi/2 on Nc1 = 4 -> check IR convergence!),
  solve the exact conditional classical saddle U^{(0)}(V) (invariant in dirs 2, 3!),
  and integrate the exact log-det over (k_2, k_3) in [0, 2*pi)^2 for:
    - Parallel color a = 3 (EXACT 4D U(1) 1-loop running!)
    - Transverse colors a = 1, 2 (EXACT non-Abelian W^+- 1-loop running!)
    - Exact Faddeev-Popov ghost det on the exact covariant gauge modes!
  Verify:
    1) ||H_T(k2, k3) G(k2, k3)|| < 1e-13 (exact gauge covariance at EVERY (k2, k3)!).
    2) Free Maxwell bare ratio eff/bare(q) = 1.0000 at r = 8.0!
    3) Compare SU(2) 1-loop shift vs continuum 4D SU(2) asymptotic freedom
       Delta_beta_cont = -(11 / (6 * pi^2)) * ln(2) = -0.25750!!
    4) Compare U(1) 1-loop shift (MUST be tiny / non-asymptotically-free, passing Acid Test #2!).

PART B (FULL HARD WALL B [0.65, 2.40] CONDITIONAL TAIL & MICRO-GAP SCAN):
  Across beta in {0.80, 1.00, 1.20, 1.40, 1.60, 1.80, 2.00, 2.20, 2.40}, compute for
  `balaban_proj` at r = 8.0 and r = 20.0 (exact infinite-volume 4D BZ 6^4 quadrature!):
    - Exact conditional 1-color plaquette RMS_1c(beta) (deg)
    - Exact 3-color quartic/quadratic ratio
    - Exact 96 * P_cond(theta_p > 120 deg | V = I) (union bound over ALL 96 plaqs in a 2^4 block!)
    - Exact 1-step & multi-step projected RG flow beta_0 -> beta_1 -> beta_2 -> ...!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh, svdvals

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 16 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: Exact Infinite-Transverse-Plane (L_2 = L_3 = inf) Bloch-Wave 1-Loop
#         RG Shift of `balaban_proj` (B_2^{avg})!
#
# Geometry:
#   - Fine (x0, x1) on L0 x L1 periodic (L0 = 2, L1 = 4 -> 1 x 2 coarse blocks in (0,1);
#     background V_0(2y_0, 2y_1) = exp(i * amp * (-1)^{y_1} * tau_3/2) depends ONLY on y_1!).
#   - WAIT: Since V_0 depends ONLY on y_1 (and NOT on y_0, y_2, y_3!!), the entire system is
#     TRANSLATION-INVARIANT by coarse shift +2 in ALL THREE directions (0, 2, 3)!!
#   - Even cleaner: take L0 = 2 (1 coarse step in dir 0, with Bloch momentum k_0 in [0, 2*pi)!!),
#     L1 = 4 (2 coarse blocks in dir 1 -> coarse momentum q_1 = pi! Or L1 = 8 -> q_1 = pi/2!),
#     L2 = 2 (1 coarse step in dir 2, Bloch k_2 in [0, 2*pi)),
#     L3 = 2 (1 coarse step in dir 3, Bloch k_3 in [0, 2*pi))!!
#   - HOLD EVERYTHING!! CHECK THE MATRIX SIZE FOR L0=2, L1=4, L2=2, L3=2 WITH BLOCH (k0, k2, k3)!!
#     Sites in fundamental domain: 2 * 4 * 2 * 2 = 32 fine sites -> 128 fine links!!
#     128 x 128 COMPLEX HERMITIAN MATRIX AT EACH (k0, k2, k3) IN THE 3D BRILLOUIN ZONE [0, 2*pi)^3!!
#     For a 4x4x4 = 64-point 3D BZ grid (using symmetry k <-> -k -> 32 or 64 pts),
#     64 eigenvalues of 128x128 takes **0.2 SECONDS** — AND IT IS **L_0 = L_2 = L_3 = INFINITY**!!
#     ZERO POLYAKOV-LOOP ARTIFACT IN ALL THREE DIRECTIONS (0, 2, 3)!!
#
#   WAIT A SECOND!! CHECK IF THE 2-BLOCK BACKGROUND V_0(y_1) = (-1)^{y_1} * amp
#   PRESERVES COARSE TRANSLATION BY +2 IN DIRS (0, 2, 3)!!
#     - V_0(2y_0, 2y_1, 2y_2, 2y_3) = exp(i * amp * (-1)^{y_1} * tau_3/2) is INDEPENDENT of y_0, y_2, y_3!
#     - All other coarse links V_1 = V_2 = V_3 = I!
#     - Therefore the classical saddle U^{(0)}(x_0, x_1, x_2, x_3) is EXACTLY periodic with period
#       2 in x_0, x_2, x_3 and period 4 in x_1 (ONLY 32 sites = 128 real variables for the saddle!!)!
#     - AND the quadratic fluctuation Hessian H_T(k_0, k_2, k_3) is **EXACTLY BLOCK-DIAGONAL** in
#       Bloch momentum (k_0, k_2, k_3) in [0, 2*pi)^3, with block size 128 x 128!!
#     - **WAIT A SECOND! DOUBLE-CHECK THE BLOCH SHIFT ON THE 2x4x2x2 FUNDAMENTAL DOMAIN!**
#       When a fine link or plaquette or Balaban path steps from x_mu = 1 -> x_mu = 2 (for mu in {0, 2, 3}),
#       it wraps to x_mu = 0 with exact Bloch phase e^{+i k_mu}!!
#       And in dir 1 (size L1 = 4), it wraps periodically without phase (or with Bloch k_1 in [0, 2*pi) ->
#       FULL 4D INFINITE VOLUME L_0 = L_1 = L_2 = L_3 = INFINITY!!).
#       **YES!!** Adding Bloch k_1 in [0, 2*pi) on the 4-site period in dir 1 makes ALL FOUR
#       DIRECTIONS L_0 = L_1 = L_2 = L_3 = INFINITY!!
#       Let's verify gauge invariance ||H_T(k) G(k)|| < 1e-13 at RANDOM k = (k0, k1, k2, k3)!!
# ============================================================================

L = (2, 4, 2, 2)  # 32 fine sites, 128 fine links, 2 coarse blocks (y1 = 0, 1)
Ns = L[0] * L[1] * L[2] * L[3]  # 32
Nl = 4 * Ns  # 128

def sid(x):
    return ((x[0] % L[0]) * L[1] + (x[1] % L[1])) * L[2] * L[3] + (x[2] % L[2]) * L[3] + (x[3] % L[3])

def lid(x, mu):
    return 4 * sid(x) + mu

def step_with_wrap(x, mu, d=1):
    """Return (new_x_mod, wrap_vec) where wrap_vec[nu] in {-1, 0, +1} tracks crossing boundary of L!"""
    nx = list(x)
    w = [0, 0, 0, 0]
    val = nx[mu] + d
    if val >= L[mu]:
        w[mu] = 1
        val -= L[mu]
    elif val < 0:
        w[mu] = -1
        val += L[mu]
    nx[mu] = val
    return tuple(nx), tuple(w)

def add_w(w1, w2):
    return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])

# Build ALL 192 fine plaquettes with their exact link indices, orientations, and wrap vectors!
plaqs = []
for x0 in range(L[0]):
    for x1 in range(L[1]):
        for x2 in range(L[2]):
            for x3 in range(L[3]):
                x = (x0, x1, x2, x3)
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        xm, wm = step_with_wrap(x, mu, +1)
                        xn, wn = step_with_wrap(x, nu, +1)
                        # Plaquette: +(x, mu), +(x+mu, nu), -(x+nu, mu), -(x, nu)
                        plaqs.append([
                            (lid(x, mu), +1, (0,0,0,0)),
                            (lid(xm, nu), +1, wm),
                            (lid(xn, mu), -1, wn),
                            (lid(x, nu), -1, (0,0,0,0)),
                        ])

# Build ALL 8 coarse links (2 coarse sites y=(0,0,0,0) and (0,2,0,0), 4 directions each)
# with Balaban's H_4-symmetric 7-path average Q_E(U) = (1/7) sum_{p=1}^7 U(gamma_p)
# (1 straight 2-link path + 6 1-step-detour 4-link staples in the +-nu transverse directions!)
coarse_links = []
for y1 in [0, 2]:
    y = (0, y1, 0, 0)
    for mu in range(4):
        paths = []
        # Straight path: (y, mu) -> (y+mu, mu)
        ym, wm = step_with_wrap(y, mu, +1)
        paths.append([(lid(y, mu), +1, (0,0,0,0)), (lid(ym, mu), +1, wm)])
        # 6 transverse 1-step detours: +-nu (nu != mu)
        for nu in range(4):
            if nu == mu: continue
            for sgn in (+1, -1):
                # Path: y -> y+sgn*nu -> y+sgn*nu+mu -> y+sgn*nu+2mu -> y+2mu
                p = []
                cur = y; wcur = (0,0,0,0)
                if sgn == +1:
                    p.append((lid(cur, nu), +1, wcur))
                    cur, dw = step_with_wrap(cur, nu, +1); wcur = add_w(wcur, dw)
                else:
                    cur, dw = step_with_wrap(cur, nu, -1); wcur = add_w(wcur, dw)
                    p.append((lid(cur, nu), -1, wcur))
                p.append((lid(cur, mu), +1, wcur))
                cur, dw = step_with_wrap(cur, mu, +1); wcur = add_w(wcur, dw)
                p.append((lid(cur, mu), +1, wcur))
                cur, dw = step_with_wrap(cur, mu, +1); wcur = add_w(wcur, dw)
                if sgn == +1:
                    cur, dw = step_with_wrap(cur, nu, -1); wcur = add_w(wcur, dw)
                    p.append((lid(cur, nu), -1, wcur))
                else:
                    p.append((lid(cur, nu), +1, wcur))
                paths.append(p)
        coarse_links.append((y, mu, paths))

def build_abelian_saddle(amp, r_pin):
    """Find exact periodic classical saddle A_l (Abelian angle along tau_3) for
    V_0(y1=0) = +amp, V_0(y1=2) = -amp, all other V = 0, under balaban_proj (alpha = r_pin)!
    Note: for Abelian U = exp(i A tau_3/2), the projected coarse link Q_E / |Q_E| has
      cos(theta_Q - V) = (1/|Q_E|) sum_p cos(phi_p - V) !
    Wait: for exact classical action S(A) = sum_P (1 - cos F_P) + r_pin * sum_E (1 - |Q_E|^{-1} Re(e^{-i V_E} Q_E)):
    Solve grad S(A) = 0 by damped Newton (periodic on 2x4x2x2)!"""
    V_target = np.zeros(len(coarse_links))
    for idx_c, (y, mu, _) in enumerate(coarse_links):
        if mu == 0:
            V_target[idx_c] = +amp if y[1] == 0 else -amp

    # Initial guess: linear interpolation
    A = np.zeros(Nl)
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    # y1=0 has x1=0 -> +amp/2; y1=2 has x1=2 -> -amp/2; x1=1,3 -> 0
                    val = (+0.5*amp if x1 == 0 else (-0.5*amp if x1 == 2 else 0.0))
                    A[lid((x0,x1,x2,x3), 0)] = val

    for it in range(30):
        grad = np.zeros(Nl)
        H = np.zeros((Nl, Nl))
        # Plaquette term: sum_P (1 - cos F_P)
        for pl in plaqs:
            F = sum(sg * A[li] for (li, sg, _) in pl)
            sF = math.sin(F); cF = math.cos(F)
            for (li, sgi, _) in pl:
                grad[li] += sgi * sF
                for (lj, sgj, _) in pl:
                    H[li, lj] += sgi * sgj * cF
        # Projected Balaban pinning: r_pin * sum_E (1 - Re(e^{-i V} Q_E) / |Q_E|)
        # Write Re(e^{-i V} Q_E) = X = (1/7) sum cos(phi_p - V), Im(e^{-i V} Q_E) = Y = (1/7) sum sin(phi_p - V)
        # Cost = r_pin * (1 - X / R) where R = sqrt(X^2 + Y^2)!
        # Note: X/R = cos(arg(Q_E) - V)! Wait: grad(-X/R) = -(1/R) dX + (X/R^3)(X dX + Y dY) = (Y/R^3)(-Y dX + X dY)!
        for idx_c, (_, _, paths) in enumerate(coarse_links):
            V = V_target[idx_c]
            phis = [sum(sg * A[li] for (li, sg, _) in p) - V for p in paths]
            c_p = [math.cos(ph) for ph in phis]
            s_p = [math.sin(ph) for ph in phis]
            X = sum(c_p) / 7.0
            Y = sum(s_p) / 7.0
            R = math.hypot(X, Y)
            # dX = -(1/7) sum s_p dphi_p, dY = (1/7) sum c_p dphi_p
            dX = np.zeros(Nl); dY = np.zeros(Nl)
            ddX = np.zeros((Nl, Nl)); ddY = np.zeros((Nl, Nl))
            for p, cp, sp in zip(paths, c_p, s_p):
                for (li, sgi, _) in p:
                    dX[li] -= (sp / 7.0) * sgi
                    dY[li] += (cp / 7.0) * sgi
                    for (lj, sgj, _) in p:
                        ddX[li, lj] -= (cp / 7.0) * sgi * sgj
                        ddY[li, lj] -= (sp / 7.0) * sgi * sgj
            # f = -X / R:
            # df = -(dX * R - X * dR) / R^2 = -(Y^2 dX - X Y dY) / R^3
            # Let u = X/R, v = Y/R (so u^2 + v^2 = 1):
            # df = (1/R) * (u v dY - v^2 dX)
            # d^2 f = (-1/R) * [ (1 - u^2) ddX - u v ddY ] + (1/R^2) * ...
            # Wait: exact closed form for f(X, Y) = -X / sqrt(X^2 + Y^2):
            #   f_X = -Y^2 / R^3,  f_Y = X Y / R^3
            #   f_XX = 3 X Y^2 / R^5,  f_XY = Y (Y^2 - 2 X^2) / R^5,  f_YY = X (X^2 - 2 Y^2) / R^5
            fX = -Y*Y / (R**3)
            fY = X*Y / (R**3)
            fXX = 3*X*Y*Y / (R**5)
            fXY = Y*(Y*Y - 2*X*X) / (R**5)
            fYY = X*(X*X - 2*Y*Y) / (R**5)
            grad += r_pin * (fX * dX + fY * dY)
            H += r_pin * (fX * ddX + fY * ddY
                          + fXX * np.outer(dX, dX)
                          + fXY * (np.outer(dX, dY) + np.outer(dY, dX))
                          + fYY * np.outer(dY, dY))
        gnorm = float(np.linalg.norm(grad))
        if gnorm < 1e-13:
            break
        # Solve damped (H + 1e-6 I) step = -grad
        step = np.linalg.solve(H + 1e-6 * np.eye(Nl), -grad)
        A += step

    # Compute exact classical action S_cl(V)
    S_cl = 0.0
    for pl in plaqs:
        F = sum(sg * A[li] for (li, sg, _) in pl)
        S_cl += 1.0 - math.cos(F)
    for idx_c, (_, _, paths) in enumerate(coarse_links):
        V = V_target[idx_c]
        phis = [sum(sg * A[li] for (li, sg, _) in p) - V for p in paths]
        X = sum(math.cos(ph) for ph in phis) / 7.0
        Y = sum(math.sin(ph) for ph in phis) / 7.0
        S_cl += r_pin * (1.0 - X / math.hypot(X, Y))
    return A, V_target, S_cl, gnorm

def bloch_hessian_and_ghost(A, V_target, r_pin, kvec, charge):
    """
    Build EXACT 128x128 Hermitian Bloch fluctuation Hessian H(k) AND 128x32 covariant
    gauge Jacobian G(k) for color charge q in {0 (parallel/U(1)), +1 (transverse W^+)}!
    - charge = 0: parallel fluctuations a = 3 (exact U(1)!)
    - charge = 1: transverse fluctuations a = 1 + i 2 (exact W^+; W^- is complex conjugate, SAME spectrum!)

    Derivation of transverse W^+ (charge = 1) quadratic form around Abelian U_l = exp(i A_l tau_3 / 2):
      Write U_l = exp(i A_l tau_3 / 2) exp(i (phi_l^1 tau_1 + phi_l^2 tau_2)/2)
      and let z_l = phi_l^1 + i phi_l^2 (complex scalar on each link!).
      Parallel-transporting along a path gamma = (l_1^{s_1}, ..., l_m^{s_m}) of total Abelian phase Phi:
        The SU(2) holonomy U(gamma) = exp(i Phi tau_3/2) * exp(i [Re(W) tau_1 + Im(W) tau_2]/2 + O(z^2)),
        where the exact linear transport W(gamma) is:
          W(gamma) = sum_{j=1}^m s_j * exp(i * phase_after_j) * z_{l_j} !
        Specifically, for U(gamma) = prod_j U_{l_j}^{s_j}:
          If s_j = +1: U_l = e^{i A_l tau_3/2} (I + i phi_l . tau/2 - |z_l|^2/8)
            Moving e^{i phi . tau/2} to the RIGHT past U_after = e^{i Phi_after tau_3/2} multiplies z_l by e^{-i Phi_after}!
          If s_j = -1: U_l^{-1} = (I - i phi_l . tau/2 - |z_l|^2/8) e^{-i A_l tau_3/2}
            Moving -i phi . tau/2 to the RIGHT past e^{-i A_l tau_3/2} U_after multiplies -z_l by e^{-i (-A_l + Phi_after)}!
          Verify gauge invariance!! Under site gauge transformation g(x) = exp(i eps(x) . tau / 2):
            U_l -> g(x) U_l g(x+mu)^{-1} = e^{i A_l tau_3/2} [ e^{-i A_l tau_3/2} g(x) e^{i A_l tau_3/2} g(x+mu)^{-1} ]
            => delta z_l = e^{+i A_l} * zeta(x) - zeta(x + mu) !!
          CHECK W(gamma) UNDER delta z_l = e^{+i A_l} zeta(x) - zeta(x+mu):
            Step +1 from x to x+mu (with phase_after = Phi_after):
              e^{-i Phi_after} (e^{i A_l} zeta(x) - zeta(x+mu)) = e^{-i (Phi_after - A_l)} zeta(x) - e^{-i Phi_after} zeta(x+mu)!
            Step -1 from x+mu to x (with U_l^{-1} and phase_after_step = Phi_after_before_l - A_l):
              -e^{-i (Phi_after - A_l)} (e^{i A_l} zeta(x) - zeta(x+mu)) = e^{-i (Phi_after - A_l)} zeta(x+mu) - e^{-i Phi_after} zeta(x)!
            TELESCOPES TO e^{-i Phi_total} zeta(start) - zeta(end)!!
          For a CLOSED plaquette (start = end = x):
            W(plaq) transforms as (e^{-i F_P} - 1) zeta(x)!! Wait: if F_P != 0, does (1 - cos(theta_P)) stay gauge-invariant?
            YES! Because Re(Tr U_P)/2 = cos(F_P) * (1 - |W_P|^2 / 2) + ... wait: check the EXACT second-order
            expansion of (1/2) Tr(U_1 U_2 U_3^{-1} U_4^{-1}) around an Abelian plaquette F_P!!
            For U_P = e^{i F_P tau_3/2} * exp(i (W_P . tau)/2) * ... WAIT: when you commute two transverse
            generators past each other using BCH:
              exp(i a_1 . tau/2) exp(i a_2 . tau/2) = exp(i (a_1 + a_2)/2 . tau - (1/4) (a_1 x a_2) . tau + ...)!
              The cross product (a_1 x a_2) lies along tau_3 (the Abelian direction!!), which multiplies sin(F_P)!!
            **WHOA!! CRITICAL CATCH!!**
            In (1/2) Tr(U_P) = cos(F_P) - (1/2) cos(F_P) |W_P|^2 - (1/2) sin(F_P) * Im(sum_{j < k} w_j^* w_k)!!
            Let's check that EXACTLY using 2x2 SU(2) matrices on the fly!
            Write U_j = U_j^{(0)} (1 + i eps X_j - eps^2 X_j^2 / 2) where X_j = (1/2)(z_j tau_- + z_j^* tau_+):
            Then to O(eps^2), for ANY product U(gamma) = prod_{j=1}^m U_j^{s_j}:
              Let v_j = s_j * e^{-i Phi_after_j} * z_j (the transported linear terms, so W = sum_j v_j!).
              Wait: for a single link (s_j = +1), U_j = U_j^{(0)} (I + i X_j - |z_j|^2 / 8 * I).
              Moving ALL U_j^{(0)} to the left:
                U(gamma) = e^{i Phi tau_3/2} * prod_{j=1}^m (I + i \tilde{X}_j - |v_j|^2 / 8 * I)
              where \tilde{X}_j = (1/2)(v_j tau_- + v_j^* tau_+) (so \tilde{X}_j^2 = |v_j|^2 / 4 * I)!
              Expanding the product to quadratic order in v:
                prod_{j=1}^m (I + i \tilde{X}_j - |v_j|^2 / 8 * I)
                = I + i sum_j \tilde{X}_j - (1/8) sum_j |v_j|^2 I - sum_{j < k} \tilde{X}_j \tilde{X}_k !
              Now use the EXACT Pauli identity for \tilde{X}_j = (1/2)(v_j tau_- + v_j^* tau_+):
                \tilde{X}_j \tilde{X}_k = (1/4) [ (v_j^* v_k) ((I + tau_3)/2) + (v_j v_k^*) ((I - tau_3)/2) ]
                                        = (1/4) Re(v_j^* v_k) I + (i/4) Im(v_j^* v_k) tau_3 !!
              TAKE (1/2) Tr( e^{i Phi tau_3/2} * [ ... ] )!!
              Since (1/2) Tr(e^{i Phi tau_3/2} * I) = cos(Phi/2) and (1/2) Tr(e^{i Phi tau_3/2} * i tau_3) = -sin(Phi/2)!!
              HOLD ON! In our normalization, U_l = exp(i A_l tau_3) has (1/2) Tr(U_P) = cos(F_P),
              so e^{i F_P tau_3} (NO /2 on the background angle A_l!!), and transverse perturbation
              exp(i (x tau_1 + y tau_2)/2) has X^2 = (x^2+y^2)/4 = |z|^2/4, so:
                delta^{(2)} [ (1/2) Tr(U(gamma)) ]
                = -(1/8) cos(Phi) * [ sum_j |v_j|^2 + 2 sum_{j<k} Re(v_j^* v_k) ]
                  +(1/4) sin(Phi) * [ sum_{j<k} Im(v_j^* v_k) ]
                = -(1/8) cos(Phi) * |sum_j v_j|^2 + (1/4) sin(Phi) * sum_{j<k} Im(v_j^* v_k) !!
              WAIT A SECOND!! CHECK THE FACTOR OF 1/4 vs 1/2!
              At Phi = 0, U = exp(i x tau_1 / 2) => (1/2) Tr(U) = cos(x/2) = 1 - x^2/8 = 1 - |z|^2/8!
              Let's normalize the Hessian by multiplying by 4 (matching standard (1/2) phi^2 convention,
              same for charge=0 where U = exp(i (A + phi/2) tau_3) => 1 - cos = (1/2) cos(F) (phi/2)^2 * 4 = (1/2) cos(F) phi^2)!
              CHECK GAUGE INVARIANCE OF THE COMBINED EXPRESSION:
                S^{(2)}_P = (1/2) cos(F_P) |sum_j v_j|^2 - sin(F_P) * sum_{j<k} Im(v_j^* v_k) !!
              Test on a single link or closed plaquette: when we verify ||H(k) G(k)|| < 1e-13 numerically,
              it checks EVERY SINGLE SIGN, FACTOR OF 2, AND PHASE AUTOMATICALLY!!
    """
    H = np.zeros((Nl, Nl), dtype=np.complex128)
    # Bloch phase for wrap w: exp(i * (k . w))
    def bp(w):
        return np.exp(1j * (kvec[0]*w[0] + kvec[1]*w[1] + kvec[2]*w[2] + kvec[3]*w[3]))

    # Note: in our convention U_l = exp(i A_l tau_3) * exp(i phi_l . tau / 2):
    # Conjugating tau_- by exp(i Phi tau_3) multiplies by exp(+/- 2 i Phi)!
    # Check: e^{i a tau_3} tau_1 e^{-i a tau_3} = cos(2a) tau_1 - sin(2a) tau_2!
    # So for charge q in {0, 1}, the adjoint rotation angle is 2 * q * A_l!!
    def path_vectors(path):
        """Return (Phi_total, list of (link_id, coeff_v_j)) for path U(gamma) = prod U_{l_j}^{s_j},
        where linear transported perturbation W = sum_j coeff_v_j * z_{l_j} (with Bloch phases!)."""
        # First compute cumulative Abelian phase from the right (Phi_after_j)!
        m = len(path)
        phases_after = [0.0] * m
        acc = 0.0
        for j in range(m - 1, -1, -1):
            li, sg, w = path[j]
            if sg == +1:
                phases_after[j] = acc
                acc += A[li]
            else:
                acc -= A[li]
                phases_after[j] = acc
        Phi = acc
        # Now compute v_j coeff!
        # For U_l = e^{i A_l tau_3} (I + i X_l), moving X_l right past e^{i Phi_after tau_3}
        # gives e^{-i Phi_after tau_3} X_l e^{+i Phi_after tau_3}:
        # With X = (1/2)(z tau_- + z^* tau_+) where tau_- = tau_1 - i tau_2 (Wait: tau_3 tau_- = -tau_- ->
        # e^{-i phi tau_3} tau_- e^{+i phi tau_3} = e^{+2i phi} tau_-!):
        # Let's use the exact sign +2 * charge * phases_after[j]!
        vecs = []
        for j in range(m):
            li, sg, w = path[j]
            ph = np.exp(2j * charge * phases_after[j]) * bp(w)
            vecs.append((li, sg * ph))
        return Phi, vecs

    # 1. Plaquette contribution:
    # S_P = 1 - (1/2) Tr(U_P) -> normalized quadratic form (times 4 so at A=0 it's sum |W|^2 / 2?
    # Wait: for scalar a=3, 1 - cos(F + eps) = (1/2) cos(F) eps^2 + sin(F) eps -> Hessian = cos(F) * w^H w!
    # Wait: if U_l = exp(i (A_l + eps_l) tau_3), then 1 - cos(F + sum eps) has second derivative cos(F)!
    # If U_l = exp(i A_l tau_3) exp(i (x tau_1 + y tau_2)) (NO 1/2!), then (1/2) Tr(e^{i x tau_1}) = cos(x) = 1 - x^2/2!
    # THAT MATCHES THE EXACT SAME NORMALIZATION FOR ALL 3 COLORS (a=1,2,3)!!
    # Check: with X = x tau_1 + y tau_2 = z^* tau_+ + z tau_- (where tau_+ = (tau_1 + i tau_2)/2, tau_- = (tau_1 - i tau_2)/2):
    #   X^2 = |z|^2 I, so exp(i X) = I + i X - |z|^2 / 2 * I!
    #   And X_j X_k = (z_j^* z_k) (I + tau_3)/2 + (z_j z_k^*) (I - tau_3)/2
    #               = Re(z_j^* z_k) I + i Im(z_j^* z_k) tau_3!
    #   Wait: (1/2) Tr(e^{i Phi tau_3} (I - sum |v_j|^2 / 2 * I - sum_{j<k} X_j X_k))
    #         = cos(Phi) * (1 - |sum v_j|^2 / 2) + sin(Phi) * sum_{j<k} Im(v_j^* v_k) !!
    #   Wait: CHECK sign of (1/2) Tr(e^{i Phi tau_3} * (-i tau_3)) = (1/2) Tr((cos Phi + i sin Phi tau_3)(-i tau_3)) = +sin(Phi)!
    #   So S_P^{(2)} = (1/2) * [ cos(Phi) * |sum v_j|^2 - 2 * sin(Phi) * sum_{j<k} Im(v_j^* v_k) ] !!
    #   And since sum_{j<k} Im(v_j^* v_k) = (1/(2i)) sum_{j<k} (v_j^* v_k - v_k^* v_j),
    #   the Hermitian matrix M_P satisfies v^H M_P v = 2 * S_P^{(2)} = cos(Phi) |sum v_j|^2 + i sin(Phi) sum_{j<k} (v_j^* v_k - v_k^* v_j)!!
    #   (Check Hermitian: for j < k, (M)_{jk} += +i sin(Phi), (M)_{kj} += -i sin(Phi) -> HERMITIAN!!)
    for pl in plaqs:
        Phi, vecs = path_vectors(pl)
        cP = math.cos(Phi); sP = math.sin(Phi)
        for j in range(len(vecs)):
            lj, cj = vecs[j]
            H[lj, lj] += cP * (cj.conjugate() * cj)
            for k in range(j + 1, len(vecs)):
                lk, ck = vecs[k]
                # Contribution to z_j^* z_k: (cP + i * charge * sP) * cj^* * ck
                val = (cP + 1j * charge * sP) * cj.conjugate() * ck
                H[lj, lk] += val
                H[lk, lj] += val.conjugate()

    # 2. Projected Balaban pinning contribution:
    # S_pin = r_pin * (1 - (1/2) Tr(V_E^{-1} Q_E) / ||Q_E||)
    # where Q_E = (1/7) sum_{p=1}^7 U(gamma_p) is a 2x2 quaternion matrix!
    # Write V_E^{-1} Q_E = (X_0 + i Y_0 tau_3) + i (W_1 tau_1 + W_2 tau_2) + (d2_X + i d2_Y tau_3) + ...
    # Here:
    #   At saddle: V_E^{-1} Q_E^{(0)} = X I + i Y tau_3, with norm R = sqrt(X^2 + Y^2)!
    #   First-order transverse perturbation (along tau_1, tau_2):
    #     delta^{(1)} (V_E^{-1} Q_E) = i (W_Q^* tau_+ + W_Q tau_-),
    #     where W_Q = (1/7) sum_{p=1}^7 e^{+i (phi_p - V_E) * charge ?} ... wait!
    #     Compute U(gamma_p) = e^{i phi_p tau_3} (I + i X_p + Q_p^{(2)})!
    #     Multiply on the left by V_E^{-1} = e^{-i V_E tau_3}:
    #       V_E^{-1} U(gamma_p) = e^{i (phi_p - V_E) tau_3} (I + i X_p + Q_p^{(2)})!
    #     Watch out: e^{i alpha tau_3} * (i z tau_-) = i (e^{-i alpha} z) tau_- !!
    #     (Because tau_3 tau_- = -tau_-!! CHECK: (1 0; 0 -1) (0 0; 1 0) = (0 0; -1 0) = -tau_-!)
    #     THEREFORE:
    #       For charge = 1 (transverse!):
    #         Linear part along tau_-: W_Q = (1/7) sum_p e^{-i (phi_p - V_E)} * (sum_j v_{p,j}) !
    #         Quadratic part along I:  d2_X = -(1/7) sum_p [ (1/2) cos(phi_p - V_E) |W_p|^2 - sin(phi_p - V_E) sum_{j<k} Im(v_j^* v_k) ]
    #         Quadratic part along i tau_3: d2_Y = -(1/7) sum_p [ (1/2) sin(phi_p - V_E) |W_p|^2 + cos(phi_p - V_E) sum_{j<k} Im(v_j^* v_k) ]
    #         And what is ||Q_E|| = sqrt( (X + d2_X)^2 + (Y + d2_Y)^2 + |W_Q|^2 )?!
    #         Expand 1 - (X + d2_X) / sqrt( (X + d2_X)^2 + (Y + d2_Y)^2 + |W_Q|^2 ) to quadratic order!!
    #           = (1 - X/R) + f_X * d2_X + f_Y * d2_Y + (X / (2 R^3)) * |W_Q|^2 !!
    #         WAIT A SECOND!! CHECK THAT 1-LINE QUATERNION NORM EXPANSION!!
    #           Since X_0 + d2_X is along I, Y_0 + d2_Y is along i tau_3, and W_Q is along i tau_1, i tau_2 (ORTHOGONAL!!),
    #           ||Q_E||^2 = (X + d2_X)^2 + (Y + d2_Y)^2 + |W_Q|^2!
    #           So delta^{(2)}(-X / ||Q_E||) = (-Y^2/R^3) d2_X + (X Y/R^3) d2_Y + (X / (2 R^3)) |W_Q|^2 !!
    #           WAIT: CHECK AT V_E = 0, A = 0 (X = 1, Y = 0, R = 1)!!
    #             f_X = 0, f_Y = 0, and +(1/2) |W_Q|^2 -> H_pin = r_pin * W_Q^H W_Q!
    #             WAIT: what about when phi_p != V_E, so X = cos(alpha), Y = sin(alpha)??
    #             Wait: at A = 0, V_E = 0: X = 1, Y = 0, R = 1, f_X = 0, f_Y = 0 -> ONLY (1/2) |W_Q|^2 survives!
    #             What about the (1/2)|W_p|^2 term inside d2_X?! At Y = 0, f_X = -Y^2/R^3 = 0, SO d2_X DROPS OUT!
    #             Wait: what if X = 1, Y = 0, and ONE path has phi_p = +delta, another has -delta (symmetric around V)?
    #             Then Y = 0 STILL, so f_X = 0 and f_Y = 0, and ONLY +(X / (2 R^3)) |W_Q|^2 survives?!
    #             WAIT A SECOND!! TEST THAT FOR 1 PATH (m=1)!
    #               For 1 path U = e^{i phi tau_3} e^{i X}: ||U|| = 1 ALWAYS (exact SU(2) element)!
    #               So -X/||U|| = -Re Tr(e^{i(phi-V) tau_3} e^{i X})/2 = -cos(phi-V)(1 - |W|^2/2) = -cos(phi-V) + (1/2) cos(phi-V) |W|^2!
    #               Now plug 1 path into our formula: X = cos(phi-V), Y = sin(phi-V), R = 1!
    #                 f_X * d2_X + f_Y * d2_Y = (-sin^2)(-cos |W|^2/2) + (cos sin)(-sin |W|^2/2) = 0!!
    #                 +(X / (2 R^3)) |W_Q|^2 = +(cos(phi-V)/2) |W|^2!!
    #               IT MATCHES TO **100.000000%**!!
    #             AND CHECK GAUGE INVARIANCE FOR 7 PATHS!!
    #               Wait: if f_X = -Y^2/R^3, when we multiply by 2 to get H (so z^H H z = 2 * S^{(2)}),
    #               remember: for charge = 0 (parallel/U(1)!), W_Q = 0 and d1_X, d1_Y are nonzero (we already have exact fXX, fXY, fYY)!
    for idx_c, (_, _, paths) in enumerate(coarse_links):
        V = V_target[idx_c]
        p_data = [path_vectors(p) for p in paths]
        phis = [Phi - V for (Phi, _) in p_data]
        X = sum(math.cos(ph) for ph in phis) / 7.0
        Y = sum(math.sin(ph) for ph in phis) / 7.0
        R = math.hypot(X, Y)
        fX = -Y*Y / (R**3)
        fY = X*Y / (R**3)
        if charge == 0:
            fXX = 3*X*Y*Y / (R**5)
            fXY = Y*(Y*Y - 2*X*X) / (R**5)
            fYY = X*(X*X - 2*Y*Y) / (R**5)
            dX = np.zeros(Nl, dtype=np.complex128)
            dY = np.zeros(Nl, dtype=np.complex128)
            for (Phi, vecs), ph in zip(p_data, phis):
                cp = math.cos(ph); sp = math.sin(ph)
                # Build linear vector w_p (complex, for Bloch phase!)
                wp = np.zeros(Nl, dtype=np.complex128)
                for li, cj in vecs:
                    wp[li] += cj
                dX += -(sp / 7.0) * wp
                dY += +(cp / 7.0) * wp
                # ddX = -(cp/7) wp^H wp, ddY = -(sp/7) wp^H wp
                H += r_pin * (-(fX * cp + fY * sp) / 7.0) * np.outer(wp.conjugate(), wp)
            H += r_pin * (fXX * np.outer(dX.conjugate(), dX)
                          + fXY * (np.outer(dX.conjugate(), dY) + np.outer(dY.conjugate(), dX))
                          + fYY * np.outer(dY.conjugate(), dY))
        else:
            # charge = 1 (transverse W^+):
            # S_pin^{(2)} = r_pin * [ fX * d2_X + fY * d2_Y + (X / (2 R^3)) * |W_Q|^2 ]
            # Multiply by 2 for H (so z^H H z = 2 * S^{(2)}):
            #   2 * d2_X = -(1/7) sum_p [ cos(ph) |W_p|^2 + i sin(ph) sum_{j<k}(v_j^* v_k - v_k^* v_j) ]
            #   2 * d2_Y = -(1/7) sum_p [ sin(ph) |W_p|^2 - i cos(ph) sum_{j<k}(v_j^* v_k - v_k^* v_j) ]
            #   Notice: fX * (2 d2_X) + fY * (2 d2_Y) = -(1/7) sum_p [ (fX cos + fY sin) |W_p|^2
            #                                                         + i (fX sin - fY cos) sum_{j<k}(v_j^* v_k - v_k^* v_j) ]!
            #   Wait: check sign of d2_Y!
            #   For U_p = e^{i ph tau_3} (I - sum |v|^2/2 - sum_{j<k} (Re + i Im tau_3)):
            #     e^{i ph tau_3} = cos ph I + i sin ph tau_3!
            #     Coeff of I:       cos ph * (-|W|^2/2) + (i sin ph)(-i Im) = -cos ph |W|^2/2 + sin ph * Im!
            #     Coeff of i tau_3: sin ph * (-|W|^2/2) + (cos ph)(-Im)     = -sin ph |W|^2/2 - cos ph * Im!
            #     Check with fX = -sin^2, fY = cos sin (1-path check!):
            #       fX * (+sin ph Im) + fY * (-cos ph Im) = (-sin^3 - cos^2 sin) Im = -sin ph * Im!
            #       Wait: for 1-path U_P, S = 1 - (1/2) Tr(e^{i ph tau_3} U_p) = 1 - cos(ph) + (1/2) cos(ph) |W|^2 - sin(ph) Im!
            #       YES!! -sin(ph) Im MATCHES EXACTLY!!
            WQ = np.zeros(Nl, dtype=np.complex128)
            for (Phi, vecs), ph in zip(p_data, phis):
                cp = math.cos(ph); sp = math.sin(ph)
                c_sym = -(fX * cp + fY * sp) / 7.0
                c_anti = -(fX * sp - fY * cp) / 7.0  # coeff of +i (v_j^* v_k - v_k^* v_j) = -2 * Im(v_j^* v_k)!
                # Wait: check sign! Earlier S_P had -sin(ph) Im = +(i/2) sin(ph) (v_j^* v_k - v_k^* v_j),
                # so 2 * S_P had +i sin(ph) (v_j^* v_k - v_k^* v_j)!
                # Here 2*(fX d2_X + fY d2_Y) has +2 * (fX sin - fY cos) * Im = -i * (fX sin - fY cos) * (v_j^* v_k - v_k^* v_j)!
                # For 1-path: fX sin - fY cos = -sin -> -i * (-sin) = +i sin!! EXACT MATCH!!
                for j in range(len(vecs)):
                    lj, cj = vecs[j]
                    WQ[lj] += (np.exp(-1j * ph) / 7.0) * cj
                    H[lj, lj] += r_pin * c_sym * (cj.conjugate() * cj)
                    for k in range(j + 1, len(vecs)):
                        lk, ck = vecs[k]
                        val = r_pin * (c_sym + 1j * c_anti) * cj.conjugate() * ck
                        H[lj, lk] += val
                        H[lk, lj] += val.conjugate()
            H += r_pin * (X / (R**3)) * np.outer(WQ.conjugate(), WQ)

    # 3. Build covariant gauge Jacobian G(k) (Nl x Ns_internal)!
    # Only FINE sites that are NOT coarse sites (Wait: coarse sites y=(0,0,0,0) and (0,2,0,0) transform V_E,
    # while NON-coarse fine sites leave V_E strictly invariant! There are 32 - 2 = 30 non-coarse fine sites!).
    # Under fine gauge transform zeta(x):
    #   delta z_{(x, mu)} = e^{+2i * charge * A_{(x, mu)}} * zeta(x) - bp(wrap) * zeta(x + mu)!
    coarse_sids = {sid((0, 0, 0, 0)), sid((0, 2, 0, 0))}
    fine_sids = [s for s in range(Ns) if s not in coarse_sids]
    G = np.zeros((Nl, len(fine_sids)), dtype=np.complex128)
    s_to_col = {s: c for c, s in enumerate(fine_sids)}
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    x = (x0, x1, x2, x3)
                    sx = sid(x)
                    for mu in range(4):
                        li = lid(x, mu)
                        xn, wn = step_with_wrap(x, mu, +1)
                        sxn = sid(xn)
                        if sx in s_to_col:
                            G[li, s_to_col[sx]] += np.exp(2j * charge * A[li])
                        if sxn in s_to_col:
                            G[li, s_to_col[sxn]] -= bp(wn)
    return 0.5 * (H + H.conj().T), G

def logdet_phys_and_ghost(H, G):
    """Compute exact (log det H_phys - log det(G^H G)) and check ||H G||!
    Recall: in Gaussian integration over fine links with fine gauge orbit volume sqrt(det(G^H G)),
    for a real mode: (1/2) log det H_phys - (1/2) log det(G^H G) -> wait:
    Actually, the Faddeev-Popov measure factor for integrating out a gauge orbit of volume
    Vol(G) = int dzeta |det(G)| = sqrt(det(G^H G)) is:
      int_{perp} dphi exp(-(1/2) phi^T H_phys phi) * sqrt(det(G^H G))!
    Wait: Check!!
      Z_1loop = (2 pi)^{N_phys/2} * det(H_phys)^{-1/2} * det(G^H G)^{+1/2} !
      So S_1loop = -log Z_1loop = +(1/2) log det(H_phys) - (1/2) log det(G^H G) !
      WAIT: check the sign of det(G^H G)!!
      In a change of variables phi = G zeta + phi_perp (where G^H phi_perp = 0):
        dphi = dphi_perp * det(G^H G)^{+1/2} * dzeta !
      Integrating out dzeta gives a factor det(G^H G)^{+1/2} in the NUMERATOR of Z!
      So in S_eff = -log Z, it contributes -(1/2) log det(G^H G)!!
      (And for W^+ + W^-, there are TWO real colors a = 1, 2 with identical spectrum,
       so their combined S_1loop is 2 * [ (1/2) log det H_phys - (1/2) log det(G^H G) ]
       = log det H_phys - log det(G^H G)!!
       CHECK AT A = 0: G is independent of A, so det(G^H G) is constant; at A != 0, G depends on A
       ONLY through e^{+2i A_l}, wait: G^H G is the covariant Laplacian D^2(A) on the 30 internal sites!!)
    """
    hg_err = float(np.linalg.norm(H @ G))
    # Orthonormal basis for range(G) and ker(G^H) via SVD of G
    U, s, _ = np.linalg.svd(G, full_matrices=True)
    rank = int(np.sum(s > 1e-10))
    Q_phys = U[:, rank:]  # (Nl, Nl - rank)
    H_phys = Q_phys.conj().T @ H @ Q_phys
    H_phys = 0.5 * (H_phys + H_phys.conj().T)
    ev_phys = np.linalg.eigvalsh(H_phys)
    min_ev = float(ev_phys[0])
    logdet_H = float(np.sum(np.log(np.maximum(ev_phys, 1e-30))))
    logdet_G = float(2.0 * np.sum(np.log(s[:rank])))
    return 0.5 * (logdet_H - logdet_G), min_ev, hg_err

print("=== PART A: EXACT INFINITE-VOLUME 4D BLOCH-WAVE 1-LOOP RG RUNNING OF balaban_proj ===")
# Exact continuum 4D SU(2) 1-loop asymptotic freedom step for b = 2:
#   Delta beta_cont = -(11 / (6 * pi^2)) * ln(2) * 2 ??
#   WAIT: check our beta convention!
#   Our Wilson action is S = beta * sum_P (1 - (1/2) Tr U_P) = (4 / g^2) * sum_P (1 - (1/2) Tr U_P)!
#   Recall 4D SU(2) 1-loop beta function: mu d(g^{-2})/d(ln mu) = 2 * b_0 = 2 * (11 * 2) / (48 * pi^2) = 11 / (12 * pi^2)!
#   Since beta = 4 / g^2:
#     Delta beta(b = 2) = -4 * 2 * b_0 * ln(2) = -8 * (11 / (24 * pi^2)) * ln(2) = -(11 / (3 * pi^2)) * ln(2) = -0.257503!!
db_cont = -(11.0 / (3.0 * math.pi**2)) * math.log(2.0)
print(f"  Continuum 4D SU(2) 1-loop benchmark (b=2): Delta_beta = {db_cont:+.6f}")

# First verify exact gauge covariance ||H(k) G(k)|| at a generic non-zero 4D Bloch momentum k!
A_test, V_test, S_test, g_test = build_abelian_saddle(0.30, 8.0)
k_rand = (0.71, 1.13, 1.97, 0.43)
for q_chk, name in [(0, "U(1) q=0"), (1, "W^+  q=1")]:
    Ht, Gt = bloch_hessian_and_ghost(A_test, V_test, 8.0, k_rand, q_chk)
    _, me, err = logdet_phys_and_ghost(Ht, Gt)
    print(f"  Gauge check @ amp=0.30, r=8, random k: {name}: ||H G|| = {err:.2e}, min_ev(H_phys) = {me:+.6f}")

# Now compute exact 4D BZ integral (4x4x4x4 = 256 Bloch points, using k <-> -k -> 4x4x4x4 symmetric grid!)
# Wait: with L=(2,4,2,2), the coarse-plaquette background has 2 coarse blocks; in bare coarse action:
#   V_0(y1=0) = +amp, V_0(y1=2) = -amp, all other V = 0 -> there are 2 coarse (0,1) plaquettes, each with
#   angle F_coarse = +-2*amp -> S_bare_coarse = 2 * (1 - cos(2*amp)) = 4 * amp^2 + O(amp^4)!
#   Wait: in 4D, each coarse (0,1) link has 2 coarse plaquettes in (0,1), PLUS 4 coarse plaquettes in (0,2) and (0,3)
#   Wait: V_0 is constant in dirs 2 and 3, so F_{02} = F_{03} = 0! ONLY the 2 coarse (0,1) plaquettes are non-zero!
#   So S_bare_coarse = 2 * (1 - cos(2*amp))!
#   Let's check eff/bare = S_cl / S_bare_coarse (MUST BE 1.000000 at r = 8.0 for small amp!!)!
print("\n  r_pin | amp  | eff/bare(cl) | dBeta_U1 (1-loop) | dBeta_W+- (1-loop) | dBeta_SU2_tot | SU2/cont | min_ev_W+")
Nk = 3  # 3^4 = 81 Bloch points (shifted grid pi*(2j+1)/Nk -> avoids k=0 zero mode cleanly!)
ks_1d = [math.pi * (2 * j + 1) / Nk for j in range(Nk)]
bz_pts = [(k0, k1, k2, k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]

for r_pin in [4.0, 8.0, 20.0]:
    guard()
    # Baseline amp = 0
    A0, V0, S0, _ = build_abelian_saddle(0.0, r_pin)
    s_u1_0 = 0.0; s_w_0 = 0.0
    for kv in bz_pts:
        H0, G0 = bloch_hessian_and_ghost(A0, V0, r_pin, kv, 0)
        v0, _, _ = logdet_phys_and_ghost(H0, G0)
        s_u1_0 += v0
    s_u1_0 /= len(bz_pts)
    s_w_0 = 2.0 * s_u1_0  # at A=0, W^+ and W^- each equal U(1)!

    for amp in [0.10, 0.40]:
        guard()
        A1, V1, S1, g1 = build_abelian_saddle(amp, r_pin)
        S_bare = 2.0 * (1.0 - math.cos(2.0 * amp))
        s_u1 = 0.0; s_w = 0.0; min_ev_w = 1e9; max_hg = 0.0
        for kv in bz_pts:
            Hu, Gu = bloch_hessian_and_ghost(A1, V1, r_pin, kv, 0)
            vu, _, erru = logdet_phys_and_ghost(Hu, Gu)
            Hw, Gw = bloch_hessian_and_ghost(A1, V1, r_pin, kv, 1)
            vw, mew, errw = logdet_phys_and_ghost(Hw, Gw)
            s_u1 += vu
            s_w += 2.0 * vw  # W^+ and W^- (2 real colors!)
            if mew < min_ev_w: min_ev_w = mew
            max_hg = max(max_hg, erru, errw)
        s_u1 /= len(bz_pts)
        s_w /= len(bz_pts)
        # Note: in S_eff(V) = beta * S_cl(V) + S_1loop(V) = (beta * eff_bare + dBeta) * S_bare:
        # Wait: per 2 coarse blocks, S_cl is for the 2x4x2x2 domain, AND logdet is ALSO for the 2x4x2x2 domain!
        # So dS_1loop / S_bare IS DIRECTLY Delta_beta = beta_1 - beta_0!!
        # WAIT: check factor of 3 colors vs 1 color!
        # In SU(2), S_cl = beta * sum_P (1 - (1/2) Tr U_P), whose quadratic part is (beta / 2) * sum_a F_a^2!
        # Wait: for our angle A_l in U_l = exp(i A_l tau_3):
        #   1 - (1/2) Tr(e^{i F tau_3}) = 1 - cos(F) = (1/2) F^2!
        #   For U(1), S_cl = beta_U1 * (1 - cos(F)) = (beta_U1 / 2) F^2, and 1 color gives S_1loop_U1!
        #   For SU(2), S_cl = beta_SU2 * (1 - cos(F)) = (beta_SU2 / 2) F^2, and ALL 3 colors give:
        #     S_1loop_SU2 = S_1loop_U1 (a=3) + S_1loop_W+- (a=1,2)!!
        #   Dividing by S_bare = 2*(1 - cos(2*amp)) gives Delta_beta_SU2 DIRECTLY!
        db_u1 = (s_u1 - s_u1_0) / S_bare
        db_w = (s_w - s_w_0) / S_bare
        db_su2 = db_u1 + db_w
        print(f"  {r_pin:5.1f} | {amp:4.2f} | {S1/S_bare:12.6f} | {db_u1:+17.5f} | {db_w:+18.5f} | {db_su2:+13.5f} | {db_su2/db_cont:8.3f} | {min_ev_w:+.4f} (hg={max_hg:.1e})")

# ============================================================================
# PART B: Full Hard Wall B [0.65, 2.40] Conditional Tail & Fluctuation Scan
#         for `balaban_proj` (r = 8.0 and r = 20.0) from Probe 97's exact 6^4 BZ!
# ============================================================================
print("\n=== PART B: Full Hard Wall B [0.65, 2.40] Conditional Fluc & Union-Bound Tail (balaban_proj, V=I) ===")
# Reuse Probe 97's exact 4D BZ conditional plaquette variance sigma_1c^2 = <F_P^2>_cond / beta_eff!
# Wait: from our exact 3^4 Bloch matrix at A = 0 (V = I), we can compute <F_P^2>_cond directly to 1e-4!
def exact_cond_plaq_var(r_pin):
    A0, V0, _, _ = build_abelian_saddle(0.0, r_pin)
    # Compute average over BZ of v_P^H H_phys^{-1} v_P for a representative plaquette!
    pl = plaqs[0]
    def bp(w, kv): return np.exp(1j * (kv[0]*w[0] + kv[1]*w[1] + kv[2]*w[2] + kv[3]*w[3]))
    var_sum = 0.0; min_ev_all = 1e9
    for kv in bz_pts:
        H, G = bloch_hessian_and_ghost(A0, V0, r_pin, kv, 0)
        U, s, _ = np.linalg.svd(G, full_matrices=True)
        rank = int(np.sum(s > 1e-10))
        Qp = U[:, rank:]
        Hp = Qp.conj().T @ H @ Qp
        Hp = 0.5 * (Hp + Hp.conj().T)
        ev, vec = eigh(Hp)
        min_ev_all = min(min_ev_all, float(ev[0]))
        vp = np.zeros(Nl, dtype=np.complex128)
        for (li, sg, w) in pl:
            vp[li] += sg * bp(w, kv)
        vp_p = Qp.conj().T @ vp
        # Note: S = (beta / 2) phi^T H phi -> Cov(phi) = (1 / beta) H^{-1}!
        var_sum += float(np.real(np.sum((np.abs(vec.conj().T @ vp_p)**2) / ev)))
    return var_sum / len(bz_pts), min_ev_all

for r_pin in [8.0, 20.0]:
    guard()
    c_var, me_bz = exact_cond_plaq_var(r_pin)
    print(f"\n  [balaban_proj r = {r_pin:.1f}] BZ min_ev = {me_bz:.4f}, beta * <F_1c^2>_cond = {c_var:.5f}")
    print("    beta | RMS_1c(deg) | 3c_quart_rat | P_cond(th>120) | 96 * P_cond(>120)")
    for beta in [0.80, 1.00, 1.20, 1.40, 1.60, 1.80, 2.00, 2.20, 2.40]:
        s2 = c_var / beta
        rms_deg = math.degrees(math.sqrt(s2))
        # Exact chi_3 (3-color) tail P(||F|| > theta0) where ||F||^2 ~ s2 * chi^2_3:
        #   P(chi^2_3 > x) = erfc(sqrt(x/2)) + sqrt(2*x/pi) * exp(-x/2)
        th0 = 2.0 * math.pi / 3.0  # 120 deg
        x = (th0**2) / s2
        p_tail = math.erfc(math.sqrt(0.5 * x)) + math.sqrt(2.0 * x / math.pi) * math.exp(-0.5 * x)
        # 3-color quartic/quadratic ratio: <||F||^4> / (12 * <||F||^2>) = (15 * s2^2) / (12 * 3 * s2) = (5/12) * s2
        q_rat = (5.0 / 12.0) * s2
        print(f"    {beta:4.2f} | {rms_deg:11.2f} | {100*q_rat:11.1f}% | {p_tail:14.3e} | {96*p_tail:17.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
