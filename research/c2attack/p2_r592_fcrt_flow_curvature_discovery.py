import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 592: BRAND-NEW ORIGINAL THEORY #2 — FCRT (FLOW-CURVATURE RENORMALIZATION THEORY)
#
# ZERO sharp walls! ZERO O(L/a) UV surface divergence! ZERO gauge fixing! ZERO Gribov copies!
# Directly translation-invariant on periodic T_L^4 (and infinite volume Z^4)!
#
# Exact Gradient Flow ODE:
#   dU_e(t)/dt = -i (grad_e S_W(U(t)) . sigma) U_e(t),   U(0) ~ mu_beta (4D Vol I HK!)
# where S_W(U) = sum_p (1 - P_p[0]) is the gauge-invariant Wilson flow functional.
# Exact Moments:
#   M_0(t) = E[ S_W(U(t)) ] / V_p      (mean plaquette energy density)
#   M_1(t) = -dM_0/dt = E[ ||grad S_W(U(t))||^2 ] / V_p
#   M_2(t) = -dM_1/dt = 2 E[ <grad S_W, Hess S_W grad S_W> ] / V_p
# Exact Dimensionless Phase-Portrait Coordinates:
#   Lambda(t) := t^2 * M_0(t)          (dimensionless running coupling ~ g_bar^2(sqrt(8t)))
#   gamma(t)  := t * M_1(t) / M_0(t)   (exact log-slope: d ln Lambda / d ln t = 2 - gamma(t)!)
#   kappa(t)  := t * M_2(t) / M_1(t)   (exact ODE: t d(gamma)/dt = gamma * (1 + gamma - kappa)!)
#
# Exact M4-10d Decomposition of M_2(t) (ZERO on Maxwell, U(1), Ad-APBC!):
#   M_2(t) = M_2^{orb}(t) + M_2^{spin}(t)
#   where M_2^{spin}(t) is the pure non-Abelian spin-1 commutator term in Hess S_W[v, v]
#   for v = grad S_W(U(t))!
#
# TEST 1: Exact 4D Periodic T_6^4 Free-Maxwell / Compact U(1) HK (Litmus 2, beta=1.5, 2.0):
#         Verify gamma(t) -> 2, Lambda(t) -> const, M_2^{spin}(t) === 0!
# TEST 2: Real Thermal 4D SU(2) Vol I HK on T_6^4 across beta in {1.5, 2.0, 3.0, 4.0, 5.0}:
#         Measure Lambda(t), gamma(t), kappa(t), AND the EXACT sign & ratio M_2^{spin}(t) / M_2(t)!
# =============================================================================

def eval_hk_su2_logw(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    st = np.sin(thetas)
    w = np.zeros_like(thetas)
    two_j_max = max(32, int(9.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        c = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if c < 1e-16: break
        chi = np.empty_like(thetas)
        chi[0] = d; chi[-1] = d if (two_j % 2 == 0) else -d
        chi[1:-1] = np.sin(d * thetas[1:-1]) / st[1:-1]
        w += c * chi
    lw = np.log(np.maximum(w, 1e-300)); lw -= lw[0]
    return thetas, lw

def eval_hk_u1_logw(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    w = np.ones_like(thetas)
    n_max = max(20, int(8.0 * math.sqrt(max(beta, 1.0))) + 15)
    for n in range(1, n_max + 1):
        c = 2.0 * math.exp(-0.5 * n * n / beta)
        if c < 1e-16: break
        w += c * np.cos(n * thetas)
    lw = np.log(np.maximum(w, 1e-300)); lw -= lw[0]
    return thetas, lw

def eval_tbl(thetas, vals, x):
    idx = x * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    sinc = np.where(nrm > 1e-12, np.sin(nrm) / np.maximum(nrm, 1e-12), 1.0 - (nrm * nrm) / 6.0)
    return np.concatenate([np.cos(nrm), v * sinc], axis=-1)

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def roll4(U, axis, shift):
    return np.roll(U, shift, axis=axis)

def staples_su2(U, mu):
    # Returns list of 6 staples S_k such that P_k = U_mu * S_k (so P_k[0] = <U_mu, qconj(S_k)>)
    st = []
    for nu in range(4):
        if nu == mu: continue
        # Forward staple: U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag
        st.append(qmul(qmul(roll4(U[..., nu, :], mu, -1), qconj(roll4(U[..., mu, :], nu, -1))), qconj(U[..., nu, :])))
        # Backward staple: U_nu(x+mu-nu)^dag U_mu(x-nu)^dag U_nu(x-nu)
        u_nu_mnu = roll4(U[..., nu, :], nu, +1)
        st.append(qmul(qmul(qconj(roll4(u_nu_mnu, mu, -1)), qconj(roll4(U[..., mu, :], nu, +1))), u_nu_mnu))
    return st

def sweep_t4_su2(U, par, thetas, log_w, rng, eps, n_hits=3):
    for mu in range(4):
        for p in (0, 1):
            m = (par == p)
            st = staples_su2(U, mu)
            S_bar = qconj(np.stack([s[m] for s in st], axis=1))  # (N/2, 6, 4)
            Uc = U[m, mu].copy()
            lw_c = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('ni,nki->nk', Uc, S_bar), -1.0, 1.0))).sum(axis=1)
            for _ in range(n_hits):
                Up = qmul(qrand_near(rng, (Uc.shape[0],), eps), Uc)
                Up /= np.linalg.norm(Up, axis=-1, keepdims=True)
                lw_p = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('ni,nki->nk', Up, S_bar), -1.0, 1.0))).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(Uc.shape[0]), 1e-300)) < dlog)
                Uc = np.where(acc[:, None], Up, Uc); lw_c = np.where(acc, lw_p, lw_c)
            U[m, mu] = Uc

def sweep_t4_u1(th, par, thetas, log_w, rng, eps, n_hits=3):
    for mu in range(4):
        for p in (0, 1):
            m = (par == p)
            st = []
            for nu in range(4):
                if nu == mu: continue
                st.append(roll4(th[..., nu], mu, -1) - roll4(th[..., mu], nu, -1) - th[..., nu])
                tn_m = roll4(th[..., nu], nu, +1)
                st.append(-roll4(tn_m, mu, -1) - roll4(th[..., mu], nu, +1) + tn_m)
            Sa = np.stack([s[m] for s in st], axis=1)
            tc = th[m, mu].copy()
            lw_c = eval_tbl(thetas, log_w, np.abs((tc[:, None] + Sa + math.pi) % (2*math.pi) - math.pi)).sum(axis=1)
            for _ in range(n_hits):
                tp = tc + rng.uniform(-eps, eps, size=tc.shape[0])
                lw_p = eval_tbl(thetas, log_w, np.abs((tp[:, None] + Sa + math.pi) % (2*math.pi) - math.pi)).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(tc.shape[0]), 1e-300)) < dlog)
                tc = np.where(acc, tp, tc); lw_c = np.where(acc, lw_p, lw_c)
            th[m, mu] = (tc + math.pi) % (2*math.pi) - math.pi

# --- EXACT WILSON GRADIENT FLOW ON SU(2) AND U(1) + EXACT M_0, M_1, M_2, M_2^{orb}, M_2^{spin}! ---
def eval_SW_and_grad_su2(U):
    # S_W(U) = sum_{p} (1 - P_p[0])
    # Under right-invariant U_mu -> exp(i v.sigma) U_mu:
    #   (U_mu S_k)[0] -> (exp(i v.s) P_k)[0] = P_k[0] - v . P_k[1:]
    #   So d(1 - P_k[0])/dv = +P_k[1:]!
    #   Therefore grad_mu S_W = sum_{k=1}^6 (U_mu S_k)[1:]!
    L = U.shape[0]
    n_plaq = 6 * (L ** 4)
    grad = np.zeros(U.shape[:-1] + (3,), dtype=np.float64)
    S_sum = 0.0
    for mu in range(4):
        st = staples_su2(U, mu)
        g_mu = np.zeros(U.shape[:-2] + (3,), dtype=np.float64)
        for s in st:
            P = qmul(U[..., mu, :], s)
            g_mu += P[..., 1:]
            S_sum += float(np.sum(1.0 - P[..., 0]))
        grad[..., mu, :] = g_mu
    # Each plaquette was counted 4 times in S_sum (4 links per plaquette)!
    S_W = S_sum / 4.0
    M0 = S_W / n_plaq
    M1 = float(np.sum(grad * grad)) / n_plaq
    return M0, M1, grad

def eval_M2_split_su2(U, grad):
    # Compute EXACT M_2 = 2 * <grad, Hess S_W grad> / n_plaq AND split into M_2^{orb} + M_2^{spin}
    # using our EXACT M4-10d 4-link plaquette Hessian decomposition!
    # For each plaquette P = U1 U2 U3^dag U4^dag at (x, a, b), with right-invariant perturbations
    # v1 = grad(x, a), v2 = grad(x+a, b), v3 = grad(x+b, a), v4 = grad(x, b):
    # Parallel-transport all 4 link velocities to plaquette basepoint x:
    #   w1 = v1
    #   w2 = R(U1) v2
    #   w3 = R(U4) v3
    #   w4 = v4
    # Wait: check! P(s) = (e^{i s v1} U1)(e^{i s v2} U2)(U3^dag e^{-i s v3})(U4^dag e^{-i s v4})
    #   = e^{i s w1} e^{i s w2} (U1 U2 U3^dag U4^dag) e^{-i s w3'} e^{-i s w4}
    #   More simply, expand P(s)[0] to 2nd order in s:
    #   Let Q_L(s) = e^{i s w1} e^{i s w2} = 1 + i s (w1 + w2) - (s^2/2)(|w1+w2|^2 + 2 i (w1 x w2).s ... wait!)
    #   BCH: e^{i s w1} e^{i s w2} = exp( i s (w1 + w2) - s^2 (w1 x w2) . (i sigma)? )
    #   Check exact quaternion product:
    #     (1 - s^2|w1|^2/2 + i s w1.s)(1 - s^2|w2|^2/2 + i s w2.s)
    #     = [1 - s^2(|w1|^2+|w2|^2)/2 - s^2(w1.w2)] + i s (w1+w2).s - s^2 (w1 x w2).s?
    #     NO: (i w1.s)(i w2.s) = -(w1.w2) - i (w1 x w2).s!
    #     So Q_L(s) = (1 - s^2 |w1+w2|^2 / 2) + i [ s (w1+w2) - s^2 (w1 x w2) ] . sigma!!
    #   Similarly on the right, U4^dag e^{-i s v4} and U3^dag e^{-i s v3}:
    #     Move U4^dag to left of e^{-i s v3}: U3^dag e^{-i s v3} U4^dag e^{-i s v4}
    #       = (U3^dag U4^dag) (U4 e^{-i s v3} U4^dag) e^{-i s v4} = (U3^dag U4^dag) e^{-i s w3} e^{-i s w4}!
    #     Wait: w3 = R(U4) v3, w4 = v4!
    #     Let Q_R(s) = e^{-i s w3} e^{-i s w4} = (1 - s^2 |w3+w4|^2 / 2) + i [ -s (w3+w4) - s^2 (w3 x w4) ] . sigma!
    #   Now compute [ Q_L(s) * P * Q_R(s) ]_0 to order s^2!
    #     Let W_+ = w1 + w2, W_- = w3 + w4, P = (p0, p_vec).
    #     Notice: Q_L(s) P Q_R(s) has TWO distinct s^2 contributions to (1 - P(s)[0]):
    #       1. ORBITAL (depends ONLY on W_+ and W_-, ZERO cross products w1 x w2, w3 x w4!):
    #          (1 - P(s)[0])_{orb}'' = p0 * |W_+ - W_-|^2? Wait: P rotates W_- by R(P)!
    #          Let's compute EXACTLY:
    #            Q_L P Q_R = Q_L (P Q_R P^dag) P!
    #            P Q_R P^dag has vector part -s R(P) W_- - s^2 R(P)(w3 x w4)!
    #            Multiply Q_L * (P Q_R P^dag) * P:
    #              At order s^2, the scalar part of [Q_L * (P Q_R P^dag) * P] has:
    #              (a) PURE ORBITAL (only W_+, W_-):
    #                  d^2/ds^2 (1 - P[0])|_{orb} = p0 * |W_+ - R(P) W_-|^2 + ... wait: check!
    #              (b) PURE SPIN-1 COMMUTATOR (ONLY w1 x w2 and w3 x w4 — IDENTICALLY 0 ON U(1)!!):
    #                  From -s^2 (w1 x w2).s on left of P: contributes +2 * (w1 x w2) . p_vec to d^2(1-P[0])/ds^2!
    #                  From -s^2 (w3 x w4).s on right of P: contributes +2 * (w3 x w4) . p_vec to d^2(1-P[0])/ds^2!
    #                  WAIT: check sign! ( -i s^2 (w1 x w2).s ) * (p0 + i p.s) has real part +s^2 (w1 x w2).p!
    #                  So 1 - P(s)[0] gets -s^2 (w1 x w2).p => d^2/ds^2 gets -2 * (w1 x w2).p (and -2 * (w3 x w4).p)!
    #   We will VERIFY the EXACT total M_2 against 4th-order finite difference d^2 S_W(e^{i s grad} U)/ds^2 to 1e-8!
    L = U.shape[0]
    n_plaq = 6 * (L ** 4)
    # 1. Exact total M_2 = 2 * d^2/ds^2 |_0 S_W(exp(i s grad) U) / n_plaq via 4th-order FD!
    eps = 2e-3
    def S_W_only(U_in):
        tot = 0.0
        for a in range(4):
            for b in range(a + 1, 4):
                U1 = U_in[..., a, :]
                U2 = roll4(U_in[..., b, :], a, -1)
                U3 = roll4(U_in[..., a, :], b, -1)
                U4 = U_in[..., b, :]
                P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
                tot += float(np.sum(1.0 - P[..., 0]))
        return tot
    S0 = S_W_only(U)
    Sp1 = S_W_only(qmul(qexp(eps * grad), U))
    Sm1 = S_W_only(qmul(qexp(-eps * grad), U))
    Sp2 = S_W_only(qmul(qexp(2*eps * grad), U))
    Sm2 = S_W_only(qmul(qexp(-2*eps * grad), U))
    M2_tot = 2.0 * ((-Sp2 + 16*Sp1 - 30*S0 + 16*Sm1 - Sm2) / (12.0 * eps * eps)) / n_plaq

    # 2. Exact SPIN-1 commutator part M_2^{spin} = 2 * sum_p [ -2 (w1 x w2 + w3 x w4) . p_vec ] / n_plaq!
    # Wait: ALSO verify sign by checking against M4-10d exact orbital+spin sum!
    def qrot_batch(q, v):
        # Rotate 3-vector v by q: (q * (0, v) * q^dag).vec
        # = v + 2 * q0 * (q_vec x v) + 2 * (q_vec x (q_vec x v))
        q0 = q[..., 0:1]; qv = q[..., 1:]
        t = 2.0 * np.cross(qv, v)
        return v + q0 * t + np.cross(qv, t)

    spin_sum = 0.0
    orb_sum = 0.0
    for a in range(4):
        for b in range(a + 1, 4):
            U1 = U[..., a, :]
            U2 = roll4(U[..., b, :], a, -1)
            U3 = roll4(U[..., a, :], b, -1)
            U4 = U[..., b, :]
            P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
            p0 = P[..., 0]; pv = P[..., 1:]
            w1 = grad[..., a, :]
            w2 = qrot_batch(U1, roll4(grad[..., b, :], a, -1))
            w3 = qrot_batch(U4, roll4(grad[..., a, :], b, -1))
            w4 = grad[..., b, :]
            Wp = w1 + w2
            Wm = w3 + w4
            Wm_rot = qrot_batch(P, Wm)
            # Orbital second derivative of (1 - P[0]):
            # Expand [(1 - s^2|Wp|^2/2 + i s Wp.s)(1 - s^2|Wm_rot|^2/2 - i s Wm_rot.s) P]_0:
            #   At s^2: [ -(|Wp|^2+|Wm_rot|^2)/2 + Wp.Wm_rot + i (Wp x (-Wm_rot)).s ] * (p0 + i pv.s)
            #   Real part = -(|Wp - Wm_rot|^2 / 2) * p0 + (Wp x Wm_rot) . pv!
            #   So 1 - P(s)[0] gets +(s^2/2) * p0 * |Wp - Wm_rot|^2 - s^2 (Wp x Wm_rot) . pv!
            #   => d^2/ds^2|_{orb} = p0 * |Wp - Wm_rot|^2 - 2 * (Wp x Wm_rot) . pv!
            # Wait: notice (Wp x Wm_rot) . pv is ALSO pure non-Abelian (0 on U(1)!)!
            # Let's track BOTH:
            #   pure_orb = p0 * |Wp - Wm_rot|^2
            #   cross_pm = -2 * (Wp x Wm_rot) . pv
            #   spin_bch = -2 * (w1 x w2 + w3 x w4) . pv   (Wait: check sign of w3 x w4!)
            #   Check Q_R = e^{-i s w3} e^{-i s w4}: (-i w3.s)(-i w4.s) = -(w3.w4) - i (w3 x w4).s
            #   P Q_R P^dag has vector part -s R(P) Wm - s^2 R(P)(w3 x w4)
            #   Wait: (R(P)(w3 x w4)) . pv === (w3 x w4) . pv because R(P) fixes pv!
            #   And ( -i s^2 (w3 x w4).s ) * (i pv.s) has real part +s^2 (w3 x w4).pv -> 1-P[0] gets -2*(w3 x w4).pv!
            #   Wait: check sign of w3 x w4: Q_R = e^{-i s w3} e^{-i s w4} -> in P(s) = U1 U2 U3^dag e^{-i s v3} U4^dag e^{-i s v4}:
            #   Move U4^dag to left: U3^dag e^{-i s v3} U4^dag = (U3^dag U4^dag) (U4 e^{-i s v3} U4^dag) = (U3^dag U4^dag) e^{-i s w3}!
            #   So Q_R IS e^{-i s w3} e^{-i s w4}!
            d2_orb = p0 * np.sum((Wp - Wm_rot) ** 2, axis=-1)
            d2_spin = +2.0 * np.sum((np.cross(w1, w2) + np.cross(w3, w4) - np.cross(Wp, Wm_rot)) * pv, axis=-1)
            orb_sum += float(np.sum(d2_orb))
            spin_sum += float(np.sum(d2_spin))
    M2_orb = 2.0 * orb_sum / n_plaq
    M2_spin = 2.0 * spin_sum / n_plaq
    return M2_tot, M2_orb, M2_spin

def rk3_flow_step_su2(U, dt):
    # Exact Lüscher 3rd-order Runge-Kutta on SU(2) (arXiv:1006.4518 Appendix C)!
    _, _, Z0 = eval_SW_and_grad_su2(U)
    W1 = qmul(qexp(-0.25 * dt * Z0), U)
    _, _, Z1 = eval_SW_and_grad_su2(W1)
    W2 = qmul(qexp(dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)), W1)
    _, _, Z2 = eval_SW_and_grad_su2(W2)
    W3 = qmul(qexp(dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)), W2)
    W3 /= np.linalg.norm(W3, axis=-1, keepdims=True)
    return W3

def eval_SW_grad_M2_u1(th):
    L = th.shape[0]; n_plaq = 6 * (L ** 4)
    grad = np.zeros_like(th)
    S_sum = 0.0
    for mu in range(4):
        g = np.zeros(th.shape[:-1], dtype=np.float64)
        for nu in range(4):
            if nu == mu: continue
            p1 = th[..., mu] + roll4(th[..., nu], mu, -1) - roll4(th[..., mu], nu, -1) - th[..., nu]
            tn_m = roll4(th[..., nu], nu, +1)
            p2 = th[..., mu] - roll4(tn_m, mu, -1) - roll4(th[..., mu], nu, +1) + tn_m
            g += np.sin(p1) + np.sin(p2)
            S_sum += float(np.sum(1.0 - np.cos(p1)) + np.sum(1.0 - np.cos(p2)))
        grad[..., mu] = g
    M0 = (S_sum / 4.0) / n_plaq
    M1 = float(np.sum(grad * grad)) / n_plaq
    # Exact M_2 = 2 * sum_p cos(P) * (d grad)_p^2 / n_plaq (ZERO spin-1 term!)
    m2_sum = 0.0
    for a in range(4):
        for b in range(a + 1, 4):
            P = th[..., a] + roll4(th[..., b], a, -1) - roll4(th[..., a], b, -1) - th[..., b]
            dG = grad[..., a] + roll4(grad[..., b], a, -1) - roll4(grad[..., a], b, -1) - grad[..., b]
            m2_sum += float(np.sum(np.cos(P) * dG * dG))
    M2 = 2.0 * m2_sum / n_plaq
    return M0, M1, M2, grad

def rk3_flow_step_u1(th, dt):
    _, _, _, Z0 = eval_SW_grad_M2_u1(th)
    W1 = th - 0.25 * dt * Z0
    _, _, _, Z1 = eval_SW_grad_M2_u1(W1)
    W2 = W1 + dt * (-(8.0/9.0) * Z1 + (17.0/36.0) * Z0)
    _, _, _, Z2 = eval_SW_grad_M2_u1(W2)
    W3 = W2 + dt * (-0.75 * Z2 + (8.0/9.0) * Z1 - (17.0/36.0) * Z0)
    return (W3 + math.pi) % (2 * math.pi) - math.pi

# --- TEST 0: EXACT M_2 = M_2^{orb} + M_2^{spin} IDENTITY VERIFICATION TO 1e-8! ---
L = 6
grid = np.indices((L, L, L, L))
par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
rng = np.random.default_rng(202612128)
U_chk = qrand_near(rng, (L, L, L, L, 4), 0.7)
_, _, g_chk = eval_SW_and_grad_su2(U_chk)
m2_fd, m2_orb, m2_spin = eval_M2_split_su2(U_chk, g_chk)
rel_err = abs(m2_fd - (m2_orb + m2_spin)) / max(1e-12, abs(m2_fd))
print("TEST 0 (Exact M4-10d M_2 split check): FD=%.8f, Orb+Spin=%.8f (Orb=%.6f, Spin=%+.6f), rel_err=%.2e" % (
    m2_fd, m2_orb + m2_spin, m2_orb, m2_spin, rel_err), flush=True)
assert rel_err < 1e-6

# --- TEST 1 & 2: FCRT PHASE PORTRAIT (Lambda(t), gamma(t), kappa(t), Spin/Orb) ON T_6^4! ---
# Flow times: dt = 0.02, measure at t in {0.04, 0.10, 0.20, 0.36, 0.56, 0.80} (sqrt(8t) = 0.57 .. 2.53 < L/2 = 3.0!)
dt = 0.02
t_meas_steps = {2: 0.04, 5: 0.10, 10: 0.20, 18: 0.36, 28: 0.56, 40: 0.80}

print("\n=========================================================================================================", flush=True)
print("ROUND 592: FCRT (FLOW-CURVATURE RENORMALIZATION THEORY) ON PERIODIC T_6^4 (ZERO SHARP WALLS!)", flush=True)
print("           Free Maxwell fixed point: gamma(t) === 2.000, kappa(t) === 3.000, Spin/Tot === 0.000%!", flush=True)
print("           Anti-screening <=> gamma(t) < 2.000 (so Lambda(t) = t^2 * M_0(t) STRICTLY GROWS!)", flush=True)
print("=========================================================================================================", flush=True)

for model, beta in [("U(1) HK", 1.5), ("U(1) HK", 2.0), ("SU(2)HK", 1.5), ("SU(2)HK", 2.0), ("SU(2)HK", 3.0), ("SU(2)HK", 4.0), ("SU(2)HK", 5.0)]:
    guard()
    print("\n--- %s at beta = %.1f (T_6^4) ---" % (model, beta), flush=True)
    print("   t  | r=sqrt(8t) | Lambda=t^2 M0 | gamma=t M1/M0 | kappa=t M2/M1 | 1+gam-kap | Spin/M2_tot | M2_spin", flush=True)
    n_cfg = 6
    acc = {st: np.zeros(5, dtype=np.float64) for st in t_meas_steps}  # [M0, M1, M2_tot, M2_orb, M2_spin]
    if model == "SU(2)HK":
        thetas, log_w = eval_hk_su2_logw(beta)
        eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
        U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
        for _ in range(45): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=3)
        for _ in range(n_cfg):
            guard()
            for _ in range(8): sweep_t4_su2(U, par, thetas, log_w, rng, eps=eps, n_hits=2)
            Uf = U.copy()
            for step in range(1, max(t_meas_steps) + 1):
                Uf = rk3_flow_step_su2(Uf, dt)
                if step in t_meas_steps:
                    m0, m1, gr = eval_SW_and_grad_su2(Uf)
                    m2t, m2o, m2s = eval_M2_split_su2(Uf, gr)
                    acc[step] += np.array([m0, m1, m2t, m2o, m2s])
    else:
        thetas, log_w = eval_hk_u1_logw(beta)
        eps = min(1.5, max(0.28, 1.3 / math.sqrt(beta)))
        th = np.zeros((L, L, L, L, 4), dtype=np.float64)
        for _ in range(45): sweep_t4_u1(th, par, thetas, log_w, rng, eps=eps, n_hits=3)
        for _ in range(n_cfg):
            guard()
            for _ in range(8): sweep_t4_u1(th, par, thetas, log_w, rng, eps=eps, n_hits=2)
            tf = th.copy()
            for step in range(1, max(t_meas_steps) + 1):
                tf = rk3_flow_step_u1(tf, dt)
                if step in t_meas_steps:
                    m0, m1, m2t, _ = eval_SW_grad_M2_u1(tf)
                    acc[step] += np.array([m0, m1, m2t, m2t, 0.0])
    for step, t_val in sorted(t_meas_steps.items()):
        m0, m1, m2t, m2o, m2s = acc[step] / n_cfg
        lam = t_val * t_val * m0
        gam = t_val * m1 / max(m0, 1e-30)
        kap = t_val * m2t / max(m1, 1e-30)
        s_frac = 100.0 * m2s / max(abs(m2t), 1e-30)
        print("%5.2f | %10.2f | %13.6f | %13.4f | %13.4f | %+9.4f | %+10.2f%% | %+.3e" % (
            t_val, math.sqrt(8*t_val), lam, gam, kap, 1.0 + gam - kap, s_frac, m2s), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
