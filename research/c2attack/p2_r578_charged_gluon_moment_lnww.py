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
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# TEST OF EXACT NON-ABELIAN CHARGED-GLUON SPECTRAL MOMENT INEQUALITY ON 4D SU(2) LNWW (L=2):
#   Let X(U) = dS / d_eta (the exact LNWW boundary derivative).
#   Let L_ch = sum_{e in int, a in {1, 2}} (D_{e,a}^2 - (D_{e,a} S) D_{e,a}) be the
#   self-adjoint charged-gluon (Cartan-orthogonal sigma_1, sigma_2!) Langevin generator.
#   (In Free Maxwell, Compact U(1), and Ad-APBC, the charged directions a in {1,2} DO NOT
#   EXIST => ||grad_ch X|| === 0 identically => PASSES ALL 3 LITMUS TESTS!)
#   Exact 1-line Cauchy-Schwarz / spectral-moment theorem [T] (ZERO convexity, ZERO small-field cut!):
#     Var_mu(X)  >=  Var_ch(X)  :=  (E[ ||grad_ch X||^2 ])^2 / E[ (L_ch X)^2 ]
#   Let's also compare with the FULL generator L_all (a in {1, 2, 3}) to separate:
#     - Neutral (Abelian/orbital) variance contribution (a = 3), vs
#     - Purely Non-Abelian Charged-Gluon (spin-1 paramagnetic) variance contribution (a = 1, 2)!
# =============================================================================

def qmul_s(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj_s(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qexp_a(a, eps):
    # exp(i * eps * sigma_a) for a in {1, 2, 3}: quaternion (cos(eps), ..., sin(eps) at index a)
    out = np.zeros(4, dtype=np.float64)
    out[0] = math.cos(eps)
    out[a] = math.sin(eps)
    return out

def run_charged_moment_L2(beta, eta, rng, n_therm=120, n_meas=200):
    L = 2
    phi0 = eta / L
    phiL = (math.pi - eta) / L
    d_phi = (math.pi - 2.0 * eta) / (L * L)
    k_cl2 = 12.0 * math.cos(d_phi)

    # U shape (3, 2, 2, 2, 4, 4)
    U = np.zeros((L + 1, L, L, L, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    for t in range(L + 1):
        ang = phi0 + (phiL - phi0) * (t / L)
        for k in (1, 2, 3):
            U[t, :, :, :, k, 0] = math.cos(ang)
            U[t, :, :, :, k, 3] = math.sin(ang)

    eps_mc = min(1.3, max(0.25, 1.2 / math.sqrt(beta)))

    def staple_for(t, x, y, z, mu):
        st = np.zeros(4, dtype=np.float64)
        c = [x, y, z]
        if mu == 0:
            # t in {0, 1}, spatial nu in {1, 2, 3}
            for nu in (1, 2, 3):
                cn = c.copy(); cn[nu - 1] = (cn[nu - 1] + 1) % L
                # forward: U_nu(t+1, x) * U_0(t, x+nu)^dag * U_nu(t, x)^dag
                a = U[t + 1, x, y, z, nu]
                b = qconj_s(U[t, cn[0], cn[1], cn[2], 0])
                cc = qconj_s(U[t, x, y, z, nu])
                st += qmul_s(qmul_s(a, b), cc)
                # backward (on L=2, x - nu == x + nu mod 2!):
                cm = c.copy(); cm[nu - 1] = (cm[nu - 1] - 1) % L
                a2 = qconj_s(U[t + 1, cm[0], cm[1], cm[2], nu])
                b2 = qconj_s(U[t, cm[0], cm[1], cm[2], 0])
                c2 = U[t, cm[0], cm[1], cm[2], nu]
                st += qmul_s(qmul_s(a2, b2), c2)
        else:
            # interior spatial link: t == 1, mu in {1, 2, 3}
            cm = c.copy(); cm[mu - 1] = (cm[mu - 1] + 1) % L
            # time forward (t=1 -> t=2)
            af = U[t, cm[0], cm[1], cm[2], 0]
            bf = qconj_s(U[t + 1, x, y, z, mu])
            cf = qconj_s(U[t, x, y, z, 0])
            st += qmul_s(qmul_s(af, bf), cf)
            # time backward (t=1 -> t=0)
            ab = qconj_s(U[t - 1, cm[0], cm[1], cm[2], 0])
            bb = qconj_s(U[t - 1, x, y, z, mu])
            cb = U[t - 1, x, y, z, 0]
            st += qmul_s(qmul_s(ab, bb), cb)
            # spatial nu != mu
            for nu in (1, 2, 3):
                if nu == mu: continue
                cn = c.copy(); cn[nu - 1] = (cn[nu - 1] + 1) % L
                cmn = cm.copy(); cmn[nu - 1] = (cmn[nu - 1] - 1) % L
                cnm = c.copy(); cnm[nu - 1] = (cnm[nu - 1] - 1) % L
                a = U[t, cm[0], cm[1], cm[2], nu]
                b = qconj_s(U[t, cn[0], cn[1], cn[2], mu])
                cc = qconj_s(U[t, x, y, z, nu])
                st += qmul_s(qmul_s(a, b), cc)
                a2 = qconj_s(U[t, cmn[0], cmn[1], cmn[2], nu])
                b2 = qconj_s(U[t, cnm[0], cnm[1], cnm[2], mu])
                c2 = U[t, cnm[0], cnm[1], cnm[2], nu]
                st += qmul_s(qmul_s(a2, b2), c2)
        return st

    # Dynamical links list: (t, x, y, z, mu)
    dyn_links = []
    for t in (0, 1):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    dyn_links.append((t, x, y, z, 0))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in (1, 2, 3):
                    dyn_links.append((1, x, y, z, mu))

    def sweep():
        for (t, x, y, z, mu) in dyn_links:
            S_bar = qconj_s(staple_for(t, x, y, z, mu))
            Uc = U[t, x, y, z, mu].copy()
            ac = beta * float(np.dot(Uc, S_bar))
            for _ in range(3):
                v = rng.normal(size=3) * eps_mc
                nrm = math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2])
                dU = np.array([math.cos(nrm), v[0]*math.sin(nrm)/nrm, v[1]*math.sin(nrm)/nrm, v[2]*math.sin(nrm)/nrm]) if nrm > 1e-12 else np.array([1.0, 0.0, 0.0, 0.0])
                Up = qmul_s(dU, Uc); Up /= np.linalg.norm(Up)
                ap = beta * float(np.dot(Up, S_bar))
                if ap >= ac or math.log(max(rng.random(), 1e-300)) < (ap - ac):
                    Uc = Up; ac = ap
            U[t, x, y, z, mu] = Uc

    def eval_X_and_S2():
        X = 0.0; S2 = 0.0
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    c = [x, y, z]
                    for k in (1, 2, 3):
                        ck = c.copy(); ck[k - 1] = (ck[k - 1] + 1) % L
                        # t=0: P0 = U_k(0) U_0(0, x+k) U_k(1, x)^dag U_0(0, x)^dag
                        P0 = qmul_s(qmul_s(U[0, x, y, z, k], U[0, ck[0], ck[1], ck[2], 0]),
                                    qconj_s(qmul_s(U[0, x, y, z, 0], U[1, x, y, z, k])))
                        X += (beta / L) * float(P0[3])
                        S2 += (beta / (L * L)) * float(P0[0])
                        # t=1: QL = U_k(2)^dag U_0(1, x)^dag U_k(1, x) U_0(1, x+k)
                        QL = qmul_s(qmul_s(qconj_s(U[2, x, y, z, k]), qconj_s(U[1, x, y, z, 0])),
                                    qmul_s(U[1, x, y, z, k], U[1, ck[0], ck[1], ck[2], 0]))
                        X += (beta / L) * float(QL[3])
                        S2 += (beta / (L * L)) * float(QL[0])
        return X, S2

    # Compute exact first & second derivatives D_{e,a} X, D_{e,a}^2 X, D_{e,a} S along LEFT-invariant
    # vector field U_e -> U_e * exp(i * eps * sigma_a) for a in {1, 2} (charged) and a = 3 (neutral)!
    # Note: because the Haar measure is bi-invariant, D_{e,a} = d/deps |_{eps=0} of f(U_e exp(i eps sigma_a))
    # is anti-self-adjoint on L^2(Haar) => L_a = D_{e,a}^2 - (D_{e,a} S) D_{e,a} is EXACTLY self-adjoint on L^2(mu)!
    # Check identity E[X * (-L_ch X)] === E[||grad_ch X||^2] on thermal ensemble as a built-in exact audit!
    def compute_charged_and_neutral_ops():
        X0, S2 = eval_X_and_S2()
        eps = 1e-5
        grad_ch_sq = 0.0
        L_ch_X = 0.0
        grad_all_sq = 0.0
        L_all_X = 0.0
        # NOTE: ONLY the interior spatial links U_k(t=1) and temporal links U_0(0), U_0(1) appear in X!
        # Let's differentiate over ALL 40 dynamical links (all enter X!).
        for (t, x, y, z, mu) in dyn_links:
            Uc = U[t, x, y, z, mu].copy()
            # Exact D_{e,a} S: S_local(U_e) = -beta * (U_e * staple)[0]
            # Under U_e -> U_e * exp(i eps sigma_a): d(U_e * st)[0]/deps = ((0, e_a) * (st * U_e))[0] = -(st * U_e)[a]
            # So D_{e,a} S = +beta * (st * U_e)[a]!
            st = staple_for(t, x, y, z, mu)
            stU = qmul_s(st, Uc)
            for a in (1, 2, 3):
                dS_a = beta * float(stU[a])
                U[t, x, y, z, mu] = qmul_s(Uc, qexp_a(a, eps))
                Xp, _ = eval_X_and_S2()
                U[t, x, y, z, mu] = qmul_s(Uc, qexp_a(a, -eps))
                Xm, _ = eval_X_and_S2()
                U[t, x, y, z, mu] = Uc
                dX = (Xp - Xm) / (2.0 * eps)
                d2X = (Xp - 2.0 * X0 + Xm) / (eps * eps)
                LaX = d2X - dS_a * dX
                grad_all_sq += dX * dX
                L_all_X += LaX
                if a in (1, 2):
                    grad_ch_sq += dX * dX
                    L_ch_X += LaX
        return X0, S2, grad_ch_sq, L_ch_X, grad_all_sq, L_all_X

    for _ in range(n_therm):
        sweep()

    Xs, S2s, gch, lch, gall, lall = [], [], [], [], [], []
    for _ in range(n_meas):
        for _ in range(3):
            sweep()
        x0, s2, gc, lc, ga, la = compute_charged_and_neutral_ops()
        Xs.append(x0); S2s.append(s2)
        gch.append(gc); lch.append(lc)
        gall.append(ga); lall.append(la)

    Xs = np.array(Xs); S2s = np.array(S2s)
    gch = np.array(gch); lch = np.array(lch)
    gall = np.array(gall); lall = np.array(lall)

    var_exact = float(np.var(Xs))
    # Audit integration-by-parts: E[-X * L_ch X] should equal E[grad_ch_sq]!
    ibp_lhs = float(np.mean(-Xs * lch))
    ibp_rhs = float(np.mean(gch))
    # Spectral moment lower bounds on Var(X):
    lb_ch = (float(np.mean(gch)) ** 2) / float(np.mean(lch ** 2))
    lb_all = (float(np.mean(gall)) ** 2) / float(np.mean(lall ** 2))
    # Also exact <d2S>/k2 and Var/k2:
    m2_k2 = float(np.mean(S2s)) / k_cl2
    return var_exact, lb_ch, lb_all, ibp_lhs, ibp_rhs, m2_k2, k_cl2

rng = np.random.default_rng(202612085)
eta = math.pi / 4.0
print("=====================================================================================================")
print("4D SU(2) LNWW (L=2): EXACT CHARGED-GLUON SPECTRAL MOMENT LOWER BOUND ON ANTI-SCREENING VARIANCE")
print("  Exact Theorem [T]: Var(dS/d_eta) >= Var_ch_LB := (E[||grad_ch X||^2])^2 / E[(L_ch X)^2]")
print("  (Litmus 1, 2, 3: charged directions a in {1,2} do not exist => Var_ch_LB === 0 identically!)")
print("=====================================================================================================")
print("beta | Var(X) exact | Charged LB (a=1,2) | Full LB (a=1,2,3) | Ch/Var | IBP check (LHS vs RHS) | <d2S>/k2 - ChLB/k2")
print("-" * 116)
for beta in [1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
    guard()
    ve, lch, lall, ibp_l, ibp_r, m2k, k2 = run_charged_moment_L2(beta, eta, rng, n_therm=100, n_meas=160)
    print("%4.1f | %12.4f | %18.4f | %17.4f | %5.1f%% | %9.2f vs %9.2f | %6.2f - %5.2f = %6.2f" % (
        beta, ve, lch, lall, 100.0 * lch / max(ve, 1e-12), ibp_l, ibp_r, m2k, lch / k2, m2k - lch / k2))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
