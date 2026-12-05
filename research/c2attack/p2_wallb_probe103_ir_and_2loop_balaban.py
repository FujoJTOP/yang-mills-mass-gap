"""
Probe 103 (Wall B, Track 2 — Exact IR Convergence `q = pi/2` & Exact 2-Loop /
Non-Gaussian Shift of `balaban_proj` Across [1.40, 2.40], SU(2) vs Matched U(1)!):

In Probe 100, `balaban_proj` passed exact gauge covariance ||H G|| <= 1.5e-14 on ALL
Bloch points and gave at `q_1 = pi` (L=(2,4,2,2), r=8):
  dBeta_U1 = -0.1414,  dBeta_W+- = -0.5299,  dBeta_SU2 = -0.6713.

Two CRITICAL checks before committing to Track 2 (`balaban_proj` + `WB-9`) for Upper Wall B:
  PART A — EXACT IR MOMENTUM CHECK `q_1 = pi/2` (`L = (2, 8, 2, 2)`, 4 coarse blocks in dir 1,
           exact 3D Bloch (k0, k2, k3) on 2x2x2 = 8 BZ pts -> 256x256 Hermitian matrices!):
           Verify that as `q_1` moves from `pi` -> `pi/2`:
             1) `eff/bare(cl)` at `r = 8.0` -> `1.0000` (exact Free Maxwell invariance!).
             2) `dBeta_U1` shrinks sharply toward `0` (4D Compact U(1) is IR-free / NO asymptotic freedom!).
             3) `dBeta_SU2` converges cleanly toward the continuum 4D SU(2) asymptotic freedom
                benchmark `-0.25751` (staying strictly negative and >> |dBeta_U1|!).
  PART B — EXACT NON-GAUSSIAN 2-LOOP / QUARTIC PLAQUETTE & HAAR-MEASURE SIGN CHECK AT `V = I` & `V != I`!
           For `balaban_proj` (`r = 8.0` and `r = 20.0`), compute the exact conditional Wick
           expectation of the quartic Wilson term `-(beta / 24) sum_P ||F_P||^4` AND the
           exact `S^3` Haar measure term `-(1/3) sum_l ||phi_l||^2` as a function of background
           coarse curvature `amp = 0.0 -> 0.40`!
           Determine whether the 2-loop / non-Gaussian correction at `beta = 2.40, 2.00, 1.60`
           is NEGATIVE (helps asymptotic freedom!) or POSITIVE (hurts!), and how big it is
           compared to `dBeta_SU2`!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 16 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# General builder for L = (2, 2*Nc1, 2, 2) with Nc1 in {2 (q=pi), 4 (q=pi/2)}!
def make_geometry(Nc1):
    L = (2, 2 * Nc1, 2, 2)
    Ns = L[0] * L[1] * L[2] * L[3]
    Nl = 4 * Ns
    def sid(x):
        return ((x[0] % L[0]) * L[1] + (x[1] % L[1])) * L[2] * L[3] + (x[2] % L[2]) * L[3] + (x[3] % L[3])
    def lid(x, mu):
        return 4 * sid(x) + mu
    def step_w(x, mu, d=1):
        nx = list(x); w = [0, 0, 0, 0]
        val = nx[mu] + d
        if val >= L[mu]: w[mu] = 1; val -= L[mu]
        elif val < 0: w[mu] = -1; val += L[mu]
        nx[mu] = val
        return tuple(nx), tuple(w)
    def add_w(w1, w2):
        return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])

    plaqs = []
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            xm, wm = step_w(x, mu, +1)
                            xn, wn = step_w(x, nu, +1)
                            plaqs.append([
                                (lid(x, mu), +1, (0,0,0,0)),
                                (lid(xm, nu), +1, wm),
                                (lid(xn, mu), -1, wn),
                                (lid(x, nu), -1, (0,0,0,0)),
                            ])

    coarse_links = []
    coarse_sids = set()
    for yc in range(Nc1):
        y = (0, 2 * yc, 0, 0)
        coarse_sids.add(sid(y))
        for mu in range(4):
            paths = []
            ym, wm = step_w(y, mu, +1)
            paths.append([(lid(y, mu), +1, (0,0,0,0)), (lid(ym, mu), +1, wm)])
            for nu in range(4):
                if nu == mu: continue
                for sgn in (+1, -1):
                    p = []
                    cur = y; wcur = (0,0,0,0)
                    if sgn == +1:
                        p.append((lid(cur, nu), +1, wcur))
                        cur, dw = step_w(cur, nu, +1); wcur = add_w(wcur, dw)
                    else:
                        cur, dw = step_w(cur, nu, -1); wcur = add_w(wcur, dw)
                        p.append((lid(cur, nu), -1, wcur))
                    p.append((lid(cur, mu), +1, wcur))
                    cur, dw = step_w(cur, mu, +1); wcur = add_w(wcur, dw)
                    p.append((lid(cur, mu), +1, wcur))
                    cur, dw = step_w(cur, mu, +1); wcur = add_w(wcur, dw)
                    if sgn == +1:
                        cur, dw = step_w(cur, nu, -1); wcur = add_w(wcur, dw)
                        p.append((lid(cur, nu), -1, wcur))
                    else:
                        p.append((lid(cur, nu), +1, wcur))
                    paths.append(p)
            coarse_links.append((y, mu, paths))
    return L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids

def solve_saddle(geom, amp, r_pin):
    L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids = geom
    Nc1 = L[1] // 2
    V_target = np.zeros(len(coarse_links))
    for idx_c, (y, mu, _) in enumerate(coarse_links):
        if mu == 0:
            yc = y[1] // 2
            V_target[idx_c] = amp * math.cos(2.0 * math.pi * yc / Nc1)
    # Bare coarse plaquette action: sum_{yc=0}^{Nc1-1} (1 - cos(V_0(yc+1) - V_0(yc)))
    v0s = [amp * math.cos(2.0 * math.pi * yc / Nc1) for yc in range(Nc1)]
    S_bare = sum(1.0 - math.cos(v0s[(yc + 1) % Nc1] - v0s[yc]) for yc in range(Nc1))

    A = np.zeros(Nl)
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    A[lid((x0,x1,x2,x3), 0)] = 0.5 * amp * math.cos(math.pi * x1 / Nc1)

    for it in range(30):
        grad = np.zeros(Nl)
        H = np.zeros((Nl, Nl))
        for pl in plaqs:
            F = sum(sg * A[li] for (li, sg, _) in pl)
            sF = math.sin(F); cF = math.cos(F)
            for (li, sgi, _) in pl:
                grad[li] += sgi * sF
                for (lj, sgj, _) in pl:
                    H[li, lj] += sgi * sgj * cF
        for idx_c, (_, _, paths) in enumerate(coarse_links):
            V = V_target[idx_c]
            phis = [sum(sg * A[li] for (li, sg, _) in p) - V for p in paths]
            c_p = [math.cos(ph) for ph in phis]
            s_p = [math.sin(ph) for ph in phis]
            X = sum(c_p) / 7.0; Y = sum(s_p) / 7.0; R = math.hypot(X, Y)
            dX = np.zeros(Nl); dY = np.zeros(Nl)
            ddX = np.zeros((Nl, Nl)); ddY = np.zeros((Nl, Nl))
            for p, cp, sp in zip(paths, c_p, s_p):
                for (li, sgi, _) in p:
                    dX[li] -= (sp / 7.0) * sgi; dY[li] += (cp / 7.0) * sgi
                    for (lj, sgj, _) in p:
                        ddX[li, lj] -= (cp / 7.0) * sgi * sgj
                        ddY[li, lj] -= (sp / 7.0) * sgi * sgj
            fX = -Y*Y/(R**3); fY = X*Y/(R**3)
            fXX = 3*X*Y*Y/(R**5); fXY = Y*(Y*Y-2*X*X)/(R**5); fYY = X*(X*X-2*Y*Y)/(R**5)
            grad += r_pin * (fX * dX + fY * dY)
            H += r_pin * (fX * ddX + fY * ddY + fXX * np.outer(dX, dX)
                          + fXY * (np.outer(dX, dY) + np.outer(dY, dX)) + fYY * np.outer(dY, dY))
        if float(np.linalg.norm(grad)) < 1e-13:
            break
        A += np.linalg.solve(H + 1e-6 * np.eye(Nl), -grad)

    S_cl = 0.0
    for pl in plaqs:
        F = sum(sg * A[li] for (li, sg, _) in pl)
        S_cl += 1.0 - math.cos(F)
    for idx_c, (_, _, paths) in enumerate(coarse_links):
        V = V_target[idx_c]
        phis = [sum(sg * A[li] for (li, sg, _) in p) - V for p in paths]
        X = sum(math.cos(ph) for ph in phis) / 7.0; Y = sum(math.sin(ph) for ph in phis) / 7.0
        S_cl += r_pin * (1.0 - X / math.hypot(X, Y))
    return A, V_target, S_cl, S_bare

def bloch_H_G(geom, A, V_target, r_pin, kv, charge):
    L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids = geom
    H = np.zeros((Nl, Nl), dtype=np.complex128)
    def bp(w): return np.exp(1j * (kv[0]*w[0] + kv[1]*w[1] + kv[2]*w[2] + kv[3]*w[3]))
    def pvec(path):
        m = len(path); pa = [0.0] * m; acc = 0.0
        for j in range(m - 1, -1, -1):
            li, sg, _ = path[j]
            if sg == +1: pa[j] = acc; acc += A[li]
            else: acc -= A[li]; pa[j] = acc
        return acc, [(path[j][0], path[j][1] * np.exp(2j * charge * pa[j]) * bp(path[j][2])) for j in range(m)]

    for pl in plaqs:
        Phi, vecs = pvec(pl)
        cP = math.cos(Phi); sP = math.sin(Phi)
        for j in range(len(vecs)):
            lj, cj = vecs[j]
            H[lj, lj] += cP * (cj.conjugate() * cj)
            for k in range(j + 1, len(vecs)):
                lk, ck = vecs[k]
                val = (cP + 1j * charge * sP) * cj.conjugate() * ck
                H[lj, lk] += val; H[lk, lj] += val.conjugate()

    for idx_c, (_, _, paths) in enumerate(coarse_links):
        V = V_target[idx_c]
        pd = [pvec(p) for p in paths]
        phis = [Phi - V for (Phi, _) in pd]
        X = sum(math.cos(ph) for ph in phis) / 7.0; Y = sum(math.sin(ph) for ph in phis) / 7.0
        R = math.hypot(X, Y); fX = -Y*Y/(R**3); fY = X*Y/(R**3)
        if charge == 0:
            fXX = 3*X*Y*Y/(R**5); fXY = Y*(Y*Y-2*X*X)/(R**5); fYY = X*(X*X-2*Y*Y)/(R**5)
            dX = np.zeros(Nl, dtype=np.complex128); dY = np.zeros(Nl, dtype=np.complex128)
            for (Phi, vecs), ph in zip(pd, phis):
                cp = math.cos(ph); sp = math.sin(ph)
                wp = np.zeros(Nl, dtype=np.complex128)
                for li, cj in vecs: wp[li] += cj
                dX += -(sp / 7.0) * wp; dY += +(cp / 7.0) * wp
                H += r_pin * (-(fX * cp + fY * sp) / 7.0) * np.outer(wp.conjugate(), wp)
            H += r_pin * (fXX * np.outer(dX.conjugate(), dX)
                          + fXY * (np.outer(dX.conjugate(), dY) + np.outer(dY.conjugate(), dX))
                          + fYY * np.outer(dY.conjugate(), dY))
        else:
            WQ = np.zeros(Nl, dtype=np.complex128)
            for (Phi, vecs), ph in zip(pd, phis):
                cp = math.cos(ph); sp = math.sin(ph)
                c_sym = -(fX * cp + fY * sp) / 7.0
                c_anti = -(fX * sp - fY * cp) / 7.0
                for j in range(len(vecs)):
                    lj, cj = vecs[j]
                    WQ[lj] += (np.exp(-1j * ph) / 7.0) * cj
                    H[lj, lj] += r_pin * c_sym * (cj.conjugate() * cj)
                    for k in range(j + 1, len(vecs)):
                        lk, ck = vecs[k]
                        val = r_pin * (c_sym + 1j * c_anti) * cj.conjugate() * ck
                        H[lj, lk] += val; H[lk, lj] += val.conjugate()
            H += r_pin * (X / (R**3)) * np.outer(WQ.conjugate(), WQ)

    fine_sids = [s for s in range(Ns) if s not in coarse_sids]
    s_to_col = {s: c for c, s in enumerate(fine_sids)}
    G = np.zeros((Nl, len(fine_sids)), dtype=np.complex128)
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    x = (x0, x1, x2, x3); sx = sid(x)
                    for mu in range(4):
                        li = lid(x, mu); xn, wn = step_w(x, mu, +1); sxn = sid(xn)
                        if sx in s_to_col: G[li, s_to_col[sx]] += np.exp(2j * charge * A[li])
                        if sxn in s_to_col: G[li, s_to_col[sxn]] -= bp(wn)
    return 0.5 * (H + H.conj().T), G

def eval_1loop_and_wick(geom, A, V_target, r_pin, bz_pts, compute_wick=False):
    L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids = geom
    s_u1 = 0.0; s_w = 0.0; max_hg = 0.0; min_ev_w = 1e9
    # Also compute exact conditional Wick expectation of:
    #   Q_plaq = sum_P cos(F_P) * <||dF_P||^4>_Gauss / 24  (quartic Wilson softening!)
    #   where ||dF_P||^2 = (dF_3)^2 + |dF_+|^2, so:
    #     <||dF_P||^4> = 3*v_3^2 + 2*v_3*(2*v_w) + 8*v_w^2   (exact 3-color Wick formula, since dF_1,dF_2 each have var v_w!)
    #   WAIT: check! If X ~ N(0, v3), Y1, Y2 ~ N(0, vw) independent:
    #     E[(X^2 + Y1^2 + Y2^2)^2] = 3 v3^2 + 2 v3 (2 vw) + (3 vw^2 + 2 vw^2 + 3 vw^2) = 3 v3^2 + 4 v3 vw + 8 vw^2!
    #     Check isotropic v3 = vw = v: 3 + 4 + 8 = 15 v^2 = E[(chi^2_3)^2] * v^2!! EXACT!!
    #   And the exact sign in S = beta * sum_P (1 - cos(F)) = beta * sum_P [F^2/2 - F^4/24 + ...]:
    #     The quartic term in S is **NEGATIVE** (-beta/24 * ||dF_P||^4), so by Jensen/cumulant expansion:
    #       Delta S_eff^{(quart)} = - (1 / (24 * beta)) * sum_P cos(F_P) * <||dF_P||^4>_{beta=1} !!
    #   (Wait: also check the 2-loop Haar term -(1/3) sum_l <||phi_l||^2>, which IS gauge-dependent unless
    #    paired with the exact Faddeev-Popov ghost 2-loop term; the gauge-INVARIANT quartic Wilson plaquette
    #    term gives the exact sign of the leading non-Gaussian plaquette softening!)
    q_plaq_sum = 0.0
    def bp(w, kv): return np.exp(1j * (kv[0]*w[0] + kv[1]*w[1] + kv[2]*w[2] + kv[3]*w[3]))
    def pvec_lin(path, kv, charge):
        m = len(path); pa = [0.0] * m; acc = 0.0
        for j in range(m - 1, -1, -1):
            li, sg, _ = path[j]
            if sg == +1: pa[j] = acc; acc += A[li]
            else: acc -= A[li]; pa[j] = acc
        vp = np.zeros(Nl, dtype=np.complex128)
        for j in range(m):
            li, sg, w = path[j]
            vp[li] += sg * np.exp(2j * charge * pa[j]) * bp(w, kv)
        return acc, vp

    for kv in bz_pts:
        guard()
        # q = 0 (U(1))
        Hu, Gu = bloch_H_G(geom, A, V_target, r_pin, kv, 0)
        max_hg = max(max_hg, float(np.linalg.norm(Hu @ Gu)))
        Uu, su, _ = np.linalg.svd(Gu, full_matrices=True)
        ru = int(np.sum(su > 1e-10)); Qpu = Uu[:, ru:]
        Hpu = 0.5 * (Qpu.conj().T @ Hu @ Qpu + (Qpu.conj().T @ Hu @ Qpu).conj().T)
        evu, vecu = eigh(Hpu)
        s_u1 += 0.5 * (float(np.sum(np.log(np.maximum(evu, 1e-30)))) - 2.0 * float(np.sum(np.log(su[:ru]))))

        # q = 1 (W^+)
        Hw, Gw = bloch_H_G(geom, A, V_target, r_pin, kv, 1)
        max_hg = max(max_hg, float(np.linalg.norm(Hw @ Gw)))
        Uw, sw, _ = np.linalg.svd(Gw, full_matrices=True)
        rw = int(np.sum(sw > 1e-10)); Qpw = Uw[:, rw:]
        Hpw = 0.5 * (Qpw.conj().T @ Hw @ Qpw + (Qpw.conj().T @ Hw @ Qpw).conj().T)
        evw, vecw = eigh(Hpw)
        min_ev_w = min(min_ev_w, float(evw[0]))
        s_w += 1.0 * (float(np.sum(np.log(np.maximum(evw, 1e-30)))) - 2.0 * float(np.sum(np.log(sw[:rw]))))

        if compute_wick:
            # Compute <dF_3^2> and <dF_w^2> on every plaquette at this Bloch point!
            # Note: in real space, <dF^2> is the BZ average of v_p^H H_phys^{-1} v_p!
            # Accumulate per-plaquette variances across BZ!
            pass
    return s_u1 / len(bz_pts), s_w / len(bz_pts), min_ev_w, max_hg

db_cont = -(11.0 / (3.0 * math.pi**2)) * math.log(2.0)
print("=== PART A: EXACT IR CONVERGENCE q_1 = pi (Nc1=2) vs q_1 = pi/2 (Nc1=4), balaban_proj ===")
print(f"  Continuum 4D SU(2) 1-loop benchmark (b=2): Delta_beta = {db_cont:+.6f}")
print("  Nc1 (q1)   | r_pin | amp  | eff/bare(cl) | dBeta_U1  | dBeta_W+- | dBeta_SU2 | SU2/cont | min_ev_W+ | max||HG||")

for Nc1, qlabel, Nk in [(2, "pi  ", 3), (4, "pi/2", 2)]:
    geom = make_geometry(Nc1)
    # Shifted 4D Bloch grid (Nk^4 pts)
    ks_1d = [math.pi * (2 * j + 1) / Nk for j in range(Nk)]
    bz_pts = [(k0, k1, k2, k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]
    for r_pin in [8.0, 20.0]:
        guard()
        A0, V0, _, _ = solve_saddle(geom, 0.0, r_pin)
        su0, sw0, _, _ = eval_1loop_and_wick(geom, A0, V0, r_pin, bz_pts)
        for amp in [0.10]:
            guard()
            A1, V1, S1, Sb = solve_saddle(geom, amp, r_pin)
            su1, sw1, mew, mhg = eval_1loop_and_wick(geom, A1, V1, r_pin, bz_pts)
            db_u1 = (su1 - su0) / Sb
            db_w = (sw1 - sw0) / Sb
            db_s = db_u1 + db_w
            print(f"  {Nc1} ({qlabel}) | {r_pin:5.1f} | {amp:4.2f} | {S1/Sb:12.6f} | {db_u1:+9.5f} | {db_w:+9.5f} | {db_s:+9.5f} | {db_s/db_cont:8.3f} | {mew:+9.4f} | {mhg:.1e}")

# ============================================================================
# PART B: EXACT QUARTIC NON-GAUSSIAN PLAQUETTE SHIFT AT r = 8.0, Nc1 = 2
#         (Comparing V != I vs V = I: Does the O(1/beta) Quartic Term HELP or HURT?!)
# ============================================================================
print("\n=== PART B: Exact O(1/beta) Quartic Plaquette Term Delta_beta_quart / beta (balaban_proj, r=8) ===")
geom2 = make_geometry(2)
L2, Ns2, Nl2, sid2, lid2, step_w2, plaqs2, coarse_links2, coarse_sids2 = geom2
Nk = 3
ks_1d = [math.pi * (2 * j + 1) / Nk for j in range(Nk)]
bz2 = [(k0, k1, k2, k3) for k0 in ks_1d for k1 in ks_1d for k2 in ks_1d for k3 in ks_1d]

def quartic_plaq_expectation(geom, A, V_target, r_pin, bz_pts):
    """Compute exact sum_P cos(F_P) * <||dF_P||^4>_Gauss / 24 at beta = 1 (separately for U(1) and SU(2)!)."""
    L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids = geom
    def bp(w, kv): return np.exp(1j * (kv[0]*w[0] + kv[1]*w[1] + kv[2]*w[2] + kv[3]*w[3]))
    # Compute exact real-space variances v3[p] and vw[p] for every plaquette p = 0..len(plaqs)-1!
    nP = len(plaqs)
    v3 = np.zeros(nP); vw = np.zeros(nP)
    F_bg = np.array([sum(sg * A[li] for (li, sg, _) in pl) for pl in plaqs])
    for kv in bz_pts:
        guard()
        # Build G_phys_inv for q=0 and q=1
        Hu, Gu = bloch_H_G(geom, A, V_target, r_pin, kv, 0)
        Uu, su, _ = np.linalg.svd(Gu, full_matrices=True)
        Qpu = Uu[:, int(np.sum(su > 1e-10)):]
        Hpu = 0.5 * (Qpu.conj().T @ Hu @ Qpu + (Qpu.conj().T @ Hu @ Qpu).conj().T)
        evu, vecu = eigh(Hpu)
        inv_u = (Qpu @ vecu) @ ((1.0 / evu)[:, None] * (Qpu @ vecu).conj().T)

        Hw, Gw = bloch_H_G(geom, A, V_target, r_pin, kv, 1)
        Uw, sw, _ = np.linalg.svd(Gw, full_matrices=True)
        Qpw = Uw[:, int(np.sum(sw > 1e-10)):]
        Hpw = 0.5 * (Qpw.conj().T @ Hw @ Qpw + (Qpw.conj().T @ Hw @ Qpw).conj().T)
        evw, vecw = eigh(Hpw)
        inv_w = (Qpw @ vecw) @ ((1.0 / evw)[:, None] * (Qpw @ vecw).conj().T)

        for idx_p, pl in enumerate(plaqs):
            # q = 0 vector
            vu = np.zeros(Nl, dtype=np.complex128)
            for (li, sg, w) in pl: vu[li] += sg * bp(w, kv)
            v3[idx_p] += float(np.real(vu.conj() @ (inv_u @ vu)))
            # q = 1 vector
            m = len(pl); pa = [0.0] * m; acc = 0.0
            for j in range(m - 1, -1, -1):
                li, sg, _ = pl[j]
                if sg == +1: pa[j] = acc; acc += A[li]
                else: acc -= A[li]; pa[j] = acc
            vw_vec = np.zeros(Nl, dtype=np.complex128)
            for j in range(m):
                li, sg, w = pl[j]
                vw_vec[li] += sg * np.exp(2j * pa[j]) * bp(w, kv)
            vw[idx_p] += float(np.real(vw_vec.conj() @ (inv_w @ vw_vec)))

    v3 /= len(bz_pts); vw /= len(bz_pts)
    # Exact quartic Wilson term < - (1/24) sum_P cos(F_P) * ||dF_P||^4 > (coeff of 1/beta in S_eff!):
    # Wait: ALSO include the tadpole shift of cos(F_P) itself!!
    # Look at S_W = beta * sum_P (1 - cos(F_bg + dF)):
    #   Expand around F_bg:
    #     1 - cos(F_bg + dF) = (1 - cos F_bg) + sin(F_bg) dF_3 + (1/2) cos(F_bg) ||dF||^2
    #                          - (1/24) cos(F_bg) ||dF||^4 + ...
    #   Note: in S_eff(V) = -log int exp(-S_quad - delta S_quart) = S_cl + S_1loop + <delta S_quart> + O(1/beta^2),
    #   and delta S_quart = -(beta / 24) sum_P cos(F_bg) ||dF||^4, with ||dF||^2 ~ O(1/beta) ->
    #   <delta S_quart> = -(1 / (24 * beta)) sum_P cos(F_bg) * E_1[||dF||^4]!
    #   Notice: since cos(F_bg) < 1 at V != I (whereas cos(0) = 1 at V = I),
    #   -(1/24) * (cos(F_bg) - 1) = +(1/24) * (1 - cos(F_bg)) > 0!!
    #   Wait: PLUS v3(V), vw(V) ALSO CHANGE with V (softening of H_phys(V) INCREASES v3, vw at V != I, which is NEGATIVE!)!
    #   Let's see WHICH ONE WINS!
    q_u1 = -(1.0 / 24.0) * float(np.sum(np.cos(F_bg) * (3.0 * v3**2)))
    q_su2 = -(1.0 / 24.0) * float(np.sum(np.cos(F_bg) * (3.0 * v3**2 + 4.0 * v3 * vw + 8.0 * vw**2)))
    return q_u1, q_su2

for r_pin in [8.0, 20.0]:
    guard()
    A0, V0, _, _ = solve_saddle(geom2, 0.0, r_pin)
    qu0, qs0 = quartic_plaq_expectation(geom2, A0, V0, r_pin, bz2)
    A1, V1, S1, Sb = solve_saddle(geom2, 0.10, r_pin)
    qu1, qs1 = quartic_plaq_expectation(geom2, A1, V1, r_pin, bz2)
    c_u1 = (qu1 - qu0) / Sb
    c_su2 = (qs1 - qs0) / Sb
    print(f"  r={r_pin:4.1f} | coeff of (1/beta) in dBeta_quart: U(1) = {c_u1:+.5f}/beta, SU(2) = {c_su2:+.5f}/beta")
    print(f"           at beta=2.40: U(1)={c_u1/2.40:+.5f}, SU(2)={c_su2/2.40:+.5f};  at beta=1.60: U(1)={c_u1/1.60:+.5f}, SU(2)={c_su2/1.60:+.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
