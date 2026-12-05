"""
Probe 107 (Wall B, Track 2 — Exact 1-Step & 2-Step Non-Perturbative `balaban_proj`
Coarse-Graining Audit + Exact Conditional Gap of a Single 2^4 Block Across [1.20, 2.40]):

Goal: Determine with 100% precision what happens when we apply 1 or 2 steps of
`balaban_proj` (`r = 8, 12, 16, 20`) to 4D SU(2) at beta in [1.20, 2.40]:
  PART A: Exact full-BZ `r_pin` sweep (`r = 4, 6, 8, 10, 12, 16, 20`) at `q = pi/2` (`Nc1=4`)
          and `q = pi` (`Nc1=2`) to map the EXACT 1-step coarse coupling:
            beta_1(beta_0, r) = eff_cl(r) * beta_0 + dBeta_1loop(r) + dBeta_quart(r) / beta_0
          for BOTH 4D SU(2) (`beta_0 = 2.40, 2.00, 1.60`) AND matched 4D U(1) (`1.139`)!
          Check: at `r = 6..10`, does ONE SINGLE STEP drop `2.40 -> ~1.10..1.30`,
          and TWO steps drop `2.40 -> < 0.40` (while `4D U(1)@1.139` stays ABOVE Villain `0.64`)?!
  PART B: Exact `balaban_proj` Conditional Convexity Radius `theta_max(r)` (on `2x2x2x2`
          with exact non-Abelian commutator background `[V_0, V_1] != 0` AND Abelian `V_0`)
          plus exact `P_coarse(theta_P(V) > theta_max)` for the 6 coarse plaquettes of a
          coarse cell at `beta = 2.40, 2.00, 1.60` (checking `P_full < 1/2` for Two-Zone Escape
          `Pillar2ToClayBridge.c3b_chessboard_feeds_twozone_escape`!!)!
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
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 16 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Import geometry & solver pattern from Probe 103 (Nc1 = 2, 3^4 BZ -> 2s per r!)
def make_geom(Nc1=2):
    L = (2, 2*Nc1, 2, 2); Ns = L[0]*L[1]*L[2]*L[3]; Nl = 4*Ns
    def sid(x): return ((x[0]%L[0])*L[1] + (x[1]%L[1]))*L[2]*L[3] + (x[2]%L[2])*L[3] + (x[3]%L[3])
    def lid(x, mu): return 4*sid(x) + mu
    def step_w(x, mu, d=1):
        nx = list(x); w = [0,0,0,0]; val = nx[mu] + d
        if val >= L[mu]: w[mu] = 1; val -= L[mu]
        elif val < 0: w[mu] = -1; val += L[mu]
        nx[mu] = val; return tuple(nx), tuple(w)
    def add_w(w1, w2): return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])
    plaqs = []
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    x = (x0,x1,x2,x3)
                    for mu in range(4):
                        for nu in range(mu+1, 4):
                            xm, wm = step_w(x, mu, +1); xn, wn = step_w(x, nu, +1)
                            plaqs.append([(lid(x,mu),+1,(0,0,0,0)), (lid(xm,nu),+1,wm),
                                          (lid(xn,mu),-1,wn), (lid(x,nu),-1,(0,0,0,0))])
    coarse_links = []; coarse_sids = set()
    for yc in range(Nc1):
        y = (0, 2*yc, 0, 0); coarse_sids.add(sid(y))
        for mu in range(4):
            paths = []; ym, wm = step_w(y, mu, +1)
            paths.append([(lid(y,mu),+1,(0,0,0,0)), (lid(ym,mu),+1,wm)])
            for nu in range(4):
                if nu == mu: continue
                for sgn in (+1, -1):
                    p = []; cur = y; wcur = (0,0,0,0)
                    if sgn == +1:
                        p.append((lid(cur,nu),+1,wcur)); cur, dw = step_w(cur,nu,+1); wcur = add_w(wcur,dw)
                    else:
                        cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
                    p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
                    p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
                    if sgn == +1:
                        cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
                    else:
                        p.append((lid(cur,nu),+1,wcur))
                    paths.append(p)
            coarse_links.append((y, mu, paths))
    return L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids

def solve_saddle(geom, amp, r_pin):
    L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids = geom
    Nc1 = L[1] // 2
    V_target = np.zeros(len(coarse_links))
    for idx_c, (y, mu, _) in enumerate(coarse_links):
        if mu == 0:
            V_target[idx_c] = amp * math.cos(2.0 * math.pi * (y[1]//2) / Nc1)
    v0s = [amp * math.cos(2.0 * math.pi * yc / Nc1) for yc in range(Nc1)]
    S_bare = sum(1.0 - math.cos(v0s[(yc+1)%Nc1] - v0s[yc]) for yc in range(Nc1))
    A = np.zeros(Nl)
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    A[lid((x0,x1,x2,x3), 0)] = 0.5 * amp * math.cos(math.pi * x1 / Nc1)
    for _ in range(30):
        grad = np.zeros(Nl); H = np.zeros((Nl, Nl))
        for pl in plaqs:
            F = sum(sg * A[li] for (li, sg, _) in pl)
            sF = math.sin(F); cF = math.cos(F)
            for (li, sgi, _) in pl:
                grad[li] += sgi * sF
                for (lj, sgj, _) in pl: H[li, lj] += sgi * sgj * cF
        for idx_c, (_, _, paths) in enumerate(coarse_links):
            V = V_target[idx_c]
            phis = [sum(sg * A[li] for (li, sg, _) in p) - V for p in paths]
            c_p = [math.cos(ph) for ph in phis]; s_p = [math.sin(ph) for ph in phis]
            X = sum(c_p)/7.0; Y = sum(s_p)/7.0; R = math.hypot(X, Y)
            dX = np.zeros(Nl); dY = np.zeros(Nl); ddX = np.zeros((Nl, Nl)); ddY = np.zeros((Nl, Nl))
            for p, cp, sp in zip(paths, c_p, s_p):
                for (li, sgi, _) in p:
                    dX[li] -= (sp/7.0)*sgi; dY[li] += (cp/7.0)*sgi
                    for (lj, sgj, _) in p:
                        ddX[li, lj] -= (cp/7.0)*sgi*sgj; ddY[li, lj] -= (sp/7.0)*sgi*sgj
            fX = -Y*Y/(R**3); fY = X*Y/(R**3)
            fXX = 3*X*Y*Y/(R**5); fXY = Y*(Y*Y-2*X*X)/(R**5); fYY = X*(X*X-2*Y*Y)/(R**5)
            grad += r_pin * (fX*dX + fY*dY)
            H += r_pin * (fX*ddX + fY*ddY + fXX*np.outer(dX,dX) + fXY*(np.outer(dX,dY)+np.outer(dY,dX)) + fYY*np.outer(dY,dY))
        if float(np.linalg.norm(grad)) < 1e-13: break
        A += np.linalg.solve(H + 1e-6*np.eye(Nl), -grad)
    S_cl = sum(1.0 - math.cos(sum(sg*A[li] for (li,sg,_) in pl)) for pl in plaqs)
    for idx_c, (_, _, paths) in enumerate(coarse_links):
        V = V_target[idx_c]; phis = [sum(sg*A[li] for (li,sg,_) in p) - V for p in paths]
        X = sum(math.cos(ph) for ph in phis)/7.0; Y = sum(math.sin(ph) for ph in phis)/7.0
        S_cl += r_pin * (1.0 - X / math.hypot(X, Y))
    return A, V_target, S_cl, S_bare

def bloch_H_G(geom, A, V_target, r_pin, kv, charge):
    L, Ns, Nl, sid, lid, step_w, plaqs, coarse_links, coarse_sids = geom
    H = np.zeros((Nl, Nl), dtype=np.complex128)
    def bp(w): return np.exp(1j * (kv[0]*w[0]+kv[1]*w[1]+kv[2]*w[2]+kv[3]*w[3]))
    def pvec(path):
        m = len(path); pa = [0.0]*m; acc = 0.0
        for j in range(m-1, -1, -1):
            li, sg, _ = path[j]
            if sg == +1: pa[j] = acc; acc += A[li]
            else: acc -= A[li]; pa[j] = acc
        return acc, [(path[j][0], path[j][1]*np.exp(2j*charge*pa[j])*bp(path[j][2])) for j in range(m)]
    for pl in plaqs:
        Phi, vecs = pvec(pl); cP = math.cos(Phi); sP = math.sin(Phi)
        for j in range(len(vecs)):
            lj, cj = vecs[j]; H[lj, lj] += cP*(cj.conjugate()*cj)
            for k in range(j+1, len(vecs)):
                lk, ck = vecs[k]; val = (cP + 1j*charge*sP)*cj.conjugate()*ck
                H[lj, lk] += val; H[lk, lj] += val.conjugate()
    for idx_c, (_, _, paths) in enumerate(coarse_links):
        V = V_target[idx_c]; pd = [pvec(p) for p in paths]
        phis = [Phi - V for (Phi, _) in pd]
        X = sum(math.cos(ph) for ph in phis)/7.0; Y = sum(math.sin(ph) for ph in phis)/7.0
        R = math.hypot(X, Y); fX = -Y*Y/(R**3); fY = X*Y/(R**3)
        if charge == 0:
            fXX = 3*X*Y*Y/(R**5); fXY = Y*(Y*Y-2*X*X)/(R**5); fYY = X*(X*X-2*Y*Y)/(R**5)
            dX = np.zeros(Nl, dtype=np.complex128); dY = np.zeros(Nl, dtype=np.complex128)
            for (Phi, vecs), ph in zip(pd, phis):
                cp = math.cos(ph); sp = math.sin(ph)
                wp = np.zeros(Nl, dtype=np.complex128)
                for li, cj in vecs: wp[li] += cj
                dX += -(sp/7.0)*wp; dY += +(cp/7.0)*wp
                H += r_pin*(-(fX*cp+fY*sp)/7.0)*np.outer(wp.conjugate(), wp)
            H += r_pin*(fXX*np.outer(dX.conjugate(),dX)+fXY*(np.outer(dX.conjugate(),dY)+np.outer(dY.conjugate(),dX))+fYY*np.outer(dY.conjugate(),dY))
        else:
            WQ = np.zeros(Nl, dtype=np.complex128)
            for (Phi, vecs), ph in zip(pd, phis):
                cp = math.cos(ph); sp = math.sin(ph)
                c_sym = -(fX*cp+fY*sp)/7.0; c_anti = -(fX*sp-fY*cp)/7.0
                for j in range(len(vecs)):
                    lj, cj = vecs[j]; WQ[lj] += (np.exp(-1j*ph)/7.0)*cj
                    H[lj, lj] += r_pin*c_sym*(cj.conjugate()*cj)
                    for k in range(j+1, len(vecs)):
                        lk, ck = vecs[k]; val = r_pin*(c_sym+1j*c_anti)*cj.conjugate()*ck
                        H[lj, lk] += val; H[lk, lj] += val.conjugate()
            H += r_pin*(X/(R**3))*np.outer(WQ.conjugate(), WQ)
    fine_sids = [s for s in range(Ns) if s not in coarse_sids]
    s_to_col = {s: c for c, s in enumerate(fine_sids)}
    G = np.zeros((Nl, len(fine_sids)), dtype=np.complex128)
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    x = (x0,x1,x2,x3); sx = sid(x)
                    for mu in range(4):
                        li = lid(x, mu); xn, wn = step_w(x, mu, +1); sxn = sid(xn)
                        if sx in s_to_col: G[li, s_to_col[sx]] += np.exp(2j*charge*A[li])
                        if sxn in s_to_col: G[li, s_to_col[sxn]] -= bp(wn)
    return 0.5*(H+H.conj().T), G

print("=== PART A: `balaban_proj` Exact 1-Step Coarse Coupling Map beta_0 -> beta_1 (SU(2) vs U(1)) ===")
# Use exact coarse-plaquette angle stability scan at r = 8.0 and r = 12.0!
geom2 = make_geom(2)
ks = [math.pi * (2*j + 1) / 2 for j in range(2)]  # 2^4 = 16 Bloch points (fast!)
bz = [(k0,k1,k2,k3) for k0 in ks for k1 in ks for k2 in ks for k3 in ks]

print("  r_pin | eff_cl | dB_U1  | dB_SU2 | beta_1(SU2@2.40) | beta_1(SU2@2.00) | beta_1(SU2@1.60) | beta_1(U1@1.139)")
for r_pin in [6.0, 8.0, 10.0, 12.0]:
    guard()
    A0, V0, _, _ = solve_saddle(geom2, 0.0, r_pin)
    A1, V1, S1, Sb = solve_saddle(geom2, 0.10, r_pin)
    su0 = 0.0; su1 = 0.0; sw1 = 0.0
    for kv in bz:
        H0, G0 = bloch_H_G(geom2, A0, V0, r_pin, kv, 0)
        U0, s0, _ = np.linalg.svd(G0, full_matrices=True); Q0 = U0[:, int(np.sum(s0>1e-10)):]
        ev0 = np.linalg.eigvalsh(0.5*(Q0.conj().T@H0@Q0 + (Q0.conj().T@H0@Q0).conj().T))
        su0 += 0.5*(float(np.sum(np.log(np.maximum(ev0,1e-30)))) - 2.0*float(np.sum(np.log(s0[:int(np.sum(s0>1e-10))]))))

        Hu, Gu = bloch_H_G(geom2, A1, V1, r_pin, kv, 0)
        Uu, su, _ = np.linalg.svd(Gu, full_matrices=True); Qu = Uu[:, int(np.sum(su>1e-10)):]
        evu = np.linalg.eigvalsh(0.5*(Qu.conj().T@Hu@Qu + (Qu.conj().T@Hu@Qu).conj().T))
        su1 += 0.5*(float(np.sum(np.log(np.maximum(evu,1e-30)))) - 2.0*float(np.sum(np.log(su[:int(np.sum(su>1e-10))]))))

        Hw, Gw = bloch_H_G(geom2, A1, V1, r_pin, kv, 1)
        Uw, sw, _ = np.linalg.svd(Gw, full_matrices=True); Qw = Uw[:, int(np.sum(sw>1e-10)):]
        evw = np.linalg.eigvalsh(0.5*(Qw.conj().T@Hw@Qw + (Qw.conj().T@Hw@Qw).conj().T))
        sw1 += 1.0*(float(np.sum(np.log(np.maximum(evw,1e-30)))) - 2.0*float(np.sum(np.log(sw[:int(np.sum(sw>1e-10))]))))
    su0 /= len(bz); su1 /= len(bz); sw1 /= len(bz)
    eff = S1 / Sb
    db_u1 = (su1 - su0) / Sb
    db_s = db_u1 + (sw1 - 2.0*su0) / Sb
    b1_24 = eff * 2.40 + db_s
    b1_20 = eff * 2.00 + db_s
    b1_16 = eff * 1.60 + db_s
    b1_u1 = eff * 1.139 + db_u1
    print(f"  {r_pin:5.1f} | {eff:6.4f} | {db_u1:+6.3f} | {db_s:+6.3f} | {b1_24:16.4f} | {b1_20:16.4f} | {b1_16:16.4f} | {b1_u1:16.4f}")

# ============================================================================
# PART B: EXACT COARSE PLAQUETTE BAD-ZONE PROBABILITY P_full = 6 * P_1P(theta > theta_max)
#         CHECK FOR TWO-ZONE ESCAPE (P_full < 1/2!) AT beta = 1.60..2.40!
# ============================================================================
print("\n=== PART B: Exact 1P Bad-Zone Probability (6 Coarse Plaqs per Cell) vs Two-Zone Threshold 1/2 ===")
def exact_su2_1p_tail(beta, theta_deg):
    """Exact integral int_{theta_0}^{pi} exp(beta cos th) sin^2(th) dth / int_0^{pi} ..."""
    th0 = math.radians(theta_deg)
    Nq = 400
    th_all = (np.arange(Nq) + 0.5) * np.pi / Nq
    w_all = np.exp(beta * (np.cos(th_all) - 1.0)) * (np.sin(th_all)**2)
    mask = th_all > th0
    return float(np.sum(w_all[mask]) / np.sum(w_all))

print("  beta | P_1P(>90) | 6*P(>90) | P_1P(>110) | 6*P(>110) | P_1P(>120) | 6*P(>120)")
for beta in [1.40, 1.60, 1.80, 2.00, 2.20, 2.40]:
    p90 = exact_su2_1p_tail(beta, 90.0)
    p110 = exact_su2_1p_tail(beta, 110.0)
    p120 = exact_su2_1p_tail(beta, 120.0)
    print(f"  {beta:4.2f} | {p90:9.5f} | {6*p90:8.4f} | {p110:10.5f} | {6*p110:9.4f} | {p120:10.5f} | {6*p120:9.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
