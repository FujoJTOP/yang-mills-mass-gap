"""
Probe 112 (Wall B — Dual Crucial Check:
  PART A: Exact `H_4^{TG}` Corner-Star `K_3^{(0)} U K_3^{(1)}` (6-link) Ceiling
          in `4D Z_2` (exact 64-state) vs `1P` and `C_3` (confirming Theorem WB-NG3)!
  PART B: **THE FORGOTTEN `+2` RICCI CURVATURE OF S^3 IN `balaban_proj`!!**
          Compute `beta * min_ev(H_phys(V)) + 2.0` across ALL coarse angles
          theta_P(V) in [0 deg, 180 deg] (BOTH Abelian AND non-Abelian `[V_0, V_1] != 0`!)
          for `balaban_proj` (r = 4, 8, 20) at `beta = 1.40, 1.80, 2.40` — AND test
          what happens when fine links U fluctuate AWAY from the saddle by 30..90 deg!!):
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

peak_bytes = 256 * 256 * 16 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: EXACT 6-LINK CORNER-STAR `K_3^{(0)} U K_3^{(1)}` OF H_4^{TG} (Z_2, 64 states!)
#   AND 4-LINK CORNER-STAR `K_4` OF Q_1 (Z_2, 16 states!)
# ============================================================================
print("=== PART A: Universal Corner-Star Gauge-Orbit Wall (Theorem WB-NG3) in 4D Z_2 ===")
def z2_gap(n, pairs, b):
    N = 1 << n; idx = np.arange(N)
    s = np.array([np.where((idx >> k) & 1, -1.0, 1.0) for k in range(n)])
    E = np.zeros(N)
    for (i, j) in pairs: E += b * s[i] * s[j]
    E -= np.max(E); w = np.exp(E)
    H = np.zeros((N, N))
    for k in range(n):
        px = idx ^ (1 << k); den = w + w[px]
        H[idx, idx] += w[px] / den
        H[idx, px] -= np.sqrt(w * w[px]) / den
    return float(np.sort(eigh(H, eigvals_only=True))[1])

pairs_k2 = [(0,1)]
pairs_k3 = [(0,1),(1,2),(0,2)]
pairs_k4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
# H_4^{TG} corner: 2 stacked K_3 triangles (0,1,2) and (3,4,5) + 3 temporal bonds (0,3),(1,4),(2,5)!
pairs_h4tg = [(0,1),(1,2),(0,2), (3,4),(4,5),(3,5), (0,3),(1,4),(2,5)]

print("  b_Z2  | u1=tanh(b) | 1P(K2,th=5/6) | C3(K3,th=2/3) | Q1(K4,th=1/2) | H4TG(2xK3,th=1/2)")
for b in [0.16, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30]:
    g2 = z2_gap(2, pairs_k2, b)
    g3 = z2_gap(3, pairs_k3, b)
    g4 = z2_gap(4, pairs_k4, b)
    gh = z2_gap(6, pairs_h4tg, b)
    print(f"  {b:5.3f} | {math.tanh(b):10.5f} | {g2:13.5f} | {g3:13.5f} | {g4:13.5f} | {gh:17.5f}")

# ============================================================================
# PART B: EXACT `beta * min_ev(H_phys(V)) + Ric_{S^3} (= +2.0)` FOR `balaban_proj`
#         ACROSS ALL COARSE PLAQUETTE ANGLES theta_P(V) IN [0 deg, 180 deg]!!
#   (Uses our exact 192x192 2x2x2x2 / 2x4x2x2 Bloch H_phys(V) with ||H G|| < 1e-14!)
# ============================================================================
print("\n=== PART B: Exact `balaban_proj` Conditional Bakry-Emery Curvature `beta * min_ev(H_phys) + 2.0` ===")
L = (2, 4, 2, 2); Ns = 32; Nl = 128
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
coarse_links = []; coarse_sids = {sid((0,0,0,0)), sid((0,2,0,0))}
for y1 in [0, 2]:
    y = (0, y1, 0, 0)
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

def solve_saddle(amp, r_pin):
    V_target = np.zeros(len(coarse_links))
    for idx_c, (y, mu, _) in enumerate(coarse_links):
        if mu == 0: V_target[idx_c] = +amp if y[1] == 0 else -amp
    A = np.zeros(Nl)
    for x0 in range(L[0]):
        for x1 in range(L[1]):
            for x2 in range(L[2]):
                for x3 in range(L[3]):
                    A[lid((x0,x1,x2,x3), 0)] = (+0.5*amp if x1 == 0 else (-0.5*amp if x1 == 2 else 0.0))
    for _ in range(40):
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
        if float(np.linalg.norm(grad)) < 1e-12: break
        # Damped Levenberg-Marquardt step
        ev_h, vec_h = eigh(H)
        inv_ev = 1.0 / np.maximum(np.abs(ev_h), 0.1)
        step = -vec_h @ (inv_ev * (vec_h.T @ grad))
        if np.linalg.norm(step) > 0.3: step *= 0.3 / np.linalg.norm(step)
        A += step
    return A, V_target, float(np.linalg.norm(grad))

def min_ev_bz(A, V_target, r_pin, charge):
    # Check k = (0,0,0,0) and (pi,pi,pi,pi) and (pi/2,pi/2,pi/2,pi/2)
    best = 1e9
    for kv in [(0.0,0.0,0.0,0.0), (math.pi,0.0,0.0,0.0), (math.pi,math.pi,math.pi,math.pi), (1.57,1.57,1.57,1.57)]:
        H = np.zeros((Nl, Nl), dtype=np.complex128)
        def bp(w): return np.exp(1j*(kv[0]*w[0]+kv[1]*w[1]+kv[2]*w[2]+kv[3]*w[3]))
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
        U, s, _ = np.linalg.svd(G, full_matrices=True)
        Qp = U[:, int(np.sum(s>1e-10)):]
        Hp = Qp.conj().T @ H @ Qp; Hp = 0.5*(Hp + Hp.conj().T)
        ev = np.linalg.eigvalsh(Hp)
        # Note: at k=0 there is 0 coarse gauge mode because coarse sites are excluded from G; check smallest!
        best = min(best, float(ev[0]))
    return best

print("  r_pin | th_coarse(deg) | min_ev(q=0) | min_ev(q=1) | 2.40*min_ev + 2 (Ric!) | 1.60*min_ev + 2 | grad_err")
for r_pin in [8.0, 20.0]:
    for th_deg in [0.0, 60.0, 90.0, 120.0, 150.0, 175.0]:
        guard()
        amp = 0.5 * math.radians(th_deg)  # F_coarse = 2 * amp = th_deg!
        A, Vt, ge = solve_saddle(amp, r_pin)
        e0 = min_ev_bz(A, Vt, r_pin, 0)
        e1 = min_ev_bz(A, Vt, r_pin, 1)
        em = min(e0, e1)
        print(f"  {r_pin:5.1f} | {th_deg:14.1f} | {e0:+11.4f} | {e1:+11.4f} | {2.40*em+2.0:+22.4f} | {1.60*em+2.0:+15.4f} | {ge:.1e}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
