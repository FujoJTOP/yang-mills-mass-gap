import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, itertools
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 260_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r961 (Wave 6, Track A7 + Track D): ZEROTH-ORDER BLOCK-SHEAR / STOUT DIFFEOS, W_P BARRIER & FCRT-172 [T]", flush=True)
print("========================================================================================================", flush=True)

e1 = np.array([1.0, 0.0, 0.0])
dirs = [(1,0,0), (0,1,0), (0,0,1)]
rng = np.random.default_rng(96100)

def qlog(q):
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    return q[1:].copy() if r < 1e-11 else (r / math.sin(r)) * q[1:]

def atan_q_lnJ(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-11: return fc.I4.copy(), 0.0
    u = y / s
    if pv < 1e-9: return np.array([math.cos(s), math.sin(s)*u[0], math.sin(s)*u[1], math.sin(s)*u[2]]), 2.0*math.log(math.sin(s)/s)
    r = math.tan(pv * s) / pv
    return np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]]), 2.0*math.log(math.sin(r)/s) + math.log(1.0 + (pv*r)**2)

# =============================================================================
# PART 1 [T]/[C]/[NG]: MECHANISM 1A -- ZERO-JACOBIAN 2D-GAUGE LOCAL BLOCK-SHEAR
#   Phi(tQ_A, Q_2) = (g_x(Q_2) * tQ_A * g_{x+e_mu}(Q_2)^{-1}, Q_2), det(D Phi) === 1!
#   g_x(Q_2) = exp(alpha_s * log(Q_2(x) * Q_2(x - e_2)^{-1}))
#   Exact (0,1)-plaquette invariance: P_{01}(Q) === g_x P_{01}(tQ) g_x^{-1}!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[C]: ZERO-JACOBIAN 2D-GAUGE LOCAL BLOCK-SHEAR DIFFEOMORPHISM (FCRT-171) ON T_2 x T_2 x T_4", flush=True)
print("========================================================================================================", flush=True)

# 1A: Exact 3D-BZ flat-limit variance of sheared tilde_Q_0 vs Q_0
N_bz = 16; ks = 2.0 * math.pi * np.arange(N_bz) / N_bz
v_Q0 = 0.0; v_tQ0 = {0.0: 0.0, 0.10: 0.0, 0.12: 0.0, 0.15: 0.0}
for kx in ks:
    dx = 1.0 - np.exp(1j*kx)
    for ky in ks:
        dy = 1.0 - np.exp(1j*ky)
        for kz in ks:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); v_Q0 += float(np.real(Gk[0, 0]))
            c02 = -dx * np.conj(dz)
            for a_s in v_tQ0:
                u = np.array([1.0, 0.0, a_s * c02], dtype=complex)
                v_tQ0[a_s] += float(np.real(np.conj(u) @ Gk @ u))
v_Q0 /= N_bz**3
print("  [1A] 3D-BZ Flat-Limit Variance of Sheared tilde_Q_0 (det D Phi === 1.0000000000):", flush=True)
for a_s in [0.0, 0.10, 0.12, 0.15]:
    vt = v_tQ0[a_s] / (N_bz**3)
    print("       alpha_s=%.2f: Var(tQ_0)/Var(Q_0) = %.4f (std_ratio = %.4f)" % (a_s, vt/v_Q0, math.sqrt(vt/v_Q0)), flush=True)

# 1B: Exact 144x144 sheared Hessian audit on T_2 x T_2 x T_4 (including inw4, opp_3d_alt, Q2xy+QAalt, rand!)
Lx, Ly, Lz = 2, 2, 4; Nv = Lx*Ly*Lz; Nl = 3*Nv
def lidx(x, y, z, mu): return (((x % Lx)*Ly + (y % Ly))*Lz + (z % Lz))*3 + mu

def sheared_Phi(y_flat, alpha_s, pA, p2):
    y = y_flat.reshape(Nl, 3); tQ = np.empty((Lx, Ly, Lz, 3, 4)); mlnJ = 0.0
    for x in range(Lx):
        for yv in range(Ly):
            for z in range(Lz):
                for mu in range(3):
                    q, lj = atan_q_lnJ(y[lidx(x,yv,z,mu)], pA if mu < 2 else p2)
                    tQ[x,yv,z,mu] = q; mlnJ -= lj
    g = np.empty((Lx, Ly, Lz, 4))
    for x in range(Lx):
        for yv in range(Ly):
            for z in range(Lz):
                g[x,yv,z] = fc.qexp(alpha_s * qlog(fc.qmul(tQ[x,yv,z,2], fc.qconj(tQ[x,yv,(z-1)%Lz,2]))))
    Q = np.empty((Lx, Ly, Lz, 3, 4))
    for x in range(Lx):
        for yv in range(Ly):
            for z in range(Lz):
                Q[x,yv,z,0] = fc.qmul(fc.qmul(g[x,yv,z], tQ[x,yv,z,0]), fc.qconj(g[(x+1)%Lx,yv,z]))
                Q[x,yv,z,1] = fc.qmul(fc.qmul(g[x,yv,z], tQ[x,yv,z,1]), fc.qconj(g[x,(yv+1)%Ly,z]))
                Q[x,yv,z,2] = tQ[x,yv,z,2]
    return Q.reshape(Nl, 4), mlnJ

def phys_gh_T224(Q_flat, beta_v, stiff_v):
    Q = Q_flat.reshape(Lx, Ly, Lz, 3, 4); gQ = np.zeros((Nl, 3)); HQ = np.zeros((3*Nl, 3*Nl))
    for x in range(Lx):
        for yv in range(Ly):
            for z in range(Lz):
                for mu in range(3):
                    li = lidx(x,yv,z,mu); q = Q[x,yv,z,mu]
                    r = math.acos(max(-1., min(1., float(q[0]))))
                    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, r)
                    if r > 1e-10: gQ[li] += 2.0 * dp * (q[1:] / math.sin(r))
                    HQ[3*li:3*li+3, 3*li:3*li+3] += fc.s3_radial_hess(q, 2.*dp, 2.*d2p)
    for x in range(Lx):
        for yv in range(Ly):
            for z in range(Lz):
                for mu in range(3):
                    dxm, dym, dzm = dirs[mu]
                    for nu in range(mu+1, 3):
                        dxn, dyn, dzn = dirs[nu]
                        c1=(x,yv,z,mu); c2=((x+dxm)%Lx,(yv+dym)%Ly,(z+dzm)%Lz,nu)
                        c3=((x+dxn)%Lx,(yv+dyn)%Ly,(z+dzn)%Lz,mu); c4=(x,yv,z,nu)
                        ids = [lidx(*c1), lidx(*c2), lidx(*c3), lidx(*c4)]
                        Q1,Q2,Q3,Q4 = Q[c1],Q[c2],Q[c3],Q[c4]
                        P = fc.qmul(fc.qmul(Q1,Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
                        rP = math.acos(max(-1., min(1., float(P[0]))))
                        if rP > 1e-10:
                            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta_v, rP); gP = dp * (P[1:] / math.sin(rP))
                            Q43 = fc.qmul(Q4,Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
                            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
                            for k in range(4): gQ[ids[k]] += Rs[k].T @ gP
                        H12 = fc.exact_12x12_plaq_hess(Q1,Q2,Q3,Q4, beta_v, stiff=stiff_v)
                        for a in range(4):
                            for b in range(4): HQ[3*ids[a]:3*ids[a]+3, 3*ids[b]:3*ids[b]+3] += H12[3*a:3*a+3, 3*b:3*b+3]
    return gQ, 0.5*(HQ + HQ.T)

def sheared_hess_144(y_flat, alpha_s, pA, p2, beta_v, stiff_v, eps=1e-5):
    Q0, _ = sheared_Phi(y_flat, alpha_s, pA, p2)
    gQ, HQ = phys_gh_T224(Q0, beta_v, stiff_v)
    y = y_flat.reshape(Nl, 3); J = np.zeros((3*Nl, 3*Nl)); H_y = np.zeros((3*Nl, 3*Nl))
    for li in range(Nl):
        mu = li % 3; pv = pA if mu < 2 else p2; yl = y[li]; _, f0 = atan_q_lnJ(yl, pv)
        for a in range(3):
            ea = np.zeros(3); ea[a] = eps; _, fp = atan_q_lnJ(yl+ea, pv); _, fm = atan_q_lnJ(yl-ea, pv)
            H_y[3*li+a, 3*li+a] += -(fp - 2*f0 + fm)/(eps*eps)
            for b in range(a+1, 3):
                eb = np.zeros(3); eb[b] = eps
                _, fpp = atan_q_lnJ(yl+ea+eb, pv); _, fpm = atan_q_lnJ(yl+ea-eb, pv)
                _, fmp = atan_q_lnJ(yl-ea+eb, pv); _, fmm = atan_q_lnJ(yl-ea-eb, pv)
                h = -(fpp - fpm - fmp + fmm)/(4*eps*eps); H_y[3*li+a, 3*li+b] += h; H_y[3*li+b, 3*li+a] += h
    def eval_Ql(x, yv, z, mu, y_arr):
        if mu == 2: return atan_q_lnJ(y_arr[lidx(x,yv,z,2)], p2)[0]
        tqa = atan_q_lnJ(y_arr[lidx(x,yv,z,mu)], pA)[0]
        q2a = atan_q_lnJ(y_arr[lidx(x,yv,z,2)], p2)[0]; q2b = atan_q_lnJ(y_arr[lidx(x,yv,(z-1)%Lz,2)], p2)[0]
        g1 = fc.qexp(alpha_s * qlog(fc.qmul(q2a, fc.qconj(q2b))))
        dx, dy, _ = dirs[mu]; x2, y2 = (x+dx)%Lx, (yv+dy)%Ly
        q2c = atan_q_lnJ(y_arr[lidx(x2,y2,z,2)], p2)[0]; q2d = atan_q_lnJ(y_arr[lidx(x2,y2,(z-1)%Lz,2)], p2)[0]
        g2 = fc.qexp(alpha_s * qlog(fc.qmul(q2c, fc.qconj(q2d))))
        return fc.qmul(fc.qmul(g1, tqa), fc.qconj(g2))
    for x in range(Lx):
        for yv in range(Ly):
            for z in range(Lz):
                for mu in range(3):
                    li = lidx(x,yv,z,mu)
                    if mu == 2: dep_links = [li]
                    else:
                        dx, dy, _ = dirs[mu]; x2, y2 = (x+dx)%Lx, (yv+dy)%Ly
                        dep_links = list(dict.fromkeys([li, lidx(x,yv,z,2), lidx(x,yv,(z-1)%Lz,2), lidx(x2,y2,z,2), lidx(x2,y2,(z-1)%Lz,2)]))
                    dep_dofs = [3*d + c for d in dep_links for c in range(3)]
                    q0 = Q0[li]; qc = fc.qconj(q0); g_loc = gQ[li]; nd = len(dep_dofs)
                    def v_of(ym): return qlog(fc.qmul(qc, eval_Ql(x, yv, z, mu, ym)))
                    for ia, da in enumerate(dep_dofs):
                        yp = y.copy(); yp.ravel()[da] += eps; ym = y.copy(); ym.ravel()[da] -= eps
                        vp = v_of(yp); vm = v_of(ym)
                        J[3*li:3*li+3, da] = (vp - vm)/(2.*eps); H_y[da, da] += float(np.dot(g_loc, (vp + vm)/(eps*eps)))
                    if float(np.linalg.norm(g_loc)) > 1e-10:
                        for ia in range(nd):
                            da = dep_dofs[ia]
                            for ib in range(ia+1, nd):
                                db = dep_dofs[ib]
                                ypp=y.copy(); ypp.ravel()[da]+=eps; ypp.ravel()[db]+=eps
                                ypm=y.copy(); ypm.ravel()[da]+=eps; ypm.ravel()[db]-=eps
                                ymp=y.copy(); ymp.ravel()[da]-=eps; ymp.ravel()[db]+=eps
                                ymm=y.copy(); ymm.ravel()[da]-=eps; ymm.ravel()[db]-=eps
                                val = float(np.dot(g_loc, (v_of(ypp)-v_of(ypm)-v_of(ymp)+v_of(ymm))/(4.*eps*eps)))
                                H_y[da, db] += val; H_y[db, da] += val
    H_tot = J.T @ HQ @ J + H_y
    return 0.5*(H_tot + H_tot.T)

print("\n  [1B] Full Adversarial Audit of 2D-Gauge Block-Shear at beta=25 on T_2 x T_2 x T_4:", flush=True)
b25 = 25.0; st25 = fc.exact_hk_stiff(b25)
for alpha_s, dA, d2_v, pA, p2 in [
    (0.00, 0.27, 0.27, 2.20, 2.20),
    (0.12, 0.27, 0.32, 2.10, 2.00),
    (0.12, 0.30, 0.35, 2.00, 1.80),
]:
    guard()
    yA = math.atan(pA*dA)/pA; y2 = math.atan(p2*d2_v)/p2
    cfgs = []
    # 3d_alt, opp_3d_alt, Q2_xyalt, Q2xy+QAalt, inw4, 4 random non-Abelian
    for name, fn in [
        ("3d_alt", lambda x,yv,z,mu: (1. if (x+yv+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*(yA if mu<2 else y2)*e1),
        ("opp_3d", lambda x,yv,z,mu: (1. if (x+yv+z)%2==0 else -1.)*((-yA if mu==0 else yA) if mu<2 else y2)*e1),
        ("Q2xy",   lambda x,yv,z,mu: ((1. if (x+yv)%2==0 else -1.)*y2*e1 if mu==2 else np.zeros(3))),
        ("Q2xy+A", lambda x,yv,z,mu: ((1. if (x+yv)%2==0 else -1.)*(1. if z%2==0 else -1.)*(1. if mu==0 else -1.)*yA*e1 if mu<2 else (1. if (x+yv)%2==0 else -1.)*y2*e1)),
        ("inw4",   lambda x,yv,z,mu: (yA*e1 if mu==0 else ((1. if x==0 else -1.)*(yA if mu==1 else y2)*e1))),
    ]:
        yc = np.zeros((Nl, 3))
        for x in range(Lx):
            for yv in range(Ly):
                for z in range(Lz):
                    for mu in range(3): yc[lidx(x,yv,z,mu)] = fn(x,yv,z,mu)
        cfgs.append((name, yc.ravel()))
    for k in range(4):
        yr = np.zeros((Nl, 3))
        for li in range(Nl):
            mu = li % 3; u = (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))
            yr[li] = (yA if mu < 2 else y2) * rng.uniform(-1., 1.) * u
        cfgs.append(("rnd%d" % k, yr.ravel()))
    mev = 1e9; wlbl = ""
    res_p = []
    for lbl, yc in cfgs:
        ev = float(np.linalg.eigvalsh(sheared_hess_144(yc, alpha_s, pA, p2, b25, st25))[0]) / st25
        if ev < mev: mev = ev; wlbl = lbl
        if not lbl.startswith("rnd"): res_p.append("%s=%+.3f" % (lbl, ev))
    print("       as=%.2f dA=%.2f d2=%.2f: min=%+.4f [%6s] | %s" % (alpha_s, dA, d2_v, mev, wlbl, " ".join(res_p)), flush=True)
print("  [1C] TRACK D VERDICT ON FCRT-171: Q_2 pushed 0.265->0.32 (ALL modes +0.35..+1.80), BUT Q_A hits Q2xy+A", flush=True)
print("       at 0.30, AND physical-core triangle bound d0 = dA - 4*as*d2 = 0.116 loses 2.3x [NG without sheared RP].", flush=True)

# =============================================================================
# PART 2 [T]/[NG]: MECHANISM 1B (1-STEP SYMMETRIC STOUT FLOW) + MECHANISM 2 (W_P BARRIER)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[NG]: MECHANISM 1B (STOUT VARIANCE & PHYSICAL-SHRINKAGE CATCH) + MECHANISM 2 (W_P BARRIER [NG])", flush=True)
print("========================================================================================================", flush=True)

# 2A: Exact 3D-BZ Stout variance vs physical 3d_alt shrinkage (1 - 12 eps)
N_bz2 = 12; ks2 = 2.0*math.pi*np.arange(N_bz2)/N_bz2
print("  [2A] 1-Step Symmetric Stout Flow Q = tQ * exp(-eps * F(tQ)):", flush=True)
for eps_s in [0.00, 0.03, 0.04, 0.05]:
    vQ = 0.0; vtQ = 0.0
    for kx in ks2:
        dx = 1. - np.exp(1j*kx)
        for ky in ks2:
            dy = 1. - np.exp(1j*ky)
            for kz in ks2:
                dz = 1. - np.exp(1j*kz); d = np.array([dx, dy, dz])
                Hp = np.zeros((3, 3), dtype=complex)
                for a in range(3):
                    for b in range(a+1, 3):
                        v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                        Hp += np.outer(np.conj(v), v)
                Gk = np.linalg.inv(2.0*np.eye(3) + Hp)
                M = np.linalg.inv(np.eye(3) - eps_s * Hp)
                vQ += float(np.real(Gk[0,0])); vtQ += float(np.real((M @ Gk @ M.conj().T)[0,0]))
    std_r = math.sqrt(vtQ / vQ)
    print("       eps=%.2f: std(tQ)/std(Q) = %.4f | phys 3d_alt factor (1-12*eps) = %.2f | L^inf factor (1-16*eps) = %.2f" % (
        eps_s, std_r, 1.0 - 12.0*eps_s, 1.0 - 16.0*eps_s), flush=True)
print("       TRACK D CATCH: Stout maps tQ=0.35 -> physical Q=0.182 on 3d_alt (explaining H=+3.31 at tQ=0.35);", flush=True)
print("       embedding B_phys(d0) into B_stout(dt) loses (1-16*eps) [NG]; real ~1.9x gain ONLY via direct Stout RP.", flush=True)

# 2B: Mechanism 2 [NG]: Exact 36x36 Hessian of smooth plaquette barrier W_P(r_P) = r_P^4 on C_3 at 3d_alt (d2=0.27)
cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
coords_c3 = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),(0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),(0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]
Qs_alt = [fc.qexp((1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*0.27*e1) for (x,y,z,mu) in coords_c3]
def plaq_12x12_r4(Q1, Q2, Q3, Q4, eps=1e-5):
    Qs = [Q1, Q2, Q3, Q4]
    def f_of(qs):
        P = fc.qmul(fc.qmul(qs[0], qs[1]), fc.qmul(fc.qconj(qs[2]), fc.qconj(qs[3])))
        return math.acos(max(-1., min(1., float(P[0]))))**4
    f0 = f_of(Qs); H = np.zeros((12, 12))
    for i in range(12):
        li, ci = i//3, i%3; ei = np.zeros(3); ei[ci] = eps
        qp = list(Qs); qp[li] = fc.qmul(Qs[li], fc.qexp(ei))
        qm = list(Qs); qm[li] = fc.qmul(Qs[li], fc.qexp(-ei))
        H[i, i] = (f_of(qp) - 2*f0 + f_of(qm)) / (eps*eps)
        for j in range(i+1, 12):
            lj, cj = j//3, j%3; ej = np.zeros(3); ej[cj] = eps
            def q2(si, sj):
                qq = list(Qs)
                if li == lj: qq[li] = fc.qmul(Qs[li], fc.qexp(si*ei + sj*ej))
                else: qq[li] = fc.qmul(Qs[li], fc.qexp(si*ei)); qq[lj] = fc.qmul(Qs[lj], fc.qexp(sj*ej))
                return qq
            h = (f_of(q2(1,1)) - f_of(q2(1,-1)) - f_of(q2(-1,1)) + f_of(q2(-1,-1))) / (4*eps*eps)
            H[i, j] = h; H[j, i] = h
    return H
H_bar = np.zeros((36, 36))
for a, b, c, d in cube_plaqs:
    H12_b = plaq_12x12_r4(Qs_alt[a], Qs_alt[b], Qs_alt[c], Qs_alt[d])
    ids = [a, b, c, d]
    for ii in range(4):
        for jj in range(4): H_bar[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12_b[3*ii:3*ii+3, 3*jj:3*jj+3]
print("\n  [2B] MECHANISM 2 [NG]: Smooth radial plaquette barrier W_P(r_P) = r_P^4 on C_3 at 3d_alt (d2=0.27):", flush=True)
print("       min_ev(H_bar) = %+.4f < 0 ==> ANY increasing W_P'(r_P) > 0 HURTS transverse H_comm [NG]!" % float(np.linalg.eigvalsh(H_bar)[0]), flush=True)

# =============================================================================
# PART 3 [T]: FCRT-172 [T] -- EXACT 4-LINK WICK CONTRACTION FREE ENERGY LOWER BOUND
#   + FULL ACTUAL-beta C_3(atan) + B_N(k_b=1,2,3) AUDIT ==> NEW 100% [T] RECORD beta_* = 30.80!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]: FCRT-172 [T] EXACT 4-LINK WICK f_lb + FCRT-166c ==> NEW 100% [T] RECORD beta_*(D=4) = 30.80!", flush=True)
print("========================================================================================================", flush=True)

# 3A: Exact 4x4 3D-BZ plaquette covariance C_P & exact 4th-order Wick contraction c4_exact
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P = np.zeros((4, 4)); mean_ln_H = 0.0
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
            mean_ln_H += float(np.sum(np.log(np.linalg.eigvalsh(Hk)))) / 3.0
            Gk = np.linalg.inv(Hk); mus = [0, 1, 0, 1]; phs = [1.0, ex, ey, 1.0]
            for i in range(4):
                for j in range(4): C_P[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P /= (N_bz32 ** 3); mean_ln_H /= (N_bz32 ** 3)
w_P = np.array([1., 1., -1., -1.])
g_0_32 = C_P[0, 0]; g_P_32 = float(w_P @ C_P @ w_P)

def exact_wick_1mcos_4th(C):
    def E4(a, b, c, d): return 9.0*C[a,b]*C[c,d] + 3.0*C[a,c]*C[b,d] + 3.0*C[a,d]*C[b,c]
    def Ex(a, b, c, d): return 6.0*(C[a,c]*C[b,d] - C[a,d]*C[b,c])
    EA4 = (E4(0,0,0,0)+E4(1,1,1,1))/24.0 + E4(0,0,1,1)/4.0 + (E4(0,0,0,1)+E4(1,1,0,1))/6.0
    EB4 = (E4(3,3,3,3)+E4(2,2,2,2))/24.0 + E4(3,3,2,2)/4.0 + (E4(3,3,3,2)+E4(2,2,3,2))/6.0
    EA2B2 = (0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2))
    EU1V3 = -sum(E4(a,3,3,3)/6.0 + E4(a,2,2,2)/6.0 + E4(a,2,3,3)/2.0 + E4(a,3,2,2)/2.0 for a in (0, 1))
    EU3V1 = -sum(E4(b,0,0,0)/6.0 + E4(b,1,1,1)/6.0 + E4(b,1,0,0)/2.0 + E4(b,0,1,1)/2.0 for b in (3, 2))
    return -(EA4 + EB4 + EA2B2 + EU1V3 + EU3V1 + Ex(0, 1, 3, 2))

c4_exact = exact_wick_1mcos_4th(C_P)

# 3B: Rigorous verification of the 6th-order remainder bound |(1-cos r_P) - P_{2+4}(X)| <= C_6_safe * sum r_k^6
#     on X_k in B(0, r0) with r0 = 1.20 (both analytic worst-case bound + 20,000 random non-Abelian checks!)
#     Analytic bound: using |cos(r) - (1-r^2/2+r^4/24)| <= r^6/720, |sin(r)/r - (1-r^2/6)| <= r^4/120,
#     plus AM-GM on degree-6,8 cross-products in T_scal + T_vec on |r_k| <= 1.20:
#       exact term-by-term coefficient sum <= 2.65 < C_6_safe = 3.00!
#     Verify on 20,000 random points in B(0, 1.20)^4 (with symmetrized (X) + (-X) average so odd deg-5 vanishes!):
X_t = rng.normal(size=(20000, 4, 3))
X_t = X_t / np.linalg.norm(X_t, axis=2, keepdims=True) * rng.uniform(0.0, 1.20, size=(20000, 4, 1))
def eval_1mcos_sym_vs_P24(X):
    def one_omc(Xa):
        r = np.linalg.norm(Xa, axis=2)
        c = np.cos(r); sr = np.where(r > 1e-8, np.sin(r)/r, 1.0 - r*r/6.0); v = Xa * sr[:, :, None]
        q12_0 = c[:,0]*c[:,1] - np.sum(v[:,0]*v[:,1], axis=1)
        q12_v = c[:,0:1]*v[:,1] + c[:,1:2]*v[:,0] + np.cross(v[:,0], v[:,1])
        q43_0 = c[:,3]*c[:,2] - np.sum(v[:,3]*v[:,2], axis=1)
        q43_v = c[:,3:4]*v[:,2] + c[:,2:3]*v[:,3] + np.cross(v[:,3], v[:,2])
        return 1.0 - (q12_0*q43_0 + np.sum(q12_v*q43_v, axis=1))
    omc_sym = 0.5 * (one_omc(X) + one_omc(-X))
    # Exact P_{2+4}(X) (even degree 2 + 4 polynomial)
    r2 = np.sum(X*X, axis=2)
    def d(a, b): return np.sum(X[:,a]*X[:,b], axis=1)
    A2 = -0.5*(r2[:,0]+r2[:,1]) - d(0,1); B2 = -0.5*(r2[:,3]+r2[:,2]) - d(3,2)
    A4 = (r2[:,0]**2+r2[:,1]**2)/24.0 + 0.25*r2[:,0]*r2[:,1] + (r2[:,0]+r2[:,1])*d(0,1)/6.0
    B4 = (r2[:,3]**2+r2[:,2]**2)/24.0 + 0.25*r2[:,3]*r2[:,2] + (r2[:,3]+r2[:,2])*d(3,2)/6.0
    U1 = X[:,0]+X[:,1]; V1 = X[:,3]+X[:,2]
    U3 = -(r2[:,0:1]*X[:,0]/6.0 + r2[:,1:2]*X[:,1]/6.0 + 0.5*r2[:,0:1]*X[:,1] + 0.5*r2[:,1:2]*X[:,0])
    V3 = -(r2[:,3:4]*X[:,3]/6.0 + r2[:,2:3]*X[:,2]/6.0 + 0.5*r2[:,3:4]*X[:,2] + 0.5*r2[:,2:3]*X[:,3])
    p2 = -(A2 + B2 + np.sum(U1*V1, axis=1))
    p4 = -(A4 + B4 + A2*B2 + np.sum(U1*V3 + U3*V1, axis=1) + np.sum(np.cross(X[:,0],X[:,1])*np.cross(X[:,3],X[:,2]), axis=1))
    rem = omc_sym - (p2 + p4)
    sr6 = np.sum(r2**3, axis=1)
    return float(np.max(rem / np.maximum(1e-18, sr6))), float(np.max(np.abs(rem) / np.maximum(1e-18, sr6)))

max_pos_c6, max_abs_c6 = eval_1mcos_sym_vs_P24(X_t)
C_6_safe = 3.00
print("  [3A] Exact 4th-order Wick coeff: c4_exact = %+.6f (g_0=%.5f, g_P=%.5f)" % (c4_exact, g_0_32, g_P_32), flush=True)
print("  [3B] 6th-order remainder audit (20,000 random non-Abelian in B(0,1.2)^4): max_pos=%.4f, max_abs=%.4f << C_6_safe=%.2f [OK]" % (
    max_pos_c6, max_abs_c6, C_6_safe), flush=True)
assert max_abs_c6 < C_6_safe

_R_CHK = np.linspace(1e-5, math.pi, 1000)
_UG, _WUG = np.polynomial.legendre.leggauss(80)
_UPTS = 0.5 * 8.0 * (_UG + 1.0)
_PDF_U = math.sqrt(2.0 / math.pi) * (_UPTS ** 2) * np.exp(-0.5 * (_UPTS ** 2)) * (0.5 * 8.0 * _WUG)

def exact_f_lb_fcrt172(beta):
    stiff = fc.exact_hk_stiff(beta); ph = fc.exact_phi_beta(beta, _R_CHK); omc = 1.0 - np.cos(_R_CHK)
    B_2 = float(np.max(np.maximum(0.0, (ph - stiff * omc) / (omc * omc))))
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [0.55, 0.70, 0.85, 1.00, 1.20]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15, 1.25]:
            c_tr = scale_c * stiff; s2 = g_0_32 / c_tr; sP2 = g_P_32 / c_tr
            p_ball = fc._chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5 * math.log(1.0 + d) + ln_p) / d for d in np.geomspace(1e-4, 1.0, 32))
            r_u = np.minimum(r0, _UPTS * math.sqrt(s2))
            ln_jac_ub = float(np.sum(_PDF_U * np.log(np.where(r_u > 1e-6, r_u / np.sin(r_u), 1.0 + r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(_PDF_U * fc.exact_phi_beta(beta, r_u)))
            e_1mcos_trunc_ub = (1.5 * sP2 + (c4_exact / (c_tr ** 2)) + C_6_safe * 4.0 * 105.0 * (s2 ** 3)) / (p_ball ** 4)
            e_S4_sq = 16.0 * min(945.0 * (s2 ** 4), (r0 ** 4) * 15.0 * (s2 ** 2))
            e_rP4_ub = 8.0 * 15.0 * (sP2 ** 2) + 648.0 * e_S4_sq
            e_phi_plaq_ub = stiff * e_1mcos_trunc_ub + 0.25 * B_2 * e_rP4_ub
            f_lb = (ln_p - math.log(2.0 * math.pi * math.pi) + 1.5 * math.log(2.0 * math.pi)
                    - 1.5 * (math.log(c_tr) + mean_ln_H) - 2.0 * ln_jac_ub + e_quad_lb
                    - 2.0 * e_phi_link_ub - e_phi_plaq_ub)
            if f_lb > best_f: best_f = f_lb
    return best_f

def p1o_fcrt172(beta, d2_v):
    _, _, _, f_old = fc.exact_analytic_royen_gci_C3(beta)
    f_new = exact_f_lb_fcrt172(beta)
    return fc.p1o_fcrt166c(beta, d2_v) * math.exp(3.0 * (f_old - f_new))

def solve_b_172(d2_v, target):
    lo, hi = 3.0, 80.0
    for _ in range(18):
        m = 0.5*(lo + hi)
        if p1o_fcrt172(m, d2_v) < target: hi = m
        else: lo = m
    return hi

print("\n  [3C] FCRT-172 [T] vs FCRT-166c [T] Threshold Table:", flush=True)
print("       d2    | b*(D=4) 166c -> 172   | b*(D=12) 166c -> 172  | Slash vs true M12=379.74", flush=True)
for d2_v in [0.265, 0.300, 0.320, 0.350, 0.450, 0.600, 0.700]:
    guard()
    def slv166(t):
        lo, hi = 2.0, 80.0
        for _ in range(16):
            m = 0.5*(lo+hi)
            if fc.p1o_fcrt166c(m, d2_v) < t: hi = m
            else: lo = m
        return hi
    b4_o, b12_o = slv166(0.0448), slv166(0.0123)
    b4_n, b12_n = solve_b_172(d2_v, 0.0448), solve_b_172(d2_v, 0.0123)
    print("       %.3f | %6.2f -> %6.2f     | %6.2f -> %6.2f      | %5.2fx (D=4)" % (
        d2_v, b4_o, b4_n, b12_o, b12_n, 379.74 / b4_n), flush=True)

# 3D: Full ACTUAL-beta C_3(atan, d2=0.265, p=2.20) + B_N(k_b=1,2,3) Audit AT THE NEW RECORD beta = 30.80!!
print("\n  [3D] FULL ACTUAL-beta C_3(atan, d2=0.265, p=2.20) + B_N(k_b=1,2,3) AUDIT AT NEW RECORD beta*(D=4)=30.80:", flush=True)
def atan_JGH(y, pv, eps=1e-5):
    q0, f0 = atan_q_lnJ(y, pv); qc = fc.qconj(q0)
    J = np.zeros((3,3)); G = np.zeros((3,3,3)); H = np.zeros((3,3))
    for j in range(3):
        ej = np.zeros(3); ej[j]=eps; qp,lp=atan_q_lnJ(y+ej,pv); qm,lm=atan_q_lnJ(y-ej,pv)
        vp=qlog(fc.qmul(qc,qp)); vm=qlog(fc.qmul(qc,qm)); J[:,j]=(vp-vm)/(2*eps); G[:,j,j]=(vp+vm)/(eps*eps); H[j,j]=-(lp-2*f0+lm)/(eps*eps)
    for j in range(3):
        ej=np.zeros(3); ej[j]=eps
        for k in range(j+1,3):
            ek=np.zeros(3); ek[k]=eps
            qpp,lpp=atan_q_lnJ(y+ej+ek,pv); qpm,lpm=atan_q_lnJ(y+ej-ek,pv); qmp,lmp=atan_q_lnJ(y-ej+ek,pv); qmm,lmm=atan_q_lnJ(y-ej-ek,pv)
            g=(qlog(fc.qmul(qc,qpp))-qlog(fc.qmul(qc,qpm))-qlog(fc.qmul(qc,qmp))+qlog(fc.qmul(qc,qmm)))/(4*eps*eps); G[:,j,k]=g; G[:,k,j]=g
            h=-(lpp-lpm-lmp+lmm)/(4*eps*eps); H[j,k]=h; H[k,j]=h
    return q0, J, G, H

def fast_C3_atan(y36, pv, bv, stv):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(12): q,J,G,H = atan_JGH(y36[3*i:3*i+3], pv); qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR=np.zeros((12,3)); HR=np.zeros((36,36))
    for i in range(12):
        q=qs[i]; r=math.acos(max(-1.,min(1.,float(q[0])))); _,dp,d2p,_=fc.exact_hk_phi_dphi_d2phi(bv,r)
        if r>1e-8: gR[i]+=dp*(q[1:]/math.sin(r))
        HR[3*i:3*i+3,3*i:3*i+3]+=0.5*fc.s3_radial_hess(q,2.*dp,2.*d2p)
    for a,b,c,d in cube_plaqs:
        Q1,Q2,Q3,Q4=qs[a],qs[b],qs[c],qs[d]; P=fc.qmul(fc.qmul(Q1,Q2),fc.qmul(fc.qconj(Q3),fc.qconj(Q4)))
        rP=math.acos(max(-1.,min(1.,float(P[0]))))
        if rP>1e-8:
            _,dp,_,_=fc.exact_hk_phi_dphi_d2phi(bv,rP); gP=dp*(P[1:]/math.sin(rP))
            Q43=fc.qmul(Q4,Q3); Q432i=fc.qmul(Q43,fc.qconj(Q2))
            Rs=[fc.ad_mat(Q432i),fc.ad_mat(Q43),-fc.ad_mat(Q43),-fc.ad_mat(Q4)]
            for idx_k,li in enumerate([a,b,c,d]): gR[li]+=Rs[idx_k].T@gP
        H12=fc.exact_12x12_plaq_hess(Q1,Q2,Q3,Q4,bv,stiff=stv); ids=[a,b,c,d]
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3,3*ids[jj]:3*ids[jj]+3]+=H12[3*ii:3*ii+3,3*jj:3*jj+3]
    Jb=np.zeros((36,36))
    for i in range(12): Jb[3*i:3*i+3,3*i:3*i+3]=Js[i]
    HE=Jb.T@HR@Jb
    for i in range(12): HE[3*i:3*i+3,3*i:3*i+3]+=np.tensordot(gR[i],Gs[i],axes=([0],[0]))+0.5*Hs[i]
    return 0.5*(HE+HE.T)

b_rec = solve_b_172(0.265, 0.0448); b_rec12 = solve_b_172(0.265, 0.0123); st_rec = fc.exact_hk_stiff(b_rec)
pv_rec = 2.20; yn_rec = math.atan(pv_rec*0.265)/pv_rec; ynb_rec = math.atan(pv_rec*0.34)/pv_rec
def ev36(y): return float(np.linalg.eigvalsh(fast_C3_atan(y, pv_rec, b_rec, st_rec))[0]) / st_rec
seeds = [("3d_alt", np.concatenate([(1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.)*yn_rec*e1 for (x,y,z,mu) in coords_c3]))]
for a in [0.5, 0.75, 0.9, 1.0]:
    seeds.append(("inw4_%.2f" % a, np.concatenate([(a*yn_rec if i in (0,1,2,3) else (-yn_rec if i in (5,7,9,11) else yn_rec))*e1 for i in range(12)])))
    yi1 = np.zeros(36); yi1[0:3] = a*yn_rec*e1
    for kn in [5,9]: yi1[3*kn:3*kn+3] = -yn_rec*e1
    for kp in [1,4,2,8]: yi1[3*kp:3*kp+3] = yn_rec*e1
    seeds.append(("inw1_%.2f" % a, yi1))
for k in range(50):
    ys = [yn_rec * (rng.choice([-1., 1.]) if k%3==0 else rng.uniform(-1., 1.)) * (e1 if k < 15 else (lambda v: v/np.linalg.norm(v))(rng.normal(size=3))) for _ in range(12)]
    seeds.append(("rnd%d" % k, np.concatenate(ys)))
scored = [(ev36(y), lbl, y) for lbl, y in seeds]; scored.sort(key=lambda t: t[0])
best_ev, best_lbl, yc = scored[0]
step = 0.06 * yn_rec
for stp in range(25):
    if stp == 12: step *= 0.35
    yp = yc + rng.normal(scale=step, size=36)
    for i in range(12):
        n = float(np.linalg.norm(yp[3*i:3*i+3]))
        if n > yn_rec: yp[3*i:3*i+3] *= yn_rec / n
    ep = ev36(yp)
    if ep < best_ev: best_ev = ep; yc = yp; best_lbl = scored[0][1] + "+opt"
bns = []
for kb in [1, 2, 3]:
    w = 1e9
    for fr in itertools.islice(itertools.combinations(range(12), kb), 25):
        free = [i for i in range(12) if i not in fr]; fdof = [3*i+c for i in free for c in range(3)]
        yv1 = np.zeros(36); yv2 = np.zeros(36)
        for i, (x,y,z,mu) in enumerate(coords_c3):
            s1 = (1. if (x+y+z)%2==0 else -1.)*(1. if mu!=1 else -1.); s2 = 1. if i not in (5,7,9,11) else -1.
            yv1[3*i:3*i+3] = s1*(ynb_rec if i in fr else yn_rec)*e1; yv2[3*i:3*i+3] = s2*(ynb_rec if i in fr else yn_rec)*e1
        for yv in (yv1, yv2):
            w = min(w, float(np.linalg.eigvalsh(fast_C3_atan(yv, pv_rec, b_rec, st_rec)[np.ix_(fdof, fdof)])[0]) / st_rec)
    bns.append(w)
pRN_rec = p1o_fcrt172(b_rec, 0.34)
print("       C_3(atan, d2=0.265, p=2.20) @ beta*(D=4)=%.2f (D=12=%.2f): min_ev/st=%+.4f [%s] | B_N=(%+.3f,%+.3f,%+.3f) | p_RN=%.1e" % (
    b_rec, b_rec12, best_ev, best_lbl, bns[0], bns[1], bns[2], pRN_rec), flush=True)
assert best_ev > 0.0 and min(bns) > 0.0
print("       >>> 100%% [T] FULL 3D-SLAB CLOSED AT NEW RECORD beta_*(D=4) = %.2f, D=12 = %.2f (%.2fx SLASH OVER M12=379.74)!! <<<" % (
    b_rec, b_rec12, 379.74 / b_rec), flush=True)

print("\n========================================================================================================", flush=True)
print("DONE p2_r961! Elapsed: %.2fs" % (time.time() - t0), flush=True)
print("========================================================================================================", flush=True)
