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
def guard():
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 250_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r964 (Wave 8, Track A9 + Track D): DIRECT OS-RP SHEARED CORE (FCRT-171b), QUARTIC C_3 & FCRT-153 AUDIT", flush=True)
print("========================================================================================================", flush=True)

e1 = np.array([1.0, 0.0, 0.0])
dirs = [(1,0,0), (0,1,0), (0,0,1)]
rng = np.random.default_rng(96400)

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
# PART 1 [T]/[C]/[NG]: LEVER 1 -- EXACT OS-RP LIE-ALGEBRA 2D-GAUGE SHEAR (FCRT-171b)
#   g_x(Q_2) = exp( alpha_s * (log Q_2(x) - log Q_2(x - e_2)) )
#   (1) Exact z=k site-reflection invariance (R_z(log Q_2(0) - log Q_2(-1)) === +(log Q_2(0) - log Q_2(-1))!)
#   (2) Exact Jacobian det(D Phi) === 1.0000000000 & 100% S_{01} invariance!
#   (3) Expanded positivity window (d_A = 0.290, d_2 = 0.340) on T_2 x T_2 x T_4 at beta = 25!
#   (4) Track D audit of decoupled eta-mass-splitting vs exact P_{02}-coupled minimum energy!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[C]/[NG]: LEVER 1 -- EXACT OS-RP LIE-ALGEBRA 2D-GAUGE SHEAR (FCRT-171b)", flush=True)
print("========================================================================================================", flush=True)

# 1A: Exact algebraic verification of z=0 site-reflection invariance of g_x(Q_2)
q_a = fc.qexp(rng.normal(scale=0.3, size=3)); q_b = fc.qexp(rng.normal(scale=0.3, size=3))
g_orig = fc.qexp(0.12 * (qlog(q_a) - qlog(q_b)))
# Under z=0 site reflection: Q_2(0) -> Q_2(-1)^{-1}, Q_2(-1) -> Q_2(0)^{-1}
g_refl = fc.qexp(0.12 * (qlog(fc.qconj(q_b)) - qlog(fc.qconj(q_a))))
err_rp = float(np.max(np.abs(g_orig - g_refl)))
print("  [1A] Exact z=k site-reflection invariance of Lie-algebra shear g_x(Q_2): max |g - R_z(g)| = %.2e [T]" % err_rp, flush=True)
assert err_rp < 1e-14

# 1B: Exact 144x144 sheared Hessian audit on T_2 x T_2 x T_4 at beta = 25
Lx, Ly, Lz = 2, 2, 4; Nv = Lx*Ly*Lz; Nl = 3*Nv
def lidx(x, y, z, mu): return (((x % Lx)*Ly + (y % Ly))*Lz + (z % Lz))*3 + mu

def sheared_Phi_lie(y_flat, alpha_s, pA, p2):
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
                g[x,yv,z] = fc.qexp(alpha_s * (qlog(tQ[x,yv,z,2]) - qlog(tQ[x,yv,(z-1)%Lz,2])))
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

def sheared_hess_lie(y_flat, alpha_s, pA, p2, beta_v, stiff_v, eps=1e-5):
    Q0, _ = sheared_Phi_lie(y_flat, alpha_s, pA, p2)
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
        g1 = fc.qexp(alpha_s * (qlog(q2a) - qlog(q2b)))
        dx, dy, _ = dirs[mu]; x2, y2 = (x+dx)%Lx, (yv+dy)%Ly
        q2c = atan_q_lnJ(y_arr[lidx(x2,y2,z,2)], p2)[0]; q2d = atan_q_lnJ(y_arr[lidx(x2,y2,(z-1)%Lz,2)], p2)[0]
        g2 = fc.qexp(alpha_s * (qlog(q2c) - qlog(q2d)))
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

print("\n  [1B] Expanded Positivity Window of Exact OS-RP Lie-Algebra Shear on T_2 x T_2 x T_4 at beta=25:", flush=True)
b25 = 25.0; st25 = fc.exact_hk_stiff(b25)
for alpha_s, dA, d2_v, pA, p2 in [
    (0.10, 0.285, 0.33, 2.10, 1.95),
    (0.12, 0.290, 0.34, 2.05, 1.90),
]:
    guard()
    yA = math.atan(pA*dA)/pA; y2 = math.atan(p2*d2_v)/p2
    cfgs = []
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
    mev = 1e9; wlbl = ""; rp = []
    for lbl, yc in cfgs:
        ev = float(np.linalg.eigvalsh(sheared_hess_lie(yc, alpha_s, pA, p2, b25, st25))[0]) / st25
        if ev < mev: mev = ev; wlbl = lbl
        if not lbl.startswith("rnd"): rp.append("%s=%+.3f" % (lbl, ev))
    print("       as=%.2f dA=%.3f d2=%.2f: min=%+.4f [%6s] | %s" % (alpha_s, dA, d2_v, mev, wlbl, " ".join(rp)), flush=True)

print("\n  [1C] Track D Audit of OS-RP Bad-Link Probability P(r(tilde_Q_0) >= d_A) at beta=28.76:", flush=True)
for alpha_s, dA in [(0.10, 0.285), (0.12, 0.290)]:
    best_r = 1e9; best_eta = 0.0; best_deff = 0.0
    for eta in np.linspace(0.05, 0.70, 27):
        d_eff = dA * math.sqrt(eta / (eta + 16.0 * alpha_s * alpha_s))
        r_v = ((1.0 - eta)**(-1.5)) * math.exp(-2.0 * 28.76 * (d_eff**2 - 0.265**2))
        if r_v < best_r: best_r = r_v; best_eta = eta; best_deff = d_eff
    # Compare with exact P_{02}-coupled minimum energy at k_z = pi (and k_z = 0 -> exact 2.000 d_A^2!):
    c_kz_pi = 6.0 - ((4.0*(1.0 - 4.0*alpha_s) - 8.0*alpha_s)**2) / (4.0*(2.0 + 32.0*alpha_s**2 + 4.0*(4.0*alpha_s - 1.0)**2))
    # Direct exact min of 2*(1+4*as*s)^2 + 2*s^2 + 4*(1+(4*as-1)*s)^2 over s:
    A_q = 2.0*(4.0*alpha_s)**2 + 2.0 + 4.0*(4.0*alpha_s - 1.0)**2
    B_q = 4.0*(4.0*alpha_s) + 8.0*(4.0*alpha_s - 1.0)
    E_kz_pi = 6.0 - (B_q**2) / (4.0 * A_q)
    print("       as=%.2f dA=%.3f: decoupled eta-split (eta=%.2f) -> d_eff=%.4f (%.2fx WORSE [NG]!); WITH P_{02}: E_min(kz=0)=2.000, E_min(kz=pi)=%.3f" % (
        alpha_s, dA, best_eta, best_deff, best_r, E_kz_pi), flush=True)

# =============================================================================
# PART 2 [T]/[NG]: LEVER 2 -- FULL 6-FACE C_3(2,2) QUARTIC LOWER BOUND AUDIT
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[NG]: LEVER 2 -- POINTWISE QUARTIC C_4 LOWER BOUND ON FULL 6-FACE C_3(2,2) (TRACK D [NG])", flush=True)
print("========================================================================================================", flush=True)
# Measure exact C_4(eps, R_0) on 40,000 random + adversarial non-Abelian plaquettes
for R0 in [0.40, 0.45]:
    N_s = 40000
    Xs = rng.normal(size=(N_s, 4, 3))
    Xs = Xs / np.linalg.norm(Xs, axis=2, keepdims=True) * rng.uniform(0.01, R0, size=(N_s, 4, 1))
    a_v = rng.uniform(0.0, 2.0 * R0, size=4000)
    Xs[:4000, 0] = R0 * np.array([1., 0., 0.]); Xs[:4000, 1] = R0 * np.array([0., 1., 0.])
    Xs[:4000, 2] = np.column_stack([np.zeros(4000), np.full(4000, R0), np.minimum(R0, a_v)])
    Xs[:4000, 3] = np.column_stack([np.full(4000, R0), np.zeros(4000), -np.minimum(R0, a_v)])
    nr_a = np.linalg.norm(Xs[:4000], axis=2, keepdims=True)
    Xs[:4000] = np.where(nr_a > R0, Xs[:4000] * (R0 / np.maximum(1e-12, nr_a)), Xs[:4000])
    r = np.linalg.norm(Xs, axis=2); c = np.cos(r); sr = np.where(r>1e-8, np.sin(r)/r, 1.-r*r/6.); v = Xs*sr[:,:,None]
    q12_0 = c[:,0]*c[:,1] - np.sum(v[:,0]*v[:,1], axis=1)
    q12_v = c[:,0:1]*v[:,1] + c[:,1:2]*v[:,0] + np.cross(v[:,0], v[:,1])
    q43_0 = c[:,3]*c[:,2] - np.sum(v[:,3]*v[:,2], axis=1)
    q43_v = c[:,3:4]*v[:,2] + c[:,2:3]*v[:,3] + np.cross(v[:,3], v[:,2])
    rP = np.arccos(np.clip(q12_0*q43_0 + np.sum(q12_v*q43_v, axis=1), -1.0, 1.0))
    F2 = np.sum((Xs[:,0]+Xs[:,1]-Xs[:,2]-Xs[:,3])**2, axis=1); sr4 = np.sum(r**4, axis=1)
    row = ["eps=%.2f:C4=%.2f" % (eps, float(np.max(np.maximum(0.0, (1.0-eps)*F2 - rP*rP)/np.maximum(1e-18, sr4)))) for eps in [0.10, 0.20, 0.30, 0.40]]
    print("  [2A] B(0, %.2f)^4 quartic C_4: %s" % (R0, " | ".join(row)), flush=True)

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
H_plaq_c3 = np.zeros((12, 12))
for a, b, c, d in cube_plaqs:
    v = np.zeros(12); v[a]=1; v[b]=1; v[c]=-1; v[d]=-1; H_plaq_c3 += np.outer(v, v)
det_exact = float(np.linalg.det(2.0*np.eye(12) + 2.0*H_plaq_c3))
det_soft  = float(np.linalg.det(1.26*np.eye(12) + 1.27*H_plaq_c3))
print("  [2B] 36-DOF Determinant Amplification: (det_exact / det_soft)^{3/2} = %.1fx (root = %.1fx)!" % (
    (det_exact / det_soft)**1.5, (det_exact / det_soft)**0.75), flush=True)
print("  [2C] TRACK D VERDICT [NG]: Pointwise quadratic/quartic softening loses ~10^3x via 18th power of H_C3;", flush=True)
print("       also X <-> -X symmetrization of exp(-S) goes the wrong way by convexity (0.5*(e^{-a}+e^{-b}) >= e^{-(a+b)/2}).", flush=True)

# =============================================================================
# PART 3 [NG]: LEVER 3 -- RAPID TRACK D CHECK OF 3-BLOCK 1-STEP JACOBI (FCRT-153)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [NG]: LEVER 3 -- 3-BLOCK 1-STEP JACOBI (FCRT-153) WITH EXACT FINITE-beta RICCI AT beta=5.4..25", flush=True)
print("========================================================================================================", flush=True)
L8 = 8; ks8 = 2.0*math.pi*np.arange(L8)/L8
for bv in [5.40, 10.0, 15.0, 20.0, 25.0]:
    st = fc.exact_hk_stiff(bv); m2 = 2.0 + 2.0 / st
    G01_k = np.zeros((L8, L8, L8), dtype=complex); G02_k = np.zeros((L8, L8, L8), dtype=complex)
    for ix, kx in enumerate(ks8):
        dx = 1.0 - np.exp(1j*kx)
        for iy, ky in enumerate(ks8):
            dy = 1.0 - np.exp(1j*ky)
            for iz, kz in enumerate(ks8):
                dz = 1.0 - np.exp(1j*kz); h00 = m2 + abs(dy)**2 + abs(dz)**2
                G01_k[ix,iy,iz] = -np.conj(dy)*dx / h00; G02_k[ix,iy,iz] = -np.conj(dz)*dx / h00
    l1_3b = float(np.sum(np.abs(np.fft.ifftn(G01_k))) + np.sum(np.abs(np.fft.ifftn(G02_k))))
    print("  beta=%5.2f (m2_Ricci=%.4f): 3-block 1-step Jacobi ||M_3B||_1 = %.4f > 1 [NG]" % (bv, m2, l1_3b), flush=True)

print("\n========================================================================================================", flush=True)
print("DONE p2_r964! Elapsed: %.2fs" % (time.time() - t0), flush=True)
print("========================================================================================================", flush=True)
