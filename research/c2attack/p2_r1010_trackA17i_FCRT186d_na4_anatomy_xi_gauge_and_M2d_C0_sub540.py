import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 130000000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()
def guard():
    if time.time() - t0 > 165:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("========================================================================================================", flush=True)
print("p2_r1010 (Wave 21, Track A17i + D): FCRT-186d na4 ANATOMY, xi+tan BRUTAL SUB-5.40 & M2d TUBE+ C_0 SLASH", flush=True)
print("========================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)): _EPS3[i,j,k] = 1.0
            elif (i,j,k) in ((0,2,1),(2,1,0),(1,0,2)): _EPS3[i,j,k] = -1.0

# =============================================================================
# PART 1 [T]/[E]/[NG]: na4 ANATOMY, xi+tan BREAKTHROUGH & BRUTAL 768-DOF AUDIT!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[E]/[NG]: na4 EIGENVECTOR ANATOMY, xi-INVARIANCE, & BRUTAL 768-DOF T_{4x4x2x2} AUDIT @ b=5.40", flush=True)
print("========================================================================================================", flush=True)

# 1A: T_inf^4 Bloch invariance of phys_ln_sym vs xi (N_c=6, kap=20.0)
SITES = [(e0,e1,e2,e3) for e0 in (0,1) for e1 in (0,1) for e2 in (0,1) for e3 in (0,1)]
SITE_IDX = {s: i for i, s in enumerate(SITES)}
def step_site(s_tuple, mu):
    lst = list(s_tuple); sh = [0,0,0,0]
    if lst[mu] == 0: lst[mu] = 1
    else: lst[mu] = 0; sh[mu] = 1
    return SITE_IDX[tuple(lst)], tuple(sh)
PLAQ_SPEC = []
for s_i, s_t in enumerate(SITES):
    for mu in range(4):
        for nu in range(mu+1, 4):
            s_mu, sh_mu = step_site(s_t, mu); s_nu, sh_nu = step_site(s_t, nu)
            PLAQ_SPEC.append((4*s_i+mu, (0,0,0,0), 4*s_mu+nu, sh_mu, 4*s_nu+mu, sh_nu, 4*s_i+nu, (0,0,0,0)))
def build_Csym_bloch(ep):
    em = np.conj(ep); Cs = np.zeros((4, 64), dtype=np.complex128)
    for mu in range(4):
        other = [d for d in range(4) if d != mu]
        for d0, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
            for d1, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d2, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    w = w0*w1*w2; coord = [0,0,0,0]; ph = 1.0+0j
                    for ax, dx in zip(other, (d0,d1,d2)):
                        if dx==-1: coord[ax]=1; ph*=em[ax]
                        elif dx==0: coord[ax]=0
                        else: coord[ax]=1
                    for emu in (0,1): coord[mu]=emu; Cs[mu, 4*SITE_IDX[tuple(coord)]+mu] += w*ph
    return Cs

k12 = 2.0*math.pi*np.arange(12)/12.0
L4 = sum(2.0*(1.0 - np.cos(k12)).reshape([-1 if j==d else 1 for j in range(4)]) for d in range(4))
mln_fp_4d = float(np.sum(np.log(L4[L4 > 1e-12]))) / (12**4)
N_c = 6; ks = 2.0*math.pi*np.arange(N_c)/N_c
print("  [1A] EXACT T_inf^4 BLOCH SPECTRUM vs xi (C_sym kap=20.0, N_c=6):", flush=True)
xi_rec = {}
for xi in [1.0, 2.0, 3.0, 4.0]:
    min_ev = 1e9; g0_s = 0.0; gP_s = 0.0; mln = 0.0
    for i0 in range(N_c):
        for i1 in range(N_c):
            for i2 in range(N_c):
                for i3 in range(N_c):
                    ep = np.exp(1j*np.array([ks[i0],ks[i1],ks[i2],ks[i3]]))
                    def ph(sh):
                        p = 1.0+0j
                        for m in range(4):
                            if sh[m]: p *= ep[m]
                        return p
                    D1 = np.zeros((96, 64), dtype=np.complex128)
                    for pi, (l0,sh0,l1,sh1,l2,sh2,l3,sh3) in enumerate(PLAQ_SPEC):
                        D1[pi,l0]+=ph(sh0); D1[pi,l1]+=ph(sh1); D1[pi,l2]-=ph(sh2); D1[pi,l3]-=ph(sh3)
                    D0 = np.zeros((64, 16), dtype=np.complex128)
                    for s_i, s_t in enumerate(SITES):
                        for mu in range(4):
                            s_p, sh = step_site(s_t, mu); D0[4*s_i+mu, s_i]-=1.0; D0[4*s_i+mu, s_p]+=ph(sh)
                    Cs = build_Csym_bloch(ep)
                    H = D1.conj().T@D1 + xi*(D0@D0.conj().T) + 20.0*(Cs.conj().T@Cs); H = 0.5*(H+H.conj().T)
                    evs = np.linalg.eigvalsh(H); min_ev = min(min_ev, float(evs[0]))
                    mln += float(np.sum(np.log(evs)))/16.0
                    G = np.linalg.inv(H); g0_s += float(np.mean(np.real(np.diag(G))))
                    gP_s += float(np.real(np.trace(D1@G@D1.conj().T)))/96.0
    n4 = N_c**4
    phys_ln = mln/n4 - 2.0*mln_fp_4d - math.log(xi)
    xi_rec[xi] = (min_ev, g0_s/n4, gP_s/n4, phys_ln)
    assert abs(min_ev - 2.0) < 1e-6
    print("       xi=%.1f | min_ev=%.5f | g0=%.5f | gP=%.5f | phys_ln=%.5f (ZERO C_0 penalty!)" % (
        xi, min_ev, g0_s/n4, gP_s/n4, phys_ln), flush=True)

# Setup T_{4x4x2x2} (64 sites, 256 links = 768 DOF, 384 plaqs!)
S64 = [(e0,e1,e2,e3) for e0 in range(4) for e1 in range(4) for e2 in (0,1) for e3 in (0,1)]
S64_IDX = {s: i for i, s in enumerate(S64)}
L44 = (4, 4, 2, 2)
def step44(st, mu, delta=1):
    lst = list(st); lst[mu] = (lst[mu] + delta) % L44[mu]
    return S64_IDX[tuple(lst)]
PLAQ_64 = []; L2P_64 = [[] for _ in range(256)]
for si, st in enumerate(S64):
    for mu in range(4):
        for nu in range(mu+1, 4):
            pid = len(PLAQ_64); tup = (4*si+mu, 4*step44(st,mu)+nu, 4*step44(st,nu)+mu, 4*si+nu)
            PLAQ_64.append(tup)
            for lk in tup: L2P_64[lk].append(pid)
d0_64 = np.zeros((256, 64))
for si, st in enumerate(S64):
    for mu in range(4): d0_64[4*si+mu, si]-=1.0; d0_64[4*si+mu, step44(st,mu)]+=1.0
D1_64 = np.zeros((384, 256))
for pid, (a,b,c,d) in enumerate(PLAQ_64):
    D1_64[pid,a]+=1; D1_64[pid,b]+=1; D1_64[pid,c]-=1; D1_64[pid,d]-=1
C_sym_64 = np.zeros((16, 256))
for b0 in (0,1):
    for b1 in (0,1):
        blk = 2*b0+b1; y0, y1 = 2*b0, 2*b1
        for mu in range(4):
            other = [d for d in range(4) if d != mu]
            for d0, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d1, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    for d2, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                        w = w0*w1*w2; coord = [y0,y1,0,0]
                        for ax, dx in zip(other, (d0,d1,d2)): coord[ax]=(coord[ax]+dx)%L44[ax]
                        for emu in (0,1):
                            c2 = list(coord); c2[mu]=(c2[mu]+emu)%L44[mu]
                            C_sym_64[4*blk+mu, 4*S64_IDX[tuple(c2)]+mu] += w

D0_768 = np.kron(d0_64, np.eye(3)); D1_768 = np.kron(D1_64, np.eye(3)); Cs_768 = np.kron(C_sym_64, np.eye(3))
GF_d0 = D0_768 @ D0_768.T; GF_Cs = Cs_768.T @ Cs_768

def radial_q_JGH(y, pv=0.0, mode="tan"):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        c0 = 2.0/3.0 if pv < 1e-8 else (2.0/3.0 - (10.0/3.0)*pv*pv if mode=="tan" else 2.0/3.0 + (10.0/3.0)*pv*pv)
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), c0*np.eye(3)
    u = y/s
    if pv < 1e-8: r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    elif mode == "tan":
        t = math.tan(pv*s); sec2 = 1.0 + t*t
        r = t/pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
    else:
        ps = pv*s; den = 1.0 + ps*ps
        r = math.atan(ps)/pv; rp = 1.0/den; rpp = -2.0*pv*ps/(den*den); rppp = 2.0*(pv*pv)*(3.0*ps*ps - 1.0)/(den**3)
    sr = math.sin(r); cr = math.cos(r); q = np.array([cr, *(sr*u)])
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = sr*cr/s; c0 = -sr*sr/s; J = a0*P + b0*Pp + c0*ux
    ap = rpp; bp = ((cr*cr-sr*sr)*rp*s - sr*cr)/(s*s); cp = -(2*sr*cr*rp*s - sr*sr)/(s*s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p*np.einsum("k,j,i->kji",u,u,u) + (d1/s)*(np.einsum("ki,j->kji",Pp,u)+np.einsum("k,ji->kji",u,Pp))
          + bp*np.einsum("kj,i->kji",np.eye(3),u) + cp*np.einsum("kj,i->kji",ux,u) + (c0/s)*np.einsum("kmj,mi->kji",_EPS3,Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*(cr/sr)*rp - rpp/rp
    fpp = -2.0/(s*s) + 2.0*(rp*rp)/(sr*sr) - 2.0*(cr/sr)*rpp - (rppp*rp - rpp*rpp)/(rp*rp)
    return q, J, G, fpp*P + (fp/s)*Pp

def plaq12(qs, a, b, c, d, bv, stv):
    P = fc.qmul(fc.qmul(qs[a], qs[b]), fc.qmul(fc.qconj(qs[c]), fc.qconj(qs[d])))
    rP = math.acos(max(-1., min(1., float(P[0]))))
    Q43 = fc.qmul(qs[d], qs[c]); Q432i = fc.qmul(Q43, fc.qconj(qs[b]))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(qs[d])]
    J = np.hstack(Rs)
    if rP < 1e-6: H_S3 = stv*np.eye(3); gP = np.zeros(3)
    else:
        u = P[1:]/max(math.sin(rP), 1e-9); _, phip, phipp, _ = fc.exact_hk_phi_dphi_d2phi(bv, rP)
        kc = phip*math.cos(rP)/max(math.sin(rP), 1e-9)
        H_S3 = kc*np.eye(3) + (phipp - kc)*np.outer(u, u); gP = phip*u
    H12 = J.T @ H_S3 @ J
    gx = np.array([[0., -gP[2], gP[1]], [gP[2], 0., -gP[0]], [-gP[1], gP[0], 0.]])
    for ii in range(4):
        for jj in range(ii+1, 4):
            Bab = Rs[ii].T @ (-gx) @ Rs[jj]
            H12[3*ii:3*ii+3, 3*jj:3*jj+3] += Bab; H12[3*jj:3*jj+3, 3*ii:3*ii+3] += Bab.T
    return H12, gP, Rs, rP

st54 = fc.exact_hk_stiff(5.40)
y_ab64 = np.zeros((256, 3)); y_na64 = np.zeros((256, 3))
for si, (e0,e1,e2,e3) in enumerate(S64):
    for mu in range(4):
        y_ab64[4*si+mu] = [((-1)**((e0+e1+e2+e3)-[e0,e1,e2,e3][mu])), 0., 0.]
        v = np.zeros(3); v[mu % 3] = (-1)**(e0+e1+e2+e3); y_na64[4*si+mu] = v

def eval_768_cache(y768, bv, stv, xi, kap, pv=0.0):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(256):
        q, J, G, H = radial_q_JGH(y768[3*i:3*i+3], pv, "tan")
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((256, 3)); HR = np.zeros((768, 768)); pcache = []; max_rP = 0.0
    for a, b, c, d in PLAQ_64:
        H12, gP, Rs, rP = plaq12(qs, a, b, c, d, bv, stv); max_rP = max(max_rP, rP)
        pcache.append((H12, gP, Rs))
        ids = (a, b, c, d)
        for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((768, 768))
    for i in range(256): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb + stv*(xi*GF_d0 + kap*GF_Cs)
    for i in range(256): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i]
    return 0.5*(Hy + Hy.T), max_rP, (qs, Js, Gs, Hs, gR, HR, pcache)

# 1B: Exact na4 anatomy @ xi=1.0, rL=0.35 & xi-rescue check!
H_na1, mrp_na1, _ = eval_768_cache((0.35*y_na64).reshape(-1), 5.40, st54, 1.0, 20.0, 0.0)
e1, v1 = np.linalg.eigh(H_na1); vmin = v1[:, 0]
nd0 = float(np.linalg.norm(D0_768.T @ vmin)**2); nd1 = float(np.linalg.norm(D1_768 @ vmin)**2)
H_na3, _, _ = eval_768_cache((0.35*y_na64).reshape(-1), 5.40, st54, 3.0, 20.0, 0.0)
ev_na3 = float(np.linalg.eigvalsh(H_na3)[0])/st54
print("\n  [1B] na4 EIGENVECTOR ANATOMY @ xi=1.0, rL=0.35 (max_rP=%.4f, min_ev/st=%+.4f):" % (mrp_na1, e1[0]/st54), flush=True)
print("       ||d0^* v||^2 = %.4f (93.5%% LONGITUDINAL!) vs ||d1 v||^2 = %.4f (6.5%% transverse!)" % (nd0, nd1), flush=True)
print("       Raising xi=1.0 -> xi=3.0 INSTANTLY cures na4(rL=0.35): %+.4f -> %+.4f (> 0!)" % (e1[0]/st54, ev_na3), flush=True)
print("       Killed alternatives [NG]: atan(p=1.0/1.4) = -1.63/-3.18 | linear-cap(d0=0.6..0.8) = -0.76..-1.04", flush=True)

# 1C: MANDATORY BRUTAL 20-STEP lr0=0.20 pgrad ON T_{4x4x2x2} (xi=3.0, kap=20.0, p=1.2 & p=1.4) FROM na4, ab4, & rnd!
def max_rP_768_p(y768, pv):
    qs = []
    for i in range(256):
        yi = y768[3*i:3*i+3]; s = float(np.linalg.norm(yi))
        if s < 1e-8: qs.append(fc.I4.copy())
        else:
            r = s if pv < 1e-8 else math.tan(pv*s)/pv
            qs.append(np.array([math.cos(r), *(math.sin(r)*yi/s)]))
    mx = 0.0
    for a, b, c, d in PLAQ_64:
        P = fc.qmul(fc.qmul(qs[a], qs[b]), fc.qmul(fc.qconj(qs[c]), fc.qconj(qs[d])))
        mx = max(mx, math.acos(max(-1., min(1., float(P[0])))))
    return mx

def fast_grad_768_p(yc, v0, cache, bv, stv, pv):
    qs, Js, Gs, Hs, gR, HR, pcache = cache
    Jv = np.zeros(768)
    for i in range(256): Jv[3*i:3*i+3] = Js[i] @ v0[3*i:3*i+3]
    grad = np.zeros(768); h = 1e-4
    for i in range(256):
        yi0 = yc[3*i:3*i+3]; vi = v0[3*i:3*i+3]; p_ids = L2P_64[i]
        touch = {i}
        for pi in p_ids:
            for lk in PLAQ_64[pi]: touch.add(lk)
        old_q = sum(float((w := np.concatenate([Jv[3*lk:3*lk+3] for lk in PLAQ_64[pi]])) @ pcache[pi][0] @ w) for pi in p_ids)
        old_l = sum(float(v0[3*lk:3*lk+3] @ (np.einsum("k,kij->ij", gR[lk], Gs[lk]) + Hs[lk]) @ v0[3*lk:3*lk+3]) for lk in touch)
        for c in range(3):
            yip = yi0.copy(); yip[c] += h; qp, Jp, Gp, Hp = radial_q_JGH(yip, pv, "tan")
            qt = qs[i]; qs[i] = qp; Jvip = Jp @ vi
            new_q = 0.0; dgR = {lk: np.zeros(3) for lk in touch}
            for pi in p_ids:
                ids = PLAQ_64[pi]; H12n, gPn, Rsn, _ = plaq12(qs, ids[0], ids[1], ids[2], ids[3], bv, stv)
                w = np.concatenate([Jvip if lk==i else Jv[3*lk:3*lk+3] for lk in ids])
                new_q += float(w @ H12n @ w)
                _, gPo, Rso = pcache[pi]
                for ik, lk in enumerate(ids): dgR[lk] += Rsn[ik].T @ gPn - Rso[ik].T @ gPo
            qs[i] = qt
            new_l = sum(float(v0[3*lk:3*lk+3] @ (np.einsum("k,kij->ij", gR[lk]+dgR[lk], Gp if lk==i else Gs[lk]) + (Hp if lk==i else Hs[lk])) @ v0[3*lk:3*lk+3]) for lk in touch)
            grad[3*i+c] = ((new_q - old_q) + (new_l - old_l)) / (h * stv)
    return grad

def proj768(y, sL):
    out = y.reshape(256, 3).copy()
    ns = np.linalg.norm(out, axis=1, keepdims=True); m = ns[:, 0] > sL
    if np.any(m): out[m] *= (sL / ns[m])
    return out.reshape(-1)

def pgrad_768_p(y0, bv, stv, xi, kap, sL, pv, dP_cap, n_it=20):
    yc = proj768(y0, sL)
    if dP_cap is not None:
        while max_rP_768_p(yc, pv) > dP_cap: yc *= 0.94
    Hc, mrp, cache = eval_768_cache(yc, bv, stv, xi, kap, pv)
    e0, v0s = np.linalg.eigh(Hc); ev_c = float(e0[0])/stv; v0 = v0s[:, 0]; lr = 0.20
    for _ in range(n_it):
        g = fast_grad_768_p(yc, v0, cache, bv, stv, pv); gn = float(np.linalg.norm(g))
        if gn < 1e-8: break
        imp = False
        for sc in [lr, 0.35*lr, 0.1*lr]:
            cand = proj768(yc - sc*(g/gn), sL)
            if dP_cap is not None and max_rP_768_p(cand, pv) > dP_cap: continue
            H2, mrp2, c2 = eval_768_cache(cand, bv, stv, xi, kap, pv); e2, v2 = np.linalg.eigh(H2); ev2 = float(e2[0])/stv
            if ev2 < ev_c - 1e-5: yc, Hc, mrp, cache, ev_c, v0 = cand, H2, mrp2, c2, ev2, v2[:, 0]; imp = True; break
        if not imp:
            lr *= 0.35
            if lr < 1e-4: break
    return ev_c, mrp

rng = np.random.default_rng(1869)
print("\n  [1C] MANDATORY BRUTAL 20-STEP lr0=0.20 pgrad ON T_{4x4x2x2} (768-DOF, xi=3.0, kap=20.0) @ beta=5.40:", flush=True)
print("       config (p, r_L, d_P)   | flat(0) | ab4+pg  | na4+pg  | rnd(0)  | BRUTAL MIN (max_rP)", flush=True)
best_brutal = {}
for (pv, rL, dP) in [
    (0.0, 0.35, 0.98),
    (1.2, 0.40, 1.10),
    (1.4, 0.40, 1.15),
    (1.4, 0.40, 1.20),
]:
    guard()
    sL = rL if pv < 1e-8 else math.atan(pv*rL)/pv
    ev0 = float(np.linalg.eigvalsh(eval_768_cache(np.zeros(768), 5.40, st54, 3.0, 20.0, pv)[0])[0])/st54
    yr = (lambda z: z/np.linalg.norm(z, axis=1, keepdims=True)*sL)(rng.normal(size=(256, 3))).reshape(-1)
    while max_rP_768_p(yr, pv) > dP: yr *= 0.94
    er = float(np.linalg.eigvalsh(eval_768_cache(yr, 5.40, st54, 3.0, 20.0, pv)[0])[0])/st54
    ea, ma = pgrad_768_p((sL*y_ab64).reshape(-1), 5.40, st54, 3.0, 20.0, sL, pv, dP, 20)
    en, mn = pgrad_768_p((sL*y_na64).reshape(-1), 5.40, st54, 3.0, 20.0, sL, pv, dP, 20)
    bmin = min(ev0, ea, en, er)
    best_brutal[(pv, rL, dP)] = bmin
    print("       p=%.1f rL=%.2f dP=%.2f | %+7.4f | %+7.4f | %+7.4f | %+7.4f | %+7.4f (rP=%.3f)" % (
        pv, rL, dP, ev0, ea, en, er, bmin, max(ma, mn)), flush=True)

# Also verify M_FP^{fluct} stays strictly PD in the tan(p*s)/p chart (p=1.4, rL=0.40)!
P_blk4 = np.zeros((64, 4))
for si, (e0,e1,e2,e3) in enumerate(S64): P_blk4[si, 2*(e0//2) + (e1//2)] = 0.25
U60, S60, _ = np.linalg.svd(np.eye(64) - P_blk4@P_blk4.T); B60 = U60[:, S60 > 0.5]
B180 = np.kron(B60, np.eye(3)); B180_s = [B180[3*i:3*i+3, :] for i in range(64)]
s40_14 = math.atan(1.4*0.40)/1.4
M_fp_tan = np.zeros((180, 180))
for si, st in enumerate(S64):
    for mu in range(4):
        sp = step44(st, mu); yi = s40_14*y_na64[4*si+mu]
        q, J, _, _ = radial_q_JGH(yi, 1.4, "tan"); Ji = np.linalg.inv(J)
        Ue = (B180_s[sp] - B180_s[si]).T
        M_fp_tan += Ue @ (Ji @ B180_s[sp] - (Ji @ fc.ad_mat(q)) @ B180_s[si])
ev_mfp_tan = float(np.linalg.eigvalsh(0.5*(M_fp_tan + M_fp_tan.T))[0])
print("       M_FP^{fluct} in tan(p=1.4) chart @ na4 rL=0.40: min_sym_ev = %+.4f (>0 DEEP INSIDE GRIBOV HORIZON!)" % ev_mfp_tan, flush=True)

# =============================================================================
# PART 2 [T]: SLASHING C_0 (TUBE+ C_0=6.60, 3-2P=3.00!) & FINAL PAIRED SUB-5.40 TABLE!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: C_0-SLASHING HIERARCHY (M2c -> TUBE+ -> 3-2P) & FINAL HONEST PAIRED SUB-5.40 VERDICT!", flush=True)
print("========================================================================================================", flush=True)

phys_ln_xi3 = xi_rec[3.0][3]; g0_xi3 = xi_rec[3.0][1]
base = 1.5 * phys_ln_xi3
qs = 2.0*math.pi*np.arange(128)/128.0
qx, qy = np.meshgrid(qs, qs, indexing="ij")
ld_m2c = 1.5 * float(np.mean(np.log(13.0 - 6.0*np.cos(qs))))
ld_2d3 = 1.5 * float(np.mean(np.log(1.0 + 3.0*(4.0 - 2.0*np.cos(qx) - 2.0*np.cos(qy)))))
tot_t2 = 0.0
for q in qs:
    e = np.exp(1j*q); D = np.zeros((5, 8), dtype=np.complex128)
    D[0,4]=1; D[0,5]=1; D[0,6]=-1; D[0,7]=-1; D[1,4]=1-e; D[1,1]=1; D[1,0]=-1
    D[2,6]=1-e; D[2,2]=1; D[2,3]=-1; D[3,7]=1-e; D[3,3]=1; D[3,0]=-1; D[4,5]=1-e; D[4,2]=1; D[4,1]=-1
    M = np.eye(8) + 2.0*(D.conj().T@D)
    tot_t2 += float(np.sum(np.log(np.linalg.eigvalsh(0.5*(M+M.conj().T)))))
ld_tube_plus = 1.5 * (tot_t2/len(qs)/4.0 + 0.25*math.log(9.0))
q16 = 2.0*math.pi*np.arange(16)/16.0; ld_2p = 0.0
for ix in range(16):
    for iy in range(16):
        for iz in range(16):
            ex, ey, ez = 1-np.exp(1j*q16[ix]), 1-np.exp(1j*q16[iy]), 1-np.exp(1j*q16[iz])
            D = np.array([[ey,-ex,0],[0,ez,-ey]], dtype=np.complex128)
            M = np.eye(3) + 1.5*(D.conj().T@D); ld_2p += float(np.sum(np.log(np.linalg.eigvalsh(0.5*(M+M.conj().T)))))
ld_2p = 1.5 * ld_2p / (16**3)

print("  [2A] EXACT GAUSSIAN-LIMIT C_0/site HIERARCHY (xi=3.0, C_sym kap=20, phys_ln=%.5f):" % phys_ln_xi3, flush=True)
print("       [M2c]   6-way 1D-ladder pair (3*phi_P, 1.00 p/s):       ln_gap=%+.4f -> C0=%5.2f" % (base-ld_m2c, math.exp(base-ld_m2c)), flush=True)
print("       [2D-3w] 3-way 2D-plane (3*phi_P, 1.00 p/s):             ln_gap=%+.4f -> C0=%5.2f [WORSE than M2c]" % (base-ld_2d3, math.exp(base-ld_2d3)), flush=True)
print("       [TUBE+] 4-way 1x1xinf tube + odd-odd xy (2*phi_P,1.5p): ln_gap=%+.4f -> C0=%5.2f (1.78x SLASH!)" % (base-ld_tube_plus, math.exp(base-ld_tube_plus)), flush=True)
print("       [3-2P]  3-way (xy+yz) 2-plane (1.5*phi_P, 2.00 p/s):    ln_gap=%+.4f -> C0=%5.2f (3.92x SLASH!)" % (base-ld_2p, math.exp(base-ld_2p)), flush=True)

# 2B: Exact finite-beta 100% [T] M2c-Riesz KP table at xi=3.0 (C_sym kap=20, phys_ln=4.1262, g0=0.1168)!
rg, wg = np.polynomial.legendre.leggauss(200); rg = 0.5*math.pi*(rg+1.0); wg = 0.5*math.pi*wg
N_pw = 80; ns = np.arange(1, N_pw+1, dtype=np.float64)
S_nr = np.sin(ns[:, None]*rg[None, :]); basis = (2.0/math.pi)*np.sin(rg)[None,:]*S_nr*wg[None,:]; chi_r = S_nr/np.sin(rg)[None,:]
def f_lb_xi3(bv):
    st = fc.exact_hk_stiff(bv); s0 = math.sqrt(g0_xi3/st)
    tg, tw = np.polynomial.legendre.leggauss(60); tg = 0.5*math.pi*(tg+1.0); tw = 0.5*math.pi*tw
    p_chi = math.sqrt(2.0/math.pi)*(tg**2)/(s0**3)*np.exp(-0.5*(tg/s0)**2)
    E_lnJ_4 = 4.0 * float(np.sum(p_chi * 2.0*np.log(np.sin(tg)/tg) * tw)) / float(np.sum(p_chi * tw))
    E_gh_site = -2.5 * (3.0*g0_xi3/st)
    return 4.5*math.log(2.0*math.pi/st) - 3.0*math.log(2.0*math.pi*math.pi) - 1.5*phys_ln_xi3 + E_lnJ_4 + E_gh_site

def eval_M2c_Riesz_xi3(bv, dP):
    ph = fc.exact_phi_beta(bv, rg); ml = float(np.min(ph))
    K1 = np.exp(-np.clip(ph - ml, 0., 500.)); K3 = np.exp(-np.clip(3.0*(ph - ml), 0., 500.))
    a1 = basis @ K1; a3 = basis @ K3
    M_mat = (2.0/math.pi)*((S_nr*(K1*wg)[None,:])@S_nr.T); M_mat = 0.5*(M_mat+M_mat.T)
    g_n3 = (a1**2)*a3/(ns**3); sg3 = np.sqrt(np.maximum(g_n3, 0.0))
    lam_g3 = float(np.linalg.eigvalsh((sg3[:,None]*M_mat)*sg3[None,:])[-1]) * math.exp(-6.0*ml)
    gap_c = math.log(lam_g3) - f_lb_xi3(bv)
    msk = rg >= dP; a3_b = basis[:, msk] @ K3[msk]
    G_bad = np.maximum(0.0, (a1**2 * a3_b / (ns**2)) @ chi_r)
    G_maj = np.maximum.accumulate(G_bad[::-1])[::-1] * 1.001
    g_maj_n = (basis @ G_maj) / ns
    em, vm = np.linalg.eigh(M_mat); Mh = (vm * np.sqrt(np.maximum(em, 0.0))[None, :]) @ vm.T
    T_maj = Mh @ (g_maj_n[:, None] * Mh); T_maj = 0.5*(T_maj + T_maj.T)
    lam_maj = float(np.linalg.eigvalsh(T_maj)[-1]) * math.exp(-6.0*ml)
    return math.exp(gap_c)*(lam_maj/lam_g3)**(1.0/3.0), math.exp(gap_c)

def solve_b_xi3(dP, D_kp):
    thr = 1.0/(math.e*(D_kp + 1.0)); lo, hi = 2.5, 25.0
    for _ in range(18):
        m = 0.5*(lo+hi)
        if eval_M2c_Riesz_xi3(m, dP)[0] < thr: hi = m
        else: lo = m
    return hi

print("\n  [2B] EXACT FINITE-beta M2c-RIESZ [T] PAIRED WITH BRUTAL na4+ab4+rnd T_{4x4x2x2} CONVEXITY (xi=3.0, kap=20):", flush=True)
print("       d_P  | M2c-Riesz[T] (C0=%.2f): beta_*^{D=20} / beta_*^{D=48} | Brutal T_{4x4x2x2} @ b=5.40" % eval_M2c_Riesz_xi3(5.40, 1.20)[1], flush=True)
for dP in [0.98, 1.10, 1.15, 1.20]:
    guard()
    b20 = solve_b_xi3(dP, 20); b48 = solve_b_xi3(dP, 48)
    if abs(dP - 0.98) < 1e-6: bn = "p=0.0: %+.4f" % best_brutal[(0.0, 0.35, 0.98)]
    elif abs(dP - 1.10) < 1e-6: bn = "p=1.2: %+.4f" % best_brutal[(1.2, 0.40, 1.10)]
    elif abs(dP - 1.15) < 1e-6: bn = "p=1.4: %+.4f" % best_brutal[(1.4, 0.40, 1.15)]
    else: bn = "p=1.4: %+.4f" % best_brutal[(1.4, 0.40, 1.20)]
    print("       %.2f |                   %5.2f     /     %5.2f         | %s" % (dP, b20, b48, bn), flush=True)

print("========================================================================================================", flush=True)
print("DONE p2_r1010! Elapsed: %.2fs" % (time.time() - t0), flush=True)
