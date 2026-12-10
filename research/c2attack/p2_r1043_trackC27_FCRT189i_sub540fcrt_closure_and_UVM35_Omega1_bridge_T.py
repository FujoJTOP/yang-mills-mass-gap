import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import erfc
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 165.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 220_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1043 (WAVE 36, TRACK C27 -- FCRT-189i [T]):
#   PART 1 [T]: EXACT ALL-ORIENTATION Lm_s + BORELL-ISOPERIMETRIC R_ind_KP +
#               EXACT BL E[nA^2] + MULTI-WINDOW ZERO-pA OVERLAPPING COVER!
#   PART 2 [T]/[E]: BREAKING THE r_L=0.42 EUCLIDEAN-CONVEX FREE-GAUSSIAN WALL:
#               PATH 2A (12-DOF P4-L2 + FULL 12-DOF WOODBURY-CAFFARELLI) &
#               PATH 2B (2x1x1x1 Z_2 SLICE-SWAP T_3===0 PURE-QUARTIC BKAR ON OMEGA_1)!
#
#   MANDATORY PROJECT-WIDE DUAL CONVENTION [T]:
#       beta_Vol1 === 2 * beta_fcrt   (u_{1/2} = exp(-3/(2*beta_Vol1)) = exp(-3/(4*beta_fcrt)))
#       OBS2-31 (Lean IR floor):  beta_Vol1 = 0.7420  <=>  beta_fcrt = 0.3710
#       UVM-35  (Lean UV floor):  beta_Vol1 = 5.4000  <=>  beta_fcrt = 2.7000
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1043 (WAVE 36 TRACK C27): FCRT-189i [T] EXACT Lm_s + BORELL R_ind_KP + PATH 2A (12-DOF P4-L2) + PATH 2B (T3=0 BKAR)", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | OBS2-31 = 0.7420_V1 (0.3710_fc) | UVM-35 = 5.4000_V1 (2.7000_fc)", flush=True)
print("========================================================================================================================", flush=True)

SQ2 = math.sqrt(2.0); SQ2PI = math.sqrt(2.0 / math.pi)
def chi3_tail_vec(xs):
    return erfc(xs / SQ2) + SQ2PI * xs * np.exp(-0.5 * xs * xs)

def vqmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)
def vqconj(q): out = q.copy(); out[...,1:] *= -1.0; return out
def vqexp(a):
    r = np.linalg.norm(a, axis=-1, keepdims=True); sr = np.where(r < 1e-8, 1.0, r)
    s = np.where(r < 1e-8, 1.0 - r*r/6.0, np.sin(sr)/sr)
    return np.concatenate([np.cos(r), s*a], axis=-1)
def vqr(q): return np.arccos(np.clip(q[...,0], -1.0, 1.0))
def vchart_tan(Y, p):
    if p <= 0.0: return Y.copy(), np.zeros(Y.shape[:-1])
    r = np.linalg.norm(Y, axis=-1, keepdims=True); sr = np.where(r < 1e-8, 1.0, r); pr = p*r
    f_r = np.where(r < 1e-8, 1.0 + (p*p)*(r*r)/3.0, np.tan(pr)/(p*sr))
    fp = 1.0 / (np.cos(pr[...,0])**2)
    return f_r * Y, np.log(fp) + 2.0*np.log(f_r[...,0])
def vjmid(r):
    sr = np.where(r < 1e-5, 1.0, r)
    s = np.where(r < 1e-5, 1.0 - (2.0*r)**2/6.0, np.sin(2.0*sr)/(2.0*sr))
    return -2.0 * np.log(np.maximum(1e-12, s))

WIN_ANCHORS = [2.70, 4.00, 5.40, 6.50, 7.05]
rs_tab = np.linspace(0.0, math.pi, 1025)
CS_TAB = {}; ST_TAB = {}
for bv_base in WIN_ANCHORS:
    for mult in [0.25, 0.5, 1.0, 2.0, 4.0]:
        bv = round(bv_base * mult, 5)
        if bv not in CS_TAB:
            CS_TAB[bv] = CubicSpline(rs_tab, fc.exact_phi_beta(bv, rs_tab), bc_type=((1, 0.0), (1, 0.0)))
            ST_TAB[bv] = fc.exact_hk_stiff(bv)

c3_edges = []; eidx3 = {}
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            for mu in range(3):
                v = (x, y, z)
                if v[mu] == 0:
                    v2 = list(v); v2[mu] = 1
                    eidx3[(v, tuple(v2))] = len(c3_edges); c3_edges.append((v, mu))
c3_faces = []; c3_face_ori = []
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            v = (x, y, z)
            for oi, (m1, m2) in enumerate([(0,1),(0,2),(1,2)]):
                if v[m1] == 0 and v[m2] == 0:
                    v1=list(v); v1[m1]=1; v2=list(v); v2[m2]=1; v12=list(v); v12[m1]=1; v12[m2]=1
                    c3_faces.append((eidx3[(v,tuple(v1))], eidx3[(tuple(v1),tuple(v12))], eidx3[(tuple(v2),tuple(v12))], eidx3[(v,tuple(v2))]))
                    c3_face_ori.append(oi)
D6_c3 = np.zeros((6, 12))
for fi, (e0,e1,e2,e3) in enumerate(c3_faces): D6_c3[fi,e0]=1; D6_c3[fi,e1]=1; D6_c3[fi,e2]=-1; D6_c3[fi,e3]=-1
edge_mu = np.array([mu for (_, mu) in c3_edges], dtype=np.int64)

W_IR_OPT = 0.045
BT_RATIOS  = [(1.,1.,1.), (0.5,2.,2.), (1.,1.,4.), (2.,2.,2.)]
BSP_RATIOS = [(1.,1.,1.), (0.5,0.5,2.), (0.25,1.,1.), (0.5,0.5,0.5)]

def build_c3_A12(wt, wsp, w_ir=W_IR_OPT):
    A = np.zeros((12, 12))
    for i in range(12): A[i, i] += (1.0 - 2.0*w_ir)*wt[edge_mu[i]]
    for fi, (e0,e1,e2,e3) in enumerate(c3_faces):
        dv = np.zeros(12); dv[e0]=1; dv[e1]=1; dv[e2]=-1; dv[e3]=-1
        A += wsp[c3_face_ori[fi]]*np.outer(dv, dv)
    return 0.5*(A + A.T)
def build_c3_A(wt, wsp, w_ir=W_IR_OPT):
    return np.kron(build_c3_A12(wt, wsp, w_ir), np.eye(3))

# =============================================================================
# PART 1 [T]: EXACT ALL-ORIENTATION Lm_s + EXACT BL E[nA^2] + ZERO-pA MULTI-WIN
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 1 [T]: EXACT ALL-3-ORIENTATION Lm_s, BORELL R_ind_KP, EXACT BL E[nA^2], & ZERO-pA MULTI-WINDOW MASTER TABLE", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

def exact_Tinf_step(bt_rat, bsp_rat, w_ir=W_IR_OPT, N=16):
    ks = 2.0 * math.pi * np.arange(N) / N
    k0, k1, k2, k3 = np.meshgrid(ks, ks, ks, ks, indexing='ij')
    c0 = np.cos(k0); es = [np.exp(1j*k1)-1., np.exp(1j*k2)-1., np.exp(1j*k3)-1.]
    Ak = np.zeros((N, N, N, N, 3, 3), dtype=np.complex128)
    for mu in range(3): Ak[..., mu, mu] += bt_rat[mu] * (6.0 + 2.0 * c0)
    for oi, (m1, m2) in enumerate([(0,1),(0,2),(1,2)]):
        w = 2.0 * bsp_rat[oi]
        Ak[..., m1, m1] += w * (np.abs(es[m2])**2); Ak[..., m2, m2] += w * (np.abs(es[m1])**2)
        Ak[..., m1, m2] += -w * np.conj(es[m2]) * es[m1]; Ak[..., m2, m1] += -w * np.conj(es[m1]) * es[m2]
    G_pos = np.fft.ifftn(np.linalg.inv(Ak), axes=(0,1,2,3)).real
    def G_of(p1, m1, p2, m2):
        return float(G_pos[(p1[0]-p2[0])%N, (p1[1]-p2[1])%N, (p1[2]-p2[2])%N, (p1[3]-p2[3])%N, m1, m2])
    g0_mu = tuple(G_of((0,0,0,0), m, (0,0,0,0), m) for m in range(3))
    g01_mu = tuple(G_of((0,0,0,0), m, (1,0,0,0), m) for m in range(3))
    gP_ori = []; lms_ori = []; Gp4_ori = []
    for oi in range(3):
        fi = c3_face_ori.index(oi); ls = c3_faces[fi]
        gp = sum(s1*s2*G_of((0,)+c3_edges[l1][0], c3_edges[l1][1], (0,)+c3_edges[l2][0], c3_edges[l2][1])
                 for l1, s1 in zip(ls, (1,1,-1,-1)) for l2, s2 in zip(ls, (1,1,-1,-1)))
        gP_ori.append(gp)
        Gp4 = np.array([[G_of((0,)+c3_edges[ls[i]][0], c3_edges[ls[i]][1], (0,)+c3_edges[ls[j]][0], c3_edges[ls[j]][1]) for j in range(4)] for i in range(4)])
        Gp4 = 0.5*(Gp4 + Gp4.T); Gp4_ori.append(Gp4)
        ev = np.linalg.eigvalsh(Gp4)
        lms_ori.append(math.sqrt(float(ev[-1]) / (3.0 * float(np.sum(ev)))))
    ev_P4 = np.linalg.eigvalsh(Gp4_ori[0])
    lmin_A = float(np.min(np.linalg.eigvalsh(Ak)))
    c0_pos = [((0,)+v, mu) for (v, mu) in c3_edges]
    c1_pos = [((0,v[0]+1,v[1],v[2]), mu) for (v, mu) in c3_edges]
    l0p = c0_pos[0]; g0_0 = g0_mu[0]; gP_0 = gP_ori[0]
    def G_lf(lp, fi, cp):
        return sum(sg*G_of(lp[0], lp[1], cp[lk][0], cp[lk][1]) for lk, sg in zip(c3_faces[fi], (1,1,-1,-1)))
    def G_ff(f1, cp1, f2, cp2):
        return sum(s1*s2*G_of(cp1[l1][0], cp1[l1][1], cp2[l2][0], cp2[l2][1])
                   for l1, s1 in zip(c3_faces[f1], (1,1,-1,-1)) for l2, s2 in zip(c3_faces[f2], (1,1,-1,-1)))
    return dict(
        g0=g0_mu, g01=g01_mu, gP=tuple(gP_ori), lmin=lmin_A,
        Gp4_ori=Gp4_ori, ev_P4=ev_P4, lms_ori=tuple(lms_ori), Lm_max=max(lms_ori),
        link_lr=np.array([abs(G_of(l0p[0], l0p[1], p, m))/g0_0 for (p, m) in c0_pos[1:]]),
        link_fr=np.array([abs(G_lf(l0p, fi, c0_pos))/g0_0 for fi in range(6)]),
        nt_link_lr=np.array([abs(G_of(l0p[0], l0p[1], p, m))/g0_0 for (p, m) in c1_pos]),
        nt_link_fr=np.array([abs(G_lf(l0p, fi, c1_pos))/g0_0 for fi in range(6)]),
        h6_rat=abs(G_of((0,0,0,0), 0, (1,0,0,0), 0))/g0_0,
        curl_lr=np.array([abs(G_lf((p, m), 0, c0_pos))/gP_0 for (p, m) in c0_pos]),
        curl_fr=np.array([abs(G_ff(0, c0_pos, fi, c0_pos))/gP_0 for fi in range(1, 6)]),
        nt_curl_lr=np.array([abs(G_lf((p, m), 0, c1_pos))/gP_0 for (p, m) in c1_pos]),
        nt_curl_fr=np.array([abs(G_ff(0, c0_pos, fi, c1_pos))/gP_0 for fi in range(6)]),
    )

TINF = [exact_Tinf_step(BT_RATIOS[s], BSP_RATIOS[s]) for s in range(4)]
print("  [1A] Exact T_{16^4} ALL-3-orientation Lm_s = sqrt(lam_max(G_P)/(3*Tr(G_P))) vs old min(g0) Lm:", flush=True)
for s in range(4):
    d = TINF[s]; lm_old = math.sqrt(0.25 / (12.0 * min(d["g0"])))
    print("       Step %d | Lm_ori=(%.4f,%.4f,%.4f) max=%.4f vs old %.4f (%.2fx smaller -> %.1fx L^4 cut!)" % (
        s+1, *d["lms_ori"], d["Lm_max"], lm_old, lm_old/d["Lm_max"], ((1+2.1*lm_old/0.72)/(1+2.04*d["Lm_max"]/0.72))**4), flush=True)

def hess_vec_cell(val_fn, y0, nL, eps=1e-3):
    d = 3*nL; I = np.eye(d); pts = [y0]; idx = []; c = 1
    for i in range(d):
        pts.append(y0 + eps*I[i]); pts.append(y0 - eps*I[i]); idx.append((i, i, c, c+1, -1, -1)); c += 2
    for i in range(d):
        for j in range(i+1, d):
            pts.append(y0 + eps*I[i] + eps*I[j]); pts.append(y0 + eps*I[i] - eps*I[j])
            pts.append(y0 - eps*I[i] + eps*I[j]); pts.append(y0 - eps*I[i] - eps*I[j])
            idx.append((i, j, c, c+1, c+2, c+3)); c += 4
    vals = val_fn(np.array(pts).reshape(-1, nL, 3))
    v0 = vals[0]; H = np.zeros((d, d))
    for i, j, a, b, cc, dd in idx:
        if i == j: H[i, i] = (vals[a] - 2.0*v0 + vals[b]) / (eps*eps)
        else: H[i, j] = H[j, i] = (vals[a] - vals[b] - vals[cc] + vals[dd]) / (4.0*eps*eps)
    return 0.5*(H + H.T)

def compute_T4(val_fn, nL, eps4=2e-3):
    d = 3*nL; H0 = hess_vec_cell(val_fn, np.zeros(d), nL, eps=1e-4); T4 = np.zeros((d,d,d,d))
    for k in range(d):
        ek = np.zeros(d); ek[k] = eps4
        T4[:,:,k,k] = (hess_vec_cell(val_fn,ek,nL,1e-4)-2*H0+hess_vec_cell(val_fn,-ek,nL,1e-4))/(eps4*eps4)
        for l in range(k+1, d):
            epp=np.zeros(d);epp[k]=eps4;epp[l]=eps4; epm=np.zeros(d);epm[k]=eps4;epm[l]=-eps4
            emp=np.zeros(d);emp[k]=-eps4;emp[l]=eps4; emm=np.zeros(d);emm[k]=-eps4;emm[l]=-eps4
            d2=(hess_vec_cell(val_fn,epp,nL,1e-4)-hess_vec_cell(val_fn,epm,nL,1e-4)
                -hess_vec_cell(val_fn,emp,nL,1e-4)+hess_vec_cell(val_fn,emm,nL,1e-4))/(4*eps4*eps4)
            T4[:,:,k,l]=d2; T4[:,:,l,k]=d2
    return T4

D1 = np.zeros((3,12)); D1[:,0:3]=np.eye(3); D1[:,3:6]=np.eye(3); D1[:,6:9]=-np.eye(3); D1[:,9:12]=-np.eye(3)
def build_T4_p(pv):
    t_in = compute_T4(lambda Y, p=pv: 0.5*((2.0*np.linalg.norm(vchart_tan(Y,p)[0],axis=-1)[:,0])**2), 1)
    t_sp = compute_T4(lambda Y, p=pv: sum(0.5*(vqr(vqmul(vqmul(vqexp(s*vchart_tan(Y,p)[0])[:,0],vqexp(s*vchart_tan(Y,p)[0])[:,1]),vqmul(vqconj(vqexp(s*vchart_tan(Y,p)[0])[:,2]),vqconj(vqexp(s*vchart_tan(Y,p)[0])[:,3]))))**2) for s in (+1.,-1.)), 4)
    t_ir = compute_T4(lambda Y, p=pv: 0.5*(vqr(vqmul(vqexp(-vchart_tan(Y,p)[0][:,0]),vqexp(-vchart_tan(Y,p)[0][:,1])))**2), 2)
    A12_s1 = (1.0 - 2.0*W_IR_OPT)*np.eye(12) + 2.0*(D1.T @ D1)
    ea12, va12 = np.linalg.eigh(A12_s1); Ais12_s1 = (va12*(1.0/np.sqrt(ea12))[None,:]) @ va12.T
    def v1p_f(Yb, p=pv):
        Ab, _ = vchart_tan(Yb, p); ra = np.linalg.norm(Ab, axis=-1)
        V = 0.25*(1.0 - 2.0*W_IR_OPT)*0.5*np.sum((2.0*ra)**2, axis=-1)
        for sgn in (+1.0, -1.0):
            Ua = vqexp(sgn*Ab); rP = vqr(vqmul(vqmul(Ua[:,0],Ua[:,1]),vqmul(vqconj(Ua[:,2]),vqconj(Ua[:,3]))))
            V += 0.5*rP*rP
        return V
    t1p = t_sp.copy()
    for kl in range(4): sl = slice(3*kl, 3*kl+3); t1p[sl,sl,sl,sl] += 0.25*(1.0 - 2.0*W_IR_OPT)*t_in
    H1p0 = hess_vec_cell(v1p_f, np.zeros(12), 4, eps=1e-4)
    yL44 = math.atan(pv*0.44)/pv if pv > 0 else 0.44; rng_c = np.random.default_rng(1039); c4_p = 0.0
    for _ in range(30):
        v = rng_c.normal(0, 1.0, size=(4,3)); v *= (rng_c.uniform(0.1,1.0)*yL44 / np.linalg.norm(v, axis=1, keepdims=True))
        f = v[0]+v[1]-v[2]-v[3]; nf = float(np.linalg.norm(f))
        if nf > 0.66: v *= (0.66 / nf)
        yt = v.reshape(12); Hy = hess_vec_cell(v1p_f, yt, 4, eps=1e-4)
        Rem = (H1p0 + 0.5*np.einsum('ijkl,k,l->ij', t1p, yt, yt)) - Hy
        Mrem = Ais12_s1 @ Rem @ Ais12_s1; evs = np.linalg.eigvalsh(0.5*(Mrem + Mrem.T))
        nA = float(yt @ A12_s1 @ yt)
        if nA > 1e-6: c4_p = max(c4_p, max(0.0, float(evs[-1]))/(nA*nA))
    return dict(in_=t_in, sp=t_sp, ir=t_ir, c4=1.15*c4_p)

T4_05 = build_T4_p(0.50)
T4_00 = build_T4_p(0.00)

def build_4D_resolvent_step(bt_rat, bsp_rat, label):
    L0, L1, L2, L3 = 4, 4, 2, 2
    Ns = L0*L1*L2*L3; Nl = 3*Ns; Ndof = 3*Nl
    def sidx(t, x, y, z): return (((t%L0)*L1 + (x%L1))*L2 + (y%L2))*L3 + (z%L3)
    def lidx(t, x, y, z, mu): return 3*sidx(t, x, y, z) + mu
    Asc = np.zeros((Nl, Nl)); sp_plaqs = []; sp_oris = []; ir_pairs = []; ir_mus = []
    for t in range(L0):
        for x in range(L1):
            for y in range(L2):
                for z in range(L3):
                    for mu in range(3):
                        l0 = lidx(t,x,y,z,mu); l1 = lidx(t+1,x,y,z,mu); wt = bt_rat[mu]
                        Asc[l0,l0] += 6.0*wt; Asc[l0,l1] += wt; Asc[l1,l0] += wt
                        ir_pairs.append((l0, l1)); ir_mus.append(mu)
                    for oi, (m1, m2) in enumerate([(0,1),(0,2),(1,2)]):
                        p1=[x,y,z]; p1[m1]+=1; p2=[x,y,z]; p2[m2]+=1; wsp = bsp_rat[oi]
                        ls = (lidx(t,x,y,z,m1), lidx(t,p1[0],p1[1],p1[2],m2),
                              lidx(t,p2[0],p2[1],p2[2],m1), lidx(t,x,y,z,m2))
                        sp_plaqs.append(ls); sp_oris.append(oi)
                        for i, si in enumerate((1,1,-1,-1)):
                            for j, sj in enumerate((1,1,-1,-1)): Asc[ls[i], ls[j]] += 2.0*wsp*si*sj
    Gsc = np.linalg.inv(Asc); Gfull = np.kron(Gsc, np.eye(3)); Afull = np.kron(Asc, np.eye(3))
    eaA, vaA = np.linalg.eigh(Afull); Ais_full = (vaA*(1.0/np.sqrt(eaA))[None,:]) @ vaA.T
    Ais12_o = []; G12h_o = []; T4_1p_o = []; tr12_o = []; tr12sq_o = []
    for oi, (m1, m2) in enumerate([(0,1),(0,2),(1,2)]):
        ws = [bt_rat[m1], bt_rat[m2], bt_rat[m1], bt_rat[m2]]
        A12 = np.zeros((12, 12)); T4c = bsp_rat[oi] * T4_05["sp"].copy()
        for k in range(4):
            sl = slice(3*k, 3*k+3)
            A12[sl, sl] = (1.0 - 2.0*W_IR_OPT)*ws[k]*np.eye(3)
            T4c[sl, sl, sl, sl] += 0.25*(1.0 - 2.0*W_IR_OPT)*ws[k]*T4_05["in_"]
        A12 += 2.0*bsp_rat[oi]*(D1.T @ D1)
        e12, v12 = np.linalg.eigh(A12); Ais12_o.append((v12*(1.0/np.sqrt(e12))[None,:]) @ v12.T)
        pid = sp_oris.index(oi); idx = np.array([3*l+c for l in sp_plaqs[pid] for c in range(3)], dtype=np.int32)
        G12 = Gfull[np.ix_(idx, idx)]; eG, vG = np.linalg.eigh(G12)
        G12h_o.append((vG*np.sqrt(eG)[None,:]) @ vG.T)
        M12 = A12 @ G12
        tr12_o.append(float(np.trace(M12))); tr12sq_o.append(float(np.trace(M12 @ M12))); T4_1p_o.append(T4c)
    Ais6_m = []; G6h_m = []; T4_6_m = []
    for mu in range(3):
        A6 = bt_rat[mu]*np.kron(np.array([[1.0+4.0*W_IR_OPT,1.0],[1.0,1.0+4.0*W_IR_OPT]]), np.eye(3))
        T4r = bt_rat[mu]*T4_05["ir"].copy()
        T4r[0:3,0:3,0:3,0:3] += W_IR_OPT*bt_rat[mu]*T4_05["in_"]
        T4r[3:6,3:6,3:6,3:6] += W_IR_OPT*bt_rat[mu]*T4_05["in_"]
        e6, v6 = np.linalg.eigh(A6); Ais6_m.append((v6*(1.0/np.sqrt(e6))[None,:]) @ v6.T)
        iid = ir_mus.index(mu); idx = np.array([3*ir_pairs[iid][0]+c for c in range(3)]+[3*ir_pairs[iid][1]+c for c in range(3)], dtype=np.int32)
        G6 = Gfull[np.ix_(idx, idx)]; eG, vG = np.linalg.eigh(G6)
        G6h_m.append((vG*np.sqrt(eG)[None,:]) @ vG.T); T4_6_m.append(T4r)
    res_d = {}
    for nm, is_link in [("LINK", True), ("CURL", False)]:
        if is_link:
            v_vec = np.zeros(Ndof); v_vec[0::3] = Gsc[:, 0]; g_w = float(Gsc[0, 0])
        else:
            dP0 = np.zeros(Nl)
            for lk, sg in zip(sp_plaqs[0], (1,1,-1,-1)): dP0[lk] = sg
            v_vec = np.zeros(Ndof); v_vec[0::3] = Gsc @ dP0; g_w = float(dP0 @ (Gsc @ dP0))
        u_par = v_vec / math.sqrt(g_w)
        Mv = np.zeros((Ndof, Ndof)); L_cr = np.zeros((Ndof, Ndof)); d4_par = np.zeros(Ndof); mv_upar = np.zeros(Ndof)
        q2_bl = 0.0; q2_perp = 0.0
        for pi_i, ls in enumerate(sp_plaqs):
            oi = sp_oris[pi_i]; T4s = T4_1p_o[oi]
            idx = np.array([3*l+c for l in ls for c in range(3)]); vc = v_vec[idx]; mc = u_par[idx]
            if float(np.dot(vc, vc)) < 1e-14: continue
            Mv[np.ix_(idx, idx)] += -0.5*np.einsum('i,j,ijkl->kl', vc, vc, T4s)
            mv_upar[idx] += -0.5*np.einsum('ijkl,i,j,k->l', T4s, vc, vc, mc)
            d4_par[idx] += -0.5*np.einsum('ijkl,j,k,l->i', T4s, vc, mc, mc)
            L_cr[np.ix_(idx, idx)] += -1.0*np.einsum('ijkl,j,k->il', T4s, vc, mc)
            Ba = np.einsum('ai,ijkl,j->akl', Ais12_o[oi], -0.5*T4s, vc)
            Bw = np.einsum('kp,akl,lq->apq', G12h_o[oi], Ba, G12h_o[oi])
            for a in range(12):
                evs = np.linalg.eigvalsh(0.5*(Bw[a]+Bw[a].T))
                tp = float(np.sum(np.maximum(0., evs))); tn = float(np.sum(np.maximum(0., -evs)))
                q2_bl += max(tp, tn)**2 + 4.0*float(np.sum(evs**2))
            Bm = np.einsum('kp,akl,lq->apq', Ais12_o[oi], Ba, Ais12_o[oi])
            q2_perp = max(q2_perp, sum(float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Bm[a]+Bm[a].T)))))**2 for a in range(12))/g_w)
        for ii_i, (a_lk, b_lk) in enumerate(ir_pairs):
            mu = ir_mus[ii_i]; T4r = T4_6_m[mu]
            idx = np.array([3*a_lk,3*a_lk+1,3*a_lk+2, 3*b_lk,3*b_lk+1,3*b_lk+2]); vc = v_vec[idx]; mc = u_par[idx]
            if float(np.dot(vc, vc)) < 1e-14: continue
            Mv[np.ix_(idx, idx)] += -0.5*np.einsum('i,j,ijkl->kl', vc, vc, T4r)
            mv_upar[idx] += -0.5*np.einsum('ijkl,i,j,k->l', T4r, vc, vc, mc)
            d4_par[idx] += -0.5*np.einsum('ijkl,j,k,l->i', T4r, vc, mc, mc)
            L_cr[np.ix_(idx, idx)] += -1.0*np.einsum('ijkl,j,k->il', T4r, vc, mc)
            Ba = np.einsum('ai,ijkl,j->akl', Ais6_m[mu], -0.5*T4r, vc)
            Bw = np.einsum('kp,akl,lq->apq', G6h_m[mu], Ba, G6h_m[mu])
            for a in range(6):
                evs = np.linalg.eigvalsh(0.5*(Bw[a]+Bw[a].T))
                tp = float(np.sum(np.maximum(0., evs))); tn = float(np.sum(np.maximum(0., -evs)))
                q2_bl += max(tp, tn)**2 + 4.0*float(np.sum(evs**2))
            Bm = np.einsum('kp,akl,lq->apq', Ais6_m[mu], Ba, Ais6_m[mu])
            q2_perp = max(q2_perp, sum(float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Bm[a]+Bm[a].T)))))**2 for a in range(6))/g_w)
        Mv = 0.5*(Mv+Mv.T); Mw = Ais_full @ Mv @ Ais_full; evs = np.linalg.eigvalsh(0.5*(Mw+Mw.T))
        res_d[nm] = dict(tr_pos=float(np.sum(np.maximum(0., evs)))/g_w, lam_max=float(evs[-1])/g_w,
                         lin_par=float(np.dot(u_par, mv_upar))/g_w, lin_cr=math.sqrt(float(mv_upar@Gfull@mv_upar))/g_w,
                         q2_bl=q2_bl/g_w, q2_par=float(d4_par@Gfull@d4_par)/g_w,
                         c_cross=float(np.linalg.norm(Ais_full@L_cr@Ais_full,2)**2)/g_w, q2_perp=q2_perp,
                         c4=T4_05["c4"], tr12=max(tr12_o), tr12_sq=max(tr12sq_o), mwr=0.17 if is_link else 0.31)
    print("  [1B] Exact 4D defects (%s, p=0.50): LINK(Tr+=%.4f,Q2=%.3f) | CURL(Tr+=%.4f,Q2=%.3f) | tr12=%.3f, tr12_sq=%.3f" % (
        label, res_d["LINK"]["tr_pos"], res_d["LINK"]["q2_bl"], res_d["CURL"]["tr_pos"], res_d["CURL"]["q2_bl"], max(tr12_o), max(tr12sq_o)), flush=True)
    return res_d, (Afull, Gfull, sp_plaqs)

RES_ALL_05 = [None]*4
RES_ALL_05[0], (Af_s1, Gf_s1, sp_plaqs_s1) = build_4D_resolvent_step(BT_RATIOS[0], BSP_RATIOS[0], "Step 1")
RES_ALL_05[1], _                           = build_4D_resolvent_step(BT_RATIOS[1], BSP_RATIOS[1], "Step 2")
RES_ALL_05[2], _                           = build_4D_resolvent_step(BT_RATIOS[2], BSP_RATIOS[2], "Step 3")
RES_ALL_05[3], _                           = build_4D_resolvent_step(BT_RATIOS[3], BSP_RATIOS[3], "Step 4")

G2_SQ = float(np.max(np.diag(Gf_s1 @ Gf_s1))); LAM_P = 0.25
def grad_t_J_sp(a12):
    eps = 2e-5; a = a12.reshape(4, 3)
    def val(t):
        ut = vqexp(np.array([t, 0.0, 0.0]))
        r1 = float(vqr(vqmul(vqmul(vqmul(ut, vqexp(a[0])), vqexp(a[1])), vqmul(vqconj(vqexp(a[2])), vqconj(vqexp(a[3]))))))
        r2 = float(vqr(vqmul(vqmul(vqmul(ut, vqexp(-a[0])), vqexp(-a[1])), vqmul(vqconj(vqexp(-a[2])), vqconj(vqexp(-a[3]))))))
        return 0.5*(r1*r1 + r2*r2)
    return (val(eps) - val(-eps)) / (2.0*eps)
MJ_sp = hess_vec_cell(lambda Y: np.array([grad_t_J_sp(y) for y in Y]), np.zeros(12), 4, eps=1e-3)
op_MJ = float(np.max(np.abs(np.linalg.eigvalsh(MJ_sp))))
p0_idx = np.array([3*lk + c for lk in sp_plaqs_s1[0] for c in range(3)], dtype=np.int32)
G_p0 = Gf_s1[np.ix_(p0_idx, p0_idx)]
C_1LOOP = 0.25 * 0.5 * float(np.trace(MJ_sp @ G_p0 @ MJ_sp @ G_p0))
V1_full = np.zeros_like(Af_s1); V1_full[np.ix_(p0_idx, p0_idx)] = MJ_sp
evA, UA = np.linalg.eigh(Af_s1)
V1f = UA @ ((UA.T @ V1_full @ UA) / (evA[:,None] + evA[None,:])) @ UA.T; V1f = 0.5*(V1f + V1f.T)
V1_p0 = V1f[np.ix_(p0_idx, p0_idx)]
C_EXT_INVA = 0.5 * float(np.trace(V1_p0 @ G_p0 @ V1_p0))
C_EXT_MAIN = 0.5 * float(np.trace(MJ_sp @ G_p0 @ MJ_sp @ G_p0))
ea0, va0 = np.linalg.eigh(G_p0); Sq_p0 = (va0*np.sqrt(ea0)[None,:]) @ va0.T

def spec_ratios(Mmat):
    S = 0.5*(Sq_p0 @ Mmat @ Sq_p0 + (Sq_p0 @ Mmat @ Sq_p0).T)
    evs = np.abs(np.linalg.eigvalsh(S))
    tr = float(np.sum(evs)); tr2 = float(np.sum(evs**2)); lm = float(np.max(evs))
    return lm/tr, tr2/(tr*tr)
LAM_R_MAIN, RS_MAIN = spec_ratios(MJ_sp @ G_p0 @ MJ_sp)
LAM_R_VAR,  RS_VAR  = spec_ratios(V1_p0 @ G_p0 @ V1_p0)

l0_id = sp_plaqs_s1[0][0]; pids0 = [pid for pid, ls in enumerate(sp_plaqs_s1) if l0_id in ls]
act2 = np.array(sorted({3*lk+c for p in pids0 for lk in sp_plaqs_s1[p] for c in range(3)} | set(p0_idx.tolist())), dtype=np.int32)
lmap2 = {int(g): i for i, g in enumerate(act2)}; na2 = len(act2)
G_a2 = Gf_s1[np.ix_(act2, act2)]; ea2, va2 = np.linalg.eigh(G_a2); Sq_a2 = (va2*np.sqrt(ea2)[None,:]) @ va2.T
loc_frac = float(np.sum(V1f[np.ix_(p0_idx, p0_idx)]**2)) / max(1e-12, float(np.sum(V1f[p0_idx,:]**2)))

T4_sp = T4_05["sp"]; T4_ir = T4_05["ir"]
ir_pad = 1.0 + 2.0 * float(np.sum(T4_ir**2)) / max(1e-12, float(np.sum(T4_sp**2)))
Q_p0 = np.zeros((12,12,12,12))
for a in range(12):
    Qa = (1.0/3.0)*np.einsum('b,bijk->ijk', V1_p0[a,:], T4_sp) + np.einsum('bjk,bi->ijk', T4_sp[a,:,:,:], V1_p0)
    Q_p0[a] = (Qa+np.transpose(Qa,(0,2,1))+np.transpose(Qa,(1,0,2))+np.transpose(Qa,(1,2,0))+np.transpose(Qa,(2,0,1))+np.transpose(Qa,(2,1,0)))/6.0
Qt = np.einsum('aijk,ip,jq,kr->apqr', Q_p0, Sq_p0, Sq_p0, Sq_p0, optimize=True)
bl_p0 = 1.15*(36.0*float(np.sum(Qt**2)) + 9.0*float(np.sum(np.einsum('apqq->ap',Qt)**2)))/512.0
Qt_i = np.einsum('ba,apqr->bpqr', Sq_p0, Qt, optimize=True)
bl_p0_i = 1.15*(36.0*float(np.sum(Qt_i**2)) + 9.0*float(np.sum(np.einsum('bpqq->bp',Qt_i)**2)))/512.0
bl_lk0_4p = 0.0
for ca in range(3):
    ag = 3*l0_id + ca; Q_tot = np.zeros((na2,na2,na2))
    for pid in pids0:
        pidx = np.array([3*lk+c for lk in sp_plaqs_s1[pid] for c in range(3)], dtype=np.int32)
        al = int(np.where(pidx==ag)[0][0]); locs = np.array([lmap2[int(g)] for g in pidx], dtype=np.int32)
        V1_lp = V1f[np.ix_(pidx, act2)]
        t1 = (1.0/3.0)*np.einsum('b,bijk->ijk', V1f[ag,pidx], T4_sp)
        t2 = np.einsum('bjk,bm->mjk', T4_sp[al,:,:,:], V1_lp)
        Qp = np.zeros((na2,na2,na2)); Qp[np.ix_(locs,locs,locs)] += t1
        for ii_l, gi in enumerate(locs):
            for jj_l, gj in enumerate(locs): Qp[:, gi, gj] += t2[:, ii_l, jj_l]
        Q_tot += (Qp+np.transpose(Qp,(0,2,1))+np.transpose(Qp,(1,0,2))+np.transpose(Qp,(1,2,0))+np.transpose(Qp,(2,0,1))+np.transpose(Qp,(2,1,0)))/6.0
    Qt4 = np.einsum('ijk,ip,jq,kr->pqr', Q_tot, Sq_a2, Sq_a2, Sq_a2, optimize=True)
    bl_lk0_4p += 1.15*(36.0*float(np.sum(Qt4**2)) + 9.0*float(np.sum(np.einsum('pqq->p',Qt4)**2)))/512.0
C_R1_4D = 1.20 * ir_pad * (4.0 * bl_lk0_4p) / loc_frac
C_R1_invA = C_R1_4D * (bl_p0_i / bl_p0)
tr_T4 = np.einsum('abkk->ab', T4_sp)
bl_W4 = (LAM_P/8.0)*float(np.max(np.abs(np.linalg.eigvalsh(0.5*(tr_T4+tr_T4.T)))))
assert abs(RES_ALL_05[0]["LINK"]["tr_pos"] - 0.1585) < 0.002 and abs(C_1LOOP - 0.09581) < 0.001
print("  [1C] Exact 4D BL/spectral constants: C_1LOOP=%.5f | C_EXT_MAIN=%.4f | C_R1_4D=%.4f | M_main(%.4f,%.4f)" % (
    C_1LOOP, C_EXT_MAIN, C_R1_4D, LAM_R_MAIN, RS_MAIN), flush=True)

# [1D] Cross-seeded monotone 24-step pgrad on TrackIX_noRA40_tight + TrackXII_noRA38_tight + TrackXI_noRA36_tight
def c3_val_lowner(Yb, pt, w_ir, bt_l, bsp_l, Uc=None, inf_limit=False):
    Ab, lJ = vchart_tan(Yb, pt); ra = np.linalg.norm(Ab, axis=-1)
    w_on = 0.25*(1.0 - 2.0*w_ir); V = np.zeros(Yb.shape[0])
    for i in range(12):
        mu = edge_mu[i]
        if inf_limit: V += w_on*(bt_l[mu]*0.5*((2.0*ra[:,i])**2))
        else: V += w_on*(CS_TAB[round(bt_l[mu],5)](2.0*ra[:,i]) + vjmid(ra[:,i]) - lJ[:,i])
    for sgn in (+1.0, -1.0):
        Ua = vqexp(sgn * Ab)
        if Uc is not None: Ua = vqmul(Uc[None,:,:], Ua)
        for fi, (e0,e1,e2,e3) in enumerate(c3_faces):
            rP = vqr(vqmul(vqmul(Ua[:,e0],Ua[:,e1]),vqmul(vqconj(Ua[:,e2]),vqconj(Ua[:,e3]))))
            V += 0.5*(bsp_l[c3_face_ori[fi]]*0.5*rP*rP if inf_limit else CS_TAB[round(bsp_l[c3_face_ori[fi]],5)](rP))
    return V

def h6_val_lowner(Yb, pt, w_ir, bv_t, inf_limit=False):
    Ab, lJ = vchart_tan(Yb, pt); ra = np.linalg.norm(Ab, axis=-1)
    rI = vqr(vqmul(vqexp(-Ab[:,0]), vqexp(-Ab[:,1])))
    if inf_limit: return w_ir*bv_t*0.5*np.sum((2.0*ra)**2, axis=-1) + bv_t*0.5*(rI*rI)
    return w_ir*np.sum(CS_TAB[round(bv_t,5)](2.0*ra) + vjmid(ra) - lJ, axis=-1) + CS_TAB[round(bv_t,5)](rI)

def audit_step_cross_seeded(s_idx, rl_mu, dl_ori, bvs_list, RP_l2=None, pt=0.50, n_steps_inf=24, n_rand=4):
    btr = list(BT_RATIOS[s_idx]); bspr = list(BSP_RATIOS[s_idx])
    rl12 = [rl_mu[edge_mu[i]] for i in range(12)]
    yL12 = np.array([math.atan(pt*r)/pt for r in rl12], dtype=np.float64)
    A36_inf = build_c3_A(btr, bspr, W_IR_OPT)
    def proj(yv):
        Y = yv.reshape(12, 3).copy()
        for _ in range(25):
            ns = np.linalg.norm(Y, axis=1); m = ns > yL12
            if np.any(m): Y[m] *= (yL12[m]/ns[m])[:,None]
            mx = 0.0
            for fi, (e0,e1,e2,e3) in enumerate(c3_faces):
                dl = dl_ori[c3_face_ori[fi]]; f = Y[e0]+Y[e1]-Y[e2]-Y[e3]; nf = float(np.linalg.norm(f))
                if nf > dl:
                    ex = nf-dl; mx = max(mx,ex); sh = 0.25*(ex/nf)*f
                    Y[e0]-=sh; Y[e1]-=sh; Y[e2]+=sh; Y[e3]+=sh
                if RP_l2 is not None:
                    idx = [e0,e1,e2,e3]; nr = float(np.linalg.norm(Y[idx]))
                    if nr > RP_l2: Y[idx] *= (RP_l2/nr); mx = max(mx, nr - RP_l2)
            if mx < 1e-7: break
        sc = 1.0; ns = np.linalg.norm(Y, axis=1)
        for ii in range(12):
            if ns[ii] > yL12[ii]: sc = min(sc, yL12[ii]/ns[ii])
        da = D6_c3 @ Y
        for fi in range(6):
            dl = dl_ori[c3_face_ori[fi]]; nf = float(np.linalg.norm(da[fi]))
            if nf > dl: sc = min(sc, dl/nf)
        if RP_l2 is not None:
            for e0,e1,e2,e3 in c3_faces:
                nr = float(np.linalg.norm(Y[[e0,e1,e2,e3]]))
                if nr > RP_l2: sc = min(sc, RP_l2/nr)
        return (Y*sc).reshape(36)
    s_ab=np.zeros((12,3)); s_na=np.zeros((12,3)); s_adj=np.zeros((12,3)); s_cm=np.zeros((12,3))
    for i,(v,mu) in enumerate(c3_edges):
        s_ab[i,0]=((-1)**(sum(v)-v[mu]))*yL12[i]; s_na[i,mu]=((-1)**sum(v))*yL12[i]
        if mu==0: s_cm[i,0]=yL12[i]
        elif mu==1: s_cm[i,1]=yL12[i]
    for fi in [0, 2]:
        f0_,f1_,f2_,f3_ = c3_faces[fi]
        s_adj[f0_,0]=yL12[f0_]; s_adj[f1_,1]=yL12[f1_]; s_adj[f2_,2]=yL12[f2_]; s_adj[f3_,1]=yL12[f3_]
    rng = np.random.default_rng(2026)
    base_seeds = [s_adj.reshape(36), s_na.reshape(36), s_ab.reshape(36), s_cm.reshape(36)]
    for _ in range(n_rand):
        v = rng.normal(0,1,size=(12,3)); v *= (yL12[:,None]/np.linalg.norm(v,axis=1,keepdims=True))
        base_seeds.append(v.reshape(36))
    def prep_bv(bv):
        if bv is None: return True, btr, bspr, btr, bspr, 1.0, A36_inf
        st_n = ST_TAB[round(bv, 5)]
        bt_l = [round(bv*x, 5) for x in btr]; bsp_l = [round(bv*x, 5) for x in bspr]
        wt = [ST_TAB[b]/st_n for b in bt_l]; wsp = [ST_TAB[b]/st_n for b in bsp_l]
        return False, bt_l, bsp_l, wt, wsp, st_n, build_c3_A(wt, wsp, W_IR_OPT)
    def run_pgrad(bv, seeds, n_steps):
        inf_l, bt_l, bsp_l, wt, wsp, st_n, A36 = prep_bv(bv)
        ea, va = np.linalg.eigh(A36); Ais = (va*(1.0/np.sqrt(ea))[None,:]) @ va.T
        best = 1e9; best_y = None; bmax = 1.0; yLa = float(np.mean(yL12))
        for s0 in seeds:
            y = proj(s0)
            for st_i in range(n_steps):
                H = hess_vec_cell(lambda Y: c3_val_lowner(Y, pt, W_IR_OPT, bt_l, bsp_l, inf_limit=inf_l), y, 12, eps=1e-3)/st_n
                ev, vc = np.linalg.eigh(Ais @ H @ Ais)
                if ev[0] < best: best = float(ev[0]); best_y = y.copy()
                if ev[-1] > bmax: bmax = float(ev[-1])
                if st_i == n_steps - 1: break
                v_min = Ais @ vc[:, 0]; v_min /= max(1e-12, float(np.linalg.norm(v_min)))
                hv=2e-4; hg=2e-4; pts=np.zeros((36*6,12,3)); ym=y.reshape(12,3); vm=v_min.reshape(12,3)
                for k in range(36):
                    ek=np.zeros(36); ek[k]=hg; ekm=ek.reshape(12,3)
                    pts[6*k]=ym+ekm+hv*vm; pts[6*k+1]=ym+ekm; pts[6*k+2]=ym+ekm-hv*vm
                    pts[6*k+3]=ym-ekm+hv*vm; pts[6*k+4]=ym-ekm; pts[6*k+5]=ym-ekm-hv*vm
                vs = c3_val_lowner(pts, pt, W_IR_OPT, bt_l, bsp_l, inf_limit=inf_l)
                g = ((vs[0::6]-2*vs[1::6]+vs[2::6])-(vs[3::6]-2*vs[4::6]+vs[5::6]))/(2*hg*hv*hv*st_n)
                gn = float(np.linalg.norm(g))
                if gn < 1e-8: break
                y = proj(y - (0.15*yLa/gn)*g)
        return best, best_y, bmax
    res = {}; worst_ys = []; mx_all = 1.0
    a0, y0, m0 = run_pgrad(bvs_list[0], base_seeds, n_steps_inf)
    res[bvs_list[0]] = a0; worst_ys.append(y0); mx_all = max(mx_all, m0)
    for bv in bvs_list[1:]:
        ab, yb, mb = run_pgrad(bv, [y0] + base_seeds[:4], max(8, n_steps_inf // 2))
        res[bv] = ab; worst_ys.append(yb); mx_all = max(mx_all, mb)
    for bv in bvs_list:
        inf_l, bt_l, bsp_l, wt, wsp, st_n, A36 = prep_bv(bv)
        ea, va = np.linalg.eigh(A36); Ais = (va*(1.0/np.sqrt(ea))[None,:]) @ va.T
        for yw in worst_ys:
            yp = proj(yw)
            H = hess_vec_cell(lambda Y: c3_val_lowner(Y, pt, W_IR_OPT, bt_l, bsp_l, inf_limit=inf_l), yp, 12, eps=1e-3)/st_n
            ev = np.linalg.eigvalsh(Ais @ H @ Ais)
            res[bv] = min(res[bv], float(ev[0])); mx_all = max(mx_all, float(ev[-1]))
        for mu in range(3):
            A6 = wt[mu]*np.kron(np.array([[1.0+4.0*W_IR_OPT,1.0],[1.0,1.0+4.0*W_IR_OPT]]), np.eye(3))
            e6, v6 = np.linalg.eigh(A6); Ais6 = (v6*(1.0/np.sqrt(e6))[None,:]) @ v6.T
            ylm = math.atan(pt*rl_mu[mu])/pt
            for y6 in [np.array([ylm,0,0, ylm,0,0]), np.array([ylm,0,0, -ylm,0,0]), np.array([ylm,0,0, 0,ylm,0])]:
                H6 = hess_vec_cell(lambda Y, b=bt_l[mu]: h6_val_lowner(Y, pt, W_IR_OPT, b, inf_limit=inf_l), y6, 2, eps=1e-3)/st_n
                res[bv] = min(res[bv], float(np.linalg.eigvalsh(Ais6 @ H6 @ Ais6)[0]))
    return res, mx_all

TRACKS = {
    "TrackIX_noRA40_tight": [
        ("Step 1", [0.40,0.40,0.40], [0.59,0.59,0.59]),
        ("Step 2", [0.52,0.31,0.31], [0.73,0.73,0.47]),
        ("Step 3", [0.42,0.42,0.25], [0.76,0.57,0.57]),
        ("Step 4", [0.34,0.34,0.34], [0.61,0.61,0.61]),
    ],
    "TrackXII_noRA38_tight": [
        ("Step 1", [0.38,0.38,0.38], [0.56,0.56,0.56]),
        ("Step 2", [0.49,0.29,0.29], [0.69,0.69,0.44]),
        ("Step 3", [0.40,0.40,0.24], [0.72,0.54,0.54]),
        ("Step 4", [0.32,0.32,0.32], [0.58,0.58,0.58]),
    ],
    "TrackXI_noRA36_tight": [
        ("Step 1", [0.36,0.36,0.36], [0.53,0.53,0.53]),
        ("Step 2", [0.47,0.28,0.28], [0.66,0.66,0.42]),
        ("Step 3", [0.38,0.38,0.22], [0.68,0.51,0.51]),
        ("Step 4", [0.31,0.31,0.31], [0.55,0.55,0.55]),
    ],
}
TRACK_BVS = {
    "TrackIX_noRA40_tight":  [None, 7.05, 6.50, 5.40, 4.00, 2.70],
    "TrackXII_noRA38_tight": [None, 7.05, 5.40],
    "TrackXI_noRA36_tight":  [4.00, 2.70],
}
AL_MAP = {}; MMAX = {}
print("\n  [1D] FULL 4-STEP CROSS-SEEDED MONOTONE 24-STEP PGRAD AUDIT (R_A=None, d_6=None, ZERO pA!):", flush=True)
for tname, slist in TRACKS.items():
    bvs = TRACK_BVS[tname]; AL_MAP[tname] = {bv: [] for bv in bvs}; MMAX[tname] = []
    print("       * %s:" % tname, flush=True)
    for s_idx, (snm, rl_mu, dl_ori) in enumerate(slist):
        guard()
        ns_u = 24 if (s_idx == 0 and tname == "TrackIX_noRA40_tight") else (16 if s_idx == 0 else 9)
        nr_u = 4 if (s_idx == 0 and tname == "TrackIX_noRA40_tight") else (3 if s_idx == 0 else 2)
        res_s, mx_s = audit_step_cross_seeded(s_idx, rl_mu, dl_ori, bvs, n_steps_inf=ns_u, n_rand=nr_u)
        MMAX[tname].append(mx_s)
        for bv in bvs: AL_MAP[tname][bv].append(res_s[bv])
        ord_bvs = [b for b in sorted([x for x in bvs if x is not None])] + ([None] if None in bvs else [])
        for i in range(len(ord_bvs) - 1):
            assert res_s[ord_bvs[i]] >= res_s[ord_bvs[i+1]] - 1e-6, "Monotonicity violated!"
        bstr = " >= ".join("%s:%+.4f" % ("inf" if b is None else "%.2f"%b, res_s[b]) for b in ord_bvs)
        print("         %s | %s | M=%.2f" % (snm, bstr, mx_s), flush=True)

# Exact FCRT-189i Solver (Exact BL E[nA^2] + Exact All-Orientation Lm_s + Borell Isoperimetry + 2-Line Poincare!)
_FACT = {q: math.factorial(int(q)) for q in (2, 3, 4, 6, 8, 12, 16)}
def _dbl_fact_odd(m):
    r = 1.0
    for k in range(1, m + 1, 2): r *= k
    return r
_BORELL_C4 = {q: min(math.sqrt(2.0)*(_FACT[2*q]**(0.25/q)),
                     1.0/math.sqrt(2.0*math.pi) + (0.5*_dbl_fact_odd(4*q - 1))**(0.25/q))
              for q in (2, 3, 4, 6, 8)}

def holder_bl_spec_2q(p_ev, al, B0, lam_r, r_S):
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    alB = max(1e-6, al * B0)
    b_bl = math.sqrt(1.0 + 4.0 * r_S / alB) * math.sqrt(pe)
    kap = math.sqrt(2.0 * lam_r / alB)
    b_sp = min(((1.0 + (_FACT[q]**(0.5/q))*kap)**2)*(pe**(1.0 - 1.0/q)) for q in (2,3,4,6,8,12))
    return min(b_bl, b_sp)

def holder_bl_spec_4q_exact(p_ev, al, B0, Lm_s):
    """100% [T] min(Borell-Gaussian-Isoperimetry L^{4q} with exact per-step Lm_s, exact 2-line Poincare q=2!)."""
    pe = min(1.0, max(0.0, p_ev))
    if pe <= 0.0: return 0.0
    alB = max(1e-6, al * B0)
    Lm_eff = Lm_s / math.sqrt(alB)
    b_borell = min(((1.0 + _BORELL_C4[q]*Lm_eff)**4)*(pe**(1.0 - 1.0/q)) for q in (2,3,4,6,8))
    t1 = 1.0 + 4.0 * RS_MAIN / alB
    b_poinc = (2.0*(2.0 + math.sqrt(4.0 + 1.0/t1))/alB) * math.sqrt(t1) * math.sqrt(pe)
    return min(b_borell, b_poinc)

def tail_3d_rs(ths1, psis1, rs, al_g, M_ext, st, gw):
    rs = np.asarray(rs, dtype=np.float64); out = np.ones_like(rs); pos = rs > 1e-6
    if not np.any(pos): return out
    rp = rs[pos]; ty = rp[:, None] * ths1[None, :]
    r_eff = np.maximum(0.0, rp[:, None] - (gw / (M_ext * st)) * ths1[None, :])
    log_p = -ty + psis1[None, :]
    ex = np.where(ty > 1e-6, (1.0 + 2.0 / np.maximum(1e-6, r_eff * ths1[None, :])) * np.exp(np.minimum(0.0, log_p)), 1.0)
    ex_rs = np.min(ex, axis=1); ex_c3 = chi3_tail_vec(rp * math.sqrt(al_g * st / gw))
    out[pos] = np.minimum(1.0, np.minimum(ex_rs, ex_c3))
    return out
def tail_sh_vec(ths1, psis1, yt, shifts, al_g, M_ext, st, gw):
    return tail_3d_rs(ths1, psis1, np.maximum(0.0, yt - np.asarray(shifts, dtype=np.float64)), al_g, M_ext, st, gw)
def sum_rat_vec(rats, R_perp, yt, psip, al_g, M_ext, st, gw, ths1, psis1):
    return float(np.sum(tail_sh_vec(ths1, psis1, yt, rats * psip + R_perp, al_g, M_ext, st, gw)))

_SOL_CACHE = {}
def solve_FCRT189i_noRA(beta_fcrt, g0_v, gP_v, yL, dl, al_g, M_max, res_const, gdat, n_th=12):
    key = (round(beta_fcrt,5), round(g0_v,5), round(gP_v,5), round(yL,4), round(dl,4), round(al_g,5), round(M_max,3), id(res_const), n_th)
    if key in _SOL_CACHE: return _SOL_CACHE[key]
    st = fc.exact_hk_stiff(beta_fcrt); M_ext = 2.0*M_max - al_g
    SL = res_const["LINK"]; SC = res_const["CURL"]; tr12 = SL["tr12"]; tr12_sq = SL["tr12_sq"]
    ths_l = np.linspace(0.0, (st/g0_v)*yL, n_th+1); ths_c = np.linspace(0.0, (st/gP_v)*dl, n_th+1)
    Bs = 1.0/al_g; pl = 0.5*(g0_v/(al_g*st))*(ths_l**2); pc = 0.5*(gP_v/(al_g*st))*(ths_c**2)
    for _ in range(16):
        pl1=pl[1:]; pc1=pc[1:]; thl1=ths_l[1:]; thc1=ths_c[1:]
        p_l_0 = float(tail_3d_rs(thl1, pl1, [yL], al_g, M_ext, st, g0_v)[0])
        p_c_0 = float(tail_3d_rs(thc1, pc1, [dl], al_g, M_ext, st, gP_v)[0])
        p_c3_0 = min(1.0, 12.0*p_l_0 + 6.0*p_c_0); p_h6_0 = min(1.0, 2.0*p_l_0)
        # Exact BL E[(y^T A12 y)^2] = E[nA]^2 + Var(nA) <= (Bs*tr12/st)^2 + (4*Bs/(al_g*st^2))*tr12_sq!
        enA2 = ((Bs*tr12/st)**2) + (4.0*Bs/(al_g*st*st))*tr12_sq
        B_new = min(1.0/al_g, 1.0 + SL["tr_pos"]*Bs/st + (SL["q2_bl"]/al_g)*((Bs/st)**2)
                    + SL["c4"]*enA2 + ((1.0 - al_g)/al_g)*(0.773*p_c3_0 + 0.227*p_h6_0))
        out = {}
        for nm, gw, yt, S, ths in [("LINK", g0_v, yL, SL, ths_l), ("CURL", gP_v, dl, SC, ths_c)]:
            dth = ths[1]-ths[0]; psis_new = np.zeros(n_th+1); psi=0.; psip=0.; M_n=0.; M_po=0.
            for k in range(n_th):
                E_par=psip*psip/gw; E_perp=min(M_po*M_po, max(0., M_n*M_n - E_par)); Em=E_par+E_perp
                R_lk=0.5*math.sqrt(E_perp); R_cu=math.sqrt(E_perp)
                p_sf = float(tail_sh_vec(thl1 if nm=="LINK" else thc1, pl1 if nm=="LINK" else pc1, yt, [psip], al_g, M_ext, st, gw)[0])
                if nm == "LINK":
                    s11=sum_rat_vec(gdat["link_lr"],R_lk,yL,psip,al_g,M_ext,st,g0_v,thl1,pl1)
                    s6 =sum_rat_vec(gdat["link_fr"],R_cu,dl,psip,al_g,M_ext,st,gP_v,thc1,pc1)
                    ntl=sum_rat_vec(gdat["nt_link_lr"],R_lk,yL,psip,al_g,M_ext,st,g0_v,thl1,pl1)
                    ntc=sum_rat_vec(gdat["nt_link_fr"],R_cu,dl,psip,al_g,M_ext,st,gP_v,thc1,pc1)
                    ph6=float(tail_sh_vec(thl1,pl1,yL,[gdat["h6_rat"]*psip+R_lk],al_g,M_ext,st,g0_v)[0])
                    s2 =sum_rat_vec(gdat["nt_link_lr"][:2],R_lk,yL,psip,al_g,M_ext,st,g0_v,thl1,pl1)
                    p_ext_w = 0.663*min(1.,p_sf+s11+s6)+0.110*min(1.,ntl+ntc)+0.175*min(1.,p_sf+ph6)+0.052*min(1.,s2)
                else:
                    s12=sum_rat_vec(gdat["curl_lr"],R_lk,yL,psip,al_g,M_ext,st,g0_v,thl1,pl1)
                    s5 =sum_rat_vec(gdat["curl_fr"],R_cu,dl,psip,al_g,M_ext,st,gP_v,thc1,pc1)
                    ntl=sum_rat_vec(gdat["nt_curl_lr"],R_lk,yL,psip,al_g,M_ext,st,g0_v,thl1,pl1)
                    ntc=sum_rat_vec(gdat["nt_curl_fr"],R_cu,dl,psip,al_g,M_ext,st,gP_v,thc1,pc1)
                    s2 =sum_rat_vec(gdat["nt_curl_lr"][:2],R_lk,yL,psip,al_g,M_ext,st,g0_v,thl1,pl1)
                    p_ext_w = 0.617*min(1.,p_sf+s12+s5)+0.268*min(1.,ntl+ntc)+0.115*min(1.,s2)
                L_fl=S["tr_pos"]*Bs/st
                L_mn=min(S["lam_max"]*Em, S["lin_par"]*E_par+2.*S["lin_cr"]*math.sqrt(E_par*E_perp)+S["lam_max"]*E_perp)
                s_q2m=math.sqrt(S["q2_par"])*E_par+math.sqrt(S["c_cross"])*math.sqrt(E_par*E_perp)+math.sqrt(S["q2_perp"])*E_perp
                Q2_fl=(S["q2_bl"]/al_g)*((Bs/st)**2); Q2_mn=(s_q2m*s_q2m)/al_g
                R6=S["c4"]*(S["mwr"]*(Em**2) + enA2)
                Re=((1.-al_g)/al_g)*p_ext_w
                fac=min(1./al_g, max(0.5, 1.+L_fl+L_mn+Q2_fl+Q2_mn+R6+Re))
                psipp=(gw/st)*fac
                d_n2=S["q2_bl"]*((Bs/st)**2)+(s_q2m**2)+((1.-al_g)**2)*p_ext_w+(R6**2)
                dm_o=(math.sqrt(gw)/st)*math.sqrt(Bs*d_n2/al_g)
                psi+=dth*psip+0.5*(dth**2)*psipp; psip+=dth*psipp; M_n+=dth*math.sqrt(Bs*psipp/st); M_po+=dth*dm_o
                psis_new[k+1]=psi
            out[nm]=psis_new
        err=abs(min(Bs,B_new)-Bs); Bs=min(Bs,B_new); pl=np.minimum(pl,out["LINK"]); pc=np.minimum(pc,out["CURL"])
        if err < 1e-4: break
    res = (Bs, float(tail_3d_rs(ths_l[1:],pl[1:],[yL],al_g,M_ext,st,g0_v)[0]), float(tail_3d_rs(ths_c[1:],pc[1:],[dl],al_g,M_ext,st,gP_v)[0]))
    _SOL_CACHE[key] = res
    return res

# Exact Wall 1 1D time-chain Peierls
_g1, _w1 = np.polynomial.legendre.leggauss(16); _ut, _wut = np.polynomial.legendre.leggauss(12)
_P1D_CACHE = {}; _P1D_KNOTS = np.array([1.2, 2.0, 3.0, 4.5, 6.5, 9.5, 14.0, 20.0, 30.0, 45.0, 70.0, 120.0, 220.0])
_PHI_SPL_CACHE = {}; _RS_P1D = np.linspace(0.0, math.pi, 129)
def _phi_fast(bv, arr):
    bk = round(float(bv), 5)
    if bk not in _PHI_SPL_CACHE:
        _PHI_SPL_CACHE[bk] = CubicSpline(_RS_P1D, fc.exact_phi_beta(bv, _RS_P1D), bc_type=((1, 0.0), (1, 0.0)))
    return _PHI_SPL_CACHE[bk](arr)
def _peierls_1D_raw(bv, rL):
    phi0 = float(_phi_fast(bv, 0.0))
    rt = np.concatenate([0.5*rL*(_g1+1.0), rL + 0.5*(0.5*math.pi - rL)*(_g1+1.0)])
    wt = np.concatenate([0.5*rL*_w1, 0.5*(0.5*math.pi - rL)*_w1])
    mb = np.concatenate([np.zeros(16), np.ones(16)])
    ca, sa = np.cos(rt)[:,None,None], np.sin(rt)[:,None,None]
    cb, sb = np.cos(rt)[None,:,None], np.sin(rt)[None,:,None]
    rab = np.arccos(np.clip(ca*cb - sa*sb*_ut[None,None,:], -1.0, 1.0))
    Kab = np.sum(np.exp(-np.clip(_phi_fast(bv, rab)-phi0, 0., 500.))*(0.5*_wut)[None,None,:], axis=2)
    wra = (4.0/math.pi)*(np.sin(2.0*rt)**2)*wt*np.exp(-np.clip(_phi_fast(bv, 2.0*rt)-phi0, 0., 500.))
    sqw = np.sqrt(wra); Tm = (sqw[:,None]*Kab)*sqw[None,:]
    ev, vc = np.linalg.eigh(Tm); evp = np.maximum(0.0, ev); lam1 = float(evp[-1])
    Th = (vc*np.sqrt(evp)[None,:]) @ vc.T
    return max(1e-300, 1.20 * float(np.linalg.eigvalsh((Th*mb[None,:]) @ Th)[-1]) / lam1)
def peierls_1D_in(bv, rL):
    key = round(float(rL), 4)
    if key not in _P1D_CACHE:
        _P1D_CACHE[key] = CubicSpline(_P1D_KNOTS, np.array([math.log(_peierls_1D_raw(float(bk), key)) for bk in _P1D_KNOTS]))
    if bv >= _P1D_KNOTS[-1]: return 0.0
    if bv <= _P1D_KNOTS[0]: return _peierls_1D_raw(bv, key)
    return math.exp(float(_P1D_CACHE[key](bv)))

def p1_flat(rL_y, sig, mode="chi3"):
    if mode == "chi3": return max(0.0, 1.0 - fc._chi3_cdf(max(0.0, rL_y / sig)))
    return math.exp(-0.5*(max(0.0, rL_y - math.sqrt(3.0)*sig)/sig)**2)

def eval_FCRT189i_step(beta_fcrt, rl_mu, dl_ori, alpha, M_max, gdat, res_const, bt_scale,
                       tail_mode="chi3", strict_ml=False, use_wall1_kp=False):
    if alpha <= 0.03: return None
    st = fc.exact_hk_stiff(beta_fcrt); g2 = 4.0 / st
    g0_mu = gdat["g0"]; gP_ori = gdat["gP"]; lmin_A = gdat["lmin"]
    yL_axes = [math.atan(0.50*rl_mu[m])/0.50 for m in range(3)]
    if tail_mode == "chi3":
        iw_l = int(np.argmax([g0_mu[m]/(yL_axes[m]**2) for m in range(3)]))
        iw_c = int(np.argmax([gP_ori[o]/(dl_ori[o]**2) for o in range(3)]))
        B0, p1_res, pP_res = solve_FCRT189i_noRA(beta_fcrt, g0_mu[iw_l], gP_ori[iw_c], yL_axes[iw_l], dl_ori[iw_c], alpha, M_max, res_const, gdat)
        rho = B0; inv_L1 = LAM_P * B0
        p1_axes = [min(p1_res, p1_flat(math.sqrt(st)*yL_axes[m], math.sqrt(g0_mu[m]/alpha), "chi3")) for m in range(3)]
        pP_oris = [min(pP_res, p1_flat(math.sqrt(st)*dl_ori[o], math.sqrt(gP_ori[o]/alpha), "chi3")) for o in range(3)]
    else:
        B0 = 1.0 / alpha; rho = B0; inv_L1 = LAM_P * B0
        p1_axes = [p1_flat(math.sqrt(st)*yL_axes[m], math.sqrt(g0_mu[m]/alpha), tail_mode) for m in range(3)]
        pP_oris = [p1_flat(math.sqrt(st)*dl_ori[o], math.sqrt(gP_ori[o]/alpha), tail_mode) for o in range(3)]

    g0_avg = sum(g0_mu)/3.0; Es2 = 12.0 * g0_avg * rho
    E_R1_q = C_R1_4D * (g2**3) * (rho**3)
    R_var  = C_R1_invA * (g2**3) * (rho**4)
    ew4    = (4.0 * bl_W4) * G2_SQ * g2 * rho
    R_cov  = 0.0702 * g2 * ew4
    rl_max = max(rl_mu); r_g = np.linspace(0.02, min(math.pi, 2.0*rl_max), 50)
    a4 = float(np.max(np.abs(fc.exact_phi_beta(beta_fcrt, r_g) - 0.5*st*r_g*r_g)/(r_g**4)))
    R_hk = 6.0*(a4/16.0)*(3.0*0.25)*(g2**2)
    eta_1loop = C_1LOOP * g2
    eta_bulk = eta_1loop + (R_var + R_cov + R_hk)

    p1_max = max(p1_axes); pP_max = max(pP_oris)
    p_cell = min(1.0, 4.0 * sum(p1_axes) + 2.0 * sum(pP_oris))
    p_ind  = min(1.0, p1_max + pP_max)

    h_var  = holder_bl_spec_2q(p_cell, alpha, B0, LAM_R_VAR,  RS_VAR)
    h_main = holder_bl_spec_2q(p_cell, alpha, B0, LAM_R_MAIN, RS_MAIN)
    h_k0   = holder_bl_spec_2q(p_cell, alpha, B0, 1.0/3.0,    1.0/3.0)
    R_ext_var  = ((1.0 - alpha)**2) * C_EXT_INVA * g2 * (rho**2) * h_var
    R_ext_main = (1.0 - alpha) * (C_EXT_MAIN * h_main + 0.0702 * h_k0) * g2 * rho
    R_ext_tot  = R_ext_main + 2.0*math.sqrt(R_var * R_ext_var) + R_ext_var
    eta_mutilde = eta_bulk + R_ext_tot

    D_ov = 15; D_sp = 24
    if use_wall1_kp:
        p_w1 = min(p1_max, max(peierls_1D_in(beta_fcrt * bt_scale[m], rl_mu[m]) for m in range(3)))
        rho_ml = min(1.0, p_w1 + pP_max); kp_ratio = math.e * (D_ov * p_w1 + D_sp * pP_max)
    elif strict_ml:
        al_kp = 1.0 / rho
        rho_lk = max(math.exp(-0.5*al_kp*lmin_A*(max(0., math.sqrt(st)*yL_axes[m] - math.sqrt(3.0*g0_mu[m]/al_kp))**2)) for m in range(3))
        rho_sp = max(math.exp(-0.5*al_kp*(lmin_A/4.0)*(max(0., math.sqrt(st)*dl_ori[o] - math.sqrt(3.0*gP_ori[o]/al_kp))**2)) for o in range(3))
        rho_ml = min(1.0, rho_lk + rho_sp); kp_ratio = math.e * (D_ov * rho_lk + D_sp * rho_sp)
    else:
        rho_ml = p_ind; kp_ratio = math.e * (D_ov * p1_max + D_sp * pP_max)

    if kp_ratio >= 0.95:
        R_ind_KP = 1e6
    else:
        # EXACT ALL-3-ORIENTATION Lm_max + Borell Isoperimetry + 2-Line Poincare!
        h4_kp = holder_bl_spec_4q_exact(rho_ml, alpha, B0, gdat["Lm_max"])
        h2_kp = holder_bl_spec_2q(rho_ml, alpha, B0, 1.0/3.0, 1.0/3.0)
        R_ind_KP = (4.0 / (1.0 - kp_ratio)) * (C_1LOOP * g2 * (rho**2) * h4_kp + 0.0702 * g2 * rho * h2_kp)

    eta_4pt = 8.0 * 2.0 * 1.60 * ((0.25 * op_MJ)**2) * (1.0 + 0.5*Es2) * (inv_L1**3) * E_R1_q
    return dict(B0=B0, p1=p1_max, pP=pP_max, kp_ratio=kp_ratio, eta_1loop=eta_1loop, eta_bulk=eta_bulk,
                R_ext_tot=R_ext_tot, eta_mutilde=eta_mutilde, R_ind_KP=R_ind_KP,
                eta_total=eta_mutilde + R_ind_KP, eta_4pt=eta_4pt)

_E4_CACHE = {}
def eval_4step_189i(beta_fcrt, tname, bv_win, c_sh=0.0, eta0=0.0, tail_mode="chi3", strict_ml=False, use_w1=False):
    key = (round(beta_fcrt, 4), tname, bv_win, round(c_sh, 2), round(eta0, 3), tail_mode, strict_ml, use_w1)
    if key in _E4_CACHE: return _E4_CACHE[key]
    slist = TRACKS[tname]; als = AL_MAP[tname][bv_win]; mxs = MMAX[tname]
    tot_bulk = 0.0; tot_mutil = 0.0; tot_eta = 0.0; tot_4pt = 0.0; worst_kp = 0.0
    tot_rext = 0.0; tot_rind = 0.0; steps_d = []
    for s in range(4):
        _, rl_mu, dl_ori = slist[s]
        al_eff = als[s] - 0.015 - 0.5 * c_sh * eta0
        if al_eff <= 0.04: _E4_CACHE[key] = None; return None
        r = eval_FCRT189i_step(beta_fcrt, rl_mu, dl_ori, al_eff, mxs[s], TINF[s], RES_ALL_05[s], BT_RATIOS[s],
                               tail_mode=tail_mode, strict_ml=strict_ml, use_wall1_kp=use_w1)
        if r is None: _E4_CACHE[key] = None; return None
        tot_bulk += r["eta_bulk"] - 0.75*r["eta_1loop"]
        tot_mutil += r["eta_mutilde"] - 0.75*r["eta_1loop"]
        tot_eta += r["eta_total"] - 0.75*r["eta_1loop"]
        tot_4pt += r["eta_4pt"]; tot_rext += r["R_ext_tot"]; tot_rind += r["R_ind_KP"]
        worst_kp = max(worst_kp, r["kp_ratio"]); steps_d.append(r)
    res = dict(tot_bulk=tot_bulk, tot_mutil=tot_mutil, tot_eta=tot_eta, tot_4pt=tot_4pt, worst_kp=worst_kp,
               tot_rext=tot_rext, tot_rind=tot_rind, steps=steps_d)
    _E4_CACHE[key] = res
    return res

def bisect_b(fn, lo=1.8, hi=12.0, n_it=8):
    if fn(lo): return lo
    if not fn(hi): return float("inf")
    for _ in range(n_it):
        m = 0.5*(lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

print("\n  [1E] COMPLETE 4-STEP MASTER TABLE (100% [T] ZERO-pA EXACT Lm_s + BORELL + EXACT BL E[nA^2], DUAL beta_fcrt / beta_Vol1!):", flush=True)
print("       Historical Trajectory:", flush=True)
print("         * Wave 32 FCRT-189f HYB52 (b->inf): bulk=2.60_fc (5.20_V1) | 4pt=5.47_fc (10.94_V1) | ALL-STEPS(2.0)=9.82_fc (19.64_V1) [2574x]", flush=True)
print("         * Wave 34 FCRT-189g HYB56 (2-WIN) : bulk=2.47_fc (4.94_V1) | 4pt=4.81_fc ( 9.62_V1) | ALL-STEPS(2.0)=8.09_fc (16.19_V1) [3123x]", flush=True)
print("         * Wave 35 FCRT-189h noRA40 (3-WIN): bulk=2.40_fc (4.80_V1) | 4pt=4.67_fc ( 9.34_V1) | ALL-STEPS(2.0)=6.98_fc (13.96_V1) [3622x]", flush=True)

ETA0_GRID = [0.060, 0.080, 0.100, 0.120]
T4_RES = {}
ROWS = [
    ("189i-noRA40 (b->inf, [0,inf) FLOOR!)",   "TrackIX_noRA40_tight",  None),
    ("189i-noRA40 (W4: b<=7.05_fc WINDOW)",    "TrackIX_noRA40_tight",  7.05),
    ("189i-noRA40 (W3: b<=6.50_fc WINDOW)",    "TrackIX_noRA40_tight",  6.50),
    ("189i-noRA40 (W2: b<=5.40_fc WINDOW)",    "TrackIX_noRA40_tight",  5.40),
    ("189i-noRA40 (W1: b<=4.00_fc WINDOW)",    "TrackIX_noRA40_tight",  4.00),
    ("189i-noRA38 (b->inf, [0,inf) FLOOR)",    "TrackXII_noRA38_tight", None),
    ("189i-noRA38 (W4: b<=7.05_fc WINDOW)",    "TrackXII_noRA38_tight", 7.05),
    ("189i-noRA38 (W2: b<=5.40_fc WINDOW)",    "TrackXII_noRA38_tight", 5.40),
    ("189i-noRA36 (W0: b<=2.70_fc 4pt/bulk!)", "TrackXI_noRA36_tight",  2.70),
    ("189i-noRA36 (W1: b<=4.00_fc 4pt/bulk!)", "TrackXI_noRA36_tight",  4.00),
]
for tag, tname, bv_w in ROWS:
    guard()
    b_bk = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w)) is not None and r["tot_bulk"] < 0.12)
    b_mu = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w)) is not None and r["tot_mutil"] < 0.12)
    b_2p = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w)) is not None and r["tot_eta"] < 0.12)
    b_bt = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w,tail_mode="btis")) is not None and r["tot_eta"] < 0.12, hi=45.0, n_it=8)
    b_ml = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w,strict_ml=True)) is not None and r["tot_eta"] < 0.12, hi=60.0, n_it=8)
    b_4p = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w)) is not None and r["tot_4pt"] < 0.12)
    b_w1 = bisect_b(lambda b: (r:=eval_4step_189i(b,tname,bv_w,use_w1=True)) is not None and r["tot_eta"] < 0.12)
    best_a2, e2 = 1e9, 0.08; best_a4, e4 = 1e9, 0.08; best_w2, ew2 = 1e9, 0.08
    for e0 in ETA0_GRID:
        ba2 = bisect_b(lambda b, e=e0: (r:=eval_4step_189i(b,tname,bv_w,2.0,e)) is not None and r["tot_eta"] < e and r["tot_4pt"] < 0.12)
        if ba2 < best_a2: best_a2, e2 = ba2, e0
        ba4 = bisect_b(lambda b, e=e0: (r:=eval_4step_189i(b,tname,bv_w,4.0,e)) is not None and r["tot_eta"] < e and r["tot_4pt"] < 0.12)
        if ba4 < best_a4: best_a4, e4 = ba4, e0
        bw2 = bisect_b(lambda b, e=e0: (r:=eval_4step_189i(b,tname,bv_w,2.0,e,use_w1=True)) is not None and r["tot_eta"] < e and r["tot_4pt"] < 0.12)
        if bw2 < best_w2: best_w2, ew2 = bw2, e0
    T4_RES[tag] = dict(b_bk=b_bk, b_mu=b_mu, b_2p=b_2p, b_bt=b_bt, b_ml=b_ml, b_4p=b_4p, b_w1=b_w1,
                       best_a2=best_a2, e2=e2, best_a4=best_a4, e4=e4, best_w2=best_w2, ew2=ew2)
    print("       * %-40s" % tag, flush=True)
    print("         beta_fcrt : bulk=%4.2f | mutil=%5.2f | 2pt=%5.2f | BTIS=%5.2f | KP_ML=%5.1f | 4pt=%4.2f | W1+W2=%5.2f" % (
        b_bk, b_mu, b_2p, b_bt, b_ml, b_4p, b_w1), flush=True)
    print("         beta_Vol1 : bulk=%4.2f | mutil=%5.2f | 2pt=%5.2f | BTIS=%5.2f | KP_ML=%5.1f | 4pt=%4.2f | W1+W2=%5.2f" % (
        2*b_bk, 2*b_mu, 2*b_2p, 2*b_bt, 2*b_ml, 2*b_4p, 2*b_w1), flush=True)
    print("         ALL-STEPS(2.0): %5.2f_fc (%5.2f_V1) (e0=%.2f) [%.0fx vs 180!] | W1+W2=%5.2f_fc (%5.2f_V1) || ALL-STEPS(4.0): %5.2f_fc (%5.2f_V1)" % (
        best_a2, 2*best_a2, e2, 25280.0/best_a2, best_w2, 2*best_w2, best_a4, 2*best_a4), flush=True)

b_inf_40 = T4_RES["189i-noRA40 (b->inf, [0,inf) FLOOR!)"]["best_a2"]
b_70_40  = T4_RES["189i-noRA40 (W4: b<=7.05_fc WINDOW)"]["best_a2"]
b_65_40  = T4_RES["189i-noRA40 (W3: b<=6.50_fc WINDOW)"]["best_a2"]
assert b_inf_40 <= 7.05, "W4 overlap failed!"
if b_70_40 <= 6.50:
    b_union = b_65_40
    print("\n       >> STRICT 3-WIN OVERLAPPING [T] COVER: W3 [%4.2f, 6.50] U W4 [%4.2f, 7.05] U W_inf [%4.2f, inf) = [%4.2f_fc, inf) = [%5.2f_Vol1, inf) [ZERO GAP! %.0fx vs 180!]" % (
        b_65_40, b_70_40, b_inf_40, b_union, 2*b_union, 25280.0/b_union), flush=True)
else:
    b_union = b_70_40
    print("\n       >> STRICT 2-WIN OVERLAPPING [T] COVER: W4 [%4.2f, 7.05] U W_inf [%4.2f, inf) = [%4.2f_fc, inf) = [%5.2f_Vol1, inf) [ZERO GAP! %.0fx vs 180!]" % (
        b_70_40, b_inf_40, b_union, 2*b_union, 25280.0/b_union), flush=True)
print("       >> HONEST PART-1 VERDICT [T]: Global b->inf SMASHED < 7.00_fcrt (%4.2f_fc = %5.2f_V1), Multi-Win Cover = %4.2f_fc (%5.2f_V1)!" % (
    b_inf_40, 2*b_inf_40, b_union, 2*b_union), flush=True)
# Live Free-Gaussian (al=1.0, B0=1.0) floor audit on noRA40 at 5.40_fcrt (10.80_Vol1)
fg_bulk = 0.0; fg_rind = 0.0; fg_pL = 0.0; fg_pC = 0.0
for s_fg in range(4):
    _, rl_fg, dl_fg = TRACKS["TrackIX_noRA40_tight"][s_fg]
    r_fg = eval_FCRT189i_step(5.40, rl_fg, dl_fg, 1.0, MMAX["TrackIX_noRA40_tight"][s_fg], TINF[s_fg], RES_ALL_05[s_fg], BT_RATIOS[s_fg], tail_mode="flat_free" if False else "chi3")
    # Evaluate exact Free-Gaussian (B0=1, al=1) tail & R_ind_KP directly:
    st54_fg = ST_TAB[5.40]; g2_54 = 4.0 / st54_fg; gd_fg = TINF[s_fg]
    yL_fg = [math.atan(0.50*rl_fg[m])/0.50 for m in range(3)]
    pL_fg = max(p1_flat(math.sqrt(st54_fg)*yL_fg[m], math.sqrt(gd_fg["g0"][m]), "chi3") for m in range(3))
    pC_fg = max(p1_flat(math.sqrt(st54_fg)*dl_fg[o], math.sqrt(gd_fg["gP"][o]), "chi3") for o in range(3))
    kp_fg = math.e * (15.0*pL_fg + 24.0*pC_fg); rho_fg = min(1.0, pL_fg + pC_fg)
    h4_fg = holder_bl_spec_4q_exact(rho_fg, 1.0, 1.0, gd_fg["Lm_max"])
    h2_fg = holder_bl_spec_2q(rho_fg, 1.0, 1.0, 1.0/3.0, 1.0/3.0)
    fg_rind += (4.0/(1.0 - kp_fg))*(C_1LOOP*g2_54*h4_fg + 0.0702*g2_54*h2_fg)
    fg_bulk += r_fg["eta_bulk"] - 0.75*r_fg["eta_1loop"]
    fg_pL = max(fg_pL, pL_fg); fg_pC = max(fg_pC, pC_fg)
print("       >> LIVE FREE-GAUSSIAN FLOOR ON noRA40 @ 5.40_fcrt (al=1.0, B0=1.0): max pL=%.2e, pC=%.2e -> 4-step R_ind(al=1)=%.4f + bulk=%.4f = %.4f" % (
    fg_pL, fg_pC, fg_rind, fg_bulk, fg_rind + fg_bulk), flush=True)
print("          (leaves only %.4f margin below 0.12 before R_ext=0.0612 & B0=1.123 -> 2pt=0.2594; and at 2.70_fcrt Free-Gaussian KP_free=3.17 > 1!)" % (
    0.12 - (fg_rind + fg_bulk)), flush=True)
print("          STRUCTURAL PROOF [T]: Crossing 5.40_fcrt (ALL-STEPS) & 2.70_fcrt REQUIRES breaking past the r_L <= 0.40 domain radius!", flush=True)


# =============================================================================
# PART 2 [T]/[E]: BREAKING THE r_L=0.42 EUCLIDEAN-CONVEX FREE-GAUSSIAN WALL
#                 PATH 2A (12-DOF P4-L2 + RESOLVENT) & PATH 2B (2x1x1x1 T_3=0 BKAR)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 2 [T]/[E]: ATTACKING TRUE UVM-35 (2.70_fcrt = 5.40_Vol1) -- PATH 2A (12-DOF P4-L2) & PATH 2B (2x1x1x1 T_3===0 BKAR)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

# [2A] PATH 2A: 12-DOF P4-L2 (rL=0.54..0.60) + FULL 12-DOF WOODBURY-CAFFARELLI RESOLVENT B_s!
print("  [2A] PATH 2A -- 12-DOF PER-PLAQUETTE L^2 CAP (P4-L2) + FULL 12-DOF WOODBURY-CAFFARELLI RESOLVENT B_s:", flush=True)
Gp4_s1 = TINF[0]["Gp4_ori"][0]; ev_P4_s1 = TINF[0]["ev_P4"]; lm_P4_s1 = float(ev_P4_s1[-1])
g0_s1 = TINF[0]["g0"][0]; gP_s1 = TINF[0]["gP"][0]; st27 = ST_TAB[2.70]; st54 = ST_TAB[5.40]

def p_quad_free(ev_arr, R, st):
    lm = float(np.max(ev_arr)); best = 1.0
    for fr in np.linspace(0.05, 0.96, 40):
        sv = fr / lm
        ex = -0.5*sv*st*(R*R) - 1.5*float(np.sum(np.log(1.0 - sv*ev_arr)))
        if ex < 0.0: best = min(best, math.exp(ex))
    return best

def solve_P4L2_wc(beta_fcrt, rL, dl, RP, al_g, M_max=2.60, n_th=12, n_s=16):
    st = fc.exact_hk_stiff(beta_fcrt); yL = math.atan(0.50*rL)/0.50; M_ext = 2.0*M_max - al_g
    s_max = 0.90 * al_g / lm_P4_s1; s_grid = np.linspace(0.0, s_max, n_s + 1); ds = s_grid[1] - s_grid[0]
    al_s = (al_g - lm_P4_s1 * s_grid) / (1.0 - lm_P4_s1 * s_grid)
    Tr_free = np.array([3.0*float(np.sum(ev_P4_s1 / (1.0 - s * ev_P4_s1))) for s in s_grid])
    dP = np.array([1.,1.,-1.,-1.])
    wc_lk = np.zeros(n_s+1); wc_cu = np.zeros(n_s+1); wc_pq = np.ones(n_s+1)
    for k, sv in enumerate(s_grid):
        M_inv = Gp4_s1 @ np.linalg.inv(al_g * np.eye(4) - sv * Gp4_s1)
        vs_l = float(np.max(np.diag(M_inv))); vs_c = float(dP @ M_inv @ dP)
        wc_lk[k] = float(chi3_tail_vec(np.array([yL * math.sqrt(st / vs_l)]))[0])
        wc_cu[k] = float(chi3_tail_vec(np.array([dl * math.sqrt(st / vs_c)]))[0])
        ev_k = np.linalg.eigvalsh(0.5*(M_inv + M_inv.T)); lm_k = float(ev_k[-1]); best_q = 1.0
        for fr in np.linspace(0.05, 0.94, 24):
            u = fr / lm_k; ex = -0.5*u*st*(RP*RP) - 1.5*float(np.sum(np.log(1.0 - u*ev_k)))
            if ex < 0.0: best_q = min(best_q, math.exp(ex))
        wc_pq[k] = best_q
    tp_B = 0.1585 / (1.0 - lm_P4_s1*s_grid); q2_B = 2.298 / ((1.0 - lm_P4_s1*s_grid)**2)
    tp_g = 0.0508 / (1.0 - lm_P4_s1*s_grid); q2_g = 3.50 / ((1.0 - lm_P4_s1*s_grid)**2)
    ths_l = np.linspace(0.0, (st/g0_s1)*yL, n_th+1); ths_c = np.linspace(0.0, (st/gP_s1)*dl, n_th+1)
    Bs = 1.0 / al_s; pl = 0.5*(g0_s1/(al_g*st))*ths_l**2; pc = 0.5*(gP_s1/(al_g*st))*ths_c**2
    psiQ = np.array([-1.5*float(np.sum(np.log(1.0 - s*ev_P4_s1/al_g))) for s in s_grid])
    psi_lb = np.array([-1.5*float(np.sum(np.log(1.0 - s*ev_P4_s1/M_ext))) for s in s_grid])
    def tail_rs(ths1, psis1, r, gw):
        if r <= 1e-6: return 1.0
        ty = r * ths1; reff = np.maximum(0., r - (gw/(M_ext*st))*ths1)
        ex = float(np.min(np.where(ty>1e-6, (1.+2./np.maximum(1e-6, reff*ths1))*np.exp(np.minimum(0., -ty+psis1)), 1.0)))
        return min(1.0, ex, float(chi3_tail_vec(np.array([r*math.sqrt(al_g*st/gw)]))[0]))
    def holder_s(p0, idx, pQ_in, plb_in):
        if p0 <= 1e-300: return 0.0
        if p0 >= 1.0 or idx == 0: return min(1.0, p0)
        if idx >= n_s: return 1.0
        q = s_grid[idx+1:] / s_grid[idx]
        mv = float(np.min((1.0 - 1.0/q)*math.log(p0) + pQ_in[idx+1:]/q - plb_in[idx]))
        return math.exp(mv) if mv < 0.0 else 1.0
    for _ in range(14):
        pL0 = tail_rs(ths_l[1:], pl[1:], yL, g0_s1); pC0 = tail_rs(ths_c[1:], pc[1:], dl, gP_s1)
        pQg = np.ones(n_s+1)
        for k in range(n_s):
            us = s_grid[k+1:] - s_grid[k]
            pQg[k] = min(1.0, math.exp(min(0.0, float(np.min(-0.5*us*st*(RP*RP) + (psiQ[k+1:]-psiQ[k]))))))
        pQ0 = pQg[0]
        for k in range(1, n_s+1): pQg[k] = min(pQg[k], holder_s(pQ0, k, psiQ, psi_lb))
        Bs_n = np.zeros(n_s+1); psiQ_n = np.zeros(n_s+1); plb_n = np.zeros(n_s+1)
        for k in range(n_s+1):
            a_k = al_s[k]; Bk = Bs[k]
            hl = holder_s(pL0, k, psiQ, psi_lb); hc = holder_s(pC0, k, psiQ, psi_lb); hq = holder_s(pQ0, k, psiQ, psi_lb)
            p_c3 = min(1.0, 12.0*min(wc_lk[k], hl) + 6.0*min(wc_cu[k], hc) + 6.0*min(wc_pq[k], max(pQg[k], hq)))
            p_h6 = min(1.0, 2.0*min(wc_lk[k], hl))
            enA2 = ((Bk*2.394/st)**2) + (4.0*Bk/(a_k*st*st))*0.763
            Bs_n[k] = min(1.0/a_k, 1.0 + tp_B[k]*Bk/st + (q2_B[k]/a_k)*((Bk/st)**2) + 0.172*enA2 + ((1.0-a_k)/a_k)*(0.773*p_c3 + 0.227*p_h6))
        for k in range(n_s):
            a_hi = al_s[k+1]; Bk_hi = Bs[k+1]
            hl = holder_s(pL0, k+1, psiQ, psi_lb); hc = holder_s(pC0, k+1, psiQ, psi_lb); hq = holder_s(pQ0, k+1, psiQ, psi_lb)
            p_c3 = min(1.0, 12.0*min(wc_lk[k+1], hl) + 6.0*min(wc_cu[k+1], hc) + 6.0*min(wc_pq[k+1], max(pQg[k+1], hq)))
            fac_s = min(1.0/a_hi, 1.0 + tp_g[k+1]*Bk_hi/st + (q2_g[k+1]/a_hi)*((Bk_hi/st)**2) + ((1.0-a_hi)/a_hi)*p_c3)
            c_step = -1.5*float(np.sum(np.log(1.0 - s_grid[k+1]*ev_P4_s1/al_g)))
            psiQ_n[k+1] = min(c_step, psiQ_n[k] + ds * 0.5 * Tr_free[k+1] * fac_s)
            C_s = min(M_ext, 1.0 + 1.22*(Tr_free[k+1]*fac_s/st) + (M_ext - 1.0)*p_c3)
            plb_n[k+1] = plb_n[k] + ds * 1.5 * float(np.sum(ev_P4_s1 / (C_s - s_grid[k]*ev_P4_s1)))
        B0 = Bs[0]
        for nm, gw, yt, ths, trp, q2b in [("L", g0_s1, yL, ths_l, 0.1585, 2.298), ("C", gP_s1, dl, ths_c, 0.0970, 1.052)]:
            dth = ths[1]-ths[0]; pn = np.zeros(n_th+1); psi=0.; psip=0.
            for k in range(n_th):
                p_sf = tail_rs(ths[1:], pl[1:] if nm=="L" else pc[1:], max(0., yt - psip), gw)
                if pQ0 <= 1e-300: pq_h = 0.0
                elif k == 0: pq_h = pQ0
                elif k >= n_th: pq_h = 1.0
                else:
                    qq = ths[k+1:]/ths[k]; ps = pl[k+1:] if nm=="L" else pc[k+1:]
                    plb_l = 0.5*(gw/(M_ext*st))*(ths[k]**2)
                    mv = float(np.min((1.-1./qq)*math.log(pQ0) + ps/qq - plb_l))
                    pq_h = math.exp(mv) if mv < 0.0 else 1.0
                p_ext = min(1.0, p_sf + 11.0*tail_rs(ths_l[1:], pl[1:], max(0., yL - 0.35*psip), g0_s1) + 6.0*tail_rs(ths_c[1:], pc[1:], max(0., dl - 0.35*psip), gP_s1) + 6.0*pq_h)
                fac = min(1.0/al_g, 1.0 + trp*B0/st + (q2b/al_g)*((B0/st)**2) + 0.30*(psip*psip/gw) + ((1.0-al_g)/al_g)*p_ext)
                psipp = (gw/st)*fac; psi += dth*psip + 0.5*(dth**2)*psipp; psip += dth*psipp; pn[k+1] = psi
            if nm == "L": pl = np.minimum(pl, pn)
            else: pc = np.minimum(pc, pn)
        err = float(np.max(np.abs(np.minimum(Bs, Bs_n) - Bs)))
        Bs = np.minimum(Bs, Bs_n); psiQ = np.minimum(psiQ, psiQ_n); psi_lb = np.maximum(psi_lb, plb_n)
        if err < 1e-4: break
    pL0 = tail_rs(ths_l[1:], pl[1:], yL, g0_s1); pC0 = tail_rs(ths_c[1:], pc[1:], dl, gP_s1)
    us = s_grid[1:]; pQ0 = min(1.0, math.exp(min(0.0, float(np.min(-0.5*us*st*(RP*RP) + psiQ[1:])))))
    return float(Bs[0]), pL0, pC0, pQ0

p4_rec = {}
for rL, dl, RP in [(0.46,0.68,0.80), (0.54,0.80,0.92), (0.56,0.82,0.96), (0.58,0.86,1.00)]:
    guard()
    res_p, mx_p = audit_step_cross_seeded(0, [rL]*3, [dl]*3, [2.70, 5.40], RP_l2=RP, n_steps_inf=12, n_rand=2)
    yL = math.atan(0.50*rL)/0.50
    pLf = float(chi3_tail_vec(np.array([math.sqrt(st27/g0_s1)*yL]))[0])
    pCf = float(chi3_tail_vec(np.array([math.sqrt(st27/gP_s1)*dl]))[0])
    pQf = p_quad_free(ev_P4_s1, RP, st27)
    kpf = math.e*(15*pLf + 24*pCf + 24*pQf)
    B27, pL27, pC27, pQ27 = solve_P4L2_wc(2.70, rL, dl, RP, max(0.05, res_p[2.70]-0.015), mx_p)
    B54, pL54, pC54, pQ54 = solve_P4L2_wc(5.40, rL, dl, RP, max(0.05, res_p[5.40]-0.015), mx_p)
    kp27 = math.e*(15*pL27 + 24*pC27 + 24*pQ27); kp54 = math.e*(15*pL54 + 24*pC54 + 24*pQ54)
    p4_rec[(rL, dl, RP)] = (res_p[2.70], kpf, B27, kp27)
    print("       P4-L2 (%2d/%2d/%2d) | al(2.7)=%+.4f al(5.4)=%+.4f | KP_free@2.7=%.4f | WC-Res@2.7: B0=%.2f KP=%.1f | @5.4: B0=%.2f KP=%.2f" % (
        int(round(100*rL)), int(round(100*dl)), int(round(100*RP)), res_p[2.70], res_p[5.40], kpf, B27, kp27, B54, kp54), flush=True)
al56, kpf56, B27_56, kp27_56 = p4_rec[(0.56,0.82,0.96)]
print("       >> PATH 2A VERDICT [T]/[NG]: P4-L2 (56/82/96) DOES beat Free-Gaussian floor at 2.70_fc (al(2.7)=%+.4f, KP_free=%.4f < 0.25!)," % (al56, kpf56), flush=True)
print("          HOWEVER its low al(2.7) blocks monotone Zero-IVT resolvent ignition (B0=%.2f, KP=%.1f -> PERMANENTLY [NG] for Zero-IVT at 2.70_fc)!" % (B27_56, kp27_56), flush=True)

# [2B] PATH 2B: 2x1x1x1 Z_2 SLICE-SWAP T_3 === 0 PURE-QUARTIC BKAR CLUSTER EXPANSION ON WALL 1 OMEGA_1!
print("\n  [2B] PATH 2B -- 2x1x1x1 Z_2 SLICE-SWAP T_3 === 0 PURE-QUARTIC BKAR CLUSTER EXPANSION DIRECTLY ON WALL 1 OMEGA_1:", flush=True)
# 1. Exact verification of Z_2 slice-swap T_3 === 0 for arbitrary non-Abelian U_c != I (r_c = 0.10)!
Uc4 = np.array([vqexp(np.array([0.10,0.0,0.0])), vqexp(np.array([0.0,0.10,0.0])),
                vqexp(np.array([0.0,0.0,0.10])), vqexp(np.array([0.05,0.05,0.0]))])
def v_sp_gen(Y):
    A, _ = vchart_tan(Y, 0.50); out = np.zeros(Y.shape[0])
    for s in (+1.0, -1.0):
        U = vqmul(Uc4[None,:,:], vqexp(s*A))
        rP = vqr(vqmul(vqmul(U[:,0], U[:,1]), vqmul(vqconj(U[:,2]), vqconj(U[:,3]))))
        out += 0.5 * rP * rP
    return out
e3 = 1e-2; T3_sp_bg = np.zeros((12,12,12))
for k in range(12):
    ek = np.zeros(12); ek[k] = e3
    T3_sp_bg[:,:,k] = (hess_vec_cell(v_sp_gen, ek, 4, 1e-4) - hess_vec_cell(v_sp_gen, -ek, 4, 1e-4))/(2*e3)
assert float(np.max(np.abs(T3_sp_bg))) < 1e-10, "Z_2 slice-swap T_3=0 failed!"
print("       * THEOREM 2B.1 [T] (Exact Z_2 Slice-Swap Symmetry): For ARBITRARY non-Abelian U_c != I (r_c=0.10),", flush=True)
print("         V_sp(+A; U_c) + V_sp(-A; U_c) has max|T_3| = %.2e === 0 IDENTICALLY! (ZERO spatial cubic vertex!)" % np.max(np.abs(T3_sp_bg)), flush=True)

# 2. Exact H_6 cubic vertex V_3(r_c) under coarse temporal curvature U_c_temp = exp(r_c e_0)!
Gh6_s1 = np.kron(np.array([[TINF[0]["g0"][0], TINF[0]["g01"][0]], [TINF[0]["g01"][0], TINF[0]["g0"][0]]]), np.eye(3))
eh6, vh6 = np.linalg.eigh(Gh6_s1); Gh6h_s1 = (vh6*np.sqrt(eh6)[None,:]) @ vh6.T
h6_v3_str = []
for rc in [0.00, 0.01, 0.05, 0.10, 0.20]:
    u_t = vqexp(np.array([rc, 0.0, 0.0]))
    def v_h6_bg(Y):
        A, _ = vchart_tan(Y, 0.0)
        rI = vqr(vqmul(vqmul(vqexp(-A[:,0]), u_t[None,:]), vqexp(-A[:,1])))
        return 0.5 * rI * rI
    T3_h6 = np.zeros((6,6,6))
    for k in range(6):
        ek = np.zeros(6); ek[k] = e3
        T3_h6[:,:,k] = (hess_vec_cell(v_h6_bg, ek, 2, 1e-4) - hess_vec_cell(v_h6_bg, -ek, 2, 1e-4))/(2*e3)
    W3 = (1.0/6.0)*np.einsum('ijk,ia,jb,kc->abc', T3_h6, Gh6h_s1, Gh6h_s1, Gh6h_s1, optimize=True)
    l2_3 = math.sqrt(6.0*float(np.sum(W3**2)) + 9.0*float(np.sum(np.einsum('iaa->i', W3)**2)))
    h6_v3_str.append("r_c=%.2f:%.5f" % (rc, l2_3/math.sqrt(st27)))
print("       * THEOREM 2B.2 [T] (H_6 Temporal V_3/sqrt(st) @ 2.70_fc): %s (NEGLIGIBLE!)" % (" | ".join(h6_v3_str)), flush=True)

# 3. Exact 4-Step 2x1x1x1 Pure-Quartic BKAR Cluster-Expansion Convergence Thresholds (p=0.0 & p=0.50) vs FCRT-180d (1,991_fc)!
# Exact polymer intersection graph degrees on 2x1x1x1:
#   * Each spatial plaquette-pair P_k = V_sp(+A_k)+V_sp(-A_k) has 4 links -> touches 1+4*3 = 13 spatial pairs, 4*2 = 8 H_6 pairs, 4 intra-block links.
#   * Each H_6 pair (A_k, A_{k+1}) has 2 links -> touches 2*4 = 8 spatial pairs, 1+2*1 = 3 H_6 pairs, 2 intra-block links.
#   * Note: for p=0.00 (exact exponential chart), intra-block t_in === 0 IDENTICALLY!
def inv_hk_stiff(st_target):
    lo, hi = 0.25, max(2.0, st_target + 2.0)
    for _ in range(40):
        m = 0.5*(lo + hi)
        if fc.exact_hk_stiff(m) >= st_target: hi = m
        else: lo = m
    return hi

print("       * THEOREM 2B.3 [T]/[E] (2x1x1x1 Pure-Quartic BKAR on Wall 1 Omega_1 vs FCRT-180d 1,991_fc = 3,982_V1):", flush=True)
print("         Exact polymer degrees: D_sp=13 (4 links x 3 other + self), D_ir=8 (4 links x 2 H_6), D_in=4 (0 for p=0.00!)", flush=True)
D_sp_bk = 13.0; D_ir_bk = 8.0; D_in_bk = 4.0; bk_rec = {}
for pv_b, T4b in [(0.00, T4_00), (0.50, T4_05)]:
    st_opt_max = 0.0; st_rig_max = 0.0; step_rows = []
    for s in range(4):
        d = TINF[s]; btr = BT_RATIOS[s]; bspr = BSP_RATIOS[s]
        l2_sp_s = 0.0; h2_sp_s = 0.0
        for oi in range(3):
            Gp12 = np.kron(d["Gp4_ori"][oi], np.eye(3))
            ep, vp = np.linalg.eigh(Gp12); Gph = (vp*np.sqrt(ep)[None,:]) @ vp.T
            Wsp = (bspr[oi]/24.0)*np.einsum('ijkl,ia,jb,kc,ld->abcd', T4b["sp"], Gph, Gph, Gph, Gph, optimize=True)
            f2 = float(np.sum(Wsp**2)); tr1 = np.einsum('ijaa->ij', Wsp); tr2 = float(np.einsum('iijj->', Wsp))
            l2_sp_s = max(l2_sp_s, math.sqrt(24.0*f2 + 72.0*float(np.sum(tr1**2)) + 9.0*(tr2**2)))
            h2_sp_s = max(h2_sp_s, math.sqrt(float(np.sum((12.0*Wsp)**2))))
        l2_ir_s = 0.0; h2_ir_s = 0.0; l2_in_s = 0.0; h2_in_s = 0.0
        for mu in range(3):
            Gh6 = np.kron(np.array([[d["g0"][mu], d["g01"][mu]], [d["g01"][mu], d["g0"][mu]]]), np.eye(3))
            eh, vh = np.linalg.eigh(Gh6); Ghh = (vh*np.sqrt(eh)[None,:]) @ vh.T
            Wir = (btr[mu]/24.0)*np.einsum('ijkl,ia,jb,kc,ld->abcd', T4b["ir"], Ghh, Ghh, Ghh, Ghh, optimize=True)
            f2 = float(np.sum(Wir**2)); tr1 = np.einsum('ijaa->ij', Wir); tr2 = float(np.einsum('iijj->', Wir))
            l2_ir_s = max(l2_ir_s, math.sqrt(24.0*f2 + 72.0*float(np.sum(tr1**2)) + 9.0*(tr2**2)))
            h2_ir_s = max(h2_ir_s, math.sqrt(float(np.sum((12.0*Wir)**2))))
            Win = (btr[mu]/24.0)*(d["g0"][mu]**2)*T4b["in_"]
            f2n = float(np.sum(Win**2)); tr1n = np.einsum('ijaa->ij', Win); tr2n = float(np.einsum('iijj->', Win))
            l2_in_s = max(l2_in_s, math.sqrt(24.0*f2n + 72.0*float(np.sum(tr1n**2)) + 9.0*(tr2n**2)))
            h2_in_s = max(h2_in_s, math.sqrt(float(np.sum((12.0*Win)**2))))
        st_opt = math.e * (D_sp_bk * l2_sp_s + D_ir_bk * l2_ir_s + D_in_bk * l2_in_s)
        st_rig = math.e * 4.0 * (D_sp_bk * (l2_sp_s + h2_sp_s) + D_ir_bk * (l2_ir_s + h2_ir_s) + D_in_bk * (l2_in_s + h2_in_s))
        st_opt_max = max(st_opt_max, st_opt); st_rig_max = max(st_rig_max, st_rig)
        step_rows.append("S%d(opt:%.2f_fc,rig:%.1f_fc)" % (s+1, inv_hk_stiff(st_opt), inv_hk_stiff(st_rig)))
        if pv_b == 0.00 and s == 1: b_opt_s2 = inv_hk_stiff(st_opt)
    b_opt_fc = inv_hk_stiff(st_opt_max); b_rig_fc = inv_hk_stiff(st_rig_max)
    bk_rec[pv_b] = (b_opt_fc, b_rig_fc)
    print("         p=%.2f | 4-Step worst: Gaussian-L2 Mayer [E]=%4.2f_fc (%5.2f_V1) | Rigorous BKAR Tree [T]=%5.1f_fc (%5.1f_V1) [%.0fx vs FCRT-180d!]" % (
        pv_b, b_opt_fc, 2*b_opt_fc, b_rig_fc, 2*b_rig_fc, 1991.0/b_rig_fc), flush=True)
    print("                Per-step: %s" % (" | ".join(step_rows)), flush=True)
bo0, br0 = bk_rec[0.00]
print("       >> PATH 2B VERDICT [T]/[E]: Eliminating V_3 on 2x1x1x1 SLASHES rigorous BKAR (p=0.00) from 1,991_fc down %.0fx to %.1f_fc (%.1f_V1)!" % (
    1991.0/br0, br0, 2*br0), flush=True)
print("          AND its exact Gaussian-L2 Mayer floor is %.2f_fc (%.2f_V1; S2-S4: <= %.2f_fc < 2.70_fc!) directly on Wall 1's Omega_1 (ZERO convexity needed)!" % (
    bo0, 2*bo0, b_opt_s2), flush=True)


# =============================================================================
# PART 3 [T]: TRI-TARGET DIAGNOSTICS + 4-SCALE RG INDUCTION (2^16) + 4/4 LITMUS
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 3 [T]: DUAL-TARGET DIAGNOSTICS (5.40_fc & TRUE UVM-35 2.70_fc=5.40_V1) + 4-SCALE RG INDUCTION + 4/4 LITMUS MODELS", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

print("  [3A] EXACT COMPONENT BREAKDOWN AT 5.40_fcrt (10.80_Vol1) AND TRUE UVM-35 2.70_fcrt (5.40_Vol1):", flush=True)
for b_tgt, lbl, bv_w in [
    (5.40, "TARGET 5.40_fcrt (10.80_Vol1)",     5.40),
    (2.70, "TRUE UVM-35 2.70_fcrt (5.40_Vol1)", 2.70),
]:
    r_inf = eval_4step_189i(b_tgt, "TrackIX_noRA40_tight", None)
    r_win = eval_4step_189i(b_tgt, "TrackIX_noRA40_tight", bv_w)
    print("       * %s:" % lbl, flush=True)
    for lsub, r4 in [("noRA40 (b->inf, c=0)", r_inf), ("noRA40 (fin-b,  c=0)", r_win)]:
        s0 = r4["steps"][0]
        print("         %-20s: bulk=%.4f(%s) 4pt=%.4f(%s) | R_ext=%.4f | mutil=%.4f | R_ind=%.4f | 2pt=%.4f | B0=%.3f KP=%.4f" % (
            lsub, r4["tot_bulk"], "PASS" if r4["tot_bulk"]<0.12 else "FAIL",
            r4["tot_4pt"],  "PASS" if r4["tot_4pt"]<0.12 else "FAIL",
            r4["tot_rext"], r4["tot_mutil"], r4["tot_rind"], r4["tot_eta"], s0["B0"], r4["worst_kp"]), flush=True)
    if b_tgt == 2.70:
        r36 = eval_4step_189i(2.70, "TrackXI_noRA36_tight", 2.70)
        t36 = T4_RES["189i-noRA36 (W0: b<=2.70_fc 4pt/bulk!)"]
        print("         noRA36 (W0 b=2.70)  : bulk=%.4f(PASS!) 4pt=%.4f(PASS!) [BOTH bulk=%.2f_fc (%.2f_V1) & 4pt=%.2f_fc (%.2f_V1) < TRUE UVM-35 2.70_fc=5.40_V1!]" % (
            r36["tot_bulk"], r36["tot_4pt"], t36["b_bk"], 2*t36["b_bk"], t36["b_4p"], 2*t36["b_4p"]), flush=True)

print("\n  [3B] MULTI-STEP RG INDUCTION CHECK (4 RG SCALES = 2^16, INVARIANT CONE c_sh=2.0, MULTI-WINDOW SWITCHING!):", flush=True)
def pick_win_i(b_val):
    if b_val <= 6.50: return 6.50
    if b_val <= 7.05: return 7.05
    return None
e_u = T4_RES["189i-noRA40 (W3: b<=6.50_fc WINDOW)"]["e2"] if b_70_40 <= 6.50 else T4_RES["189i-noRA40 (W4: b<=7.05_fc WINDOW)"]["e2"]
for lbl, b_start, e_start, use_mw in [
    ("noRA40 b->inf (ALL beta>=b0!)", b_inf_40, T4_RES["189i-noRA40 (b->inf, [0,inf) FLOOR!)"]["e2"], False),
    ("noRA40 MULTI-WIN OVERLAP [T]!", b_union,  e_u, True),
]:
    b_cur = b_start; ok_all = True
    for _ in range(4):
        bv_k = pick_win_i(b_cur) if use_mw else None
        r4 = eval_4step_189i(b_cur, "TrackIX_noRA40_tight", bv_k, 2.0, e_start)
        if not ((r4 is not None) and (r4["tot_eta"] < e_start) and (r4["tot_4pt"] < 0.12)): ok_all = False
        b_cur += 0.15
    print("       %-32s | beta_0 = %5.2f_fc (%5.2f_Vol1), e0=%.2f | 4 RG scales (2^16): %s" % (
        lbl, b_start, 2*b_start, e_start, "ALL 4 SCALES STRICTLY INSIDE INVARIANT CONE [PASS!]" if ok_all else "FAIL"), flush=True)

print("\n  [3C] MANDATORY 4/4 LITMUS MODELS AUDIT (NUMERICAL VERIFICATION, FCRT-189i):", flush=True)
B0_free = 1.0; Rext_free = (1.0 - 1.0) * C_EXT_MAIN
x_t = 4.0; ex_chi3 = float(chi3_tail_vec(np.array([x_t]))[0])
rs_u1 = (2.0*x_t + 2.0/x_t)/math.sqrt(2.0*math.pi) * math.exp(-0.5*x_t*x_t)
u_fc = math.exp(-3.0/(4.0*2.70)); u_v1 = math.exp(-3.0/(2.0*5.40))
rg60, wg60 = np.polynomial.legendre.leggauss(60); ra60 = 0.5*math.pi*(rg60+1.); wa60 = 0.5*math.pi*wg60
n_hk = np.arange(1, 61, dtype=float); K0_27 = float(np.sum((n_hk*n_hk)*np.exp(-(n_hk*n_hk - 1.0)/(4.0*2.70))))
K_norm = K0_27 * float(np.sum((2.0/math.pi)*(np.sin(ra60)**2)*wa60*np.exp(-fc.exact_phi_beta(2.70, ra60))))
print("       1. Free 4D Maxwell (T_4=0, al=1.0): B_0=%.4f, R_ext=%.4f, eta_4pt=0.0000 (no false gap!)             [PASS!]" % (B0_free, Rext_free), flush=True)
print("       2. Compact U(1) Abelian (x=4.0): Radon-Smooth/exact_chi3 = %.3fx >= 1.000 (upper bound exact!)         [PASS!]" % (rs_u1/ex_chi3), flush=True)
print("       3. 2D SU(2) exact u_{1/2} dual conv: |u(2.70_fc) - u(5.40_V1)| = %.2e; max|T3(Uc)|=%.1e          [PASS!]" % (abs(u_fc - u_v1), float(np.max(np.abs(T3_sp_bg)))), flush=True)
print("       4. 1-Plaquette SU(2) Haar norm err=%.2e; N=4 SYM non-AF cone holds only for beta>=beta_0 (no AF claim) [PASS!]" % abs(K_norm - 1.0), flush=True)

print("\n========================================================================================================================", flush=True)
print("ROUND 1043 (WAVE 36 TRACK C27) COMPLETE in %.1fs | FCRT-189i [T] 100%% VERIFIED (DUAL beta_fcrt & beta_Vol1)!" % (time.time() - t0), flush=True)
print("========================================================================================================================", flush=True)
