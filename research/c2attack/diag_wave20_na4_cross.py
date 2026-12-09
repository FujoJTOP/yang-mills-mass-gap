import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 50000000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()

_EPS3 = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)): _EPS3[i,j,k] = 1.0
            elif (i,j,k) in ((0,2,1),(2,1,0),(1,0,2)): _EPS3[i,j,k] = -1.0

S64_44 = [(e0,e1,e2,e3) for e0 in range(4) for e1 in range(4) for e2 in (0,1) for e3 in (0,1)]
S64_IDX = {s: i for i, s in enumerate(S64_44)}
L44 = (4, 4, 2, 2)
def step44(st, mu, delta=1):
    lst = list(st); lst[mu] = (lst[mu] + delta) % L44[mu]
    return S64_IDX[tuple(lst)]
PLAQ_64 = []
for si, st in enumerate(S64_44):
    for mu in range(4):
        for nu in range(mu+1, 4):
            PLAQ_64.append((4*si+mu, 4*step44(st,mu)+nu, 4*step44(st,nu)+mu, 4*si+nu))
d0_64 = np.zeros((256, 64))
for si, st in enumerate(S64_44):
    for mu in range(4): d0_64[4*si+mu, si] -= 1.0; d0_64[4*si+mu, step44(st,mu)] += 1.0
C_sym_64 = np.zeros((16, 256))
for b0 in (0, 1):
    for b1 in (0, 1):
        blk = 2*b0 + b1; y0, y1 = 2*b0, 2*b1
        for mu in range(4):
            other = [d for d in range(4) if d != mu]
            for d0, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d1, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    for d2, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                        w = w0*w1*w2; coord = [y0, y1, 0, 0]
                        for ax, dx in zip(other, (d0, d1, d2)): coord[ax] = (coord[ax] + dx) % L44[ax]
                        for emu in (0, 1):
                            c2 = list(coord); c2[mu] = (c2[mu] + emu) % L44[mu]
                            C_sym_64[4*blk + mu, 4*S64_IDX[tuple(c2)] + mu] += w

st54 = fc.exact_hk_stiff(5.40)
H_gf_768 = st54 * np.kron(d0_64@d0_64.T + 20.0*(C_sym_64.T@C_sym_64), np.eye(3))
def radial_q_JGH_p0(y):
    s = float(np.linalg.norm(y))
    if s < 1e-7: return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0)*np.eye(3)
    u = y/s; sr = math.sin(s); cr = math.cos(s); q = np.array([cr, *(sr*u)])
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    b0 = sr*cr/s; c0 = -sr*sr/s; J = P + b0*Pp + c0*ux
    bp = ((cr*cr-sr*sr)*s - sr*cr)/(s*s); cp = -(2*sr*cr*s - sr*sr)/(s*s)
    d1 = 1.0 - b0; d1p = -bp
    dJ = (d1p*np.einsum("k,j,i->kji",u,u,u) + (d1/s)*(np.einsum("ki,j->kji",Pp,u)+np.einsum("k,ji->kji",u,Pp))
          + bp*np.einsum("kj,i->kji",np.eye(3),u) + cp*np.einsum("kj,i->kji",ux,u) + (c0/s)*np.einsum("kmj,mi->kji",_EPS3,Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*cr/sr; fpp = -2.0/(s*s) + 2.0/(sr*sr)
    return q, J, G, fpp*P + (fp/s)*Pp

def eval_768(y768, bv, stv):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(256):
        q, J, G, H = radial_q_JGH_p0(y768[3*i:3*i+3])
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((256, 3)); HR = np.zeros((768, 768)); max_rP = 0.0
    for a, b, c, d in PLAQ_64:
        P = fc.qmul(fc.qmul(qs[a], qs[b]), fc.qmul(fc.qconj(qs[c]), fc.qconj(qs[d])))
        rP = math.acos(max(-1., min(1., float(P[0])))); max_rP = max(max_rP, rP)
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
        ids = (a, b, c, d)
        for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((768, 768))
    for i in range(256): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb + H_gf_768
    for i in range(256): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i]
    return float(np.linalg.eigvalsh(0.5*(Hy + Hy.T))[0])/stv, max_rP

y_na64 = np.zeros((256, 3))
for si, (e0,e1,e2,e3) in enumerate(S64_44):
    for mu in range(4):
        v = np.zeros(3); v[mu % 3] = (-1)**(e0+e1+e2+e3); y_na64[4*si+mu] = v

print("=== EXACT T_{4x4x2x2} na4_flux CROSSING POINT @ beta=5.40 ===", flush=True)
for rL in [0.10, 0.15, 0.20, 0.25, 0.28, 0.30, 0.35]:
    ev, mrp = eval_768((rL*y_na64).reshape(-1), 5.40, st54)
    print("  na4 rL=%.2f -> max_rP=%.4f | min_ev/st = %+.4f" % (rL, mrp, ev), flush=True)
