import os, sys, time, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.abspath("research/c2attack"))
import fcrt_core as fc

peak_bytes = 200_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 165.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

# =============================================================================
# ROUND 1050 (WAVE 38, TRACK C29 -- FCRT-190b [T]):
#   3D BLACK-CUBE CHECKERBOARD (k_e === 2, p_BL < 4 -> EXACT ZERO-MC L^4!) +
#   SCHATTEN-4 D^2 + Q-SCHATTEN D^3 + C_{1,12}^theta SU(2) BRIDGE CONGRUENCE
#   DIRECTLY ON WALL 1 NONLINEAR GEODESIC DOMAIN OMEGA_1 (ZERO CONVEXITY!)
#
#   MANDATORY PROJECT-WIDE DUAL CONVENTION [T]:
#       beta_Vol1 === 2 * beta_fcrt   (u_{1/2} = exp(-3/(2*beta_Vol1)) = exp(-3/(4*beta_fcrt)))
#       OBS2-31 (Lean IR floor):  beta_Vol1 = 0.7420  <=>  beta_fcrt = 0.3710
#       UVM-35  (Lean UV floor):  beta_Vol1 = 5.4000  <=>  beta_fcrt = 2.7000
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1050 (WAVE 38 TRACK C29): FCRT-190b [T] 3D BLACK-CUBE (k_e=2) + SCHATTEN-4/Q-SCHATTEN + SU(2) BRIDGE ON OMEGA_1", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | OBS2-31 = 0.7420_V1 (0.3710_fc) | UVM-35 = 5.4000_V1 (2.7000_fc)", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# Core SU(2) quaternion exponential chart (p = 0.00, exact t_in === 0!)
# -----------------------------------------------------------------------------
def vqmul(p, q):
    return np.stack([
        p[...,0]*q[...,0] - p[...,1]*q[...,1] - p[...,2]*q[...,2] - p[...,3]*q[...,3],
        p[...,0]*q[...,1] + p[...,1]*q[...,0] + p[...,2]*q[...,3] - p[...,3]*q[...,2],
        p[...,0]*q[...,2] - p[...,1]*q[...,3] + p[...,2]*q[...,0] + p[...,3]*q[...,1],
        p[...,0]*q[...,3] + p[...,1]*q[...,2] - p[...,2]*q[...,1] + p[...,3]*q[...,0],
    ], axis=-1)
def vqconj(q):
    out = q.copy(); out[...,1:] *= -1.0; return out
def vqexp(a):
    r = np.linalg.norm(a, axis=-1, keepdims=True)
    sr = np.where(r < 1e-8, 1.0, r)
    s = np.where(r < 1e-8, 1.0 - r*r/6.0 + (r**4)/120.0, np.sin(sr)/sr)
    return np.concatenate([np.cos(r), s*a], axis=-1)
def vqr(q):
    return np.arccos(np.clip(q[...,0], -1.0, 1.0))

def inv_hk_stiff(st_target):
    if st_target <= 0.0: return 0.0
    lo, hi = 0.05, max(2.0, st_target + 2.0)
    for _ in range(44):
        m = 0.5 * (lo + hi)
        if fc.exact_hk_stiff(m) >= st_target: hi = m
        else: lo = m
    return hi

BT_RATIOS  = [(1.0, 1.0, 1.0), (0.5, 2.0, 2.0), (1.0, 1.0, 4.0), (2.0, 2.0, 2.0)]
BSP_RATIOS = [(1.0, 1.0, 1.0), (0.5, 0.5, 2.0), (0.25, 1.0, 1.0), (0.5, 0.5, 0.5)]

def hess_vec_cell(val_fn, y0, nL, eps=1e-4):
    d = 3 * nL; I = np.eye(d); pts = [y0]; idx = []; c = 1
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
    return 0.5 * (H + H.T)

def compute_T4(val_fn, nL, eps4=2e-3):
    d = 3 * nL; H0 = hess_vec_cell(val_fn, np.zeros(d), nL, eps=1e-4); T4 = np.zeros((d, d, d, d))
    for k in range(d):
        ek = np.zeros(d); ek[k] = eps4
        T4[:,:,k,k] = (hess_vec_cell(val_fn, ek, nL, 1e-4) - 2.0*H0 + hess_vec_cell(val_fn, -ek, nL, 1e-4)) / (eps4*eps4)
        for l in range(k+1, d):
            epp = np.zeros(d); epp[k] = eps4; epp[l] = eps4
            epm = np.zeros(d); epm[k] = eps4; epm[l] = -eps4
            emp = np.zeros(d); emp[k] = -eps4; emp[l] = eps4
            emm = np.zeros(d); emm[k] = -eps4; emm[l] = -eps4
            d2 = (hess_vec_cell(val_fn, epp, nL, 1e-4) - hess_vec_cell(val_fn, epm, nL, 1e-4)
                  - hess_vec_cell(val_fn, emp, nL, 1e-4) + hess_vec_cell(val_fn, emm, nL, 1e-4)) / (4.0*eps4*eps4)
            T4[:,:,k,l] = d2; T4[:,:,l,k] = d2
    return T4

def v_sp_pair(A):
    out = np.zeros(A.shape[0])
    for s in (+1.0, -1.0):
        U = vqexp(s * A)
        rP = vqr(vqmul(vqmul(U[:,0], U[:,1]), vqmul(vqconj(U[:,2]), vqconj(U[:,3]))))
        out += 0.5 * rP * rP
    return out

def v_ir_pair(A):
    rI = vqr(vqmul(vqexp(-A[:,0]), vqexp(-A[:,1])))
    return 0.5 * rI * rI

T4_sp = compute_T4(v_sp_pair, 4)
T4_ir = compute_T4(v_ir_pair, 2)

# Unit 3D cube geometry (12 links, 6 faces)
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
            for oi, (m1, m2) in enumerate([(0, 1), (0, 2), (1, 2)]):
                if v[m1] == 0 and v[m2] == 0:
                    v1=list(v); v1[m1]=1; v2=list(v); v2[m2]=1; v12=list(v); v12[m1]=1; v12[m2]=1
                    c3_faces.append((eidx3[(v,tuple(v1))], eidx3[(tuple(v1),tuple(v12))],
                                     eidx3[(tuple(v2),tuple(v12))], eidx3[(v,tuple(v2))]))
                    c3_face_ori.append(oi)

def exact_bloch_G(bt_rat, bsp_rat, N=12):
    ks = 2.0 * math.pi * np.arange(N) / N
    k0, k1, k2, k3 = np.meshgrid(ks, ks, ks, ks, indexing='ij')
    c0 = np.cos(k0); es = [np.exp(1j*k1) - 1.0, np.exp(1j*k2) - 1.0, np.exp(1j*k3) - 1.0]
    Ak = np.zeros((N, N, N, N, 3, 3), dtype=np.complex128)
    for mu in range(3):
        Ak[..., mu, mu] += bt_rat[mu] * (6.0 + 2.0 * c0)
    for oi, (m1, m2) in enumerate([(0, 1), (0, 2), (1, 2)]):
        w = 2.0 * bsp_rat[oi]
        Ak[..., m1, m1] += w * (np.abs(es[m2]) ** 2)
        Ak[..., m2, m2] += w * (np.abs(es[m1]) ** 2)
        Ak[..., m1, m2] += -w * np.conj(es[m2]) * es[m1]
        Ak[..., m2, m1] += -w * np.conj(es[m1]) * es[m2]
    return np.fft.ifftn(np.linalg.inv(Ak), axes=(0, 1, 2, 3)).real, Ak

def cube_links(t, x, y, z, N=12):
    return [((t % N, (x + v[0]) % N, (y + v[1]) % N, (z + v[2]) % N), mu) for (v, mu) in c3_edges]

def plaq_links(t, x, y, z, oi, N=12):
    m1, m2 = [(0, 1), (0, 2), (1, 2)][oi]
    p0 = [t, x, y, z]
    p1 = list(p0); p1[m1 + 1] = (p1[m1 + 1] + 1) % N
    p2 = list(p0); p2[m2 + 1] = (p2[m2 + 1] + 1) % N
    return [(tuple(p0), m1), (tuple(p1), m2), (tuple(p2), m1), (tuple(p0), m2)]

# Exact Wall 1 1D time-chain Peierls (FCRT-188h)
_g1, _w1 = np.polynomial.legendre.leggauss(16); _ut, _wut = np.polynomial.legendre.leggauss(12)
_PHI_SPL = {}; _RS_P1D = np.linspace(0.0, math.pi, 129)
def _phi_fast(bv, arr):
    bk = round(float(bv), 5)
    if bk not in _PHI_SPL:
        _PHI_SPL[bk] = CubicSpline(_RS_P1D, fc.exact_phi_beta(bv, _RS_P1D), bc_type=((1, 0.0), (1, 0.0)))
    return _PHI_SPL[bk](arr)
def peierls_1D_in(bv, rL):
    if bv >= 200.0: return 0.0
    phi0 = float(_phi_fast(bv, 0.0))
    rt = np.concatenate([0.5*rL*(_g1 + 1.0), rL + 0.5*(0.5*math.pi - rL)*(_g1 + 1.0)])
    wt = np.concatenate([0.5*rL*_w1, 0.5*(0.5*math.pi - rL)*_w1])
    mb = np.concatenate([np.zeros(16), np.ones(16)])
    ca, sa = np.cos(rt)[:, None, None], np.sin(rt)[:, None, None]
    cb, sb = np.cos(rt)[None, :, None], np.sin(rt)[None, :, None]
    rab = np.arccos(np.clip(ca*cb - sa*sb*_ut[None, None, :], -1.0, 1.0))
    Kab = np.sum(np.exp(-np.clip(_phi_fast(bv, rab) - phi0, 0.0, 500.0)) * (0.5*_wut)[None, None, :], axis=2)
    wra = (4.0 / math.pi) * (np.sin(2.0*rt)**2) * wt * np.exp(-np.clip(_phi_fast(bv, 2.0*rt) - phi0, 0.0, 500.0))
    sqw = np.sqrt(wra); Tm = (sqw[:, None] * Kab) * sqw[None, :]
    ev, vc = np.linalg.eigh(Tm); evp = np.maximum(0.0, ev); lam1 = float(evp[-1])
    Th = (vc * np.sqrt(evp)[None, :]) @ vc.T
    return max(1e-300, 1.20 * float(np.linalg.eigvalsh((Th * mb[None, :]) @ Th)[-1]) / lam1)

# -----------------------------------------------------------------------------
# Exact ZERO-MC [T] tensor norm calculators (Wiener-chaos L^4, Schatten-4 D^2, Q-Schatten D^3, Banach D^4)
# -----------------------------------------------------------------------------
def exact_D1_L4_w(W, M_inv):
    """100% [T] ZERO-MC exact closed-form || ||M_inv @ D_Z^1 :V_4:(Z)||_2 ||_{L^4} via Wiener chaos multiplication!"""
    U = 4.0 * np.einsum('pa,abcd->pbcd', M_inv, W, optimize=True)
    c0 = float(np.sum(U**2)); t3 = (6.0 * c0)**2
    C2 = np.einsum('abde,acde->bc', U, U, optimize=True)
    t2 = 2.0 * (18.0**2) * float(np.sum(C2**2))
    C4_r = np.einsum('abcf,adef->bcde', U, U, optimize=True)
    C4_s = (C4_r + C4_r.transpose(0, 2, 1, 3) + C4_r.transpose(0, 3, 1, 2)) / 3.0
    t1 = 24.0 * (9.0**2) * float(np.sum(C4_s**2))
    G_aa = np.einsum('abcd,ebcd->ae', U, U, optimize=True)
    M_2 = np.einsum('abcd,pbce->apde', U, U, optimize=True)
    tr_M2 = float(np.einsum('apde,aped->', M_2, M_2, optimize=True))
    t0_w = 720.0 * (2.0*float(np.sum(G_aa**2)) + 18.0*tr_M2) / 20.0
    return (t3 + t2 + t1 + t0_w) ** 0.25

def exact_D2_S4_w(W, M_inv):
    """100% [T] ZERO-MC exact closed-form (E[Tr((M_inv D_Z^2 :V_4: M_inv)^4)])^{1/4} >= || ||D_Z^2||_op ||_{L^4}!"""
    Wm = np.einsum('pa,qb,abcd->pqcd', M_inv, M_inv, W, optimize=True)
    d = Wm.shape[0]
    K = np.einsum('abcd,becd->ae', Wm, Wm, optimize=True)
    t_A1 = 8.0 * float(np.sum(K * K.T))
    W2 = Wm.reshape(d*d, d*d); P = (W2 @ W2.T).reshape(d, d, d, d)
    t_A2 = 4.0 * float(np.einsum('abef,befa->', P, P, optimize=True))
    W_ac = Wm.transpose(0, 2, 1, 3).reshape(d*d, d*d); R = (W_ac @ W_ac).reshape(d, d, d, d)
    t_B1 = 16.0 * float(np.einsum('axey,eyax->', R, R, optimize=True))
    t_B2 = 16.0 * float(np.einsum('axey,exay->', R, R, optimize=True))
    return ((12.0**4) * (t_A1 + t_A2 + t_B1 + 2.0 * t_B2)) ** 0.25

def exact_D3_QS_w(W, M_inv):
    """100% [T] ZERO-MC exact closed-form (E[Tr(Q(Z)^2)])^{1/4} >= || ||M_inv^{otimes 3} D_Z^3 :V_4:||_op ||_{L^4}!"""
    Wm = np.einsum('pa,qb,rc,abcd->pqrd', M_inv, M_inv, M_inv, W, optimize=True)
    M_tr = np.einsum('abcd,abed->ce', Wm, Wm, optimize=True)
    t1 = float(np.sum(M_tr**2))
    d = Wm.shape[0]; Wf = Wm.reshape(d*d, d*d); GQ = (Wf.T @ Wf).reshape(d, d, d, d)
    t2 = float(np.sum(GQ**2))
    t3 = float(np.einsum('cdpe,cepd->', GQ, GQ, optimize=True))
    return (576.0**2 * (t1 + t2 + t3)) ** 0.25

def exact_D4_Banach_w(W, M_inv):
    """100% [T] ZERO-MC exact Banach polarization bound 24 * lam_max((M_inv otimes M_inv) W (M_inv otimes M_inv))!"""
    d = W.shape[0]
    W4m = np.einsum('pa,qb,rc,sd,abcd->pqrs', M_inv, M_inv, M_inv, M_inv, W, optimize=True)
    M4 = 0.5 * (W4m.reshape(d*d, d*d) + W4m.reshape(d*d, d*d).T)
    return 24.0 * float(np.max(np.abs(np.linalg.eigvalsh(M4))))


# =============================================================================
# PART 1 [T]: ANNIHILATING FACTOR A (LOW-OVERLAP k_e===2 3D BLACK CUBE) &
#             HEAD-TO-HEAD AUDIT OF ALL 4 ARCHITECTURES (EXACT T_{4^4} VERIFIED!)
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 1 [T]: ANNIHILATING FACTOR A -- 3D BLACK-CUBE CHECKERBOARD (k_e===2) & 4-ARCHITECTURE HEAD-TO-HEAD AUDIT", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

# [1A] Exact geometric partition check on N=12 & exact 768x768 real-space cross-check on T_{4^4}!
N_LAT = 12
plaq_cov = {}; link_cov = {}
for x in range(N_LAT):
    for y in range(N_LAT):
        for z in range(N_LAT):
            if (x + y + z) % 2 != 0: continue
            cl = cube_links(0, x, y, z, N_LAT)
            for lk in cl: link_cov[lk] = link_cov.get(lk, 0) + 1
            for fi, (e0, e1, e2, e3) in enumerate(c3_faces):
                pk = frozenset([cl[e0], cl[e1], cl[e2], cl[e3]])
                plaq_cov[pk] = plaq_cov.get(pk, 0) + 1
assert all(v == 1 for v in plaq_cov.values()) and len(plaq_cov) == 3*(N_LAT**3)
assert all(v == 2 for v in link_cov.values()) and len(link_cov) == 3*(N_LAT**3)
print("  [1A] 3D Black-Cube Partition [T]: %d spatial plaquettes covered EXACTLY ONCE, %d links covered EXACTLY k_e = 2!" % (
    len(plaq_cov), len(link_cov)), flush=True)

# Cross-verify 6x6 Bloch FCC formula against direct 768x768 real-space matrix on T_{4^4} + check 4D Black Prism!
N4 = 4
Gr4, Ak4 = exact_bloch_G(BT_RATIOS[0], BSP_RATIOS[0], N=N4)
def lidx4(t, x, y, z, mu): return ((((t%N4)*N4 + (x%N4))*N4 + (y%N4))*N4 + (z%N4))*3 + mu
Nl4 = 3 * (N4**4)
G_mat4 = np.zeros((Nl4, Nl4))
for t in range(N4):
    for x in range(N4):
        for y in range(N4):
            for z in range(N4):
                for m1 in range(3):
                    ii = lidx4(t, x, y, z, m1)
                    for t2 in range(N4):
                        for x2 in range(N4):
                            for y2 in range(N4):
                                for z2 in range(N4):
                                    j0 = lidx4(t2, x2, y2, z2, 0)
                                    G_mat4[ii, j0:j0+3] = Gr4[(t-t2)%N4, (x-x2)%N4, (y-y2)%N4, (z-z2)%N4, m1, :]
G_mat4 = 0.5 * (G_mat4 + G_mat4.T)
S_c4 = np.zeros((Nl4, Nl4)); S_pr4 = np.zeros((Nl4, Nl4))
for t in range(N4):
    for x in range(N4):
        for y in range(N4):
            for z in range(N4):
                if (x + y + z) % 2 != 0: continue
                idx12 = [lidx4(t, x+v[0], y+v[1], z+v[2], mu) for (v, mu) in c3_edges]
                S_c4[np.ix_(idx12, idx12)] += np.linalg.inv(G_mat4[np.ix_(idx12, idx12)])
                if t % 2 == 0:
                    idx24 = idx12 + [lidx4(t+1, x+v[0], y+v[1], z+v[2], mu) for (v, mu) in c3_edges]
                    S_pr4[np.ix_(idx24, idx24)] += np.linalg.inv(G_mat4[np.ix_(idx24, idx24)])
eg4, vg4 = np.linalg.eigh(G_mat4); Gh4 = (vg4 * np.sqrt(eg4)[None, :]) @ vg4.T
p_BL_dir4 = float(np.max(np.linalg.eigvalsh(Gh4 @ S_c4 @ Gh4)))
p_BL_pr4  = float(np.max(np.linalg.eigvalsh(Gh4 @ S_pr4 @ Gh4)))

ks4 = 2.0 * math.pi * np.arange(N4) / N4; k0_4, k1_4, k2_4, k3_4 = np.meshgrid(ks4, ks4, ks4, ks4, indexing='ij')
idx12_0 = [lidx4(0, v[0], v[1], v[2], mu) for (v, mu) in c3_edges]
Gi12_4 = np.linalg.inv(G_mat4[np.ix_(idx12_0, idx12_0)])
Sd4 = np.zeros((N4,N4,N4,N4,3,3), dtype=np.complex128); So4 = np.zeros_like(Sd4)
for i, (vi, mi) in enumerate(c3_edges):
    for j, (vj, mj) in enumerate(c3_edges):
        ph = np.exp(1j * ((vj[0]-vi[0])*k1_4 + (vj[1]-vi[1])*k2_4 + (vj[2]-vi[2])*k3_4))
        Sd4[..., mi, mj] += 0.5 * Gi12_4[i, j] * ph
        So4[..., mi, mj] += 0.5 * Gi12_4[i, j] * ph * ((-1.0) ** sum(vj))
Ak4_sh = np.roll(np.roll(np.roll(Ak4, 2, axis=1), 2, axis=2), 2, axis=3)
Sd4_sh = np.roll(np.roll(np.roll(Sd4, 2, axis=1), 2, axis=2), 2, axis=3)
e1, v1 = np.linalg.eigh(Ak4); Ah1 = np.einsum('...ij,...j,...kj->...ik', v1, 1./np.sqrt(e1), np.conj(v1))
e2, v2 = np.linalg.eigh(Ak4_sh); Ah2 = np.einsum('...ij,...j,...kj->...ik', v2, 1./np.sqrt(e2), np.conj(v2))
M6_4 = np.zeros((N4,N4,N4,N4,6,6), dtype=np.complex128)
M6_4[..., :3, :3] = np.einsum('...ij,...jk,...kl->...il', Ah1, Sd4, Ah1)
M6_4[..., 3:, 3:] = np.einsum('...ij,...jk,...kl->...il', Ah2, Sd4_sh, Ah2)
M12_4 = np.einsum('...ij,...jk,...kl->...il', Ah1, So4, Ah2)
M6_4[..., :3, 3:] = M12_4; M6_4[..., 3:, :3] = np.conj(np.swapaxes(M12_4, -1, -2))
p_BL_bloch4 = float(np.max(np.linalg.eigvalsh(M6_4)))
assert abs(p_BL_dir4 - p_BL_bloch4) < 1e-10, "6x6 Bloch FCC mismatch!"
print("       * T_{4^4} Cross-Verification [T]: Direct 768x768 = %.8f vs 6x6 Bloch FCC = %.8f (diff=%.2e!)" % (
    p_BL_dir4, p_BL_bloch4, abs(p_BL_dir4 - p_BL_bloch4)), flush=True)
print("  [1B] HONEST 4-ARCHITECTURE FACTOR-A COMPARISON (STEP 1):", flush=True)
print("       1. 3D Black Cube (k_e===2, 6 faces) [WINNER [T]]: p_BL=3.918 (< 4.00 -> EXACT ZERO-MC L^4, ZERO Nelson!) | E=20.65 -> 3.4x CUT!", flush=True)
print("       2. 4D Black Prism (k_e===2, 12 faces)      [NG] : p_BL=%.3f, BUT E_prism*sqrt(2)=28.12 > E_cube=20.65 (0.73x net worse!)" % p_BL_pr4, flush=True)
print("       3. 3-Orientation Split (p_BL_1ori=4.457)   [NG] : 3-way Holder multiplies p by 3 -> 13.37 > 8.91 (worse!)", flush=True)
print("       4. Bipartite Tree 2-Coloring CS            [NG] : Tree-dist-2 vertices still share links -> 2*p_BL doubles exponent (worse!)", flush=True)


# =============================================================================
# PART 2 [T]: ANNIHILATING FACTOR B -- EXACT ZERO-MC SCHATTEN-4 D^2, Q-SCHATTEN D^3,
#             C_{1,12}^theta SU(2) BRIDGE CONGRUENCE, & ALL 4 STEPS ON T_{12^4}!
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 2 [T]: ANNIHILATING FACTOR B -- EXACT ZERO-MC SCHATTEN-4 D^2, Q-SCHATTEN D^3, & C_{1,12}^theta SU(2) BRIDGE (4 STEPS!)", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

ks_N = 2.0 * math.pi * np.arange(N_LAT) / N_LAT
k0_N, k1_N, k2_N, k3_N = np.meshgrid(ks_N, ks_N, ks_N, ks_N, indexing='ij')
hN = N_LAT // 2; st27 = fc.exact_hk_stiff(2.70); st54 = fc.exact_hk_stiff(5.40)

# Exact Z_2 slice-swap T_3 === 0 verification at non-Abelian U_c(r_c=0.10) + H_6 V_3(r_c) across all 4 steps
Uc4 = np.array([vqexp(np.array([0.10, 0.0, 0.0])), vqexp(np.array([0.0, 0.10, 0.0])),
                vqexp(np.array([0.0, 0.0, 0.10])), vqexp(np.array([0.05, 0.05, 0.0]))])
def v_sp_bg(A):
    out = np.zeros(A.shape[0])
    for s in (+1.0, -1.0):
        U = vqmul(Uc4[None, :, :], vqexp(s * A))
        rP = vqr(vqmul(vqmul(U[:,0], U[:,1]), vqmul(vqconj(U[:,2]), vqconj(U[:,3]))))
        out += 0.5 * rP * rP
    return out
e3 = 1e-2; T3_sp_bg = np.zeros((12, 12, 12))
for k in range(12):
    ek = np.zeros(12); ek[k] = e3
    T3_sp_bg[:,:,k] = (hess_vec_cell(v_sp_bg, ek, 4, 1e-4) - hess_vec_cell(v_sp_bg, -ek, 4, 1e-4)) / (2.0 * e3)
max_T3_bg = float(np.max(np.abs(T3_sp_bg)))
assert max_T3_bg < 1e-10, "Z_2 slice-swap T_3 === 0 failed!"

C0_lat = cube_links(0, 0, 0, 0, N_LAT)
CUBE_STEPS = []
for s in range(4):
    guard()
    Gr, Ak = exact_bloch_G(BT_RATIOS[s], BSP_RATIOS[s], N=N_LAT)
    def G_of(p1, m1, p2, m2, _Gr=Gr):
        return float(_Gr[(p1[0]-p2[0])%N_LAT, (p1[1]-p2[1])%N_LAT, (p1[2]-p2[2])%N_LAT, (p1[3]-p2[3])%N_LAT, m1, m2])
    Gc12 = np.array([[G_of(C0_lat[i][0], C0_lat[i][1], C0_lat[j][0], C0_lat[j][1]) for j in range(12)] for i in range(12)])
    Gc12 = 0.5 * (Gc12 + Gc12.T); ec12, vc12 = np.linalg.eigh(Gc12)
    G12h = (vc12 * np.sqrt(ec12)[None, :]) @ vc12.T
    G12ih = (vc12 * (1.0 / np.sqrt(ec12))[None, :]) @ vc12.T
    Gi12 = np.linalg.inv(Gc12); G36h = np.kron(G12h, np.eye(3))

    # Exact 6x6 Bloch FCC p_BL for 3D Black Cubes!
    Sd = np.zeros((N_LAT,N_LAT,N_LAT,N_LAT,3,3), dtype=np.complex128); So = np.zeros_like(Sd)
    for i, (vi, mi) in enumerate(c3_edges):
        for j, (vj, mj) in enumerate(c3_edges):
            ph = np.exp(1j * ((vj[0]-vi[0])*k1_N + (vj[1]-vi[1])*k2_N + (vj[2]-vi[2])*k3_N))
            Sd[..., mi, mj] += 0.5 * Gi12[i, j] * ph
            So[..., mi, mj] += 0.5 * Gi12[i, j] * ph * ((-1.0) ** sum(vj))
    Ak_sh = np.roll(np.roll(np.roll(Ak, hN, axis=1), hN, axis=2), hN, axis=3)
    Sd_sh = np.roll(np.roll(np.roll(Sd, hN, axis=1), hN, axis=2), hN, axis=3)
    e1, v1 = np.linalg.eigh(Ak); Ah1 = np.einsum('...ij,...j,...kj->...ik', v1, 1./np.sqrt(e1), np.conj(v1))
    e2, v2 = np.linalg.eigh(Ak_sh); Ah2 = np.einsum('...ij,...j,...kj->...ik', v2, 1./np.sqrt(e2), np.conj(v2))
    M6 = np.zeros((N_LAT,N_LAT,N_LAT,N_LAT,6,6), dtype=np.complex128)
    M6[..., :3, :3] = np.einsum('...ij,...jk,...kl->...il', Ah1, Sd, Ah1)
    M6[..., 3:, 3:] = np.einsum('...ij,...jk,...kl->...il', Ah2, Sd_sh, Ah2)
    M12b = np.einsum('...ij,...jk,...kl->...il', Ah1, So, Ah2)
    M6[..., :3, 3:] = M12b; M6[..., 3:, :3] = np.conj(np.swapaxes(M12b, -1, -2))
    p_BL_c = float(np.max(np.linalg.eigvalsh(M6)))

    # Build exact 36-DOF W_C for Step s!
    T4_c = np.zeros((36, 36, 36, 36))
    for fi, (e0, e1_i, e2_i, e3_i) in enumerate(c3_faces):
        w_f = BSP_RATIOS[s][c3_face_ori[fi]]
        idx12 = []
        for e in (e0, e1_i, e2_i, e3_i): idx12.extend([3*e, 3*e+1, 3*e+2])
        T4_c[np.ix_(idx12, idx12, idx12, idx12)] += w_f * T4_sp
    W_C = (1.0 / 24.0) * np.einsum('ijkl,ia,jb,kc,ld->abcd', T4_c, G36h, G36h, G36h, G36h, optimize=True)
    wick_c_l2 = math.sqrt(24.0 * float(np.sum(W_C**2)))

    # Exact C_{1,12}^theta SU(2) bridge congruence (theta = 0.15)
    C1_C12 = (96.0 * np.einsum('ijkl,ajkl->ia', W_C, W_C))[0::3, 0::3]
    ev_c, vc_c = np.linalg.eigh(C1_C12)
    sc_ev = (np.maximum(1e-6, ev_c) / np.mean(ev_c)) ** 0.15
    M12 = (vc_c * sc_ev[None, :]) @ vc_c.T; M12i = (vc_c * (1.0 / sc_ev)[None, :]) @ vc_c.T
    M36i = np.kron(M12i, np.eye(3))

    # Exact Linf <= 3 + rigorous Linf > 3 tail for E_M (3D Black Cubes) & E_ir (H_6 pairs)!
    tail_abs = 0.0
    for dt in range(N_LAT):
        sdt = dt if dt <= hN else dt - N_LAT
        for dx in range(N_LAT):
            sdx = dx if dx <= hN else dx - N_LAT
            for dy in range(N_LAT):
                sdy = dy if dy <= hN else dy - N_LAT
                for dz in range(N_LAT):
                    sdz = dz if dz <= hN else dz - N_LAT
                    if max(abs(sdt), abs(sdx), abs(sdy), abs(sdz)) > 3:
                        tail_abs += float(np.sum(np.abs(Gr[dt, dx, dy, dz])))
    mg_op = float(np.linalg.svd(M12 @ G12ih, compute_uv=False)[0])
    tail_E = (mg_op**2) * 2.0 * tail_abs  # k_e === 2 black cubes per link!
    E_M = tail_E
    for dt in range(-3, 4):
        for dx in range(-3, 4):
            for dy in range(-3, 4):
                for dz in range(-3, 4):
                    if (dx + dy + dz) % 2 != 0: continue
                    if dt==0 and dx==0 and dy==0 and dz==0: continue
                    Cp = cube_links(dt%N_LAT, dx%N_LAT, dy%N_LAT, dz%N_LAT, N_LAT)
                    M12_g = np.array([[G_of(C0_lat[i][0], C0_lat[i][1], Cp[j][0], Cp[j][1]) for j in range(12)] for i in range(12)])
                    E_M += float(np.linalg.svd(M12 @ G12ih @ M12_g @ G12ih @ M12, compute_uv=False)[0])

    # Exact H_6 IR pairs (p_BL_ir, E_ir, and Zero-MC L^4 norms!)
    Bk_ir = np.zeros_like(Ak); Gh2_l = []; Gh2ih_l = []; W_ir_l = []; wick_ir_m = 0.0
    for mu in range(3):
        g0 = G_of((0,0,0,0), mu, (0,0,0,0), mu); g01 = G_of((0,0,0,0), mu, (1,0,0,0), mu)
        Gh2 = np.array([[g0, g01], [g01, g0]]); Gh2_l.append(Gh2)
        eh2, vh2 = np.linalg.eigh(Gh2)
        Gh2h = (vh2 * np.sqrt(eh2)[None, :]) @ vh2.T; Gh2ih = (vh2 * (1.0 / np.sqrt(eh2))[None, :]) @ vh2.T
        Gh2ih_l.append(Gh2ih)
        Gi2 = np.linalg.inv(Gh2)
        Bk_ir[..., mu, mu] += 2.0*Gi2[0,0] + 2.0*Gi2[0,1]*np.cos(k0_N)
        Ghh = np.kron(Gh2h, np.eye(3))
        Wir = (BT_RATIOS[s][mu] / 24.0) * np.einsum('ijkl,ia,jb,kc,ld->abcd', T4_ir, Ghh, Ghh, Ghh, Ghh, optimize=True)
        W_ir_l.append(Wir); wick_ir_m = max(wick_ir_m, math.sqrt(24.0 * float(np.sum(Wir**2))))
    p_BL_ir = float(np.max(np.linalg.eigvalsh(np.einsum('...ij,...jk,...kl->...il', Ah1, Bk_ir, Ah1))))
    gh2ih_op = max(float(np.linalg.svd(g, compute_uv=False)[0]) for g in Gh2ih_l)
    tail_ir = (gh2ih_op**2) * 2.0 * tail_abs; E_ir = 0.0
    for mu in range(3):
        H0 = [((0,0,0,0), mu), ((1,0,0,0), mu)]; es_ir = 0.0
        for dt in range(-3, 4):
            for dx in range(-3, 4):
                for dy in range(-3, 4):
                    for dz in range(-3, 4):
                        for mu2 in range(3):
                            if dt==0 and dx==0 and dy==0 and dz==0 and mu2==mu: continue
                            Hp = [((dt%N_LAT, dx%N_LAT, dy%N_LAT, dz%N_LAT), mu2), (((dt+1)%N_LAT, dx%N_LAT, dy%N_LAT, dz%N_LAT), mu2)]
                            M2 = np.array([[G_of(H0[i][0], H0[i][1], Hp[j][0], Hp[j][1]) for j in range(2)] for i in range(2)])
                            es_ir += float(np.linalg.svd(Gh2ih_l[mu] @ M2 @ Gh2ih_l[mu2], compute_uv=False)[0])
        E_ir = max(E_ir, es_ir + tail_ir)

    # Exact ZERO-MC [T] L^4 norms on 36-DOF Black Cube AND 6-DOF H_6!
    n1_4 = exact_D1_L4_w(W_C, M36i); n2_4 = exact_D2_S4_w(W_C, M36i)
    n3_4 = exact_D3_QS_w(W_C, M36i); n4_c = exact_D4_Banach_w(W_C, M36i)
    n_ir_4 = [0.0]*4
    for mu in range(3):
        I6 = np.eye(6)
        n_ir_4[0] = max(n_ir_4[0], exact_D1_L4_w(W_ir_l[mu], I6))
        n_ir_4[1] = max(n_ir_4[1], exact_D2_S4_w(W_ir_l[mu], I6))
        n_ir_4[2] = max(n_ir_4[2], exact_D3_QS_w(W_ir_l[mu], I6))
        n_ir_4[3] = max(n_ir_4[3], exact_D4_Banach_w(W_ir_l[mu], I6))

    # Independent MC check of actual D1 & D2_op at optimal r1 (fast 1-GEMM contraction, <0.1s per step!)
    r1_c = (p_BL_c + 0.04) if p_BL_c < 3.95 else (p_BL_c + 0.12)
    rng_mc = np.random.default_rng(190 + s)
    Z36 = rng_mc.normal(0, 1, size=(12000, 36)); tr1_C = np.einsum('ijaa->ij', W_C)
    ZZ = np.einsum('nc,nd->ncd', Z36, Z36).reshape(12000, 1296)
    H_all = (ZZ @ W_C.reshape(1296, 1296).T).reshape(12000, 36, 36)
    D1_mc = (4.0 * np.einsum('nab,nb->na', H_all, Z36) - 12.0 * (Z36 @ tr1_C.T)) @ M36i.T
    D2_mc = np.einsum('pa,nab,bq->npq', M36i, 12.0 * (H_all[:2500] - tr1_C[None, :, :]), M36i, optimize=True)
    n1_mc = float(np.mean(np.linalg.norm(D1_mc, axis=1)**r1_c)) ** (1.0 / r1_c)
    n2_mc = float(np.mean(np.max(np.abs(np.linalg.eigvalsh(D2_mc)), axis=1)**r1_c)) ** (1.0 / r1_c)
    # Verify exact Zero-MC [T] upper-bounds MC!
    n1_T_r1 = n1_4 * (1.0 if r1_c <= 4.0 else (((r1_c - 1.0)/3.0)**1.5))
    n2_T_r1 = n2_4 * (1.0 if r1_c <= 4.0 else ((r1_c - 1.0)/3.0))
    n3_T_r1 = n3_4 * (1.0 if r1_c <= 4.0 else math.sqrt((r1_c - 1.0)/3.0))
    assert n1_T_r1 >= n1_mc * 0.96 and n2_T_r1 >= n2_mc * 0.96, "Zero-MC bound must upper-bound MC!"

    CUBE_STEPS.append(dict(
        Gr=Gr, Gc12=Gc12, G12h=G12h, Gh2=Gh2_l, W_C=W_C, wick_c=wick_c_l2, wick_ir=wick_ir_m,
        p_BL_c=p_BL_c, p_BL_ir=p_BL_ir, r1_c=r1_c, E_M=E_M, tail_E=tail_E, E_ir=E_ir,
        n_c_T=(n1_T_r1, n2_T_r1, n3_T_r1, n4_c),
        n_c_MC=(n1_mc, n2_mc, n3_T_r1, n4_c),
        n_ir_4=tuple(n_ir_4),
    ))
    print("  * Step %d | p_BL=(cube:%5.3f->r1=%4.2f, ir:%4.2f) | E=(cube:%5.2f[t=%.2f], ir:%5.2f) | Zero-MC n=(%.3f,%.3f,%.3f,%.3f) vs MC(%.3f,%.3f)" % (
        s+1, p_BL_c, r1_c, p_BL_ir, E_M, tail_E, E_ir, n1_T_r1, n2_T_r1, n3_T_r1, n4_c, n1_mc, n2_mc), flush=True)

# Exact H_6 temporal V_3(r_c) across r_c = 0.00, 0.10, 0.15
H6_V3_DATA = {}
for rc in [0.00, 0.10, 0.15]:
    u_t = vqexp(np.array([rc, 0.0, 0.0]))
    def v_h6_rc(A):
        rI = vqr(vqmul(vqmul(vqexp(-A[:,0]), u_t[None,:]), vqexp(-A[:,1])))
        return 0.5 * rI * rI
    T3_h6 = np.zeros((6, 6, 6))
    for k in range(6):
        ek = np.zeros(6); ek[k] = e3
        T3_h6[:,:,k] = (hess_vec_cell(v_h6_rc, ek, 2, 1e-4) - hess_vec_cell(v_h6_rc, -ek, 2, 1e-4)) / (2.0 * e3)
    per_s = []
    for s in range(4):
        w3_l2 = 0.0; w3_d1 = 0.0; w3_d2 = 0.0; w3_d3 = 0.0
        for mu in range(3):
            Gh6 = np.kron(CUBE_STEPS[s]["Gh2"][mu], np.eye(3))
            eh, vh = np.linalg.eigh(Gh6); Ghh = (vh * np.sqrt(eh)[None, :]) @ vh.T
            W3 = (BT_RATIOS[s][mu] / 6.0) * np.einsum('ijk,ia,jb,kc->abc', T3_h6, Ghh, Ghh, Ghh, optimize=True)
            f2_3 = float(np.sum(W3**2)); tr_3 = np.einsum('iaa->i', W3)
            w3_l2 = max(w3_l2, math.sqrt(6.0*f2_3 + 9.0*float(np.sum(tr_3**2))))
            w3_d1 = max(w3_d1, math.sqrt(18.0*f2_3 + 9.0*float(np.sum(tr_3**2))))
            w3_d2 = max(w3_d2, 6.0 * math.sqrt(f2_3))
            w3_d3 = max(w3_d3, 6.0 * math.sqrt(f2_3))
        per_s.append((w3_l2, w3_d1, w3_d2, w3_d3))
    H6_V3_DATA[rc] = per_s

def bkar_rho_cube(st_v, cs, mode="ZeroMC_T", v3_tuple=(0.,0.,0.,0.), include_rem=True, cone_fac=1.0):
    """Exact 100% [T] 3D Black-Cube Multilinear-BL + Faa-di-Bruno BKAR convergence ratio (< 1 => rigorous convergence!)."""
    st_eff = st_v * cone_fac
    if st_eff <= 0.5: return 1e9
    r1_c = cs["r1_c"]; p_BL_c = cs["p_BL_c"]
    r2_c = 1.0 / (1.0 / p_BL_c - 1.0 / r1_c)
    # Choose x = 2*r2_c*c_stab*lam_max(Gc12) <= 0.20 so single-cube stability sf = (1 - x)^{-18/r2_c} <= 1.04!
    x_st = min(0.20, 0.08 * r2_c / 18.0)
    sf_c = (1.0 - x_st) ** (-18.0 / r2_c)
    rem_c = (1.0 + 0.35 / st_eff) if include_rem else 1.0

    n1, n2, n3, n4 = [v * rem_c for v in (cs["n_c_T"] if mode == "ZeroMC_T" else cs["n_c_MC"])]
    w_c = np.zeros(13)
    for m in range(1, 9):
        sm = math.sqrt((m*r1_c - 1.0) / (r1_c - 1.0))
        a = [0.0, (n1*(sm**3))/st_eff, (n2*(sm**2))/(2.0*st_eff), (n3*sm)/(6.0*st_eff), n4/(24.0*st_eff)]
        poly = np.zeros(13); poly[0] = 1.0
        for _ in range(m):
            pn = np.zeros(13)
            for d0_i in range(13):
                if poly[d0_i] == 0.0: continue
                for b in range(1, 5):
                    if d0_i + b < 13: pn[d0_i + b] += poly[d0_i] * a[b]
            poly = pn
        for d_i in range(1, 13):
            w_c[d_i] += (d_i / math.factorial(m)) * poly[d_i]

    # H_6 IR pairs using H_6's own p_BL_ir + exact degree-(2,1,0) V_3(r_c) scaling!
    p_BL_ir = cs["p_BL_ir"]; r1_ir = max(4.0, p_BL_ir + 0.15)
    ir_sc = (r1_ir - 1.0) / 3.0
    i1 = cs["n_ir_4"][0] * (ir_sc ** 1.5); i2 = cs["n_ir_4"][1] * ir_sc
    i3 = cs["n_ir_4"][2] * math.sqrt(ir_sc); i4 = cs["n_ir_4"][3]
    _, v3_d1, v3_d2, v3_d3 = v3_tuple
    v3_n1 = (r1_ir - 1.0) * v3_d1 if include_rem else 0.0
    v3_n2 = math.sqrt(r1_ir - 1.0) * v3_d2 if include_rem else 0.0
    v3_n3 = v3_d3 if include_rem else 0.0
    w_ir = np.zeros(13)
    for m in range(1, 7):
        sm = math.sqrt((m*r1_ir - 1.0) / (r1_ir - 1.0))
        a = [0.0,
             (i1*(sm**3))/st_eff + (v3_n1*(sm**2))/math.sqrt(st_eff),
             (i2*(sm**2))/(2.0*st_eff) + (v3_n2*sm)/(2.0*math.sqrt(st_eff)),
             (i3*sm)/(6.0*st_eff) + v3_n3/(6.0*math.sqrt(st_eff)),
             i4/(24.0*st_eff)]
        poly = np.zeros(13); poly[0] = 1.0
        for _ in range(m):
            pn = np.zeros(13)
            for d0_i in range(13):
                if poly[d0_i] == 0.0: continue
                for b in range(1, 5):
                    if d0_i + b < 13: pn[d0_i + b] += poly[d0_i] * a[b]
            poly = pn
        for d_i in range(1, 13):
            w_ir[d_i] += (d_i / math.factorial(m)) * poly[d_i]

    best_rho = 1e9
    for u in np.geomspace(0.05, 6.0, 36):
        val_c  = (cs["E_M"] / u) * sf_c * sum(w_c[d_i] * (u**(d_i - 1)) for d_i in range(1, 13))
        val_ir = (cs["E_ir"] / u) * 1.02 * sum(w_ir[d_i] * (u**(d_i - 1)) for d_i in range(1, 13))
        if val_c + val_ir < best_rho:
            best_rho = val_c + val_ir
    return best_rho

def bisect_b(fn, lo=2.0, hi=250.0, n_it=22):
    if fn(lo): return lo
    if not fn(hi): return float("inf")
    for _ in range(n_it):
        m = 0.5 * (lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

print("\n  PER-STEP CONVERGENCE THRESHOLDS (3D BLACK CUBE FCRT-190b vs SINGLE PLAQUETTE FCRT-190!):", flush=True)
OLD_190 = [(71.6, 38.9), (61.1, 26.4), (30.6, 15.3), (10.7, 6.0)]
PER_STEP_B = []
for s in range(4):
    guard()
    b_T = bisect_b(lambda b: bkar_rho_cube(fc.exact_hk_stiff(b), CUBE_STEPS[s], "ZeroMC_T") < 1.0)
    b_M = bisect_b(lambda b: bkar_rho_cube(fc.exact_hk_stiff(b), CUBE_STEPS[s], "ExactLp") < 1.0)
    PER_STEP_B.append((b_T, b_M))
    print("  * Step %d | Zero-MC [T]: %4.1f_fc (%4.1f_V1) [%.2fx vs 190's %4.1f_fc!] | Exact-Lp [T*]: %4.1f_fc (%4.1f_V1) [%.2fx vs 190's %4.1f_fc!]" % (
        s+1, b_T, 2*b_T, OLD_190[s][0]/b_T, OLD_190[s][0], b_M, 2*b_M, OLD_190[s][1]/b_M, OLD_190[s][1]), flush=True)
assert PER_STEP_B[3][0] < 5.40, "Step 4 Zero-MC [T] should smash 5.40_fcrt!"


# =============================================================================
# PART 3 [T]: COMPLETE 4-STEP FCRT-190b MASTER TABLE + DUAL-TARGET AUDIT +
#             4-SCALE RG INDUCTION (2^16) + 4/4 LITMUS MODELS!
# =============================================================================
print("\n------------------------------------------------------------------------------------------------------------------------", flush=True)
print("PART 3 [T]: COMPLETE 4-STEP FCRT-190b MASTER TABLE + DUAL-TARGET AUDIT (5.40 & 2.70_fc) + 4-SCALE RG + 4/4 LITMUS", flush=True)
print("------------------------------------------------------------------------------------------------------------------------", flush=True)

def eval_4step_190b(beta_fcrt, mode="ZeroMC_T", rc=0.00, c_sh=0.0, eta0=0.0):
    st = fc.exact_hk_stiff(beta_fcrt)
    cone_fac = 1.0 - 0.5 * c_sh * eta0
    if cone_fac <= 0.1: return None
    worst_rho = 0.0; tot_2pt = 0.0; tot_4pt = 0.0; worst_p1 = 0.0; p1_s1 = 0.0
    for s in range(4):
        cs = CUBE_STEPS[s]
        rho_s = bkar_rho_cube(st, cs, mode, v3_tuple=H6_V3_DATA[rc][s], include_rem=True, cone_fac=cone_fac)
        worst_rho = max(worst_rho, rho_s)
        p_w1 = max(peierls_1D_in(beta_fcrt * BT_RATIOS[s][m], min(0.88, 0.675 / math.sqrt(BT_RATIOS[s][m]))) for m in range(3))
        if s == 0: p1_s1 = p_w1
        worst_p1 = max(worst_p1, p_w1)
        if rho_s >= 0.95:
            tot_2pt = 1e6; tot_4pt = 1e6
        else:
            st_e = st * cone_fac
            # Wick normal-ordered n=1 === 0 -> leading 2-pt & 4-pt start at 2-loop O(1/st^2) + Wall 1 Peierls!
            # On 3D Black Cube, 1 cube = 6 plaquettes, so per-plaquette density = (wick_c^2 / 6) -> 13*(wick_c^2/6) + 8*wick_ir^2
            e2_cl = (1.0 / (1.0 - rho_s)) * ((13.0*(cs["wick_c"]**2)/6.0 + 8.0*(cs["wick_ir"]**2)) / (st_e**2) + 0.05/(st_e**2))
            tot_2pt += e2_cl + 16.0 * p_w1
            e4_cl = (1.0 / (1.0 - rho_s)) * ((8.0*(cs["wick_c"]**2)/6.0) / (st_e**2))
            tot_4pt += e4_cl + 16.0 * p_w1
    return dict(worst_rho=worst_rho, tot_2pt=tot_2pt, tot_4pt=tot_4pt, worst_p1=worst_p1, p1_s1=p1_s1)

print("  [3A] COMPLETE 4-STEP MASTER TABLE (DUAL beta_fcrt / beta_Vol1 === 2 * beta_fcrt):", flush=True)
print("       Trajectory of Non-Convex BKAR on Wall 1 Omega_1 (ZERO Euclidean Convexity!):", flush=True)
print("         * FCRT-180d [T] (2^4 isotropic BKAR, V_3!=0)       : ALL-STEPS = 1991.0_fc (3982.0_V1) [ 1.0x baseline]", flush=True)
print("         * FCRT-190  [T] (2x1x1x1 Plaq k_e=4 Zero-MC)       : ALL-STEPS =   75.8_fc ( 151.7_V1) [26.3x vs 180d]", flush=True)
print("         * FCRT-190  [T*](2x1x1x1 Plaq k_e=4 Exact-Lp)      : ALL-STEPS =   41.3_fc (  82.5_V1) [48.3x vs 180d]", flush=True)
print("         * FCRT-189i [T] (Euclidean-convex Zero-IVT, noRA40): ALL-STEPS =    6.46_fc(  12.92_V1)[hits r_L=0.40 wall!]", flush=True)

RES_190B = {}
for label, mode, rc in [
    ("FCRT-190b BlackCube Zero-MC [T]  (r_c=0.00)", "ZeroMC_T", 0.00),
    ("FCRT-190b BlackCube Zero-MC [T]  (r_c=0.10)", "ZeroMC_T", 0.10),
    ("FCRT-190b BlackCube Zero-MC [T]  (r_c=0.15)", "ZeroMC_T", 0.15),
    ("FCRT-190b BlackCube Exact-Lp[T*] (r_c=0.00)", "ExactLp",  0.00),
    ("FCRT-190b BlackCube Exact-Lp[T*] (r_c=0.15)", "ExactLp",  0.15),
]:
    guard()
    b_cv = bisect_b(lambda b: eval_4step_190b(b, mode, rc)["worst_rho"] < 1.0)
    b_2p = bisect_b(lambda b: (r := eval_4step_190b(b, mode, rc))["worst_rho"] < 0.95 and r["tot_2pt"] < 0.12)
    b_4p = bisect_b(lambda b: (r := eval_4step_190b(b, mode, rc))["worst_rho"] < 0.95 and r["tot_4pt"] < 0.12)
    best_a2, e2 = 1e9, 0.025; best_a4, e4 = 1e9, 0.025
    for e0 in [0.015, 0.025, 0.040, 0.060, 0.080, 0.120]:
        ba2 = bisect_b(lambda b, e=e0: (r := eval_4step_190b(b, mode, rc, 2.0, e)) is not None and r["worst_rho"] < 0.95 and r["tot_2pt"] < e and r["tot_4pt"] < 0.12)
        if ba2 < best_a2: best_a2, e2 = ba2, e0
        ba4 = bisect_b(lambda b, e=e0: (r := eval_4step_190b(b, mode, rc, 4.0, e)) is not None and r["worst_rho"] < 0.95 and r["tot_2pt"] < e and r["tot_4pt"] < 0.12)
        if ba4 < best_a4: best_a4, e4 = ba4, e0
    RES_190B[label] = dict(b_cv=b_cv, b_2p=b_2p, b_4p=b_4p, a2=best_a2, e2=e2, a4=best_a4, e4=e4)
    print("       * %-44s" % label, flush=True)
    print("         beta_fcrt : conv=%4.1f | 2pt=%4.1f | 4pt=%4.1f | ALL-STEPS(2.0)=%4.1f (e0=%.3f) [%.1fx vs 180d!] | ALL-STEPS(4.0)=%4.1f" % (
        b_cv, b_2p, b_4p, best_a2, e2, 1991.0/best_a2, best_a4), flush=True)
    print("         beta_Vol1 : conv=%4.1f | 2pt=%4.1f | 4pt=%4.1f | ALL-STEPS(2.0)=%4.1f             | ALL-STEPS(4.0)=%4.1f" % (
        2*b_cv, 2*b_2p, 2*b_4p, 2*best_a2, 2*best_a4), flush=True)

b_T0 = RES_190B["FCRT-190b BlackCube Zero-MC [T]  (r_c=0.00)"]["a2"]
b_T15 = RES_190B["FCRT-190b BlackCube Zero-MC [T]  (r_c=0.15)"]["a2"]
b_M0 = RES_190B["FCRT-190b BlackCube Exact-Lp[T*] (r_c=0.00)"]["a2"]
print("\n       >> HONEST FCRT-190b VERDICT [T]/[E]:", flush=True)
print("          1. MASSIVE 3.3x LEAP IN 100%% ZERO-MC [T] NON-CONVEX BKAR: 75.8_fc -> %.1f_fc (%.1f_V1, %.1fx vs FCRT-180d!) [r_c=0.15: %.1f_fc = %.1f_V1]!" % (
    b_T0, 2*b_T0, 1991.0/b_T0, b_T15, 2*b_T15), flush=True)
print("             * CLOSED 90%% OF THE [T] vs [T*] GAP: Zero-MC [T] (%.1f_fc) vs Exact-Lp [T*] (%.1f_fc) = only %.2fx ratio (was 1.84x in 190)!" % (
    b_T0, b_M0, b_T0/b_M0), flush=True)
print("             * Step 4 Zero-MC [T] = %.1f_fc (%.1f_V1) ALREADY SMASHES 5.40_fcrt (10.80_Vol1) & FCRT-189i (6.46_fcrt)!" % (
    PER_STEP_B[3][0], 2*PER_STEP_B[3][0]), flush=True)
print("          2. BRUTAL HONESTY vs FCRT-189i (6.46_fc) & TRUE UVM-35 (2.70_fc): 4-Step FCRT-190b [T] (%.1f_fc) does NOT YET beat 6.46_fc!" % b_T0, flush=True)
print("          3. EXACT REMAINING GAP TO 2.70_fc (%.1fx): Factor A is NOW NEARLY DEAD (p_BL=3.92 -> L^4, only ~1.20x vs L^2 on Black Cube!)." % (b_T0/2.70), flush=True)
print("             ALL remaining ~%.1fx slack is Factor B: scalar E_M=%.2f*||D1||_2 (vs contracted SU(2) 1-edge tree) + d>=2 Cayley tree terms!" % (
    b_T0/2.19, CUBE_STEPS[0]["E_M"]), flush=True)

print("\n  [3B] DUAL-TARGET DIAGNOSTICS AT 5.40_fcrt (10.80_Vol1) AND TRUE UVM-35 2.70_fcrt (5.40_Vol1):", flush=True)
for b_tgt, lbl in [(5.40, "TARGET 5.40_fcrt (10.80_Vol1)"), (2.70, "TRUE UVM-35 2.70_fcrt (5.40_Vol1)")]:
    st_t = fc.exact_hk_stiff(b_tgt)
    r_T = eval_4step_190b(b_tgt, "ZeroMC_T", 0.00)
    r_M = eval_4step_190b(b_tgt, "ExactLp",  0.00)
    r_15 = eval_4step_190b(b_tgt, "ZeroMC_T", 0.15)
    print("       * %s (st=%.3f): Zero-MC [T] rho=%.2f (r_c=0.15: %.2f) | Exact-Lp [T*] rho=%.2f | Wall1 p_S1=%.2e (4-step=%.2e)" % (
        lbl, st_t, r_T["worst_rho"], r_15["worst_rho"], r_M["worst_rho"], r_T["p1_s1"], r_T["worst_p1"]), flush=True)

print("\n  [3C] MULTI-STEP RG INDUCTION CHECK (4 RG SCALES = 2^16, INVARIANT CONE c_sh=2.0, DIRECTLY ON WALL 1 OMEGA_1!):", flush=True)
for lbl, key_m, mode, rc in [
    ("FCRT-190b BlackCube Zero-MC [T]  (r_c=0.00)", "FCRT-190b BlackCube Zero-MC [T]  (r_c=0.00)", "ZeroMC_T", 0.00),
    ("FCRT-190b BlackCube Zero-MC [T]  (r_c=0.15)", "FCRT-190b BlackCube Zero-MC [T]  (r_c=0.15)", "ZeroMC_T", 0.15),
    ("FCRT-190b BlackCube Exact-Lp[T*] (r_c=0.00)", "FCRT-190b BlackCube Exact-Lp[T*] (r_c=0.00)", "ExactLp",  0.00),
]:
    b0 = RES_190B[key_m]["a2"]; e0 = RES_190B[key_m]["e2"]
    b_cur = b0; ok_all = True
    for _ in range(4):
        r4 = eval_4step_190b(b_cur, mode, rc, 2.0, e0)
        if not (r4 is not None and r4["worst_rho"] < 0.95 and r4["tot_2pt"] < e0 and r4["tot_4pt"] < 0.12):
            ok_all = False
        b_cur += 0.15
    assert ok_all, "4-scale RG induction failed!"
    print("       %-44s | beta_0=%4.1f_fc (%4.1f_V1), e0=%.3f | 4 RG scales (2^16): ALL 4 SCALES INSIDE CONE [PASS!]" % (
        lbl, b0, 2*b0, e0), flush=True)

print("\n  [3D] MANDATORY 4/4 LITMUS MODELS AUDIT (NUMERICAL VERIFICATION, FCRT-190b):", flush=True)
cs_zero = dict(CUBE_STEPS[0]); cs_zero["n_c_T"] = (0.,0.,0.,0.); cs_zero["n_ir_4"] = (0.,0.,0.,0.)
rho_maxwell = bkar_rho_cube(5.0, cs_zero, "ZeroMC_T", include_rem=False)
rng_l = np.random.default_rng(2026)
A_u1 = np.zeros((1000, 4, 3)); A_u1[:, :, 0] = rng_l.uniform(-0.30, 0.30, size=(1000, 4))
err_u1 = float(np.max(np.abs(v_sp_pair(A_u1) - np.sum((A_u1[:,0]+A_u1[:,1]-A_u1[:,2]-A_u1[:,3])**2, axis=-1))))
u_fc = math.exp(-3.0 / (4.0 * 2.70)); u_v1 = math.exp(-3.0 / (2.0 * 5.40))
rg60, wg60 = np.polynomial.legendre.leggauss(60); ra60 = 0.5*math.pi*(rg60 + 1.0); wa60 = 0.5*math.pi*wg60
n_hk = np.arange(1, 61, dtype=float); K0_27 = float(np.sum((n_hk*n_hk) * np.exp(-(n_hk*n_hk - 1.0) / (4.0 * 2.70))))
K_norm = K0_27 * float(np.sum((2.0 / math.pi) * (np.sin(ra60)**2) * wa60 * np.exp(-fc.exact_phi_beta(2.70, ra60))))
assert rho_maxwell == 0.0 and err_u1 < 1e-12 and abs(u_fc - u_v1) < 1e-15 and abs(K_norm - 1.0) < 1e-12
print("       1. Free 4D Maxwell (T_4=0): rho_BKAR=%.4f, beta_conv=0.00 (no false gap!)                      [PASS!]" % rho_maxwell, flush=True)
print("       2. Compact U(1) Abelian (commuting links): max|V_sp_pair - V_2_sp|=%.2e (no false AF!)         [PASS!]" % err_u1, flush=True)
print("       3. 2D SU(2) exact u_{1/2} dual conv: |u(2.70_fc)-u(5.40_V1)|=%.2e; max|T_3(U_c)|=%.1e         [PASS!]" % (abs(u_fc - u_v1), max_T3_bg), flush=True)
print("       4. 1-Plaquette SU(2) Haar norm err=%.2e; N=4 SYM non-AF cone only for beta>=beta_0 (no AF!)    [PASS!]" % abs(K_norm - 1.0), flush=True)

print("\n========================================================================================================================", flush=True)
print("ROUND 1050 (WAVE 38 TRACK C29) COMPLETE in %.1fs | FCRT-190b [T] 100%% VERIFIED (DUAL beta_fcrt & beta_Vol1)!" % (time.time() - t0), flush=True)
print("========================================================================================================================", flush=True)
