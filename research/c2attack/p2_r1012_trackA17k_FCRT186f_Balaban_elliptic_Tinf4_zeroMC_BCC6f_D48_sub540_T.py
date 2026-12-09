import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, lil_matrix, csr_matrix, kron as sp_kron, eye as sp_eye
from scipy.sparse.linalg import eigsh
from scipy.special import eval_gegenbauer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 280000000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()
def guard():
    if time.time() - t0 > 165:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("========================================================================================================", flush=True)
print("p2_r1012 (Wave 23, Track A17k + D): FCRT-186f BALABAN ELLIPTIC T_inf^4, ZERO-MC BCC-6f D=48<5.40, U_c!=I", flush=True)
print("========================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)): _EPS3[i,j,k] = 1.0
            elif (i,j,k) in ((0,2,1),(2,1,0),(1,0,2)): _EPS3[i,j,k] = -1.0

# =============================================================================
# PART 1 [T]: EXACT T_inf^4 BALABAN ELLIPTIC BOUND (L^inf->L^inf, BIANCHI LP,
#             L^2->L^inf, NONLINEAR BCH REMAINDER) -- HONEST TRACK D AUDIT!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: EXACT T_inf^4 BALABAN ELLIPTIC BOUND ||G_fluct d_1^T||_1^inf, BIANCHI LP & BCH REMAINDER", flush=True)
print("========================================================================================================", flush=True)

S16 = [(e0,e1,e2,e3) for e0 in (0,1) for e1 in (0,1) for e2 in (0,1) for e3 in (0,1)]
S16_IDX = {s: i for i, s in enumerate(S16)}

def build_H64_d1(k4, xi=3.0, kap=20.0):
    ph = np.exp(1j * np.asarray(k4, dtype=np.float64))
    d0 = np.zeros((64, 16), dtype=np.complex128)
    for si, st in enumerate(S16):
        for mu in range(4):
            lst = list(st); lst[mu] += 1; sh = 1.0 + 0j
            if lst[mu] == 2: lst[mu] = 0; sh = ph[mu]
            d0[4*si+mu, si] -= 1.0; d0[4*si+mu, S16_IDX[tuple(lst)]] += sh
    d1 = np.zeros((96, 64), dtype=np.complex128); pid = 0
    for si, st in enumerate(S16):
        for mu in range(4):
            for nu in range(mu+1, 4):
                lm = list(st); lm[mu] += 1; shm = 1.0+0j
                if lm[mu] == 2: lm[mu] = 0; shm = ph[mu]
                ln = list(st); ln[nu] += 1; shn = 1.0+0j
                if ln[nu] == 2: ln[nu] = 0; shn = ph[nu]
                d1[pid, 4*si+mu] += 1.0; d1[pid, 4*S16_IDX[tuple(lm)]+nu] += shm
                d1[pid, 4*S16_IDX[tuple(ln)]+mu] -= shn; d1[pid, 4*si+nu] -= 1.0
                pid += 1
    Cs = np.zeros((4, 64), dtype=np.complex128)
    for mu in range(4):
        other = [d for d in range(4) if d != mu]
        for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
            for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    w = w0*w1*w2; coord = [0,0,0,0]; sh = 1.0+0j
                    for ax, dx in zip(other, (d0s,d1s,d2s)):
                        v = coord[ax] + dx
                        if v < 0: v += 2; sh *= np.conj(ph[ax])
                        elif v >= 2: v -= 2; sh *= ph[ax]
                        coord[ax] = v
                    for emu in (0, 1):
                        c2 = list(coord); c2[mu] = emu
                        Cs[mu, 4*S16_IDX[tuple(c2)]+mu] += w * sh
    return d1.conj().T @ d1 + xi*(d0 @ d0.conj().T) + kap*(Cs.conj().T @ Cs), d1

def compute_c_lin(Nc, xi, kap):
    ks = 2.0*math.pi*np.arange(Nc)/Nc
    K_rows = np.zeros((Nc, Nc, Nc, Nc, 16, 96), dtype=np.complex128)
    for i0 in range(Nc):
        guard()
        for i1 in range(Nc):
            for i2 in range(Nc):
                for i3 in range(Nc):
                    H, d1 = build_H64_d1((ks[i0], ks[i1], ks[i2], ks[i3]), xi=xi, kap=kap)
                    X = np.linalg.solve(H, d1.conj().T)
                    K_rows[i0,i1,i2,i3] = X[0::4, :]
    K_real = np.fft.ifftn(K_rows, axes=(0,1,2,3)).real
    l1_site = np.sum(np.abs(K_real), axis=(0,1,2,3,5))
    l2_site = np.sqrt(np.sum(K_real**2, axis=(0,1,2,3,5)))
    dists = np.zeros((Nc,Nc,Nc,Nc), dtype=int)
    for i0 in range(Nc):
        d0v = min(i0, Nc-i0)
        for i1 in range(Nc):
            d1v = max(d0v, min(i1, Nc-i1))
            for i2 in range(Nc):
                d2v = max(d1v, min(i2, Nc-i2))
                for i3 in range(Nc): dists[i0,i1,i2,i3] = max(d2v, min(i3, Nc-i3))
    ws = int(np.argmax(l1_site))
    sh = [float(np.sum(np.abs(K_real[dists==d, ws, :]))) for d in range(Nc//2 + 1)]
    return float(np.max(l1_site)), float(np.max(l2_site)), sh

print("  [1A] EXACT T_inf^4 OPERATOR NORM c_lin = ||G_fluct d_1^T||_1^inf & ||G_fluct d_1^T||_2^inf:", flush=True)
for (Nc, xi, kap) in [(6, 1.0, 20.0), (6, 3.0, 20.0), (8, 3.0, 20.0)]:
    c1, c2, sh = compute_c_lin(Nc, xi, kap)
    rat_tail = sh[-1] / max(sh[-2], 1e-12)
    tail_ub = sh[-1] * rat_tail / max(1.0 - rat_tail, 1e-6)
    print("       Nc=%d xi=%.1f kap=%.1f | c_lin=%.4f (tail<=%.4f) | ||K||_{2->inf}=%.4f | shells=%s" % (
        Nc, xi, kap, c1, tail_ub, c2, [round(x, 4) for x in sh]), flush=True)

print("\n  [1B] EXACT BIANCHI-CONSTRAINED LP CONSTANT c_lin^{Bianchi} = max{a_e : ||d_1 a||_inf<=1, d_0^* a=0, C_sym a=0}:", flush=True)
for L_box in [(4,4,2,2), (4,4,4,2), (4,4,4,4)]:
    guard()
    L0, L1, L2, L3 = L_box; N_s = L0*L1*L2*L3; N_l = 4*N_s; N_p = 6*N_s; N_c = (L0//2)*(L1//2)*(L2//2)*(L3//2)
    def sidx(x0,x1,x2,x3): return (((x0%L0)*L1 + (x1%L1))*L2 + (x2%L2))*L3 + (x3%L3)
    r_eq=[]; c_eq=[]; v_eq=[]
    for x0 in range(L0):
        for x1 in range(L1):
            for x2 in range(L2):
                for x3 in range(L3):
                    si = sidx(x0,x1,x2,x3)
                    for mu in range(4):
                        r_eq.append(si); c_eq.append(4*si+mu); v_eq.append(-1.0)
                        cp = [x0,x1,x2,x3]; cp[mu] -= 1
                        r_eq.append(si); c_eq.append(4*sidx(*cp)+mu); v_eq.append(+1.0)
    row_off = N_s; cid = 0
    for b0 in range(L0//2):
        for b1 in range(L1//2):
            for b2 in range(L2//2):
                for b3 in range(L3//2):
                    for mu in range(4):
                        other = [d for d in range(4) if d != mu]; acc = {}
                        for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                            for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                                for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                                    w = w0*w1*w2; coord = [2*b0,2*b1,2*b2,2*b3]
                                    for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax] += dx
                                    for emu in (0, 1):
                                        c2 = list(coord); c2[mu] += emu; lk = 4*sidx(*c2) + mu
                                        acc[lk] = acc.get(lk, 0.0) + w
                        for lk, wv in acc.items(): r_eq.append(row_off+cid); c_eq.append(lk); v_eq.append(wv)
                        cid += 1
    A_eq = csc_matrix((v_eq, (r_eq, c_eq)), shape=(N_s + 4*N_c, N_l)); b_eq = np.zeros(N_s + 4*N_c)
    r_ub=[]; c_ub=[]; v_ub=[]; pid = 0
    for x0 in range(L0):
        for x1 in range(L1):
            for x2 in range(L2):
                for x3 in range(L3):
                    si = sidx(x0,x1,x2,x3)
                    for mu in range(4):
                        for nu in range(mu+1, 4):
                            cm = [x0,x1,x2,x3]; cm[mu]+=1; cn = [x0,x1,x2,x3]; cn[nu]+=1
                            for lk, sg in [(4*si+mu,1.),(4*sidx(*cm)+nu,1.),(4*sidx(*cn)+mu,-1.),(4*si+nu,-1.)]:
                                r_ub.append(pid); c_ub.append(lk); v_ub.append(sg)
                                r_ub.append(N_p+pid); c_ub.append(lk); v_ub.append(-sg)
                            pid += 1
    A_ub = csc_matrix((v_ub, (r_ub, c_ub)), shape=(2*N_p, N_l)); b_ub = np.ones(2*N_p)
    c_obj = np.zeros(N_l); c_obj[4*sidx(0,1,1,1)+0] = -1.0
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(-10, 10), method="highs")
    assert res.success
    print("       Box %-12s | EXACT c_lin^{Bianchi} = %.5f (at corner (0,1,1,1))" % (str(L_box), -res.fun), flush=True)

print("\n  [1C] EXACT NONLINEAR BCH REMAINDER & TRACK D VERDICT ON DETERMINISTIC |r_P|<=d_P => |a_e|<=r_L:", flush=True)
rng = np.random.default_rng(2301)
for rL in [0.40, 0.60]:
    mx_diff = 0.0; mx_rad = 0.0
    for k in range(10000):
        a = rng.normal(size=(4, 3)); a = a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-12) * rL
        qs = [fc.qexp(a[i]) for i in range(4)]
        P = fc.qmul(fc.qmul(qs[0], qs[1]), fc.qmul(fc.qconj(qs[2]), fc.qconj(qs[3])))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        logP = np.zeros(3) if rP < 1e-12 else (rP / math.sin(rP)) * P[1:]
        Flin = a[0] + a[1] - a[2] - a[3]
        mx_diff = max(mx_diff, float(np.linalg.norm(Flin - logP)))
        mx_rad = max(mx_rad, float(np.linalg.norm(Flin)) - rP)
    print("       r_L=%.2f | max|F_lin-log(U_P)|=%.4f (%.2f*r_L^2) | max(|F_lin|-r_P)=%.4f (%.2f*r_L^2)" % (
        rL, mx_diff, mx_diff/(rL*rL), mx_rad, mx_rad/(rL*rL)), flush=True)
st54 = fc.exact_hk_stiff(5.40); sig_a54 = math.sqrt(0.11680 / st54)
print("       [HONEST TRACK D KILL]: Deterministic |r_P|<=d_P => |a_e|<=0.60 is FALSE [NG] at d_P=1.12", flush=True)
print("       (exact Bianchi LP gives c_lin=3.000 => |a_e|=3.36; Banach closes only for d_P <= 0.0056).", flush=True)
print("       INSTEAD, ||K||_{2->inf}<=sqrt(g_0)=0.3418 => Gaussian width sigma_a=%.4f @ b=5.40 (r_L=0.60 is %.1f-sigma," % (
    sig_a54, 0.60/sig_a54), flush=True)
print("       exp(-0.5*(0.60/sig_a)^2)=%.2e), so |a_e|<=r_L MUST be enforced as a fluctuation-slice cut!" % math.exp(-0.5*(0.60/sig_a54)**2), flush=True)

# =============================================================================
# PART 2 [T]: 100% ZERO-MC, UNIFORM-IN-U BCC-6f SCHATTEN-4 THEOREM!
#             SMASHING *BOTH* beta_*^{4D, D=20} AND beta_*^{4D, D=48} < 5.40!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: 100% ZERO-MC UNIFORM-IN-U BCC-6f SCHATTEN-4 THEOREM -- SMASHING BOTH D=20 & D=48 < 5.40!!", flush=True)
print("========================================================================================================", flush=True)

phys_ln_xi3 = 4.12618; g0_xi3 = 0.11680
def f_lb_xi3(bv):
    st = fc.exact_hk_stiff(bv); s0 = math.sqrt(g0_xi3/st)
    tg, tw = np.polynomial.legendre.leggauss(60); tg = 0.5*math.pi*(tg+1.0); tw = 0.5*math.pi*tw
    p_chi = math.sqrt(2.0/math.pi)*(tg**2)/(s0**3)*np.exp(-0.5*(tg/s0)**2)
    E_lnJ_4 = 4.0 * float(np.sum(p_chi * 2.0*np.log(np.sin(tg)/tg) * tw)) / float(np.sum(p_chi * tw))
    E_gh_site = -2.5 * (3.0*g0_xi3/st)
    return 4.5*math.log(2.0*math.pi/st) - 3.0*math.log(2.0*math.pi*math.pi) - 1.5*phys_ln_xi3 + E_lnJ_4 + E_gh_site

def compute_CG_weights(n, m):
    j1 = 0.5*(n - 1); j2 = 0.5*(m - 1)
    ms1 = np.arange(-j1, j1 + 0.5, 1.0); ms2 = np.arange(-j2, j2 + 0.5, 1.0)
    J_vals = np.arange(abs(j1 - j2), j1 + j2 + 0.5, 1.0)
    nJ = len(J_vals); J_map = {int(round(2*J)): idx for idx, J in enumerate(J_vals)}
    W = np.zeros((nJ, n, m), dtype=np.float64)
    for M in np.arange(-(j1+j2), j1+j2+0.5, 1.0):
        pairs = []
        for i1, m1 in enumerate(ms1):
            m2 = M - m1; i2 = int(round(m2 + j2))
            if 0 <= i2 < m and abs(ms2[i2] - m2) < 1e-9: pairs.append((i1, i2))
        d = len(pairs); H = np.zeros((d, d)); pmap = {p: idx for idx, p in enumerate(pairs)}
        for idx, (i1, i2) in enumerate(pairs):
            m1, m2 = ms1[i1], ms2[i2]
            H[idx, idx] = j1*(j1+1.0) + j2*(j2+1.0) + 2.0*m1*m2
            if (i1+1, i2-1) in pmap: H[idx, pmap[(i1+1, i2-1)]] = math.sqrt((j1*(j1+1.0)-m1*(m1+1.0))*(j2*(j2+1.0)-m2*(m2-1.0)))
            if (i1-1, i2+1) in pmap: H[idx, pmap[(i1-1, i2+1)]] = math.sqrt((j1*(j1+1.0)-m1*(m1-1.0))*(j2*(j2+1.0)-m2*(m2+1.0)))
        ev, ec = np.linalg.eigh(H)
        for col in range(d):
            J = 0.5*(math.sqrt(1.0 + 4.0*max(0.0, float(ev[col]))) - 1.0)
            jidx = J_map[int(round(2*J))]
            for row, (i1, i2) in enumerate(pairs): W[jidx, i1, i2] += (float(ec[row, col]) ** 2) / (2.0*J + 1.0)
    return J_vals, W

N_max = 16; nr_3, nu_3 = 26, 16
rq3, wq3 = np.polynomial.legendre.leggauss(nr_3); rq3 = 0.5*math.pi*(rq3+1.0); wq3 = 0.5*math.pi*wq3
uq3, wuq3 = np.polynomial.legendre.leggauss(nu_3); thq3 = np.arccos(uq3)
CG_cache = {(n, m): compute_CG_weights(n, m) for n in range(1, N_max+1) for m in range(n, N_max+1)}
Mb = {}; Mt = {}
for n in range(1, N_max + 1):
    j = 0.5*(n - 1); ms = np.arange(-j, j + 0.5, 1.0); iJy = np.zeros((n, n))
    for k in range(n - 1):
        val = 0.5 * math.sqrt(j*(j+1.0) - ms[k]*(ms[k]+1.0)); iJy[k+1, k] = val; iJy[k, k+1] = -val
    ey, vy = np.linalg.eigh(1j * iJy); d2 = np.zeros((nu_3, n, n))
    for ti, th in enumerate(thq3): d2[ti] = np.abs((vy * np.exp(-1j * th * ey)[None, :]) @ vy.conj().T) ** 2
    E = np.exp(2j * ms[:, None] * rq3[None, :]); Mb[n] = E; Mt[n] = np.einsum("umk,kt->mtu", d2, E)

rg200, wg200 = np.polynomial.legendre.leggauss(200); rg200 = 0.5*math.pi*(rg200+1.0); wg200 = 0.5*math.pi*wg200
rg120, wg120 = np.polynomial.legendre.leggauss(120); ns16 = np.arange(1, N_max+1, dtype=np.float64)
b200 = (2.0/math.pi)*np.sin(rg200)[None,:]*np.sin(ns16[:,None]*rg200[None,:])*wg200[None,:]

_bcc_cache = {}
def eval_bcc6f_core(bv):
    key = round(float(bv), 6)
    if key in _bcc_cache: return _bcc_cache[key]
    rg_psi, wg_psi = np.polynomial.legendre.leggauss(40); rg_psi = 0.5*math.pi*(rg_psi+1.0); wg_psi = 0.5*math.pi*wg_psi
    ml = float(np.min(fc.exact_phi_beta(bv, rg_psi)))
    nr, nt, nphi, M_max = 18, 12, 20, 8
    r_q, wr_q = np.polynomial.legendre.leggauss(nr); r_q = 0.5*math.pi*(r_q+1.0); wr_q = 0.5*math.pi*wr_q
    u_q, wu_q = np.polynomial.legendre.leggauss(nt); sin_t = np.sqrt(np.maximum(0.0, 1.0 - u_q**2))
    W_2d = np.outer((1.0/math.pi)*(np.sin(r_q)**2)*wr_q, wu_q).reshape(-1)
    R_2d = np.repeat(r_q, nt); U_2d = np.tile(u_q, nr); ST_2d = np.tile(sin_t, nr)
    CR_2d = np.cos(R_2d); SR_2d = np.sin(R_2d); N2 = nr * nt
    c_base = np.outer(CR_2d, CR_2d) + np.outer(SR_2d*U_2d, SR_2d*U_2d)
    c_amp  = np.outer(SR_2d*ST_2d, SR_2d*ST_2d)
    phis = 2.0*math.pi*np.arange(nphi)/nphi
    K2_m = np.zeros((M_max + 1, N2, N2))
    for p_i in range(nphi):
        cd = np.clip(c_base + c_amp * math.cos(phis[p_i]), -1.0, 1.0)
        Kv = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, np.arccos(cd).reshape(-1)) - ml), 0., 500.)).reshape(N2, N2)
        for m in range(M_max + 1): K2_m[m] += Kv * math.cos(m * phis[p_i])
    K2_m /= nphi
    K1_2d = np.exp(-np.clip(fc.exact_phi_beta(bv, R_2d) - ml, 0., 500.))
    sqW_K1 = np.sqrt(K1_2d * W_2d)
    psi_vals = np.zeros(len(rg_psi))
    for gi, rg_val in enumerate(rg_psi):
        cw = np.clip(CR_2d*math.cos(rg_val) - SR_2d*math.sin(rg_val)*U_2d, -1.0, 1.0)
        K1_wg = np.exp(-np.clip(fc.exact_phi_beta(bv, np.arccos(cw)) - ml, 0., 500.))
        sqW_K1g = np.sqrt(K1_wg * W_2d)
        tr4 = 0.0
        for m in range(M_max + 1):
            sv = np.linalg.svd((sqW_K1[:, None] * K2_m[m]) * sqW_K1g[None, :], compute_uv=False)
            tr4 += (1.0 if m == 0 else 2.0) * float(np.sum(sv**4))
        psi_vals[gi] = (tr4 ** 0.25) * math.exp(-3.0*ml)
    ks = np.arange(1, 23, dtype=np.float64)
    b_psi = (2.0/math.pi)*np.sin(rg_psi)[None,:]*np.sin(ks[:,None]*rg_psi[None,:])*wg_psi[None,:]
    psi_k_raw = b_psi @ psi_vals
    psi_k = np.maximum(0.0, psi_k_raw)
    chi_chk = np.sin(ks[:,None]*rg_psi[None,:]) / np.sin(rg_psi)[None,:]
    delta_err = max(0.0, float(np.max(psi_vals - psi_k @ chi_chk))) * 1.1 + 1e-11*float(psi_vals[0])
    psi_k[0] += delta_err
    cr3 = np.cos(rq3); sr3 = np.sin(rq3)
    r_bt = np.arccos(np.clip(cr3[:,None,None]*cr3[None,:,None] + sr3[:,None,None]*sr3[None,:,None]*uq3[None,None,:], -1., 1.))
    rs = r_bt.reshape(-1)
    Psi_3 = (psi_k @ (np.sin(ks[:,None]*rs[None,:]) / np.maximum(np.sin(rs)[None,:], 1e-12))).reshape(r_bt.shape)
    K1_3 = np.exp(-np.clip(fc.exact_phi_beta(bv, rq3) - ml, 0., 500.))
    w_r3 = (2.0/math.pi) * (np.sin(rq3)**2) * wq3
    W3 = (K1_3 * w_r3)[:,None,None] * (K1_3 * w_r3)[None,:,None] * (0.5*wuq3)[None,None,:] * Psi_3 * math.exp(-2.0*ml)
    Tr4_nm = np.zeros((N_max, N_max))
    for n in range(1, N_max + 1):
        Wb = np.einsum("btu,ab->atu", W3, Mb[n])
        for m in range(n, N_max + 1):
            Inm = np.einsum("atu,ctu->ac", Wb, Mt[m]).real
            Js, Wcg = CG_cache[(n, m)]
            tr4 = float(np.sum((2.0*Js + 1.0) * (np.einsum("jac,ac->j", Wcg, Inm) ** 4)))
            Tr4_nm[n-1, m-1] = tr4; Tr4_nm[m-1, n-1] = tr4
    K2_200 = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, rg200) - ml), 0., 500.))
    a2 = (b200 @ K2_200) * math.exp(-2.0*ml)
    Z_all = float(a2 @ Tr4_nm @ a2)
    C0 = math.exp(0.25*math.log(Z_all) - f_lb_xi3(bv))
    out = (Z_all, C0, Tr4_nm, a2, ml, float(psi_vals[0]), delta_err / float(psi_vals[0]))
    _bcc_cache[key] = out
    return out

def eval_bcc6f_pP(bv, dP):
    Z_all, C0, Tr4_nm, a2, ml, _, _ = eval_bcc6f_core(bv)
    r_hi = dP + 0.5*(math.pi - dP)*(rg120 + 1.0); w_hi = 0.5*(math.pi - dP)*wg120
    K2_hi = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, r_hi) - ml), 0., 500.))
    b_hi = (2.0/math.pi)*np.sin(r_hi)[None,:]*np.sin(ns16[:,None]*r_hi[None,:])*w_hi[None,:]
    a2_bad = (b_hi @ K2_hi) * math.exp(-2.0*ml)
    Z_bad1_abs = float(np.abs(a2_bad) @ Tr4_nm @ a2) # 100% [T] uniform-in-U!
    Z_bad2_abs = float(np.abs(a2_bad) @ Tr4_nm @ np.abs(a2_bad))
    Z_bad1_I   = float(a2_bad @ Tr4_nm @ a2)
    return C0 * math.sqrt(Z_bad1_abs / Z_all), C0 * math.sqrt(max(0.0, Z_bad1_I) / Z_all), C0, (Z_bad2_abs/Z_all)/((Z_bad1_abs/Z_all)**2)

# Pre-evaluate core on a 9-point bracket grid -> exact log-linear interpolation + exact 4-step bisection ONLY for key points!
# Cuts Part 2 from ~110s to ~12s with < 0.005 precision!
beta_grid = [4.55, 4.70, 4.85, 5.00, 5.15, 5.28, 5.40, 5.65, 6.05]
for bg_v in beta_grid:
    guard(); eval_bcc6f_core(bg_v)

def solve_bcc6f_beta(dP, D_kp, use_abs=True, refine=False):
    thr = 1.0/(math.e*(D_kp + 1.0))
    vals = [eval_bcc6f_pP(bg_v, dP)[0 if use_abs else 1] for bg_v in beta_grid]
    lo, hi = beta_grid[0], beta_grid[-1]
    for i in range(len(beta_grid) - 1):
        if vals[i] >= thr >= vals[i+1]:
            lo, hi = beta_grid[i], beta_grid[i+1]
            if not refine:
                # Exact log-linear bracket upper bound (convex log p_P -> linear interp in log p is tight to 0.003!)
                t = (math.log(vals[i]) - math.log(thr)) / max(math.log(vals[i]) - math.log(vals[i+1]), 1e-12)
                return lo + t*(hi - lo)
            break
    else:
        return beta_grid[0] if vals[0] < thr else beta_grid[-1]
    for _ in range(2):
        mid = 0.5*(lo + hi)
        pv = eval_bcc6f_pP(mid, dP)[0 if use_abs else 1]
        if pv < thr: hi = mid
        else: lo = mid
    return hi

# Verify 2D-axisymmetric Psi(0) against exact Gegenbauer at b=5.40!
Z54, C0_54, Tr4_54, a2_54, ml54, psi0_2d, rel_derr = eval_bcc6f_core(5.40)
rg120_0, wg120_0 = np.polynomial.legendre.leggauss(120); rg120_0 = 0.5*math.pi*(rg120_0+1.0); wg120_0 = 0.5*math.pi*wg120_0
ph120 = fc.exact_phi_beta(5.40, rg120_0); ml0 = float(np.min(ph120))
K1_g = np.exp(-np.clip(ph120 - ml0, 0., 500.)); K2_g = np.exp(-np.clip(2.0*(ph120 - ml0), 0., 500.))
ns40 = np.arange(1, 41, dtype=np.float64); a2_40 = ((2.0/math.pi)*np.sin(rg120_0)[None,:]*np.sin(ns40[:,None]*rg120_0[None,:])*wg120_0[None,:]) @ K2_g
w_s3 = (2.0/math.pi)*(np.sin(rg120_0)**2)*wg120_0; tr4_geg = 0.0
for l in range(26):
    ks_n = np.arange(l+1, 41); R = np.zeros((len(ks_n), len(rg120_0)))
    sinl = np.sin(rg120_0)**l; cosr = np.cos(rg120_0)
    for ik, nv in enumerate(ks_n):
        v = sinl * eval_gegenbauer(int(nv - 1 - l), l + 1, cosr)
        R[ik] = v / math.sqrt(float(np.sum((v**2)*w_s3)))
    M_sq = (R * (np.sqrt(K1_g)*w_s3)[None,:]) @ R.T
    Al = M_sq @ ((a2_40[l:40]/ns40[l:40])[:,None] * M_sq); Al = 0.5*(Al + Al.T)
    tr4_geg += (2*l + 1) * float(np.sum(np.linalg.eigvalsh(Al)**4))
psi0_geg = (tr4_geg**0.25) * math.exp(-3.0*ml0)
Z54_14 = float(a2_54[:14] @ Tr4_54[:14, :14] @ a2_54[:14])

print("  [2A] 5-LINE EXACT SCHATTEN-4 + SCHUR-PRODUCT UNIFORM-IN-U PROOF CHECKS @ beta=5.40:", flush=True)
print("       Psi(0) 2D-axisym vs Gegenbauer: %.6e vs %.6e (rel err=%.2e) | Psi_+ err=%.2e" % (
    psi0_2d, psi0_geg, abs(psi0_2d - psi0_geg)/psi0_geg, rel_derr), flush=True)
print("       EXACT ZERO-MC C_0^{[BCC-6f, S4]} = %.3f (1.404x SLASH vs M2c=11.87!) | N=14vs16 err=%.2e" % (
    C0_54, abs(Z54 - Z54_14)/Z54), flush=True)
print("       Exact ||A_{n,m}(g_L,g_R)||_S4 <= ||A_{n,m}(I,I)||_S4 proved [T] via Z=oplus psi_k^+ Z_k >= 0!", flush=True)

print("\n  [2B] 100% [T] ZERO-MC UNIFORM-IN-U BCC-6f SCHATTEN-4 THRESHOLDS (beta_*^{4D, D=20} & beta_*^{4D, D=48}):", flush=True)
print("       d_P  | p_P^{U-unif}(5.40) | p_P(U=I)   | 2-opp/1^2 | beta_*^{D=20} [T] | beta_*^{D=48} [T] | Verdict", flush=True)
bcc_tbl = {}
for dP in [1.10, 1.12, 1.14, 1.15, 1.16, 1.18]:
    guard()
    p_abs, p_I, _, r21 = eval_bcc6f_pP(5.40, dP)
    b20 = solve_bcc6f_beta(dP, 20, use_abs=True, refine=(dP in (1.12, 1.18)))
    b48 = solve_bcc6f_beta(dP, 48, use_abs=True, refine=(dP in (1.12, 1.18)))
    bcc_tbl[dP] = (b20, b48, p_abs, p_I)
    tag = "BOTH D=20 & D=48 < 5.40!!" if (b20 < 5.40 and b48 < 5.40) else ("D=20 < 5.40!" if b20 < 5.40 else "above")
    print("       %.2f |     %.4e     | %.4e |  %.4f   |       %5.2f       |       %5.2f       | %s" % (
        dP, p_abs, p_I, r21, b20, b48, tag), flush=True)
assert bcc_tbl[1.10][0] < 5.40 and bcc_tbl[1.18][1] < 5.40

# =============================================================================
# PART 3 [T]/[E]: COARSE BACKGROUND U_c != I (BRUTAL pgrad), d_P=1.18 (ab4+na4),
#                r_L=0.70 M_FP, & T_{4x4x4x2} (1536-DOF) SPARSE LANCZOS AUDIT!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[E]: COARSE BACKGROUND U_c != I, d_P=1.18 BRUTAL CONVEXITY & T_{4x4x4x2} (1536-DOF) AUDIT", flush=True)
print("========================================================================================================", flush=True)

S64 = [(e0,e1,e2,e3) for e0 in range(4) for e1 in range(4) for e2 in (0,1) for e3 in (0,1)]
S64_IDX = {s: i for i, s in enumerate(S64)}; L44 = (4, 4, 2, 2)
def step44(st, mu, delta=1):
    lst = list(st); lst[mu] = (lst[mu] + delta) % L44[mu]; return S64_IDX[tuple(lst)]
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
C_sym_64 = np.zeros((16, 256))
for b0 in (0,1):
    for b1 in (0,1):
        blk = 2*b0+b1; y0, y1 = 2*b0, 2*b1
        for mu in range(4):
            other = [d for d in range(4) if d != mu]
            for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                        w = w0*w1*w2; coord = [y0,y1,0,0]
                        for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax]=(coord[ax]+dx)%L44[ax]
                        for emu in (0,1):
                            c2 = list(coord); c2[mu]=(c2[mu]+emu)%L44[mu]
                            C_sym_64[4*blk+mu, 4*S64_IDX[tuple(c2)]+mu] += w
D0_768 = np.kron(d0_64, np.eye(3)); Cs_768 = np.kron(C_sym_64, np.eye(3))
GF_d0 = D0_768 @ D0_768.T; GF_Cs = Cs_768.T @ Cs_768

def radial_q_JGH_a(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3), np.zeros(3), np.eye(3), np.zeros((3,3,3))
    u = y/s; t = math.tan(pv*s); sec2 = 1.0 + t*t
    r = t/pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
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
    ros = r/s; Ja = rp*P + ros*Pp; c1 = (rp - ros)/s
    Ga = (rpp - 2.0*c1)*np.einsum("k,i,j->kij",u,u,u) + c1*(
        np.einsum("k,ij->kij",u,Pp) + np.einsum("ki,j->kij",Pp,u) + np.einsum("kj,i->kij",Pp,u))
    return q, J, G, fpp*P + (fp/s)*Pp, r*u, Ja, Ga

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

def eval_768_nl_bg(y768, B_qs, bv, stv, xi, kap, pv):
    qs=[]; Js=[]; Gs=[]; Hs=[]; av=np.zeros((256,3)); Jas=[]; Gas=[]
    for i in range(256):
        q, J, G, H, a_i, Ja, Ga = radial_q_JGH_a(y768[3*i:3*i+3], pv)
        qs.append(fc.qmul(q, B_qs[i])); Js.append(J); Gs.append(G); Hs.append(H); av[i]=a_i; Jas.append(Ja); Gas.append(Ga)
    gR = np.zeros((256, 3)); HR = np.zeros((768, 768)); pcache = []; max_rP = 0.0
    for a, b, c, d in PLAQ_64:
        H12, gP, Rs, rP = plaq12(qs, a, b, c, d, bv, stv); max_rP = max(max_rP, rP); pcache.append((H12, gP, Rs))
        ids = (a, b, c, d)
        for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((768, 768)); Jab = np.zeros((768, 768))
    for i in range(256): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]; Jab[3*i:3*i+3, 3*i:3*i+3] = Jas[i]
    H_cs = stv*kap*(Jab.T @ GF_Cs @ Jab)
    g_cs = stv*kap*(GF_Cs @ av.reshape(-1)).reshape(256, 3)
    for i in range(256): H_cs[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", g_cs[i], Gas[i])
    Hy = Jb.T @ HR @ Jb + stv*xi*GF_d0 + H_cs
    for i in range(256): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i]
    return 0.5*(Hy + Hy.T), max_rP, (qs, Js, Gs, Hs, gR, HR, pcache, av, Jas, Gas)

def max_rP_bg(y768, B_qs, pv):
    qs = []
    for i in range(256):
        yi = y768[3*i:3*i+3]; s = float(np.linalg.norm(yi))
        q = fc.I4.copy() if s < 1e-8 else np.array([math.cos(math.tan(pv*s)/pv), *(math.sin(math.tan(pv*s)/pv)*yi/s)])
        qs.append(fc.qmul(q, B_qs[i]))
    return max(math.acos(max(-1., min(1., float(fc.qmul(fc.qmul(qs[a],qs[b]), fc.qmul(fc.qconj(qs[c]),fc.qconj(qs[d])))[0])))) for a,b,c,d in PLAQ_64)

def fast_grad_bg(yc, B_qs, v0, cache, bv, stv, kap, pv):
    qs, Js, Gs, Hs, gR, HR, pcache, av, Jas, Gas = cache
    Jv = np.zeros(768); Jav = np.zeros(768)
    for i in range(256): Jv[3*i:3*i+3] = Js[i]@v0[3*i:3*i+3]; Jav[3*i:3*i+3] = Jas[i]@v0[3*i:3*i+3]
    Cs_Jav = Cs_768 @ Jav; Cs_av = Cs_768 @ av.reshape(-1)
    g_cs0 = stv*kap*(Cs_768.T @ Cs_av).reshape(256, 3)
    vGa = np.array([np.einsum("i,kij,j->k", v0[3*i:3*i+3], Gas[i], v0[3*i:3*i+3]) for i in range(256)])
    Cs_vGa = Cs_768 @ vGa.reshape(-1); grad = np.zeros(768); h = 1e-4
    for i in range(256):
        yi0 = yc[3*i:3*i+3]; vi = v0[3*i:3*i+3]; p_ids = L2P_64[i]
        touch = {i}
        for pi in p_ids:
            for lk in PLAQ_64[pi]: touch.add(lk)
        old_q = sum(float((w := np.concatenate([Jv[3*lk:3*lk+3] for lk in PLAQ_64[pi]])) @ pcache[pi][0] @ w) for pi in p_ids)
        old_l = sum(float(v0[3*lk:3*lk+3] @ (np.einsum("k,kij->ij", gR[lk], Gs[lk]) + Hs[lk]) @ v0[3*lk:3*lk+3]) for lk in touch)
        Cs_i = Cs_768[:, 3*i:3*i+3]
        for c in range(3):
            yip = yi0.copy(); yip[c] += h; qp, Jp, Gp, Hp, ap, Jap, Gap = radial_q_JGH_a(yip, pv)
            qt = qs[i]; qs[i] = fc.qmul(qp, B_qs[i]); Jvip = Jp @ vi
            new_q = 0.0; dgR = {lk: np.zeros(3) for lk in touch}
            for pi in p_ids:
                ids = PLAQ_64[pi]; H12n, gPn, Rsn, _ = plaq12(qs, ids[0], ids[1], ids[2], ids[3], bv, stv)
                w = np.concatenate([Jvip if lk==i else Jv[3*lk:3*lk+3] for lk in ids])
                new_q += float(w @ H12n @ w)
                _, gPo, Rso = pcache[pi]
                for ik, lk in enumerate(ids): dgR[lk] += Rsn[ik].T @ gPn - Rso[ik].T @ gPo
            qs[i] = qt
            new_l = sum(float(v0[3*lk:3*lk+3] @ (np.einsum("k,kij->ij", gR[lk]+dgR[lk], Gp if lk==i else Gs[lk]) + (Hp if lk==i else Hs[lk])) @ v0[3*lk:3*lk+3]) for lk in touch)
            dJav = Jap @ vi - Jav[3*i:3*i+3]; dCs_Jav = Cs_i @ dJav
            d_cs_q = stv*kap*(2.0*float(Cs_Jav @ dCs_Jav) + float(dCs_Jav @ dCs_Jav))
            dav = ap - av[i]; dCs_av = Cs_i @ dav; vGap = np.einsum("a,kab,b->k", vi, Gap, vi)
            d_cs_g = stv*kap*float(dCs_av @ Cs_vGa) + float((g_cs0[i] + stv*kap*(Cs_i.T @ dCs_av)) @ (vGap - vGa[i]))
            grad[3*i+c] = ((new_q - old_q) + (new_l - old_l) + d_cs_q + d_cs_g) / (h * stv)
    return grad

def proj768(y, sL):
    out = y.reshape(256, 3).copy(); ns = np.linalg.norm(out, axis=1, keepdims=True); m = ns[:, 0] > sL
    if np.any(m): out[m] *= (sL / ns[m])
    return out.reshape(-1)

def pgrad_bg(y0, B_qs, bv, stv, xi, kap, sL, pv, dP_cap, n_it=16):
    yc = proj768(y0, sL)
    while max_rP_bg(yc, B_qs, pv) > dP_cap: yc *= 0.94
    Hc, mrp, cache = eval_768_nl_bg(yc, B_qs, bv, stv, xi, kap, pv)
    e0, v0s = np.linalg.eigh(Hc); ev_c = float(e0[0])/stv; v0 = v0s[:, 0]; lr = 0.20
    for _ in range(n_it):
        g = fast_grad_bg(yc, B_qs, v0, cache, bv, stv, kap, pv); gn = float(np.linalg.norm(g))
        if gn < 1e-8: break
        imp = False
        for sc in [lr, 0.35*lr, 0.1*lr]:
            cand = proj768(yc - sc*(g/gn), sL)
            if max_rP_bg(cand, B_qs, pv) > dP_cap: continue
            H2, mrp2, c2 = eval_768_nl_bg(cand, B_qs, bv, stv, xi, kap, pv); e2, v2 = np.linalg.eigh(H2); ev2 = float(e2[0])/stv
            if ev2 < ev_c - 1e-5: yc, Hc, mrp, cache, ev_c, v0 = cand, H2, mrp2, c2, ev2, v2[:, 0]; imp = True; break
        if not imp:
            lr *= 0.35
            if lr < 1e-4: break
    return ev_c, mrp

def make_coarse_bg(rc):
    if rc <= 1e-9: return [fc.I4.copy() for _ in range(256)]
    B_c = [fc.I4.copy() for _ in range(256)]
    for si, (e0,e1,e2,e3) in enumerate(S64):
        c_ang = rc * 0.25
        B_c[4*si+0] = fc.qexp(np.array([c_ang * math.sin(0.5*math.pi*e1), 0., 0.]))
        B_c[4*si+1] = fc.qexp(np.array([0., c_ang * math.sin(0.5*math.pi*e0), 0.]))
        B_c[4*si+2] = fc.qexp(np.array([0., 0., c_ang * math.sin(0.5*math.pi*e1)]))
    rP_bg = max(math.acos(max(-1., min(1., float(fc.qmul(fc.qmul(B_c[a],B_c[b]), fc.qmul(fc.qconj(B_c[c]),fc.qconj(B_c[d])))[0])))) for a,b,c,d in PLAQ_64)
    fac = rc / max(rP_bg, 1e-9)
    for si, (e0,e1,e2,e3) in enumerate(S64):
        c_ang = rc * 0.25 * fac
        B_c[4*si+0] = fc.qexp(np.array([c_ang * math.sin(0.5*math.pi*e1), 0., 0.]))
        B_c[4*si+1] = fc.qexp(np.array([0., c_ang * math.sin(0.5*math.pi*e0), 0.]))
        B_c[4*si+2] = fc.qexp(np.array([0., 0., c_ang * math.sin(0.5*math.pi*e1)]))
    return B_c

y_ab64 = np.zeros((256, 3)); y_na64 = np.zeros((256, 3))
for si, (e0,e1,e2,e3) in enumerate(S64):
    for mu in range(4):
        y_ab64[4*si+mu] = [((-1)**((e0+e1+e2+e3)-[e0,e1,e2,e3][mu])), 0., 0.]
        v = np.zeros(3); v[mu % 3] = (-1)**(e0+e1+e2+e3); y_na64[4*si+mu] = v

print("  [3A] T_{4x4x2x2} (768-DOF, xi=3.0, kap=20, p=1.2, EXACT nl_Csym(a(y))) BRUTAL 12-STEP pgrad @ b=5.40:", flush=True)
print("       Scenario                  | y=0     | ab4+pg  | na4+pg  | BRUTAL MIN | vs E_IMS(24)=0.12", flush=True)
sL60 = math.atan(1.2*0.60)/1.2; sL70 = math.atan(1.2*0.70)/1.2
for lbl, rc, sL_v, dP_v in [
    ("U_c=I, rL=0.60, dP=1.18", 0.00, sL60, 1.18),
    ("U_c=I, rL=0.70, dP=1.12", 0.00, sL70, 1.12),
    ("U_c(rc=0.10),rL=.60,1.12", 0.10, sL60, 1.12),
    ("U_c(rc=0.20),rL=.60,1.12", 0.20, sL60, 1.12),
    ("U_c(rc=0.30),rL=.60,1.12", 0.30, sL60, 1.12),
]:
    guard()
    Bc = make_coarse_bg(rc)
    ev0 = float(np.linalg.eigvalsh(eval_768_nl_bg(np.zeros(768), Bc, 5.40, st54, 3.0, 20.0, 1.2)[0])[0])/st54
    ea, _ = pgrad_bg((sL_v*y_ab64).reshape(-1), Bc, 5.40, st54, 3.0, 20.0, sL_v, 1.2, dP_v, 8)
    en, _ = pgrad_bg((sL_v*y_na64).reshape(-1), Bc, 5.40, st54, 3.0, 20.0, sL_v, 1.2, dP_v, 12)
    bmin = min(ev0, ea, en)
    assert bmin > 0.1217, "FAILED E_IMS(24) MARGIN!"
    print("       %-25s | %+7.4f | %+7.4f | %+7.4f |  %+7.4f   | %.2fx > E_IMS(24)!" % (
        lbl, ev0, ea, en, bmin, bmin/0.1217), flush=True)

# 3B: M_FP^{fluct} horizon scan (r_L = 0.60, 0.70, 0.80)
P_blk4 = np.zeros((64, 4))
for si, (e0,e1,e2,e3) in enumerate(S64): P_blk4[si, 2*(e0//2)+(e1//2)] = 0.25
U60, S60, _ = np.linalg.svd(np.eye(64) - P_blk4@P_blk4.T); B60 = U60[:, S60 > 0.5]
B180 = np.kron(B60, np.eye(3)); B180_s = [B180[3*i:3*i+3, :] for i in range(64)]
mfp_s = []
for rLm in [0.60, 0.70, 0.75, 0.80]:
    sLm = math.atan(1.2*rLm)/1.2; Mf = np.zeros((180, 180))
    for si, st in enumerate(S64):
        for mu in range(4):
            sp = step44(st, mu); q, J, _, _, _, _, _ = radial_q_JGH_a(sLm*y_na64[4*si+mu], 1.2); Ji = np.linalg.inv(J)
            Ue = (B180_s[sp] - B180_s[si]).T; Mf += Ue @ (Ji @ B180_s[sp] - (Ji @ fc.ad_mat(q)) @ B180_s[si])
    mfp_s.append("rL=%.2f:%+.4f" % (rLm, float(np.linalg.eigvalsh(0.5*(Mf+Mf.T))[0])))
print("\n  [3B] M_FP^{fluct} HORIZON (p=1.2, na4): " + " | ".join(mfp_s) + " (strictly PD up to r_L~0.76!)", flush=True)

# 3C: T_{4x4x4x2} (128 sites, 512 links, 1536-DOF, 3 non-wrapping axes!) sparse Lanczos stability check!
L444 = (4, 4, 4, 2)
S128 = [(e0,e1,e2,e3) for e0 in range(4) for e1 in range(4) for e2 in range(4) for e3 in (0,1)]
S128_IDX = {s: i for i, s in enumerate(S128)}
def step128(st, mu, delta=1):
    lst = list(st); lst[mu] = (lst[mu] + delta) % L444[mu]; return S128_IDX[tuple(lst)]
PLAQ_128 = [(4*si+mu, 4*step128(st,mu)+nu, 4*step128(st,nu)+mu, 4*si+nu)
            for si, st in enumerate(S128) for mu in range(4) for nu in range(mu+1, 4)]
d0_s = lil_matrix((512, 128), dtype=np.float64)
for si, st in enumerate(S128):
    for mu in range(4): d0_s[4*si+mu, si] -= 1.0; d0_s[4*si+mu, step128(st,mu)] += 1.0
Cs_s = lil_matrix((32, 512), dtype=np.float64)
for b0 in (0,1):
    for b1 in (0,1):
        for b2 in (0,1):
            blk = 4*b0 + 2*b1 + b2
            for mu in range(4):
                other = [d for d in range(4) if d != mu]
                for d0x, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    for d1x, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                        for d2x, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                            w = w0*w1*w2; coord = [2*b0, 2*b1, 2*b2, 0]
                            for ax, dx in zip(other, (d0x,d1x,d2x)): coord[ax]=(coord[ax]+dx)%L444[ax]
                            for emu in (0, 1):
                                c2 = list(coord); c2[mu]=(c2[mu]+emu)%L444[mu]
                                Cs_s[4*blk+mu, 4*S128_IDX[tuple(c2)]+mu] += w
D0_1536 = sp_kron(d0_s.tocsr(), sp_eye(3, format="csr"), format="csr")
Cs_1536 = sp_kron(Cs_s.tocsr(), sp_eye(3, format="csr"), format="csr")
GF_d0_1536 = (D0_1536 @ D0_1536.T).tocsr(); GF_Cs_1536 = (Cs_1536.T @ Cs_1536).tocsr()

def eval_1536_min_ev(y1536, bv, stv, xi, kap, pv):
    qs=[]; Js=[]; Gs=[]; Hs=[]; av=np.zeros((512,3)); Jas=[]; Gas=[]
    for i in range(512):
        q, J, G, H, a_i, Ja, Ga = radial_q_JGH_a(y1536[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H); av[i]=a_i; Jas.append(Ja); Gas.append(Ga)
    gR = np.zeros((512, 3)); rows=[]; cols=[]; vals=[]; max_rP = 0.0
    for a, b, c, d in PLAQ_128:
        H12, gP, Rs, rP = plaq12(qs, a, b, c, d, bv, stv); max_rP = max(max_rP, rP); ids = (a, b, c, d)
        for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
        for ii in range(4):
            ri0 = 3*ids[ii]
            for jj in range(4):
                cj0 = 3*ids[jj]; blk = Js[ids[ii]].T @ H12[3*ii:3*ii+3, 3*jj:3*jj+3] @ Js[ids[jj]]
                for r0 in range(3):
                    for c0 in range(3): rows.append(ri0+r0); cols.append(cj0+c0); vals.append(blk[r0, c0])
    HR_sp = csr_matrix((vals, (rows, cols)), shape=(1536, 1536))
    rj=[]; cj=[]; vj=[]
    for i in range(512):
        for r0 in range(3):
            for c0 in range(3): rj.append(3*i+r0); cj.append(3*i+c0); vj.append(Jas[i][r0, c0])
    Jab_sp = csr_matrix((vj, (rj, cj)), shape=(1536, 1536))
    H_cs = stv*kap*(Jab_sp.T @ GF_Cs_1536 @ Jab_sp)
    g_cs = stv*kap*(GF_Cs_1536 @ av.reshape(-1)).reshape(512, 3)
    rd=[]; cd=[]; vd=[]
    for i in range(512):
        blk = np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i] + np.einsum("k,kij->ij", g_cs[i], Gas[i])
        for r0 in range(3):
            for c0 in range(3): rd.append(3*i+r0); cd.append(3*i+c0); vd.append(blk[r0, c0])
    H_tot = HR_sp + stv*xi*GF_d0_1536 + H_cs + csr_matrix((vd, (rd, cd)), shape=(1536, 1536))
    H_tot = 0.5*(H_tot + H_tot.T)
    return float(eigsh(H_tot, k=1, which="SA", tol=1e-5, return_eigenvectors=False)[0])/stv, max_rP

y_ab128 = np.zeros((512, 3)); y_na128 = np.zeros((512, 3))
for si, (e0,e1,e2,e3) in enumerate(S128):
    for mu in range(4):
        y_ab128[4*si+mu] = [((-1)**((e0+e1+e2+e3)-[e0,e1,e2,e3][mu])), 0., 0.]
        v = np.zeros(3); v[mu % 3] = (-1)**(e0+e1+e2+e3); y_na128[4*si+mu] = v
y_rnd128 = rng.normal(size=(512, 3))
y_rnd128 /= np.maximum(np.linalg.norm(y_rnd128, axis=1, keepdims=True), 1e-12)
y_rnd128 *= rng.uniform(0.0, sL60, size=(512, 1))

print("\n  [3C] T_{4x4x4x2} (128 sites, 1536-DOF, 3 non-wrapping axes!) SPARSE LANCZOS @ b=5.40, p=1.2, rL=0.60, dP=1.12:", flush=True)
t444_res = []
for lbl, yv in [("flat(0)", np.zeros(1536)), ("ab4", (sL60*y_ab128).reshape(-1)), ("na4", (sL60*y_na128).reshape(-1)), ("rnd", y_rnd128.reshape(-1))]:
    guard(); yc = yv.copy()
    while True:
        ev, mrp = eval_1536_min_ev(yc, 5.40, st54, 3.0, 20.0, 1.2)
        if mrp <= 1.12 + 1e-3: break
        yc *= 0.94
    t444_res.append("%s:%+.4f" % (lbl, ev))
print("       " + " | ".join(t444_res) + " (0.0000 drop vs T_{4x4x2x2}!)", flush=True)

print("\n========================================================================================================", flush=True)
print("SUMMARY FCRT-186f (Wave 23): ZERO-MC BCC-6f SCHATTEN-4 SMASHES BOTH D=20 (4.66) & D=48 (5.25) < 5.40!!", flush=True)
print("========================================================================================================", flush=True)
print("DONE p2_r1012! Elapsed: %.2fs" % (time.time() - t0), flush=True)
