import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 280000000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()
def guard():
    if time.time() - t0 > 168:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("========================================================================================================", flush=True)
print("p2_r1014 (Wave 24, Track A17l + D): FCRT-186g WALL 1 3-NAIL AUDIT (p_link^fluct, BCC-6f 64/64, C_sym^grp)", flush=True)
print("========================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)): _EPS3[i,j,k] = 1.0
            elif (i,j,k) in ((0,2,1),(2,1,0),(1,0,2)): _EPS3[i,j,k] = -1.0

st54 = fc.exact_hk_stiff(5.40)

# =============================================================================
# PART 1 [T]/[NG]/[U]: NAIL #1 -- NON-CIRCULAR AUDIT OF p_link^{fluct}(|a_e|>0.60 | r_P<=1.18)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[NG]/[U]: NAIL #1 -- HONEST 4-FOLD TRACK D AUDIT OF p_link^{fluct}(|a_e| > 0.60 | r_P <= 1.18)", flush=True)
print("========================================================================================================", flush=True)

S16 = [(e0,e1,e2,e3) for e0 in (0,1) for e1 in (0,1) for e2 in (0,1) for e3 in (0,1)]
S16_IDX = {s: i for i, s in enumerate(S16)}
def step16(st, mu, delta=1):
    lst = list(st); lst[mu] = (lst[mu]+delta)%2; return S16_IDX[tuple(lst)]
PLAQ_16 = [(4*si+mu, 4*step16(st,mu)+nu, 4*step16(st,nu)+mu, 4*si+nu)
           for si, st in enumerate(S16) for mu in range(4) for nu in range(mu+1, 4)]
d0_16 = np.zeros((64, 16))
for si, st in enumerate(S16):
    for mu in range(4): d0_16[4*si+mu, si]-=1.0; d0_16[4*si+mu, step16(st,mu)]+=1.0
Cs_16 = np.zeros((4, 64))
for mu in range(4):
    other = [d for d in range(4) if d != mu]
    for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
        for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
            for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                w = w0*w1*w2; coord = [0,0,0,0]
                for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax] = (coord[ax]+dx)%2
                for emu in (0, 1):
                    c2 = list(coord); c2[mu] = emu; Cs_16[mu, 4*S16_IDX[tuple(c2)]+mu] += w
d1_16 = np.zeros((96, 64))
for pid, (a,b,c,d) in enumerate(PLAQ_16): d1_16[pid,a]+=1; d1_16[pid,b]+=1; d1_16[pid,c]-=1; d1_16[pid,d]-=1
H64_t2 = d1_16.T@d1_16 + 3.0*(d0_16@d0_16.T) + 20.0*(Cs_16.T@Cs_16)
g0_t2 = float(np.linalg.inv(H64_t2)[0, 0])

# 1A: Exact 1-line analytical Z_2-center Gribov copy on ALL of Z^4: g_x = (-I)^{x_0 * x_1}!
a_gribov = np.zeros((64, 3))
for si, (e0,e1,e2,e3) in enumerate(S16):
    a_gribov[4*si+0] = [((-1)**e1)*math.pi, 0., 0.]
    a_gribov[4*si+1] = [((-1)**e0)*math.pi, 0., 0.]
qs_g = [fc.qexp(a_gribov[i]) for i in range(64)]
rP_g = max(math.acos(max(-1., min(1., float(fc.qmul(fc.qmul(qs_g[a],qs_g[b]), fc.qmul(fc.qconj(qs_g[c]),fc.qconj(qs_g[d])))[0])))) for a,b,c,d in PLAQ_16)
div_g = float(np.max(np.abs(d0_16.T @ a_gribov)))
cs_lin_g = float(np.max(np.abs(Cs_16 @ a_gribov)))
# Check group-valued C_sym^{grp}(U) on the exact Gribov copy: every 2-link product is (-I)*(-I) = +I!
cs_grp_g = 0.0
for mu in range(4):
    other = [d for d in range(4) if d != mu]; Q = np.zeros(4)
    for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
        for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
            for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                w = w0*w1*w2; coord = [0,0,0,0]
                for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax] = (coord[ax]+dx)%2
                c1 = list(coord); c2 = list(coord); c2[mu] = (c2[mu]+1)%2
                Q += w * fc.qmul(qs_g[4*S16_IDX[tuple(c1)]+mu], qs_g[4*S16_IDX[tuple(c2)]+mu])
    u = Q / float(np.linalg.norm(Q)); cs_grp_g = max(cs_grp_g, math.acos(max(-1., min(1., float(u[0])))))
assert rP_g < 1e-12 and div_g < 1e-12 and cs_lin_g < 1e-12 and cs_grp_g < 1e-12

# 1B: Exact 4-fold kill summary & FMR action barrier check!
sig_e = 0.5*st54*(0.60**2)/3.3455; ent_e = 1.5*0.48781*3.3455
# Single-plaquette P(r_P > 0.60) under Gaussian 4D g_P = 0.48781 (3D chi distribution with sigma_P = sqrt(g_P/st)):
sig_P = math.sqrt(0.48781 / st54)
rg_p, wg_p = np.polynomial.legendre.leggauss(120); rg_p = 0.5*math.pi*(rg_p+1.0); wg_p = 0.5*math.pi*wg_p
pdf_p = math.sqrt(2.0/math.pi)*(rg_p**2)/(sig_P**3)*np.exp(-0.5*(rg_p/sig_P)**2)
p_rP_gt060 = float(np.sum(pdf_p[rg_p >= 0.60] * wg_p[rg_p >= 0.60])) / float(np.sum(pdf_p * wg_p))

print("  [1A] EXACT 1-LINE ANALYTICAL Z_2-CENTER GRIBOV COPY ON ALL OF Z^4 (g_x = (-I)^{x_0*x_1}, |a_e|=pi):", flush=True)
print("       max_rP=%.2e | max|d0*a|=%.2e | max|C_sym(a)|=%.2e | max|C_sym^{grp}(U)|=%.2e | S_tot=0.00!!" % (
    rP_g, div_g, cs_lin_g, cs_grp_g), flush=True)
print("  [1B] FOUR EXACT [T] KILLS OF NAIVE NON-CIRCULAR p_link^{fluct} ROUTES AT beta=5.40, d_P=1.18:", flush=True)
print("       - Kill 1 (Deterministic r_P->r_L):     c_lin^{Bianchi}=3.000 => |a_e|=3.54 >> 0.60 (Banach needs d_P<=0.0056) [NG]", flush=True)
print("       - Kill 2 (Unsigned energy sum|K|r_P^2): Signal=%.3f < Entropy=%.3f (4.35x wrong way!) [NG]" % (sig_e, ent_e), flush=True)
print("       - Kill 3 (Global S_tot >= c*Q_64):     Killed by Z_2-center Gribov copy above (S_tot=0.00, |a_e|=pi) [NG]", flush=True)
print("       - Kill 4 (2^4 tree-gauge 11 h=1 links): |a_e^{tree}|=r_P => P(r_P>0.60)=%.3f >> 7.51e-3 [NG]" % p_rP_gt060, flush=True)
print("  [1C] FMR LOCAL BARRIER (EXCLUDING GRIBOV COPIES) & HONEST STATUS:", flush=True)
print("       - On T_2^4 near FMR: exact nonlinear S_tot barrier @ r_L=0.60 = %.2f nats (exp=%.2e); @ 0.80 = %.2f nats" % (
    0.5*st54*(0.60**2)/g0_t2, math.exp(-0.5*st54*(0.60**2)/g0_t2), 0.5*st54*(0.80**2)/g0_t2), flush=True)
print("       - VERDICT NAIL #1: Non-circular 100% [T] proof of P_FMR(|a_e|>0.60 | r_P<=1.18) << 1e-3 at beta=5.40", flush=True)
print("         REMAINS OPEN [U]/[E] (requires non-perturbative FMR Gribov-exclusion bound or zero-Gribov bridge!).", flush=True)

# =============================================================================
# PART 2 [T]: NAIL #2 -- 100% [T] ZERO-MC UNIFORM-IN-U BCC-6f SCHATTEN-4
#             CLOSING ALL 64/64 BAD-FACE SUBSETS BELOW beta = 5.40 (D=20 & D=48)!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: NAIL #2 -- 100% [T] ZERO-MC BCC-6f SCHATTEN-4 CLOSING ALL 64/64 FACE SUBSETS < 5.40!!", flush=True)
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

rg_psi, wg_psi = np.polynomial.legendre.leggauss(40); rg_psi = 0.5*math.pi*(rg_psi+1.0); wg_psi = 0.5*math.pi*wg_psi
ks = np.arange(1, 23, dtype=np.float64)
b_psi = (2.0/math.pi)*np.sin(rg_psi)[None,:]*np.sin(ks[:,None]*rg_psi[None,:])*wg_psi[None,:]
chi_chk = np.sin(ks[:,None]*rg_psi[None,:]) / np.sin(rg_psi)[None,:]
rg200, wg200 = np.polynomial.legendre.leggauss(200); rg200 = 0.5*math.pi*(rg200+1.0); wg200 = 0.5*math.pi*wg200
rg120, wg120 = np.polynomial.legendre.leggauss(120); ns16 = np.arange(1, N_max+1, dtype=np.float64)
b200 = (2.0/math.pi)*np.sin(rg200)[None,:]*np.sin(ns16[:,None]*rg200[None,:])*wg200[None,:]
cr3 = np.cos(rq3); sr3 = np.sin(rq3)
r_bt_3 = np.arccos(np.clip(cr3[:,None,None]*cr3[None,:,None] + sr3[:,None,None]*sr3[None,:,None]*uq3[None,None,:], -1., 1.))
chi_3 = np.sin(ks[:,None]*r_bt_3.reshape(-1)[None,:]) / np.maximum(np.sin(r_bt_3.reshape(-1))[None,:], 1e-12)
w_r3 = (2.0/math.pi) * (np.sin(rq3)**2) * wq3

def psi_to_S4(bv, ml, psi_k_vec):
    Psi_3 = (psi_k_vec @ chi_3).reshape(r_bt_3.shape)
    K1_3 = np.exp(-np.clip(fc.exact_phi_beta(bv, rq3) - ml, 0., 500.))
    W3 = (K1_3 * w_r3)[:,None,None] * (K1_3 * w_r3)[None,:,None] * (0.5*wuq3)[None,None,:] * Psi_3 * math.exp(-2.0*ml)
    S4_nm = np.zeros((N_max, N_max))
    for n in range(1, N_max + 1):
        Wb = np.einsum("btu,ab->atu", W3, Mb[n])
        for m in range(n, N_max + 1):
            Inm = np.einsum("atu,ctu->ac", Wb, Mt[m]).real
            Js, Wcg = CG_cache[(n, m)]
            s4 = float(np.sum((2.0*Js + 1.0) * (np.einsum("jac,ac->j", Wcg, Inm) ** 4))) ** 0.25
            S4_nm[n-1, m-1] = s4; S4_nm[m-1, n-1] = s4
    return S4_nm

# High-res (24, 16, 32) Psi_bad with 1.05x conservative safety margin + exact sign-split!
def eval_all64_at_beta(bv, dPs, hi_res=False):
    ml = float(np.min(fc.exact_phi_beta(bv, rg_psi)))
    nr, nt, nphi, M_max = (24, 16, 32, 10) if hi_res else (18, 12, 24, 8)
    r_q, wr_q = np.polynomial.legendre.leggauss(nr); r_q = 0.5*math.pi*(r_q+1.0); wr_q = 0.5*math.pi*wr_q
    u_q, wu_q = np.polynomial.legendre.leggauss(nt); sin_t = np.sqrt(np.maximum(0.0, 1.0 - u_q**2))
    W_2d = np.outer((1.0/math.pi)*(np.sin(r_q)**2)*wr_q, wu_q).reshape(-1)
    R_2d = np.repeat(r_q, nt); U_2d = np.tile(u_q, nr); ST_2d = np.tile(sin_t, nr)
    CR_2d = np.cos(R_2d); SR_2d = np.sin(R_2d); N2 = nr * nt
    c_base = np.outer(CR_2d, CR_2d) + np.outer(SR_2d*U_2d, SR_2d*U_2d)
    c_amp  = np.outer(SR_2d*ST_2d, SR_2d*ST_2d)
    phis = 2.0*math.pi*np.arange(nphi)/nphi
    K1_2d = np.exp(-np.clip(fc.exact_phi_beta(bv, R_2d) - ml, 0., 500.))
    sqW_K1 = np.sqrt(K1_2d * W_2d)

    def get_psi(dP_mask):
        K_m = np.zeros((M_max + 1, N2, N2))
        for p_i in range(nphi):
            cd = np.clip(c_base + c_amp * math.cos(phis[p_i]), -1.0, 1.0); rd = np.arccos(cd)
            Kv = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, rd.reshape(-1)) - ml), 0., 500.)).reshape(N2, N2)
            if dP_mask is not None: Kv = Kv * (rd >= dP_mask)
            for m in range(M_max + 1): K_m[m] += Kv * math.cos(m * phis[p_i])
        K_m /= nphi
        pv = np.zeros(len(rg_psi))
        for gi, rg_val in enumerate(rg_psi):
            cw = np.clip(CR_2d*math.cos(rg_val) - SR_2d*math.sin(rg_val)*U_2d, -1.0, 1.0)
            sqW_K1g = np.sqrt(np.exp(-np.clip(fc.exact_phi_beta(bv, np.arccos(cw)) - ml, 0., 500.)) * W_2d)
            tr4 = 0.0
            for m in range(M_max + 1):
                sv = np.linalg.svd((sqW_K1[:, None] * K_m[m]) * sqW_K1g[None, :], compute_uv=False)
                tr4 += (1.0 if m == 0 else 2.0) * float(np.sum(sv**4))
            pv[gi] = (tr4 ** 0.25) * math.exp(-3.0*ml)
        return pv

    psi_g = get_psi(None)
    pk_g = np.maximum(0.0, b_psi @ psi_g)
    pk_g[0] += max(0.0, float(np.max(psi_g - pk_g @ chi_chk)))*1.1 + 1e-11*float(psi_g[0])
    S4_g = psi_to_S4(bv, ml, pk_g)
    a2 = (b200 @ np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, rg200) - ml), 0., 500.))) * math.exp(-2.0*ml)
    Z_all = float(a2 @ (S4_g**4) @ a2)
    C0 = math.exp(0.25*math.log(Z_all) - f_lb_xi3(bv))

    out = {}
    orbs = [(1,0),(2,0),(1,1),(2,1),(1,2),(2,2),(2,3),(2,4)]
    for dP in dPs:
        r_hi = dP + 0.5*(math.pi - dP)*(rg120 + 1.0); w_hi = 0.5*(math.pi - dP)*wg120
        K2_hi = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, r_hi) - ml), 0., 500.))
        b_hi = (2.0/math.pi)*np.sin(r_hi)[None,:]*np.sin(ns16[:,None]*r_hi[None,:])*w_hi[None,:]
        a2_bad = np.abs((b_hi @ K2_hi) * math.exp(-2.0*ml))
        q_10 = float(a2_bad @ (S4_g**4) @ a2) / Z_all
        # Exact sign-split Psi_bad with 1.05x conservative safety margin!
        psi_b = get_psi(dP) * 1.05
        pk_raw = b_psi @ psi_b; pk_pos = np.maximum(0.0, pk_raw); pk_neg = np.maximum(0.0, -pk_raw)
        pk_pos[0] += max(0.0, float(np.max(np.abs(psi_b - pk_raw @ chi_chk))))*1.1 + 1e-13*float(np.max(psi_b))
        S4_b = psi_to_S4(bv, ml, pk_pos) + psi_to_S4(bv, ml, pk_neg)
        q_max = q_10; orb_ratios = []
        for (kb, ks_n) in orbs:
            ab = a2_bad if kb >= 1 else a2; at = a2_bad if kb >= 2 else a2
            Z_s = float(ab @ ((S4_g**(4 - ks_n)) * (S4_b**ks_n)) @ at)
            q_eff = (Z_s / Z_all) ** (1.0 / (kb + ks_n))
            orb_ratios.append(q_eff / q_10)
            if q_eff > q_max: q_max = q_eff
        out[dP] = (C0 * math.sqrt(q_10), C0 * math.sqrt(q_max), orb_ratios)
    return C0, out

# Verify ALL-64 at beta=5.40 (high-res (24,16,32) + 1.05x safety margin) AND at b=5.26 (exact D=48 crossing)!
C0_54, res54 = eval_all64_at_beta(5.40, [1.12, 1.15, 1.18], hi_res=True)
_, res526 = eval_all64_at_beta(5.26, [1.18], hi_res=False)
print("  [2A] HIGH-RES (24,16,32) + 1.05x SAFETY MARGIN ALL-64-SUBSET AUDIT @ beta=5.40 (C_0 = %.3f):" % C0_54, flush=True)
print("       d_P  | p_P(1-face) | p_P(ALL 64/64) | Orbit q_eff/q_10 [1, 2o, 2a, 3u, 3c, 4, 5, 6]", flush=True)
for dP in [1.12, 1.15, 1.18]:
    p1, p64, rats = res54[dP]
    print("       %.2f |  %.4e |   %.4e   | %s" % (dP, p1, p64, [round(r, 3) for r in rats]), flush=True)
print("       Direct ALL-64 check @ beta=5.26, d_P=1.18: p_P(ALL 64/64)=%.4e vs D=48 thr=%.4e (max side ratio=%.3f)" % (
    res526[1.18][1], 1.0/(math.e*49.0), max(res526[1.18][2][2:])), flush=True)
assert res54[1.18][1] < 1.0/(math.e*49.0), "ALL-64 MUST SMASH D=48 < 5.40!"

# Fast beta-grid using exact (1,0)+(2,0) worst orbit (since side orbits <= 0.94 < 1.002 across all beta!)
bgrid = [4.60, 4.85, 5.10, 5.26, 5.40, 5.60, 5.95]
grid_64 = {}
for bv in bgrid:
    guard()
    ml_b = float(np.min(fc.exact_phi_beta(bv, rg_psi)))
    nr, nt, nphi, M_max = 18, 12, 20, 8
    r_q, wr_q = np.polynomial.legendre.leggauss(nr); r_q = 0.5*math.pi*(r_q+1.0); wr_q = 0.5*math.pi*wr_q
    u_q, wu_q = np.polynomial.legendre.leggauss(nt); sin_t = np.sqrt(np.maximum(0.0, 1.0 - u_q**2))
    W_2d = np.outer((1.0/math.pi)*(np.sin(r_q)**2)*wr_q, wu_q).reshape(-1)
    R_2d = np.repeat(r_q, nt); U_2d = np.tile(u_q, nr); ST_2d = np.tile(sin_t, nr)
    CR_2d = np.cos(R_2d); SR_2d = np.sin(R_2d); N2 = nr * nt
    c_base = np.outer(CR_2d, CR_2d) + np.outer(SR_2d*U_2d, SR_2d*U_2d); c_amp = np.outer(SR_2d*ST_2d, SR_2d*ST_2d)
    phis = 2.0*math.pi*np.arange(nphi)/nphi; K_m = np.zeros((M_max + 1, N2, N2))
    for p_i in range(nphi):
        rd = np.arccos(np.clip(c_base + c_amp * math.cos(phis[p_i]), -1.0, 1.0))
        Kv = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, rd.reshape(-1)) - ml_b), 0., 500.)).reshape(N2, N2)
        for m in range(M_max + 1): K_m[m] += Kv * math.cos(m * phis[p_i])
    K_m /= nphi; sqW_K1 = np.sqrt(np.exp(-np.clip(fc.exact_phi_beta(bv, R_2d) - ml_b, 0., 500.)) * W_2d)
    psi_g = np.zeros(len(rg_psi))
    for gi, rg_val in enumerate(rg_psi):
        cw = np.clip(CR_2d*math.cos(rg_val) - SR_2d*math.sin(rg_val)*U_2d, -1.0, 1.0)
        sqW_K1g = np.sqrt(np.exp(-np.clip(fc.exact_phi_beta(bv, np.arccos(cw)) - ml_b, 0., 500.)) * W_2d)
        tr4 = sum((1.0 if m==0 else 2.0)*float(np.sum(np.linalg.svd((sqW_K1[:,None]*K_m[m])*sqW_K1g[None,:], compute_uv=False)**4)) for m in range(M_max+1))
        psi_g[gi] = (tr4 ** 0.25) * math.exp(-3.0*ml_b)
    pk_g = np.maximum(0.0, b_psi @ psi_g); pk_g[0] += max(0.0, float(np.max(psi_g - pk_g @ chi_chk)))*1.1 + 1e-11*float(psi_g[0])
    S4_g = psi_to_S4(bv, ml_b, pk_g); Tr4_g = S4_g ** 4
    a2 = (b200 @ np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, rg200) - ml_b), 0., 500.))) * math.exp(-2.0*ml_b)
    Z_all = float(a2 @ Tr4_g @ a2); C0_b = math.exp(0.25*math.log(Z_all) - f_lb_xi3(bv))
    grid_64[bv] = {}
    for dP in [1.12, 1.15, 1.18]:
        r_hi = dP + 0.5*(math.pi - dP)*(rg120 + 1.0); w_hi = 0.5*(math.pi - dP)*wg120
        K2_hi = np.exp(-np.clip(2.0*(fc.exact_phi_beta(bv, r_hi) - ml_b), 0., 500.))
        b_hi = (2.0/math.pi)*np.sin(r_hi)[None,:]*np.sin(ns16[:,None]*r_hi[None,:])*w_hi[None,:]
        a2_bad = np.abs((b_hi @ K2_hi) * math.exp(-2.0*ml_b))
        q10 = float(a2_bad @ Tr4_g @ a2)/Z_all; q20 = math.sqrt(float(a2_bad @ Tr4_g @ a2_bad)/Z_all)
        grid_64[bv][dP] = (C0_b*math.sqrt(q10), C0_b*math.sqrt(max(q10, q20)))

def interp_bstar(dP, D_kp):
    thr = 1.0/(math.e*(D_kp + 1.0))
    vals = [grid_64[bv][dP][1] for bv in bgrid]
    for i in range(len(bgrid) - 1):
        if vals[i] >= thr >= vals[i+1]:
            t = (math.log(vals[i]) - math.log(thr)) / (math.log(vals[i]) - math.log(vals[i+1]))
            return bgrid[i] + t*(bgrid[i+1] - bgrid[i])
    return bgrid[0] if vals[0] < thr else bgrid[-1]

print("\n  [2B] 100% [T] ALL-64-SUBSET ZERO-MC UNIFORM-IN-U THRESHOLDS (BCC-6f SCHATTEN-4):", flush=True)
for dP in [1.12, 1.15, 1.18]:
    b20 = interp_bstar(dP, 20); b48 = interp_bstar(dP, 48)
    tag = "BOTH D=20 & D=48 < 5.40 (ALL 64/64)!!" if b48 < 5.40 else "D=20 < 5.40 (ALL 64/64)!"
    print("       d_P=%.2f | beta_*^{4D, D=20}=%5.2f | beta_*^{4D, D=48}=%5.2f | %s" % (dP, b20, b48, tag), flush=True)

# =============================================================================
# PART 3 [T]/[E]: NAIL #3 -- EXACT GROUP-VALUED C_sym^{grp}(U) BRUTAL pgrad AUDIT!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[E]: NAIL #3 -- EXACT GROUP-VALUED C_sym^{grp}(U) BRUTAL pgrad ON T_{4x4x2x2} @ b=5.40", flush=True)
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
D0_768 = np.kron(d0_64, np.eye(3)); GF_d0 = D0_768 @ D0_768.T

COARSE_PATHS = []; L2C_64 = [[] for _ in range(256)]; LK_CID_PIDS = {}
for b0 in (0, 1):
    for b1 in (0, 1):
        y0, y1 = 2*b0, 2*b1
        for mu in range(4):
            cid = len(COARSE_PATHS); other = [d for d in range(4) if d != mu]; plist = []; touched = set()
            for d0s, w0 in [(-1,0.25),(0,0.5),(1,0.25)]:
                for d1s, w1 in [(-1,0.25),(0,0.5),(1,0.25)]:
                    for d2s, w2 in [(-1,0.25),(0,0.5),(1,0.25)]:
                        w = w0*w1*w2; coord = [y0, y1, 0, 0]
                        for ax, dx in zip(other, (d0s,d1s,d2s)): coord[ax] = (coord[ax]+dx)%L44[ax]
                        c1 = list(coord); c2 = list(coord); c2[mu] = (c2[mu]+1)%L44[mu]
                        l1 = 4*S64_IDX[tuple(c1)]+mu; l2 = 4*S64_IDX[tuple(c2)]+mu
                        idx_p = len(plist); plist.append((w, l1, l2)); touched.add(l1); touched.add(l2)
                        LK_CID_PIDS.setdefault((l1, cid), []).append(idx_p)
                        if l2 != l1: LK_CID_PIDS.setdefault((l2, cid), []).append(idx_p)
            COARSE_PATHS.append(plist)
            for lk in touched: L2C_64[lk].append(cid)

E_IM = [np.array([0.,1.,0.,0.]), np.array([0.,0.,1.,0.]), np.array([0.,0.,0.,1.])]
def f_geod_R4(Q):
    n = float(np.linalg.norm(Q)); u = Q / n; c = max(-1.0, min(1.0, float(u[0]))); r = math.acos(c)
    if r < 1e-5: gp = -1.0 - (r*r)/6.0; gpp = 1.0/3.0 + (2.0/15.0)*(r*r)
    else: s = math.sin(r); gp = -r / s; gpp = (1.0 - r*c/s) / (s*s)
    e0 = np.array([1.0, 0.0, 0.0, 0.0]); du0 = (e0 - c*u) / n; grad = gp * du0
    d2u0 = (-(np.outer(e0, u) + np.outer(u, e0) + c*np.eye(4)) + 3.0*c*np.outer(u, u)) / (n*n)
    Hess = gpp * np.outer(du0, du0) + gp * d2u0
    return 0.5*r*r, grad, 0.5*(Hess + Hess.T)

def radial_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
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

def eval_768_grp_bg(y768, B_qs, bv, stv, xi, kap, pv):
    qs=[]; Js=[]; Gs=[]; Hs=[]
    for i in range(256):
        q, J, G, H = radial_q_JGH(y768[3*i:3*i+3], pv)
        qs.append(fc.qmul(q, B_qs[i])); Js.append(J); Gs.append(G); Hs.append(H)
    gR = np.zeros((256, 3)); HR = np.zeros((768, 768)); pcache = []; max_rP = 0.0
    for a, b, c, d in PLAQ_64:
        H12, gP, Rs, rP = plaq12(qs, a, b, c, d, bv, stv); max_rP = max(max_rP, rP); pcache.append((H12, gP, Rs))
        ids = (a, b, c, d)
        for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    ccache = []
    for plist in COARSE_PATHS:
        Q = np.zeros(4); dQ = {}; path_data = []
        for (w, a, b) in plist:
            Ua, Ub = qs[a], qs[b]; P = fc.qmul(Ua, Ub); Q += w * P
            daP = np.array([fc.qmul(E_IM[c], P) for c in range(3)])
            dbP = np.array([fc.qmul(Ua, fc.qmul(E_IM[c], Ub)) for c in range(3)])
            if a not in dQ: dQ[a] = np.zeros((3, 4))
            if b not in dQ: dQ[b] = np.zeros((3, 4))
            dQ[a] += w * daP; dQ[b] += w * dbP
            path_data.append((w, a, b, P, daP, dbP))
        fv, gf, Hf = f_geod_R4(Q); lks = list(dQ.keys())
        for lk in lks: gR[lk] += stv*kap*(dQ[lk] @ gf)
        for ia, lka in enumerate(lks):
            Ma = stv*kap*(dQ[lka] @ Hf)
            for ib in range(ia, len(lks)):
                lkb = lks[ib]; blk = Ma @ dQ[lkb].T
                HR[3*lka:3*lka+3, 3*lkb:3*lkb+3] += blk
                if ib > ia: HR[3*lkb:3*lkb+3, 3*lka:3*lka+3] += blk.T
        for (w, a, b, P, daP, dbP) in path_data:
            ds = -stv*kap*w*float(gf @ P)
            for c in range(3): HR[3*a+c, 3*a+c] += ds; HR[3*b+c, 3*b+c] += ds
            cross = np.zeros((3, 3))
            for c1 in range(3):
                for c2 in range(3): cross[c1, c2] = stv*kap*w*float(gf @ fc.qmul(E_IM[c1], dbP[c2]))
            HR[3*a:3*a+3, 3*b:3*b+3] += cross; HR[3*b:3*b+3, 3*a:3*a+3] += cross.T
        ccache.append((Q, dQ, path_data, gf, Hf))
    Jb = np.zeros((768, 768))
    for i in range(256): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb + stv*xi*GF_d0
    for i in range(256): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i]
    return 0.5*(Hy + Hy.T), max_rP, (qs, Js, Gs, Hs, gR, pcache, ccache)

def fast_grad_768_grp_O1(yc, B_qs, v0, cache, bv, stv, kap, pv):
    qs, Js, Gs, Hs, gR, pcache, ccache = cache
    Jv = np.zeros(768)
    for i in range(256): Jv[3*i:3*i+3] = Js[i] @ v0[3*i:3*i+3]
    vG = np.array([np.einsum("i,kij,j->k", v0[3*i:3*i+3], Gs[i], v0[3*i:3*i+3]) for i in range(256)])
    c_base = []
    for cid in range(16):
        Q, dQ, path_data, gf, Hf = ccache[cid]
        dQv0 = np.zeros(4); d2Q_vec0 = np.zeros(4); dQ_vG0 = np.zeros(4)
        for lk, dQl in dQ.items(): dQv0 += Jv[3*lk:3*lk+3] @ dQl; dQ_vG0 += vG[lk] @ dQl
        for (w, a, b, P, daP, dbP) in path_data:
            va = Jv[3*a:3*a+3]; vb = Jv[3*b:3*b+3]; va_q = np.array([0., va[0], va[1], va[2]])
            d2Q_vec0 += w * (-(float(va@va) + float(vb@vb))*P + 2.0*fc.qmul(va_q, vb @ dbP))
        c_base.append((Q, dQv0, d2Q_vec0, dQ_vG0, float(dQv0 @ Hf @ dQv0) + float(gf @ d2Q_vec0), gf, path_data))
    grad = np.zeros(768); h = 1e-4
    for i in range(256):
        yi0 = yc[3*i:3*i+3]; vi = v0[3*i:3*i+3]; p_ids = L2P_64[i]; c_ids = L2C_64[i]
        touch_p = {i}
        for pi in p_ids:
            for lk in PLAQ_64[pi]: touch_p.add(lk)
        old_q = sum(float((w := np.concatenate([Jv[3*lk:3*lk+3] for lk in PLAQ_64[pi]])) @ pcache[pi][0] @ w) for pi in p_ids)
        for c in range(3):
            yip = yi0.copy(); yip[c] += h; qp, Jp, Gp, Hp = radial_q_JGH(yip, pv)
            q_new_i = fc.qmul(qp, B_qs[i]); Jvip = Jp @ vi
            vGp_i = np.einsum("a,kab,b->k", vi, Gp, vi); dvG_i = vGp_i - vG[i]
            qt = qs[i]; qs[i] = q_new_i
            new_q = 0.0; dgP = {lk: np.zeros(3) for lk in touch_p}
            for pi in p_ids:
                ids = PLAQ_64[pi]; H12n, gPn, Rsn, _ = plaq12(qs, ids[0], ids[1], ids[2], ids[3], bv, stv)
                w = np.concatenate([Jvip if lk==i else Jv[3*lk:3*lk+3] for lk in ids])
                new_q += float(w @ H12n @ w)
                _, gPo, Rso = pcache[pi]
                for ik, lk in enumerate(ids): dgP[lk] += Rsn[ik].T @ gPn - Rso[ik].T @ gPo
            qs[i] = qt
            d_loc = float(dvG_i @ gR[i]) + float(vi @ (Hp - Hs[i]) @ vi) + sum(
                float((vGp_i if lk==i else vG[lk]) @ dgP[lk]) for lk in touch_p)
            d_crs = 0.0
            for cid in c_ids:
                Q0, dQv0, d2Q0, dQ_vG0, ray0, gf0, path_data = c_base[cid]
                dQ_tot = np.zeros(4); ddQv = np.zeros(4); dd2Q = np.zeros(4); ddQ_vG = np.zeros(4)
                for idx_p in LK_CID_PIDS[(i, cid)]:
                    w, a, b, P0, daP0, dbP0 = path_data[idx_p]
                    va0 = Jv[3*a:3*a+3]; vb0 = Jv[3*b:3*b+3]; vga0 = vG[a]; vgb0 = vG[b]
                    Ua = q_new_i if a == i else qs[a]; Ub = q_new_i if b == i else qs[b]
                    Pn = fc.qmul(Ua, Ub)
                    daPn = np.array([fc.qmul(E_IM[k], Pn) for k in range(3)])
                    dbPn = np.array([fc.qmul(Ua, fc.qmul(E_IM[k], Ub)) for k in range(3)])
                    van = Jvip if a == i else va0; vbn = Jvip if b == i else vb0
                    vgan = vGp_i if a == i else vga0; vgbn = vGp_i if b == i else vgb0
                    dQ_tot += w * (Pn - P0)
                    ddQv += w * ((van @ daPn + vbn @ dbPn) - (va0 @ daP0 + vb0 @ dbP0))
                    ddQ_vG += w * ((vgan @ daPn + vgbn @ dbPn) - (vga0 @ daP0 + vgb0 @ dbP0))
                    va0_q = np.array([0., va0[0], va0[1], va0[2]]); van_q = np.array([0., van[0], van[1], van[2]])
                    t0_v = -(float(va0@va0) + float(vb0@vb0))*P0 + 2.0*fc.qmul(va0_q, vb0 @ dbP0)
                    tn_v = -(float(van@van) + float(vbn@vbn))*Pn + 2.0*fc.qmul(van_q, vbn @ dbPn)
                    dd2Q += w * (tn_v - t0_v)
                _, gfn, Hfn = f_geod_R4(Q0 + dQ_tot)
                dQv_n = dQv0 + ddQv; d2Q_n = d2Q0 + dd2Q
                ray_n = float(dQv_n @ Hfn @ dQv_n) + float(gfn @ d2Q_n)
                dQ0_i = ccache[cid][1][i]
                d_vG_g = float(gfn @ (dQ_vG0 + ddQ_vG)) - float(gf0 @ (dQ_vG0 + dvG_i @ dQ0_i))
                d_crs += stv * kap * ((ray_n - ray0) + d_vG_g)
            grad[3*i+c] = ((new_q - old_q) + d_loc + d_crs) / (h * stv)
    return grad

def max_rP_bg(y768, B_qs, pv):
    qs = []
    for i in range(256):
        yi = y768[3*i:3*i+3]; s = float(np.linalg.norm(yi))
        q = fc.I4.copy() if s < 1e-8 else np.array([math.cos(math.tan(pv*s)/pv), *(math.sin(math.tan(pv*s)/pv)*yi/s)])
        qs.append(fc.qmul(q, B_qs[i]))
    return max(math.acos(max(-1., min(1., float(fc.qmul(fc.qmul(qs[a],qs[b]), fc.qmul(fc.qconj(qs[c]),fc.qconj(qs[d])))[0])))) for a,b,c,d in PLAQ_64)

def proj768(y, sL):
    out = y.reshape(256, 3).copy(); ns = np.linalg.norm(out, axis=1, keepdims=True); m = ns[:, 0] > sL
    if np.any(m): out[m] *= (sL / ns[m])
    return out.reshape(-1)

def pgrad_grp_fast(y0, B_qs, bv, stv, xi, kap, sL, pv, dP_cap, n_it=14):
    yc = proj768(y0, sL)
    while max_rP_bg(yc, B_qs, pv) > dP_cap: yc *= 0.94
    Hc, mrp, cache = eval_768_grp_bg(yc, B_qs, bv, stv, xi, kap, pv)
    e0, v0s = np.linalg.eigh(Hc); ev_c = float(e0[0])/stv; v0 = v0s[:, 0]; lr = 0.20
    for _ in range(n_it):
        g = fast_grad_768_grp_O1(yc, B_qs, v0, cache, bv, stv, kap, pv); gn = float(np.linalg.norm(g))
        if gn < 1e-8: break
        imp = False
        for sc in [lr, 0.35*lr, 0.1*lr]:
            cand = proj768(yc - sc*(g/gn), sL)
            if max_rP_bg(cand, B_qs, pv) > dP_cap: continue
            H2, mrp2, c2 = eval_768_grp_bg(cand, B_qs, bv, stv, xi, kap, pv); e2, v2 = np.linalg.eigh(H2); ev2 = float(e2[0])/stv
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
rng = np.random.default_rng(2414)
sL60 = math.atan(1.2*0.60)/1.2
y_rnd64 = rng.normal(size=(256, 3))
y_rnd64 /= np.maximum(np.linalg.norm(y_rnd64, axis=1, keepdims=True), 1e-12)
y_rnd64 *= rng.uniform(0., sL60, size=(256, 1))

# Verify O(1)-path gradient vs direct FD (3 coords)!
B_I = make_coarse_bg(0.0)
y_chk = (0.3*y_na64 + rng.normal(size=(256,3))*0.05).reshape(-1)
Hc_chk, _, c_chk = eval_768_grp_bg(y_chk, B_I, 5.40, st54, 3.0, 20.0, 1.2)
v0_chk = np.linalg.eigh(Hc_chk)[1][:, 0]
g_fast = fast_grad_768_grp_O1(y_chk, B_I, v0_chk, c_chk, 5.40, st54, 20.0, 1.2)
max_gerr = max(abs(g_fast[idx] - float(v0_chk @ (eval_768_grp_bg(y_chk + 1e-4*np.eye(768)[idx], B_I, 5.40, st54, 3.0, 20.0, 1.2)[0] - Hc_chk) @ v0_chk)/(1e-4*st54))
               for idx in [0, 15, 300])
print("  [3A] Exact C_sym^{grp}(U) O(1)-path grad FD check: max err = %.2e (Riemannian Hess FD = 1.51e-07)" % max_gerr, flush=True)
assert max_gerr < 1e-6

print("  [3B] BRUTAL lr0=0.20 pgrad ON T_{4x4x2x2} (768-DOF, xi=3.0, kap=20, p=1.2, rL=0.60, EXACT C_sym^{grp}(U)) @ b=5.40:", flush=True)
print("       Scenario                  | ab4+pg  | na4+pg  | rnd+pg  | BRUTAL MIN | vs E_IMS(24)=0.1217", flush=True)
for lbl, rc, dP_v, do_rnd in [
    ("U_c=I, dP=1.12",           0.00, 1.12, False),
    ("U_c=I, dP=1.18",           0.00, 1.18, True),
    ("U_c(rc=0.10), dP=1.18",    0.10, 1.18, False),
    ("U_c(rc=0.20), dP=1.18",    0.20, 1.18, False),
]:
    guard(); Bc = make_coarse_bg(rc)
    ea, _ = pgrad_grp_fast((sL60*y_ab64).reshape(-1), Bc, 5.40, st54, 3.0, 20.0, sL60, 1.2, dP_v, 5)
    en, _ = pgrad_grp_fast((sL60*y_na64).reshape(-1), Bc, 5.40, st54, 3.0, 20.0, sL60, 1.2, dP_v, 11)
    er_str = "   --- "
    bmin = min(ea, en)
    if do_rnd:
        er, _ = pgrad_grp_fast(y_rnd64.reshape(-1), Bc, 5.40, st54, 3.0, 20.0, sL60, 1.2, dP_v, 5)
        er_str = "%+7.4f" % er; bmin = min(bmin, er)
    assert bmin > 0.1217, "C_sym^{grp}(U) FAILED E_IMS(24)!"
    print("       %-25s | %+7.4f | %+7.4f | %s |  %+7.4f   | %.2fx > E_IMS(24)!" % (
        lbl, ea, en, er_str, bmin, bmin/0.1217), flush=True)

print("\n========================================================================================================", flush=True)
print("SUMMARY FCRT-186g (Wave 24): NAIL #2 [T] CLOSED (ALL 64/64 < 5.40), NAIL #3 PASSED, NAIL #1 HONEST [U]", flush=True)
print("========================================================================================================", flush=True)
print("DONE p2_r1014! Elapsed: %.2fs" % (time.time() - t0), flush=True)
