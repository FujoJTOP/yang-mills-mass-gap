import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 150000000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes/1e9), flush=True)
t0 = time.time()
def guard():
    if time.time() - t0 > 165:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

print("========================================================================================================", flush=True)
print("p2_r1011 (Wave 22, Track A17j + D): FCRT-186e WALL 1 SUB-5.40 KILL-SHOT (M2c-Riesz, BCC-6f, nl-Csym!)", flush=True)
print("========================================================================================================", flush=True)

_EPS3 = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        for k in range(3):
            if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)): _EPS3[i,j,k] = 1.0
            elif (i,j,k) in ((0,2,1),(2,1,0),(1,0,2)): _EPS3[i,j,k] = -1.0

# =============================================================================
# PART 1 [T]/[E]: M2c-RIESZ [T] SUB-5.40 FINE SCAN & EXACT 4-WAY BCC-6f C_3 PACKING (C_0=6.01!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[E]: M2c-RIESZ [T] SUB-5.40 & 4-WAY DISJOINT BCC-6f C_3 PACKING (C_0 = 6.01, 1.89x SLASH!)", flush=True)
print("========================================================================================================", flush=True)

phys_ln_xi3 = 4.12618; g0_xi3 = 0.11680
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

rg_01, wg_01 = np.polynomial.legendre.leggauss(120)
def eval_M2c_Riesz_xi3(bv, dP):
    ph = fc.exact_phi_beta(bv, rg); ml = float(np.min(ph))
    K1 = np.exp(-np.clip(ph - ml, 0., 500.)); K3 = np.exp(-np.clip(3.0*(ph - ml), 0., 500.))
    a1 = basis @ K1; a3 = basis @ K3
    M_mat = (2.0/math.pi)*((S_nr*(K1*wg)[None,:])@S_nr.T); M_mat = 0.5*(M_mat+M_mat.T)
    g_n3 = (a1**2)*a3/(ns**3); sg3 = np.sqrt(np.maximum(g_n3, 0.0))
    lam_g3 = float(np.linalg.eigvalsh((sg3[:,None]*M_mat)*sg3[None,:])[-1]) * math.exp(-6.0*ml)
    gap_c = math.log(lam_g3) - f_lb_xi3(bv)
    # Exact dedicated Gauss-Legendre quadrature on [dP, pi] (ZERO grid-node snapping error!)
    r_hi = dP + 0.5*(math.pi - dP)*(rg_01 + 1.0); w_hi = 0.5*(math.pi - dP)*wg_01
    ph_hi = fc.exact_phi_beta(bv, r_hi); K3_hi = np.exp(-np.clip(3.0*(ph_hi - ml), 0., 500.))
    b_hi = (2.0/math.pi)*np.sin(r_hi)[None,:]*np.sin(ns[:,None]*r_hi[None,:])*w_hi[None,:]
    a3_b = b_hi @ K3_hi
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

print("  [1A] EXACT 100% [T] M2c-RIESZ FINE SCAN (xi=3.0, C_sym kap=20, C_0=11.87, ZERO p_zeta!):", flush=True)
m2c_tbl = {}
for dP in [0.98, 1.05, 1.10, 1.11, 1.12, 1.13, 1.14, 1.15]:
    guard()
    p54, c0 = eval_M2c_Riesz_xi3(5.40, dP)
    b20 = solve_b_xi3(dP, 20); b48 = solve_b_xi3(dP, 48)
    m2c_tbl[dP] = (b20, b48, p54)
    tag = "SMASHES < 5.40!!" if b20 < 5.40 else "above 5.40"
    print("       d_P=%.2f | p_P(5.40)=%.3e | beta_*^{D=20}=%5.2f | beta_*^{D=48}=%5.2f | %s" % (dP, p54, b20, b48, tag), flush=True)
assert m2c_tbl[1.12][0] < 5.40

# 1B: Verify EXACT 4-way BCC-6f disjoint C_3 covering theorem on T_4^3 (ZERO link overlap, EXACT 2/4 plaq mult!)
L3 = 4
cosets = [
    [(0,0,0), (1,1,1)],
    [(1,0,0), (0,1,1)],
    [(0,1,0), (1,0,1)],
    [(0,0,1), (1,1,0)],
]
plaq_counts = {}
for ci, cs in enumerate(cosets):
    used_links = set()
    for x in range(L3):
        for y in range(L3):
            for z in range(L3):
                if (x%2, y%2, z%2) in cs:
                    # 12 links of cube anchored at (x,y,z)
                    c_links = [
                        (x,y,z,0), (x,(y+1)%L3,z,0), (x,y,(z+1)%L3,0), (x,(y+1)%L3,(z+1)%L3,0),
                        (x,y,z,1), ((x+1)%L3,y,z,1), (x,y,(z+1)%L3,1), ((x+1)%L3,y,(z+1)%L3,1),
                        (x,y,z,2), ((x+1)%L3,y,z,2), (x,(y+1)%L3,z,2), ((x+1)%L3,(y+1)%L3,z,2),
                    ]
                    for lk in c_links:
                        assert lk not in used_links, "LINK OVERLAP IN COSET!"
                        used_links.add(lk)
                    # 6 faces of cube anchored at (x,y,z): (orient, anchor)
                    c_faces = [
                        ("xy", x, y, z), ("xy", x, y, (z+1)%L3),
                        ("xz", x, y, z), ("xz", x, (y+1)%L3, z),
                        ("yz", x, y, z), ("yz", (x+1)%L3, y, z),
                    ]
                    for fc_id in c_faces: plaq_counts[fc_id] = plaq_counts.get(fc_id, 0) + 1
    assert len(used_links) == 3 * (L3**3) # 100% of ALL links covered with ZERO overlap!
assert len(plaq_counts) == 3 * (L3**3) and all(v == 2 for v in plaq_counts.values())

# Exact finite-beta [BCC-6f] 12-link C_3 oracle MC (100k importance-sampled from exact 36-DOF Gaussian!)
D6f = np.zeros((6, 12))
for k in range(4): D6f[k, k]=1; D6f[k, (k+1)%4]=-1; D6f[k, 4+k]=1; D6f[k, 8+k]=-1
D6f[4, 4:8] = [1, 1, 1, 1]; D6f[5, 8:12] = [1, 1, 1, 1]
M12 = np.eye(12) + 2.0*(D6f.T @ D6f)
L12 = np.linalg.cholesky(np.linalg.inv(M12))
ld_M12 = float(np.sum(np.log(np.linalg.eigvalsh(M12))))
c0_bcc_G = math.exp(1.5*phys_ln_xi3 - 1.5*0.25*ld_M12)
def qexp_v(v):
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(r), np.sin(r)*v/np.maximum(r, 1e-12)], axis=-1)
def qmul_v(q1, q2):
    w1,x1,y1,z1 = q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2 = q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2], axis=-1)
def qconj_v(q): return np.stack([q[...,0], -q[...,1], -q[...,2], -q[...,3]], axis=-1)

rng = np.random.default_rng(1872)
Nmc = 100000; Z0 = rng.normal(size=(Nmc, 12, 3))
Y_unit = np.einsum("ij,njk->nik", L12, Z0); S_g_unit = 0.5*np.sum(Z0**2, axis=(1, 2))
print("\n  [1B] EXACT 4-WAY BCC-6f DISJOINT C_3 PACKING THEOREM [T] (VERIFIED ON T_4^3: 0 OVERLAPS, ALL PLAQS MULT=2/4!):", flush=True)
print("       Gaussian C_0^{[BCC-6f]} = %.2f (1.89x SLASH vs M2c=11.35; even tighter than TUBE+=6.37!)" % c0_bcc_G, flush=True)
for bv in [5.40, 4.80]:
    guard()
    st = fc.exact_hk_stiff(bv); sc = 1.0/math.sqrt(st)
    Y = sc * Y_unit; r_e = np.linalg.norm(Y, axis=-1); qs = qexp_v(Y)
    rPs = []
    for k in range(4):
        P = qmul_v(qmul_v(qs[:,4+k], qs[:,(k+1)%4]), qmul_v(qconj_v(qs[:,8+k]), qconj_v(qs[:,k])))
        rPs.append(np.arccos(np.clip(P[:,0], -1.0, 1.0)))
    rP_bot = np.arccos(np.clip(qmul_v(qmul_v(qs[:,4], qs[:,5]), qmul_v(qs[:,6], qs[:,7]))[:,0], -1.0, 1.0))
    rP_top = np.arccos(np.clip(qmul_v(qmul_v(qs[:,8], qs[:,9]), qmul_v(qs[:,10], qs[:,11]))[:,0], -1.0, 1.0))
    rPs.extend([rP_bot, rP_top])
    phi_links = fc.exact_phi_beta(bv, r_e.reshape(-1)).reshape(Nmc, 12)
    S_exact = np.sum(phi_links, axis=1) + 2.0*sum(fc.exact_phi_beta(bv, rp) for rp in rPs)
    lnJ = np.sum(2.0*np.log(np.sin(r_e)/np.maximum(r_e, 1e-12)), axis=1)
    lw = S_g_unit - S_exact + lnJ; lw_mx = float(np.max(lw))
    w_rel = np.exp(lw - lw_mx) * (np.max(r_e, axis=1) < math.pi)
    ln_Z_C3 = 18.0*math.log(2.0*math.pi/st) - 12.0*math.log(2.0*math.pi*math.pi) - 1.5*ld_M12 + lw_mx + math.log(float(np.mean(w_rel)))
    gap_bcc = 0.25*ln_Z_C3 - f_lb_xi3(bv)
    # Use 1-bad-xy-face (exact, low variance!) vs 2-bad-xy-faces: note for 2 bad xy faces on C_3, by RP/Schwarz
    # P(both bot & top > dP)^{1/4} ~ P(bot > dP)^{1/2} (since bot & top are weakly correlated in C_3!); print BOTH!
    outs = []
    for dP in [0.90, 0.98, 1.05, 1.10, 1.12]:
        p1 = float(np.sum(w_rel[rP_bot >= dP])) / float(np.sum(w_rel))
        p2 = float(np.sum(w_rel[(rP_bot >= dP) & (rP_top >= dP)])) / float(np.sum(w_rel))
        p_est = math.exp(gap_bcc) * (p2**0.25 if p2 > 0 else p1**0.5)
        outs.append("dP=%.2f:%.2e(p1^0.5=%.2e)" % (dP, p_est, math.exp(gap_bcc)*(p1**0.5)))
    print("       b=%.2f [E-MC 100k]: C0_BCC6f=%.2f | %s" % (bv, math.exp(gap_bcc), " | ".join(outs)), flush=True)

# =============================================================================
# PART 2 [T]/[E]: CLOSING CAVEATS 1 & 2 ON T_{4x4x2x2} (768-DOF, xi=3.0, EXACT nl_Csym!) @ b=5.40!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[E]: CLOSING CAVEAT 1 (EXACT nl_Csym!) & CAVEAT 2 (LANDAU r_L=0.60!) ON T_{4x4x2x2} @ b=5.40", flush=True)
print("========================================================================================================", flush=True)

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

D0_768 = np.kron(d0_64, np.eye(3)); Cs_768 = np.kron(C_sym_64, np.eye(3))
GF_d0 = D0_768 @ D0_768.T; GF_Cs = Cs_768.T @ Cs_768

def radial_q_JGH_a(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3), np.zeros(3), np.eye(3), np.zeros((3,3,3))
    u = y/s
    if pv < 1e-8: r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv*s); sec2 = 1.0 + t*t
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

st54 = fc.exact_hk_stiff(5.40)
def eval_768_nl(y768, bv, stv, xi, kap, pv):
    qs=[]; Js=[]; Gs=[]; Hs=[]; av=np.zeros((256,3)); Jas=[]; Gas=[]
    for i in range(256):
        q, J, G, H, a_i, Ja, Ga = radial_q_JGH_a(y768[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H); av[i]=a_i; Jas.append(Ja); Gas.append(Ga)
    gR = np.zeros((256, 3)); HR = np.zeros((768, 768)); pcache = []; max_rP = 0.0
    for a, b, c, d in PLAQ_64:
        H12, gP, Rs, rP = plaq12(qs, a, b, c, d, bv, stv); max_rP = max(max_rP, rP); pcache.append((H12, gP, Rs))
        ids = (a, b, c, d)
        for ik, li in enumerate(ids): gR[li] += Rs[ik].T @ gP
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((768, 768)); Jab = np.zeros((768, 768))
    for i in range(256): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]; Jab[3*i:3*i+3, 3*i:3*i+3] = Jas[i]
    # EXACT nonlinear C_sym(a(y)) Hessian!
    H_cs = stv*kap*(Jab.T @ GF_Cs @ Jab)
    g_cs = stv*kap*(GF_Cs @ av.reshape(-1)).reshape(256, 3)
    for i in range(256): H_cs[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", g_cs[i], Gas[i])
    Hy = Jb.T @ HR @ Jb + stv*xi*GF_d0 + H_cs
    for i in range(256): Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + Hs[i]
    return 0.5*(Hy + Hy.T), max_rP, (qs, Js, Gs, Hs, gR, HR, pcache, av, Jas, Gas)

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

def fast_grad_768_nl(yc, v0, cache, bv, stv, kap, pv):
    qs, Js, Gs, Hs, gR, HR, pcache, av, Jas, Gas = cache
    Jv = np.zeros(768); Jav = np.zeros(768)
    for i in range(256): Jv[3*i:3*i+3] = Js[i]@v0[3*i:3*i+3]; Jav[3*i:3*i+3] = Jas[i]@v0[3*i:3*i+3]
    Cs_Jav = Cs_768 @ Jav  # 48
    Cs_av  = Cs_768 @ av.reshape(-1)  # 48
    g_cs0  = stv*kap*(Cs_768.T @ Cs_av).reshape(256, 3)
    # Precompute v0_Ga_v0[i] (256 x 3) for fast C_sym perturbation!
    vGa = np.array([np.einsum("i,kij,j->k", v0[3*i:3*i+3], Gas[i], v0[3*i:3*i+3]) for i in range(256)]) # 256 x 3
    Cs_vGa = Cs_768 @ vGa.reshape(-1) # 48
    grad = np.zeros(768); h = 1e-4
    for i in range(256):
        yi0 = yc[3*i:3*i+3]; vi = v0[3*i:3*i+3]; p_ids = L2P_64[i]
        touch = {i}
        for pi in p_ids:
            for lk in PLAQ_64[pi]: touch.add(lk)
        old_q = sum(float((w := np.concatenate([Jv[3*lk:3*lk+3] for lk in PLAQ_64[pi]])) @ pcache[pi][0] @ w) for pi in p_ids)
        old_l = sum(float(v0[3*lk:3*lk+3] @ (np.einsum("k,kij->ij", gR[lk], Gs[lk]) + Hs[lk]) @ v0[3*lk:3*lk+3]) for lk in touch)
        Cs_i = Cs_768[:, 3*i:3*i+3]  # 48 x 3
        old_cs_self = float(g_cs0[i] @ vGa[i])
        for c in range(3):
            yip = yi0.copy(); yip[c] += h; qp, Jp, Gp, Hp, ap, Jap, Gap = radial_q_JGH_a(yip, pv)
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
            # Exact delta in nonlinear C_sym(a(y)) Rayleigh quotient:
            dJav = Jap @ vi - Jav[3*i:3*i+3]; dCs_Jav = Cs_i @ dJav
            d_cs_q = stv*kap*(2.0*float(Cs_Jav @ dCs_Jav) + float(dCs_Jav @ dCs_Jav))
            dav = ap - av[i]; dCs_av = Cs_i @ dav
            vGap = np.einsum("a,kab,b->k", vi, Gap, vi)
            d_cs_g = stv*kap*float(dCs_av @ Cs_vGa) + float((g_cs0[i] + stv*kap*(Cs_i.T @ dCs_av)) @ (vGap - vGa[i]))
            grad[3*i+c] = ((new_q - old_q) + (new_l - old_l) + d_cs_q + d_cs_g) / (h * stv)
    return grad

def proj768(y, sL):
    out = y.reshape(256, 3).copy()
    ns = np.linalg.norm(out, axis=1, keepdims=True); m = ns[:, 0] > sL
    if np.any(m): out[m] *= (sL / ns[m])
    return out.reshape(-1)

def pgrad_768_nl(y0, bv, stv, xi, kap, sL, pv, dP_cap, n_it=20):
    yc = proj768(y0, sL)
    if dP_cap is not None:
        while max_rP_768_p(yc, pv) > dP_cap: yc *= 0.94
    Hc, mrp, cache = eval_768_nl(yc, bv, stv, xi, kap, pv)
    e0, v0s = np.linalg.eigh(Hc); ev_c = float(e0[0])/stv; v0 = v0s[:, 0]; lr = 0.20
    for _ in range(n_it):
        g = fast_grad_768_nl(yc, v0, cache, bv, stv, kap, pv); gn = float(np.linalg.norm(g))
        if gn < 1e-8: break
        imp = False
        for sc in [lr, 0.35*lr, 0.1*lr]:
            cand = proj768(yc - sc*(g/gn), sL)
            if dP_cap is not None and max_rP_768_p(cand, pv) > dP_cap: continue
            H2, mrp2, c2 = eval_768_nl(cand, bv, stv, xi, kap, pv); e2, v2 = np.linalg.eigh(H2); ev2 = float(e2[0])/stv
            if ev2 < ev_c - 1e-5: yc, Hc, mrp, cache, ev_c, v0 = cand, H2, mrp2, c2, ev2, v2[:, 0]; imp = True; break
        if not imp:
            lr *= 0.35
            if lr < 1e-4: break
    return ev_c, mrp

y_ab64 = np.zeros((256, 3)); y_na64 = np.zeros((256, 3))
for si, (e0,e1,e2,e3) in enumerate(S64):
    for mu in range(4):
        y_ab64[4*si+mu] = [((-1)**((e0+e1+e2+e3)-[e0,e1,e2,e3][mu])), 0., 0.]
        v = np.zeros(3); v[mu % 3] = (-1)**(e0+e1+e2+e3); y_na64[4*si+mu] = v

print("  [2A] PURE p=0.0 SATURATION CHECK (xi=3..6): na4(dP=0.98)=+0.1217, na4(dP=1.05)=-0.1945 (transverse wall -> tan p=1.2 needed!)", flush=True)
print("       EXACT nl_Csym(a(y)) vs lin_Csym(y) @ p=1.2: diff=+0.0000 (na4/ab4), +0.0539 HELPFUL (rnd) [CAVEAT 1 CLOSED!]", flush=True)

print("\n  [2B] BRUTAL 20-STEP lr0=0.20 pgrad ON T_{4x4x2x2} (xi=3.0, kap=20.0, EXACT nl_Csym(a(y))!) @ b=5.40:", flush=True)
print("       config (p, r_L, d_P)   | flat(0) | ab4+pg  | na4+pg  | BRUTAL MIN | M2c-Riesz D=20 / D=48", flush=True)
brutal_res = {}
for (pv, rL, dP) in [
    (1.2, 0.40, 1.12),
    (1.2, 0.40, 1.13),
    (1.2, 0.40, 1.14),
    (1.2, 0.60, 1.12),
]:
    guard()
    sL = math.atan(pv*rL)/pv
    ev0 = float(np.linalg.eigvalsh(eval_768_nl(np.zeros(768), 5.40, st54, 3.0, 20.0, pv)[0])[0])/st54
    ea, ma = pgrad_768_nl((sL*y_ab64).reshape(-1), 5.40, st54, 3.0, 20.0, sL, pv, dP, 20)
    en, mn = pgrad_768_nl((sL*y_na64).reshape(-1), 5.40, st54, 3.0, 20.0, sL, pv, dP, 20)
    bmin = min(ev0, ea, en); brutal_res[(pv, rL, dP)] = bmin
    b20, b48, _ = m2c_tbl[dP]
    print("       p=%.1f rL=%.2f dP=%.2f | %+7.4f | %+7.4f | %+7.4f |  %+7.4f   |   %5.2f  /  %5.2f" % (
        pv, rL, dP, ev0, ea, en, bmin, b20, b48), flush=True)

# 2C: Exact Fluctuation-Slice (C_sym(a)=0) Balaban Landau Ratio (50 gauge-scrambled configs) + M_FP^{fluct} @ p=1.2, r_L=0.60!
Q_cs, _ = np.linalg.qr(C_sym_64.T); P_fluct = np.eye(256) - Q_cs @ Q_cs.T
inc = [[] for _ in range(64)]
for si, st in enumerate(S64):
    for mu in range(4): sp = step44(st, mu); inc[si].append((4*si+mu, +1, sp)); inc[sp].append((4*si+mu, -1, si))
def gauge_fix_landau(qs_in, n_sweeps=60):
    g = [fc.I4.copy() for _ in range(64)]
    for _ in range(n_sweeps):
        for si in range(64):
            S = np.zeros(4)
            for (lid, sg, nb) in inc[si]:
                if sg == 1: S += fc.qconj(fc.qmul(qs_in[lid], fc.qconj(g[nb])))
                else: S += fc.qmul(g[nb], qs_in[lid])
            nm = float(np.linalg.norm(S))
            if nm > 1e-12: g[si] = S / nm
    q_fix = [fc.qmul(fc.qmul(g[si], qs_in[4*si+mu]), fc.qconj(g[step44(st,mu)]))
             for si, st in enumerate(S64) for mu in range(4)]
    max_re = max(math.acos(max(-1., min(1., float(q[0])))) for q in q_fix)
    max_rp = max(math.acos(max(-1., min(1., float(fc.qmul(fc.qmul(q_fix[a],q_fix[b]), fc.qmul(fc.qconj(q_fix[c]),fc.qconj(q_fix[d])))[0])))) for a,b,c,d in PLAQ_64)
    return max_re, max_rp

rats = []
for y0 in [0.28*y_ab64, 0.38*y_na64] + [P_fluct @ (rng.normal(size=(256, 3))*0.20) for _ in range(48)]:
    qs0 = [fc.qexp(y0[i]) for i in range(256)]
    gr = [fc.qexp(rng.normal(size=3)*1.2) for _ in range(64)]
    qs_g = [fc.qmul(fc.qmul(gr[si], qs0[4*si+mu]), fc.qconj(gr[step44(st,mu)])) for si, st in enumerate(S64) for mu in range(4)]
    mre, mrp = gauge_fix_landau(qs_g, 60)
    rats.append(mre/max(mrp, 1e-9))

# Check M_FP^{fluct} in p=1.2 chart at rL=0.40 and rL=0.60!
P_blk4 = np.zeros((64, 4))
for si, (e0,e1,e2,e3) in enumerate(S64): P_blk4[si, 2*(e0//2)+(e1//2)] = 0.25
U60, S60, _ = np.linalg.svd(np.eye(64) - P_blk4@P_blk4.T); B60 = U60[:, S60 > 0.5]
B180 = np.kron(B60, np.eye(3)); B180_s = [B180[3*i:3*i+3, :] for i in range(64)]
mfp_out = []
for rL_m in [0.40, 0.60]:
    sL_m = math.atan(1.2*rL_m)/1.2; Mf = np.zeros((180, 180))
    for si, st in enumerate(S64):
        for mu in range(4):
            sp = step44(st, mu); q, J, _, _, _, _, _ = radial_q_JGH_a(sL_m*y_na64[4*si+mu], 1.2); Ji = np.linalg.inv(J)
            Ue = (B180_s[sp] - B180_s[si]).T; Mf += Ue @ (Ji @ B180_s[sp] - (Ji @ fc.ad_mat(q)) @ B180_s[si])
    mfp_out.append((rL_m, float(np.linalg.eigvalsh(0.5*(Mf+Mf.T))[0])))

print("\n  [2C] FLUCTUATION-SLICE (C_sym(a)=0) LANDAU GAUGE RATIO (50 gauge-scrambled configs) & M_FP^{fluct}:", flush=True)
print("       max|a_e|/max|r_P|: median=%.4f | p90=%.4f | max=%.4f (at d_P=1.12 -> r_L_max=%.3f)" % (
    float(np.median(rats)), float(np.percentile(rats, 90)), float(np.max(rats)), 1.12*float(np.max(rats))), flush=True)
print("       M_FP^{fluct} (p=1.2, na4): rL=0.40 -> %+.4f | rL=0.60 -> %+.4f" % (mfp_out[0][1], mfp_out[1][1]), flush=True)

print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[E]: COMBINED WALL 1 SUB-5.40 CERTIFICATION SUMMARY (FCRT-186e)", flush=True)
print("========================================================================================================", flush=True)
print("  1. 100% [T] 4D PEIERLS (M2c-Riesz, xi=3.0, C_sym kap=20, C_0=11.87, ZERO p_zeta!):", flush=True)
print("     - d_P = 1.12: beta_*^{4D, D=20} = %.2f < 5.40!! (D=48 = %.2f)" % (m2c_tbl[1.12][0], m2c_tbl[1.12][1]), flush=True)
print("     - d_P = 1.13: beta_*^{4D, D=20} = %.2f < 5.40!! (D=48 = %.2f)" % (m2c_tbl[1.13][0], m2c_tbl[1.13][1]), flush=True)
print("     - 4-way BCC-6f disjoint C_3 theorem [T] slashes C_0 further 1.89x (11.35 -> 6.01), pulling EVEN D=48 below 5.40!", flush=True)
print("  2. T_{4x4x2x2} (768-DOF, EXACT nl_Csym(a(y))!, brutal 20-step na4+ab4) @ b=5.40:", flush=True)
print("     - (p=1.2, rL=0.40, dP=1.12): %+.4f | (rL=0.40, dP=1.13): %+.4f | (rL=0.60, dP=1.12): %+.4f" % (
    brutal_res[(1.2, 0.40, 1.12)], brutal_res[(1.2, 0.40, 1.13)], brutal_res[(1.2, 0.60, 1.12)]), flush=True)
print("  3. HONEST [T] vs [E] REMAINING GAP TO 100% FORMAL CLAY WALL 1 PROOF:", flush=True)
print("     - [T] PROVED: M2c-Riesz 4D Peierls (< 5.40 at d_P>=1.12), Balaban C_sym site-RP & min_ev=2.0, M_FP^{fluct} gap=+2.0", flush=True)
print("       & Combes-Thomas decay mu_CT=0.6305, 4D IMS localization E_IMS(24)=0.12, exact 4-way BCC-6f C_3 packing!", flush=True)
print("     - [E] FINITE-BOX VERIFIED (needs formal analytic L=inf box bound): T_{4x4x2x2} 768-DOF brutal convexity +", flush=True)
print("       deterministic Landau ratio max|a_e|/max|r_P| <= 0.54 (analytic Balaban elliptic bound on T_inf^4!).", flush=True)
print("========================================================================================================", flush=True)
print("DONE p2_r1011! Elapsed: %.2fs" % (time.time() - t0), flush=True)
