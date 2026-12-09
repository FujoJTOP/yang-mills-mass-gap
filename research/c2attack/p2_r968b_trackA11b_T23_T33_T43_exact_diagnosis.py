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
    if time.time() - t0 > 90.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r968b (Track A11b + Track D): EXACT DIAGNOSIS OF T_2^3 (+0.27 @ r=0.40) vs T_3^3 vs T_4^3 vs C_3!!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96802)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
    u = y / s
    if pv < 1e-9:
        r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv * s); sec2 = 1.0 + t * t
        r = t / pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
    sr = math.sin(r); cr = math.cos(r)
    q = np.array([cr, sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64)
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = (sr*cr)/s; c0 = -(sr*sr)/s
    J = a0*P + b0*Pp + c0*ux
    ap = rpp; bp = ((cr*cr - sr*sr)*rp*s - sr*cr)/(s*s); cp = -(2.0*sr*cr*rp*s - sr*sr)/(s*s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p*np.einsum("k,j,i->kji", u, u, u)
          + (d1/s)*(np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp*np.einsum("kj,i->kji", np.eye(3), u)
          + cp*np.einsum("kj,i->kji", ux, u)
          + (c0/s)*np.einsum("kmj,mi->kji", _EPS3, Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*(cr/sr)*rp - rpp/rp
    fpp = -2.0/(s*s) + 2.0*(rp*rp)/(sr*sr) - 2.0*(cr/sr)*rpp - (rppp*rp - rpp*rpp)/(rp*rp)
    return q, J, G, fpp*P + (fp/s)*Pp

def eval_block_hess(y_flat, n_links, plaqs, link_w, plaq_w, pv, bv, stv):
    qs = []; Js = []; Gs = []; Hs = []
    for i in range(n_links):
        q, J, G, H = radial_chart_q_JGH(y_flat[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    dim = 3*n_links; gR = np.zeros((n_links, 3)); HR = np.zeros((dim, dim))
    for i in range(n_links):
        lw = link_w[i]
        if lw == 0.0: continue
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += lw * dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += lw * fc.s3_radial_hess(q, dp, d2p)
    for pidx, (a, b, c, d) in enumerate(plaqs):
        pw = plaq_w[pidx]
        if pw == 0.0: continue
        Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bv, rP)
            gP = pw * dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, li in enumerate([a, b, c, d]): gR[li] += Rs[idx_k].T @ gP
        H12 = pw * fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, bv, stiff=stv); ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((dim, dim))
    for i in range(n_links): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(n_links):
        if link_w[i] != 0.0:
            Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + (0.5 * link_w[i]) * Hs[i]
    return 0.5*(Hy + Hy.T)

def build_torus(L):
    def lid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
                plaqs.append((lid(x,y,z,1), lid(x+1,y,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
    return 3*(L**3), plaqs

# 1. Check EXACT C_3 worst-case eigenvector AND embed it on T_2^3 and T_3^3 and T_4^3!!
cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
cube_coords = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),(0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),(0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]

bv = 25.0; stv = fc.exact_hk_stiff(bv); pv = 2.20
print("  [1] Testing EXACT C_3 worst config (y_c3b: all6) on C_3 vs T_2^3 vs T_3^3 vs T_4^3 (p=2.20, beta=25):", flush=True)
for r_link in [0.265, 0.30, 0.35, 0.40]:
    s_link = math.atan(pv * r_link) / pv
    # First check C_3(all6) and inspect its worst eigenvector!
    y_c3 = np.zeros((12, 3))
    sgns_c3 = [1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]
    for i, sg in enumerate(sgns_c3): y_c3[i] = [sg * s_link, 0., 0.]
    H_c3 = eval_block_hess(y_c3.reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv)
    ev_c3, vec_c3 = np.linalg.eigh(H_c3)
    # Wait: ALSO check C_3 with p2_r962's EXACT cube_plaqs!
    # Check why C_3(all6) was negative at r=0.265 while p2_r962 passed at r=0.265!!
    # WAIT A SECOND!! CHECK THE SIGN OF C_3's 6 FACES in y_c3!
    face_curls = [sgns_c3[a]+sgns_c3[b]-sgns_c3[c]-sgns_c3[d] for a,b,c,d in cube_plaqs]
    # Now build the EXACT SAME pattern on T_2^3 (periodic!) and T_4^3 (periodic!):
    # On T_L^3 (L even), u_0=(-1)^(y+z), u_1=-(-1)^(x+z), u_2=(-1)^(x+y)!
    # Check it matches cube_coords at (x,y,z) in {0,1}^3:
    for idx, (x,y,z,mu) in enumerate(cube_coords):
        val = ((-1)**(y+z)) if mu==0 else (-((-1)**(x+z)) if mu==1 else ((-1)**(x+y)))
        assert val == sgns_c3[idx], f"mismatch at {idx}"

    # Check T_2^3, T_4^3 on periodic y_ab AND check T_3^3 on single-cube embedded y_c3!
    evs = {}
    for L in [2, 3, 4]:
        nL, pl = build_torus(L)
        def lid(x,y,z,mu): return (((x%L)*L + (y%L))*L + (z%L))*3 + mu
        if L in (2, 4):
            y_t = np.zeros((nL, 3))
            for x in range(L):
                for y in range(L):
                    for z in range(L):
                        y_t[lid(x,y,z,0)] = [((-1)**(y+z))*s_link, 0., 0.]
                        y_t[lid(x,y,z,1)] = [-((-1)**(x+z))*s_link, 0., 0.]
                        y_t[lid(x,y,z,2)] = [((-1)**(x+y))*s_link, 0., 0.]
        else:
            # L = 3: embed the single cube y_c3 at (0,0,0), rest zero
            y_t = np.zeros((nL, 3))
            for idx, (x,y,z,mu) in enumerate(cube_coords):
                y_t[lid(x,y,z,mu)] = y_c3[idx]
        Ht = eval_block_hess(y_t.reshape(-1), nL, pl, 2.0*np.ones(nL), np.ones(len(pl)), pv, bv, stv)
        evs[L] = float(np.linalg.eigvalsh(Ht)[0]) / stv
    print("      r=%.3f (curls=%s): C_3=%+.4f | T2(per)=%+.4f | T3(1cube)=%+.4f | T4(per)=%+.4f" % (
        r_link, face_curls, ev_c3[0]/stv, evs[2], evs[3], evs[4]), flush=True)

# WAIT A SECOND!! CHECK WHY C_3(all6) HAD ev_c3 = -0.0344 AT r=0.265 IN p2_r965c,
# WHEREAS p2_r962 REPORTED C_3(atan, d2=0.265, p=2.20) PASSED WITH +0.0085!!
print("\n  [2] CRITICAL AUDIT: Comparing p2_r965b/c vs p2_r962 fast_C3_atan at r=0.265, p=2.20, beta=28.76!", flush=True)
bv_a = 28.76; stv_a = fc.exact_hk_stiff(bv_a); r_a = 0.265; s_a = math.atan(2.20 * r_a) / 2.20
y_c3 = np.zeros((12, 3))
for i, sg in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y_c3[i] = [sg * s_a, 0., 0.]
H_half_jac = eval_block_hess(y_c3.reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), 2.20, bv_a, stv_a)
# Also compute with jac_w = 1.0 (like p2_r962!) vs jac_w = 0.5 (exact even-cube)!
# Wait: check p2_r962 line 250-260! In p2_r962, did fast_C3_atan use 0.5*Hs or 1.0*Hs?!
qs=[]; Js=[]; Gs=[]; Hs=[]
for i in range(12): q,J,G,H = radial_chart_q_JGH(y_c3[i], 2.20); qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
H_full_jac = H_half_jac.copy()
for i in range(12): H_full_jac[3*i:3*i+3, 3*i:3*i+3] += 0.5 * Hs[i]
print("      At beta=28.76, r=0.265, p=2.20, y_c3(all6):", flush=True)
print("        with 0.5*Hs (exact even-cube): min_ev/st = %+.5f" % (np.linalg.eigvalsh(H_half_jac)[0]/stv_a), flush=True)
print("        with 1.0*Hs:                   min_ev/st = %+.5f" % (np.linalg.eigvalsh(H_full_jac)[0]/stv_a), flush=True)
print("      WAIT: Inspect worst eigenvector of H_half_jac on y_c3(all6)!", flush=True)
evals, evecs = np.linalg.eigh(H_half_jac)
v0 = evecs[:, 0].reshape(12, 3)
print("        eig0/st = %+.5f, link norms of v0:" % (evals[0]/stv_a), np.round(np.linalg.norm(v0, axis=1), 3), flush=True)
print("        eig0 component breakdown (x,y,z norms):", np.round(np.linalg.norm(v0, axis=0), 3), flush=True)

# 3. ALSO CHECK T_4^3 (192 LINKS = 576 DOF!) ON THE WORST-CASE NON-ABELIAN SEEDS AT r = 0.30, 0.35, 0.40!!
print("\n  [3] CHECKING T_4^3 (192 links = 576 DOF, ZERO wrap-around!) ON ADVERSARIAL SEEDS (p=2.20 & 2.50, beta=25):", flush=True)
nL4, pl4 = build_torus(4)
def lid4(x,y,z,mu): return (((x%4)*4 + (y%4))*4 + (z%4))*3 + mu
for pv_t in [2.20, 2.50]:
    for r_link in [0.265, 0.30, 0.35, 0.40]:
        guard()
        s_link = math.atan(pv_t * r_link) / pv_t
        # Seed A: 3d_alt periodic on T_4^3
        yA = np.zeros((nL4, 3))
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    yA[lid4(x,y,z,0)] = [((-1)**(y+z))*s_link, 0., 0.]
                    yA[lid4(x,y,z,1)] = [-((-1)**(x+z))*s_link, 0., 0.]
                    yA[lid4(x,y,z,2)] = [((-1)**(x+y))*s_link, 0., 0.]
        evA = float(np.linalg.eigvalsh(eval_block_hess(yA.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv_t, 25.0, stv))[0])/stv
        # Seed B: C_3 worst y_c3 tiled on EVEN cubes only, ODD links zero (Wait: every link is on an even cube!)
        # Seed B: 2D xy-alt on ALL z-layers + z-links = 0
        yB = np.zeros((nL4, 3))
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    yB[lid4(x,y,z,0)] = [((-1)**y)*s_link, 0., 0.]
                    yB[lid4(x,y,z,1)] = [-((-1)**x)*s_link, 0., 0.]
        evB = float(np.linalg.eigvalsh(eval_block_hess(yB.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv_t, 25.0, stv))[0])/stv
        # Seed C: 4 plaquettes around edge (0,0,0,0) ALL at maximal flux r_P = 4*r_link!
        yC = np.zeros((nL4, 3))
        e0 = lid4(0,0,0,0)
        yC[e0] = [s_link, 0., 0.]
        for a, b, c, d in pl4:
            if e0 in (a, b, c, d):
                sg = 1.0 if e0 in (a, b) else -1.0
                for idx, sl in [(a,1.),(b,1.),(c,-1.),(d,-1.)]:
                    if idx != e0: yC[idx] = [sg*sl*s_link, 0., 0.]
        evC = float(np.linalg.eigvalsh(eval_block_hess(yC.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv_t, 25.0, stv))[0])/stv
        # Seed D: yC scaled 0.90 + transverse noise
        yD = 0.90 * yC.copy()
        evD = float(np.linalg.eigvalsh(eval_block_hess(yD.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv_t, 25.0, stv))[0])/stv
        print("      T_4^3 p=%.2f, r=%.3f: 3d_alt=%+.4f | 2d_xy=%+.4f | 4plaq_star=%+.4f | star090=%+.4f" % (
            pv_t, r_link, evA, evB, evC, evD), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
