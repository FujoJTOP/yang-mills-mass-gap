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
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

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
                plaqs.append((lid(x,y,z,1), lid(x,y+1,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
    return 3*(L**3), plaqs

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
cube_coords = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),(0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),(0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]

# PART 1: EXACT y_same TILING CHECK ON T_4^3 vs C_3!
print("========================================================================================================", flush=True)
print("PART 1 [T/D]: EXACT EVEN-CUBE IDENTITY sum_{C even} H_C === H_{T_4^3} & y_same TILING AUDIT!", flush=True)
print("========================================================================================================", flush=True)
bv = 25.0; stv = fc.exact_hk_stiff(bv); pv = 2.20; r = 0.40; s = math.atan(pv*r)/pv
nL4, pl4 = build_torus(4)
def lid4(x,y,z,mu): return (((x%4)*4+(y%4))*4+(z%4))*3+mu
y_same = np.zeros((nL4, 3)); filled = np.zeros(nL4, dtype=int)
sgns = [1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]
for x0 in range(4):
    for y0 in range(4):
        for z0 in range(4):
            if (x0+y0+z0)%2 != 0: continue
            for idx, (dx,dy,dz,mu) in enumerate(cube_coords):
                li = lid4(x0+dx, y0+dy, z0+dz, mu)
                v = np.array([sgns[idx]*s, 0., 0.])
                if filled[li]:
                    assert np.allclose(y_same[li], v), f"conflict at {(x0,y0,z0)} idx={idx}"
                y_same[li] = v; filled[li] += 1
assert np.all(filled == 2)
Ht = eval_block_hess(y_same.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv, bv, stv)
Hsum = np.zeros_like(Ht)
for x0 in range(4):
    for y0 in range(4):
        for z0 in range(4):
            if (x0+y0+z0)%2 != 0: continue
            ids = [lid4(x0+dx, y0+dy, z0+dz, mu) for dx,dy,dz,mu in cube_coords]
            yc = y_same[ids].reshape(-1)
            Hc = eval_block_hess(yc, 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv)
            for a in range(12):
                for b in range(12): Hsum[3*ids[a]:3*ids[a]+3, 3*ids[b]:3*ids[b]+3] += Hc[3*a:3*a+3, 3*b:3*b+3]
print("  [1A] Exact sum_{C even} H_C === H_{T_4^3} max abs error = %.3e" % float(np.max(np.abs(Hsum - Ht))), flush=True)
for r2 in [0.265, 0.30, 0.35, 0.40]:
    s2 = math.atan(pv*r2)/pv
    ys2 = y_same * (s2/s)
    Ht2 = eval_block_hess(ys2.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv, bv, stv)
    Hc2 = eval_block_hess(ys2[[lid4(dx,dy,dz,mu) for dx,dy,dz,mu in cube_coords]].reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv)
    print("  r=%.3f (p=2.20, b=25): C_3 = %+.4f | T_4^3(y_same) = %+.4f" % (
        r2, float(np.linalg.eigvalsh(Hc2)[0])/stv, float(np.linalg.eigvalsh(Ht2)[0])/stv), flush=True)

# ALSO test y_same WITH DIFFERENT p (p=2.50) AND test true worst eigenvector of C_3!
print("\n  [1B] Check C_3 worst eigenvector sign-compatibility on shared edges:", flush=True)
Hc0 = eval_block_hess(y_same[[lid4(dx,dy,dz,mu) for dx,dy,dz,mu in cube_coords]].reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv)
ev0, vec0 = np.linalg.eigh(Hc0)
v0 = vec0[:, 0].reshape(12, 3)
print("  At r=0.40, C_3 eig0/st = %+.4f:" % (ev0[0]/stv), flush=True)
print("    link 0 vs link 3 (shared x): dot = %+.4f" % float(np.dot(v0[0], v0[3]) / (np.linalg.norm(v0[0])*np.linalg.norm(v0[3]))), flush=True)
print("    link 4 vs link 7 (shared y): dot = %+.4f" % float(np.dot(v0[4], v0[7]) / (np.linalg.norm(v0[4])*np.linalg.norm(v0[7]))), flush=True)
print("    link 8 vs link 11 (shared z): dot = %+.4f" % float(np.dot(v0[8], v0[11]) / (np.linalg.norm(v0[8])*np.linalg.norm(v0[11]))), flush=True)

# PART 2: TEST EXACT PERIODIC NEUMANN 2x2x2 BLOCK vs C_3 ON y_same!
print("\n  [1C] Test if C_3(y_same) negative mode survives on T_4^3 for p = 2.50 and p = 2.00:", flush=True)
for pv2 in [2.00, 2.20, 2.50, 2.80]:
    for r2 in [0.265, 0.30, 0.35]:
        s2 = math.atan(pv2*r2)/pv2
        ys2 = y_same * (s2/s)
        Ht2 = eval_block_hess(ys2.reshape(-1), nL4, pl4, 2*np.ones(nL4), np.ones(len(pl4)), pv2, bv, stv)
        Hc2 = eval_block_hess(ys2[[lid4(dx,dy,dz,mu) for dx,dy,dz,mu in cube_coords]].reshape(-1), 12, cube_plaqs, np.ones(12), np.ones(6), pv2, bv, stv)
        print("    p=%.2f, r=%.3f: C_3 = %+.4f | T_4^3(y_same) = %+.4f" % (
            pv2, r2, float(np.linalg.eigvalsh(Hc2)[0])/stv, float(np.linalg.eigvalsh(Ht2)[0])/stv), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
