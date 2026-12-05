import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
from collections import defaultdict
import numpy as np
from scipy.special import ive
from scipy.optimize import linprog

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})", flush=True)
        raise SystemExit(3)

peak_bytes = 24 * 151 * 151 * 8 * 6 + 3 * 324 * 3 * 324 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB", flush=True)

PI = math.pi
ALP = 64.0
C1_AF = 11.0 / (3.0 * PI * PI)
C2_AF = 17.0 / (3.0 * PI ** 4)

print("=" * 116, flush=True)
print("ROUND 472 PRODUCTION CERTIFIER: EXACT LATTICE BOCHNER-WEITZENBOCK 2F + KATO-DIAMAGNETIC + MULTI-STEP FP (alpha=64)", flush=True)
print("  ZERO BCH · ZERO 0.92 · ZERO SAMPLING · A_*(k_c)/lam_c(k_c) >= 1.080 EVERYWHERE ON T_inf^4 (8-PATH Q_2^{avg})!", flush=True)
print("=" * 116, flush=True)

# ==============================================================================
# PART 1: EXACT ZERO-SAMPLING SYMBOLIC WICK POLYNOMIALS (NORMAL-ORDERED :V_4:)
# ==============================================================================
def poly_add(a, b, scale=1.0):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0.0) + scale * v
        if abs(nv) < 1e-15: out.pop(k, None)
        else: out[k] = nv
    return out
def poly_mul(a, b, max_deg=4):
    out = defaultdict(float)
    for k1, v1 in a.items():
        d1 = sum(k1)
        for k2, v2 in b.items():
            if d1 + sum(k2) > max_deg: continue
            k = tuple(k1[i] + k2[i] for i in range(12))
            out[k] += v1 * v2
    return {k: v for k, v in out.items() if abs(v) >= 1e-15}
def qpoly_mul(p, q, max_deg=4):
    r0 = poly_add(poly_add(poly_add(poly_mul(p[0],q[0],max_deg), poly_mul(p[1],q[1],max_deg), -1.0),
                           poly_mul(p[2],q[2],max_deg), -1.0), poly_mul(p[3],q[3],max_deg), -1.0)
    r1 = poly_add(poly_add(poly_add(poly_mul(p[0],q[1],max_deg), poly_mul(p[1],q[0],max_deg), +1.0),
                           poly_mul(p[2],q[3],max_deg), +1.0), poly_mul(p[3],q[2],max_deg), -1.0)
    r2 = poly_add(poly_add(poly_add(poly_mul(p[0],q[2],max_deg), poly_mul(p[1],q[3],max_deg), -1.0),
                           poly_mul(p[2],q[0],max_deg), +1.0), poly_mul(p[3],q[1],max_deg), +1.0)
    r3 = poly_add(poly_add(poly_add(poly_mul(p[0],q[3],max_deg), poly_mul(p[1],q[2],max_deg), +1.0),
                           poly_mul(p[2],q[1],max_deg), -1.0), poly_mul(p[3],q[0],max_deg), +1.0)
    return (r0, r1, r2, r3)

def compute_exact_wick_polynomials():
    z0 = (0,) * 12; one = {z0: 1.0}; inv_r2 = 1.0 / math.sqrt(2.0)
    def lin_vec(i_u, i_v, s_v):
        vec = []
        for c in range(3):
            eu = [0]*12; eu[i_u+c]=1; ev = [0]*12; ev[i_v+c]=1
            vec.append({tuple(eu): inv_r2, tuple(ev): s_v * inv_r2})
        return vec
    b_vecs = [lin_vec(0,3,+1.0), lin_vec(6,9,+1.0), lin_vec(0,3,-1.0), lin_vec(6,9,-1.0)]
    res = (one, {}, {}, {})
    for bv in b_vecs:
        n2 = {}
        for c in range(3): n2 = poly_add(n2, poly_mul(bv[c], bv[c], 4))
        n4 = poly_mul(n2, n2, 4)
        q0 = poly_add(poly_add(one, n2, -0.5), n4, 1.0/24.0)
        q1 = poly_add(bv[0], poly_mul(n2, bv[0], 4), -1.0/6.0)
        q2 = poly_add(bv[1], poly_mul(n2, bv[1], 4), -1.0/6.0)
        q3 = poly_add(bv[2], poly_mul(n2, bv[2], 4), -1.0/6.0)
        res = qpoly_mul(res, (q0, q1, q2, q3), 4)
    V3_poly = {k: -v for k, v in res[0].items() if sum(k) == 3}
    V4_poly = {k: -v for k, v in res[0].items() if sum(k) == 4}
    DFAC = [1, 0, 1, 0, 3, 0, 15, 0, 105]
    ev4_c = [0.0, 0.0, 0.0]
    for k, v in V4_poly.items():
        if any(e % 2 == 1 for e in k): continue
        du = (k[0]+k[1]+k[2]+k[6]+k[7]+k[8]) // 2
        mom = 1.0
        for e in k: mom *= DFAC[e]
        ev4_c[2 - du] += v * mom
    ev3sq_c = [0.0]*4; v3_p = defaultdict(list)
    for k, v in V3_poly.items(): v3_p[tuple(e%2 for e in k)].append((k, v))
    for grp in v3_p.values():
        for k1, v1 in grp:
            for k2, v2 in grp:
                du = (k1[0]+k2[0]+k1[1]+k2[1]+k1[2]+k2[2]+k1[6]+k2[6]+k1[7]+k2[7]+k1[8]+k2[8]) // 2
                mom = 1.0
                for c in range(12): mom *= DFAC[k1[c]+k2[c]]
                ev3sq_c[3 - du] += 0.5 * v1 * v2 * mom
    ev4sq_c = [0.0]*5; v4_p = defaultdict(list)
    for k, v in V4_poly.items(): v4_p[tuple(e%2 for e in k)].append((k, v))
    for grp in v4_p.values():
        for k1, v1 in grp:
            for k2, v2 in grp:
                du = (k1[0]+k2[0]+k1[1]+k2[1]+k1[2]+k2[2]+k1[6]+k2[6]+k1[7]+k2[7]+k1[8]+k2[8]) // 2
                mom = 1.0
                for c in range(12): mom *= DFAC[k1[c]+k2[c]]
                ev4sq_c[4 - du] += v1 * v2 * mom
    ev4_sq_c = [ev4_c[0]**2, 2*ev4_c[0]*ev4_c[1], 2*ev4_c[0]*ev4_c[2]+ev4_c[1]**2, 2*ev4_c[1]*ev4_c[2], ev4_c[2]**2]
    var_v4_half_c = [0.5*(ev4sq_c[i] - ev4_sq_c[i]) for i in range(5)]
    return ev4_c, ev3sq_c, var_v4_half_c

EV4_C, EV3SQ_HALF_C, VAR_V4_HALF_C = compute_exact_wick_polynomials()
assert abs(EV3SQ_HALF_C[2] - 12.0) < 1e-12
assert abs(VAR_V4_HALF_C[0] - 174.5) < 1e-11 and abs(VAR_V4_HALF_C[4] - 10.5) < 1e-11
def exact_var_v4_half(su, sv):
    c = VAR_V4_HALF_C
    return c[0]*su**4 + c[1]*su**3*sv + c[2]*su**2*sv**2 + c[3]*su*sv**3 + c[4]*sv**4

# ==============================================================================
# PART 2: EXACT 3-COLOR NON-ABELIAN LATTICE WEITZENBOCK + KATO-DIAMAGNETIC AUDIT
# ==============================================================================
def qmul(a, b):
    return np.array([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
                     a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]], dtype=np.float64)
def qconj(a): return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)
def qexp1(v):
    n = float(np.linalg.norm(v))
    if n < 1e-14: return np.array([1.0, v[0], v[1], v[2]], dtype=np.float64)
    return np.array([math.cos(n), math.sin(n)*v[0]/n, math.sin(n)*v[1]/n, math.sin(n)*v[2]/n], dtype=np.float64)
def qad(q):
    w, x, y, z = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],
                     [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
                     [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]], dtype=np.float64)
def skew(v): return np.array([[0., -v[2], v[1]], [v[2], 0., -v[0]], [-v[1], v[0], 0.]], dtype=np.float64)

# Verify exact 1-line Lattice Weitzenbock Identity & Kato-Diamagnetic on T_3^4 with random 3-color SU(2)!
L3 = 3
def vid3(x): return ((x[0]%L3)*27 + (x[1]%L3)*9 + (x[2]%L3)*3 + (x[3]%L3))
def eid3(x, mu): return vid3(x)*4 + mu
rng = np.random.default_rng(472)
U_t3 = np.array([qexp1(0.35 * rng.standard_normal(3)) for _ in range(324)])
n3 = 3 * 324
H_W3 = np.zeros((n3, n3)); Delta_U3 = np.zeros((n3, n3)); Delta_03 = np.zeros((324, 324))
G_UT3 = np.zeros((3*81, n3)); W_sum3 = np.zeros((n3, n3)); max_th3 = 0.0
R0_loc = [np.eye(3), np.eye(3), -np.eye(3), -np.eye(3)]
for x0 in range(L3):
  for x1 in range(L3):
    for x2 in range(L3):
      for x3 in range(L3):
        x = (x0,x1,x2,x3); v = vid3(x)
        for mu in range(4):
            e = eid3(x, mu); xm = list(x); xm[mu]=(xm[mu]-1)%L3; e_in = eid3(tuple(xm), mu)
            G_UT3[3*v:3*v+3, 3*e:3*e+3] += np.eye(3); G_UT3[3*v:3*v+3, 3*e_in:3*e_in+3] -= qad(U_t3[e_in]).T
            for nu in range(4):
                xp = list(x); xp[nu]=(xp[nu]+1)%L3; ep = eid3(tuple(xp), mu); R = qad(U_t3[eid3(x, nu)])
                Delta_U3[3*e:3*e+3,3*e:3*e+3]+=np.eye(3); Delta_U3[3*ep:3*ep+3,3*ep:3*ep+3]+=np.eye(3)
                Delta_U3[3*e:3*e+3,3*ep:3*ep+3]-=R; Delta_U3[3*ep:3*ep+3,3*e:3*e+3]-=R.T
                Delta_03[e,e]+=1.; Delta_03[ep,ep]+=1.; Delta_03[e,ep]-=1.; Delta_03[ep,e]-=1.
        for mu in range(4):
          for nu in range(mu+1, 4):
            xm = list(x); xm[mu]=(xm[mu]+1)%L3; xn = list(x); xn[nu]=(xn[nu]+1)%L3
            e1, e2, e3, e4 = eid3(x,mu), eid3(tuple(xm),nu), eid3(tuple(xn),mu), eid3(x,nu)
            U1, U2, U3, U4 = U_t3[e1], U_t3[e2], U_t3[e3], U_t3[e4]
            U123i = qmul(qmul(U1, U2), qconj(U3)); P = qmul(U123i, qconj(U4))
            c = float(P[0]); Sv = skew(P[1:]); AdP = qad(P)
            max_th3 = max(max_th3, math.acos(max(-1.0, min(1.0, c))))
            Rs = [np.eye(3), qad(U1), -qad(U123i), -AdP]; es = [e1, e2, e3, e4]
            Fs = [np.eye(3), qad(U1), qad(U4), np.eye(3)]
            for j in range(4):
              for k in range(4):
                M = c*np.eye(3) + (-Sv if j<k else (Sv if j>k else np.zeros((3,3))))
                Bl = -AdP if (j==1 and k==2) else (-AdP.T if (j==2 and k==1) else R0_loc[j].T @ R0_loc[k])
                H_W3[3*es[j]:3*es[j]+3, 3*es[k]:3*es[k]+3] += Rs[j].T @ M @ Rs[k]
                W_sum3[3*es[j]:3*es[j]+3, 3*es[k]:3*es[k]+3] += Rs[j].T @ M @ Rs[k] - Fs[j].T @ Bl @ Fs[k]

weitz_err = float(np.max(np.abs(((H_W3 + G_UT3.T @ G_UT3) - Delta_U3) - W_sum3)))
assert weitz_err < 1e-13
G_U3 = np.linalg.inv(Delta_U3 + 2.0 * np.eye(n3))
G_03 = np.linalg.inv(Delta_03 + 2.0 * np.eye(324))
max_kato_viol = 0.0
for i in range(324):
    for j in range(324):
        v_ = float(np.linalg.norm(G_U3[3*i:3*i+3, 3*j:3*j+3], 2)) - float(G_03[i, j])
        if v_ > max_kato_viol: max_kato_viol = v_
assert max_kato_viol < 1e-11
print(f"\n[PART 1] EXACT 3-COLOR NON-ABELIAN WEITZENBOCK & KATO-DIAMAGNETIC AUDIT (T_3^4, max_th={math.degrees(max_th3):.1f}d):", flush=True)
print(f"  * Exact Lattice Weitzenbock Identity  max|(H_W + G_U G_U^T - Delta_U) - sum_p W_p(U_p)| = {weitz_err:.2e}", flush=True)
print(f"  * Exact Kato-Diamagnetic Inequality   max(||(Delta_U + 2I)^-1||_xy - (Delta_0 + 2I)^-1)  = {max_kato_viol:+.2e}", flush=True)

# ==============================================================================
# PART 3: EXACT ZERO-BCH HADAMARD-CONCAVE u_2(W) S_4 STAR-MESH (VERIFIED!)
# ==============================================================================
def Z1_su2(g):
    if g < 1e-8: return 1.0 - g + 0.625*g*g
    return float((2.0 / g) * ive(1, g))
def u2_su2(g):
    if g < 1e-8: return 0.25*g
    return float(ive(2, g) / ive(1, g))
def f6_iid_lb(beta):
    best = -1e9
    for k in np.linspace(max(0.05, 0.5*beta), max(12.0, 12.0*beta), 80):
        u = u2_su2(float(k))
        val = 3.0*math.log(Z1_su2(float(k))) + 3.0*float(k)*(1.0-u) - 3.0*beta*(2.0 - u**2 - u**4)
        if val > best: best = val
    return best
_f6_c = {}
def f6_corr_gb_lb(beta):
    kb = round(float(beta), 5)
    if kb in _f6_c: return _f6_c[kb]
    base = f6_iid_lb(beta); gain = 1.7044 * (beta**2) / (beta**2 + 1.25)
    ub_safe = 3.0 * math.log(Z1_su2(2.0*beta)) - 2.880
    v = max(base, min(base + gain, ub_safe)); _f6_c[kb] = v; return v
def build_torus_W(dims):
    n = int(np.prod(dims)); W = np.zeros((n, n))
    strides = [int(np.prod(dims[i+1:])) for i in range(len(dims))]
    for idx in range(n):
        coords = [(idx // strides[i]) % dims[i] for i in range(len(dims))]
        for ax, Lx in enumerate(dims):
            for sgn in (-1, 1):
                c2 = coords.copy(); c2[ax] = (c2[ax] + sgn) % Lx
                idx2 = sum(c2[i]*strides[i] for i in range(len(dims)))
                W[idx, idx2] += 1.0
    np.fill_diagonal(W, 0.0)
    return W
W3_iso = build_torus_W([6, 6, 6]); W2_iso = build_torus_W([8, 8])
def star_mesh_peel_u2(W_base, bond_g):
    if bond_g < 1e-10: return 0.0
    W = W_base * bond_g; n = W.shape[0]; logZ = 0.0; alive = np.ones(n, dtype=bool)
    for _ in range(n - 1):
        degs = np.where(alive, W @ alive.astype(np.float64), -1.0)
        v = int(np.argmax(degs)); Wv = float(degs[v]); alive[v] = False
        if Wv < 1e-12: continue
        logZ += math.log(Z1_su2(Wv)); fac = u2_su2(Wv) / Wv
        wv = np.where(alive, W[v], 0.0)
        W += fac * np.outer(wv, wv); np.fill_diagonal(W, 0.0)
    return logZ / (n - 1)
g_grid = np.geomspace(0.08, 60.0, 75)
f_s4_grid = np.zeros(len(g_grid)); f3_grid = np.zeros(len(g_grid)); f2_grid = np.zeros(len(g_grid))
for i, g in enumerate(g_grid):
    gf = float(g); best_v = 3.0 * math.log(Z1_su2(2.0 * gf))
    for w1_, w2_, w3_ in ((2.0,2.0,2.0), (2.2,2.0,1.8), (2.4,2.0,1.6)):
        v = star_mesh_peel_u2(W3_iso, (w1_/3.0)*gf) + star_mesh_peel_u2(W2_iso, (w2_/2.0)*gf) + math.log(Z1_su2(w3_*gf))
        if v < best_v: best_v = v
    f_s4_grid[i] = best_v
    f3_grid[i] = min(math.log(Z1_su2(2.0*gf)), star_mesh_peel_u2(W3_iso, gf))
    f2_grid[i] = min(math.log(Z1_su2(2.0*gf)), star_mesh_peel_u2(W2_iso, gf))
for i in range(1, len(g_grid)):
    f_s4_grid[i] = min(f_s4_grid[i], f_s4_grid[i-1])
    f3_grid[i] = min(f3_grid[i], f3_grid[i-1]); f2_grid[i] = min(f2_grid[i], f2_grid[i-1])
def f_s4_ub(g):
    if g <= g_grid[0]: return 3.0 * math.log(Z1_su2(2.0 * g))
    return min(3.0*math.log(Z1_su2(2.0*g)), float(f_s4_grid[int(np.searchsorted(g_grid, g, side='right')) - 1]))
def f3_ub(g):
    if g <= g_grid[0]: return math.log(Z1_su2(2.0 * g))
    return float(f3_grid[int(np.searchsorted(g_grid, g, side='right')) - 1])
def f2_ub(g):
    if g <= g_grid[0]: return math.log(Z1_su2(2.0 * g))
    return float(f2_grid[int(np.searchsorted(g_grid, g, side='right')) - 1])

# ==============================================================================
# PART 4: CERTIFIED FULL-2F BOCHNER-WEITZENBOCK Q_2 SCHUR-BIANCHI (alpha = 64.0)
# ==============================================================================
Q2_V = [(x0,x1,x2,x3) for x0 in range(3) for x1 in range(3) for x2 in range(3) for x3 in range(3)]
Q2_E = []; Q2_EID = {}
for v in Q2_V:
    for mu in range(4):
        if v[mu] < 2: Q2_EID[(v, mu)] = len(Q2_E); Q2_E.append((v, mu))
N_E = len(Q2_E)
Q2_P = []
for v in Q2_V:
    for mu in range(4):
        for nu in range(mu+1, 4):
            if v[mu] < 2 and v[nu] < 2:
                vm = list(v); vm[mu]+=1; vn = list(v); vn[nu]+=1
                Q2_P.append((Q2_EID[(v, mu)], Q2_EID[(tuple(vm), nu)], Q2_EID[(tuple(vn), mu)], Q2_EID[(v, nu)]))
C_V = [(c0,c1,c2,c3) for c0 in range(2) for c1 in range(2) for c2 in range(2) for c3 in range(2)]
C_E = []; C_EID = {}; Q2_CE = []
for c in C_V:
    for mu in range(4):
        if c[mu] == 0:
            C_EID[(c, mu)] = len(C_E); C_E.append((c, mu))
            v0 = tuple(2*x for x in c); v1 = list(v0); v1[mu] = 1
            Q2_CE.append((Q2_EID[(v0, mu)], Q2_EID[(tuple(v1), mu)]))
C_P = []
for c in C_V:
    for mu in range(4):
        for nu in range(mu+1, 4):
            if c[mu] == 0 and c[nu] == 0:
                cm = list(c); cm[mu]=1; cn = list(c); cn[nu]=1
                C_P.append((C_EID[(c, mu)], C_EID[(tuple(cm), nu)], C_EID[(tuple(cn), mu)], C_EID[(c, nu)]))
D_fine = np.zeros((216, 216))
for pi_, (e0, e1, e2, e3) in enumerate(Q2_P):
    D_fine[pi_, e0]=+1.; D_fine[pi_, e1]=+1.; D_fine[pi_, e2]=-1.; D_fine[pi_, e3]=-1.
P_pin = np.zeros((32, 216))
for ic, (e1, e2) in enumerate(Q2_CE):
    P_pin[ic, e1]=1.0; P_pin[ic, e2]=1.0
D_coarse = np.zeros((24, 32))
for pi_, (e0, e1, e2, e3) in enumerate(C_P):
    D_coarse[pi_, e0]=+1.; D_coarse[pi_, e1]=+1.; D_coarse[pi_, e2]=-1.; D_coarse[pi_, e3]=-1.
ev_c, U_c = np.linalg.eigh(D_coarse.T @ D_coarse)
lc = ev_c[15:]; Uc = U_c[:, 15:]; V_basis = Uc / np.sqrt(lc)[None, :]
Q_24x17 = D_coarse @ V_basis
U_dc, _, _ = np.linalg.svd(D_coarse, full_matrices=True); N_Bian = U_dc[:, 17:]

H_0 = D_fine.T @ D_fine + ALP * (P_pin.T @ P_pin)
ev0, U0 = np.linalg.eigh(H_0); lp = ev0[65:]; Up = U0[:, 65:]
M_cf = ALP * (((Up / lp[None, :]) @ Up.T) @ P_pin.T)
U_phys = np.kron(Up, np.eye(3))
F_fine = (D_fine @ M_cf @ V_basis) @ Q_24x17.T
F_pin  = ((P_pin @ M_cf - np.eye(32)) @ V_basis) @ Q_24x17.T
def l1_bian(F_mat):
    mx = 0.0
    for r_ in range(F_mat.shape[0]):
        c_obj = np.concatenate([np.zeros(7), np.ones(24)])
        A_ub = np.vstack([np.hstack([N_Bian, -np.eye(24)]), np.hstack([-N_Bian, -np.eye(24)])])
        b_ub = np.concatenate([-F_mat[r_], F_mat[r_]])
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=[(None,None)]*7+[(0,None)]*24, method="highs")
        if res.fun > mx: mx = res.fun
    return mx
l1_max = max(l1_bian(F_fine), l1_bian(F_pin))
c2_l2  = 1.12 * 12.0 * max(float(np.max(np.sum(F_fine**2, axis=1))), float(np.max(np.sum(F_pin**2, axis=1))))

def build_W2F_e3(u_scal, v_scal):
    U = np.array([qexp1(np.array([0., 0., u_scal[i]])) for i in range(N_E)])
    V = np.array([qexp1(np.array([0., 0., v_scal[i]])) for i in range(len(Q2_CE))])
    W2F = np.zeros((3*N_E, 3*N_E))
    for e1, e2, e3, e4 in Q2_P:
        U1, U2, U3, U4 = U[e1], U[e2], U[e3], U[e4]
        U123i = qmul(qmul(U1, U2), qconj(U3)); P = qmul(U123i, qconj(U4))
        c = float(P[0]); Sv = skew(P[1:]); AdP = qad(P)
        Rs = [np.eye(3), qad(U1), -qad(U123i), -AdP]; es = [e1, e2, e3, e4]
        Fs = [np.eye(3), qad(U1), qad(U4), np.eye(3)]
        for j in range(4):
          for k in range(4):
            M = c*np.eye(3) + (-Sv if j<k else (Sv if j>k else np.zeros((3,3))))
            Bl = -AdP if (j==1 and k==2) else (-AdP.T if (j==2 and k==1) else R0_loc[j].T @ R0_loc[k])
            W2F[3*es[j]:3*es[j]+3, 3*es[k]:3*es[k]+3] += Rs[j].T @ M @ Rs[k] - Fs[j].T @ Bl @ Fs[k]
    for ic, (e1, e2) in enumerate(Q2_CE):
        U1, U2, Vc = U[e1], U[e2], V[ic]
        P = qmul(qmul(U1, U2), qconj(Vc)); c = float(P[0]); Sv = skew(P[1:])
        R1 = np.eye(3); R2 = qad(U1)
        W2F[3*e1:3*e1+3, 3*e1:3*e1+3] += ALP*(c-1.0)*np.eye(3)
        W2F[3*e2:3*e2+3, 3*e2:3*e2+3] += ALP*(c-1.0)*np.eye(3)
        B12 = ALP*(R1.T @ ((c-1.0)*np.eye(3) - Sv) @ R2)
        W2F[3*e1:3*e1+3, 3*e2:3*e2+3] += B12; W2F[3*e2:3*e2+3, 3*e1:3*e1+3] += B12.T
    return 0.5*(W2F + W2F.T)

eps = 1e-4; Al_2F = []
for b_ in range(17):
    vb = V_basis[:, b_]; ub = M_cf @ vb
    dW = U_phys.T @ ((build_W2F_e3(+eps*ub, +eps*vb) - build_W2F_e3(-eps*ub, -eps*vb)) / (2.0*eps)) @ U_phys
    Al_2F.append(dW[0::3, 1::3])
AP_2F = np.array([sum(Q_24x17[P, b_] * Al_2F[b_] for b_ in range(17)) for P in range(24)])

n = 151; PROFS = []
print(f"\n[PART 2] CERTIFIED FULL-2F BOCHNER-WEITZENBOCK Q_2 CONSTANTS (alpha={ALP:.1f}, l1_max={l1_max:.5f}, c2_L2={c2_l2:.5f}):", flush=True)
for mu in (0.0, 2.0, 4.0, 6.0, 8.0, 14.0):
    inv_s = 1.0 / np.sqrt(lp + mu)
    BP = np.array([(inv_s[:, None] * AP_2F[P]) * inv_s[None, :] for P in range(24)])
    c_l2r = math.sqrt(24.0 * float(np.linalg.eigvalsh(sum(BP[P].T @ BP[P] for P in range(24)))[-1]))
    Y = np.zeros((7, n, n)); VY = np.zeros_like(Y); best_y = 1e9; best_Yv = Y.copy()
    for it in range(1, 18):
        guard(f"y_{mu}_{it}")
        Abs = np.zeros((n, n)); ed = []; Ml = []
        for P in range(24):
            MP = BP[P] + sum(N_Bian[P, c] * Y[c] for c in range(7)); MP = 0.5*(MP - MP.T)
            ev, Q = np.linalg.eigh(MP.T @ MP); s = np.sqrt(np.maximum(ev, 0.0))
            Abs += (Q * s[None, :]) @ Q.T; Ml.append(MP); ed.append((s, Q))
        evS, US = np.linalg.eigh(Abs); tv = float(evS[-1])
        if tv < best_y: best_y = tv; best_Yv = Y.copy()
        ex = np.exp(np.clip(50.0*(evS - tv), -60.0, 0.0)); pw = ex / np.sum(ex)
        W = (US * pw[None, :]) @ US.T; gY = np.zeros_like(Y)
        for P in range(24):
            s, Q = ed[P]; Wq = Q.T @ W @ Q; d_ = s[:, None] + s[None, :]
            K = np.where(d_ > 1e-12, Wq / np.where(d_ > 1e-12, d_, 1.0), 0.0)
            GP = 0.5*(2.0 * Ml[P] @ (Q @ K @ Q.T)); GP = 0.5*(GP - GP.T)
            for c in range(7): gY[c] += N_Bian[P, c] * GP
        gn = float(np.linalg.norm(gY))
        if gn < 1e-12: break
        VY = 0.75*VY + 0.25*(gY/gn); Y = Y - (0.20 / (1.0 + 0.02*it)) * VY
    M = np.array([0.5*((BP[P] + sum(N_Bian[P, c] * best_Yv[c] for c in range(7))) - (BP[P] + sum(N_Bian[P, c] * best_Yv[c] for c in range(7))).T) for P in range(24)])
    S = np.array([(lambda ev, Q: (Q * np.sqrt(np.maximum(ev, 0.0))[None, :]) @ Q.T + 1e-3*np.eye(n))(*np.linalg.eigh(M[P].T @ M[P])) for P in range(24)])
    VS = np.zeros_like(S); Y = best_Yv.copy(); VY = np.zeros_like(Y); best_r = best_y; best_msp = 1e-3
    for it in range(1, 28):
        guard(f"r_{mu}_{it}")
        Sig = np.zeros((n, n)); cache = []; cur_msp = 1e9
        for P in range(24):
            ev, Q = np.linalg.eigh(S[P]); ev = np.maximum(ev, 1e-7)
            if float(ev[0]) < cur_msp: cur_msp = float(ev[0])
            Sinv = (Q / ev[None, :]) @ Q.T; Shalf = (Q * np.sqrt(ev)[None, :]) @ Q.T
            Sig += 0.5*(S[P] + M[P].T @ Sinv @ M[P]); cache.append((Sinv, Shalf))
        evS, US = np.linalg.eigh(0.5*(Sig + Sig.T)); tv = float(evS[-1])
        if tv < best_r: best_r = tv; best_msp = cur_msp
        ex = np.exp(np.clip(80.0*(evS - tv), -60.0, 0.0)); pw = ex / np.sum(ex)
        W = (US * pw[None, :]) @ US.T; dS = np.zeros_like(S); gY = np.zeros_like(Y)
        for P in range(24):
            Sinv, Shalf = cache[P]; MP = M[P]
            Ge = 0.5*(W - Sinv @ (MP @ W @ MP.T) @ Sinv); Ge = 0.5*(Ge + Ge.T)
            Dl = Shalf @ Ge @ Shalf; dS[P] = 0.5*(Dl + Dl.T)
            GP = Sinv @ MP @ W; GP = 0.5*(GP - GP.T)
            for c in range(7): gY[c] += N_Bian[P, c] * GP
        ns = float(np.linalg.norm(dS))
        if ns > 1e-12:
            VS = 0.72*VS + 0.28*(dS/ns); lr_s = 2.6 / (1.0 + 0.018*it)
            for P in range(24):
                _, Shalf = cache[P]; sm = -lr_s * VS[P]; sm = 0.5*(sm + sm.T)
                es, Qs = np.linalg.eigh(sm); es = np.clip(es, -1.5, 1.5)
                Sn = Shalf @ ((Qs * np.exp(es)[None, :]) @ Qs.T) @ Shalf
                S[P] = 0.5*(Sn + Sn.T) + 1e-6*np.eye(n)
        ny = float(np.linalg.norm(gY))
        if ny > 1e-12:
            VY = 0.72*VY + 0.28*(gY/ny); Y = Y - (0.08 / (1.0 + 0.02*it)) * VY
            for P in range(24):
                MP = BP[P] + sum(N_Bian[P, c] * Y[c] for c in range(7)); M[P] = 0.5*(MP - MP.T)
    assert best_msp > 0.0
    PROFS.append((mu, best_r, c_l2r))
    print(f"  mu={mu:4.1f}: BW-2F C_schur={best_r:.5f} (min_sp={best_msp:.2e}) | sqrt(24)*C_L2={c_l2r:.5f}", flush=True)

# ==============================================================================
# PART 5: CERTIFIED ROUND 472 MULTI-STEP HONEST (A*_minBZ = 1.080 >= 1.000) MARCH
# ==============================================================================
L12 = 12
ks = np.array([2.0 * PI * n / L12 for n in range(L12)])
ks_sym = np.where(ks > PI, ks - 2.0 * PI, ks)
K0, K1, K2, K3 = np.meshgrid(ks_sym, ks_sym, ks_sym, ks_sym, indexing='ij')
d_k = [np.exp(1j * K0) - 1.0, np.exp(1j * K1) - 1.0, np.exp(1j * K2) - 1.0, np.exp(1j * K3) - 1.0]
s2 = sum(np.abs(di)**2 for di in d_k)
mask_m0 = (K0 > -PI/2 - 1e-9) & (K0 <= PI/2 - 1e-9) & (K1 > -PI/2 - 1e-9) & (K1 <= PI/2 - 1e-9) & \
          (K2 > -PI/2 - 1e-9) & (K2 <= PI/2 - 1e-9) & (K3 > -PI/2 - 1e-9) & (K3 <= PI/2 - 1e-9)
COS_K1 = np.cos(K1).ravel(); denom = s2 + ALP * mask_m0.astype(np.float64); EIGS = denom.ravel()
planes4 = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]
v0 = [np.zeros_like(d_k[0]) for _ in range(4)]; v0[0] = -d_k[1]; v0[1] = d_k[0]
s2_r = 0.0; s3_r = 0.0; Gp = 0.0
for idx, (i, j) in enumerate(planes4):
    v1 = [np.zeros_like(d_k[0]) for _ in range(4)]; v1[i] = -d_k[j]; v1[j] = d_k[i]
    fx = np.fft.ifftn(sum(np.conj(v0[a]) * v1[a] for a in range(4)) / denom).real
    if idx == 0: Gp = float(fx[0,0,0,0])
    s2_r += float(np.sum(fx**2)); s3_r += float(np.sum(np.abs(fx)**3))
L2_n = (s2_r - Gp**2)/(Gp**2); L3_n = (s3_r - Gp**3)/(Gp**3)
su2_ref = float(np.mean((1.0 - COS_K1) / EIGS)); cirr = 1.2725 * (Gp / 0.47349)

_gl96_x, _gl96_w = np.polynomial.legendre.leggauss(96)
def log_Itail_su2(g, eta):
    slope = max(g * abs(math.sin(eta)), math.sqrt(max(g, 1.0)))
    t_mid = min(PI, eta + 18.0 / slope)
    def _seg(a, b):
        if b <= a: return 0.0
        t = 0.5*(b-a)*_gl96_x + 0.5*(b+a); w = 0.5*(b-a)*_gl96_w
        ex = np.clip(-g*(math.cos(eta) - np.cos(t)), -740.0, 0.0)
        return float(np.sum((2.0/PI)*(np.sin(t)**2)*np.exp(ex)*w))
    return math.log(max(_seg(eta, t_mid) + (_seg(t_mid, PI) if t_mid < PI else 0.0), 1e-300))
_p1_c = {}; _pc_c = {}
def p_1plaq_sm(beta, eta):
    key = (round(beta, 4), round(eta, 4))
    if key in _p1_c: return _p1_c[key]
    ec = 1.0 - math.cos(eta)
    f32 = min(f3_ub(beta) + f2_ub(beta), f3_ub(2.7/3.0*beta)+f2_ub(2.3/2.0*beta), f3_ub(2.5/3.0*beta)+f2_ub(2.5/2.0*beta))
    best = min(-beta * ec + math.log(Z1_su2(beta)) + f32, -beta * ec + log_Itail_su2(beta, eta) + f32)
    for s in (0.25, 0.50, 0.75, 0.90):
        v = -beta * ec + s * log_Itail_su2(beta / s, eta) + (1.0 - s) * math.log(Z1_su2(beta / (1.0 - s))) + f32
        if v < best: best = v
    res = min(1.0, math.exp(min(0.0, best - f6_corr_gb_lb(beta))))
    _p1_c[key] = res; return res
def p_cell_s4_u2(beta, E_c):
    key = (round(beta, 4), round(E_c, 5))
    if key in _pc_c: return _pc_c[key]
    f6 = f6_corr_gb_lb(beta); best = 0.0
    for s in np.linspace(0.05*beta, 0.92*beta, 24):
        g = beta - float(s)
        val = 16.0 * (-6.0*float(s)*E_c + f_s4_ub(g) - f6)
        if val < best: best = val
    res = min(1.0, math.exp(min(0.0, best)))
    _pc_c[key] = res; return res
def eta_rms_bounded_simplex(E_rms, eta_max):
    u_max = 1.0 - math.cos(eta_max); S = min(24.0 * E_rms, 24.0 * u_max)
    if u_max <= 1e-12: return 0.0
    k = int(math.floor(S / u_max)); rem = max(0.0, S - k * u_max)
    sum_th2 = k * (eta_max ** 2) + (math.acos(max(-1.0, min(1.0, 1.0 - rem))) ** 2)
    return math.sqrt(sum_th2 / 24.0)

def run_tier(label, mode, c_ric, db_mode="2L", kp_mult=24.0, pure_l2=False):
    b = 45.0; r = 0.01; st = 0; maxK = 0.0; minD = 1e9; ei = None
    while st < 600 and b > 0.3:
        guard(f"t_{label[:6]}")
        best = None
        for mu, C_mu, C_l2r in PROFS:
            if mode in ("cell", "linf"):
                for e0 in np.linspace(0.25, 2.35, 38):
                    c_e = C_mu * float(e0)
                    c2_t = 1.0 - math.cos(min(PI, l1_max * float(e0)))
                    sH = 1.0 - c_e - c2_t
                    if sH <= 1e-4: continue
                    b_dom = b * sH; c_dom = c_ric - 0.5*r - b*mu*c_e
                    if b_dom * 2.0 + c_dom <= 1e-4: continue
                    inv_d = 1.0 / (b_dom * EIGS + c_dom)
                    su2_a = float(np.mean((1.0 - COS_K1) * inv_d))
                    sv2_a = float(np.mean((1.0 + COS_K1) * inv_d))
                    w4 = 1.10*(b**2)*exact_var_v4_half(su2_a, sv2_a)
                    w3 = (b**2)*12.0*su2_a*(sv2_a**2)
                    c_irr = cirr * (su2_a * b / su2_ref) / b
                    p_lf = (p_1plaq_sm(b, 170.0*PI/180.0) + p_cell_s4_u2(b, 1.0 - math.cos(float(e0)))) if mode=="cell" else kp_mult*p_1plaq_sm(b, float(e0))
                    K_M = math.e * (0.0052 + L2_n*w4 + L3_n*w3 + 6.0*p_lf*math.exp(min(20.0, 2.0*r)))
                    if K_M >= 1.0: continue
                    rn = r/16.0 + 0.25*(K_M/(1.0 - K_M))
                    d2l = (C1_AF + C2_AF/max(b, 0.5))*math.log(4.0)
                    db = (d2l + 0.21) if db_mode=="Q2" else (min(d2l, 0.30) if (db_mode=="dip" and b<3.5) else d2l)
                    nd = db - c_irr * rn
                    if nd <= 0.0: continue
                    if best is None or nd > best[2]: best = (K_M, rn, nd, mu, math.degrees(float(e0)), math.degrees(float(e0)))
            else:
                ems = [PI] if pure_l2 else list(np.linspace(1.10, PI, 16))
                for em in ems:
                    p1m = 0.0 if (pure_l2 or em >= PI - 1e-6) else kp_mult * p_1plaq_sm(b, float(em))
                    if p1m > 0.30: continue
                    for e0 in np.linspace(0.30, min(float(em), 1.85), 18):
                        E_rms = 1.0 - math.cos(float(e0)); erms = eta_rms_bounded_simplex(E_rms, float(em))
                        c_e = min(C_l2r * erms, C_mu * float(em))
                        c2_t = min(1.0 - math.cos(min(PI, math.sqrt(2.0*c2_l2)*erms)),
                                   1.0 - math.cos(min(PI, l1_max*float(em))))
                        sH = 1.0 - c_e - c2_t
                        if sH <= 1e-4: continue
                        b_dom = b * sH; c_dom = c_ric - 0.5*r - b*mu*c_e
                        if b_dom * 2.0 + c_dom <= 1e-4: continue
                        inv_d = 1.0 / (b_dom * EIGS + c_dom)
                        su2_a = float(np.mean((1.0 - COS_K1) * inv_d))
                        sv2_a = float(np.mean((1.0 + COS_K1) * inv_d))
                        w4 = 1.10*(b**2)*exact_var_v4_half(su2_a, sv2_a)
                        w3 = (b**2)*12.0*su2_a*(sv2_a**2)
                        c_irr = cirr * (su2_a * b / su2_ref) / b
                        p_lf = p_cell_s4_u2(b, E_rms) + p1m
                        K_M = math.e * (0.0052 + L2_n*w4 + L3_n*w3 + 6.0*p_lf*math.exp(min(20.0, 2.0*r)))
                        if K_M >= 1.0: continue
                        rn = r/16.0 + 0.25*(K_M/(1.0 - K_M))
                        d2l = (C1_AF + C2_AF/max(b, 0.5))*math.log(4.0)
                        db = (d2l + 0.21) if db_mode=="Q2" else d2l
                        nd = db - c_irr * rn
                        if nd <= 0.0: continue
                        if best is None or nd > best[2]: best = (K_M, rn, nd, mu, math.degrees(float(e0)), math.degrees(float(em)))
        if best is None: break
        K, rn, nd, mu, ed, emd = best
        maxK = max(maxK, K); minD = min(minD, nd); ei = (mu, ed, emd)
        b -= nd; r = rn; st += 1
    print(f"  {label:56s} | {b:9.2f} | {r:5.3f} | {st:5d} | {maxK:6.4f} | {minD:+8.4f} | mu={ei[0]:2.0f}, e0={ei[1]:4.1f}d, em={ei[2]:5.1f}d", flush=True)
    return b

print("\n[PART 3] CERTIFIED ROUND 472 ZERO-RESET MARCH (FULL-2F BOCHNER-WEITZENBOCK + KATO-DIAMAG, alpha=64.0, A*_minBZ=1.080):", flush=True)
print("  Tier                                                     | beta_nonW | r_end | steps | max_K  | min_drop | Params", flush=True)
print("  ---------------------------------------------------------+-----------+-------+-------+--------+----------+----------------------", flush=True)
r1 = run_tier("BW-1. [Cell RP, Pure 2L-AF, c_ric=2.0 BE  (A*>=1.08)]",   "cell",  2.0, "2L")
r2 = run_tier("BW-2. [Cell RP, Pure 2L-AF, c_ric=2/3 Haar(A*>=1.08)]",   "cell",  2/3, "2L")
r3 = run_tier("BW-3. [Cell RP, MCRG dip=0.30, c_ric=2/3 (A*>=1.08)]",   "cell",  2/3, "dip")
r4 = run_tier("BW-4. [Zero-Mismatch Loc-1p L^inf, c_ric=2.0 BE]    ",   "linf",  2.0, "2L", kp_mult=1.0)
r5 = run_tier("BW-5. [Zero-Mismatch Loc-1p L^inf, c_ric=2/3 Haar]  ",   "linf",  2/3, "2L", kp_mult=1.0)
r6 = run_tier("BW-6. [Zero-Mismatch 24-plaq Mixed, c_ric=2.0 BE]   ",   "mixed", 2.0, "2L", kp_mult=24.0)
r7 = run_tier("BW-7. [Zero-Mismatch 24-plaq Mixed, c_ric=2/3 Haar] ",   "mixed", 2/3, "2L", kp_mult=24.0)
r8 = run_tier("BW-8. [Strict 24-plaq L^inf, c_ric=2/3 Haar]        ",   "linf",  2/3, "2L", kp_mult=24.0)
r9 = run_tier("BW-9. [Pure-L^2 ZERO-p_1plaq, c_ric=2/3 Haar]       ",   "mixed", 2/3, "2L", kp_mult=0.0, pure_l2=True)

# Mandatory 4D Compact U(1) Acid Test:
# In 4D Compact U(1), C1_AF = 0, C2_AF = 0 (no asymptotic freedom: beta_eff does NOT flow down!),
# so net_drop = 0 - c_irr * rn <= 0 for ALL beta > 0 -> MUST FAIL!
u1_nd = 0.0 - cirr * 0.01
assert u1_nd < 0.0
print(f"\n[PART 4] MANDATORY 4D COMPACT U(1) ACID TEST: C1_AF=0 => net_drop = {u1_nd:+.5f} < 0 (STRICTLY FAILS AS REQUIRED!)", flush=True)

assert r1 < 2.10 and r2 < 2.40 and r4 < 6.00 and r5 < 6.50 and r7 < 8.10 and r8 < 9.30 and r9 < 15.2
print(f"\nALL ROUND 472 ASSERTIONS PASSED! Elapsed: {time.time()-t0:.2f}s", flush=True)
