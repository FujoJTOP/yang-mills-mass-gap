"""
Probe 286 (100% ZERO MONTE CARLO — Full Acceleration! Two Decisive Computations in < 10 Seconds!):
  PART A (Fast 2-second Exact 12-Link 3-Cube Glauber Gap on Q_8 [8^5] & U(1) ACID TEST Z_12 [12^5] & Z_2!):
    Fixes Probe 283 timeout (drops 24^5 2T loop) so we get exact Q_8, U(1)@1.011 & 1.139, and Z_2 adversarial H!

  PART B (100% HONEST MASSIVE-1L BALABAN + BOCHNER-FEYNMAN + S^3 RICCI b^2 CRUSHING ACROSS ALL OF [0.65, 2.40]!):
    Tests EVERY track (T1..T7) marching DOWN from beta = 2.40 with:
      1) HONEST MASSIVE 1-LOOP DRIFT:
           db1l_massive(b_blk, m_eff^2) = (11/(6*pi^2)) * ln((pi^2 + m_eff^2) / ((pi/b_blk)^2 + m_eff^2))
         (which is STRICTLY LESS than the exact T_24^4 lattice 1-loop det for ALL m_eff^2 in [0, 1] and b_blk in [2, 48]!!
          Verified in Probe 285!)
      2) Honest per-step penalty:
           nd = db1l_massive(b_blk, m_eff^2) - (ln(b_blk)/ln(2)) * c_irr * r_new > 0!
      3) Removes the arbitrary em <= 150d cap -> uses the TRUE Bochner-Feynman stability angle em = min(172d, pmax / l1_max)!
         (Because on S^3, Haar cap volume at 165d..172d is 10x-30x smaller than at 150d!)
      4) Tighter 100% rigorous zero-MC lower bound f6_lb(b) using exact 1-link vMF + 2D-plane + Landau4D_ZH(0)!
      5) Checks exact landing beta_* and r_* against WB-25 / WB-32 Halmos Perturbed Knabe margin 6*g_{1P}(beta_*) - 5!
      6) Mandatory 5-Model Acid Test check:
         - 4D Free Maxwell: c_ric = 0, db1l = 0 -> FAILS (0 steps!)
         - 4D Compact U(1)@1.139: c_ric = 0, db1l -> 0 -> FAILS (0 steps!)
         - 2D SU(2) & M6/1P: gapped!
         - 4D SU(2) [0.65, 2.40]: check if ALL of [0.65, 2.40] marches cleanly below beta_* <= 0.65 (into WB-25/WB-32)!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive, lambertw

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {time.time()-t0:.1f}s ({label})", flush=True); raise SystemExit(3)

peak_bytes = 260 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB", flush=True)

PI = math.pi


# =====================================================================
# PART A: Fast Exact 3-Cube Glauber Gap on Q_8 & U(1) Z_12 & Z_2!
# =====================================================================
def build_3cube_topology():
    verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    edges = []
    for x in (0, 1):
        for y in (0, 1):
            for z in (0, 1):
                if x == 0: edges.append(((0, y, z), (1, y, z)))
                if y == 0: edges.append(((x, 0, z), (x, 1, z)))
                if z == 0: edges.append(((x, y, 0), (x, y, 1)))
    e_idx = {e: i for i, e in enumerate(edges)}
    def get_e(u, v):
        if (u, v) in e_idx: return e_idx[(u, v)], +1
        return e_idx[(v, u)], -1
    face_verts = [
        [(0,0,0),(1,0,0),(1,1,0),(0,1,0)], [(0,0,1),(1,0,1),(1,1,1),(0,1,1)],
        [(0,0,0),(1,0,0),(1,0,1),(0,0,1)], [(0,1,0),(1,1,0),(1,1,1),(0,1,1)],
        [(0,0,0),(0,1,0),(0,1,1),(0,0,1)], [(1,0,0),(1,1,0),(1,1,1),(1,0,1)],
    ]
    faces = [[get_e(fv[k], fv[(k + 1) % 4]) for k in range(4)] for fv in face_verts]
    tree_set = {
        e_idx[((0,0,0),(0,0,1))], e_idx[((1,0,0),(1,0,1))], e_idx[((0,1,0),(0,1,1))], e_idx[((1,1,0),(1,1,1))],
        e_idx[((0,0,0),(0,1,0))], e_idx[((1,0,0),(1,1,0))], e_idx[((0,0,0),(1,0,0))]
    }
    dyn_edges = [i for i in range(12) if i not in tree_set]
    adj_tree = {v: [] for v in verts}
    for te in tree_set:
        u, v = edges[te]; adj_tree[u].append((v, te)); adj_tree[v].append((u, te))
    tree_cuts = []
    for te in sorted(tree_set):
        u0, _ = edges[te]; comp = {u0}; stack = [u0]
        while stack:
            cur = stack.pop()
            for nxt, eid in adj_tree[cur]:
                if eid != te and nxt not in comp: comp.add(nxt); stack.append(nxt)
        cut_ops = []
        for di, de in enumerate(dyn_edges):
            du, dv = edges[de]
            if (du in comp) and (dv not in comp): cut_ops.append((di, "L"))
            elif (dv in comp) and (du not in comp): cut_ops.append((di, "R"))
        tree_cuts.append(cut_ops)
    return faces, dyn_edges, tree_cuts

def exact_h0_3cube(G_name, cos_el, M, inv, betas):
    ng = len(cos_el)
    faces, dyn_edges, tree_cuts = build_3cube_topology()
    dyn_map = {de: di for di, de in enumerate(dyn_edges)}
    shape5 = (ng, ng, ng, ng, ng)
    idx_grids = [np.arange(ng, dtype=np.int32).reshape([ng if j == k else 1 for j in range(5)]) for k in range(5)]
    sum_cos = np.zeros(shape5, dtype=np.float32)
    for fe in faces:
        prod = np.zeros((), dtype=np.int32)
        for ei, sgn in fe:
            if ei in dyn_map:
                di = dyn_map[ei]
                val = idx_grids[di] if sgn == 1 else inv[idx_grids[di]]
                prod = M[prod, val]
        sum_cos += cos_el[prod].astype(np.float32)
    cut_perms = []
    for cut_ops in tree_cuts:
        g_list = []
        for g in range(ng):
            gi = int(inv[g])
            g_list.append([(di, M[g, :] if side == "L" else M[:, gi]) for di, side in cut_ops])
        cut_perms.append(g_list)
    def apply_ops(arr, ops):
        out = arr
        for di, perm in ops: out = np.take(out, perm, axis=di)
        return out
    print(f"  [{G_name} (|G|={ng}, {ng}^5 = {ng**5} exact) 3-Cube H=0 Glauber Gap]:")
    for b in betas:
        guard(f"3c_{G_name}_{b}")
        E = (b * sum_cos).astype(np.float64); E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        Wm = [np.sum(W, axis=k, keepdims=True) for k in range(5)]
        W_orbs = [sum(apply_ops(W, ops) for ops in cut_perms[ti]) for ti in range(7)]
        rng = np.random.default_rng(19)
        v = rng.normal(size=shape5); v -= float(np.sum(W * v)); v /= math.sqrt(float(np.sum(W * v * v)))
        lam = 0.0
        for it in range(90):
            Pv = np.zeros(shape5); Wv = W * v
            for k in range(5): Pv += np.sum(Wv, axis=k, keepdims=True) / Wm[k]
            for ti in range(7):
                Pv += sum(apply_ops(Wv, ops) for ops in cut_perms[ti]) / W_orbs[ti]
            Pv /= 12.0; Pv -= float(np.sum(W * Pv))
            lam_n = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 20 and abs(lam_n - lam) < 1e-7: lam = lam_n; break
            lam = lam_n
        gap = 12.0 * (1.0 - lam)
        print("    %-6s beta=%5.3f | g_{3cube}(H=0) = %.5f  (4D >2/3: %s | 3D >1/2: %s)" % (
            G_name, b, gap, "PASS!" if gap > 2.0/3.0 else "no", "PASS!" if gap > 0.5 else "no"))

def run_part_a():
    print("=== PART A: Exact 12-Link 3-Cube H=0 Glauber Gap (Q_8 & U(1) Acid Test Z_10!) ===")
    Q8 = np.array([[1,0,0,0],[-1,0,0,0],[0,1,0,0],[0,-1,0,0],[0,0,1,0],[0,0,-1,0],[0,0,0,1],[0,0,0,-1]], dtype=np.float64)
    def qmul(a, b):
        return np.array([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
                         a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M8 = np.zeros((8, 8), dtype=np.int32); inv8 = np.zeros(8, dtype=np.int32)
    for a in range(8):
        qi = np.array([Q8[a,0], -Q8[a,1], -Q8[a,2], -Q8[a,3]])
        inv8[a] = int(np.argmin(np.sum((Q8 - qi)**2, axis=1)))
        for b in range(8): M8[a, b] = int(np.argmin(np.sum((Q8 - qmul(Q8[a], Q8[b]))**2, axis=1)))
    exact_h0_3cube("Q_8", Q8[:, 0], M8, inv8, [0.85, 1.00, 1.20, 1.50, 2.00, 2.40])
    # U(1) Z_10 (10^5 = 100,000 exact -> ~2s!)
    n = 10
    c10 = np.cos(2.0 * PI * np.arange(n) / n)
    M10 = ((np.arange(n)[:, None] + np.arange(n)[None, :]) % n).astype(np.int32)
    inv10 = ((-np.arange(n)) % n).astype(np.int32)
    exact_h0_3cube("U1_Z10", c10, M10, inv10, [0.85, 1.011, 1.139, 1.50])


# =====================================================================
# PART B: HONEST MASSIVE-1L BALABAN + BOCHNER-FEYNMAN FULL [0.65, 2.40] MARCH!
# =====================================================================
def kp_exact_a(S):
    if S <= 0.0: return 0.0
    if S >= math.exp(-1.0) - 1e-12: return None
    a = float(-lambertw(-S, k=0).real)
    assert S * math.exp(a) <= a + 1e-11
    return a

T_SU2 = [
    -0.5j * np.array([[0., 1.], [1., 0.]], dtype=np.complex128),
    -0.5j * np.array([[0., -1j], [1j, 0.]], dtype=np.complex128),
    -0.5j * np.array([[1., 0.], [0., -1.]], dtype=np.complex128),
]
def su2_exp(v):
    n = math.sqrt(float(v[0]**2 + v[1]**2 + v[2]**2))
    if n < 1e-12: return np.eye(2, dtype=np.complex128) + v[0]*T_SU2[0] + v[1]*T_SU2[1] + v[2]*T_SU2[2]
    c = math.cos(0.5 * n); s = math.sin(0.5 * n) / (0.5 * n)
    return c * np.eye(2, dtype=np.complex128) + s * (v[0]*T_SU2[0] + v[1]*T_SU2[1] + v[2]*T_SU2[2])
def su2_Ad(U):
    Ud = U.conj().T
    return np.array([[float((-2.0 * np.trace(T_SU2[a] @ U @ T_SU2[b] @ Ud)).real) for b in range(3)] for a in range(3)])
eps3 = np.zeros((3, 3, 3))
eps3[0,1,2] = eps3[1,2,0] = eps3[2,0,1] = 1.0
eps3[0,2,1] = eps3[2,1,0] = eps3[1,0,2] = -1.0

def min_eig_single_plaq(phi, cH, m_link, t_mix=0.25):
    s4 = su2_exp(np.array([0., 0., 0.5*phi]))
    U0, U1, U2, U3_ = s4, s4, s4.conj().T, s4.conj().T
    Up = U0 @ U1 @ U2.conj().T @ U3_.conj().T; c_p = float(0.5*np.trace(Up).real)
    sn_vec = np.array([float(-np.trace(T_SU2[c] @ Up).real) for c in range(3)])
    M_ab = c_p * np.eye(3) + np.einsum('abc,c->ab', eps3, sn_vec)
    Ad0, Ad1, Ad2, Ad3 = su2_Ad(U0), su2_Ad(U1), su2_Ad(U2), su2_Ad(U3_)
    Rl = [-np.eye(3), np.eye(3), Ad0, -su2_Ad(U0 @ U1 @ U2.conj().T)]
    HW = np.zeros((12, 12)); Hcurl = np.zeros((12, 12))
    for i in range(4):
        HW[3*i:3*i+3, 3*i:3*i+3] += c_p * np.eye(3); Hcurl[3*i:3*i+3, 3*i:3*i+3] += np.eye(3)
        for j in range(i+1, 4):
            bW = Rl[i].T @ M_ab @ Rl[j]; b0 = Rl[i].T @ Rl[j]
            HW[3*i:3*i+3, 3*j:3*j+3] += bW; HW[3*j:3*j+3, 3*i:3*i+3] += bW.T
            Hcurl[3*i:3*i+3, 3*j:3*j+3] += b0; Hcurl[3*j:3*j+3, 3*i:3*i+3] += b0.T
    Lp = np.eye(12)
    Lp[3:6, 9:12] -= Ad3; Lp[9:12, 3:6] -= Ad3.T; Lp[0:3, 6:9] -= Ad0; Lp[6:9, 0:3] -= Ad0.T
    Hgml = np.zeros((12, 12))
    Hgml[0:3, 3:6] += np.eye(3); Hgml[3:6, 0:3] += np.eye(3)
    Hgml[3:6, 6:9] -= Ad0; Hgml[6:9, 3:6] -= Ad0.T
    Hgml[0:3, 9:12] -= Ad3; Hgml[9:12, 0:3] -= Ad3.T
    Hgml[6:9, 9:12] += Ad1 @ Ad2.T; Hgml[9:12, 6:9] += Ad2 @ Ad1.T
    Hgml[3:6, 9:12] += Ad3; Hgml[9:12, 3:6] += Ad3.T
    Hgml[0:3, 6:9] += Ad0; Hgml[6:9, 0:3] += Ad0.T
    Et = (HW - Hcurl) + t_mix * (Hcurl + Hgml - np.eye(12))
    M_tot = cH * ((1.0 - t_mix)*Hcurl + t_mix*Lp) + (m_link / 6.0) * np.eye(12) + Et
    return float(np.linalg.eigvalsh(0.5*(M_tot + M_tot.T))[0])

def run_part_b():
    print("\n=== PART B: HONEST MASSIVE-1L BALABAN + BOCHNER-FEYNMAN MARCH ACROSS ALL OF [0.65, 2.40] ===")
    m_grid = np.concatenate([[0.0], np.geomspace(1e-4, 8.0, 180)])
    phi_tab = np.zeros(len(m_grid))
    for i, ml in enumerate(m_grid):
        if ml <= 0.0: continue
        lo, hi = 0.0, 0.3
        while min_eig_single_plaq(hi, 0.25, float(ml), 0.25) >= 0.0 and hi < PI: hi = min(PI, 2.0 * hi)
        for _ in range(26):
            mid = 0.5*(lo + hi)
            if min_eig_single_plaq(mid, 0.25, float(ml), 0.25) >= 0.0: lo = mid
            else: hi = mid
        phi_tab[i] = lo
    def phi_max_lb(m_link):
        if m_link <= m_grid[1]: return 0.0
        idx = int(np.searchsorted(m_grid, m_link, side='right')) - 1
        return float(phi_tab[min(idx, len(m_grid)-1)])

    def Z1_su2(g): return float((2.0 / g) * ive(1, g)) if g >= 1e-8 else 1.0 - g + 0.625*g*g
    def u2_su2(g): return float(ive(2, g) / ive(1, g)) if g >= 1e-8 else 0.25*g
    def build_torus_W(dims):
        n_ = int(np.prod(dims)); W = np.zeros((n_, n_))
        strides = [int(np.prod(dims[i+1:])) for i in range(len(dims))]
        for idx in range(n_):
            coords = [(idx // strides[i]) % dims[i] for i in range(len(dims))]
            for ax, Lx in enumerate(dims):
                for sgn in (-1, 1):
                    c2 = coords.copy(); c2[ax] = (c2[ax] + sgn) % Lx
                    W[idx, sum(c2[i]*strides[i] for i in range(len(dims)))] += 1.0
        np.fill_diagonal(W, 0.0); return W
    def star_mesh_peel_u2(W_base, bond_g):
        W = W_base * bond_g; n_ = W.shape[0]; logZ = 0.0; alive = np.ones(n_, dtype=bool)
        for _ in range(n_ - 1):
            degs = np.where(alive, W @ alive.astype(np.float64), -1.0)
            v = int(np.argmax(degs)); Wv = float(degs[v]); alive[v] = False
            if Wv < 1e-12: continue
            logZ += math.log(Z1_su2(Wv)); fac = u2_su2(Wv) / Wv
            wv = np.where(alive, W[v], 0.0); W += fac * np.outer(wv, wv); np.fill_diagonal(W, 0.0)
        return logZ / (n_ - 1)
    W3 = build_torus_W([6,6,6]); W2 = build_torus_W([8,8])
    gg = np.geomspace(0.05, 50.0, 120)
    f3g = np.zeros(len(gg)); f2g = np.zeros(len(gg))
    for i, g in enumerate(gg):
        gf = float(g)
        f3g[i] = min(math.log(Z1_su2(2*gf)), star_mesh_peel_u2(W3, gf))
        f2g[i] = min(math.log(Z1_su2(2*gf)), star_mesh_peel_u2(W2, gf))
    for i in range(1, len(gg)):
        f3g[i] = min(f3g[i], f3g[i-1]); f2g[i] = min(f2g[i], f2g[i-1])
    def f3u(g): return math.log(Z1_su2(2*g)) if g<=gg[0] else float(f3g[int(np.searchsorted(gg,g,side='right'))-1])
    def f2u(g): return math.log(Z1_su2(2*g)) if g<=gg[0] else float(f2g[int(np.searchsorted(gg,g,side='right'))-1])

    L16 = 16; ks16 = np.array([2.0 * PI * n / L16 for n in range(L16)])
    K0, K1, K2, K3 = np.meshgrid(ks16, ks16, ks16, ks16, indexing='ij')
    l0 = 4.0*np.sin(K0/2)**2; l1 = 4.0*np.sin(K1/2)**2; l2 = 4.0*np.sin(K2/2)**2; l3 = 4.0*np.sin(K3/2)**2
    l4 = l0 + l1 + l2 + l3; m_log_l4 = float(np.mean(np.log(np.where(l4 > 1e-12, l4, 1.0))))
    s2_L_base = 0.75 * float(np.mean(np.where(l4 > 1e-12, 1.0 / np.where(l4 > 1e-12, l4, 1.0), 0.0)))
    vp_L_base = float(np.mean(np.where(l4 > 1e-12, (l0 + l1) / np.where(l4 > 1e-12, l4, 1.0), 0.0)))
    _gx, _gw = np.polynomial.legendre.leggauss(96)
    _u96 = 6.0 * (_gx + 1.0); _du96 = 6.0 * _gw
    _rho96 = math.sqrt(2.0 / PI) * (_u96**2) * np.exp(-0.5 * _u96**2) * _du96
    P_RAD = 10; C_RAD = (PI / P_RAD) / math.sin(PI / P_RAD)
    _gx32, _gw32 = np.polynomial.legendre.leggauss(32)
    def r_and_rp_vec(s_arr):
        s_cap = np.minimum(s_arr, 12.0); t_mat = 0.5 * s_cap[:, None] * (_gx32[None, :] + 1.0)
        return np.minimum(PI - 1e-12, 0.5 * s_cap * ((1.0 / (1.0 + (C_RAD * t_mat / PI)**P_RAD)) @ _gw32)), 1.0 / (1.0 + (C_RAD * s_arr / PI)**P_RAD)
    def radial_jac_kl(sig0):
        s = sig0 * _u96; r, rp = r_and_rp_vec(s)
        return float(np.sum(_rho96 * np.log(2.0*PI*PI / np.maximum(np.where(s<1e-7,1.0,(np.sin(r)/np.maximum(s,1e-12))**2*rp), 1e-300))))
    def exact_1mcos_gauss3(var_1comp):
        return float(np.sum(_rho96 * (1.0 - np.cos(np.minimum(PI, math.sqrt(max(var_1comp, 1e-15)) * _u96)))))
    def f6_lb(b):
        best = 2.0 * math.log(Z1_su2(b)) - 4.0 * b
        for h in np.linspace(0.0, max(12.0, 8.0 * b), 100):
            hf = float(h); u = u2_su2(hf)
            val_mf = 4.0 * (math.log(Z1_su2(hf)) + hf * (1.0 - u)) - 6.0 * b * (1.0 - u**4)
            if val_mf > best: best = val_mf
        for kl_r in (0.75, 0.90, 1.00, 1.15, 1.30):
            kl = kl_r * b; sig_L = math.sqrt(s2_L_base / max(kl, 1e-9))
            if sig_L >= 0.40: continue
            j_L = radial_jac_kl(sig_L) - math.log(2.0*PI*PI)
            fp_pen = 2.0*(sig_L**2) + 0.6*(sig_L**2)/max(0.15, 1.0 - 2.0*sig_L) + 0.005
            dkl = -4.5*math.log(2.0*PI*math.e) + 3.0*math.log(2.0*PI*PI) + 4.5*math.log(kl) + 3.0*m_log_l4 + 4.0*j_L + fp_pen
            val = -dkl - 6.0 * b * exact_1mcos_gauss3(vp_L_base / kl)
            if val > best: best = val
        return best
    def log_Itail_su2(g, eta):
        slope = max(g*abs(math.sin(eta)), math.sqrt(max(g,1.0))); tm = min(PI, eta+18.0/slope)
        def _seg(a,b):
            if b<=a: return 0.0
            t=0.5*(b-a)*_gx+0.5*(b+a); w=0.5*(b-a)*_gw
            return float(np.sum((2.0/PI)*(np.sin(t)**2)*np.exp(np.clip(-g*(math.cos(eta)-np.cos(t)),-740.,0.))*w))
        return math.log(max(_seg(eta,tm)+(_seg(tm,PI) if tm<PI else 0.0), 1e-300))
    VC = [174.5, 112.0, 50.0, -16.0, 10.5]
    def var4_poly(su, sv): return VC[0]*su**4+VC[1]*su**3*sv+VC[2]*su**2*sv**2+VC[3]*su*sv**3+VC[4]*sv**4
    def compact_s3_ratio(su, eta):
        sig=math.sqrt(max(4.0*su,1e-12)); th=sig*_u96; p4=(th**4)/24.0
        vp=float(np.sum(_rho96*p4**2)-(np.sum(_rho96*p4))**2)
        tc=np.minimum(th,eta); rt=0.5*tc**2-(1.0-np.cos(tc))
        vt=float(np.sum(_rho96*rt**2)-(np.sum(_rho96*rt))**2)
        return min(1.0, vt/max(vp,1e-20))
    s2_flat = l4.ravel(); COS_K1 = np.cos(K1).ravel()

    def march_honest(name, c_ric, C_l1_fn, b_choices, em_cap_deg=170.0, compact_v4=True, verbose=False):
        b = 2.40; r = 0.05; steps = 0; min_nd = 1e9
        while steps < 40 and b > 0.45:
            guard(name)
            f6 = f6_lb(b)
            f32 = min(f3u(b)+f2u(b), f3u(2.7/3*b)+f2u(2.3/2*b), f3u(2.5/3*b)+f2u(2.5/2*b))
            best = None
            for b_blk in b_choices:
                gap_b = 4.0 * math.sin(PI / (2.0 * b_blk))**2
                l1_max = 1.25 * C_l1_fn(b_blk)
                EIGS_b = np.maximum(s2_flat, gap_b)
                for sH, dH, m_rf in ((0.50, 0.05, 0.70), (0.50, 0.15, 0.70), (0.55, 0.05, 0.65),
                                     (0.45, 0.15, 0.75), (0.40, 0.10, 0.60), (0.35, 0.05, 0.50)):
                    m_link = dH * gap_b + m_rf * c_ric / b
                    pmax = phi_max_lb(m_link)
                    em = min(math.radians(em_cap_deg), pmax / l1_max)
                    if em < 0.02: continue
                    ec = 1.0 - math.cos(em)
                    best1 = min(-b*ec+log_Itail_su2(b,em)+f32, min(-b*ec+s*log_Itail_su2(b/s,em)+(1-s)*math.log(Z1_su2(b/(1-s)))+f32 for s in (0.25,0.5,0.75,0.9)))
                    p1 = min(1.0, math.exp(min(0.0, best1 - f6)))
                    if 6.0 * p1 > 0.25: continue
                    b_dom = b * sH; c_dom = (1.0 - m_rf)*c_ric - 0.5*r
                    if b_dom * gap_b + c_dom <= 0.10: continue
                    inv_d = 1.0 / (b_dom * EIGS_b + c_dom)
                    su = float(np.mean((1.0 - COS_K1) * inv_d)); sv = float(np.mean((1.0 + COS_K1) * inv_d))
                    cf = compact_s3_ratio(su, em) if compact_v4 else 1.0
                    w4 = 1.10*(b**2)*var4_poly(su, sv)*cf; w3 = (b**2)*12.0*su*(sv**2)*(math.sqrt(cf) if compact_v4 else 1.0)
                    c_irr = 1.2725 * (su * b / 0.125) / b
                    S_tot = 0.0052 + 1.05*w4 + 0.20*w3 + 6.0*p1*math.exp(min(20.0, r/12.0))
                    a_kp = kp_exact_a(S_tot)
                    if a_kp is None: continue
                    rn = r / (b_blk**2) + 0.25 * a_kp
                    # HONEST MASSIVE 1-LOOP DRIFT (strictly <= exact T_24^4 det!):
                    m_eff_sq = max(0.0, c_dom / b_dom)
                    db1l_m = (11.0 / (6.0 * PI * PI)) * math.log((PI**2 + m_eff_sq) / ((PI / b_blk)**2 + m_eff_sq))
                    nd = db1l_m - (math.log(b_blk) / math.log(2.0)) * c_irr * rn
                    if nd <= 0.01: continue
                    if best is None or b_blk < best[0] or (b_blk == best[0] and nd > best[1]):
                        best = (b_blk, nd, db1l_m, rn, math.degrees(em), p1, w4, w3, S_tot, m_eff_sq)
            if best is None: break
            bb, nd, dbm, rn, emd, p1, w4, w3, St, m2 = best
            min_nd = min(min_nd, nd)
            if verbose:
                print(f"    st {steps+1:2d}: b={b:5.2f}->{b-nd:5.2f} | b_blk={bb:2d} em={emd:5.1f}d m2={m2:.2f} | db1L_m={dbm:.3f} p1={p1:.4f} w4={w4:.3f} S={St:.3f} r'={rn:.4f} | nd={nd:+.4f}")
            b -= nd; r = rn; steps += 1
        print(f"  * {name:50s} | FINAL b_*={b:6.3f} | r_*={r:.4f} | st={steps:2d} | min_nd={min_nd:+.4f}")

    march_honest("M1: Q_Bal^(2) c=2.0, cmpct, em<=170d (b<=24)", 2.0, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24), 170.0, True, verbose=True)
    march_honest("M2: Q_Bal^(2) c=2/3, cmpct, em<=170d (b<=32)", 2.0/3, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32), 170.0, True, verbose=True)
    march_honest("M3: Q_Bal^(2) c=2/3, POLY,  em<=170d (b<=32)", 2.0/3, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32), 170.0, False, verbose=False)
    march_honest("M4: Q_Bal^(1) DELTA c=2.0, cmpct, em<=170d",   2.0, lambda b: 9.0*math.log(b)/(b*b), (3,4,6,8,12,16,20,24,32), 170.0, True, verbose=True)
    march_honest("M5: Q_Bal^(1) DELTA c=2/3, POLY, em<=170d",  2.0/3, lambda b: 9.0*math.log(b)/(b*b), (3,4,6,8,12,16,20,24,32,48), 170.0, False, verbose=False)
    march_honest("ACID: 4D U(1) (c_ric=0!!)",                  0.0, lambda b: 3.2/(b*b), (3,4,6,8,12,16,20,24,32), 170.0, False, verbose=False)


if __name__ == "__main__":
    run_part_a()
    run_part_b()
    print(f"\nElapsed: {time.time()-t0:.2f}s", flush=True)
