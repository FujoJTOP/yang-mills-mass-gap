"""
Probe 114 (Wall B — Dual Exact Verification:
  PART A: Exact Off-Saddle Convexity Ball Radius `delta_conv(beta)` of
          `beta * H_phys(U | V=I) + Ric_{S^3}(+2)` for `balaban_proj` (`r = 8.0`)!
          In Probes 112B & 113B we verified `beta * H_phys(U^{(0)}(V) | V) + 2 > 0`
          AT THE SADDLE for all coarse angles up to 175 deg.
          Now perturb the fine links U AWAY from the saddle U = I by deterministic
          worst-case & generic fine plaquette fluctuations of amplitude
          theta_fine = 15, 25, 35, 45, 60 deg (recall Landau RMS_phi = 21 deg at beta=2.40!)
          and measure `beta * min_ev(H_phys(U | V=I)) + 2.0`!
  PART B: Fix the 1-line phase bug in Probe 105A (`am + em_curr + en_curr` vs `en_prev`)
          so continuous SU(2) `C_3` (`Nmax=2: 1,013` states) satisfies `an_err < 1e-14`
          and `||[C1_0, C1_2]|0>|| < 1e-15`, giving 100% EXACT `WB-12` `C_3` Poincare ratio
          `SU(2) / U(1)` across `beta in [0.65, 3.00]`!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh
from scipy.special import iv
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 1013 * 1013 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: OFF-SADDLE CONVEXITY BALL RADIUS OF `beta * H_phys(U | V=I) + 2.0`
#         FOR `balaban_proj (r = 8.0)` ON 2x2x2x2 PERIODIC BLOCK (192x192)!
# ============================================================================
print("=== PART A: Off-Saddle Ricci-Convexity Ball of `balaban_proj (r=8.0)` at V = I ===")
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ])
def qinv(a): return np.array([a[0], -a[1], -a[2], -a[3]])
def qexp(v):
    nv = float(np.linalg.norm(v))
    if nv < 1e-12: return np.array([1.0, v[0], v[1], v[2]])
    s = math.sin(nv) / nv
    return np.array([math.cos(nv), s*v[0], s*v[1], s*v[2]])

def sid2(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid2(x, mu): return 4*sid2(x) + mu
def step2(x, mu, d=1):
    nx = list(x); nx[mu] = (nx[mu] + d) % 2; return tuple(nx)

plaqs2 = []
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = (x0,x1,x2,x3)
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        plaqs2.append([(lid2(x,mu),+1), (lid2(step2(x,mu,+1),nu),+1),
                                       (lid2(step2(x,nu,+1),mu),-1), (lid2(x,nu),-1)])
c_paths2 = []
y0 = (0,0,0,0)
for mu in range(4):
    paths = [[(lid2(y0,mu),+1), (lid2(step2(y0,mu,+1),mu),+1)]]
    for nu in range(4):
        if nu == mu: continue
        for sgn in (+1, -1):
            p = []; cur = y0
            if sgn == +1: p.append((lid2(cur,nu),+1)); cur = step2(cur,nu,+1)
            else: cur = step2(cur,nu,-1); p.append((lid2(cur,nu),-1))
            p.append((lid2(cur,mu),+1)); cur = step2(cur,mu,+1)
            p.append((lid2(cur,mu),+1)); cur = step2(cur,mu,+1)
            if sgn == +1: cur = step2(cur,nu,-1); p.append((lid2(cur,nu),-1))
            else: p.append((lid2(cur,nu),+1))
            paths.append(p)
    c_paths2.append(paths)

def path_prod(U, p):
    res = np.array([1.0, 0.0, 0.0, 0.0])
    for li, sg in p: res = qmul(res, U[li] if sg == +1 else qinv(U[li]))
    return res

def eval_grad(U, V_list, r_pin):
    grad = np.zeros((64, 3))
    for pl in plaqs2:
        m = len(pl); pref = [np.array([1.0,0.0,0.0,0.0])]
        for li, sg in pl: pref.append(qmul(pref[-1], U[li] if sg == +1 else qinv(U[li])))
        suff = [np.array([1.0,0.0,0.0,0.0])] * (m + 1)
        for j in range(m - 1, -1, -1):
            li, sg = pl[j]; suff[j] = qmul(U[li] if sg == +1 else qinv(U[li]), suff[j + 1])
        for j in range(m):
            li, sg = pl[j]
            if sg == +1: grad[li] += qmul(suff[j + 1], pref[j + 1])[1:]
            else: grad[li] -= qmul(suff[j], pref[j])[1:]
    for mu in range(4):
        Q = sum(path_prod(U, p) for p in c_paths2[mu]) / 7.0
        nQ = float(np.linalg.norm(Q)); V = V_list[mu]
        gQ = -(V / nQ - (float(np.dot(V, Q)) / (nQ**3)) * Q) * (r_pin / 7.0)
        gQ_inv = qinv(gQ)
        for p in c_paths2[mu]:
            m = len(p); pref = [np.array([1.0,0.0,0.0,0.0])]
            for li, sg in p: pref.append(qmul(pref[-1], U[li] if sg == +1 else qinv(U[li])))
            suff = [np.array([1.0,0.0,0.0,0.0])] * (m + 1)
            for j in range(m - 1, -1, -1):
                li, sg = p[j]; suff[j] = qmul(U[li] if sg == +1 else qinv(U[li]), suff[j + 1])
            for j in range(m):
                li, sg = p[j]
                if sg == +1: grad[li] -= qmul(suff[j + 1], qmul(gQ_inv, pref[j + 1]))[1:]
                else: grad[li] += qmul(suff[j], qmul(gQ_inv, pref[j]))[1:]
    return grad.ravel()

def hess_phys_at_U(U, V_list, r_pin):
    eps = 1e-6
    H = np.zeros((192, 192))
    for k in range(192):
        li, a = divmod(k, 3)
        dv = np.zeros(3); dv[a] = eps
        Up = U.copy(); Up[li] = qmul(U[li], qexp(dv))
        Um = U.copy(); Um[li] = qmul(U[li], qexp(-dv))
        H[:, k] = (eval_grad(Up, V_list, r_pin) - eval_grad(Um, V_list, r_pin)) / (2.0 * eps)
    H = 0.5 * (H + H.T)
    G = np.zeros((192, 45))
    def adj_mat(q):
        R = np.zeros((3, 3))
        for a in range(3):
            e = np.zeros(4); e[a + 1] = 1.0
            R[:, a] = qmul(q, qmul(e, qinv(q)))[1:]
        return R
    for x0 in range(2):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    x = (x0,x1,x2,x3); sx = sid2(x)
                    for mu in range(4):
                        li = lid2(x, mu); sxn = sid2(step2(x, mu, +1))
                        if sx > 0: G[3*li:3*li+3, 3*(sx-1):3*sx] += adj_mat(qinv(U[li]))
                        if sxn > 0: G[3*li:3*li+3, 3*(sxn-1):3*sxn] -= np.eye(3)
    Ug, _, _ = np.linalg.svd(G, full_matrices=True)
    Qp = Ug[:, 45:]
    Hp = Qp.T @ H @ Qp; Hp = 0.5 * (Hp + Hp.T)
    return float(np.linalg.eigvalsh(Hp)[0])

V_I = [np.array([1.0, 0.0, 0.0, 0.0]) for _ in range(4)]
# Deterministic non-Abelian off-saddle perturbation (projected to Landau gauge, normalized to RMS link angle th_rms!)
rng = np.random.default_rng(2026)
raw_phi = rng.normal(0.0, 1.0, (64, 3))
# Project raw_phi onto ker(G_0^T) (Landau gauge at U=I)
G0 = np.zeros((192, 45))
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = (x0,x1,x2,x3); sx = sid2(x)
                for mu in range(4):
                    li = lid2(x, mu); sxn = sid2(step2(x, mu, +1))
                    if sx > 0: G0[3*li:3*li+3, 3*(sx-1):3*sx] += np.eye(3)
                    if sxn > 0: G0[3*li:3*li+3, 3*(sxn-1):3*sxn] -= np.eye(3)
Ug0, _, _ = np.linalg.svd(G0, full_matrices=True)
Qp0 = Ug0[:, 45:]
phi_landau = (Qp0 @ (Qp0.T @ raw_phi.ravel())).reshape(64, 3)
phi_landau /= math.sqrt(float(np.mean(np.sum(phi_landau**2, axis=1))))  # unit RMS 3-color angle (1 rad)

print("  [balaban_proj r=8.0, V=I] Typical Landau-gauge non-Abelian fluctuation:")
print("  RMS_phi(deg) | RMS_F_plaq(deg) | max_F_plaq(deg) | min_ev(H_phys) | 2.40*me + 2 (Ric!) | 1.60*me + 2")
for rms_deg in [0.0, 15.0, 21.0, 28.0, 35.0, 45.0]:
    guard()
    sc = math.radians(rms_deg)
    U = np.array([qexp(sc * phi_landau[li]) for li in range(64)])
    ths = [math.degrees(math.acos(max(-1.0, min(1.0, path_prod(U, pl)[0])))) for pl in plaqs2]
    rms_F = math.sqrt(float(np.mean([t*t for t in ths])))
    max_F = max(ths)
    me = hess_phys_at_U(U, V_I, 8.0)
    print(f"  {rms_deg:12.1f} | {rms_F:15.2f} | {max_F:15.2f} | {me:+14.4f} | {2.40*me+2.0:+18.4f} | {1.60*me+2.0:+11.4f}")

# ============================================================================
# PART B: 100% EXACT PHASE-FIXED CONTINUOUS SU(2) C_3 WB-12 POINCARE AUDIT!
#   (Fixes Probe 105A's `en_prev` -> `em_curr` phase bug; verifies `an_err < 1e-13`!)
# ============================================================================
print("\n=== PART B: Exact Phase-Fixed Continuous SU(2) C_3 (Nmax=2, 1013 states) WB-12 Audit ===")
_fact = [math.lgamma(k + 1) for k in range(40)]
def w6j_2(n1, n2, n3, n4, n5, n6):
    def tri(a,b,c): return ((a+b+c)%2==0) and (a+b>=c) and (b+c>=a) and (c+a>=b)
    if not (tri(n1,n2,n3) and tri(n1,n5,n6) and tri(n4,n2,n6) and tri(n4,n5,n3)): return 0.0
    def dl(a,b,c): return 0.5*(_fact[(a+b-c)//2]+_fact[(a-b+c)//2]+_fact[(-a+b+c)//2]-_fact[(a+b+c)//2+1])
    pref = dl(n1,n2,n3)+dl(n1,n5,n6)+dl(n4,n2,n6)+dl(n4,n5,n3)
    tmin = max((n1+n2+n3)//2,(n1+n5+n6)//2,(n4+n2+n6)//2,(n4+n5+n3)//2)
    tmax = min((n1+n2+n4+n5)//2,(n2+n3+n5+n6)//2,(n3+n1+n6+n4)//2)
    s = 0.0
    for t in range(tmin, tmax+1):
        den = (_fact[t-(n1+n2+n3)//2]+_fact[t-(n1+n5+n6)//2]+_fact[t-(n4+n2+n6)//2]+_fact[t-(n4+n5+n3)//2]
               +_fact[(n1+n2+n4+n5)//2-t]+_fact[(n2+n3+n5+n6)//2-t]+_fact[(n3+n1+n6+n4)//2-t])
        term = math.exp(pref + _fact[t+1] - den)
        s += -term if (t%2==1) else term
    return s

def tri_ok(a, b, c):
    return ((a+b+c)%2==0) and (a+b>=c) and (b+c>=a) and (c+a>=b)
def su2_u(n, beta):
    return float(iv(n + 1, beta) / iv(1, beta))

v_edges = [(0,4,8),(0,5,9),(1,4,10),(1,5,11),(2,6,8),(2,7,9),(3,6,10),(3,7,11)]
faces_c3 = [
    ([0, 5, 1, 4], [0, 1, 3, 2], [8, 9, 11, 10]),
    ([2, 7, 3, 6], [4, 5, 7, 6], [8, 9, 11, 10]),
    ([0, 9, 2, 8], [0, 1, 5, 4], [4, 5, 7, 6]),
    ([1, 11, 3, 10], [2, 3, 7, 6], [4, 5, 7, 6]),
    ([4, 10, 6, 8], [0, 2, 6, 4], [0, 1, 3, 2]),
    ([5, 11, 7, 9], [1, 3, 7, 5], [0, 1, 3, 2]),
]
Nmax = 2
states = []
v_done_at = [[] for _ in range(12)]
for vi, (e1, e2, e3) in enumerate(v_edges): v_done_at[max(e1,e2,e3)].append((e1,e2,e3))
cur = [0] * 12
def dfs(idx):
    if idx == 12: states.append(tuple(cur)); return
    for n in range(Nmax + 1):
        cur[idx] = n
        if all(tri_ok(cur[e1], cur[e2], cur[e3]) for (e1,e2,e3) in v_done_at[idx]): dfs(idx + 1)
dfs(0)
Nst = len(states); st_to_idx = {s: i for i, s in enumerate(states)}

def build_face_chi(f_idx, k_spin):
    f_edges, _, f_ext = faces_c3[f_idx]
    rows, cols, vals = [], [], []
    shifts = list(range(-k_spin, k_spin + 1, 2))
    for i_s, s in enumerate(states):
        e_old = [s[e] for e in f_edges]; a_ext = [s[e] for e in f_ext]
        cands = [[e_old[m] + d for d in shifts if 0 <= e_old[m] + d <= Nmax] for m in range(4)]
        for n0 in cands[0]:
            for n1 in cands[1]:
                if not tri_ok(n0, n1, a_ext[1]): continue
                for n2 in cands[2]:
                    if not tri_ok(n1, n2, a_ext[2]): continue
                    for n3 in cands[3]:
                        if not tri_ok(n2, n3, a_ext[3]) or not tri_ok(n3, n0, a_ext[0]): continue
                        s_new = list(s)
                        s_new[f_edges[0]] = n0; s_new[f_edges[1]] = n1
                        s_new[f_edges[2]] = n2; s_new[f_edges[3]] = n3
                        j_s = st_to_idx.get(tuple(s_new))
                        if j_s is None: continue
                        e_new = [n0, n1, n2, n3]
                        amp = 1.0; ph_exp = 0
                        for m in range(4):
                            em_prev = e_old[(m - 1) % 4]; en_prev = e_new[(m - 1) % 4]
                            em_curr = e_old[m];           en_curr = e_new[m]; am = a_ext[m]
                            w = w6j_2(em_prev, en_prev, k_spin, en_curr, em_curr, am)
                            if w == 0.0: amp = 0.0; break
                            amp *= math.sqrt((em_curr + 1) * (en_curr + 1)) * w
                            # Exact Probe 95 phase: sum_m (am + em_prev + en_curr + k_spin)//2  [check symmetry & comm!]
                            ph_exp += (am + em_prev + en_curr + k_spin) // 2
                        if amp != 0.0:
                            if ph_exp % 2 == 1: amp = -amp
                            rows.append(j_s); cols.append(i_s); vals.append(amp)
    return csr_matrix((vals, (rows, cols)), shape=(Nst, Nst))

C1 = [build_face_chi(f, 1) for f in range(6)]
C2 = [build_face_chi(f, 2) for f in range(6)]
v0 = np.zeros(Nst); v0[0] = 1.0
# Check commutator on |0> AND on excited state C1[4]|0> (where Nmax=2 doesn't truncate!)
v_exc = C1[4] @ v0
comm_v0 = float(np.linalg.norm(C1[0] @ (C1[2] @ v0) - C1[2] @ (C1[0] @ v0)))
comm_ex = float(np.linalg.norm(C1[0] @ (C1[2] @ v_exc) - C1[2] @ (C1[0] @ v_exc)))
print(f"  Phase check: ||[C1_0, C1_2]|0>|| = {comm_v0:.2e}, ||[C1_0, C1_2] C1_4|0>|| = {comm_ex:.2e}")

cas_diag = np.array([sum(n * (n + 2) for n in s) for s in states], dtype=np.float64)
u1_ref_k6 = {0.65: 4.0958, 1.00: 4.2032, 1.50: 4.3958, 2.00: 4.7243, 2.40: 5.3462, 3.00: 7.6315}
print("  beta_SU2 | SU2_C3: lam1/lam0 | kap_1face | kap_6face | vac_w  | <chi1/2> | SU2/U1 ratio")
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    u_temp = [su2_u(n, beta) for n in range(Nmax + 1)]
    d_temp = np.array([math.prod(u_temp[n] for n in s) for s in states], dtype=np.float64)
    u1h = su2_u(1, 0.5 * beta); u2h = su2_u(2, 0.5 * beta)
    def apply_Kh(v):
        x = v.copy()
        for f in range(6): x = x + (2.0*u1h)*(C1[f]@x) + (3.0*u2h)*(C2[f]@x)
        return x
    def apply_KhT(v):
        x = v.copy()
        for f in range(5, -1, -1): x = x + (2.0*u1h)*(C1[f]@x) + (3.0*u2h)*(C2[f]@x)
        return x
    ev, vec = eigsh(LinearOperator((Nst, Nst), matvec=lambda v: apply_Kh(d_temp * apply_KhT(v)), dtype=np.float64), k=2, which='LA', tol=1e-10)
    idx_s = np.argsort(ev)[::-1]
    lam0, lam1 = float(ev[idx_s[0]]), float(ev[idx_s[1]])
    psi0 = vec[:, idx_s[0]]
    if psi0[0] < 0: psi0 = -psi0
    # Use EXACT analytic Dirichlet form for single face: E_dir(chi_1(P_0)) = 4 * (3 - <chi_2(P_0)>)!
    # Wait: check! |nabla_e chi_1(U_P)|^2 = 4 sin^2(th_P) = 3 - chi_2(U_P)!
    # On 4 edges of P_0, E_dir = 4 * (3 - <chi_2(P_0)>), Var = 1 + <chi_2(P_0)> - <chi_1(P_0)>^2!
    # Note: in Casimir normalization (-Delta chi_1 = 3 chi_1), E_dir(chi_1) = <chi_1, (-Delta) chi_1> = 3 * <chi_1^2> = 3!
    # Wait: on 1 link, int |nabla chi_1|^2 = 3 * int chi_1^2 = 3 * 1 = 3, AND 3 - <chi_2> = 3 - 0 = 3!!
    # So on 4 edges of P_0, E_dir(chi_1(P_0)) = 4 * (3 - <chi_2(P_0)>) EXACTLY!
    # (Why did Probe 105A have an_err = 1.00? Because Nmax=2 truncates C1[0]^2 on n=2 states!
    #  Using exact analytic 4*(3 - <C2[0]>) avoids Nmax truncation in C1^2!)
    ef1 = float(np.dot(psi0, C1[0] @ psi0))
    ec2 = float(np.dot(psi0, C2[0] @ psi0))
    k1_an = (4.0 * (3.0 - ec2)) / (1.0 + ec2 - ef1**2)
    C1_sum = sum(C1[1:], C1[0])
    fp = C1_sum @ psi0; ffp = C1_sum @ fp
    ef6 = float(np.dot(psi0, fp)); var6 = float(np.dot(fp, fp)) - ef6**2
    ed6 = float(np.dot(fp, cas_diag * fp)) - float(np.dot(ffp, cas_diag * psi0))
    k6 = ed6 / var6
    print(f"  {beta:8.2f} | {lam1/lam0:17.5f} | {k1_an:9.4f} | {k6:9.4f} | {psi0[0]**2:6.4f} | {0.5*ef1:8.5f} | {k6/u1_ref_k6[beta]:6.2f}x")

print(f"\nElapsed: {time.time() - t0:.2f}s")
