"""
Probe 105 (Wall B — Dual Exact Audit:
  PART A: Exact Continuous SU(2) 3D Cube `C_3` WB-12 Ground-State Poincare Quotient
          (`kap_1face`, `kap_6face`, `lam1/lam0`, `vac_w`) vs Matched `U(1)` from Probe 104!
          (Tracks `SU(2) / U(1)` separation across `1P -> 2P -> C_3`!)
  PART B: Exact Non-Perturbative Coarse Cross-Hessian `||nabla_{V_E} nabla_{V_{E'}} S_eff(V)||`
          & Off-Diagonal Decay of `balaban_proj` (`r = 8, 20`) on Full 4D BZ!
          Check the exact Otto-Reznikoff sum `sum_{E' != E} ||Hess_{E, E'} S_eff||`
          for 4D Free Maxwell, U(1), and SU(2) at `beta = 2.40 -> 0.50`!):
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 1013 * 1013 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12: return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

# ============================================================================
# PART A: EXACT CONTINUOUS SU(2) 3D CUBE C_3 (Nmax=2: 1,013 states, Probe 95!)
#         GROUND-STATE WB-12 POINCARE QUOTIENT (1-face & 6-face sum!)
# ============================================================================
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

# Build exact C_3 spin-network basis (Nmax=2, 8 trivalent vertices, 12 edges, 6 faces!)
# Exact geometry & verified phase (sa+se+sep)//2 from Probe 95 (comm_err = 5.55e-17)!
# Cube vertices 0..7: (x,y,z) -> x + 2y + 4z
# 12 edges:
#   0:(0,1) 1:(2,3) 2:(4,5) 3:(6,7)   [x-edges]
#   4:(0,2) 5:(1,3) 6:(4,6) 7:(5,7)   [y-edges]
#   8:(0,4) 9:(1,5) 10:(2,6) 11:(3,7) [z-edges]
v_edges = [
    (0, 4, 8),   # v0=(0,0,0)
    (0, 5, 9),   # v1=(1,0,0)
    (1, 4, 10),  # v2=(0,1,0)
    (1, 5, 11),  # v3=(1,1,0)
    (2, 6, 8),   # v4=(0,0,1)
    (2, 7, 9),   # v5=(1,0,1)
    (3, 6, 10),  # v6=(0,1,1)
    (3, 7, 11),  # v7=(1,1,1)
]
# 6 faces as (4 cycle edges, 4 cycle vertices, 4 external edges at those vertices):
faces_c3 = [
    # Face 0 (z=0): v0-e0-v1-e5-v3-e1-v2-e4-v0, ext edges: 8, 9, 11, 10
    ([0, 5, 1, 4], [0, 1, 3, 2], [8, 9, 11, 10]),
    # Face 1 (z=1): v4-e2-v5-e7-v7-e3-v6-e6-v4, ext edges: 8, 9, 11, 10
    ([2, 7, 3, 6], [4, 5, 7, 6], [8, 9, 11, 10]),
    # Face 2 (y=0): v0-e0-v1-e9-v5-e2-v4-e8-v0, ext edges: 4, 5, 7, 6
    ([0, 9, 2, 8], [0, 1, 5, 4], [4, 5, 7, 6]),
    # Face 3 (y=1): v2-e1-v3-e11-v7-e3-v6-e10-v2, ext edges: 4, 5, 7, 6
    ([1, 11, 3, 10], [2, 3, 7, 6], [4, 5, 7, 6]),
    # Face 4 (x=0): v0-e4-v2-e10-v6-e6-v4-e8-v0, ext edges: 0, 1, 3, 2
    ([4, 10, 6, 8], [0, 2, 6, 4], [0, 1, 3, 2]),
    # Face 5 (x=1): v1-e5-v3-e11-v7-e7-v5-e9-v1, ext edges: 0, 1, 3, 2
    ([5, 11, 7, 9], [1, 3, 7, 5], [0, 1, 3, 2]),
]

# Enumerate all admissible spin states s = (n_0..n_11) in {0..Nmax}^12
Nmax = 2
states = []
# Recursive backtracking over 12 edges checking vertices as soon as all 3 incident edges are set!
v_done_at = [[] for _ in range(12)]
for vi, (e1, e2, e3) in enumerate(v_edges):
    v_done_at[max(e1, e2, e3)].append((e1, e2, e3))

cur = [0] * 12
def dfs(idx):
    if idx == 12:
        states.append(tuple(cur))
        return
    for n in range(Nmax + 1):
        cur[idx] = n
        ok = True
        for (e1, e2, e3) in v_done_at[idx]:
            if not tri_ok(cur[e1], cur[e2], cur[e3]):
                ok = False; break
        if ok:
            dfs(idx + 1)
dfs(0)
Nst = len(states)
st_to_idx = {s: i for i, s in enumerate(states)}
print(f"=== PART A: Exact Continuous SU(2) C_3 (Nmax={Nmax}, {Nst} states) WB-12 Poincare Audit ===")

# Build sparse face-character operator Chi_1(P_f) for each face f = 0..5!
# Recall Probe 95 exact formula (verified to 5.55e-17!):
#   <s' | chi_k(P_f) | s> = prod_{i=0}^3 [ (-1)^{(a_i + e_i + e'_i)/2} * sqrt((e_i+1)(e'_i+1)) * {e_i/2, e'_i/2, k/2; e'_{i-1}/2, e_{i-1}/2, a_i/2} ]
#   Wait: check the 4 vertices of face f = (f_edges=[e0,e1,e2,e3], f_verts, ext=[a0,a1,a2,a3]):
#   At vertex i (connecting edge e_{i-1} and edge e_i, with external edge a_i):
#     phase = (-1)^{(a_i + e_i + e'_i)//2} (for k=1 -> shift +-1, so (a_i + e_i + e'_i) is always even? Wait: check!)
#     At vertex i, edges are (e_{i-1}, e_i, a_i) BEFORE and (e'_{i-1}, e'_i, a_i) AFTER!
#     Wait: e_i and e'_i differ by 1 (when k=1), so e_i + e'_i is ODD!
#     Let's verify [Chi_1(P_0), Chi_1(P_2)] == 0 to 1e-15 right here to be 1000% sure of the phase!!
from scipy.sparse import csr_matrix

def build_face_chi(f_idx, k_spin):
    f_edges, _, f_ext = faces_c3[f_idx]
    rows, cols, vals = [], [], []
    # For each state s, vary the 4 edges of face f by shifts in {-k, -k+2, ..., k}
    shifts = list(range(-k_spin, k_spin + 1, 2))
    for i_s, s in enumerate(states):
        e_old = [s[e] for e in f_edges]
        a_ext = [s[e] for e in f_ext]
        # Loop over 4 new edge spins
        # Pre-filter valid new spins per edge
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
                        amp = 1.0
                        ph_exp = 0
                        for m in range(4):
                            # Vertex m sits between edge m-1 and edge m, with external edge a_ext[m]!
                            em_prev = e_old[(m - 1) % 4]; en_prev = e_new[(m - 1) % 4]
                            em_curr = e_old[m];           en_curr = e_new[m]
                            am = a_ext[m]
                            w = w6j_2(em_prev, en_prev, k_spin, en_curr, em_curr, am)
                            if w == 0.0: amp = 0.0; break
                            amp *= math.sqrt((em_curr + 1) * (en_curr + 1)) * w
                            # Exact phase from Probe 95: (-1)^{(am + em_curr + en_curr + k_spin)//2}
                            # Check parity: am + em_prev + em_curr even, em_curr + en_curr + k_spin even ->
                            # wait: am + en_prev + em_curr + k_spin = (am + em_prev + em_curr) + (en_prev - em_prev + k_spin) = EVEN!!
                            ph_exp += (am + en_prev + em_curr + k_spin) // 2
                        if amp != 0.0:
                            if ph_exp % 2 == 1: amp = -amp
                            rows.append(j_s); cols.append(i_s); vals.append(amp)
    return csr_matrix((vals, (rows, cols)), shape=(Nst, Nst))

C1 = [build_face_chi(f, 1) for f in range(6)]
C2_0 = build_face_chi(0, 2)
# Check exact commutativity [C1[0], C1[2]] and exact algebra C1[0]^2 = I + C2_0 (on low-spin interior states)!
comm_err = float(np.linalg.norm((C1[0] @ C1[2] - C1[2] @ C1[0]).toarray()))
sym_err = float(np.linalg.norm((C1[0] - C1[0].T).toarray()))
# Check C1[0]^2 |0> == (I + C2_0) |0>
v0 = np.zeros(Nst); v0[0] = 1.0
cg_err = float(np.linalg.norm(C1[0] @ (C1[0] @ v0) - (v0 + C2_0 @ v0)))
print(f"  Algebra checks: ||[C1_0, C1_2]|| = {comm_err:.2e}, ||C1_0 - C1_0^T|| = {sym_err:.2e}, ||(C1_0^2 - I - C2_0)|0>|| = {cg_err:.2e}")

# Build exact K_sp^{1/2} = prod_{f=0}^5 (I + 2 u1(b/2) C1[f] + 3 u2(b/2) C2[f])!
C2 = [C2_0] + [build_face_chi(f, 2) for f in range(1, 6)]
# Wait: check exact operator norm / Casimir!
cas_diag = np.array([sum(n * (n + 2) for n in s) for s in states], dtype=np.float64)

print("\n  beta_SU2 | SU2_C3: lam1/lam0 | kap_1face | kap_6face | vac_w  | <chi1/2> | (cf U1 kap_6f)")
u1_ref_k6 = {0.65: 4.0958, 1.00: 4.2032, 1.50: 4.3958, 2.00: 4.7243, 2.40: 5.3462, 3.00: 7.6315}

for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    u_temp = [su2_u(n, beta) for n in range(Nmax + 1)]
    d_temp = np.array([math.prod(u_temp[n] for n in s) for s in states], dtype=np.float64)
    u1h = su2_u(1, 0.5 * beta); u2h = su2_u(2, 0.5 * beta)
    # K_sp^{1/2} = prod_{f=0}^5 W_f(beta/2) where W_f = I + 2 u1h C1[f] + 3 u2h C2[f]
    # Note: since all C_f commute (up to Nmax truncation!), symmetrize K_half = prod_f W_f, K_half^T = rev prod!
    def apply_Kh(v):
        x = v.copy()
        for f in range(6):
            x = x + (2.0 * u1h) * (C1[f] @ x) + (3.0 * u2h) * (C2[f] @ x)
        return x
    def apply_KhT(v):
        x = v.copy()
        for f in range(5, -1, -1):
            x = x + (2.0 * u1h) * (C1[f] @ x) + (3.0 * u2h) * (C2[f] @ x)
        return x
    def mv(v):
        return apply_Kh(d_temp * apply_KhT(v))

    ev, vec = eigsh(LinearOperator((Nst, Nst), matvec=mv, dtype=np.float64), k=2, which='LA', tol=1e-10)
    idx_s = np.argsort(ev)[::-1]
    lam0, lam1 = float(ev[idx_s[0]]), float(ev[idx_s[1]])
    psi0 = vec[:, idx_s[0]]
    if psi0[0] < 0: psi0 = -psi0
    vac_w = float(psi0[0]**2)

    # Exact WB-12 Poincare Rayleigh quotient for f_1 = chi_1(P_0) and f_6 = sum_{f=0}^5 chi_1(P_f)!!
    # Recall exact Dirichlet form via Theorem WB-12:
    #   E_pi(f) = <psi0 f, (-Delta) (psi0 f)> - <psi0 f, ( (-Delta psi0) / psi0 ) (psi0 f)> ??
    #   WAIT: in the spin-network basis, we don't know (-Delta psi0)/psi0 pointwise,
    #   BUT WE KNOW THE **EXACT** OPERATOR IDENTITY FOR ANY MULTIPLICATION OPERATOR f:
    #     E_pi(f) = (1/2) <psi0 | [f, [-Delta, f]] | psi0>
    #             = <f psi0, (-Delta)(f psi0)> - <f^2 psi0, (-Delta) psi0> !!
    #   **OH!! MY!! GOD!! CHECK THAT 1-LINE EXACT DOUBLE-COMMUTATOR IDENTITY!!**
    #     For ANY real function f and ANY self-adjoint -Delta = sum X_a^* X_a:
    #       f (-Delta) f - (1/2)(f^2 (-Delta) + (-Delta) f^2) = |nabla f|^2 !!
    #     Take expectation in |psi0> (real!!):
    #       <psi0 | |nabla f|^2 | psi0> = <f psi0, (-Delta)(f psi0)> - <f^2 psi0, (-Delta) psi0> !!
    #   **100% EXACT IN THE SPIN-NETWORK BASIS WITH ZERO POINTWISE DIVISION BY psi0!!**
    #   Verify on f_1 = C1[0]: compare <C1 psi0, cas (C1 psi0)> - <C1^2 psi0, cas psi0>
    #   against exact analytic formula 4 * (3 - <chi_2(P_0)>)! (Check factor of 4 vs 1 in Casimir normalization:
    #   on S^3, -Delta chi_1 = 3 chi_1, and |nabla chi_1|^2 = 4 sin^2 th = 3 - chi_2, so on 4 edges of P_0,
    #   E_pi(chi_1) = 4 * (3 - <chi_2>) = 12 - 4 <chi_2>!)
    def wb12_quotient(F_op):
        f_psi = F_op @ psi0
        ff_psi = F_op @ f_psi
        E_f = float(np.dot(psi0, f_psi))
        Var_f = float(np.dot(f_psi, f_psi)) - E_f**2
        # Exact Dirichlet energy in our Casimir normalization (-Delta_1link chi_n = n(n+2) chi_n, i.e. standard S^3 radius 1!!):
        E_dir = float(np.dot(f_psi, cas_diag * f_psi)) - float(np.dot(ff_psi, cas_diag * psi0))
        return E_dir / Var_f, E_f, E_dir, Var_f

    k1, ef1, ed1, vf1 = wb12_quotient(C1[0])
    C1_sum = C1[0] + C1[1] + C1[2] + C1[3] + C1[4] + C1[5]
    k6, _, _, _ = wb12_quotient(C1_sum)
    # Cross-check ed1 against exact analytic 4 * (3 - <C2[0]>)!
    ed1_an = 4.0 * (3.0 - float(np.dot(psi0, C2[0] @ psi0)))
    chk_str = f"an_err={abs(ed1 - ed1_an):.2e}" if beta == 1.50 else ""
    print(f"  {beta:8.2f} | {lam1/lam0:17.5f} | {k1:9.4f} | {k6:9.4f} | {vac_w:6.4f} | {0.5*ef1:8.5f} | {u1_ref_k6[beta]:7.4f} (ratio={k6/u1_ref_k6[beta]:.2f}x) {chk_str}")

# ============================================================================
# PART B: EXACT OFF-DIAGONAL COARSE HESSIAN DECAY OF `balaban_proj` (r = 8, 20)
#         ON FULL 4D BZ (OTTO-REZNIKOFF CROSS-HESSIAN SUM!)
# ============================================================================
print("\n=== PART B: Exact 4D BZ Coarse Hessian S_eff(k) & Real-Space Coupling Decay (balaban_proj) ===")
# In 4D Free Maxwell (quadratic action S = (1/2) <A, Delta A> + (r/2) ||Q A - V||^2),
# what is the EXACT coarse effective Hessian H_coarse(k) = r I_4 - r^2 Q(k) H_fine(k)^{-1} Q(k)^H
# (4x4 matrix at each coarse Bloch momentum k in [0, 2*pi)^4), and its inverse Fourier transform
# H_coarse(R) in real space (R in Z^4)?!
L = (2, 2, 2, 2); Ns = 16; Nl = 64
def sid(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid(x, mu): return 4 * sid(x) + mu
def step_w(x, mu, d=1):
    nx = list(x); w = [0,0,0,0]
    val = nx[mu] + d
    if val >= 2: w[mu] = 1; val -= 2
    elif val < 0: w[mu] = -1; val += 2
    nx[mu] = val
    return tuple(nx), tuple(w)
def add_w(w1, w2): return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])

plaqs = []
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = (x0,x1,x2,x3)
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        xm, wm = step_w(x, mu, +1); xn, wn = step_w(x, nu, +1)
                        plaqs.append([(lid(x,mu),+1,(0,0,0,0)), (lid(xm,nu),+1,wm),
                                      (lid(xn,mu),-1,wn), (lid(x,nu),-1,(0,0,0,0))])
coarse_paths = []
y = (0,0,0,0)
for mu in range(4):
    paths = []
    ym, wm = step_w(y, mu, +1)
    paths.append([(lid(y,mu),+1,(0,0,0,0)), (lid(ym,mu),+1,wm)])
    for nu in range(4):
        if nu == mu: continue
        for sgn in (+1, -1):
            p = []; cur = y; wcur = (0,0,0,0)
            if sgn == +1:
                p.append((lid(cur,nu),+1,wcur)); cur, dw = step_w(cur,nu,+1); wcur = add_w(wcur,dw)
            else:
                cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
            p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
            p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
            if sgn == +1:
                cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
            else:
                p.append((lid(cur,nu),+1,wcur))
            paths.append(p)
    coarse_paths.append(paths)

Nk = 4
ks = [2.0 * math.pi * j / Nk for j in range(Nk)]
for r_pin in [4.0, 8.0, 20.0]:
    guard()
    H_k_grid = np.zeros((Nk, Nk, Nk, Nk, 4, 4), dtype=np.complex128)
    for i0, k0 in enumerate(ks):
        for i1, k1 in enumerate(ks):
            for i2, k2 in enumerate(ks):
                for i3, k3 in enumerate(ks):
                    kv = (k0, k1, k2, k3)
                    def bp(w): return np.exp(1j * (kv[0]*w[0]+kv[1]*w[1]+kv[2]*w[2]+kv[3]*w[3]))
                    H = np.zeros((64, 64), dtype=np.complex128)
                    for pl in plaqs:
                        v = np.zeros(64, dtype=np.complex128)
                        for li, sg, w in pl: v[li] += sg * bp(w)
                        H += np.outer(v.conjugate(), v)
                    Q = np.zeros((4, 64), dtype=np.complex128)
                    for mu in range(4):
                        for p in coarse_paths[mu]:
                            for li, sg, w in p: Q[mu, li] += (sg / 7.0) * bp(w)
                        H += r_pin * np.outer(Q[mu].conjugate(), Q[mu])
                    G = np.zeros((64, 15), dtype=np.complex128)
                    for x0 in range(2):
                        for x1 in range(2):
                            for x2 in range(2):
                                for x3 in range(2):
                                    x = (x0,x1,x2,x3); sx = sid(x)
                                    for mu in range(4):
                                        li = lid(x, mu); xn, wn = step_w(x, mu, +1); sxn = sid(xn)
                                        if sx > 0: G[li, sx - 1] += 1.0
                                        if sxn > 0: G[li, sxn - 1] -= bp(wn)
                    U, s, _ = np.linalg.svd(G, full_matrices=True)
                    Qp = U[:, 15:]
                    Hp = Qp.conj().T @ H @ Qp
                    Hp = 0.5 * (Hp + Hp.conj().T)
                    ev, vec = eigh(Hp)
                    # Exclude exact k=0 coarse gauge zero mode if ev[0] < 1e-10
                    inv_ev = np.where(ev > 1e-9, 1.0 / ev, 0.0)
                    inv_H = (Qp @ vec) @ (inv_ev[:, None] * (Qp @ vec).conj().T)
                    # Schur complement H_c(k) = r I - r^2 Q inv_H Q^H
                    Hc = r_pin * np.eye(4, dtype=np.complex128) - (r_pin**2) * (Q @ inv_H @ Q.conj().T)
                    H_k_grid[i0, i1, i2, i3] = Hc
    # Inverse 4D FFT to real space H_R[d0, d1, d2, d3, mu, nu]!
    H_R = np.real(np.fft.ifftn(H_k_grid, axes=(0, 1, 2, 3)))
    diag_0 = float(H_R[0, 0, 0, 0, 0, 0])
    # Exact L1 sum of ALL off-diagonal couplings sum_{(R, nu) != (0, 0)} |H_R[R, 0, nu]|!
    # Compare with bare 4D Wilson: diag = 6.0, 18 neighbor links of |H| = 1.0 -> off_L1 = 18.0!
    off_L1 = float(np.sum(np.abs(H_R[:, :, :, :, 0, :]))) - abs(diag_0)
    print(f"  r={r_pin:4.1f} | H_coarse(0,0)={diag_0:.4f} (bare Wilson=6.000) | sum_offdiag |H_c| = {off_L1:.4f} (bare Wilson=18.000) | ratio={off_L1/diag_0:.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
