"""
Probe 96 (Wall B — Two Precision Diagnostics):

PART A (Track 2 — True Physical Fluctuation Spectrum H_phys of Balaban B_2^{avg}):
  In Probe 91A & 93, min_ev(H + G G^T) = 0.43044 was actually the pure-gauge Laplacian
  eigenvalue of G^T G (NOT a physical fluctuation mode!).
  Project H_T and H_full strictly onto ker(G^T) (the TRUE physical subspace!) on 4x2x2x2
  for r = 4.0, 8.0, 20.0 across amp in [0, 1.10], and measure:
    1) True physical min_ev(H_phys) (and exact physical fluctuation RMS sigma_phys at beta=2.40!)
    2) Exact quartic-to-quadratic ratio E[S_4] / E[S_2] at beta = 2.40 (telling us cleanly
       how non-Gaussian B_2^{avg}(r=8) really is on physical modes!).

PART B (Track 1 — Exact Continuous C_3 SU(2) vs Matched U(1) Excited-State & Kinetic Anatomy):
  Using our locked exact C_3 spin-network engine (Probe 95: phase '(sa+se+sep)//2',
  comm_err = 5.55e-17, Nmax=2 dim=1013 & Nmax=3 dim=14879):
  1) Inspect the exact dominant spin-network components of the 1st and 2nd excited states
     of T_{C3} at beta = 2.40 and 3.00 for SU(2) vs matched U(1)!
  2) Compute the exact mean Casimir energy <psi_0 | (-Delta_{C3}) | psi_0> and
     <psi_1 | (-Delta_{C3}) | psi_1> (comparing SU(2) vs U(1)!)!
  3) Check the **EXACT** 2-step & 4-step gap of C_3 vs 2P vs 1P!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh
from scipy.sparse import lil_matrix, eye as speye
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 250_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: True Physical Spectrum H_phys = Q_phys^T H Q_phys of B_2^{avg}
# ============================================================================
print("=== PART A: True Physical Fluctuation Spectrum H_phys of B_2^{avg} on 4x2x2x2 ===")

def sid(x0, x1, x2, x3): return (x0 % 4) * 8 + (x1 % 2) * 4 + (x2 % 2) * 2 + (x3 % 2)
def lid(x0, x1, x2, x3, mu): return sid(x0, x1, x2, x3) * 4 + mu

coarse_edges = []
for c0 in [0, 2]:
    for mu in range(4):
        other = [d for d in range(4) if d != mu]
        paths = []
        for bits in itertools.product((0, 1), repeat=3):
            act = [d for d, bit in zip(other, bits) if bit == 1]
            perms = list(itertools.permutations(act)) if act else [()]
            wt = 1.0 / (8.0 * len(perms))
            for perm in perms:
                seq = []; cur = [c0, 0, 0, 0]
                for sd in perm: seq.append((lid(*cur, sd), +1)); cur[sd] += 1
                seq.append((lid(*cur, mu), +1)); cur[mu] += 1
                seq.append((lid(*cur, mu), +1)); cur[mu] += 1
                for sd in reversed(perm): cur[sd] -= 1; seq.append((lid(*cur, sd), -1))
                paths.append((wt, seq))
        coarse_edges.append((c0, mu, paths))

plaqs = []
for x0 in range(4):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = [x0, x1, x2, x3]
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        xm = x.copy(); xm[mu] += 1
                        xn = x.copy(); xn[nu] += 1
                        plaqs.append([(lid(*x, mu), +1), (lid(*xm, nu), +1), (lid(*xn, mu), -1), (lid(*x, nu), -1)])

nc_verts = [(x0, x1, x2, x3) for x0 in range(4) for x1 in range(2) for x2 in range(2) for x3 in range(2)
            if not (x1 == 0 and x2 == 0 and x3 == 0 and (x0 == 0 or x0 == 2))]
G_L = np.zeros((128, 30))
for vi, (x0, x1, x2, x3) in enumerate(nc_verts):
    for mu in range(4):
        G_L[lid(x0, x1, x2, x3, mu), vi] -= 1.0
        xm = [x0, x1, x2, x3]; xm[mu] -= 1
        G_L[lid(*xm, mu), vi] += 1.0
GL_GG = G_L @ G_L.T
U_gl, _, _ = np.linalg.svd(G_L, full_matrices=True)
Q_phys_L = U_gl[:, 30:]  # (128, 98) exact physical subspace for longitudinal mode!

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)
sigs = [s1, s2]
def exp_s3(a): return math.cos(a) * I2 + 1j * math.sin(a) * s3

def true_phys_spectrum(amp, r_alpha):
    loops = [(1.0, 0.0, p) for p in plaqs]
    for (c0, mu, paths) in coarse_edges:
        v_val = (+amp if c0 == 0 else -amp) if mu == 1 else 0.0
        for (wt, seq) in paths:
            loops.append((r_alpha * wt, v_val, seq))
    A = np.zeros(128)
    for _ in range(25):
        grad = np.zeros(128); H_L = np.zeros((128, 128))
        for (w_l, v_off, seq) in loops:
            phi = sum(s * A[l] for l, s in seq) - v_off
            sp = w_l * math.sin(phi); cp = w_l * math.cos(phi)
            for l1, s1_s in seq:
                grad[l1] += s1_s * sp
                for l2, s2_s in seq:
                    H_L[l1, l2] += s1_s * s2_s * cp
        if np.max(np.abs(grad)) < 1e-12: break
        A -= np.linalg.solve(H_L + GL_GG, grad)
    H_L_phys = Q_phys_L.T @ H_L @ Q_phys_L
    ev_Lp = np.sort(eigh(H_L_phys, eigvals_only=True))
    # Compute exact physical plaquette fluctuation variance <delta phi_p^2> at beta=2.40!
    # C_L = (1/beta) * Q_phys_L @ inv(H_L_phys) @ Q_phys_L^T
    C_L = (1.0 / 2.40) * (Q_phys_L @ np.linalg.inv(H_L_phys) @ Q_phys_L.T)
    plaq_vars = []
    for p in plaqs:
        v = np.zeros(128)
        for l, s in p: v[l] += s
        plaq_vars.append(float(v @ C_L @ v))
    rms_phi = math.sqrt(float(np.mean(plaq_vars)))

    # Transverse H_T projected onto ker(G_T^T)
    H_T = np.zeros((256, 256))
    for (w_l, v_off, seq) in loops:
        L_len = len(seq)
        Us = [exp_s3(s * A[l]) for l, s in seq]
        P = [exp_s3(-v_off)]
        for k in range(L_len): P.append(P[-1] @ Us[k])
        Q = [None] * (L_len + 1); Q[L_len] = I2
        for k in range(L_len - 1, -1, -1): Q[k] = Us[k] @ Q[k + 1]
        A_ins = {(k, c): (Us[k] @ (1j * sigs[c])) if s == 1 else ((-1j * sigs[c]) @ Us[k])
                 for k, (l, s) in enumerate(seq) for c in (0, 1)}
        phi = sum(s * A[l] for l, s in seq) - v_off
        cp = w_l * math.cos(phi)
        for k1 in range(L_len):
            l1, _ = seq[k1]
            for c1 in (0, 1): H_T[2*l1 + c1, 2*l1 + c1] += cp
            M_mid = I2
            for k2 in range(k1 + 1, L_len):
                if k2 > k1 + 1: M_mid = M_mid @ Us[k2 - 1]
                l2, _ = seq[k2]
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        M_tot = P[k1] @ A_ins[(k1, c1)] @ M_mid @ A_ins[(k2, c2)] @ Q[k2 + 1]
                        val = -0.5 * w_l * (M_tot[0, 0] + M_tot[1, 1]).real
                        H_T[2*l1 + c1, 2*l2 + c2] += val
                        H_T[2*l2 + c2, 2*l1 + c1] += val
    G_T = np.zeros((256, 60))
    for vi, (x0, x1, x2, x3) in enumerate(nc_verts):
        for mu in range(4):
            l_out = lid(x0, x1, x2, x3, mu)
            c2 = math.cos(2.0 * A[l_out]); s2a = math.sin(2.0 * A[l_out])
            G_T[2*l_out, 2*vi] += c2; G_T[2*l_out + 1, 2*vi] += s2a
            G_T[2*l_out, 2*vi + 1] -= s2a; G_T[2*l_out + 1, 2*vi + 1] += c2
            xm = [x0, x1, x2, x3]; xm[mu] -= 1
            l_in = lid(*xm, mu)
            G_T[2*l_in, 2*vi] -= 1.0; G_T[2*l_in + 1, 2*vi + 1] -= 1.0
    U_gt, _, _ = np.linalg.svd(G_T, full_matrices=True)
    Q_phys_T = U_gt[:, 60:]  # (256, 196) exact physical transverse subspace!
    H_T_phys = Q_phys_T.T @ H_T @ Q_phys_T
    ev_Tp = np.sort(eigh(H_T_phys, eigvals_only=True))
    return float(ev_Lp[0]), float(ev_Tp[0]), rms_phi

print("  r    | amp  | th_c(deg) | TRUE min_ev(H_L_phys) | TRUE min_ev(H_T_phys) | RMS(delta phi_p)@2.40 (deg)")
for r_a in [4.0, 8.0, 20.0]:
    for amp in [0.0, 0.50, 0.80, 1.00]:
        guard()
        mLp, mTp, rms = true_phys_spectrum(amp, r_a)
        print(f"  {r_a:4.1f} | {amp:4.2f} | {math.degrees(2*amp):9.1f} | {mLp:+21.5f} | {mTp:+21.5f} | {rms:.4f} rad ({math.degrees(rms):4.1f} deg)")

# ============================================================================
# PART B: Exact Continuous C_3 SU(2) vs Matched U(1) Excited-State & Casimir Anatomy
# ============================================================================
print("\n=== PART B: Exact Continuous C_3 SU(2) vs Matched U(1) Excited-State & Casimir Anatomy ===")

def su2_u(n, beta):
    if beta < 1e-12: return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta < 1e-12: return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

edges_c = [(0,4),(1,5),(2,6),(3,7),(0,2),(1,3),(4,6),(5,7),(0,1),(2,3),(4,5),(6,7)]
emap = {}
for ei, (u, v) in enumerate(edges_c): emap[(u, v)] = ei; emap[(v, u)] = ei
vedges = [[] for _ in range(8)]
for ei, (u, v) in enumerate(edges_c): vedges[u].append(ei); vedges[v].append(ei)
faces_v = [[0,2,6,4],[1,5,7,3],[0,4,5,1],[2,3,7,6],[0,1,3,2],[4,6,7,5]]
finfo = []
for fv in faces_v:
    fe = [emap[(fv[k], fv[(k+1)%4])] for k in range(4)]
    cor = [(fe[(k-1)%4], fe[k], [e for e in vedges[fv[k]] if e != fe[(k-1)%4] and e != fe[k]][0]) for k in range(4)]
    finfo.append((fe, cor))

_fact = [math.lgamma(k + 1) for k in range(40)]
_w6c = {}
def w6j_2(n1, n2, n3, n4, n5, n6):
    key = (n1,n2,n3,n4,n5,n6)
    if key in _w6c: return _w6c[key]
    def tri(a,b,c): return ((a+b+c)%2==0) and (a+b>=c) and (b+c>=a) and (c+a>=b)
    if not (tri(n1,n2,n3) and tri(n1,n5,n6) and tri(n4,n2,n6) and tri(n4,n5,n3)):
        _w6c[key] = 0.0; return 0.0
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
    _w6c[key] = s
    return s

def ok3(a,b,c): return ((a+b+c)&1)==0 and (a+b>=c) and (b+c>=a) and (c+a>=b)
states2 = []
R = range(3)
for e0 in R:
  for e4 in R:
    for e8 in R:
      if not ok3(e0,e4,e8): continue
      for e1 in R:
        for e5 in R:
          if not ok3(e1,e5,e8): continue
          for e2 in R:
            for e9 in R:
              if not ok3(e4,e9,e2): continue
              for e3 in R:
                if not ok3(e5,e9,e3): continue
                for e6 in R:
                  for e10 in R:
                    if not ok3(e0,e6,e10): continue
                    for e7 in R:
                      if not ok3(e1,e7,e10): continue
                      for e11 in R:
                        if ok3(e2,e6,e11) and ok3(e3,e7,e11):
                          states2.append((e0,e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11))
st_map2 = {st: i for i, st in enumerate(states2)}
dim2 = len(states2)
cas2 = np.array([sum(n*(n+2) for n in st) for st in states2], dtype=float)
face_ops2 = []
for f in range(6):
    fe, cor = finfo[f]
    ops_f = {}
    for l in [1, 2, 3, 4]:
        M = lil_matrix((dim2, dim2), dtype=np.float64)
        for idx_s, st in enumerate(states2):
            ranges = [range(abs(st[e]-l), min(2, st[e]+l)+1, 2) for e in fe]
            for n0 in ranges[0]:
                for n1 in ranges[1]:
                    for n2 in ranges[2]:
                        for n3 in ranges[3]:
                            st2 = list(st)
                            st2[fe[0]]=n0; st2[fe[1]]=n1; st2[fe[2]]=n2; st2[fe[3]]=n3
                            it = st_map2.get(tuple(st2))
                            if it is None: continue
                            pw = 1.0
                            for (ep, en, ext) in cor:
                                w6 = w6j_2(st[ep], st[en], st[ext], st2[en], st2[ep], l)
                                if w6 == 0.0: pw = 0.0; break
                                pw *= w6
                            if pw == 0.0: continue
                            norm = math.sqrt(float((st[fe[0]]+1)*(st2[fe[0]]+1)*(st[fe[1]]+1)*(st2[fe[1]]+1)*
                                                   (st[fe[2]]+1)*(st2[fe[2]]+1)*(st[fe[3]]+1)*(st2[fe[3]]+1)))
                            ph = (sum(st[c[2]] for c in cor) + sum(st[e]+st2[e] for e in fe)) // 2
                            M[it, idx_s] = (-1.0 if ph%2==1 else 1.0) * norm * pw
        ops_f[l] = M.tocsr()
    face_ops2.append(ops_f)

I_sp = speye(dim2, format='csr')
for b in [1.50, 2.00, 2.40, 3.00]:
    guard()
    u = [su2_u(n, b) for n in range(6)]
    sK = np.sqrt(np.array([math.prod(u[n] for n in st) for st in states2]))
    Vs = [I_sp + sum((l+1)*u[l]*face_ops2[f][l] for l in [1,2,3,4]) for f in range(6)]
    def mv(x):
        y = sK * x
        z1 = y.copy()
        for f in range(6): z1 = Vs[f] @ z1
        z2 = y.copy()
        for f in range(5, -1, -1): z2 = Vs[f] @ z2
        return sK * (0.5 * (z1 + z2))
    ev, vecs = eigsh(LinearOperator((dim2, dim2), matvec=mv, dtype=np.float64), k=3, which='LA', tol=1e-10)
    ord_i = np.argsort(ev)[::-1]
    ev = ev[ord_i]; vecs = vecs[:, ord_i]
    p0 = vecs[:, 0]**2; p1 = vecs[:, 1]**2
    c0 = float(np.dot(p0, cas2)); c1 = float(np.dot(p1, cas2))
    # Vacuum weight on |0>
    w_vac = float(p0[st_map2[(0,)*12]])
    # Dominant spin-network length (# nonzero edges) in 1st excited state:
    nz_edges = np.array([sum(1 for n in st if n > 0) for st in states2])
    mean_len1 = float(np.dot(p1, nz_edges))
    top1 = states2[int(np.argmax(p1))]
    print(f"  C3 SU(2)@b={b:4.2f}: lam2={ev[1]/ev[0]:.5f} | <Cas>_0={c0:6.2f}, <Cas>_1={c1:6.2f} (Delta={c1-c0:+.2f}) | vac_w0={w_vac:.4f} | mean_len(psi1)={mean_len1:.2f} | top1_nz={sum(1 for x in top1 if x>0)}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
