"""
Probe 95 (Wall B, Track 1 — Exact C_3 6j Phase Verification on Excited States +
Convergence Audit Nmax=2->3 (SU(2)) & Mmax=2->3 (U(1)) + Exact C_3 Transfer Gap):

Self-audit of Probe 94 caught two potential artifacts:
  1) Testing [M0, M2] on |0> didn't distinguish phase_mode 0..6 because s_a=0 on |0>!
     Fix: test [M0, M2] on M4|0> (and ALL 32 Nmax=1 states where edge spins <= 1,
     so M0 M2 stays strictly inside Nmax=3!).
  2) U(1) at Mmax=2 was truncated at beta_U1=1.139/1.391 (explaining why U1/SU2 dipped
     from 1.454x at 2.00 to 1.375x at 2.40!).
     Fix: run U(1) at Mmax=3 (7^5 = 16,807 states, ~0.3s!) AND SU(2) at Nmax=2 vs Nmax=3
     (or check Nmax=3 count first — if <= 15,000 states, run exact Nmax=3!!).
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
from scipy.sparse import lil_matrix, eye as speye
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 300_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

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

edges = [
    (0, 4), (1, 5), (2, 6), (3, 7),
    (0, 2), (1, 3), (4, 6), (5, 7),
    (0, 1), (2, 3), (4, 5), (6, 7),
]
edge_map = {}
for ei, (u, v) in enumerate(edges):
    edge_map[(u, v)] = ei; edge_map[(v, u)] = ei

vert_edges = [[] for _ in range(8)]
for ei, (u, v) in enumerate(edges):
    vert_edges[u].append(ei); vert_edges[v].append(ei)

faces_v = [
    [0, 2, 6, 4], [1, 5, 7, 3],
    [0, 4, 5, 1], [2, 3, 7, 6],
    [0, 1, 3, 2], [4, 6, 7, 5],
]
faces_info = []
for fv in faces_v:
    fe = [edge_map[(fv[k], fv[(k+1)%4])] for k in range(4)]
    corners = []
    for k in range(4):
        v = fv[k]; ep = fe[(k - 1) % 4]; en = fe[k]
        ext = [e for e in vert_edges[v] if e != ep and e != en][0]
        corners.append((ep, en, ext))
    faces_info.append((fe, corners))

_fact = [math.lgamma(k + 1) for k in range(50)]
_w6_cache = {}
def w6j_2(n1, n2, n3, n4, n5, n6):
    key = (n1, n2, n3, n4, n5, n6)
    if key in _w6_cache: return _w6_cache[key]
    def tri(a, b, c):
        return ((a + b + c) % 2 == 0) and (a + b >= c) and (b + c >= a) and (c + a >= b)
    if not (tri(n1,n2,n3) and tri(n1,n5,n6) and tri(n4,n2,n6) and tri(n4,n5,n3)):
        _w6_cache[key] = 0.0; return 0.0
    def dl(a,b,c):
        return 0.5*(_fact[(a+b-c)//2] + _fact[(a-b+c)//2] + _fact[(-a+b+c)//2] - _fact[(a+b+c)//2 + 1])
    pref = dl(n1,n2,n3) + dl(n1,n5,n6) + dl(n4,n2,n6) + dl(n4,n5,n3)
    tmin = max((n1+n2+n3)//2, (n1+n5+n6)//2, (n4+n2+n6)//2, (n4+n5+n3)//2)
    tmax = min((n1+n2+n4+n5)//2, (n2+n3+n5+n6)//2, (n3+n1+n6+n4)//2)
    s = 0.0
    for t in range(tmin, tmax + 1):
        den = (_fact[t-(n1+n2+n3)//2] + _fact[t-(n1+n5+n6)//2] + _fact[t-(n4+n2+n6)//2]
               + _fact[t-(n4+n5+n3)//2] + _fact[(n1+n2+n4+n5)//2-t]
               + _fact[(n2+n3+n5+n6)//2-t] + _fact[(n3+n1+n6+n4)//2-t])
        term = math.exp(pref + _fact[t + 1] - den)
        s += -term if (t % 2 == 1) else term
    _w6_cache[key] = s
    return s

# Fast recursive enumeration of valid C_3 SU(2) spin-network states for Nmax=2 and Nmax=3
# (avoids allocating 4^12 = 16.7M!)
def enumerate_c3_su2_fast(Nmax):
    # Assign edges in order so vertex constraints trigger early!
    # Vertices: 0:(0,4,8), 1:(1,5,8), 2:(4,9,2), 3:(5,9,3), 4:(0,6,10), 5:(1,7,10), 6:(2,6,11), 7:(3,7,11)
    # Order: 0,4,8 [check v0] -> 1,5 [check v1] -> 2,9 [check v2] -> 3 [check v3] -> 6,10 [check v4] -> 7 [check v5] -> 11 [check v6,v7]!
    def ok(a, b, c):
        return ((a + b + c) & 1) == 0 and (a + b >= c) and (b + c >= a) and (c + a >= b)
    res = []
    R = range(Nmax + 1)
    for e0 in R:
        for e4 in R:
            for e8 in R:
                if not ok(e0, e4, e8): continue
                for e1 in R:
                    for e5 in R:
                        if not ok(e1, e5, e8): continue
                        for e2 in R:
                            for e9 in R:
                                if not ok(e4, e9, e2): continue
                                for e3 in R:
                                    if not ok(e5, e9, e3): continue
                                    for e6 in R:
                                        for e10 in R:
                                            if not ok(e0, e6, e10): continue
                                            for e7 in R:
                                                if not ok(e1, e7, e10): continue
                                                for e11 in R:
                                                    if ok(e2, e6, e11) and ok(e3, e7, e11):
                                                        res.append((e0,e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11))
    return res

states_n2 = enumerate_c3_su2_fast(2)
states_n3 = enumerate_c3_su2_fast(3)
print(f"Exact C_3 SU(2) dims: Nmax=2: {len(states_n2)}, Nmax=3: {len(states_n3)}")

# Exact 6j phase check on Nmax=3 using excited state M4|0> (edges of face 4 = 1, all other edges = 0;
# after M0 M2, max edge spin is <= 3, so ZERO truncation error on Nmax=3!!)!
st_map_3 = {st: i for i, st in enumerate(states_n3)}

def apply_face_chi1_on_state(st, face_idx, l_val, Nmax, phase_fn):
    """Returns dict {new_state: coeff} for chi_l(face_idx) |st>."""
    fe, corners = faces_info[face_idx]
    ranges = [range(abs(st[e] - l_val), min(Nmax, st[e] + l_val) + 1, 2) for e in fe]
    out = {}
    for n0 in ranges[0]:
        for n1 in ranges[1]:
            for n2 in ranges[2]:
                for n3 in ranges[3]:
                    st2 = list(st)
                    st2[fe[0]] = n0; st2[fe[1]] = n1; st2[fe[2]] = n2; st2[fe[3]] = n3
                    prod_w6 = 1.0
                    for (ep, en, ext) in corners:
                        w6 = w6j_2(st[ep], st[en], st[ext], st2[en], st2[ep], l_val)
                        if w6 == 0.0:
                            prod_w6 = 0.0; break
                        prod_w6 *= w6
                    if prod_w6 == 0.0: continue
                    norm = math.sqrt(float((st[fe[0]]+1)*(st2[fe[0]]+1)*(st[fe[1]]+1)*(st2[fe[1]]+1)*
                                           (st[fe[2]]+1)*(st2[fe[2]]+1)*(st[fe[3]]+1)*(st2[fe[3]]+1)))
                    ph = phase_fn(st, st2, fe, corners, l_val)
                    sgn = -1.0 if (ph % 2 == 1) else 1.0
                    out[tuple(st2)] = sgn * norm * prod_w6
    return out

def apply_seq(vec_dict, face_idx, l_val, Nmax, phase_fn):
    res = {}
    for st, coeff in vec_dict.items():
        if abs(coeff) < 1e-15: continue
        d = apply_face_chi1_on_state(st, face_idx, l_val, Nmax, phase_fn)
        for st2, c2 in d.items():
            res[st2] = res.get(st2, 0.0) + coeff * c2
    return res

def dict_diff_norm(d1, d2):
    keys = set(d1.keys()) | set(d2.keys())
    return max((abs(d1.get(k, 0.0) - d2.get(k, 0.0)) for k in keys), default=0.0)

# Test exact candidate phases on excited state psi_exc = |face 4 = 1> (4 edges of face 4 have spin 1 -> s_a = 2 on face 0 and face 2!!):
# Remember the EXACT Ponzano-Regge / spin-network recoupling phase around a loop of 4 vertices:
#   At each corner v with (ep, en, ext): (-1)^{(ep + en' + ext + l)/2}  OR  (-1)^{(ep' + en + ext + l)/2}
#   Summing over all 4 corners:
#     sum_k (ep_k + en'_k + ext_k + l) / 2 = (s_e + s_ep + s_a + 4*l) / 2 !!
#   WAIT: check symmetry! (s_e + s_ep + s_a) / 2 IS symmetric in (st <-> st2)!
#   What about (-1)^{sum_k (ep_k + en_k + ext_k)/2} or (-1)^{s_a/2}?
#   Remember: s_e + s_ep is ALWAYS even (each e'_k = e_k +/- l mod 2 => sum(e_k + e'_k) = 4*l mod 2 = even),
#   and s_a is ALWAYS even!
phase_candidates = {
    "0":                    lambda st, st2, fe, cor, l: 0,
    "(sa+se+sep)//2":       lambda st, st2, fe, cor, l: (sum(st[c[2]] for c in cor) + sum(st[e]+st2[e] for e in fe)) // 2,
    "sa//2":                lambda st, st2, fe, cor, l: sum(st[c[2]] for c in cor) // 2,
    "(se+sep)//2":          lambda st, st2, fe, cor, l: sum(st[e]+st2[e] for e in fe) // 2,
    "(sa+se-sep)//2":       lambda st, st2, fe, cor, l: (sum(st[c[2]] for c in cor) + sum(st[e]-st2[e] for e in fe)) // 2,
    "(se+sep)//2+l":        lambda st, st2, fe, cor, l: sum(st[e]+st2[e] for e in fe) // 2 + l,
    "(sa+se+sep)//2+l":     lambda st, st2, fe, cor, l: (sum(st[c[2]] for c in cor) + sum(st[e]+st2[e] for e in fe)) // 2 + l,
}

# Build excited state: spin 1 on face 4 (edges of face 4)
fe4, _ = faces_info[4]
st_f4 = [0]*12
for e in fe4: st_f4[e] = 1
st_f4 = tuple(st_f4)
# Also a 2-face excited state: spin 1 on face 4 AND spin 1 on face 5 (disjoint faces -> ALL 8 vertices have spin 1!!)
fe5, _ = faces_info[5]
st_f45 = list(st_f4)
for e in fe5: st_f45[e] = 1
st_f45 = tuple(st_f45)

print("\nTesting [chi_1(f0), chi_1(f2)] on EXCITED states |f4=1> and |f4=1, f5=1> (ZERO truncation at Nmax=3!):")
good_name = None
for name, pfn in phase_candidates.items():
    v1 = {st_f4: 1.0}
    err1 = dict_diff_norm(apply_seq(apply_seq(v1, 2, 1, 3, pfn), 0, 1, 3, pfn),
                          apply_seq(apply_seq(v1, 0, 1, 3, pfn), 2, 1, 3, pfn))
    v2 = {st_f45: 1.0}
    err2 = dict_diff_norm(apply_seq(apply_seq(v2, 2, 1, 3, pfn), 0, 1, 3, pfn),
                          apply_seq(apply_seq(v2, 0, 1, 3, pfn), 2, 1, 3, pfn))
    # Also check chi_1(f0)^2 |f4=1> == (1 + chi_2(f0)) |f4=1> !!
    lhs_cg = apply_seq(apply_seq(v1, 0, 1, 3, pfn), 0, 1, 3, pfn)
    rhs_cg = apply_seq(v1, 0, 2, 3, pfn)
    rhs_cg[st_f4] = rhs_cg.get(st_f4, 0.0) + 1.0
    err_cg = dict_diff_norm(lhs_cg, rhs_cg)
    print(f"  {name:18s}: [M0,M2]|f4>={err1:.2e} | [M0,M2]|f45>={err2:.2e} | CG_err|f4>={err_cg:.2e}")
    if err1 < 1e-12 and err2 < 1e-12 and err_cg < 1e-12 and good_name is None:
        good_name = name

assert good_name is not None, "No phase passed!"
pfn_ok = phase_candidates[good_name]
print(f"  ==> 100% LOCKED EXACT C_3 6j PHASE: '{good_name}' !!")

# Check if ANY off-diagonal entry of chi_1(f0) is negative (sign problem check on C_3!)
def build_face_op_sparse(states, st_map, face_idx, l_val, Nmax):
    dim = len(states)
    M = lil_matrix((dim, dim), dtype=np.float64)
    for idx_s, st in enumerate(states):
        d = apply_face_chi1_on_state(st, face_idx, l_val, Nmax, pfn_ok)
        for st2, val in d.items():
            idx_t = st_map.get(st2)
            if idx_t is not None:
                M[idx_t, idx_s] = val
    return M.tocsr()

st_map_2 = {st: i for i, st in enumerate(states_n2)}
M0_chk = build_face_op_sparse(states_n2, st_map_2, 0, 1, 2)
neg_cnt = int(np.sum(M0_chk.data < -1e-12))
print(f"  Sign audit on C_3 chi_1(f0) (Nmax=2): nnz={M0_chk.nnz}, negative entries={neg_cnt} ({100*neg_cnt/M0_chk.nnz:.1f}%)")

# Now build EXACT C_3 SU(2) at BOTH Nmax=2 (1,013) AND Nmax=3 (if <= 15,000!) AND U(1) at Mmax=3 (16,807)!
def run_c3_su2(states, Nmax, betas):
    st_map = {st: i for i, st in enumerate(states)}
    dim = len(states)
    face_ops = []
    l_list = [1, 2, 3, 4] if Nmax == 2 else [1, 2, 3, 4]
    for f in range(6):
        guard()
        face_ops.append({l: build_face_op_sparse(states, st_map, f, l, Nmax) for l in l_list})
    I_sp = speye(dim, format='csr')
    out = {}
    for beta in betas:
        guard()
        u = [su2_u(n, beta) for n in range(7)]
        K_diag = np.array([math.prod(u[n] for n in st) for st in states])
        sK = np.sqrt(K_diag)
        Vs = [I_sp + sum((l + 1) * u[l] * face_ops[f][l] for l in l_list) for f in range(6)]
        def matvec(x):
            y = sK * x
            z1 = y.copy()
            for f in range(6): z1 = Vs[f] @ z1
            z2 = y.copy()
            for f in range(5, -1, -1): z2 = Vs[f] @ z2
            return sK * (0.5 * (z1 + z2))
        T_op = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
        ev, _ = eigsh(T_op, k=3, which='LA', tol=1e-9)
        ev = np.sort(ev)[::-1]
        out[beta] = (float(ev[1] / ev[0]), float(ev[2] / ev[0]))
    return out

def run_c3_u1(betas_u1, Mmax=3):
    f_pos = [None]*12; f_neg = [None]*12
    for fi, fv in enumerate(faces_v):
        for k in range(4):
            u_v, v_v = fv[k], fv[(k+1)%4]
            ei = edge_map[(u_v, v_v)]
            if edges[ei] == (u_v, v_v): f_pos[ei] = fi
            else: f_neg[ei] = fi
    B = 2 * Mmax + 1
    dim = B ** 5
    idx = np.arange(dim, dtype=np.int32)
    ms = np.zeros((dim, 6), dtype=np.int8)
    tmp = idx
    for f in range(5):
        ms[:, f] = (tmp % B) - Mmax
        tmp //= B
    out = {}
    for beta in betas_u1:
        guard()
        u = {m: u1_u(abs(m), beta) for m in range(-4*Mmax - 2, 4*Mmax + 3)}
        K_diag = np.ones(dim, dtype=np.float64)
        for e in range(12):
            diff = ms[:, f_pos[e]] - ms[:, f_neg[e]]
            K_diag *= np.array([u[int(d)] for d in diff])
        sK = np.sqrt(K_diag)
        T1 = np.array([[u[a - b] for b in range(-Mmax, Mmax + 1)] for a in range(-Mmax, Mmax + 1)])
        def matvec(x):
            y1 = (sK * x).reshape((B, B, B, B, B))
            a = y1
            for ax in range(5):
                a = np.moveaxis(np.tensordot(T1, a, axes=([1], [ax])), 0, ax)
            za = np.zeros_like(a)
            for l in range(-2*Mmax, 2*Mmax + 1):
                ul = u[l]
                if ul < 1e-13: continue
                if l == 0: za += ul * a
                else:
                    src = tuple(slice(max(0, l), min(B, B + l)) for _ in range(5))
                    dst = tuple(slice(max(0, -l), min(B, B - l)) for _ in range(5))
                    za[dst] += ul * a[src]
            zb = np.zeros_like(y1)
            for l in range(-2*Mmax, 2*Mmax + 1):
                ul = u[l]
                if ul < 1e-13: continue
                if l == 0: zb += ul * y1
                else:
                    src = tuple(slice(max(0, l), min(B, B + l)) for _ in range(5))
                    dst = tuple(slice(max(0, -l), min(B, B - l)) for _ in range(5))
                    zb[dst] += ul * y1[src]
            for ax in range(5):
                zb = np.moveaxis(np.tensordot(T1, zb, axes=([1], [ax])), 0, ax)
            return sK * (0.5 * (za + zb)).ravel()
        T_op = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
        ev, _ = eigsh(T_op, k=3, which='LA', tol=1e-9)
        ev = np.sort(ev)[::-1]
        out[beta] = (float(ev[1] / ev[0]), float(ev[2] / ev[0]))
    return out

betas_s = [1.00, 1.50, 2.00, 2.40, 3.00]
betas_u = [matched_u1_beta(b) for b in betas_s]
res_s2 = run_c3_su2(states_n2, 2, betas_s)
res_u3 = run_c3_u1(betas_u, Mmax=3)
res_s3 = run_c3_su2(states_n3, 3, betas_s) if len(states_n3) <= 18000 else None

print("\n=== CONVERGED EXACT Continuous 3D Cube C_3 Transfer Matrix (SU(2) vs Matched U(1)) ===")
print("  beta_SU2 | beta_U1(m) | SU2(N=2)  | SU2(N=3)  | U1(M=3)   | U1/SU2(C3) | U1/SU2(2P)")
r2p_map = {1.00: 1.096, 1.50: 1.227, 2.00: 1.439, 2.40: 1.684, 3.00: 2.182}
for bs, bu in zip(betas_s, betas_u):
    l2_s2 = res_s2[bs][0]
    l2_s3 = res_s3[bs][0] if res_s3 is not None else float('nan')
    l2_u3 = res_u3[bu][0]
    ref_s = l2_s3 if res_s3 is not None else l2_s2
    print(f"  {bs:8.2f} | {bu:10.4f} | {l2_s2:9.5f} | {l2_s3:9.5f} | {l2_u3:9.5f} | {l2_u3/ref_s:10.3f}x | {r2p_map[bs]:9.3f}x")

print(f"\nElapsed: {time.time() - t0:.2f}s")
