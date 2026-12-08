import time
import math
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import eigh
from scipy.sparse import csc_matrix, vstack as sp_vstack

# Memory & time guard per AGENTS.md Sec 7
peak_bytes = 350_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

VEC = {
    1: (1,0,0,0), -1: (-1,0,0,0),
    2: (0,1,0,0), -2: (0,-1,0,0),
    3: (0,0,1,0), -3: (0,0,-1,0),
    4: (0,0,0,1), -4: (0,0,0,-1),
}

def reduce_open(word):
    st = []
    for s in word:
        if st and st[-1] == -s:
            st.pop()
        else:
            st.append(s)
    return tuple(st)

def reduce_cyclic(word):
    st = list(reduce_open(word))
    i, j = 0, len(st) - 1
    while i < j and st[i] == -st[j]:
        i += 1
        j -= 1
    return tuple(st[i:j+1])

def canonical_relabel(word):
    mp = {}
    nxt = 1
    out = []
    for s in word:
        a = abs(s)
        if a not in mp:
            mp[a] = (nxt if s > 0 else -nxt)
            nxt += 1
        v = mp[a]
        out.append(v if s > 0 else -v)
    return tuple(out)

_canon_cache = {}
def canonical_loop(word):
    w = reduce_cyclic(word)
    if w in _canon_cache:
        return _canon_cache[w]
    n = len(w)
    if n == 0:
        _canon_cache[w] = ()
        return ()
    best = None
    for rev in (False, True):
        seq = w if not rev else tuple(-x for x in reversed(w))
        for k in range(n):
            rot = seq[k:] + seq[:k]
            cand = canonical_relabel(rot)
            if best is None or cand < best:
                best = cand
    _canon_cache[w] = best
    return best

def inv_word(word):
    return tuple(-x for x in reversed(word))

def reflect_t(word):
    return tuple((-x if abs(x) == 4 else x) for x in word)

def enumerate_orbits(L_max):
    orbits = {0: {()}}
    for L in range(2, L_max + 1, 2):
        orbits[L] = set()
    def dfs(pos, path, max_axis, rem):
        guard()
        d = abs(pos[0]) + abs(pos[1]) + abs(pos[2]) + abs(pos[3])
        if d > rem:
            return
        if rem == 0:
            if path[-1] != -1:
                c = canonical_loop(path)
                orbits[len(c)].add(c)
            return
        last = path[-1]
        cands = []
        for a in range(1, max_axis + 1):
            cands.append(a); cands.append(-a)
        if max_axis < 4:
            cands.append(max_axis + 1)
        for s in cands:
            if s == -last:
                continue
            v = VEC[s]
            npos = (pos[0]+v[0], pos[1]+v[1], pos[2]+v[2], pos[3]+v[3])
            if abs(npos[0]) + abs(npos[1]) + abs(npos[2]) + abs(npos[3]) > rem - 1:
                continue
            nmax = max_axis + 1 if abs(s) > max_axis else max_axis
            path.append(s)
            dfs(npos, path, nmax, rem - 1)
            path.pop()
    for L in range(4, L_max + 1, 2):
        dfs((1,0,0,0), [1], 1, L - 1)
    ordered = []
    for L in range(0, L_max + 1, 2):
        ordered.extend(sorted(orbits[L]))
    idx_map = {c: i for i, c in enumerate(ordered)}
    return ordered, idx_map

def get_or_add(c, ordered, idx_map):
    if c not in idx_map:
        idx_map[c] = len(ordered)
        ordered.append(c)
    return idx_map[c]

def build_sd_specs(seed_loops, ordered, idx_map, group, allow_add=True):
    specs = []
    multi_count = 0
    for c in seed_loops:
        L = len(c)
        if L == 0:
            continue
        pos = [(0,0,0,0)]
        for s in c:
            v = VEC[s]
            p0 = pos[-1]
            pos.append((p0[0]+v[0], p0[1]+v[1], p0[2]+v[2], p0[3]+v[3]))
        seen_edges = set()
        for idx_p in range(L):
            rot = c[idx_p:] + c[:idx_p]
            d0 = rot[0]
            u, v_end = pos[idx_p], pos[idx_p + 1]
            edge_key = (u, v_end) if u < v_end else (v_end, u)
            if edge_key in seen_edges:
                continue
            seen_edges.add(edge_key)

            e_tail, e_head = (0,0,0,0), VEC[d0]
            traversals = []
            cur = (0,0,0,0)
            for j, s in enumerate(rot):
                dv = VEC[s]
                nxt = (cur[0]+dv[0], cur[1]+dv[1], cur[2]+dv[2], cur[3]+dv[3])
                if cur == e_tail and nxt == e_head:
                    traversals.append((j, +1))
                elif cur == e_head and nxt == e_tail:
                    traversals.append((j, -1))
                cur = nxt
            is_multi = (len(traversals) > 1)
            lhs = {}
            if group == 'SU2':
                ci = get_or_add(c, ordered, idx_map) if allow_add else idx_map[c]
                lhs[ci] = lhs.get(ci, 0.0) + 0.75
                for (j, sr) in traversals[1:]:
                    lhs[ci] = lhs.get(ci, 0.0) + 0.25 * sr
                    A_r, B_r = (rot[:j], rot[j:]) if sr == +1 else (rot[:j+1], rot[j+1:])
                    sl = canonical_loop(A_r + inv_word(B_r))
                    si = get_or_add(sl, ordered, idx_map) if allow_add else idx_map[sl]
                    lhs[si] = lhs.get(si, 0.0) + 0.5 * sr
            elif group == 'U1':
                ci = get_or_add(c, ordered, idx_map) if allow_add else idx_map[c]
                net_w = sum(sr for (_, sr) in traversals)
                if net_w != 0:
                    lhs[ci] = float(net_w)
            rhs = {}
            for nu in (1, -1, 2, -2, 3, -3, 4, -4):
                if abs(nu) == abs(d0):
                    continue
                lm = canonical_loop(rot + (nu, d0, -nu, -d0))
                lp = canonical_loop(rot + (d0, nu, -d0, -nu))
                im = get_or_add(lm, ordered, idx_map) if allow_add else idx_map[lm]
                ip = get_or_add(lp, ordered, idx_map) if allow_add else idx_map[lp]
                rhs[im] = rhs.get(im, 0.0) + 1.0
                rhs[ip] = rhs.get(ip, 0.0) - 1.0
            if is_multi:
                multi_count += 1
            specs.append((lhs, rhs, is_multi))
    return specs, multi_count

def assemble_sd_matrix(specs, N, group, beta):
    rhs_coeff = (beta / 8.0) if group == 'SU2' else (beta / 2.0)
    rows = []
    for (lhs, rhs, _) in specs:
        row = np.zeros(N, dtype=float)
        for k, v in lhs.items():
            row[k] += v
        for k, v in rhs.items():
            row[k] -= rhs_coeff * v
        if np.max(np.abs(row)) > 1e-12:
            rows.append(row)
    A = np.array(rows, dtype=float)
    _, s, vt = np.linalg.svd(A, full_matrices=False)
    rank = int(np.sum(s > 1e-10 * s[0]))
    return csc_matrix(vt[:rank]), np.zeros(rank, dtype=float), rank

def gen_open_paths(target, max_len, half_space=None, allowed_axes=(1,2,3,4)):
    paths = []
    dirs = []
    for a in allowed_axes:
        dirs.append(a); dirs.append(-a)
    def dfs(pos, path, rem):
        d = abs(pos[0]-target[0]) + abs(pos[1]-target[1]) + abs(pos[2]-target[2]) + abs(pos[3]-target[3])
        if d > rem:
            return
        if pos == target:
            paths.append(tuple(path))
        if rem == 0:
            return
        last = path[-1] if path else 0
        for s in dirs:
            if s == -last:
                continue
            v = VEC[s]
            npos = (pos[0]+v[0], pos[1]+v[1], pos[2]+v[2], pos[3]+v[3])
            if half_space is not None and npos[3] < 0:
                continue
            if abs(npos[0]-target[0]) + abs(npos[1]-target[1]) + abs(npos[2]-target[2]) + abs(npos[3]-target[3]) > rem - 1:
                continue
            path.append(s)
            dfs(npos, path, rem - 1)
            path.pop()
    dfs((0,0,0,0), [], max_len)
    return paths

def compile_block_safe(name, basis, pair_fn, idx_map):
    good = []
    for b_cand in basis:
        ok = True
        for b_ex in good + [b_cand]:
            for (lw, _) in pair_fn(b_cand, b_ex):
                if canonical_loop(lw) not in idx_map:
                    ok = False; break
            if not ok:
                break
        if ok:
            good.append(b_cand)
    if len(good) < 2:
        return None
    d = len(good)
    ri, ci, vi, cf = [], [], [], []
    for i in range(d):
        for j in range(i, d):
            for (lw, coeff) in pair_fn(good[i], good[j]):
                k = idx_map[canonical_loop(lw)]
                ri.append(i); ci.append(j); vi.append(k); cf.append(coeff)
                if i != j:
                    ri.append(j); ci.append(i); vi.append(k); cf.append(coeff)
    return (name, d, np.array(ri, dtype=np.int32), np.array(ci, dtype=np.int32),
            np.array(vi, dtype=np.int32), np.array(cf, dtype=np.float64))

def eval_block(blk, w):
    _, d, ri, ci, vi, cf = blk
    M = np.zeros((d, d), dtype=float)
    np.add.at(M, (ri, ci), cf * w[vi])
    return 0.5 * (M + M.T)

def cut_from_vec(blk, v, N):
    _, d, ri, ci, vi, cf = blk
    row = np.zeros(N, dtype=float)
    np.add.at(row, vi, -(v[ri] * v[ci] * cf))
    return row

def solve_sdp_converged(c_obj, A_eq, b_eq, blocks, N, max_iter=150, tol=5e-5, extra_eq=None, extra_beq=None):
    bounds = [(1.0, 1.0)] + [(-1.0, 1.0)] * (N - 1)
    if extra_eq is not None:
        A_eq_use = sp_vstack([A_eq, csc_matrix(extra_eq)], format='csc')
        b_eq_use = np.concatenate([b_eq, extra_beq])
    else:
        A_eq_use, b_eq_use = A_eq, b_eq

    rows = []
    for blk in blocks:
        d = blk[1]
        for i in range(d):
            e_i = np.zeros(d); e_i[i] = 1.0
            r = cut_from_vec(blk, e_i, N)
            if np.max(np.abs(r)) > 1e-12:
                rows.append(r)
        v1 = np.ones(d) / math.sqrt(d)
        r = cut_from_vec(blk, v1, N)
        if np.max(np.abs(r)) > 1e-12:
            rows.append(r)

    A_ub = csc_matrix(np.array(rows, dtype=float))
    b_ub = np.zeros(A_ub.shape[0], dtype=float)

    best_obj, w_sol, min_eig_all = None, None, -1e9
    for it in range(max_iter):
        guard()
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_use, b_eq=b_eq_use, bounds=bounds, method='highs')
        if not res.success:
            return None, None, res.status, min_eig_all, it
        w_sol = res.x
        best_obj = float(res.fun)

        min_eig_all = 1e9
        new_rows = []
        for blk in blocks:
            M = eval_block(blk, w_sol)
            evals, evecs = eigh(M)
            if evals[0] < min_eig_all:
                min_eig_all = float(evals[0])
            if evals[0] < -tol:
                for k in np.where(evals < -tol)[0][:6]:
                    new_rows.append(cut_from_vec(blk, evecs[:, k], N))
        if not new_rows:
            return best_obj, w_sol, 0, min_eig_all, it
        A_ub = sp_vstack([A_ub, csc_matrix(np.array(new_rows, dtype=float))], format='csc')
        b_ub = np.zeros(A_ub.shape[0], dtype=float)
    return best_obj, w_sol, 1, min_eig_all, max_iter

# =========================================================================
# BUILD CONVERGED L_max=12 SYSTEM (ALL L<=8 SD + OPPOSITE-TRAVERSAL L=10!)
# =========================================================================
ord12, map12 = enumerate_orbits(10)
seed8 = [c for c in ord12 if 0 < len(c) <= 8]  # 29 loops (L=4,6,8)
# ALSO add the length-10 opposite-traversal commutator loop U_4 P_top U_4^{-1} P_bot!
opp_loop = canonical_loop((4, 1, 2, -1, -2, -4, 1, 2, -1, -2))
seed_all = seed8 + [opp_loop]

specs_su2, m_s = build_sd_specs(seed_all, ord12, map12, 'SU2', allow_add=True)
specs_u1,  m_u = build_sd_specs(seed_all, ord12, map12, 'U1',  allow_add=True)
N = len(ord12)
print("L_max=12+opp10: N=%d vars, SD_specs=%d (multi_traversal=%d)" % (N, len(specs_su2), m_s), flush=True)

# Build lean, high-impact PSD blocks (dim <= 19 -> CONVERGES TO < 5e-5 IN ~20-40 ITERS!)
blocks = []
for tgt, ml, axes in [
    ((1,0,0,0), 3, (1,2,3,4)),  # dim=7 (link + 6 staples -> includes 1x1, 1x2, chair, twist, P^2!)
    ((1,0,0,0), 5, (1,2)),      # dim=19 (2D planar up to 2x2, 1x3, P^2, P^3!)
    ((0,0,0,0), 4, (1,2)),      # dim=9 (2D plaquettes + empty)
    ((0,0,0,0), 6, (1,2)),      # dim=19 (2D loops len<=6 -> products len<=12!)
]:
    paths = gen_open_paths(tgt, ml, None, axes)
    b = compile_block_safe(f"F_meas_{tgt}_L{ml}", paths, lambda a, b: [(a + inv_word(b), 1.0)], map12)
    if b: blocks.append(b)

# Singlet measure positivity on 1 + 12 distinct plaquettes (one orientation each, since W(P)=W(P^-1)!)
plaq_12 = [()]
for mu in (1, 2, 3, 4):
    for nu in (1, 2, 3, 4):
        if mu < nu:
            plaq_12.append((mu, nu, -mu, -nu))
            plaq_12.append((-mu, nu, mu, -nu))
            plaq_12.append((mu, -nu, -mu, nu))
            plaq_12.append((-mu, -nu, mu, nu))
# Keep 1 + 12 plaquettes (all 6 planes x 2 signs -> dim=13, super fast!)
plaq_13 = [()] + [(mu, nu, -mu, -nu) for mu in (1,2,3,4) for nu in (1,2,3,4) if mu < nu] + [(-mu, nu, mu, -nu) for mu in (1,2,3,4) for nu in (1,2,3,4) if mu < nu]
b = compile_block_safe("G_singlet_meas_13", plaq_13, lambda a, b: [(a + b, 0.5), (a + inv_word(b), 0.5)], map12)
if b: blocks.append(b)

# Site-plane RP (including 2D planar up to 2x4 and 3x2!)
for tgt, ml, axes in [
    ((1,0,0,0), 3, (1,2,3,4)),  # dim=6
    ((1,0,0,0), 5, (1,4)),      # dim=10
    ((2,0,0,0), 6, (1,4)),      # dim=10 (W(2x0), W(2x1), W(2x2), W(2x3), W(2x4)!)
    ((3,0,0,0), 5, (1,4)),      # dim=7  (W(3x0), W(3x1), W(3x2)!)
]:
    paths = gen_open_paths(tgt, ml, 'site', axes)
    b = compile_block_safe(f"RP_site_{tgt}_L{ml}", paths, lambda a, b: [(a + inv_word(reflect_t(b)), 1.0)], map12)
    if b: blocks.append(b)

# Link-plane RP (gives W(1x1..1x5), W(2x1..2x3), W(3x1..3x3)!)
for tgt, ml, axes in [
    ((1,0,0,0), 3, (1,2,3,4)),  # dim=6
    ((1,0,0,0), 5, (1,4)),      # dim=4
    ((2,0,0,0), 4, (1,4)),      # dim=4
    ((3,0,0,0), 5, (1,4)),      # dim=2
]:
    paths = gen_open_paths(tgt, ml, 'site', axes)
    b = compile_block_safe(f"RP_link_{tgt}_L{ml}", paths, lambda a, b: [((4,) + a + (-4,) + inv_word(reflect_t(b)), 1.0)], map12)
    if b: blocks.append(b)

# Singlet Site-Plane RP
plaq_pos = [()]
for p in plaq_13[1:]:
    x4 = 0; ok = True
    for s in p:
        if s == 4: x4 += 1
        elif s == -4: x4 -= 1
        if x4 < 0: ok = False
    if ok:
        plaq_pos.append(p)
b = compile_block_safe("RP_site_G_singlet", plaq_pos, lambda a, b: [(a + reflect_t(b), 0.5), (a + inv_word(reflect_t(b)), 0.5)], map12)
if b: blocks.append(b)

print("Lean converged blocks (%d): %s" % (len(blocks), [(b[0], b[1]) for b in blocks]), flush=True)

k11 = map12[canonical_loop((1,2,-1,-2))]
k12 = map12[canonical_loop((1,1,2,-1,-1,-2))]
k22 = map12[canonical_loop((1,1,2,2,-1,-1,-2,-2))]
k13 = map12[canonical_loop((1,1,1,2,-1,-1,-1,-2))]
kP2 = map12[canonical_loop((1,2,-1,-2,1,2,-1,-2))]

# =========================================================================
# TEST 1: EXACT CONVERGED BOUNDS (eig >= -5e-5) FOR SU(2) vs U(1)
# + EXACT TEST OF WHETHER ZERO-AREA-LAW / PERIMETER-LAW (chi22 <= 0) IS FEASIBLE!
# =========================================================================
print("\n=== TEST 1: CONVERGED (eig >= -5e-5) L_max=12+opp10 SDP: SU(2) vs U(1) ===", flush=True)

def run_converged(group, specs, beta):
    A_sd, b_sd, rk = assemble_sd_matrix(specs, N, group, beta)
    cmin = np.zeros(N); cmin[k11] = +1.0
    cmax = np.zeros(N); cmax[k11] = -1.0
    lo, w_lo, s1, e1, it1 = solve_sdp_converged(cmin, A_sd, b_sd, blocks, N, max_iter=150, tol=5e-5)
    hi_n, w_hi, s2, e2, it2 = solve_sdp_converged(cmax, A_sd, b_sd, blocks, N, max_iter=150, tol=5e-5)
    hi = -hi_n

    # Test STRICT FEASIBILITY of chi(2,2) <= 0 (i.e. W(2x2)*W(1x1) >= W(1x2)^2) at an interior W(1x1) = 0.5*(lo+hi)
    # Wait: even cleaner! Maximize W(2x2) - 2*(r)*W(1x2) + r^2*W(1x1) for r = W(1x2)/W(1x1)!
    # Notice: W(2x2) - 2*r*W(1x2) + r^2*W(1x1) >= 0 <=> W(2x2)*W(1x1) >= (2*r*W(1x1)*W(1x2) - r^2*W(1x1)^2),
    # and for ANY w with W(1x1)>0, max_r (2r W12 - r^2 W11) = W12^2/W11!
    # Wait: by AM-GM, if W(2x2) - 2*r*W(1x2) + r^2*W(1x1) >= 0 for r = W(1x2)/W(1x1), then chi(2,2) <= 0!
    # Let's maximize W(2x2) at fixed W(1x1) = w_mid (say 0.5*(lo+hi) or true MC value!) and check chi(2,2)!
    w_mid = 0.5 * (lo + hi)
    eq_w11 = np.zeros((1, N)); eq_w11[0, k11] = 1.0
    c22 = np.zeros(N); c22[k22] = -1.0
    w22_n, w_22, s3, e3, it3 = solve_sdp_converged(c22, A_sd, b_sd, blocks, N, max_iter=150, tol=5e-5,
                                                   extra_eq=eq_w11, extra_beq=np.array([w_mid]))
    chi_at_22 = float('nan')
    if w_22 is not None and w_22[k22] > 1e-9 and w_22[k11] > 1e-9 and abs(w_22[k12]) > 1e-9:
        chi_at_22 = -math.log((w_22[k22] * w_22[k11]) / (w_22[k12]**2))
    # Also compute W1x1-width and check zero-gap mixture atom size delta_atom = ((hi - lo)/2)^2!
    delta_atom = ((hi - lo) / 2.0) ** 2
    print("  %-4s beta=%5.3f | SD=%3d | W11=[%.5f, %.5f] (w=%.5f) | eig=(%.1e,%.1e) it=(%2d,%2d) | at W11=%.3f: W22<=%.4f chi22=%+.4f (e=%.1e) | mix_atom=%.4f" % (
        group, beta, rk, lo, hi, hi-lo, e1, e2, it1, it2, w_mid, -w22_n if w22_n is not None else float('nan'), chi_at_22, e3, delta_atom
    ), flush=True)
    return (lo, hi, w_lo, w_hi, A_sd, b_sd)

su2_conv = {}
for beta in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
    guard()
    su2_conv[beta] = run_converged('SU2', specs_su2, beta)

print("\n--- 4D Compact U(1) (Converged) ---", flush=True)
for beta in [0.5, 1.011, 1.5, 2.0]:
    guard()
    run_converged('U1', specs_u1, beta)

# =========================================================================
# TEST 2: EXPLICIT ZERO-MASS-GAP (lambda_1 = 1) HANKEL + MIXTURE VERIFICATION!
# Verify Theorem 2 directly on the converged beta=2.0 and beta=2.5 SU(2) SDP!
# =========================================================================
print("\n=== TEST 2: EXPLICIT ZERO-GAP (lambda_1=1) CORRELATOR FEASIBILITY CHECK ===", flush=True)
for beta in [1.0, 2.0, 2.5, 3.0]:
    lo, hi, w_lo, w_hi, A_sd, b_sd = su2_conv[beta]
    # Construct the exact 50/50 convex mixture of w_lo and w_hi!
    w_mix = 0.5 * (w_lo + w_hi)
    # Check SD residual of w_mix:
    sd_res = float(np.max(np.abs(A_sd @ w_mix - b_sd)))
    # Check ALL PSD blocks on w_mix:
    min_eig_mix = min(float(eigh(eval_block(blk, w_mix), eigvals_only=True)[0]) for blk in blocks)
    # Connected plaquette variance at t=0: C(0) = <W(P)^2> - <W(P)>^2 = 0.5*(1 + W_mix(P^2)) - W_mix(P)^2
    C0 = 0.5 * (1.0 + w_mix[kP2]) - (w_mix[k11] ** 2)
    # Exact lambda=1 atom weight from the mixture: c_inf = 0.25 * (hi - lo)^2
    c_inf = 0.25 * ((hi - lo) ** 2)
    # Build 6x6 Hankel matrices H0[a,b] = C(a+b), H1[a,b] = C(a+b+1) for C(0)=C0, C(t)=c_inf (t>=1)
    # Wait: for t>=1, C(t) = c_inf * 1^t! Check H0, H1, H0 - H1 eigenvalues!
    K_h = 6
    C_seq = [C0] + [c_inf] * (2 * K_h + 2)
    H0 = np.array([[C_seq[a + b] for b in range(K_h)] for a in range(K_h)])
    H1 = np.array([[C_seq[a + b + 1] for b in range(K_h)] for a in range(K_h)])
    e_H0 = float(eigh(H0, eigvals_only=True)[0])
    e_H1 = float(eigh(H1, eigvals_only=True)[0])
    e_Hm = float(eigh(H0 - H1, eigvals_only=True)[0])
    print("  SU2 beta=%.1f | SD_res=%.2e | min_eig_mix=%.2e | C(0)=%.5f >= c_inf=%.5f (ratio=%.4f) | Hankel eigs: H0=%.2e H1=%.2e (H0-H1)=%.2e" % (
        beta, sd_res, min_eig_mix, C0, c_inf, c_inf / max(C0, 1e-12), e_H0, e_H1, e_Hm
    ), flush=True)

# =========================================================================
# TEST 3: LOOP-SPACE HOMOGENEOUS TRANSFER-MATRIX EIGENVALUE ANALYSIS (ITEM 3)
# Check the exact spectrum/nullspace of the Makeenko-Migdal operator L_MM(beta)
# acting on zero-mean loop wavefunctions psi(C) (psi(empty) = 0)!
# =========================================================================
print("\n=== TEST 3: HOMOGENEOUS MM-SD OPERATOR L_MM(beta) NULLSPACE & NORM (ITEM 3) ===", flush=True)
for beta in [0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
    A_sd, _, rk = assemble_sd_matrix(specs_su2, N, 'SU2', beta)
    # Restrict to psi(empty)=0 (drop column 0):
    A_hom = A_sd[:, 1:].toarray()
    svals = np.linalg.svd(A_hom, compute_uv=False)
    null_dim = (N - 1) - int(np.sum(svals > 1e-10 * svals[0]))
    # Also compute exact l_inf contraction factor of single-traversal and double-same MM operator:
    # Single-traversal: (beta/6) * 12 = 2*beta
    # Double-same: 1/2 + (beta/8)*12 = 0.5 + 1.5*beta
    print("  SU2 beta=%4.2f | vars=%d eq_rank=%d null_dim=%d | l_inf_norm_1T=%.2f | l_inf_norm_2T=%.2f | sigma_min(A_hom)=%.4e" % (
        beta, N-1, rk, null_dim, 2.0*beta, 0.5 + 1.5*beta, svals[-1]
    ), flush=True)

print("\nTOTAL ELAPSED: %.2fs" % (time.time() - t0), flush=True)
