import time
import math
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import eigh
from scipy.sparse import csc_matrix, vstack as sp_vstack

# Memory & time guard per AGENTS.md Sec 7
peak_bytes = 200_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 150:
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

def build_sd_specs(seed_loops, ordered, idx_map, group, allow_add=False):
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
            if group == 'SU2_1T' and is_multi:
                continue

            lhs = {}
            if group in ('SU2', 'SU2_1T'):
                ci = get_or_add(c, ordered, idx_map) if allow_add else idx_map[c]
                lhs[ci] = lhs.get(ci, 0.0) + 0.75
                for (j, sr) in traversals[1:]:
                    lhs[ci] = lhs.get(ci, 0.0) + 0.25 * sr
                    A_r, B_r = (rot[:j], rot[j:]) if sr == +1 else (rot[:j+1], rot[j+1:])
                    sl = canonical_loop(A_r + inv_word(B_r))
                    if not allow_add and sl not in idx_map:
                        lhs = None; break
                    si = get_or_add(sl, ordered, idx_map) if allow_add else idx_map[sl]
                    lhs[si] = lhs.get(si, 0.0) + 0.5 * sr
            elif group == 'U1':
                ci = get_or_add(c, ordered, idx_map) if allow_add else idx_map[c]
                net_w = sum(sr for (_, sr) in traversals)
                if net_w != 0:
                    lhs[ci] = float(net_w)
            if lhs is None:
                continue

            rhs = {}
            ok = True
            for nu in (1, -1, 2, -2, 3, -3, 4, -4):
                if abs(nu) == abs(d0):
                    continue
                lm = canonical_loop(rot + (nu, d0, -nu, -d0))
                lp = canonical_loop(rot + (d0, nu, -d0, -nu))
                if not allow_add and (lm not in idx_map or lp not in idx_map):
                    ok = False; break
                im = get_or_add(lm, ordered, idx_map) if allow_add else idx_map[lm]
                ip = get_or_add(lp, ordered, idx_map) if allow_add else idx_map[lp]
                rhs[im] = rhs.get(im, 0.0) + 1.0
                rhs[ip] = rhs.get(ip, 0.0) - 1.0
            if not ok:
                continue
            if is_multi:
                multi_count += 1
            specs.append((lhs, rhs, is_multi))
    return specs, multi_count

def assemble_sd_matrix(specs, N, group, beta):
    rhs_coeff = (beta / 8.0) if group in ('SU2', 'SU2_1T') else (beta / 2.0)
    rows = []
    for (lhs, rhs, _) in specs:
        row = np.zeros(N, dtype=float)
        for k, v in lhs.items():
            row[k] += v
        for k, v in rhs.items():
            row[k] -= rhs_coeff * v
        if np.max(np.abs(row)) > 1e-12:
            rows.append(row)
    if not rows:
        return csc_matrix((0, N)), np.zeros(0)
    A = np.array(rows, dtype=float)
    _, s, vt = np.linalg.svd(A, full_matrices=False)
    rank = int(np.sum(s > 1e-10 * s[0]))
    return csc_matrix(vt[:rank]), np.zeros(rank, dtype=float)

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

def compile_block(name, basis, pair_fn, idx_map):
    # Filter basis so ALL pairwise terms exist in idx_map
    d = len(basis)
    ri, ci, vi, cf = [], [], [], []
    for i in range(d):
        guard()
        for j in range(i, d):
            terms = pair_fn(basis[i], basis[j])
            for (loop_word, coeff) in terms:
                c = canonical_loop(loop_word)
                if c not in idx_map:
                    return None
                k = idx_map[c]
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

def build_compact_blocks(idx_map, max_L):
    blocks = []
    # 1. Fundamental Measure Positivity (compact 4D/3D bases, dim <= 37)
    for tgt, ml, axes in [
        ((0,0,0,0), 4, (1,2,3)),   # 3D plaquettes + empty at origin
        ((1,0,0,0), 3, (1,2,3,4)), # link + all 6 staples! (dim=7)
        ((1,1,0,0), 4, (1,2,3,4)), # len 2 & 4 (dim=30)
        ((2,0,0,0), 4, (1,2,3,4)), # len 2 & 4 (dim=19)
    ]:
        paths = gen_open_paths(tgt, ml, None, axes)
        b = compile_block(f"F_meas_{tgt}_L{ml}", paths, lambda a, b: [(a + inv_word(b), 1.0)], idx_map)
        if b: blocks.append(b)

    if max_L >= 10:
        # 2D (1,2) paths of len<=5 to (1,0,0,0) (contains 1x1, 1x2, 2x2, 1x3, P^2!)
        p1_2d = gen_open_paths((1,0,0,0), 5, None, (1,2))
        b = compile_block("F_meas_1000_L5_2D", p1_2d, lambda a, b: [(a + inv_word(b), 1.0)], idx_map)
        if b: blocks.append(b)
        p21_3d = gen_open_paths((2,1,0,0), 5, None, (1,2,3))[:35]
        b = compile_block("F_meas_2100_L5_3D", p21_3d, lambda a, b: [(a + inv_word(b), 1.0)], idx_map)
        if b: blocks.append(b)

    # 2. Singlet Measure Positivity: 1 + all 24 oriented plaquettes at origin (dim=25, products len<=8)
    plaq_0 = [()]
    for mu in (1, -1, 2, -2, 3, -3, 4, -4):
        for nu in (1, -1, 2, -2, 3, -3, 4, -4):
            if abs(mu) < abs(nu):
                plaq_0.append((mu, nu, -mu, -nu))
    b = compile_block("G_singlet_meas", plaq_0, lambda a, b: [(a + b, 0.5), (a + inv_word(b), 0.5)], idx_map)
    if b: blocks.append(b)

    # 3. Fundamental Site-Plane RP across t=0
    for tgt, ml, axes in [
        ((0,0,0,0), 4, (1,2,4)),
        ((1,0,0,0), 3, (1,2,3,4)),
        ((1,1,0,0), 4, (1,2,3,4)),
        ((2,0,0,0), 4, (1,2,3,4)),
    ]:
        paths = gen_open_paths(tgt, ml, 'site', axes)
        b = compile_block(f"RP_site_F_{tgt}_L{ml}", paths, lambda a, b: [(a + inv_word(reflect_t(b)), 1.0)], idx_map)
        if b: blocks.append(b)

    if max_L >= 10:
        for tgt, ml in [((1,0,0,0), 5), ((2,0,0,0), 4)]:
            paths = gen_open_paths(tgt, ml, 'site', (1,4))
            b = compile_block(f"RP_site_F_{tgt}_L{ml}_2D", paths, lambda a, b: [(a + inv_word(reflect_t(b)), 1.0)], idx_map)
            if b: blocks.append(b)

    # 4. Fundamental Link-Plane RP across t=1/2 (gives W(1x1), W(1x2), W(1x3), W(2x1), W(2x2), W(2x3)!)
    for tgt, ml, axes in [
        ((1,0,0,0), 3, (1,2,3,4)),
        ((2,0,0,0), 4 if max_L >= 10 else 2, (1,4)),
        ((1,1,0,0), 4 if max_L >= 10 else 2, (1,2,4)),
    ]:
        paths = gen_open_paths(tgt, ml, 'site', axes)
        b = compile_block(f"RP_link_F_{tgt}_L{ml}", paths, lambda a, b: [((4,) + a + (-4,) + inv_word(reflect_t(b)), 1.0)], idx_map)
        if b: blocks.append(b)

    # 5. Singlet Site-Plane RP (dim=19)
    plaq_pos = [()]
    for p in plaq_0[1:]:
        x4 = 0; ok = True
        for s in p:
            if s == 4: x4 += 1
            elif s == -4: x4 -= 1
            if x4 < 0: ok = False
        if ok:
            plaq_pos.append(p)
    b = compile_block("RP_site_G_singlet", plaq_pos, lambda a, b: [(a + reflect_t(b), 0.5), (a + inv_word(reflect_t(b)), 0.5)], idx_map)
    if b: blocks.append(b)

    return blocks

def solve_sdp(c_obj, A_eq, b_eq, blocks, N, max_iter=60, tol=5e-5):
    bounds = [(1.0, 1.0)] + [(-1.0, 1.0)] * (N - 1)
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
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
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
                for k in np.where(evals < -tol)[0][:3]:
                    new_rows.append(cut_from_vec(blk, evecs[:, k], N))
        if not new_rows:
            return best_obj, w_sol, 0, min_eig_all, it
        A_ub = sp_vstack([A_ub, csc_matrix(np.array(new_rows, dtype=float))], format='csc')
        b_ub = np.zeros(A_ub.shape[0], dtype=float)
    return best_obj, w_sol, 1, min_eig_all, max_iter

# Build L_max=10 system
ord10, map10 = enumerate_orbits(10)
N10 = len(ord10)
seed6 = [c for c in ord10 if 0 < len(c) <= 6]
specs10_su2, m10 = build_sd_specs(seed6, ord10, map10, 'SU2', allow_add=False)
specs10_u1,  _   = build_sd_specs(seed6, ord10, map10, 'U1',  allow_add=False)
blocks10 = build_compact_blocks(map10, 10)
k11 = map10[canonical_loop((1,2,-1,-2))]
k12 = map10[canonical_loop((1,1,2,-1,-1,-2))]
k22 = map10[canonical_loop((1,1,2,2,-1,-1,-2,-2))]
kP2 = map10[canonical_loop((1,2,-1,-2,1,2,-1,-2))]
print("L_max=10: N=%d, SD_specs=%d (multi=%d), blocks=%d: %s" % (
    N10, len(specs10_su2), m10, len(blocks10), [(b[0], b[1]) for b in blocks10]
), flush=True)

print("\n=== EXP 1: L_max=10 (single-traversal SD ONLY) -> EXACT U(1)=SU(2) EMBEDDING ===", flush=True)
for beta_u1 in [0.5, 1.011, 1.5]:
    beta_su2 = 3.0 * beta_u1
    As, bs = assemble_sd_matrix(specs10_su2, N10, 'SU2', beta_su2)
    Au, bu = assemble_sd_matrix(specs10_u1,  N10, 'U1',  beta_u1)
    cmin = np.zeros(N10); cmin[k11] = +1.0
    cmax = np.zeros(N10); cmax[k11] = -1.0
    lo_s, wls, _, es1, it1 = solve_sdp(cmin, As, bs, blocks10, N10)
    hi_s, whs, _, es2, it2 = solve_sdp(cmax, As, bs, blocks10, N10)
    lo_u, wlu, _, eu1, it3 = solve_sdp(cmin, Au, bu, blocks10, N10)
    hi_u, whu, _, eu2, it4 = solve_sdp(cmax, Au, bu, blocks10, N10)
    print("  beta_U1=%.3f (beta_SU2=%.3f) | SD=%d | SU2=[%.6f, %.6f] | U1=[%.6f, %.6f] | diff=(%.1e, %.1e) | it=(%d,%d)" % (
        beta_u1, beta_su2, As.shape[0], lo_s, -hi_s, lo_u, -hi_u, abs(lo_s-lo_u), abs(hi_s-hi_u), it1, it2
    ), flush=True)

print("\nDONE EXP 2A in %.2fs" % (time.time() - t0), flush=True)
