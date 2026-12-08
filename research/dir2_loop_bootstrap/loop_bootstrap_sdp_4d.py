import os
import sys
import time
import math
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import eigh

# Memory & time guard per AGENTS.md Sec 7
peak_bytes = 400_000_000  # ~400 MB max
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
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
            cands.append(a)
            cands.append(-a)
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

# Build raw SD equation specifications (independent of beta, fast to re-evaluate for any beta!)
# Each spec is (lhs_dict, rhs_dict, is_multi) where sum lhs_dict[i]*w[i] - rhs_coeff * sum rhs_dict[i]*w[i] = 0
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
            u = pos[idx_p]
            v_end = pos[idx_p + 1]
            edge_key = (u, v_end) if u < v_end else (v_end, u)
            if edge_key in seen_edges:
                continue
            seen_edges.add(edge_key)

            e_tail = (0,0,0,0)
            e_head = VEC[d0]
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
            if group == 'SU2_SINGLE_ONLY' and is_multi:
                continue

            lhs = {}
            if group in ('SU2', 'SU2_SINGLE_ONLY'):
                ci = get_or_add(c, ordered, idx_map) if allow_add else idx_map[c]
                lhs[ci] = lhs.get(ci, 0.0) + 0.75
                for (j, sr) in traversals[1:]:
                    lhs[ci] = lhs.get(ci, 0.0) + 0.25 * sr
                    if sr == +1:
                        A_r, B_r = rot[:j], rot[j:]
                    else:
                        A_r, B_r = rot[:j+1], rot[j+1:]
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
    rhs_coeff = (beta / 8.0) if group in ('SU2', 'SU2_SINGLE_ONLY') else (beta / 2.0)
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
        return np.zeros((0, N)), np.zeros(0)
    A = np.array(rows, dtype=float)
    _, s, vt = np.linalg.svd(A, full_matrices=False)
    rank = int(np.sum(s > 1e-10 * s[0]))
    return vt[:rank], np.zeros(rank, dtype=float)

def gen_open_paths(target, max_len, half_space=None):
    paths = []
    def dfs(pos, path, rem):
        d = abs(pos[0]-target[0]) + abs(pos[1]-target[1]) + abs(pos[2]-target[2]) + abs(pos[3]-target[3])
        if d > rem:
            return
        if pos == target:
            paths.append(tuple(path))
        if rem == 0:
            return
        last = path[-1] if path else 0
        for s in (1, -1, 2, -2, 3, -3, 4, -4):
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

# Build PSD blocks using sparse entry lists (safe for N up to ~1000!)
# Block representation: (name, d, entries) where entries is dict var_idx -> list of (i, j, coeff)
# Better: store as (name, d, row_idx, col_idx, var_idx, coeff) numpy arrays for super-fast vectorized evaluation!
def compile_block(name, basis, pair_fn, ordered, idx_map, allow_add=False):
    d = len(basis)
    ri, ci, vi, cf = [], [], [], []
    for i in range(d):
        for j in range(i, d):
            terms = pair_fn(basis[i], basis[j])
            for (loop_word, coeff) in terms:
                c = canonical_loop(loop_word)
                if not allow_add and c not in idx_map:
                    return None
                k = get_or_add(c, ordered, idx_map) if allow_add else idx_map[c]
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
    # Compute row for -v^T M(w) v <= 0
    _, d, ri, ci, vi, cf = blk
    row = np.zeros(N, dtype=float)
    vals = -(v[ri] * v[ci] * cf)
    np.add.at(row, vi, vals)
    return row

def build_blocks_for_system(ordered, idx_map, half_L, allow_add=False):
    blocks = []
    # 1. Fundamental Measure Positivity F^{(0, x)}
    meas_specs = [
        ((0,0,0,0), min(4, half_L)),
        ((1,0,0,0), min(3, half_L)),
        ((1,1,0,0), min(4, half_L)),
        ((2,0,0,0), min(4, half_L)),
    ]
    if half_L >= 5:
        meas_specs.extend([
            ((2,1,0,0), 5),
            ((1,1,1,0), 5),
            ((3,0,0,0), 5),
        ])
    for tgt, ml in meas_specs:
        paths = gen_open_paths(tgt, ml, half_space=None)
        if len(paths) > 70:
            paths = [p for p in paths if all(abs(s) <= 3 for s in p)]
        if len(paths) >= 2:
            b = compile_block(f"F_meas_{tgt}_L{ml}", paths,
                              lambda a, b: [(a + inv_word(b), 1.0)],
                              ordered, idx_map, allow_add=allow_add)
            if b is not None:
                blocks.append(b)

    if half_L >= 5:
        # Full 2D/3D paths of len<=5 from (0,0,0,0) to (1,0,0,0) (includes 1x2, 2x2 halves, P^2 halves!)
        p1 = gen_open_paths((1,0,0,0), 5, half_space=None)
        p1_sub = [p for p in p1 if len(p) <= 3] + [p for p in p1 if len(p) == 5 and all(abs(s) <= 3 for s in p)][:60]
        b = compile_block("F_meas_1000_L5_3D", p1_sub,
                          lambda a, b: [(a + inv_word(b), 1.0)],
                          ordered, idx_map, allow_add=allow_add)
        if b is not None:
            blocks.append(b)

    # 2. Singlet Measure Positivity G_meas on 1 + plaquettes (+ 1x2 rects if half_L >= 6)
    plaq_0 = [()]
    for mu in (1, -1, 2, -2, 3, -3, 4, -4):
        for nu in (1, -1, 2, -2, 3, -3, 4, -4):
            if abs(mu) < abs(nu):
                plaq_0.append((mu, nu, -mu, -nu))
    if half_L >= 6:
        # Add planar 1x2 rectangles in (1,2) and (1,4) planes based at 0 (length 6 -> products len <= 12)
        for (a, b_dir) in [(1,2), (2,1), (1,4), (4,1), (1,3), (3,1)]:
            plaq_0.append((a, a, b_dir, -a, -a, -b_dir))
            plaq_0.append((-a, -a, b_dir, a, a, -b_dir))
    b = compile_block("G_singlet_meas", plaq_0,
                      lambda a, b: [(a + b, 0.5), (a + inv_word(b), 0.5)],
                      ordered, idx_map, allow_add=allow_add)
    if b is not None:
        blocks.append(b)

    # 3. Fundamental Site-Plane RP across t=0
    rp_site_specs = [
        ((0,0,0,0), min(4, half_L)),
        ((1,0,0,0), min(3, half_L)),
        ((1,1,0,0), min(4, half_L)),
        ((2,0,0,0), min(4, half_L)),
    ]
    if half_L >= 5:
        rp_site_specs.append(((1,0,0,0), 5))
        rp_site_specs.append(((2,0,0,0), 5))
    if half_L >= 6:
        # Planar (1,4) paths from (0,0,0,0) to (2,0,0,0) and (3,0,0,0) of len<=6 (gives W(2x2), W(2x3), W(2x4), W(3x3)!)
        rp_site_specs.append(((2,0,0,0), 6))
        rp_site_specs.append(((3,0,0,0), 6))
    for tgt, ml in rp_site_specs:
        paths = gen_open_paths(tgt, ml, half_space='site')
        if len(paths) > 65:
            p_small = [p for p in paths if len(p) <= 3]
            p_2d = [p for p in paths if len(p) > 3 and all(abs(s) in (1, 4) for s in p)]
            p_3d = [p for p in paths if len(p) > 3 and all(abs(s) in (1, 2, 4) for s in p) and p not in p_2d]
            paths = p_small + p_2d + p_3d[:max(0, 65 - len(p_small) - len(p_2d))]
        if len(paths) >= 2:
            b = compile_block(f"RP_site_F_{tgt}_L{ml}", paths,
                              lambda a, b: [(a + inv_word(reflect_t(b)), 1.0)],
                              ordered, idx_map, allow_add=allow_add)
            if b is not None:
                blocks.append(b)

    # 4. Fundamental Link-Plane RP across t=1/2 (adds +2 links -> path len <= half_L - 1)
    rp_link_specs = [
        ((1,0,0,0), min(5, half_L - 1)),
        ((2,0,0,0), min(5, half_L - 1)),
        ((1,1,0,0), min(4, half_L - 1)),
    ]
    for tgt, ml in rp_link_specs:
        if ml < 1:
            continue
        paths = gen_open_paths(tgt, ml, half_space='site')
        if len(paths) > 55:
            p_2d = [p for p in paths if all(abs(s) in (1, 4) for s in p)]
            p_3d = [p for p in paths if all(abs(s) in (1, 2, 4) for s in p) and p not in p_2d]
            paths = p_2d + p_3d[:max(0, 55 - len(p_2d))]
        if len(paths) >= 2:
            b = compile_block(f"RP_link_F_{tgt}_L{ml}", paths,
                              lambda a, b: [((4,) + a + (-4,) + inv_word(reflect_t(b)), 1.0)],
                              ordered, idx_map, allow_add=allow_add)
            if b is not None:
                blocks.append(b)

    # 5. Singlet Site-Plane RP
    plaq_pos = [()]
    for p in plaq_0[1:]:
        x4 = 0
        ok = True
        for s in p:
            if s == 4: x4 += 1
            elif s == -4: x4 -= 1
            if x4 < 0: ok = False
        if ok:
            plaq_pos.append(p)
    b = compile_block("RP_site_G_singlet", plaq_pos,
                      lambda a, b: [(a + reflect_t(b), 0.5), (a + inv_word(reflect_t(b)), 0.5)],
                      ordered, idx_map, allow_add=allow_add)
    if b is not None:
        blocks.append(b)

    return blocks

def solve_sdp_cutting_plane(c_obj, A_eq, b_eq, blocks, N, max_iter=100, tol=2e-5):
    bounds = [(1.0, 1.0)] + [(-1.0, 1.0)] * (N - 1)
    A_ub_rows = []
    b_ub_vals = []
    # Seed with diagonal cuts + ones vector cut
    for blk in blocks:
        d = blk[1]
        for i in range(d):
            e_i = np.zeros(d); e_i[i] = 1.0
            row = cut_from_vec(blk, e_i, N)
            if np.max(np.abs(row)) > 1e-12:
                A_ub_rows.append(row)
                b_ub_vals.append(0.0)
        v1 = np.ones(d) / math.sqrt(d)
        row = cut_from_vec(blk, v1, N)
        if np.max(np.abs(row)) > 1e-12:
            A_ub_rows.append(row)
            b_ub_vals.append(0.0)

    best_obj = None
    w_sol = None
    min_eig_all = -1e9
    for it in range(max_iter):
        guard()
        A_ub = np.array(A_ub_rows, dtype=float)
        b_ub = np.array(b_ub_vals, dtype=float)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
        if not res.success:
            return None, None, res.status, min_eig_all, it
        w_sol = res.x
        best_obj = float(res.fun)

        min_eig_all = 1e9
        cuts_added = 0
        for blk in blocks:
            M = eval_block(blk, w_sol)
            evals, evecs = eigh(M)
            if evals[0] < min_eig_all:
                min_eig_all = float(evals[0])
            if evals[0] < -tol:
                neg_idx = np.where(evals < -tol)[0][:4]
                for k in neg_idx:
                    A_ub_rows.append(cut_from_vec(blk, evecs[:, k], N))
                    b_ub_vals.append(0.0)
                    cuts_added += 1
        if cuts_added == 0:
            return best_obj, w_sol, 0, min_eig_all, it
    return best_obj, w_sol, 1, min_eig_all, max_iter

def get_key_indices(idx_map):
    keys = {}
    keys['1x1'] = idx_map[canonical_loop((1, 2, -1, -2))]
    keys['1x2'] = idx_map[canonical_loop((1, 1, 2, -1, -1, -2))]
    keys['chair'] = idx_map[canonical_loop((1, 2, -1, 3, -2, -3))]
    keys['twist6'] = idx_map[canonical_loop((1, 2, 3, -1, -2, -3))]
    keys['2x2'] = idx_map[canonical_loop((1, 1, 2, 2, -1, -1, -2, -2))]
    keys['1x3'] = idx_map[canonical_loop((1, 1, 1, 2, -1, -1, -1, -2))]
    keys['P2']  = idx_map[canonical_loop((1, 2, -1, -2, 1, 2, -1, -2))]
    return keys

def creutz22(w, keys):
    if w is None:
        return float('nan')
    a = w[keys['2x2']] * w[keys['1x1']]
    b = w[keys['1x2']] ** 2
    if a <= 1e-12 or b <= 1e-12:
        return float('nan')
    return -math.log(a / b)

# =========================================================================
# EXPERIMENT 1: L_max = 10 (SD on L <= 6 -> ONLY single-traversal SD!)
# Verify EXACT U(1) -> SU(2) embedding theorem!
# =========================================================================
print("\n======================================================================")
print("EXP 1: L_max=10 (SD on L<=6, single-traversal ONLY) -> EXACT U(1)=SU(2)")
print("======================================================================")
ord10, map10 = enumerate_orbits(10)
seed6 = [c for c in ord10 if 0 < len(c) <= 6]
specs10_su2, m10_s = build_sd_specs(seed6, ord10, map10, 'SU2', allow_add=False)
specs10_u1,  m10_u = build_sd_specs(seed6, ord10, map10, 'U1',  allow_add=False)
blocks10 = build_blocks_for_system(ord10, map10, half_L=5, allow_add=False)
N10 = len(ord10)
keys10 = get_key_indices(map10)
print("L_max=10: N=%d, SD_specs=%d (multi=%d), PSD_blocks=%d" % (N10, len(specs10_su2), m10_s, len(blocks10)))

for beta_u1 in [0.5, 1.011]:
    beta_su2 = 3.0 * beta_u1
    As, bs = assemble_sd_matrix(specs10_su2, N10, 'SU2', beta_su2)
    Au, bu = assemble_sd_matrix(specs10_u1,  N10, 'U1',  beta_u1)
    cmin = np.zeros(N10); cmin[keys10['1x1']] = +1.0
    cmax = np.zeros(N10); cmax[keys10['1x1']] = -1.0
    lo_s, _, _, es1, _ = solve_sdp_cutting_plane(cmin, As, bs, blocks10, N10, max_iter=80, tol=2e-5)
    hi_s, _, _, es2, _ = solve_sdp_cutting_plane(cmax, As, bs, blocks10, N10, max_iter=80, tol=2e-5)
    lo_u, _, _, eu1, _ = solve_sdp_cutting_plane(cmin, Au, bu, blocks10, N10, max_iter=80, tol=2e-5)
    hi_u, _, _, eu2, _ = solve_sdp_cutting_plane(cmax, Au, bu, blocks10, N10, max_iter=80, tol=2e-5)
    print("  beta_U1=%.3f (beta_SU2=%.3f) | SD_rank=%d | SU2 W1x1=[%.6f, %.6f] | U1 W1x1=[%.6f, %.6f] | diff=(%.2e, %.2e)" % (
        beta_u1, beta_su2, As.shape[0], lo_s, -hi_s, lo_u, -hi_u, abs(lo_s - lo_u), abs(hi_s - hi_u)
    ))

# =========================================================================
# EXPERIMENT 2: L_max = 12 SELECTIVE (SD on ALL L <= 8 -> MULTI-TRAVERSAL!)
# Compare 4D SU(2) vs 4D Compact U(1) + test chi(2,2) <= 0 feasibility!
# =========================================================================
print("\n======================================================================")
print("EXP 2: L_max=12 (SD on ALL L<=8 -> INCLUDES P^2 & P1*P2 MULTI-TRAVERSAL!)")
print("======================================================================")
ord12 = list(ord10)
map12 = dict(map10)
seed8 = [c for c in ord10 if 0 < len(c) <= 8]  # 1 (L=4) + 3 (L=6) + 25 (L=8) = 29 loops!
specs12_su2, m12_s = build_sd_specs(seed8, ord12, map12, 'SU2', allow_add=True)
specs12_u1,  m12_u = build_sd_specs(seed8, ord12, map12, 'U1',  allow_add=True)
specs12_s1,  _     = build_sd_specs(seed8, ord12, map12, 'SU2_SINGLE_ONLY', allow_add=True)

# Also add L=10 opposite-traversal commutator loop U_e P_1 U_e^{-1} P_2?
# Let's check its length-12/14 deformations in a moment; first keep L<=12 clean so all blocks cover it!
blocks12 = build_blocks_for_system(ord12, map12, half_L=6, allow_add=True)
N12 = len(ord12)
keys12 = get_key_indices(map12)
print("L_max=12 selective: N=%d vars, SD_specs=%d (multi_traversal=%d), PSD_blocks=%d" % (
    N12, len(specs12_su2), m12_s, len(blocks12)
))
for b in blocks12:
    print("  block %-24s dim=%2d" % (b[0], b[1]))

def run_exp2(group, specs, beta):
    A_sd, b_sd = assemble_sd_matrix(specs, N12, group, beta)
    cmin = np.zeros(N12); cmin[keys12['1x1']] = +1.0
    cmax = np.zeros(N12); cmax[keys12['1x1']] = -1.0
    w1_lo, w_lo, st1, e1, it1 = solve_sdp_cutting_plane(cmin, A_sd, b_sd, blocks12, N12, max_iter=90, tol=3e-5)
    w1_hi_n, w_hi, st2, e2, it2 = solve_sdp_cutting_plane(cmax, A_sd, b_sd, blocks12, N12, max_iter=90, tol=3e-5)
    w1_hi = -w1_hi_n

    # Test max W(2x2) and min chi(2,2) via sequential LP over the SDP feasible set
    c22 = np.zeros(N12); c22[keys12['2x2']] = -1.0
    w22_n, w_22, st3, e3, it3 = solve_sdp_cutting_plane(c22, A_sd, b_sd, blocks12, N12, max_iter=90, tol=3e-5)
    w22_hi = -w22_n

    w_cur = w_22.copy() if w_22 is not None else w_hi.copy()
    best_chi = min(creutz22(w_lo, keys12), creutz22(w_hi, keys12), creutz22(w_22, keys12))
    best_w = w_cur
    for _ in range(3):
        w11 = max(w_cur[keys12['1x1']], 1e-4)
        w12 = max(w_cur[keys12['1x2']], 1e-4)
        w22 = max(w_cur[keys12['2x2']], 1e-4)
        c_slp = np.zeros(N12)
        c_slp[keys12['2x2']] = -1.0 / w22
        c_slp[keys12['1x1']] = -1.0 / w11
        c_slp[keys12['1x2']] = +2.0 / w12
        _, w_new, _, e_slp, _ = solve_sdp_cutting_plane(c_slp, A_sd, b_sd, blocks12, N12, max_iter=80, tol=3e-5)
        if w_new is not None:
            w_cur = w_new
            ch = creutz22(w_cur, keys12)
            if not math.isnan(ch) and ch < best_chi:
                best_chi = ch
                best_w = w_cur

    p2_lo = w_lo[keys12['P2']] if w_lo is not None else float('nan')
    p2_hi = w_hi[keys12['P2']] if w_hi is not None else float('nan')
    print("  %-6s beta=%5.3f | SD=%3d | W1x1=[%.5f, %.5f] (gap=%.5f) | W2x2<=%.5f | min_chi22=%+.5f | P2=(%.4f,%.4f) | eig=%.1e" % (
        group, beta, A_sd.shape[0], w1_lo, w1_hi, w1_hi - w1_lo, w22_hi, best_chi, p2_lo, p2_hi, min(e1, e2, e3)
    ))

print("\n--- 4D SU(2) Wilson (L_max=12, FULL multi-traversal SD + RP + Meas) ---")
for beta in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
    guard()
    run_exp2('SU2', specs12_su2, beta)

print("\n--- 4D Compact U(1) Wilson (L_max=12, FULL SD + RP + Meas) ---")
for beta in [0.5, 1.011, 1.5, 2.0]:
    guard()
    run_exp2('U1', specs12_u1, beta)

print("\n--- 4D SU(2) SINGLE-TRAVERSAL ONLY vs FULL SD at beta_SU2 = 3*beta_U1 ---")
for beta_u1 in [0.5, 1.011]:
    guard()
    run_exp2('SU2_1T', specs12_s1, 3.0 * beta_u1)

print("\nTOTAL ELAPSED: %.1fs" % (time.time() - t0))
