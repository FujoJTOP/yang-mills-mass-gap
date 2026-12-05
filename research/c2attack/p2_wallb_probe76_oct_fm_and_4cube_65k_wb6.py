import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 65536 * 32 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 76: 3D OCTAHEDRON 6-STAR GAP (FM & PROCA) + EXACT 2x2x1 (4-CUBE, 65536 STATES!)")
print("                      FWHT SCALING OF THEOREM WB-6 (BELLMAN-LIPSCHITZ CONE) AT b = 0.5410 (SU(2)@2.40)!")
print("=" * 116)

# --------------------------------------------------------------------------------------
# PART 76A: EXACT 3D OCTAHEDRON (6 EVEN STARS AROUND 1 ODD VERTEX w = (0,0,0), 30 LINKS, 12 PLAQUETTES!)
#           ON 3D FREE MAXWELL & 3D PROCA!
# --------------------------------------------------------------------------------------
dirs = [(1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]
# 6 even vertices around w = (0,0,0): e_v = d for d in dirs
# Each even vertex d has 5 links inside the octahedron:
#   - 1 inner link (w, d)
#   - 4 outer links (d, d + d') for d' perp d!
links = []
link_id = {}
star_links = [[] for _ in range(6)]
def add_link(u, v):
    key = (u, v) if u < v else (v, u)
    if key not in link_id:
        link_id[key] = len(links)
        links.append(key)
    return link_id[key]

for i, d in enumerate(dirs):
    li = add_link((0,0,0), d)
    star_links[i].append(li)
    for d2 in dirs:
        if d[0]*d2[0] + d[1]*d2[1] + d[2]*d2[2] == 0:
            v2 = (d[0]+d2[0], d[1]+d2[1], d[2]+d2[2])
            li2 = add_link(d, v2)
            star_links[i].append(li2)
assert len(links) == 30
# Verify all 6 stars are disjoint on these 30 links!
assert sorted(l for sl in star_links for l in sl) == list(range(30))

# Build the 12 plaquettes around w = (0,0,0): unordered pairs (d1, d2) with d1 perp d2!
H_oct_int = np.zeros((30, 30))
plaq_cnt = np.zeros(30)
for i in range(6):
    for j in range(i + 1, 6):
        d1, d2 = dirs[i], dirs[j]
        if d1[0]*d2[0] + d1[1]*d2[1] + d1[2]*d2[2] == 0:
            # Plaquette: (0,0,0) -> d1 -> d1+d2 -> d2 -> (0,0,0)
            v12 = (d1[0]+d2[0], d1[1]+d2[1], d1[2]+d2[2])
            def orient(u, v):
                return (link_id[(u, v)], +1.0) if u < v else (link_id[(v, u)], -1.0)
            vec = np.zeros(30)
            for (u, v) in [((0,0,0), d1), (d1, v12), (v12, d2), (d2, (0,0,0))]:
                idx, sgn = orient(u, v)
                vec[idx] += sgn
                plaq_cnt[idx] += 1
            H_oct_int += np.outer(vec, vec)
# In 3D bulk, every link belongs to 4 plaquettes! So external plaquettes add diag(4 - plaq_cnt)!
# Check: inner 6 links touch 4 interior plaquettes (0 exterior!), outer 24 links touch 1 interior plaquette (3 exterior!)!
ext_diag = 4.0 - plaq_cnt

print("\n[PART 76A] EXACT 3D OCTAHEDRON (6 STARS, 30 LINKS) GLAUBER GAP ON 3D FREE MAXWELL & PROCA (threshold = 2/3 = 0.6667):")
print(f"  {'m':>5s} | {'g_oct(3D)':>10s} {'3*g_oct-2':>10s} | {'PASS 3D?':>8s}")
print("  " + "-" * 44)
for m in [0.00, 0.50, 0.95, 1.50, 2.00]:
    H_bulk = H_oct_int + np.diag(ext_diag) + (m**2) * np.eye(30)
    ev_H, U_H = eigh(H_bulk)
    H_half = U_H @ np.diag(np.sqrt(ev_H)) @ U_H.T
    G_oct = np.zeros((30, 30))
    for sl in star_links:
        E_s = np.zeros((30, 5))
        for k, li in enumerate(sl): E_s[li, k] = 1.0
        H_ss = E_s.T @ H_bulk @ E_s
        G_oct += H_half @ E_s @ np.linalg.inv(H_ss) @ E_s.T @ H_half
    ev_g = eigh(G_oct, eigvals_only=True)
    go = float(ev_g[0])
    print(f"  {m:5.2f} | {go:10.6f} {3.0*go-2.0:10.6f} | {str(3.0*go-2.0 > 0):>8s}")

# --------------------------------------------------------------------------------------
# PART 76B: EXACT SPARSE FWHT 3D VOLUME SCALING OF THEOREM WB-6 UP TO 2x2x1 (4-CUBE = 65,536 STATES!)
#           Compare 1x1x1 (32), 2x1x1 (512), 3x1x1 (8192), 2x2x1 (65536) at b = 0.4407 & b = 0.5410!
# --------------------------------------------------------------------------------------
def fwht_inplace(a):
    x = a.copy()
    n = len(x)
    h = 1
    while h < n:
        x = x.reshape(-1, 2 * h)
        u = x[:, :h].copy()
        v = x[:, h:].copy()
        x[:, :h] = u + v
        x[:, h:] = u - v
        h *= 2
    x = x.ravel()
    x /= math.sqrt(n)
    return x

def build_3d_box_fwht(nx, ny, nz, b):
    faces = []
    f_idx = {}
    def add_face(kind, x, y, z):
        key = (kind, x, y, z)
        if key not in f_idx:
            f_idx[key] = len(faces)
            faces.append(key)
        return f_idx[key]

    cube_faces = []
    for cx in range(nx):
        for cy in range(ny):
            for cz in range(nz):
                f0 = add_face('xy', cx, cy, cz)
                f1 = add_face('xy', cx, cy, cz + 1)
                f2 = add_face('xz', cx, cy, cz)
                f3 = add_face('xz', cx, cy + 1, cz)
                f4 = add_face('yz', cx, cy, cz)
                f5 = add_face('yz', cx + 1, cy, cz)
                cube_faces.append((f0, f1, f2, f3, f4, f5))

    F = len(faces)
    C = len(cube_faces)
    edge_faces = {}
    for fi, (kind, x, y, z) in enumerate(faces):
        if kind == 'xy':
            es = [('x', x, y, z), ('x', x, y + 1, z), ('y', x, y, z), ('y', x + 1, y, z)]
        elif kind == 'xz':
            es = [('x', x, y, z), ('x', x, y, z + 1), ('z', x, y, z), ('z', x + 1, y, z)]
        else:
            es = [('y', x, y, z), ('y', x, y, z + 1), ('z', x, y, z), ('z', x, y + 1, z)]
        for e in es:
            edge_faces.setdefault(e, []).append(fi)

    # For nx x ny x 1 (cz = 0): f1 = ('xy', cx, cy, 1) is UNIQUE to cube (cx, cy, 0)!!
    # So picking f1 as dependent face of every cube works for ANY (nx, ny, 1) box!!
    dep_faces = [cf[1] for cf in cube_faces]
    assert len(set(dep_faces)) == C
    indep_faces = [fi for fi in range(F) if fi not in dep_faces]
    P_ind = len(indep_faces)
    n = 1 << P_ind
    indep_pos = {fi: k for k, fi in enumerate(indep_faces)}

    # Compute dA for each dual character A in 0..n-1
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    for e, flist in edge_faces.items():
        par = np.zeros(n, dtype=np.int32)
        for fi in flist:
            if fi in indep_pos:
                par ^= ((A >> indep_pos[fi]) & 1)
        dA += par
    u = math.tanh(b)
    u_dA = u ** dA

    # Compute sum_sp for all n states!
    # Start with sum of indep bits, then add dep bits!
    bit_cnt = np.zeros(n, dtype=np.int32)
    for k in range(P_ind):
        bit_cnt += ((A >> k) & 1)
    dep_bits_list = []
    for cf in cube_faces:
        # cf[1] = xor of cf[0], cf[2], cf[3], cf[4], cf[5] (all 5 are in indep_faces!)
        db = np.zeros(n, dtype=np.int32)
        for fi in (cf[0], cf[2], cf[3], cf[4], cf[5]):
            db ^= ((A >> indep_pos[fi]) & 1)
        bit_cnt += db
        dep_bits_list.append(db)
    sum_sp = F - 2.0 * bit_cnt.astype(np.float64)
    w_half = np.exp(0.5 * b * sum_sp)

    def apply_K(v):
        return fwht_inplace(u_dA * fwht_inplace(v))

    def apply_T(v):
        return w_half * apply_K(w_half * v)

    op = LinearOperator((n, n), matvec=apply_T, dtype=np.float64)
    ev, vecs = eigsh(op, k=2, which="LA", tol=1e-9)
    idx_ord = np.argsort(ev)
    lam2, lam1 = float(ev[idx_ord[0]]), float(ev[idx_ord[1]])
    psi0 = np.abs(vecs[:, idx_ord[1]])

    # Exact linear-functional WB-6 contraction theta_*(MAX over ALL n states!) using exact physical link flips!
    # First compute Ku = K (w_half * psi0) and means[s, f] = E_{P_{u*}(s, .)}[S'_f]!
    wt = w_half * psi0
    Ku = apply_K(wt)
    # Compute all F face expectations in F FWHT calls!
    means = np.empty((n, F), dtype=np.float64)
    for fi in range(F):
        if fi in indep_pos:
            sp_f = np.where(((A >> indep_pos[fi]) & 1) == 0, 1.0, -1.0)
        else:
            ci = dep_faces.index(fi)
            sp_f = np.where(dep_bits_list[ci] == 0, 1.0, -1.0)
        means[:, fi] = apply_K(wt * sp_f) / Ku

    # Physical single-link flips (each flips d_e in {2, 3, 4} faces):
    th_link_max = 0.0
    th_link_I = 0.0
    for e, flist in edge_faces.items():
        mask = 0
        for fi in flist:
            if fi in indep_pos:
                mask |= (1 << indep_pos[fi])
        if mask == 0: continue
        d_e = len(flist)  # exact Hamming distance on faces flipped by link e!
        diff = np.sum(np.abs(means[A ^ mask] - means), axis=1) / (2.0 * d_e)
        mx = float(np.max(diff))
        vI = float(diff[0])
        if mx > th_link_max: th_link_max = mx
        if vI > th_link_I: th_link_I = vI

    # M_* = max |Delta log psi_0| / d_e across all link flips and ALL n states!
    log_psi0 = np.log(np.maximum(psi0, 1e-300))
    M_star = 0.0
    for e, flist in edge_faces.items():
        mask = 0
        for fi in flist:
            if fi in indep_pos:
                mask |= (1 << indep_pos[fi])
        if mask == 0: continue
        d_e = len(flist)
        v = float(np.max(np.abs(log_psi0[A ^ mask] - log_psi0))) / d_e
        if v > M_star: M_star = v

    return F, n, lam2 / lam1, M_star, th_link_I, th_link_max

print("\n[PART 76B] EXACT SPARSE FWHT 3D VOLUME SCALING OF THEOREM WB-6 (ALL N STATES, UP TO 2x2x1 = 65,536 STATES!):")
print(f"  {'box':>6s} | {'F':>2s} {'N':>6s} | {'b=0.4407: lam2, M*, th(I), th(MAX)':>35s} | {'b=0.5410: lam2, M*, th(I), th(MAX)':>35s}")
print("  " + "-" * 94)
for (nx, ny, nz) in [(1,1,1), (2,1,1), (3,1,1), (2,2,1)]:
    guard()
    F1, n1, l1, m1, ti1, tm1 = build_3d_box_fwht(nx, ny, nz, 0.4407)
    guard()
    F2, n2, l2, m2, ti2, tm2 = build_3d_box_fwht(nx, ny, nz, 0.5410)
    print(f"  {nx}x{ny}x{nz}  | {F1:2d} {n1:6d} | {l1:.4f}, {m1:.4f}, {ti1:.4f}, {tm1:.4f}        | {l2:.4f}, {m2:.4f}, {ti2:.4f}, {tm2:.4f}")

print("\nPROBE 76 DONE in %.2fs" % (time.time() - t0))
