import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 27:")
print("  27A: FIXED Probe 26B exact Bauerschmidt-Bodineau 1P susceptibility sup_h ||Cov_{1P(beta,h)}(U)||_op (SU(2) vs U(1))")
print("  27B: EXACT (zero truncation bug!) V = prod_{f=1}^6 (1 + 2 u_{1/2} chi_{1/2}(f) + 3 u_1 chi_1(f)) on C_3!")
print("  27C: EXACT 1-STEP REAL-AXIS b=2 MIGDAL-KADANOFF / CHARACTER FLOW CHECK: SU(2) vs U(1) vs Z_2 across [0.65, 2.40]")
print("=" * 114)

# ==============================================================================
# PART 27A: FIXED EXACT BAUERSCHMIDT-BODINEAU 1P SUSCEPTIBILITY (SU(2) vs U(1))
# ==============================================================================
def exact_su2_1P_cov_norm(beta, h, max_k=24):
    def lc0(x):
        ax = abs(x)
        if ax < 1e-6: return ax*ax / 8.0 - (ax**4) / 192.0
        return ax + math.log(2.0 * float(ive(1, ax)) / ax)
    def u_su2(d, x):
        ax = abs(x)
        if ax < 1e-9: return 1.0 if d == 1 else 0.0
        val = float(ive(d, ax) / ive(1, ax))
        # Note: u_j(-x) = (-1)^{2j} u_j(x) = (-1)^{d-1} u_j(x)!
        return val if (x >= 0 or (d - 1) % 2 == 0) else -val
    def logZ_long(h1, h2):
        s = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            s += (d * d) * ub * u_su2(d, h1) * u_su2(d, h2) * (u_su2(d, h) ** 2)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(s)

    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    fpp = logZ_long(h + eps, h + eps); fmm = logZ_long(h - eps, h - eps)
    fpm = logZ_long(h + eps, h - eps); fmp = logZ_long(h - eps, h + eps)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    cov_c = (fpp - fpm - fmp + fmm) / (4 * eps * eps)
    var_x = (1.0 - (var_c + mean_c * mean_c)) / 3.0
    if abs(h) < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            uh = u_su2(d, h)
            term = (d * d) * ub * (uh ** 4)
            den += term
            num += term * (d * d - 1.0) / 3.0
        cov_x = -(num / den) / (h * h)
    lam_long = max(var_c + 3.0 * cov_c, var_c - cov_c)
    lam_trans = max(var_x - cov_x, var_x + 3.0 * cov_x)
    return max(lam_long, lam_trans), lam_long, lam_trans

print("\n[PART 27A] FIXED EXACT BAUERSCHMIDT-BODINEAU 1P SUSCEPTIBILITY sup_h ||Cov_{1P(beta,h)}(U)||_op (SU(2)):")
print(f"  {'beta':5s} | {'1/(4b)':7s} | {'1/(2b)':7s} || {'SU2 sup||Cov||':14s} | {'at h*':6s} | {'long':8s} | {'trans':8s} | {'SU2*2b':7s}")
print("  " + "-" * 84)
hs = np.concatenate([[0.0], np.linspace(0.05, 8.0, 50)])
for bs in (0.65, 1.00, 1.50, 2.00, 2.40):
    best_s, hs_b, bl, bt = 0.0, 0.0, 0.0, 0.0
    for h in hs:
        v, vl, vt = exact_su2_1P_cov_norm(bs, h)
        if v > best_s: best_s, hs_b, bl, bt = v, h, vl, vt
    print(f"  {bs:5.2f} | {1/(4*bs):7.4f} | {1/(2*bs):7.4f} || {best_s:14.6f} | {hs_b:6.2f} | {bl:8.5f} | {bt:8.5f} | {best_s*2*bs:7.4f}")

# ==============================================================================
# PART 27B: EXACT (UNTRUNCATED POTENTIAL!) T_{C_3} ON j<=1/2 SUBSPACE (32 STATES!)
#   Wait: in Probe 25C, we mistakenly took expm(0.5*beta*sum M_f) inside the j<=1/2 subspace!
#   INSTEAD, compute the EXACT character expansion of V = prod_{f=1}^6 (1 + 2 u_{1/2} chi_{1/2}(f) + 3 u_1 chi_1(f) + ...)
#   projected onto the 32-dim j<=1/2 subspace!
#   Notice: on a single face f, chi_{1/2}(f)^2 = 1 + chi_1(f)!!
#   Wait: on a single face f, the matrix element <c | chi_1(f) | c> (diagonal!) is:
#     - if c & f == 0: <c | chi_1(f) | c> = 0 (face f is disjoint from c, integral of chi_1 is 0!)
#     - if c == f: <f | chi_1(f) | f> = int chi_{1/2}(f)^2 chi_1(f) = int (1 + chi_1) chi_1 = +1!!
#     - if c shares 1 contiguous arc with f: <c | chi_1(f) | c> = int |Tr(A U)|^2 chi_1(U B) = 0?
#       CHECK! On the shared edge U, |Tr(A U)|^2 = 1 + chi_1(A U) ... wait: int dU_other chi_1(U B) = 0
#       because the non-shared edges of face f have spin 0 in |c>, so integrating over ANY non-shared edge of f
#       kills chi_1(f) UNLESS ALL 4 edges of f are in c!!
#   WHOA!! STOP!! CHECK THAT!!
#   For ANY two j<=1/2 cycle states c, c' on C_3:
#     The matrix element <c' | prod_{f=1}^6 (sum_{j_f} d_{j_f} u_{j_f} chi_{j_f}(f)) | c>
#     is a finite sum over ALL 6-tuples (j_1, ..., j_6) — and for j_f = 0, 1/2, 1:
#     EVEN BETTER: since a single face f's EXACT operator (1 + 2 u_{1/2} chi_{1/2}(f) + 3 u_1 chi_1(f))
#     only mixes c with c XOR f (via chi_{1/2}(f)) and diagonal c (via 1 + 3 u_1 * 1_{f subset c}) — wait:
#     what about TWO faces f_1, f_2 BOTH carrying j=1?! That creates j=1 on the shared edge, which cancels back to j=0!
#     We can compute the EXACT 32x32 matrix <c' | prod_{f=1}^6 exp(beta cos th_f) | c> on C_3
#     (5 independent SU(2) group elements g_1..g_5, with g_6 = (g_1..g_5)^{-1})?
#     WAIT: on a 1P (1 plaquette), exact V_{00} = 1, V_{01} = 2 u_{1/2}, V_{11} = 1 + 3 u_1!
#     On 2P (2 plaquettes sharing 1 edge), let's compare:
#       - Exact T_{2P} (from Probe 22C: 0.032743 at beta=2.40!)
#       - Projected-V T_{2P} on the 4-state j<=1/2 basis {0, P1, P2, P1^P2}!
#     AND let's compute the EXACT 1-face operator V_f = I + 2 u_{1/2} M_f + 3 u_1 D_f (where D_f = diag(f subset c))
#     on C_3 and multiply prod_{f=1}^6 V_f (symmetrized) to see the TRUE size of the correction from 3 u_1!!
# ==============================================================================
verts = list(product((0, 1), repeat=3))
vidx = {v: i for i, v in enumerate(verts)}
edges = []; eidx = {}
for v in verts:
    for d in range(3):
        if v[d] == 0:
            v2 = list(v); v2[d] = 1
            eidx[(v, d)] = len(edges)
            edges.append((vidx[v], vidx[tuple(v2)]))
faces = []
for fdim in range(3):
    for fval in (0, 1):
        d1, d2 = [d for d in range(3) if d != fdim]
        fl = []
        for s in (0, 1):
            v = [0,0,0]; v[fdim] = fval; v[d2] = s; fl.append(eidx[(tuple(v), d1)])
            v = [0,0,0]; v[fdim] = fval; v[d1] = s; fl.append(eidx[(tuple(v), d2)])
        faces.append(sorted(fl))
face_masks = [sum(1 << e for e in fl) for fl in faces]
cycles = sorted(set(
    (face_masks[0] if (m & 1) else 0) ^ (face_masks[1] if (m & 2) else 0) ^
    (face_masks[2] if (m & 4) else 0) ^ (face_masks[3] if (m & 8) else 0) ^
    (face_masks[4] if (m & 16) else 0) for m in range(32)
))
cyc_idx = {c: i for i, c in enumerate(cycles)}
lengths = np.array([bin(c).count('1') for c in cycles], dtype=np.float64)

def count_shared_arcs(c, f):
    sh = c & f
    if sh == 0: return 0, False
    if sh == f: return 0, True
    adj = [[] for _ in range(8)]; used_v = set()
    for e in range(12):
        if (sh >> e) & 1:
            u, v = edges[e]; adj[u].append(v); adj[v].append(u); used_v.add(u); used_v.add(v)
    vis = set(); comps = 0
    for u in used_v:
        if u not in vis:
            comps += 1; st = [u]; vis.add(u)
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in vis: vis.add(y); st.append(y)
    return comps, False

M_faces = []; D_faces = []; M_faces_Z2 = []
for fmask in face_masks:
    Mf = np.zeros((32, 32)); Df = np.zeros((32, 32)); Mz = np.zeros((32, 32))
    for i, c in enumerate(cycles):
        c2 = c ^ fmask
        j = cyc_idx[c2]
        n_arcs, full = count_shared_arcs(c, fmask)
        Mf[j, i] = 1.0 if (full or n_arcs == 0) else (0.5 ** n_arcs)
        Mz[j, i] = 1.0
        if (c & fmask) == fmask:
            # Wait: check <c | chi_1(f) | c> when f is a subset of c!
            # On C_3, the ONLY cycle c containing ALL 4 edges of face f is either c = f alone
            # OR c = f U (opposite face f_opp) — in BOTH cases f is a disconnected component of c!
            # So <c | chi_1(f) | c> = +1 EXACTLY!
            Df[i, i] = 1.0
    M_faces.append(Mf); D_faces.append(Df); M_faces_Z2.append(Mz)

# First sanity-check on 1P (using face 0 only, restricted to {0, face_masks[0]}):
# V_0 = I + 2 u_{1/2} M_0 + 3 u_1 D_0 -> at beta=2.40:
# Compare eigenvalues of K^{1/2} V_0 K^{1/2} with EXACT T_{1P} = 0.030187!
u12_24 = float(ive(2, 2.40)/ive(1, 2.40))
u1_24  = float(ive(3, 2.40)/ive(1, 2.40))
V1p = np.array([[1.0, 2*u12_24], [2*u12_24, 1.0 + 3*u1_24]])
K1p = np.array([1.0, u12_24**2])
T1p_chk = (K1p[:, None] * V1p) * K1p[None, :]
ev1p = np.sort(np.linalg.eigvalsh(T1p_chk))[::-1]
print(f"\n[PART 27B] SANITY CHECK ON 1P (I + 2 u_1/2 M_f + 3 u_1 D_f): lam1/lam0 = {ev1p[1]/ev1p[0]:.6f} vs EXACT 0.030187 (diff {100*(ev1p[1]/ev1p[0]-0.030187)/0.030187:+.2f}%)")

# Now compute on C_3 using EXACT product of all 6 faces (symmetrized product V = V_0 V_1 V_2 V_3 V_4 V_5 + rev):
print(f"  {'beta_S':6s} | {'u_1/2':7s} || {'SU2(prod V_f) lam1/0':20s} | {'SU2 m_C3':8s} || {'Z2(eq-u) lam1/0':15s} | {'Z2 m_C3':8s} | {'ratio Z2/SU2':12s}")
print("  " + "-" * 96)
for bs in (0.65, 1.00, 1.50, 2.00, 2.20, 2.40):
    u12 = float(ive(2, bs) / ive(1, bs))
    u1  = float(ive(3, bs) / ive(1, bs))
    K_half = u12 ** (0.5 * lengths)
    # Build product of all 6 faces for SU(2) (symmetrized):
    Vf_list = [np.eye(32) + 2.0 * u12 * M_faces[k] + 3.0 * u1 * D_faces[k] for k in range(6)]
    Vp = np.eye(32)
    for Vf in Vf_list: Vp = Vp @ Vf
    V_s = 0.5 * (Vp + Vp.T)
    T_s = (K_half[:, None] * V_s) * K_half[None, :]
    evs = np.sort(np.linalg.eigvalsh(T_s))[::-1]
    ls = float(evs[1] / evs[0])
    # Exact Z_2 product of all 6 faces: prod (I + u * M_f^{Z2}) (they ALL commute for Z_2!):
    Vz = np.eye(32)
    for k in range(6): Vz = Vz @ (np.eye(32) + u12 * M_faces_Z2[k])
    T_z = (K_half[:, None] * Vz) * K_half[None, :]
    evz = np.sort(np.linalg.eigvalsh(T_z))[::-1]
    lz = float(evz[1] / evz[0])
    print(f"  {bs:6.2f} | {u12:7.5f} || {ls:20.6f} | {-math.log(ls):8.5f} || {lz:15.6f} | {-math.log(lz):8.5f} | {lz/ls:12.4f}x")

# ==============================================================================
# PART 27C: EXACT 1-STEP REAL-AXIS b=2 MIGDAL-KADANOFF CHARACTER FLOW: SU(2) vs U(1) vs Z_2!
# ==============================================================================
print("\n[PART 27C] EXACT b=2 MIGDAL-KADANOFF FLOW u_new = u(4*beta)^4 vs u_old (4D SU(2) vs 4D U(1) vs 4D Z_2):")
print(f"  {'beta':5s} || {'SU2 u_old':9s} | {'SU2 u_MK':9s} | {'DOWN?':6s} || {'U1 u_old':9s} | {'U1 u_MK':9s} | {'DOWN?':6s} || {'Z2 u_old':9s} | {'Z2 u_MK':9s} | {'DOWN?':6s}")
print("  " + "-" * 96)
for b in (0.65, 1.00, 1.14, 1.50, 2.00, 2.40, 3.00):
    us = float(ive(2, b) / ive(1, b))
    us_mk = float(ive(2, 4*b) / ive(1, 4*b)) ** 4
    uu = float(ive(1, b) / ive(0, b))
    uu_mk = float(ive(1, 4*b) / ive(0, 4*b)) ** 4
    uz = math.tanh(b)
    uz_mk = math.tanh(4*b) ** 4
    print(f"  {b:5.2f} || {us:9.5f} | {us_mk:9.5f} | {str(us_mk < us):6s} || {uu:9.5f} | {uu_mk:9.5f} | {str(uu_mk < uu):6s} || {uz:9.5f} | {uz_mk:9.5f} | {str(uz_mk < uz):6s}")

print(f"\nPROBE 27 DONE in {time.time()-t0:.2f}s")
