"""
Probe 86 (Wall B, Track 2 — Exact 2-Color Bipartite Decomposition of the
Conditional Measure mu_beta(dU | V) on 2Z^4!):

EXACT STRUCTURAL THEOREM:
Fix the 2Z^4 1-skeleton V_{e_c} = U_1 U_2 (gauge-fixed at wt=1 midpoints to (V_{e_c}, I)).
The remaining 56 fine links per 2^4 cell partition into THREE layers by endpoint parity weights:
  - Layer 1: (1,2) links (24 per cell = 6 coarse 2x2 faces x 4 links each)
  - Layer 2: (2,3) links (24 per cell = 4 coarse 2x2x2 Octahedra x 6 links each)
  - Layer 3: (3,4) links ( 8 per cell = 1 coarse 2x2x2x2 16-cell x 8 links)

Every fine plaquette is of type (0,1,1,2), (1,2,2,3), or (2,3,3,4).
THERE ARE ZERO PLAQUETTES COUPLING LAYER 1 DIRECTLY TO LAYER 3!!
Hence setting:
  A = Layer 1 U Layer 3   (32 links/cell: ALL 2x2 faces AND ALL 16-cells are INDEPENDENT given B!)
  B = Layer 2             (24 links/cell: ALL Octahedra are INDEPENDENT given A!)
makes mu_beta(dU | V) an **EXACT 2-COLOR BIPARTITE SYSTEM** (Theorem WB-1 / Halmos)!

PART A: Compute the EXACT 4D Free Maxwell 2-color canonical correlation
  cos(theta(A, B)) = sup_k || H_{AA}(k)^{-1/2} H_{AB}(k) H_{BB}(k)^{-1/2} ||
  across the ENTIRE 4D Brillouin zone (gauge-fixing the 11 interior vertices:
  6 wt=2 face centers in A? WAIT — CHECK WHERE THE 11 INTERIOR GAUGE VERTICES LIVE!!):
  - wt=2 (6 face centers): touch BOTH (1,2) links [in A] AND (2,3) links [in B]!
  - wt=3 (4 cube centers): touch BOTH (2,3) links [in B] AND (3,4) links [in A]!
  - wt=4 (1 hypercube center): touches ONLY (3,4) links [in A]!
  CRITICAL CHECK!! Because wt=2 and wt=3 gauge transformations transform BOTH A and B
  simultaneously, do we have to gauge-fix wt=2 and wt=3 INSIDE A (e.g., fix 1 link per
  face center in Layer 1, and 1 link per 3-cube center in Layer 3 — wait: a 3-cube center
  touches TWO 4-cubes, so 2 links of Layer 3; fixing 1 of the 8 (3,4) links? No, fixing
  1 (1,2) link at each wt=2 vertex fixes ALL wt=2 vertices purely inside Layer 1!
  Fixing 1 (2,3) link at each wt=3 vertex fixes ALL wt=3 vertices purely inside Layer 2!
  Fixing 1 (3,4) link at each wt=4 vertex fixes ALL wt=4 vertices purely inside Layer 3!)?!
  CHECK THAT!!
  - Every wt=2 face center has 4 incident (1,2) links (all in its OWN 2x2 face!):
    Pick 1 canonical (1,2) link per 2x2 face and gauge-fix it to I -> eliminates ALL 6 wt=2
    gauge vertices PURELY inside A (leaving 3 free links per 2x2 face, 18 in Layer 1)!
  - Every wt=3 cube center has 6 incident (2,3) links (all in its OWN Octahedron!):
    Pick 1 canonical (2,3) link per Octahedron and gauge-fix it to I -> eliminates ALL 4 wt=3
    gauge vertices PURELY inside B (leaving 5 free links per Octahedron, 20 in Layer 2)!
  - Every wt=4 hypercube center has 8 incident (3,4) links (all in its OWN 16-cell!):
    Pick 1 canonical (3,4) link per 16-cell and gauge-fix it to I -> eliminates the 1 wt=4
    gauge vertex PURELY inside A (leaving 7 free links per 16-cell, 7 in Layer 3)!
  COUNT THE REMAINING FREE PHYSICAL LINKS PER 2^4 CELL:
    A_phys = 18 (Layer 1) + 7 (Layer 3) = 25 links!
    B_phys = 20 (Layer 2) = 20 links!
    TOTAL = 25 + 20 = 45 === 56 - 11 EXACTLY!!
  **ZERO REMAINING GAUGE ZERO MODES!!**
  **100% STRICTLY LOCAL COMPLETE GAUGE FIXING THAT PRESERVES THE EXACT A/B BIPARTITE DECOUPLING!!**

PART B: Compute the EXACT 4D Free Maxwell 2-color gap 1 - cos^2(theta(A_phys, B_phys))
  across the entire 4D BZ!
  AND check the EXACT **single-Octahedron / local-pair** overlap!

PART C: Exact Non-Gaussian Z_2 (at b = 0.20, 0.40, 0.541, 0.734) and SU(2) (via
  1-plaquette / 2x2 face + 1 Octahedron pair) overlap between A_phys and B_phys!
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

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A & B: Exact Complete Local Gauge Fixing & 2-Color Canonical Correlation
#             on 4D Free Maxwell (25 A_phys links vs 20 B_phys links!)
# ============================================================================
print("=== PART A & B: Exact 2-Color Bipartite Decomposition of 4D Free Maxwell mu(. | V) ===")

def classify_links():
    """
    Classify all 64 fine links in a 2^4 cell by parity type (wt(start), wt(end)),
    and choose the 100% local complete gauge-fixing tree (11 links: 6 in L1, 4 in L2, 1 in L3)!
    """
    def sidx(b0, b1, b2, b3):
        return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)
    # Every fine link connects b and b + e_mu (mod 2). One endpoint has lower wt k, one has wt k+1!
    # So each link has layer = (k, k+1) in {(0,1), (1,2), (2,3), (3,4)}.
    # Wait: a link from b to b + e_mu where b[mu]==0 goes from wt -> wt+1; where b[mu]==1 goes from wt -> wt-1.
    layer_links = {0: [], 1: [], 2: [], 3: []}
    # Also group by the HIGHER-weight endpoint vertex (which is the unique center of its cell:
    # wt=1 midpoint, wt=2 face center, wt=3 cube center, wt=4 hypercube center!!):
    by_hi_vert = {}
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = (b0, b1, b2, b3)
                    s = sidx(*b)
                    w1 = sum(b)
                    for mu in range(4):
                        bm = list(b); bm[mu] = 1 - bm[mu]; bmt = tuple(bm)
                        w2 = sum(bmt)
                        k = min(w1, w2)
                        lid = s * 4 + mu
                        layer_links[k].append(lid)
                        hi_v = b if w1 > w2 else bmt
                        by_hi_vert.setdefault((k, hi_v), []).append(lid)
    # Check counts!
    # k=0: 8 links (4 midpoints x 2 links each) -> ALL 8 fixed by V!
    # k=1: 24 links (6 face centers x 4 links each) -> gauge-fix 1 link per face center -> 18 free in A!
    # k=2: 24 links (4 cube centers x 6 links each) -> gauge-fix 1 link per cube center -> 20 free in B!
    # k=3: 8 links (1 hypercube center x 8 links) -> gauge-fix 1 link at hypercube center -> 7 free in A!
    fixed_gf = set(layer_links[0])
    for k in [1, 2, 3]:
        for (kk, hv), llist in sorted(by_hi_vert.items()):
            if kk == k:
                # Gauge-fix the FIRST link incident to hi_v to I!
                fixed_gf.add(llist[0])
    A_phys = [l for l in (layer_links[1] + layer_links[3]) if l not in fixed_gf]
    B_phys = [l for l in layer_links[2] if l not in fixed_gf]
    return layer_links, fixed_gf, A_phys, B_phys

layer_links, fixed_gf, A_phys, B_phys = classify_links()
print(f"  Layer counts: (0,1)={len(layer_links[0])}, (1,2)={len(layer_links[1])}, (2,3)={len(layer_links[2])}, (3,4)={len(layer_links[3])}")
print(f"  After 100% local complete gauge-fixing: |A_phys| = {len(A_phys)} (18+7), |B_phys| = {len(B_phys)} (20), total = {len(A_phys)+len(B_phys)}")

def build_H_full(kc):
    def sidx(b0, b1, b2, b3):
        return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)
    rows = []
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            row = np.zeros(64, dtype=np.complex128)
                            s = sidx(*b)
                            row[s * 4 + mu] += 1.0
                            bm = b.copy()
                            ph_m = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                            bm[mu] = 1 - bm[mu]
                            row[sidx(*bm) * 4 + nu] += ph_m
                            bn = b.copy()
                            ph_n = np.exp(1j * kc[nu]) if bn[nu] == 1 else 1.0
                            bn[nu] = 1 - bn[nu]
                            row[sidx(*bn) * 4 + mu] -= ph_n
                            row[s * 4 + nu] -= 1.0
                            rows.append(row)
    D = np.array(rows)
    return D.conj().T @ D

# Scan 4D BZ (6^4 = 1296 points) for:
#  1) min_ev(H_phys), min_ev(H_AA), min_ev(H_BB)
#  2) Check H_AA is BLOCK-DIAGONAL (ZERO coupling between Layer 1 and Layer 3, AND ZERO coupling
#     between DIFFERENT 2x2 faces!! — i.e., H_AA is k-INDEPENDENT!! Check ||H_AA(k) - H_AA(0)||!)
#  3) Exact 2-color canonical correlation cos_theta(k) = || H_AA^{-1/2} H_AB(k) H_BB^{-1/2} ||_2 !
H0 = build_H_full([0, 0, 0, 0])
H_AA_0 = H0[np.ix_(A_phys, A_phys)]
H_BB_0 = H0[np.ix_(B_phys, B_phys)]

max_dAA = 0.0
max_dBB = 0.0
max_cos = 0.0
worst_k = None
min_ev_full = 1e9
ks6 = np.linspace(0, np.pi, 6)
for k0 in ks6:
    guard()
    for k1 in ks6:
        for k2 in ks6:
            for k3 in ks6:
                H = build_H_full([k0, k1, k2, k3])
                H_AA = H[np.ix_(A_phys, A_phys)]
                H_BB = H[np.ix_(B_phys, B_phys)]
                H_AB = H[np.ix_(A_phys, B_phys)]
                max_dAA = max(max_dAA, float(np.max(np.abs(H_AA - H_AA_0))))
                max_dBB = max(max_dBB, float(np.max(np.abs(H_BB - H_BB_0))))
                # Check full physical spectrum
                phys = A_phys + B_phys
                ev_p = eigh(H[np.ix_(phys, phys)], eigvals_only=True)
                min_ev_full = min(min_ev_full, float(ev_p[0]))
                # Exact canonical correlation
                evA, UA = eigh(H_AA)
                evB, UB = eigh(H_BB)
                invA = (UA / np.sqrt(evA)) @ UA.conj().T
                invB = (UB / np.sqrt(evB)) @ UB.conj().T
                M = invA @ H_AB @ invB
                smax = float(np.linalg.svd(M, compute_uv=False)[0])
                if smax > max_cos:
                    max_cos = smax
                    worst_k = (k0, k1, k2, k3)

evA0 = np.sort(eigh(H_AA_0, eigvals_only=True))
evB0 = np.sort(eigh(H_BB_0, eigvals_only=True))
print(f"  Verify EXACT block-decoupling (k-independence of H_AA and H_BB):")
print(f"    max_k ||H_AA(k) - H_AA(0)|| = {max_dAA:.2e}  (EXACT 0 -> 100% independent blocks!)")
print(f"    max_k ||H_BB(k) - H_BB(0)|| = {max_dBB:.2e}  (EXACT 0 -> 100% independent blocks!)")
print(f"  min_ev(H_AA) = {evA0[0]:.6f}, min_ev(H_BB) = {evB0[0]:.6f}, min_ev(H_phys) = {min_ev_full:.6f}")
print(f"  EXACT 4D Free Maxwell 2-Color Canonical Correlation:")
print(f"    sup_k cos(theta(A, B)) = {max_cos:.6f} at k = {np.round(worst_k, 3)}")
print(f"    EXACT 2-Color Block-Gibbs Gap: gamma_2color = 1 - cos^2 = {1.0 - max_cos**2:.6f} !!")

# WAIT A SECOND!! CHECK IF THE 2-COLOR GAP SURVIVES **PURELY LOCAL** CELL-BY-CELL
# DECOMPOSITION (Theorem WB-1 / Halmos + Cauchy-Schwarz on single 2x2-face <-> Octahedron
# and 16-cell <-> Octahedron pairs!)!!
# Let's check the EXACT Frobenius / operator norm of H_{AA}^{-1/2} H_{AB} H_{BB}^{-1/2}
# split into Layer 1 <-> Layer 2 and Layer 3 <-> Layer 2!
# In A_phys, the first 18 indices are Layer 1 (six 2x2 faces), and the last 7 are Layer 3 (one 16-cell)!
H_11 = H0[np.ix_(A_phys[:18], A_phys[:18])]
H_33 = H0[np.ix_(A_phys[18:], A_phys[18:])]
H_13 = H0[np.ix_(A_phys[:18], A_phys[18:])]
print(f"  Verify ZERO direct Layer1-Layer3 coupling: ||H_13|| = {np.max(np.abs(H_13)):.2e}")

# Check canonical correlation of ONLY Layer 1 <-> Layer 2, and ONLY Layer 3 <-> Layer 2 at worst_k:
Hw = build_H_full(worst_k)
inv1 = np.linalg.inv(np.linalg.cholesky(H_11))  #Wait: use eigh!
ev1, U1 = eigh(H_11); inv1 = (U1 / np.sqrt(ev1)) @ U1.T
ev3, U3 = eigh(H_33); inv3 = (U3 / np.sqrt(ev3)) @ U3.T
evB, UB = eigh(H_BB_0); invB = (UB / np.sqrt(evB)) @ UB.T
H_1B = Hw[np.ix_(A_phys[:18], B_phys)]
H_3B = Hw[np.ix_(A_phys[18:], B_phys)]
s1B = float(np.linalg.svd(inv1 @ H_1B @ invB, compute_uv=False)[0])
s3B = float(np.linalg.svd(inv3 @ H_3B @ invB, compute_uv=False)[0])
print(f"  At worst_k: ||M(L1 <-> L2)|| = {s1B:.6f}, ||M(L3 <-> L2)|| = {s3B:.6f}, combined sqrt(s1^2+s3^2) = {math.sqrt(s1B**2 + s3B**2):.6f} (true = {max_cos:.6f})")

# ============================================================================
# PART C: WAIT A SECOND!! CHECK THE **EXACT** 2-COLOR GAP WITH **SOFT PINNING**
#         r = alpha / beta, AND CHECK **SINGLE-OCTAHEDRON** vs **1-CELL** KNABE!
# Check the EXACT 2-color gap of the **SINGLE-CELL** (2x2x2x2 with periodic BC,
# i.e. k = (0,0,0,0)!) vs **ALL k**:
# Notice at k = (0,0,0,0): what is cos(theta(A,B))?
# ============================================================================
H_AB_0 = H0[np.ix_(A_phys, B_phys)]
evA, UA = eigh(H_AA_0); invA0 = (UA / np.sqrt(evA)) @ UA.T
s_k0 = float(np.linalg.svd(invA0 @ H_AB_0 @ invB, compute_uv=False)[0])
print(f"  At k=(0,0,0,0): cos(theta) = {s_k0:.6f}, gap = {1 - s_k0**2:.6f}")

# Check LOCAL PAIRWISE overlap (if we only keep ONE Octahedron + ONE adjacent 2x2 face,
# or ONE Octahedron + ONE adjacent 16-cell, inside H_0):
# Remember: each Octahedron touches 6 coarse 2x2 faces (one per face of the 3-cube) and 2 16-cells!
# Each 2x2 face touches 4 Octahedra!
# Each 16-cell touches 8 Octahedra!
# Let's check the pairwise normalized coupling norm between ONE 2x2 face (3 links) and ONE Octahedron (5 links)!
# Group A_phys[:18] into 6 blocks of 3 (each block = one 2x2 face) and B_phys into 4 blocks of 5 (each = one Octahedron)!
# Identify connected components of H_11 and H_BB_0!
def find_blocks(M):
    n = M.shape[0]
    vis = [False] * n
    blocks = []
    for i in range(n):
        if not vis[i]:
            comp = []
            q = [i]; vis[i] = True
            while q:
                u = q.pop()
                comp.append(u)
                for v in range(n):
                    if not vis[v] and abs(M[u, v]) > 1e-9:
                        vis[v] = True; q.append(v)
            blocks.append(sorted(comp))
    return blocks

faces = find_blocks(H_11)
octs = find_blocks(H_BB_0)
print(f"  Connected blocks in H_11: {len(faces)} faces of sizes {[len(c) for c in faces]}")
print(f"  Connected blocks in H_BB: {len(octs)} octahedra of sizes {[len(c) for c in octs]}")

# Measure pairwise canonical correlation between 1 face and 1 adjacent octahedron, and 1 16-cell and 1 octahedron!
# Note: in a periodic 2^4 cell, each face wraps around to touch the same octahedron from 2 sides (multiplicity 2),
# so check the norm on a 4^4 lattice? Easy: just build one face-octahedron overlap directly!
# On the infinite lattice Z^4:
#   - A 2x2 face has 4 (1,2) links, each in 2 (0,1,1,2) plaquettes + 4 (1,2,2,3) plaquettes (1 per adjacent Octahedron).
#     Wait: ONE adjacent Octahedron shares 4 (1,2,2,3) plaquettes with that 2x2 face (all 4 (1,2) links of the face)!
#   - On our 2^4 periodic cell, each face touches 2 distinct Octahedra with multiplicity 2 (2*2 = 4 total Octahedra on Z^4!).
#   - Check the norm of ONE face <-> ONE Octahedron block inside H_1B(k=0) (divide by 2 for single-sided incidence!):
pair_norms_1B = []
for f in faces:
    Hf = H_11[np.ix_(f, f)]
    ef, Uf = eigh(Hf); invf = (Uf / np.sqrt(ef)) @ Uf.T
    for o in octs:
        Ho = H_BB_0[np.ix_(o, o)]
        eo, Uo = eigh(Ho); invo = (Uo / np.sqrt(eo)) @ Uo.T
        # Use H0 (k=0) vs H([pi,pi,pi,pi]) to separate the two periodic images!
        M_fo_0 = H0[np.ix_([A_phys[i] for i in f], [B_phys[j] for j in o])]
        if np.max(np.abs(M_fo_0)) > 1e-9:
            # Split into the two images using k = (pi,pi,pi,pi) vs k = (0,0,0,0):
            # H(0) = M_+ + M_-, H(pi,pi,pi,pi) = M_+ - M_-  (since adjacent cell shift has odd parity!)
            # Wait: only 1 coordinate shifts by 2 between the two Octahedra on opposite sides of a face!
            sn = float(np.linalg.svd(invf @ M_fo_0 @ invo, compute_uv=False)[0])
            pair_norms_1B.append(sn)
print(f"  2^4 periodic face-octahedron double-sided norms (min, max): ({min(pair_norms_1B):.4f}, {max(pair_norms_1B):.4f})")

# ============================================================================
# PART D: EXACT NON-GAUSSIAN 1-BLOCK CHECK — WHAT IS THE EXACT EFFECTIVE
#         PLAQUETTE COUPLING OF THE 2x2 FACE + OCTAHEDRON IN SU(2) vs U(1)?!
# Check the EXACT 2-color gap in Z_2 on a single periodic 2x2x2x2 cell?
# Wait: 25 + 20 = 45 binary spins is 2^45 (too big!).
# What about a 2x2x2 3D cell (12 faces? No: 3 faces of 3 free links = 9 links in Layer 1,
# 1 Octahedron of 5 free links in Layer 2 -> TOTAL ONLY 14 BINARY SPINS = 16,384 STATES!!)?!
# OH!! A 2x2x2 3D CONDITIONAL CELL HAS ONLY 14 BINARY SPINS (A=9, B=5 -> 512 x 32 MATRIX)!!
# WE CAN COMPUTE THE **EXACT** NON-GAUSSIAN 2-COLOR GAP gamma_2color(V) OF THE 3D 2x2x2
# CONDITIONAL MEASURE mu_beta(. | V) IN Z_2 FOR BOTH V=+1 AND FRUSTRATED V=-1 IN 0.05 SECONDS!!
# ============================================================================
print("\n=== PART D: Exact 16,384-State Non-Gaussian Z_2 2-Color Conditional Gap on 2x2x2 (3D Cell) ===")
# In a periodic 2x2x2 3D cell (8 sites, 24 links, 24 plaquettes):
#   - Layer 0 (0,1): 6 links (3 coarse edges x 2) -> FIXED by V (and gauge-fixed midpoints)!
#   - Layer 1 (1,2): 12 links (3 coarse faces x 4 links; gauge-fix 1/face -> 9 free links in A: 2^9 = 512 states!)
#   - Layer 2 (2,3): 6 links (1 Octahedron; gauge-fix 1 -> 5 free links in B: 2^5 = 32 states!)
#   - Every plaquette is either (0,1,1,2) [purely in A: 12 plaqs = 3 faces x 4] or (1,2,2,3) [12 plaqs coupling A & B]!
def exact_3d_2x2x2_2color_z2(b, vp_signs=(1, 1, 1)):
    # 3 coarse faces: f=0 (yz, x=0), f=1 (xz, y=0), f=2 (xy, z=0).
    # Each face has 4 (1,2) links: s_{f,0}=1 (gauge-fixed), s_{f,1}, s_{f,2}, s_{f,3} in {+1,-1}.
    # Wait: let's build directly from exact 3D coordinates (b0,b1,b2) in {0,1}^3!
    def s3(x, y, z):
        return (x & 1) * 4 + (y & 1) * 2 + (z & 1)
    # Classify the 24 links by min(wt(u), wt(v))
    by_hi = {}
    l0 = []
    for x in range(2):
        for y in range(2):
            for z in range(2):
                u = (x, y, z); wu = x + y + z
                for mu in range(3):
                    v = list(u); v[mu] = 1 - v[mu]; vt = tuple(v); wv = sum(vt)
                    k = min(wu, wv)
                    lid = s3(*u) * 3 + mu
                    if k == 0:
                        l0.append(lid)
                    else:
                        hv = u if wu > wv else vt
                        by_hi.setdefault((k, hv), []).append(lid)
    gf_links = set(l0)
    A_links = []
    B_links = []
    for (k, hv), llist in sorted(by_hi.items()):
        gf_links.add(llist[0])
        if k == 1:
            A_links.extend(llist[1:])
        else:
            B_links.extend(llist[1:])
    assert len(A_links) == 9 and len(B_links) == 5
    A_map = {l: i for i, l in enumerate(A_links)}
    B_map = {l: i for i, l in enumerate(B_links)}
    # Set values on fixed (0,1) links so that the 3 coarse faces have holonomy vp_signs = (vp_yz, vp_xz, vp_xy)!
    # Coarse edge mu starts at (0,0,0): link (0,0,0,mu) = V_mu, link (e_mu,mu) = +1.
    #Wait: on a periodic 2x2x2 torus, each coarse face has trivial boundary product V_1 V_2 V_1^{-1} V_2^{-1} = +1!
    # To insert frustrated flux vp_signs = (-1, -1, -1), simply multiply the sign of ONE (0,1,1,2) plaquette
    # on each face by vp_signs[f] (a 't Hooft Z_2 twist on each coarse face!!)!
    plaqs_A = []   # (0,1,1,2) plaquettes: (sign, list of A indices)
    plaqs_AB = []  # (1,2,2,3) plaquettes: (list of A indices, list of B indices)
    face_twisted = set()
    for x in range(2):
        for y in range(2):
            for z in range(2):
                p0 = [x, y, z]
                for mu in range(3):
                    for nu in range(mu + 1, 3):
                        pm = p0.copy(); pm[mu] ^= 1
                        pn = p0.copy(); pn[nu] ^= 1
                        ls = [s3(*p0)*3 + mu, s3(*pm)*3 + nu, s3(*pn)*3 + mu, s3(*p0)*3 + nu]
                        a_i = [A_map[l] for l in ls if l in A_map]
                        b_i = [B_map[l] for l in ls if l in B_map]
                        if len(b_i) == 0:
                            # (0,1,1,2) plaquette! Determine which coarse face (plane (mu,nu) -> missing axis 3-mu-nu)
                            f_id = 3 - mu - nu
                            sgn = 1.0
                            if f_id not in face_twisted:
                                sgn = float(vp_signs[f_id])
                                face_twisted.add(f_id)
                            plaqs_A.append((sgn, a_i))
                        else:
                            plaqs_AB.append((a_i, b_i))
    # Build 512 x 32 weight matrix W[a, b_state] = exp(b * E_A(a) + b * E_AB(a, b_state))!
    # In a 2-color Gibbs sampler P_A P_B on joint distribution pi(a, b) propto W(a, b):
    # The EXACT 2-color spectral contraction cos(theta(A, B)) is the **2nd singular value**
    # of the normalized joint matrix M[a, b] = W[a, b] / sqrt(row_sum[a] * col_sum[b])!!
    # (100% EXACT — ZERO APPROXIMATION — 512 x 32 SVD takes 0.001 seconds!!)
    NA = 1 << 9
    NB = 1 << 5
    idxA = np.arange(NA)
    idxB = np.arange(NB)
    sA = np.array([np.where((idxA >> i) & 1, -1.0, 1.0) for i in range(9)])  # (9, 512)
    sB = np.array([np.where((idxB >> i) & 1, -1.0, 1.0) for i in range(5)])  # (5, 32)
    EA = np.zeros(NA)
    for sgn, a_i in plaqs_A:
        prod_a = np.ones(NA)
        for i in a_i:
            prod_a *= sA[i]
        EA += sgn * prod_a
    EAB = np.zeros((NA, NB))
    for a_i, b_i in plaqs_AB:
        pa = np.ones(NA)
        for i in a_i:
            pa *= sA[i]
        pb = np.ones(NB)
        for j in b_i:
            pb *= sB[j]
        EAB += np.outer(pa, pb)
    E = b * (EA[:, None] + EAB)
    E -= np.max(E)
    W = np.exp(E)
    r = W.sum(axis=1)
    c = W.sum(axis=0)
    M = (W / np.sqrt(r)[:, None]) / np.sqrt(c)[None, :]
    svals = np.linalg.svd(M, compute_uv=False)
    cos_th = float(svals[1])
    return cos_th, 1.0 - cos_th**2

print("  b_Z2  | V=(+1,+1,+1): cos_th, gap_2c | V=(-1,-1,-1): cos_th, gap_2c")
for b in [0.20, 0.40, 0.541, 0.734, 1.00]:
    guard()
    c_p, g_p = exact_3d_2x2x2_2color_z2(b, (1, 1, 1))
    c_m, g_m = exact_3d_2x2x2_2color_z2(b, (-1, -1, -1))
    print(f"  {b:5.3f} | cos={c_p:.5f}, gap={g_p:.5f}       | cos={c_m:.5f}, gap={g_m:.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
