import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 50: EXACT 256-STATE C_3 EVEN-STAR GLAUBER GAP & THEOREM WB-5 + WB-1+ + WB-4 4D REACH!")
print("  50A: Exact 256-state Z_2 C_3 4-star Glauber gap gamma_{C_3}^{star} & 1-star-additive gap gamma_{C_3}^{star,add}")
print("       (4 even corners x 3 interior links each = 12 links / 4 even-vertex gauge flips = 256 EXACT states!!)")
print("  50B: Exact 3D C_3 Star-Knabe (4*g - 3) + 1/6-link comparison vs Theorem WB-5 threshold 2*u^2/sqrt(1-u^4)!")
print("  50C: Exact 4-link 2x2 planar block (2 even stars = 16 states) & 4D Proca/FM star-Knabe acid test!")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

# --------------------------------------------------------------------------------------
# PART 50A: EXACT 256-STATE Z_2 C_3 (UNIT 3D CUBE) 4-STAR GLAUBER GAP!
# Unit cube C_3 = [0,1]^3 has 8 vertices:
#   4 EVEN vertices (x+y+z even):
#     v0 = (0,0,0), v1 = (1,1,0), v2 = (1,0,1), v3 = (0,1,1)
#   4 ODD vertices (x+y+z odd):
#     w0 = (1,0,0), w1 = (0,1,0), w2 = (0,0,1), w3 = (1,1,1)
# Each even vertex v_a (a = 0..3) has 3 interior links (connecting v_a to the 3 odd vertices != opposite(v_a))!
# Specifically:
#   v0=(0,0,0) connects to w0=(1,0,0), w1=(0,1,0), w2=(0,0,1)   [3 links: (0,0), (0,1), (0,2)]
#   v1=(1,1,0) connects to w0=(1,0,0), w1=(0,1,0), w3=(1,1,1)   [3 links: (1,0), (1,1), (1,2)]
#   v2=(1,0,1) connects to w0=(1,0,0), w2=(0,0,1), w3=(1,1,1)   [3 links: (2,0), (2,1), (2,2)]
#   v3=(0,1,1) connects to w1=(0,1,0), w2=(0,0,1), w3=(1,1,1)   [3 links: (3,0), (3,1), (3,2)]
# Total = 12 links, partitioned into 4 disjoint 3-link sub-stars S_0, S_1, S_2, S_3!
# Wait: in the full 3D lattice, each even vertex v_a ALSO has 3 exterior links (which are FIXED when we restrict to C_3!).
# Under the even-vertex gauge flip g_{v_a} in {+1, -1} (flipping ALL 6 links of v_a = 3 interior + 3 exterior!),
# Wait: since the 3 exterior links are FIXED (or enter via the 6 exterior plaquettes + temporal star kernel K_star!),
# fixing the 3 exterior links BREAKS the flip symmetry of the 3 interior links — UNLESS we keep the 3 exterior links
# fixed AND include the exact even-star temporal weight K_star(S_{-1}, S_0)^2 = cosh(b*(sum_int + sum_ext))^2!
# Wait: with the 3 exterior links FIXED, the 3 interior links of v_a have 2^3 = 8 states, wait:
#   - If sum_ext == 0? No, 3 Z_2 spins have sum_ext in {-3, -1, +1, +3}!
#   - Even better: if we DO NOT fix the 3 exterior links (i.e., we gauge-fix the even-vertex flip by fixing ONE
#     interior link of each star, say when there are NO exterior links -> 2^2 = 4 states per star -> 4^4 = 256 states!),
#     that's the PURE isolated C_3 cube (6 faces, 4 stars, 256 states)!
#   - AND with exterior fields (say h_ext on each interior link from exterior plaquettes + temporal star kernel!),
#     let's compute BOTH:
#       (1) Pure isolated C_3 (zero exterior fields, mod 4 even-vertex gauge flips = 256 states)
#       (2) Full 12-link C_3 (4096 states, WITH explicit exterior plaquette fields + K_star^2 temporal pinning!!)!
#     Wait: 4096 states with 4-star block Glauber ONLY needs 4 block-diagonal projections (each block has size 8x8 ->
#     computing H_star @ v takes 0.2 ms!!), so Lanczos / eigsh on 4096 states takes 0.05 seconds!!
#     LET'S DO **BOTH** 256-STATE ISOLATED C_3 AND 4096-STATE FULL-EXTERNAL-FIELD C_3 (100% EXACT)!!
# --------------------------------------------------------------------------------------

# Map the 12 edges of C_3 grouped by the 4 even stars (3 edges per star):
# Star 0 (v0=000): e0=(000-100), e1=(000-010), e2=(000-001)
# Star 1 (v1=110): e3=(110-100), e4=(110-010), e5=(110-111)
# Star 2 (v2=101): e6=(101-100), e7=(101-001), e8=(101-111)
# Star 3 (v3=011): e9=(011-010), e10=(011-001), e11=(011-111)
# Verify the 6 faces of C_3 (each face connects 2 even stars via 2 links from each star!):
#   z=0 (v0, v1): e0, e1, e3, e4  (edges (000-100)-(100-110)-(110-010)-(010-000)) -> stars (0, 1)
#   y=0 (v0, v2): e0, e2, e6, e7  -> stars (0, 2)
#   x=0 (v0, v3): e1, e2, e9, e10 -> stars (0, 3)
#   x=1 (v1, v2): e3, e5, e6, e8  -> stars (1, 2)
#   y=1 (v1, v3): e4, e5, e9, e11 -> stars (1, 3)
#   z=1 (v2, v3): e7, e8, e10, e11 -> stars (2, 3)
C3_FACES = [
    (0, 1, 3, 4),
    (0, 2, 6, 7),
    (1, 2, 9, 10),
    (3, 5, 6, 8),
    (4, 5, 9, 11),
    (7, 8, 10, 11),
]
# Verify every edge appears in exactly 2 faces!
ecount = [0] * 12
for f in C3_FACES:
    for e in f:
        ecount[e] += 1
assert all(c == 2 for c in ecount)

def exact_c3_4star_gap_z2(b, mode="isolated"):
    """Exact 4-star Glauber gap H_{C3}^{star} = (1/4) sum_{a=0}^3 (I - P_{S_a}) on Z_2 C_3!
    Wait: normalize H = sum_{a=0}^3 (I - P_{S_a}) (unnormalized, so single-star gap = 1, Knabe uses 4*gamma - 3
    where gamma = gap(H_{C3}) <= 1? WAIT A SECOND!! CHECK NORMALIZATION OF KNABE!!
    In H_{C3} = sum_{a=0}^3 (I - P_{S_a}): at b = 0 (independent stars!), the 4 projectors P_{S_a} commute,
    so the lowest nonzero eigenvalue of sum_{a=0}^3 (I - P_{S_a}) is **1.000** (NOT 4.000!!)!
    YES!! On independent coordinates, sum_a (I - P_a) has gap == 1.000, and 4*gamma - 3 == 1.000!
    """
    if mode == "isolated":
        # Fix 1 link per star (e2=e5=e8=e11=+1) -> 8 bits -> 256 states!
        # Wait: 4 stars, each has 2 bits (4 states: s_a in 0..3)!
        n = 256
        S_idx = np.arange(n, dtype=np.int32)
        # Reconstruct 12 link signs (+1 or -1)
        L = np.ones((n, 12), dtype=np.float64)
        bit_pos = [0, 1, None, 2, 3, None, 4, 5, None, 6, 7, None]
        for e, bp in enumerate(bit_pos):
            if bp is not None:
                L[:, e] = np.where((S_idx & (1 << bp)) == 0, 1.0, -1.0)
        energy = np.zeros(n, dtype=np.float64)
        for (e1, e2, e3, e4) in C3_FACES:
            energy += L[:, e1] * L[:, e2] * L[:, e3] * L[:, e4]
        w = np.exp(b * energy)
        w /= w.sum()
        # Build exact 256x256 symmetric operator H = sum_{a=0}^3 (I - P_a) in L^2(w):
        # In L^2(w), (P_a)_{ij} = sqrt(w_i w_j) / W_fiber for i, j in same fiber (differing only in star a's 2 bits)!
        H = 4.0 * np.eye(n)
        for a in range(4):
            mask_star = 3 << (2 * a)
            mask_rest = 255 ^ mask_star
            # Group by rest bits (64 fibers of size 4)
            for rest in range(256):
                if (rest & mask_star) != 0:
                    continue
                idxs = [rest | (s << (2 * a)) for s in range(4)]
                wf = w[idxs]
                sw = np.sqrt(wf / wf.sum())
                H[np.ix_(idxs, idxs)] -= np.outer(sw, sw)
        ev = eigh(H, eigvals_only=True)
        assert abs(ev[0]) < 1e-11
        g_full = float(ev[1])

        # Also compute 1-STAR-ADDITIVE gap gamma_{C3}^{star, add}:
        # Subspace of functions f(S_0, S_1, S_2, S_3) = sum_{a=0}^3 f_a(S_a) (dim = 4*4 - 3 = 13, orthogonal to const -> 12 dims!)
        # Build basis matrix B (256 x 12) in L^2(w): for each star a, 3 non-constant indicator/Walsh functions of S_a!
        cols = []
        for a in range(4):
            sa = (S_idx >> (2 * a)) & 3
            for val in range(1, 4):
                v = (sa == val).astype(np.float64)
                # Center wrt w
                v -= np.sum(w * v)
                cols.append(v * np.sqrt(w))
        B = np.column_stack(cols)  # (256, 12)
        G_B = B.T @ B
        E_B = B.T @ (H @ B)
        ev_add = eigh(E_B, G_B, eigvals_only=True)
        g_add = float(ev_add[0])
        return g_full, g_add

    else:
        # Full 4096-state C_3 WITH explicit external fields & K_star^2 temporal pinning!
        # Each star a has 3 interior links (3 bits -> 8 states). Total 12 bits = 4096 states.
        # mode in {"ext_aligned", "ext_frust", "ext_zero_kstar"}:
        #   - Each interior link e belongs to 2 exterior spatial plaquettes (total 2*b external field if aligned,
        #     or mixed/frustrated if some are -1!).
        #   - In Half-Temporal Gauge (WB-5), each star a ALSO has 3 FIXED exterior links (say all +1 -> sum_ext = +3)
        #     and temporal kernel K_star(I, S_a)^2 = cosh(b * (sum_int_a + sum_ext_a))^2 (or at worst-case ext links:
        #     sum_ext = +1, so cosh(b*(sum_int + 1))^2)!
        #   - Also exterior plaquettes touching 2 interior links of star a? Wait: an exterior plaquette touches
        #     EITHER 1 interior link (2 exterior plaquettes per interior link!) OR 0 interior links!
        #     (Because the 3 interior links of star a already span the 3 internal faces of C_3 at vertex v_a;
        #      the other 9 faces of star a each use 1 interior + 1 exterior link (6 faces) or 2 exterior links (3 faces)!)
        #     WHOA!! CHECK THAT COUNT!!
        #       Star a has 3 interior links + 3 exterior links:
        #       - C(3,2) = 3 faces with 2 interior links (INSIDE C_3!)
        #       - 3*3 - 3(opposite pairs) = 6 faces with 1 interior + 1 exterior link (2 per interior link!)
        #       - C(3,2) = 3 faces with 2 exterior links (constant once exterior links are fixed!)
        #     Total = 3 + 6 + 3 = 12 plaquettes!! 100% EXACT!!
        #     So for fixed exterior links, the 6 boundary plaquettes give a 1-link external field h_e in {-2b, 0, +2b}
        #     on EACH of the 12 interior links of C_3, AND the temporal star kernels give
        #     K_star(S_{-1}, S_0) * K_star(S_0, S_1) = cosh(b*(sum_int_a + cL)) * cosh(b*(sum_int_a + cR))!
        n = 4096
        S_idx = np.arange(n, dtype=np.int32)
        L = np.zeros((n, 12), dtype=np.float64)
        for e in range(12):
            L[:, e] = np.where((S_idx & (1 << e)) == 0, 1.0, -1.0)
        energy = np.zeros(n, dtype=np.float64)
        for (e1, e2, e3, e4) in C3_FACES:
            energy += L[:, e1] * L[:, e2] * L[:, e3] * L[:, e4]
        log_w = b * energy

        if mode == "ext_aligned":
            # All exterior links +1, all boundary staples +1, temporal boundaries I, I
            log_w += 2.0 * b * np.sum(L, axis=1)
            for a in range(4):
                sa = L[:, 3*a] + L[:, 3*a+1] + L[:, 3*a+2]
                log_w += 2.0 * np.log(np.cosh(b * (sa + 3.0)))
        elif mode == "ext_frust":
            # Worst-case frustrated external fields: half of links +2b, half -2b (antiparallel on each face!)
            # Assign signs so every face of C_3 has product of external fields = -1 (or alternating +-2b on stars)!
            # Actually maximize frustration: star 0 (+), star 1 (-), star 2 (+), star 3 (-) on 1 link each ->
            # specifically flip sign on links e0, e3, e7, e11 (1 per star) -> 4 faces have 1 flipped link (frustrated!)
            h_sgn = np.array([+1, +1, +1, -1, +1, +1, +1, -1, +1, +1, +1, -1], dtype=np.float64)
            log_w += 2.0 * b * (L @ h_sgn)
            for a in range(4):
                sa = L[:, 3*a] + L[:, 3*a+1] + L[:, 3*a+2]
                # Weakest temporal pinning: cL = +1, cR = -1 (sum_ext = +-1)
                log_w += np.log(np.cosh(b * (sa + 1.0))) + np.log(np.cosh(b * (sa - 1.0)))
        elif mode == "ext_zero_kstar":
            # Zero spatial ext fields, weakest temporal pinning (cL=+1, cR=-1)
            for a in range(4):
                sa = L[:, 3*a] + L[:, 3*a+1] + L[:, 3*a+2]
                log_w += np.log(np.cosh(b * (sa + 1.0))) + np.log(np.cosh(b * (sa - 1.0)))

        log_w -= log_w.max()
        w = np.exp(log_w)
        w /= w.sum()
        sw = np.sqrt(w)

        # Compute exact smallest nonzero eigenvalue of H_star = sum_{a=0}^3 (I - P_{S_a}) using scipy.sparse.linalg.eigsh!
        # Apply P_{S_a} in O(4096) via reshape to (8, 8, 8, 8)!! ULTRA FAST!!
        w4 = w.reshape(8, 8, 8, 8)
        sw4 = sw.reshape(8, 8, 8, 8)
        # Precompute normalized fiber weights for each axis a in 0..3
        # Note: in bit ordering, star 0 = bits 0..2 (fastest axis -> axis 3 in C-order reshape!),
        # star 1 = bits 3..5 (axis 2), star 2 = bits 6..8 (axis 1), star 3 = bits 9..11 (axis 0)!
        # Let's double-check: index = s3*512 + s2*64 + s1*8 + s0 -> reshape(8,8,8,8) has axes (s3, s2, s1, s0)!
        inv_wf = [1.0 / np.sum(w4, axis=ax, keepdims=True) for ax in range(4)]

        def apply_H(v):
            v4 = v.reshape(8, 8, 8, 8)
            out = 4.0 * v4
            for ax in range(4):
                # (P_a v)_i = sw_i * (sum_{j in fiber} sw_j v_j) / sum_{j in fiber} w_j
                proj = np.sum(sw4 * v4, axis=ax, keepdims=True) * inv_wf[ax]
                out = out - sw4 * proj
            return out.ravel()

        from scipy.sparse.linalg import LinearOperator, eigsh
        # Project out ground state sw by adding +5 * |sw><sw| so smallest eig of H + 5|sw><sw| IS gamma_full!
        def apply_H_shift(v):
            return apply_H(v) + 5.0 * np.dot(sw, v) * sw

        Lop = LinearOperator((n, n), matvec=apply_H_shift, dtype=np.float64)
        ev = eigsh(Lop, k=2, which="SA", tol=1e-9, return_eigenvectors=False)
        g_full = float(np.min(ev))

        # Exact 1-star-additive gap (dim = 4*7 = 28 -> 28x28 generalized eigenproblem, instantaneous!):
        cols = []
        for a in range(4):
            sa = (S_idx >> (3 * a)) & 7
            for val in range(1, 8):
                v = (sa == val).astype(np.float64)
                v -= np.sum(w * v)
                cols.append(v * sw)
        B = np.column_stack(cols)  # (4096, 28)
        HB = np.column_stack([apply_H(B[:, j]) for j in range(28)])
        ev_add = eigh(B.T @ HB, B.T @ B, eigvals_only=True)
        g_add = float(ev_add[0])
        return g_full, g_add

print("\n[PART 50A & 50B] EXACT Z_2 C_3 4-STAR GLAUBER GAP (FULL & 1-STAR-ADDITIVE) vs 3D STAR-KNABE & WB-5:")
print("  (3D C_3 Star-Knabe: g_{3D}^{star} >= 4*g_{C3}^{star} - 3; WB-5 needs sqrt(g_{3D}^add * g_{3D}^cond) > 2u^2/sqrt(1-u^4)!)")
print("  b_SU2 | b_Z2   | WB5 thr | isol: g_full, g_add  | aligned: g_full, g_add | frust: g_full, g_add | 4*g(frust)-3")
print("  " + "-" * 112)
for bs in [0.65, 0.80, 1.00, 1.20, 1.50, 1.89, 2.00, 2.40]:
    guard()
    u = su2_u(bs, 0.5)
    bz = np.arctanh(u)
    thr = 2.0 * (u**2) / np.sqrt(1.0 - u**4)
    gf_i, ga_i = exact_c3_4star_gap_z2(bz, "isolated")
    gf_a, ga_a = exact_c3_4star_gap_z2(bz, "ext_aligned")
    gf_f, ga_f = exact_c3_4star_gap_z2(bz, "ext_frust")
    kn_f = 4.0 * gf_f - 3.0
    print(f"  {bs:5.2f} | {bz:6.4f} | {thr:7.4f} |   {gf_i:.5f}, {ga_i:.5f}   |     {gf_a:.5f}, {ga_a:.5f}   |   {gf_f:.5f}, {ga_f:.5f}   |    {kn_f:+.5f}")

# --------------------------------------------------------------------------------------
# PART 50C: CHECK 4D PROCA & FREE MAXWELL ON 3D C_3 EVEN-STAR KNABE (4*g_{C3}^{star} - 3) & OCTAHEDRON (3*g_O - 2)!
# Wait: ALWAYS run the Free Maxwell & Proca acid test on any new Knabe block!
# On a single 3D unit cube C_3 with 4 even stars (each having 3 interior links, 6 internal faces, external pinning 2+m^2
# plus exterior plaquettes): check if 4*g_{C3}^{star} - 3 > 0 for Proca m = 0.95 and <= 0 for Free Maxwell!
# --------------------------------------------------------------------------------------
print("\n[PART 50C] EXACT 3D C_3 4-STAR KNABE CHECK ON 4D PROCA & FREE MAXWELL:")
# Build 12x12 link precision matrix of C_3 with external fields from 2 exterior plaquettes per link (+2) + temporal (+2) + m^2!
# Wait: on a single link inside C_3, it touches 2 interior plaquettes + 2 exterior plaquettes + 2 temporal bonds (even-star projected!).
# Inside C_3, the 4 stars have 3 interior links each; the exterior links are fixed to 0!
D_c3 = np.zeros((6, 12))
for fi, (e1, e2, e3, e4) in enumerate(C3_FACES):
    D_c3[fi, e1] = 1.0; D_c3[fi, e2] = -1.0; D_c3[fi, e3] = -1.0; D_c3[fi, e4] = 1.0
# Wait: check signs so D_c3 @ star_gauge == 0!
# Star 0 = (0,1,2), Star 1 = (3,4,5), Star 2 = (6,7,8), Star 3 = (9,10,11).
# Face 0 (0,1,3,4): +e0 -e1 -e3 +e4 -> sum on star 0 = 0, sum on star 1 = 0!
# Face 1 (0,2,6,7): +e0 -e2 -e6 +e7 -> sum on star 0 = 0, sum on star 2 = 0!
# Face 2 (1,2,9,10): +e1 -e2 -e9 +e10 -> sum on star 0 = 0, sum on star 3 = 0!
# Face 3 (3,5,6,8): +e3 -e5 -e6 +e8 -> sum on star 1 = 0, sum on star 2 = 0!
# Face 4 (4,5,9,11): +e4 -e5 -e9 +e11 -> sum on star 1 = 0, sum on star 3 = 0!
# Face 5 (7,8,10,11): +e7 -e8 -e10 +e11 -> sum on star 2 = 0, sum on star 3 = 0!
# Also verify C_3 Bianchi: sum of 6 faces with signs == 0? Check rank of D_c3 = 5!
assert np.linalg.matrix_rank(D_c3) == 5
for m in [0.0, 0.50, 0.95, 1.50, 2.00]:
    # Precision on 12 interior links: D_c3^T D_c3 + (2 ext_plaq + 2 temp + m^2) I_12
    # Wait: in Half-Temporal Gauge, the 2 temporal bonds are projected onto P_perp(star_6), which on the 3 interior links
    # with 3 exterior links = 0 gives I_3 - (1/6) 1_3 1_3^T!
    P3 = np.eye(3) - (1.0 / 6.0) * np.ones((3, 3))
    H_c3 = D_c3.T @ D_c3 + (2.0 + m**2) * np.eye(12) + 2.0 * np.kron(np.eye(4), P3)
    # 4-star block Glauber (4 blocks of size 3x3):
    H00 = H_c3[:3, :3]
    ev0, U0 = eigh(H00)
    H00_isq = (U0 / np.sqrt(ev0)[None, :]) @ U0.T
    D_isq = np.kron(np.eye(4), H00_isq)
    G_c3 = D_isq @ H_c3 @ D_isq
    g_c3 = float(eigh(0.5 * (G_c3 + G_c3.T), eigvals_only=True)[0])
    print(f"  m={m:4.2f} | gamma_C3^star = {g_c3:.5f} | 4*g - 3 = {4*g_c3 - 3:+.5f} (need > 0!)")

print(f"\nPROBE 50 DONE in {time.time() - t0:.2f}s")
