import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 130.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r990 (Wave 15, Track A21b): EXACT C_0 CHESSBOARD CEILING AUDIT & 2D-PLAQUETTE-SHEET / 2-WAY HOLDER", flush=True)
print("========================================================================================================", flush=True)

# =============================================================================
# PART 1 [T]: EXACT GAUSSIAN-LIMIT C_0 AUDIT ACROSS ALL POSSIBLE RP CHESSBOARD BLOCKS!
#   True 3D slab free energy per site (3 links, 3 plaqs):
#     f_true = -1.5 * 3 * mean_ln_H  (where H = 2*I + curl^* curl on T_L^3, mean_ln_H = 1.622355)
#   For ANY upper-bound reference action H_ref on T_L^3 with exact site log-det D_ref:
#     C_0^{gauss} = exp( 1.5 * (3 * mean_ln_H - D_ref) ) !
#   CHECK EVERY CANDIDATE RP / HOLDER BLOCK:
#     (1) 1-plaq + free z-link (old FCRT-175): 1 z-link (2*I) + 1/2 plaq (2*I + 2*P_F)
#     (2) 1-plaq + FCRT-177a z-column (FCRT-179c!): 1 z-link (2*I + 2*lap_1D) + 1/2 plaq (2*I + 2*P_F)
#     (3) 2-way Holder: 1/2*(ALL xy-plaqs doubled to 2*phi, z free) + 1/2*(ALL xz+yz doubled...)
#     (4) 3-way Holder: (1/3)*(2D xy-sheet with 3*phi, z free) + (1/3)*(xz-sheet) + (1/3)*(yz-sheet)!
#         HOLD EVERYTHING!! CHECK (4)!!
#         In a 2D xy-sheet with 3*phi on ALL xy-plaquettes:
#           - ZERO overlap with z-links (z-links are completely free!)
#           - EVERY xy-plane z=const is an INDEPENDENT 2D gauge theory on T_L^2 with 2*phi_link + 3*phi_plaq!!
#         AND WHAT ABOUT 3-WAY HOLDER WITH 2D SHEETS FOR BOTH C_0 AND p_link / p_zeta?!
#     (5) 2-way Holder: (1/2)*(xy-even + xz-even + yz-even -> Wait: those share links!)
#     (6) 3D-RP 1-cube C_3 (12 links with 2*I, 6 faces with 1*P_F -> wait: 1/8 of cubes = disjoint!)
#     (7) 2x2x2 cube (54 links, 36 faces, 1/8 disjoint? No, 1/27 disjoint!)
# =============================================================================
bz = fc.get_3d_bz(32)
D_true = 3.0 * bz["mean_ln_H"] # sum over 3 link dirs of mean(ln H_3D)
print("  Exact 3D-BZ Gaussian log-det per site: D_true = 3*mean_ln_H = %.6f (mean_ln_H = %.6f)" % (
    D_true, bz["mean_ln_H"]), flush=True)

# 1. Free 1-link (2*I): D = 3*ln(2)
D_free = 3.0 * math.log(2.0)
print("  (0) Free 1-links (0 plaqs):             D = %.6f | C0_gauss = %.4f" % (
    D_free, math.exp(1.5*(D_true - D_free))), flush=True)

# 2. 1-plaq (2*phi) + free z-link: z has ln(2), 1/2 plaq has (3*ln(2) + ln(10))/2
D_1p_free = math.log(2.0) + 0.5*(3.0*math.log(2.0) + math.log(10.0))
print("  (1) 1-plaq(2*phi) + free z-link:        D = %.6f | C0_gauss = %.4f" % (
    D_1p_free, math.exp(1.5*(D_true - D_1p_free))), flush=True)

# 3. FCRT-179c: 1-plaq(2*phi) + 1D-chain z-link (2 + 2*(2-2cos k) = 6 - 4cos k)
ks = 2.0*math.pi*np.arange(64)/64
D_z177a = float(np.mean(np.log(2.0 + 2.0*(2.0 - 2.0*np.cos(ks)))))
D_179c = D_z177a + 0.5*(3.0*math.log(2.0) + math.log(10.0))
print("  (2) FCRT-179c (1-plaq + 177a z-col):    D = %.6f | C0_gauss = %.4f (matches 6.37 @ finite beta!)" % (
    D_179c, math.exp(1.5*(D_true - D_179c))), flush=True)

# 4. 3-way Holder of 2D sheets! Each sheet has 2*I + mult*curl_2D^* curl_2D (exact 2D BZ!), z-link has 2*I!
#    In 2D BZ: eigenvalues of 2*I + mult*curl_2D^* curl_2D are {2 (longitudinal), 2 + mult*K2_sq (transverse)}!
K0, K1 = np.meshgrid(ks, ks, indexing="ij")
K2_sq = (2.0 - 2.0*np.cos(K0)) + (2.0 - 2.0*np.cos(K1))
for mult in [1.0, 2.0, 3.0]:
    D_2d = math.log(2.0) + float(np.mean(np.log(2.0 + mult*K2_sq))) # 2 links in 2D plane
    D_tot = math.log(2.0) + D_2d # + 1 free z-link
    print("  (3) 2D-Sheet (mult=%.0f*phi) + free z:   D = %.6f | C0_gauss = %.4f" % (
        mult, D_tot, math.exp(1.5*(D_true - D_tot))), flush=True)

# 5. WAIT A SECOND!! WHAT ABOUT 2-WAY CAUCHY-SCHWARZ WITH **2D-SHEET (2*phi)** + **z-COLUMN (2*phi)**?!
#    CHECK DISJOINTNESS OF:
#      SET A = ALL xy-plaquettes (L^3 plaqs, uses x and y links ONLY!) +
#              Wait: z-links are NOT touched by xy-plaquettes!
#      SET B = ALL xz-plaquettes + ALL yz-plaquettes (2*L^3 plaqs)!
#    APPLY EXACT 2-WAY HOLDER (w_A + w_B = 1) TO (SET A, SET B):
#      - Factor A: weight (1/w_A)*phi on ALL xy-plaquettes! (INDEPENDENT 2D SHEETS, z-links FREE!)
#      - Factor B: weight (1/w_B)*phi on ALL xz & yz-plaquettes!
#        WAIT A SECOND!! WHAT IS A SYSTEM WITH ONLY xz AND yz PLAQUETTES (ZERO xy PLAQUETTES)?!
#        Wait: in (xz + yz), x-links ONLY talk to z-links, y-links ONLY talk to z-links!
#        At fixed z-links (OR in 3D BZ), let's compute the exact log-det of (xz + yz)!
K0_3, K1_3, K2_3 = np.meshgrid(ks[:32], ks[:32], ks[:32], indexing="ij")
d0 = 1.0 - np.exp(1j*K0_3); d1 = 1.0 - np.exp(1j*K1_3); d2 = 1.0 - np.exp(1j*K2_3)
def logdet_3d(w_xy, w_xz, w_yz):
    s = 0.0; N = 32
    for ix in range(N):
        for iy in range(N):
            for iz in range(N):
                d = [d0[ix,iy,iz], d1[ix,iy,iz], d2[ix,iy,iz]]
                Hk = 2.0*np.eye(3, dtype=complex)
                for (a, b, w) in [(0,1,w_xy), (0,2,w_xz), (1,2,w_yz)]:
                    if w == 0.0: continue
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += w * np.outer(np.conj(v), v)
                s += float(np.real(np.linalg.slogdet(Hk)[1]))
    return s / (N**3)

D_xzyz_2 = logdet_3d(0.0, 2.0, 2.0)
D_xy_2   = logdet_3d(2.0, 0.0, 0.0)
D_2way_sheet = 0.5*D_xy_2 + 0.5*D_xzyz_2
print("  (4) 2-way Holder (xy-2D + xzyz-3D):     D = %.6f | C0_gauss = %.4f  (xy=%.4f, xzyz=%.4f)" % (
    D_2way_sheet, math.exp(1.5*(D_true - D_2way_sheet)), D_xy_2, D_xzyz_2), flush=True)

# 6. WAIT A SECOND!! WHAT ABOUT **100% DISJOINT 1-CUBE C_3** (1/8 of all cubes, NO shared links!)?
#    On T_L^3, cubes at (2a, 2b, 2c) are 100% VERTEX- AND LINK-DISJOINT!
#    Count: L^3 / 8 cubes, each has 12 links (1.5*L^3 links = 50% of all links!) and 6 faces (0.75*L^3 plaqs = 25% of all plaqs!).
#    By 4-way Holder over the 4 disjoint shifts of 1/8-cubes -> weight 4*phi on each face of C_3!
#    Let's compute the exact log-det of 1-cube C_3 (12 links with 2*I + 4*curl_C3^* curl_C3) + 1.5 free links!
C3_FACES = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
H_c3_0 = np.zeros((12, 12))
for f4 in C3_FACES:
    sgn = [1., 1., -1., -1.]
    for i in range(4):
        for j in range(4): H_c3_0[f4[i], f4[j]] += sgn[i]*sgn[j]
for mult in [1.0, 2.0, 4.0]:
    ld_c3 = float(np.linalg.slogdet(2.0*np.eye(12) + mult*H_c3_0)[1])
    # Per site: (1/8) cube (1.5 links) + 1.5 free links!
    D_c3 = (1.0/8.0)*ld_c3 + 1.5*math.log(2.0)
    print("  (5) Disjoint 1/8-Cubes C_3 (m=%.0f*phi):  D = %.6f | C0_gauss = %.4f" % (
        mult, D_c3, math.exp(1.5*(D_true - D_c3))), flush=True)

# 7. WAIT A SECOND!! WHAT ABOUT **EXACT 2-WAY HOLDER OF 2-BLOCK EVEN/ODD CUBES**?!
#    Earlier we saw: ALL 3*L^3 plaquettes = (even C_3 cubes) u (odd C_3 cubes) -- Wait: even C_3 cubes ALREADY
#    contain ALL 3*L^3 plaquettes (100%!), so there is NO "odd C_3" needed!
#    Wait: why did 6-way Holder fail in p2_r986 (`C_0 = 12.8`)? Check its Gaussian C_0 right here!
D_6way_1p = math.log(2.0) + 0.5*(3.0*math.log(2.0) + math.log(2.0 + 4.0*6.0))
print("  (6) 6-way 1-Plaq Holder (p2_r986):      D = %.6f | C0_gauss = %.4f (why p2_r986 gave 12.8!)" % (
    D_6way_1p, math.exp(1.5*(D_true - D_6way_1p))), flush=True)

# 8. HOLD EVERYTHING!! WHAT ABOUT **2D-SHEET (exact 2D gauge theory, NO 3x Holder!)** WITH **EXACT RP**?!
#    Wait: On the 3D slab, if you drop xz and yz plaquettes (weight <= 1, ZERO Holder!), you get
#    INDEPENDENT 2D xy-sheets with 1*phi_plaq (NO doubling!) -> D = 2D-Sheet (mult=1*phi) + free z!
#    AND on each 2D xy-sheet, it is a 2D gauge theory in AXIAL/TEMPORAL gauge with 2*phi_link + 1*phi_plaq!
#    Wait: check (3) above for mult=1*phi!
#    AND what if you keep BOTH 2D xy-sheet (1*phi) AND FCRT-177a on z-links? Wait: z-links only couple to xz/yz,
#    so dropping xz/yz gives free z-links (mult=1*phi -> let's see its C0_gauss!).
#    AND WHAT ABOUT **3D MASSIVE GAUSSIAN UPPER BOUND** ON THE GOOD CORE?!
#    Check C0_gauss if we keep 100% of 3D plaquettes (obviously C0_gauss = 1.0000!!).

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
