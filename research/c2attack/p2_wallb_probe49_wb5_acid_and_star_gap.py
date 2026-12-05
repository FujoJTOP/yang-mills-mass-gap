import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, svd

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 49: THEOREM WB-5 (HALF-TEMPORAL GAUGE EVEN-STAR FACTORIZATION) — ACID TESTS & 3D STAR GAP!")
print("  49A: Exact 4D Free Maxwell & 4D Proca 3D Even-Star Glauber gap gamma_{3D}^{star} on T_L^3 (FCC BZ)!")
print("  49B: Exact 4D Proca & Free Maxwell WB-5 + WB-1 + WB-4 check (DOES WB-5 PASS PROCA & REJECT FREE MAXWELL?!)")
print("  49C: Exact 3D Z_2 6-link Even-Star 2-star & 4-star (C_3) gap + WB-5 4D reach across beta_SU2 in [0.65, 2.40]!")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

# --------------------------------------------------------------------------------------
# PART 49A & 49B: EXACT 4D PROCA & FREE MAXWELL IN HALF-TEMPORAL GAUGE (V_{t, odd} = 0, V_{t, even} INTEGRATED OUT!)
# On a 3D spatial torus T_L^3 (L even, say L = 4 -> 64 vertices = 32 even + 32 odd, 192 spatial links!):
# In Half-Temporal Gauge on a single 3D slice t = 0 (given fixed U_{-1} and U_1 = 0):
#   The action on slice 0 spatial links A_0 (192 vars) + even temporal links phi_{-1, even} (32 vars) + phi_{0, even} (32 vars) is:
#     S = (1/2) ||d_sp A_0||^2 + (m^2/2) ||A_0||^2
#       + (1/2) sum_{x in V_even} sum_{e in S(x)} [ (A_{0, e} - phi_{-1, x})^2 + (A_{0, e} - phi_{0, x})^2 ]!
#   INTEGRATING OUT phi_{-1, x} and phi_{0, x} AT EVERY EVEN VERTEX x (EXACT SCHUR COMPLEMENT!!):
#     min_{phi_x} sum_{e in S(x)} (A_{0, e} - phi_x)^2 = sum_{e in S(x)} (A_{0, e} - mean_{S(x)}(A_0))^2
#     = A_{S(x)}^T (I_6 - (1/6) 1 1^T) A_{S(x)}!!
#   HOLD EVERYTHING!! LOOK HOW SIMPLE AND EXACT THAT IS!!
#   For EACH even vertex x in V_even (with 6 incident links e_1..e_6, oriented OUTWARD from x!!):
#     Let P_perp(x) = I_6 - (1/6) 1 1^T (the 5-dimensional orthogonal projector onto ZERO-SUM / EVEN-GAUGE-INVARIANT
#     modes of the 6-link star S(x)!!).
#   Then AFTER integrating out phi_{-1, even} and phi_{0, even}:
#     - On the 1-slice conditional measure mu(A_0 | A_{-1}, A_1):
#         H_{1-sl}^{HTG} = d_sp^T d_sp + m^2 I + 2 * diag_{x in V_even}(P_perp(x))!!
#     - Notice: for the even-gauge mode A_{0, e} = +c on all 6 links of star S(x), BOTH d_sp A_0 == 0 (gauge invariance!)
#       AND P_perp(x) A_0 == 0!! (At m = 0, that's the exact 32-dim even-vertex gauge kernel!)
#     - So on the 5 * |V_even| = 160-dimensional EVEN-GAUGE-INVARIANT subspace (all stars satisfy sum_{e in S(x)} A_e = 0):
#         H_{1-sl}^{HTG, phys} = (d_sp^T d_sp + (2 + m^2) I)|_{even-GI}!!
#     - AND WHAT IS THE EXACT EVEN-STAR GLAUBER GAP gamma_{3D}^{star} OF H_{1-sl}^{HTG, phys}
#       WHERE EACH BLOCK IS ONE 5-DIMENSIONAL EVEN-GAUGE-INVARIANT STAR S(x) (x in V_even)?!
#     - Let's compute it EXACTLY on T_L^3 for L = 4 (32 even stars -> 160x160 matrix!) and L = 6 (108 even stars -> 540x540)!!
# --------------------------------------------------------------------------------------

def build_3d_torus_even_star_proca(L, m):
    """Build exact even-gauge-invariant 1-slice precision matrix H_phys on T_L^3 (L even),
    and compute EXACT Even-Star Block-Glauber spectral gap gamma_{3D}^{star}(m)!"""
    assert L % 2 == 0
    # Vertices (x, y, z) in {0..L-1}^3; even iff (x+y+z) % 2 == 0
    even_verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 0]
    n_even = len(even_verts)
    ev_idx = {v: i for i, v in enumerate(even_verts)}

    # Each link is uniquely identified by (even_vert_idx, dir_k in 0..5) where dirs are:
    # 0:+x, 1:-x, 2:+y, 3:-y, 4:+z, 5:-z (ALL oriented OUTWARD from the even vertex!)
    dirs = [(1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]
    n_links = 6 * n_even

    # Map standard oriented link ((x,y,z), mu in {0,1,2}) -> (link_idx, sign)
    def get_std_link(x, y, z, mu):
        v = (x % L, y % L, z % L)
        vp = list(v); vp[mu] = (vp[mu] + 1) % L; vp = tuple(vp)
        if (v[0] + v[1] + v[2]) % 2 == 0:
            # v is even -> link goes OUTWARD in +mu direction (dir_k = 2*mu), sign = +1
            return 6 * ev_idx[v] + 2 * mu, +1.0
        else:
            # vp is even -> link goes INWARD to vp from -mu direction (dir_k = 2*mu + 1), sign = -1
            return 6 * ev_idx[vp] + 2 * mu + 1, -1.0

    # Build spatial curl matrix D_sp (3*L^3 plaquettes x 6*n_even links)
    n_plaqs = 3 * (L ** 3)
    D_sp = np.zeros((n_plaqs, n_links), dtype=np.float64)
    p_idx = 0
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in [(0, 1), (0, 2), (1, 2)]:
                    # Plaquette at (x,y,z) in (mu, nu) plane: +e1 +e2 -e3 -e4
                    c1 = [x, y, z]
                    c2 = [x, y, z]; c2[mu] = (c2[mu] + 1) % L
                    c3 = [x, y, z]; c3[nu] = (c3[nu] + 1) % L
                    for (cc, ax, sgn) in [(c1, mu, +1.0), (c2, nu, +1.0), (c3, mu, -1.0), (c1, nu, -1.0)]:
                        li, ls = get_std_link(cc[0], cc[1], cc[2], ax)
                        D_sp[p_idx, li] += sgn * ls
                    p_idx += 1

    # Orthonormal basis Q_5 (6 x 5) for zero-sum subspace of R^6 (orthogonal to (1,1,1,1,1,1)!)
    ones6 = np.ones((6, 1)) / np.sqrt(6.0)
    Q6, _ = np.linalg.qr(np.hstack([ones6, np.eye(6)[:, :5]]))
    Q5 = Q6[:, 1:]  # (6, 5), Q5^T Q5 = I_5, 1^T Q5 = 0!
    assert np.max(np.abs(Q5.T @ Q5 - np.eye(5))) < 1e-13
    assert np.max(np.abs(Q5.sum(axis=0))) < 1e-13

    # Project D_sp onto even-gauge-invariant subspace (5*n_even dims):
    # Full precision matrix on links: H_full = D_sp^T D_sp + (2 + m^2) * I (on even-GI subspace, P_perp == I!)
    # Wait: verify D_sp @ (I_even x ones6) == 0!
    G_even = np.kron(np.eye(n_even), ones6)
    assert np.max(np.abs(D_sp @ G_even)) < 1e-13, "D_sp not even-gauge-invariant!"

    # Project H_full onto Q_all = I_{n_even} x Q5 (block-diagonal!)
    H_links = D_sp.T @ D_sp + (2.0 + m**2) * np.eye(n_links)
    # Block-project: reshape to (n_even, 6, n_even, 6) -> contract with Q5 on axes 1 and 3
    H_4d = H_links.reshape(n_even, 6, n_even, 6)
    H_phys = np.einsum("ai,xayb,bj->xiyj", Q5, H_4d, Q5).reshape(5 * n_even, 5 * n_even)
    H_phys = 0.5 * (H_phys + H_phys.T)

    # Exact Even-Star Block-Glauber spectral gap:
    # For Gaussian precision matrix H_phys partitioned into n_even blocks of size 5x5:
    # Remember Probe 45B: H_lin = sum_x H_phys^{1/2} (E_x H_{xx}^{-1} E_x^T) H_phys^{1/2},
    # which is ISOSPECTRAL to D_blk^{-1/2} H_phys D_blk^{-1/2}, where D_blk = block_diag(H_{xx})!!
    # CHECK THAT! Since blocks partition ALL coordinates, sum_x E_x H_{xx}^{-1} E_x^T = D_blk^{-1}!!
    # So H_lin = H_phys^{1/2} D_blk^{-1} H_phys^{1/2} ~ D_blk^{-1/2} H_phys D_blk^{-1/2}!!
    # 100% EXACT!!
    H_00 = H_phys[:5, :5]  # All stars are identical by translation symmetry!
    ev00, U00 = eigh(H_00)
    H00_inv_sq = (U00 / np.sqrt(ev00)[None, :]) @ U00.T
    D_inv_sq = np.kron(np.eye(n_even), H00_inv_sq)
    G_star = D_inv_sq @ H_phys @ D_inv_sq
    G_star = 0.5 * (G_star + G_star.T)
    evG = eigh(G_star, eigvals_only=True)
    gamma_star = float(evG[0])

    # Also compute the EXACT 2-slice slab even-GI rho(A_0, A_1 | A_{-1}=0, A_2=0) in Half-Temporal Gauge!
    # In Half-Temporal Gauge, the 2-slice slab has precision matrix on (A_0^{even-GI}, A_1^{even-GI}):
    #   [[H_phys, -I], [-I, H_phys]]  (since the middle star kernel gives +I on each diagonal and -I off-diagonal!)
    # So the exact maximal correlation between A_0 and A_1 (on even-GI functions) is:
    #   rho_2sl^{HTG} = || H_phys^{-1} || = 1 / lam_min(H_phys)!!
    lam_min_H = float(eigh(H_phys, eigvals_only=True)[0])
    rho_2sl_exact = 1.0 / lam_min_H
    return gamma_star, lam_min_H, rho_2sl_exact

print("\n[PART 49A & 49B] EXACT 4D PROCA & FREE MAXWELL 3D EVEN-STAR GLAUBER GAP ON T_4^3 (32 EVEN STARS, 160 DIMS):")
print("  m    | lam_min(H_phys) | exact rho_2sl^{HTG} | gamma_{3D}^{star} | WB-5 exact: 1/lam_min vs 1/2")
print("  " + "-" * 94)
for m in [0.0, 0.50, 0.95, 1.50, 2.00]:
    guard()
    gs, lmin, r2sl = build_3d_torus_even_star_proca(4, m)
    print(f"  {m:4.2f} |       {lmin:9.5f} |           {r2sl:9.5f} |         {gs:9.5f} | {'< 0.500 PASS!' if r2sl < 0.5 - 1e-9 else '>= 0.500 (FM/EDGE)'}")

# --------------------------------------------------------------------------------------
# PART 49C: WAIT A SECOND!! CHECK THE EXACT 4-STAR (C_3) & 2-STAR EVEN-STAR GAP IN 3D Z_2!
# In 3D Z_2 on T_L^3, each even vertex x has a 6-link star S(x) in {0..31} (32 even-gauge-inv states!).
# Look at ONE 3D unit cube C_3 (4 even stars S_0, S_1, S_2, S_3 ->Wait: 4 stars x 6 links = 24 links,
# of which 12 links are INSIDE C_3 (3 links per star!) and 12 links stick OUTSIDE C_3 (3 links per star)!).
# Wait: on a single 3D unit cube C_3 with all exterior stars fixed:
# Each star S_a (a=0..3) has 3 interior links (forming 3 corner holonomies of C_3!) + 3 exterior links!
# Even simpler: check the EXACT 2-star pair (S_1, S_2) sharing 1 plaquette p (each star has 32 states -> 32x32 = 1024!)
# WITH the temporal star pinning K_star(I, S_1)^2 AND 11 exterior plaquettes!
# AND check the EXACT 3D C_3 1-link Glauber gap (12 links, 4096 states, WITH the 4 even-star temporal kernels
# K_star(I, S_a)^2!) vs our WB-5 threshold 2 * u^2 / sqrt(1 - u^4)!!
#
# HOLD EVERYTHING!! READ THAT AGAIN!!
# On a 3D slice T_L^3 in Half-Temporal Gauge (Theorem WB-5):
#   To apply Theorem WB-1 + WB-4, we need the **3D EVEN-STAR GLAUBER GAP** gamma_{3D}^{star} of:
#     mu_{3D}^{HTG}(U_0) proportional to exp(b sum_p s_p) * prod_{x in V_even} K_star(S_{-1}(x), S_0(x)) * K_star(S_0(x), S_1(x))!
#   Notice that for Z_2 at b = 0.541 (matched to SU(2) @ 2.40):
#     - Our Theorem WB-5 base correlation is rho_star = u^2 = 0.24355!
#     - Threshold for WB-1 + WB-4 is:
#         sqrt(gamma_{3D}^{star, add} * gamma_{3D}^{star, cond}) > 2 * u^2 / sqrt(1 - u^4) = 0.5022 (at beta=2.40)!
#       At beta = 1.00: threshold = 0.1156!
#       At beta = 1.50: threshold = 0.2385!
#       At beta = 2.00: threshold = 0.3820!
#   Let's compute the EXACT 2-star correlation rho_{2-star}(S_1, S_2) (32 x 32!) in Z_2 WITH temporal star pinning
#   (both at (I, I) AND worst-case over all boundaries!), AND check the exact 3D FCC 12-neighbor & C_3 star Knabe!!
# --------------------------------------------------------------------------------------

def build_6star_z2_kernel(b):
    S = np.zeros((32, 6), dtype=np.float64)
    for i in range(32):
        for k in range(5):
            S[i, k] = -1.0 if ((i >> k) & 1) else 1.0
        S[i, 5] = 1.0
    dots = S @ S.T
    K = np.cosh(b * dots)
    K /= K[0].sum()
    return K, S

print("\n[PART 49C] EXACT 2-STAR (S_1, S_2 SHARING 1 PLAQUETTE p) CORRELATION rho_{2-star} IN Z_2 (WITH K_star^2 PINNING!):")
print("  (Each star S_i has 32 states; shared plaq is exp(b * (s0*s1)*(s'0*s'1)); 11 ext plaqs at aligned +1 or frustrated -1!)")
print("  b_SU2 | b_Z2   | WB5 thr | rho_{2st}(ext=0) | rho_{2st}(ext=+1) | rho_{2st}(ext=-1) | 12*rho(ext=+1) | 1-r(ext=+1)")
print("  " + "-" * 110)
for bs in [0.65, 1.00, 1.50, 1.89, 2.00, 2.40]:
    guard()
    u = su2_u(bs, 0.5)
    bz = np.arctanh(u)
    wb5_thr = 2.0 * (u**2) / np.sqrt(1.0 - u**4)
    K, S = build_6star_z2_kernel(bz)
    # Corner holonomy of shared plaquette p: c_01 = s_0 * s_1 (for each of 32 states)
    c01 = S[:, 0] * S[:, 1]
    # Sum of the OTHER 11 corner holonomies of a 6-link star (Wait: 6 links = +-x, +-y, +-z -> 3 pairs of opposite links
    # DO NOT form plaquettes! Only the 12 ORTHOGONAL pairs form plaquettes!
    # Label links: 0:+x, 1:+y, 2:+z, 3:-x, 4:-y, 5:-z. Orthogonal pairs = (i, j) with |i - j| != 3!)
    orth_pairs = [(i, j) for i in range(6) for j in range(i + 1, 6) if (j - i) != 3]
    assert len(orth_pairs) == 12
    # Shared plaquette is orth_pairs[0] = (0, 1); other 11 are orth_pairs[1:]!
    sum_other11 = np.zeros(32)
    for (i, j) in orth_pairs[1:]:
        sum_other11 += S[:, i] * S[:, j]

    # Temporal star weight (at boundary S_{-1} = S_1 = I -> K[0, :]^2):
    w_temp = K[0, :] ** 2
    # Also test uniform temporal weight (no boundary pinning, w_temp = 1)
    res_r = []
    for ext_sgn in [0.0, +1.0, -1.0]:
        w_s = w_temp * np.exp(bz * ext_sgn * sum_other11)
        # Joint measure of (S_1, S_2): w_s[i] * w_s[j] * exp(bz * c01[i] * c01[j])
        P = np.outer(w_s, w_s) * np.exp(bz * np.outer(c01, c01))
        P /= P.sum()
        p1 = P.sum(axis=1)
        sv = svd(P / np.sqrt(np.outer(p1, p1)), compute_uv=False)
        res_r.append(float(sv[1]))
    print(f"  {bs:5.2f} | {bz:6.4f} | {wb5_thr:7.4f} |         {res_r[0]:.6f} |          {res_r[1]:.6f} |          {res_r[2]:.6f} |        {12*res_r[1]:7.4f} |    {1-res_r[1]:.6f}")

print(f"\nPROBE 49 DONE in {time.time() - t0:.2f}s")
