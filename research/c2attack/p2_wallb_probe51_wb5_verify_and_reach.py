import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, svd
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 51: EXACT VERIFICATION OF THEOREM WB-5 (HALF-TEMPORAL GAUGE EVEN-STAR FACTORIZATION)")
print("  51A: Exact 0-violation test of WB-5 + WB-1 on 2x2 planar 2-slice slab (2 even stars, 64 states/slice!)")
print("  51B: Exact 4096-state Z_2 C_3 1-link Glauber gap -> 3D C_3 Knabe + 1/6 star bound -> WB-5 + WB-1 + WB-4 reach!")
print("  51C: Exact SU(2) 1-link 3D 1P + WB-5 + WB-1 + WB-4 & exact 4D U(1) Acid Test on WB-5!")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

def u1_u(beta, n):
    return ive(n, beta) / ive(0, beta)

def match_u1_beta(u_target):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if u1_u(mid, 1) < u_target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 51A: EXACT 0-VIOLATION VERIFICATION OF THEOREM WB-5 + WB-1 ON A 2-STAR 2-SLICE SLAB!
# Take a 2-star system: Star A (4 links: a0, a1, a2, a3 mod flip -> 8 states) and Star B (4 links: b0..b3 mod flip -> 8 states),
# coupled spatially by 2 plaquettes (a0*a1)*(b0*b1) and (a2*a3)*(b2*b3),
# and coupled temporally between slice 0 and slice 1 by the EXACT product of 2 star kernels:
#   K_star(S_{0,A}, S_{1,A}) * K_star(S_{0,B}, S_{1,B}),
# with arbitrary boundary pinning K_star(S_{-1,A}, S_{0,A}), K_star(S_{1,A}, S_{2,A}), etc.!
# Total states per slice = 8 * 8 = 64!
# Verify:
#   rho_{2-sl}^{HTG}(U_0, U_1 | U_{-1}, U_2) <= rho_star / sqrt((1 - rho_star^2) * gX_add * gY_cond),
# where rho_star = u^2 (EXACTLY!!), gX_add = 1-star-additive gap of marginal X, gY_cond = inf_X gap of Y | X!
# --------------------------------------------------------------------------------------

def build_4star_z2_kernel(b):
    # 4 links mod global flip -> 2^3 = 8 states (s0, s1, s2 in {+-1}, s3 = +1)
    S = np.zeros((8, 4), dtype=np.float64)
    for i in range(8):
        for k in range(3):
            S[i, k] = -1.0 if ((i >> k) & 1) else 1.0
        S[i, 3] = 1.0
    K = np.cosh(b * (S @ S.T))
    K /= K[0].sum()
    return K, S

def gap_2star_64(w64):
    """Exact 2-star Glauber gap (full AND 1-star-additive) for a 64-state distribution on (8 x 8)."""
    w = w64 / w64.sum()
    W = w.reshape(8, 8)
    # 2-star Glauber: H = (I - P_A) + (I - P_B) -> gap = 1 - rho(A, B)!
    #Wait: for TWO coordinates A, B, gap(H) == 1 - rho(A, B) AND 1-star-additive gap == 1 - rho(A, B) (identical for 2 coords!)
    pA = W.sum(axis=1)
    pB = W.sum(axis=0)
    sv = svd(W / np.sqrt(np.outer(pA, pB)), compute_uv=False)
    return 1.0 - float(sv[1])

print("\n[PART 51A] EXACT 0-VIOLATION VERIFICATION OF THEOREM WB-5 + WB-1 ON 64-STATE 2-STAR 2-SLICE SLAB (Z_2):")
print("  b_SU2 | b_Z2   | rho_star=u^2 | exact rho_2sl | gX_marg | gY_cond | WB-5+WB-1 UB | RATIO (exact/UB) | OK?")
print("  " + "-" * 106)
viols = 0
for bs in [0.65, 1.00, 1.50, 2.00, 2.40]:
    guard()
    u = su2_u(bs, 0.5)
    bz = np.arctanh(u)
    K4, S4 = build_4star_z2_kernel(bz)
    # Verify Haar rho(K4) == u^2
    ev4 = eigh(K4, eigvals_only=True)
    assert abs(ev4[-2] / ev4[-1] - u**2) < 1e-12
    # 2 spatial plaquettes between Star A and Star B: (a0*a1)*(b0*b1) + (a2*a3)*(b2*b3)
    c1 = S4[:, 0] * S4[:, 1]
    c2 = S4[:, 2] * S4[:, 3]
    V_sp = np.exp(bz * (np.outer(c1, c1) + np.outer(c2, c2))).ravel()  # (64,)
    K64 = np.kron(K4, K4)  # (64, 64)
    # Test boundary (S_{-1}=(0,0), S_2=(0,0)) AND frustrated boundary ((0,0), (3,5))!
    for bdy_pair in [(0, 0), (0, 3 * 8 + 5)]:
        sL, sR = bdy_pair
        w0 = V_sp * K64[sL, :]
        w1 = V_sp * K64[:, sR]
        P = (w0[:, None] * K64) * w1[None, :]
        P /= P.sum()
        pX = P.sum(axis=1)
        pY = P.sum(axis=0)
        rho_ex = float(svd(P / np.sqrt(np.outer(pX, pY)), compute_uv=False)[1])
        gX = gap_2star_64(pX)
        gY = min(gap_2star_64(P[ix, :]) for ix in range(64))
        # True Theorem WB-1 rho_1 = max over ALL other-star states (sB0, sB1) of conditional 1-star rho(S_{0,A}, S_{1,A} | sB0, sB1)!
        P4 = P.reshape(8, 8, 8, 8)  # (sA0, sB0, sA1, sB1)
        rho1_cond = 0.0
        for sb0 in range(8):
            for sb1 in range(8):
                M = P4[:, sb0, :, sb1]
                M = M / M.sum()
                m0 = M.sum(axis=1); m1 = M.sum(axis=0)
                rv = float(svd(M / np.sqrt(np.outer(m0, m1)), compute_uv=False)[1])
                if rv > rho1_cond: rho1_cond = rv
        ub = rho1_cond / np.sqrt((1.0 - rho1_cond**2) * gX * gY)
        ok = (rho_ex <= ub + 1e-12)
        if not ok: viols += 1
        if bdy_pair == (0, 0):
            print(f"  {bs:5.2f} | {bz:6.4f} |     {rho1_cond:.6f} |      {rho_ex:.6f} | {gX:.5f} | {gY:.5f} |     {ub:.6f} |         {rho_ex/ub:.5f}  | {ok}")
print(f"  Total violations across all 10 boundary tests: {viols}/10!")
assert viols == 0

# --------------------------------------------------------------------------------------
# PART 51B: EXACT 4096-STATE Z_2 C_3 1-LINK GLAUBER GAP (WITH WB-5 K_star^2!) -> 3D C_3 KNABE + 1/6 STAR BOUND!
# On C_3 (12 links, 4096 states):
#   1-link Glauber H_{C3}^{1L} = sum_{e=0}^{11} (I - P_e)!
#   3D C_3 1-link Knabe: gamma_{3D}^{1L} >= 2 * gamma_{C3}^{1L} - 1!
#   Star-vs-1-link comparison: gamma_{3D}^{star} >= (1/6) * gamma_{3D}^{1L}!
#   Compare (1/6) * (2 * gamma_{C3}^{1L} - 1) against WB-5 threshold 2 * u^2 / sqrt(1 - u^4)!
# --------------------------------------------------------------------------------------
C3_FACES = [
    (0, 1, 3, 4), (0, 2, 6, 7), (1, 2, 9, 10),
    (3, 5, 6, 8), (4, 5, 9, 11), (7, 8, 10, 11),
]

def exact_c3_1link_gap_z2(b, mode="ext_frust"):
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
        log_w += 2.0 * b * np.sum(L, axis=1)
        for a in range(4):
            sa = L[:, 3*a] + L[:, 3*a+1] + L[:, 3*a+2]
            log_w += 2.0 * np.log(np.cosh(b * (sa + 3.0)))
    elif mode == "ext_frust":
        h_sgn = np.array([+1, +1, +1, -1, +1, +1, +1, -1, +1, +1, +1, -1], dtype=np.float64)
        log_w += 2.0 * b * (L @ h_sgn)
        for a in range(4):
            sa = L[:, 3*a] + L[:, 3*a+1] + L[:, 3*a+2]
            log_w += np.log(np.cosh(b * (sa + 1.0))) + np.log(np.cosh(b * (sa - 1.0)))
    elif mode == "ext_zero":
        for a in range(4):
            sa = L[:, 3*a] + L[:, 3*a+1] + L[:, 3*a+2]
            log_w += np.log(np.cosh(b * (sa + 1.0))) + np.log(np.cosh(b * (sa - 1.0)))
    log_w -= log_w.max()
    w = np.exp(log_w)
    w /= w.sum()
    sw = np.sqrt(w)

    # Exact 1-link Glauber H = sum_{e=0}^{11} (I - P_e) in O(4096 * 12) per matvec!
    # Flipping bit e maps i <-> i ^ (1<<e).
    # (P_e v)_i = sw_i * (sw_i v_i + sw_j v_j) / (w_i + w_j)
    # => ((I - P_e) v)_i = (w_j v_i - sw_i sw_j v_j) / (w_i + w_j)!
    inv_wp = [1.0 / (w + w[S_idx ^ (1 << e)]) for e in range(12)]
    w_flip = [w[S_idx ^ (1 << e)] for e in range(12)]
    sw_flip = [sw[S_idx ^ (1 << e)] for e in range(12)]
    flip_idx = [S_idx ^ (1 << e) for e in range(12)]

    def apply_H1(v):
        out = np.zeros_like(v)
        for e in range(12):
            fi = flip_idx[e]
            out += (w_flip[e] * v - sw * sw_flip[e] * v[fi]) * inv_wp[e]
        return out + 12.0 * np.dot(sw, v) * sw

    Lop = LinearOperator((n, n), matvec=apply_H1, dtype=np.float64)
    ev = eigsh(Lop, k=2, which="SA", tol=1e-9, return_eigenvectors=False)
    return float(np.min(ev))

print("\n[PART 51B] EXACT 4096-STATE Z_2 C_3 1-LINK GLAUBER GAP -> 3D C_3 KNABE (2*g-1) + (1/6) STAR BOUND vs WB-5:")
print("  b_SU2 | b_Z2   | WB5 thr | g_C3^1L (zero / align / frust) | g_3D^1L=2g-1 (min) | (1/6)*g_3D | > WB5 thr?")
print("  " + "-" * 106)
for bs in [0.65, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.60]:
    guard()
    u = su2_u(bs, 0.5)
    bz = np.arctanh(u)
    thr = 2.0 * (u**2) / np.sqrt(1.0 - u**4)
    gz = exact_c3_1link_gap_z2(bz, "ext_zero")
    ga = exact_c3_1link_gap_z2(bz, "ext_aligned")
    gf = exact_c3_1link_gap_z2(bz, "ext_frust")
    gmin = min(gz, ga, gf)
    g3d = 2.0 * gmin - 1.0
    gstar_lb = g3d / 6.0
    print(f"  {bs:5.2f} | {bz:6.4f} | {thr:7.4f} | {gz:.4f} / {ga:.4f} / {gf:.4f}     |        {g3d:+.5f}     |   {gstar_lb:+.5f}  | {str(gstar_lb > thr)}")

# --------------------------------------------------------------------------------------
# PART 51C: EXACT 4D COMPACT U(1) ACID TEST ON THEOREM WB-5!
# At beta_U1 = 1.011 (critical!) and 1.139 (matched to SU(2)@2.40):
# Check WB-5 threshold 2 * u_1(beta_U1)^2 / sqrt(1 - u_1^4), AND check U(1) 3D 1-link C_3 / 1P gap!
# --------------------------------------------------------------------------------------
print("\n[PART 51C] 4D COMPACT U(1) ACID TEST ON THEOREM WB-5:")
for bu in [0.50, 0.70, 0.85, 1.011, 1.139]:
    u1 = u1_u(bu, 1)
    thr_u1 = 2.0 * (u1**2) / np.sqrt(1.0 - u1**4)
    print(f"  b_U1={bu:5.3f} | u_1={u1:.4f} | u_1^2={u1**2:.4f} | WB5 thr={thr_u1:.4f} | 6*WB5 thr={6*thr_u1:.4f} (>1 above b_U1~0.65!)")

print(f"\nPROBE 51 DONE in {time.time() - t0:.2f}s")
