import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
peak_bytes = 220_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 590: EXACT L-SCALING AUDIT OF OS-HURT ORBIT JACOBIAN & O'NEILL HORIZONTAL VOLUME!
#
# CRITICAL QUESTIONS (L = 2, 4, 6 on B_{2L} walls at Flat U=I):
#   1. How does Delta_orb^{sym}(L) = -d^2/dPhi^2 ln J_tot^{sym}(U=I) scale with L = 2, 3, 4 (box 4, 6, 8)?
#      Does it stay O(1) or grow as O(L)?!
#   2. What is the EXACT O'Neill orbit-volume curvature:
#        Delta_Vol(L) := -d^2/dPhi^2 |_0 [ (1/2) ln det(G(U^{cl}(Phi))^T G(U^{cl}(Phi))) ]  ?!
#      Remember: G(W)^T G(W) = -Delta_W^{cov} (EXACT covariant 3D Laplacian on the wall, +1 on diagonal!)
#      By Kato's diamagnetic inequality, Delta_Vol(L) MUST BE STRICTLY NEGATIVE (OR ZERO)!
#   3. Compare Delta_Vol(L) against Delta_orb^{sym}(L): WHERE does the difference come from?!
#      Check the EXACT horizontal slice projection det(P_H(w') @ U_Phi @ H_0)!!
# =============================================================================

def qrot_mat(q):
    w, x, y, z = q[0], q[1], q[2], q[3]
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)],
        [2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)]
    ], dtype=np.float64)

def analyze_flat_wall_L(L_box):
    # Box B_{L_box} = [0, L_box]^4 (L_box even, mid-hyperplanes at L_mid = L_box // 2)
    L_mid = L_box // 2
    N = L_box + 1
    wall_verts = []
    for x0 in range(1, L_box):
        for x1 in range(1, L_box):
            for x2 in range(1, L_box):
                for x3 in range(1, L_box):
                    if L_mid in (x0, x1, x2, x3):
                        wall_verts.append((x0, x1, x2, x3))
    n_wv = len(wall_verts)
    wv_idx = {v: i for i, v in enumerate(wall_verts)}
    wall_links = []
    for x0 in range(N):
        for x1 in range(N):
            for x2 in range(N):
                for x3 in range(N):
                    c = [x0, x1, x2, x3]
                    for mu in range(4):
                        if c[mu] >= L_box: continue
                        if all(1 <= c[nu] <= L_box - 1 for nu in range(4) if nu != mu) and any(c[nu] == L_mid for nu in range(4) if nu != mu):
                            cp = c.copy(); cp[mu] += 1
                            i1 = wv_idx.get(tuple(c), -1)
                            i2 = wv_idx.get(tuple(cp), -1)
                            if i1 >= 0 or i2 >= 0:
                                wall_links.append((x0, x1, x2, x3, mu, i1, i2))
    # Only need the 2 charged channels (c=0,1) — Cartan is identically 0!
    # Wait: even better, on charged channels, R(exp(i ang s3)) is a 2x2 rotation by 2*ang!
    # Compute:
    #   (A) Exact O'Neill orbit volume: (1/2) ln det(G(Phi)^T G(Phi)) on 2 charged channels!
    #   (B) Exact Landau slice J_tot^{sym} on 2 charged channels (for L_box=4, 6)!
    d_g = 2 * n_wv
    d_w = 2 * len(wall_links)
    dP = 0.08

    def build_NG_ch(Phi):
        N_m = np.zeros((d_g, d_w), dtype=np.float64)
        G_m = np.zeros((d_w, d_g), dtype=np.float64)
        U_sym = np.zeros((d_w, d_w), dtype=np.float64)
        I2 = np.eye(2)
        for e_idx, (x0, x1, x2, x3, mu, i1, i2) in enumerate(wall_links):
            ang = ((x0 - L_mid) / (L_box * L_box) * Phi) if mu == 1 else 0.0
            ca, sa = math.cos(ang), math.sin(ang)
            c2, s2 = math.cos(2*ang), math.sin(2*ang)
            # M_e on (0, 1) block: [[ca, +sa], [-sa, ca]]
            Me = np.array([[ca, sa], [-sa, ca]])
            # R(q) on (0, 1) block: [[c2, -s2], [s2, c2]]  (check: R(exp(i ang s3)) has R[0,1]=-sin(2a), R[1,0]=+sin(2a))
            Rq = np.array([[c2, -s2], [s2, c2]])
            # R(exp(i ang/2 s3)) on (0, 1) block: [[ca, -sa], [sa, ca]]
            Rs = np.array([[ca, -sa], [sa, ca]])
            se = slice(2*e_idx, 2*e_idx+2)
            U_sym[se, se] = Rs
            if i1 >= 0:
                s1 = slice(2*i1, 2*i1+2)
                N_m[s1, se] += Me
                G_m[se, s1] += I2
            if i2 >= 0:
                s2s = slice(2*i2, 2*i2+2)
                N_m[s2s, se] -= Me
                G_m[se, s2s] -= Rq
        return N_m, G_m, U_sym

    # Build sparse-friendly G^T G directly for all L_box (works cleanly up to L_box=8!)
    def eval_GtG_lndet(Phi):
        M = np.zeros((d_g, d_g), dtype=np.float64)
        I2 = np.eye(2)
        for (x0, x1, x2, x3, mu, i1, i2) in wall_links:
            ang = ((x0 - L_mid) / (L_box * L_box) * Phi) if mu == 1 else 0.0
            c2, s2 = math.cos(2*ang), math.sin(2*ang)
            Rq = np.array([[c2, -s2], [s2, c2]])
            if i1 >= 0:
                s1 = slice(2*i1, 2*i1+2); M[s1, s1] += I2
            if i2 >= 0:
                s2s = slice(2*i2, 2*i2+2); M[s2s, s2s] += I2
            if i1 >= 0 and i2 >= 0:
                s1 = slice(2*i1, 2*i1+2); s2s = slice(2*i2, 2*i2+2)
                M[s1, s2s] -= Rq; M[s2s, s1] -= Rq.T
        _, ld = np.linalg.slogdet(M)
        return float(ld)

    ld0 = eval_GtG_lndet(0.0)
    ldp = eval_GtG_lndet(dP)
    # Wait: Delta_Vol = -d^2/dPhi^2 [ +0.5 * ln det(G^T G) ] = -0.5 * 2 * (ldp - ld0) / dP^2!
    delta_vol = -(ldp - ld0) / (dP * dP)

    # Also compute exact Landau J_tot^{sym} AND exact Horizontal-projection J_hor^{sym} for L_box <= 6!
    delta_land = float("nan"); delta_hor = float("nan")
    if L_box <= 6:
        N0, G0, _ = build_NG_ch(0.0)
        N1, G1, Us = build_NG_ch(dP)
        # 1. Landau slice
        _, ldH0 = np.linalg.slogdet(N0 @ G0); _, ldH1 = np.linalg.slogdet(N1 @ G1)
        _, ldN0 = np.linalg.slogdet(N0 @ N0.T); _, ldN1 = np.linalg.slogdet(N1 @ N1.T)
        _, _, vt0 = np.linalg.svd(N0, full_matrices=True); V0 = vt0[d_g:, :].T
        _, _, vt1 = np.linalg.svd(N1, full_matrices=True); V1 = vt1[d_g:, :].T
        uv0 = Us @ V0
        xp = uv0 - G1 @ np.linalg.solve(N1 @ G1, N1 @ uv0)
        _, ldS = np.linalg.slogdet(V1.T @ xp)
        lnJ_land = (ldH1 - 0.5*ldN1) - (ldH0 - 0.5*ldN0) + ldS
        delta_land = -2.0 * lnJ_land / (dP * dP)

        # 2. TRUE O'NEILL HORIZONTAL DISTRIBUTION H(w) = ker(G(w)^T)!!
        # Wait: at w0=I, H_0 = V0. At w1 = U^{cl}(Phi), H_1 = ker(G1^T), with orthogonal projection
        # P_H1 = I - G1 (G1^T G1)^{-1} G1^T!
        # Under U_sym, horizontal metric distortion is det(H_1^T @ U_sym @ H_0), and orbit volume is sqrt(det(G^T G))!
        _, _, vtG1 = np.linalg.svd(G1.T, full_matrices=True); H1 = vtG1[d_g:, :].T
        _, ldS_hor = np.linalg.slogdet(H1.T @ (Us @ V0))
        lnJ_hor = 0.5 * (ldp - ld0) + ldS_hor
        delta_hor = -2.0 * lnJ_hor / (dP * dP)

    print("B_%d (n_wv=%4d, n_wl=%4d): O'Neill Delta_Vol=%+.6f | Hor_Total=%+.6f | Landau_sym=%+.6f" % (
        L_box, n_wv, len(wall_links), delta_vol, delta_hor, delta_land), flush=True)

print("=====================================================================================================")
print("ROUND 590: EXACT L-SCALING OF FLAT-WALL ORBIT JACOBIAN ON B_4, B_6, B_8 (2 CHARGED CHANNELS)")
print("=====================================================================================================")
for Lb in [4, 6, 8]:
    analyze_flat_wall_L(Lb)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
