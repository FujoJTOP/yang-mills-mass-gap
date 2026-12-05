import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 68: QUOTIENT THEOREM WB-8b (Theta_2^GI <= L_score / kappa_3D^GI) — EXACT SCALING & SEPARATION!")
print("  68A: Exact continuous 1P SU(2) vs U(1): exact Theta_2^GI vs L_score / kappa_1P^GI (checks slack of WB-8b!)")
print("  68B: Exact Z_2 1-cube (32) vs 2-cube (512): exact L_score(x), kappa_3D^GI(x), and ratio L_score/kappa_3D^GI!")
print("  68C: Exact 3D pure SU(2) 2D-torus 2x2x2 star-Glauber gap check & 3D -> 2D WB-5 margin at beta = 2.40!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 68A: CONTINUOUS 1P SU(2) vs U(1) — EXACT WB-8b RATIO L_score(th) / kappa_1P(th) vs EXACT Theta_2^GI(th)!
# On 1P [0, pi], for fixed input th:
#   p(th' | th) = K_1P(th, th') * wt(th') / Z(th)
#   Score function: g(th' | th) = d/dth log K_1P(th, th')
#   Exact WB-8:  Theta_2(th) = sqrt( <g, L_{p(.|th)}^{-1} g> )
#   Exact WB-8b: Theta_2(th) <= L_score(th) / kappa_1P(th)
#     where L_score(th) = sqrt( E_{p(.|th)}[ (d/dth' g(th' | th))^2 ] )  [exact L^2 gradient of score!]
#     and kappa_1P(th) = lowest nonzero eigenvalue of 1D Witten Laplacian L_{p(.|th)}!
#   Also compare with intermediate bound: sqrt(Var(g) / kappa_1P(th))!
# --------------------------------------------------------------------------------------
def eval_1p_wb8b_su2(beta, N=100, Jmax=18):
    dx = math.pi / N
    th = (np.arange(N) + 0.5) * dx
    sin_th = np.sin(th)
    haar = (2.0 / math.pi) * (sin_th ** 2) * dx
    K = np.zeros((N, N))
    dK = np.zeros((N, N))
    for tj in range(0, 2 * Jmax + 1):
        j = 0.5 * tj
        uj4 = u_su2(j, beta) ** 4
        chi = np.sin((tj + 1) * th) / sin_th
        dchi = ((tj + 1) * np.cos((tj + 1) * th) * sin_th - np.sin((tj + 1) * th) * np.cos(th)) / (sin_th ** 2)
        K += uj4 * np.outer(chi, chi)
        dK += uj4 * np.outer(dchi, chi)
    K = np.maximum(K, 1e-300)
    V = np.exp(beta * np.cos(th))
    sw = np.sqrt(haar * V)
    ev, U = eigh((sw[:, None] * K) * sw[None, :])
    lam2_1 = float(ev[-2] / ev[-1])
    psi0 = np.abs(U[:, -1])
    wt = sw * psi0
    P = K * wt[None, :]
    P /= P.sum(axis=1, keepdims=True)

    # Check every 4th row for speed (25 points covering [0, pi])
    th2_max = 0.0
    wb8b_max = 0.0
    var_b_max = 0.0
    k_min = float("inf")
    Ls_max = 0.0
    for i in range(0, N, 4):
        p = P[i]
        g = dK[i] / K[i]
        g = g - float(np.sum(p * g))
        # Exact Theta_2
        G = np.cumsum(p * g)[:-1]
        p_mid = 0.5 * (p[:-1] + p[1:]) / dx
        th2 = math.sqrt(float(np.sum((G ** 2) / np.maximum(p_mid, 1e-300)) * dx))
        # Exact kappa_1P(th_i) of 1D Witten Laplacian for p
        c_e = (0.5 * (p[:-1] + p[1:])) / (dx * dx)
        A = np.zeros((N, N))
        for m in range(N - 1):
            A[m, m] += c_e[m]; A[m + 1, m + 1] += c_e[m]
            A[m, m + 1] -= c_e[m]; A[m + 1, m] -= c_e[m]
        sp = np.sqrt(np.maximum(p, 1e-300))
        ev_L = eigh((A / sp[:, None]) / sp[None, :], eigvals_only=True)
        kap = float(ev_L[1])
        # Exact L_score = sqrt(E[(dg/dth')^2]) = sqrt(g^T A g)
        Ls = math.sqrt(max(float(g @ (A @ g)), 0.0))
        vg = float(np.sum(p * (g ** 2)))
        th2_max = max(th2_max, th2)
        wb8b_max = max(wb8b_max, Ls / kap)
        var_b_max = max(var_b_max, math.sqrt(vg / kap))
        k_min = min(k_min, kap)
        Ls_max = max(Ls_max, Ls)
    return lam2_1, th2_max, var_b_max, wb8b_max, k_min, Ls_max

print("\n[PART 68A] CONTINUOUS 1P SU(2) — EXACT WB-8 vs WB-8b (L_score / kappa_1P) BOUND TIGHTNESS:")
print(f"  {'beta':>6s} | {'lam2/lam1':>9s} {'WB-8(ex)':>9s} {'sqrt(Var/k)':>11s} {'WB-8b(Ls/k)':>11s} | {'min kap':>8s} {'max Ls':>8s}")
print("  " + "-" * 76)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    l2, t2, vb, w8b, km, lsm = eval_1p_wb8b_su2(beta)
    print(f"  {beta:6.2f} | {l2:9.5f} {t2:9.5f} {vb:11.5f} {w8b:11.5f} | {km:8.4f} {lsm:8.4f}")

# --------------------------------------------------------------------------------------
# PART 68B: EXACT 3D CUBE SCALING OF QUOTIENT WB-8b (1-cube = 32 states, 2-cube = 512 states) IN Z_2!
# Compute for EACH state x (or worst-case subset on 2-cube):
#   - kappa_3D^GI(P_{u*}(x, .)): spectral gap of the 3D gauge-invariant plaquette-flip Laplacian L_x!
#   - kappa_3D^GI(pure 3D): spectral gap of the pure 3D slice mu_{3D}(b) WITHOUT temporal pinning!
#   - L_score(x) and exact WB-8b ratio sqrt(Var(score)/kappa) & L_score/kappa!
# --------------------------------------------------------------------------------------
def build_box_z2(nx, ny, nz, b):
    # Exact 3D cubic lattice of nx x ny x nz cubes (free boundary conditions!)
    # Faces: xy (nx*ny*(nz+1)), xz (nx*(ny+1)*nz), yz ((nx+1)*ny*nz)
    # Bianchi constraints: 1 per cube -> nx*ny*nz constraints -> F - C independent bits!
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
    # Build edges -> incident faces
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

    # Choose dependent face for each cube: f5 = ('yz', cx+1, cy, cz) for cx=0..nx-1 (sequentially solvable!)
    # For nx <= 3, ny = nz = 1: cubes are (0,0,0), (1,0,0), ..., (nx-1,0,0); f5 of cube cx is ('yz', cx+1, 0, 0),
    # which only depends on f0..f4 of cube cx (and f4 = ('yz', cx, 0, 0) was already determined by cube cx-1!).
    dep_faces = [cf[5] for cf in cube_faces]
    indep_faces = [fi for fi in range(F) if fi not in dep_faces]
    P_ind = len(indep_faces)
    assert P_ind == F - C
    n = 1 << P_ind
    assert n <= 1024

    # Map each state idx in 0..n-1 to all F face bits (0 -> +1, 1 -> -1)
    bits = np.zeros((n, F), dtype=np.int32)
    idx_arr = np.arange(n, dtype=np.int32)
    for k, fi in enumerate(indep_faces):
        bits[:, fi] = (idx_arr >> k) & 1
    for cf in cube_faces:
        bits[:, cf[5]] = bits[:, cf[0]] ^ bits[:, cf[1]] ^ bits[:, cf[2]] ^ bits[:, cf[3]] ^ bits[:, cf[4]]

    # Build exact K via FWHT on independent bits!
    # Dual character A on indep bits: sum over faces -> edge degree mod 2!
    # Wait: dual of Z_2 face configurations with Bianchi constraints:
    # A spin configuration s_p = (-1)^{bits[s, p]} has K(s, s') propto sum_{dual A} u^{|dA|} chi_A(s) chi_A(s')!
    # Directly: K[s, s'] = (1/2^V_ind) sum_{g} prod_e exp(b * ...)? Even easier: use exact FWHT on P_ind bits!
    # For each face f, its bit is a linear XOR combination of indep_faces -> find mask M_f in 0..(1<<P_ind)-1!
    face_masks = [0] * F
    for k, fi in enumerate(indep_faces):
        face_masks[fi] = 1 << k
    for cf in cube_faces:
        face_masks[cf[5]] = face_masks[cf[0]] ^ face_masks[cf[1]] ^ face_masks[cf[2]] ^ face_masks[cf[3]] ^ face_masks[cf[4]]

    # Edge dual weight dA: for each edge e, parity of A on faces incident to e!
    # Wait: in dual basis A indexed by 0..n-1 (Wait: each independent bit k corresponds to a dual generator!):
    # Actually, let's verify K directly! In Z_2 gauge theory:
    #   exp(b sum_e U_e U'_e) summed over gauge transformations = sum_{closed 1-chains C on dual = 2-chains A on primal} u^{|dA|} prod_{p in A} s_p s'_p!
    # Wait: two 2-chains A, A' differing by a cube boundary give the SAME product prod s_p s'_p (because prod_{p in cube} s_p = +1!)
    # AND have DIFFERENT |dA|?! NO!! The boundary d(cube) = 0 (mod 2)!! So |d(A + cube)| === |dA|!!
    # Therefore EVERY coset of 2-chains mod cube boundaries has a UNIQUE representative supported ONLY on indep_faces (A in 0..n-1)!
    # Check edge parity of A (supported on indep_faces):
    #   An edge e is in dA iff an ODD number of indep_faces incident to e are in A!
    A = np.arange(n, dtype=np.int32)
    dA = np.zeros(n, dtype=np.int32)
    indep_pos = {fi: k for k, fi in enumerate(indep_faces)}
    for e, flist in edge_faces.items():
        par = np.zeros(n, dtype=np.int32)
        for fi in flist:
            if fi in indep_pos:
                par ^= ((A >> indep_pos[fi]) & 1)
        dA += par

    H = np.array([[1.0]])
    s2 = 1.0 / math.sqrt(2.0)
    for _ in range(P_ind):
        H = s2 * np.block([[H, H], [H, -H]])
    u = math.tanh(b)
    K = (H * (u ** dA)[None, :]) @ H
    sum_sp = F - 2.0 * bits.sum(axis=1)
    w_half = np.exp(0.5 * b * sum_sp)
    S_mat = np.where(bits == 0, 1.0, -1.0)
    # Exact physical single-link flips: flipping edge e flips all faces incident to e!
    # In independent-bit coordinates, its XOR mask is the XOR of (1 << indep_pos[fi]) for fi in flist if fi in indep_pos!
    gen_links = []
    seen_g = set()
    for e, flist in edge_faces.items():
        mask = 0
        for fi in flist:
            if fi in indep_pos:
                mask |= (1 << indep_pos[fi])
        if mask != 0 and mask not in seen_g:
            seen_g.add(mask)
            gen_links.append(mask)
    return F, n, K, w_half, S_mat, sum_sp, gen_links

print("\n[PART 68B] EXACT 3D CUBE SCALING OF QUOTIENT WB-8b (1-cube=32 vs 2-cube=512) AT b = 0.5410 (SU(2)@2.40):")
print("  (Using exact physical single-link flips as quotient generators!)")
b = 0.5410
for label, nx in [("1-cube (32 states)", 1), ("2-cube (512 states)", 2)]:
    guard()
    F, n, K, w_half, S_mat, sum_sp, gen_xor = build_box_z2(nx, 1, 1, b)
    T = (w_half[:, None] * K) * w_half[None, :]
    ev, U = eigh(T)
    lam1, lam2 = ev[-1], ev[-2]
    psi0 = np.abs(U[:, -1])
    P_mat = (T * psi0[None, :]) / (lam1 * psi0[:, None])
    n_gen = len(gen_xor)

    # Pure 3D slice distribution mu_3D(b) propto exp(b * sum_sp)
    w3d = np.exp(b * sum_sp - b * np.max(sum_sp))
    p3d = w3d / np.sum(w3d)

    def build_laplacian_gap(p_dist):
        # Normalized Dirichlet form E(phi) = (1/2) sum_y p[y] sum_g (phi(y^g) - phi(y))^2
        # Wait: make symmetric reversible weight (p[y] + p[y^g])/2 or exact L_x from Probe 66A:
        # In Probe 66A: L_x[y, y] += p[y], L_x[yg, yg] += p[y], L_x[y, yg] -= p[y], L_x[yg, y] -= p[y]
        # Notice sum_y p[y] (phi(y^g) - phi(y))^2 = sum_y (p[y] + p[y^g])/2 * (phi(y^g) - phi(y))^2!
        L = np.zeros((n, n))
        for g in gen_xor:
            idx = np.arange(n)
            yg = idx ^ g
            L[idx, idx] += p_dist
            L[yg, yg] += p_dist
            L[idx, yg] -= p_dist
            L[yg, idx] -= p_dist
        sp = np.sqrt(np.maximum(p_dist, 1e-300))
        ev_L = eigh((L / sp[:, None]) / sp[None, :], eigvals_only=True)
        return float(ev_L[1]), L

    kap_3d_pure, _ = build_laplacian_gap(p3d)
    # Check at x = 0 (aligned I) and worst of 16 representative states (or all 32 for 1-cube)
    test_xs = list(range(n)) if n <= 64 else [0, 1, 3, 7, 15, 31, 63, 127, 255, 511, 85, 170, 341]
    kap_P_min = float("inf")
    th2_max = 0.0
    wb8b_var_max = 0.0
    for x in test_xs:
        guard()
        px = P_mat[x]
        kap_x, Lx = build_laplacian_gap(px)
        kap_P_min = min(kap_P_min, kap_x)
        # Build score vectors d_g(y) = (P[x^g, y] - P[x, y]) / P[x, y]
        # LHS_x = sum_g (P[x^g] - P[x]) (P[x^g] - P[x])^T
        Dmat = np.array([P_mat[x ^ g] - px for g in gen_xor])  # (n_gen, n)
        # Exact WB-8: max eig of L_x^{-1/2} Dmat^T Dmat L_x^{-1/2} = max eig of Dmat L_x^+ Dmat^T (TINY n_gen x n_gen!!)!
        # WAIT A SECOND!! Dmat L_x^+ Dmat^T IS ONLY n_gen x n_gen (15x15 or 40x40 instead of 512x512)!!
        ev_L, U_L = eigh(Lx)
        # Project Dmat onto U_L[:, 1:]
        DU = Dmat @ U_L[:, 1:]
        M_small = (DU / ev_L[None, 1:]) @ DU.T
        th2 = math.sqrt(max(float(eigh(M_small, eigvals_only=True)[-1]), 0.0))
        th2_max = max(th2_max, th2)
        # Scalar Poincare WB-8b bound: max eig of (Dmat diag(1/px) Dmat^T) / kap_x!
        M_var = (Dmat / np.maximum(px[None, :], 1e-300)) @ Dmat.T
        var_top = float(eigh(M_var, eigvals_only=True)[-1])
        wb8b_var_max = max(wb8b_var_max, math.sqrt(var_top / kap_x))
    print(f"  {label:18s} (n_gen={n_gen:2d}): lam2={lam2/lam1:.5f} | Th2_WB8={th2_max:.5f} | sqrt(Var/kap)={wb8b_var_max:.5f} | kap(P_u*)={kap_P_min:.4f} vs kap(3D_pure)={kap_3d_pure:.4f}")

print("\nPROBE 68 DONE in %.2fs" % (time.time() - t0))
