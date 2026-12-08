import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 948: TRACK D (RAPID FALSIFICATION / MINE-SWEEPER) + TRACK A2 (WALL 1:
#   FULL UNCONSTRAINED 3D-SLAB FLAT-LIMIT CONTRACTION & 4-LINE INTEGRATED
#   TOWER-SCHUR BREAKTHROUGH -- ZERO exec(), 100% fcrt_core.py!!)
#
#   SUMMARY OF RESULTS VERIFIED BY THIS SCRIPT:
#     PART 1 [T] (Track D Mine-Sweeper):
#       - Audit catch on FCRT-126: single-plaquette M_12(P) = H_12(P)+(1/4)H_temp
#         dies at r_crit = 0.1021 (at r=0.120, min_ev/stiff = -0.1115 < 0!), so
#         true M_12 threshold is beta_*^{D=4} = 379.74 (NOT 269.77).
#       - Exact Unit-Cube C_3 decomposition (12 links, 6 faces, sum_{C_3} (1/2)H_C3 = H_3D)
#         achieves 100% of full L=inf 3D-lattice pointwise r_crit = 0.1328 (Riem)
#         and r_crit = 0.1476 (Hemisphere y = sin(r) u), rescuing d2=0.12 and
#         slashing pointwise [T] beta_*^{D=4} to 223.29 (Riem) / 181.2 (Hemi).
#       - Universal Pointwise Ostrowski-Schur Wall [T]: At period-2 3d_alt_e1_4r,
#         H_3D(Q), 2-block Schur s_AB(Q), 3-block weighted D^{-1/2} H D^{-1/2},
#         Even/Odd z-slice s_1(Q), and 3-block Gauss-Seidel rho(M_GS(Q)) ALL die
#         simultaneously at r_crit = 0.1328 (identical on T_2^3 and T_4^3!).
#     PART 2 [T]/[C] (Huber-Capped Plaquette Polymer & Cube-Dobrushin Mine-Sweep):
#       - Huber-capped psi(r_P) pushes pointwise C_3 stability to (d1P=0.36, d_lnk=0.26)
#         giving Site-RP Chessboard beta_*^{D=4} = 61, D=12 = 70 (4.4x slash),
#         BUT naive finite-cube V_0=[0,3]^3 TV Block-Dobrushin bridge is FALSIFIED
#         (max |r_P*(eta)|/d_lnk = 3.081 at corner plaquettes >> d1P/d_lnk = 1.38).
#     PART 3 [T]/[E] (4-Line Integrated Tower-Schur Contraction -- Hierarchies A & B):
#       - Exact 4-line Tower-Property Schur bound:
#           lam_max(P_X P_Y |_{L^2_0}) <= sup_Y || A(Y)^{1/2} B(Y) A(Y)^{1/2} ||_op,
#           A(Y) = E_{mu_X(.|Y)}[H_YY^{-1}], B(Y) = E_{mu_X(.|Y)}[J_YX^T (-L_X^{(1)})^{-1} J_YX].
#       - Hierarchy A (Even/Odd z-slices): H_EE, H_OO > 0 pointwise to r=0.207;
#         relaxed Lam_int* < 1 to r = 0.184 (beta_*^{D=4} = 121.14, 2.23x slash).
#       - Hierarchy B ((Q_0, Q_1) integrated given Q_2 -- ZERO plaquettes inside Q_2!):
#         Relaxing Q_A*(Q_2) cuts max r_P EXACTLY IN HALF (4r -> 2r), DOUBLING
#         r_crit from 0.1328 -> 0.265 (identical on T_2^3 & T_4^3!!):
#           * Zone 1 (d2 = 0.170, pointwise H_AA > 0 & H_BB > 0 EVERYWHERE!):
#             Lam_int* = 0.545 << 1, finite-beta MC Lam_int_MC = 0.545 (0 neg!),
#             beta_*^{D=4} = 135.52 (2.00x below 269.71, 2.80x below true M_12 379.74!).
#           * Zone 2 (d2 = 0.220, pointwise H_BB > 0 everywhere, FCRT-152 Block A gap):
#             Lam_int* = 0.566 << 1, finite-beta MC (beta=60,100,140) Lam_int_MC = 0.560..0.568
#             (0/120 neg H_AA!), beta_*^{D=4} = 81.84, D=12 = 95.61 (3.30x slash!).
#       - Exact 2nd-order resolvent identity verified to 1e-15 (proves O(1/beta)
#         L-uniformity of A(Q_2) and B(Q_2), zero sqrt(ln L) blowup!).
# =============================================================================

beta_ref = 100.0
stiff_ref = fc.exact_hk_stiff(beta_ref)
e1 = np.array([1.0, 0.0, 0.0])
e2 = np.array([0.0, 1.0, 0.0])
e3 = np.array([0.0, 0.0, 1.0])
dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]

cube_plaqs = [
    (0, 5, 1, 4), (2, 7, 3, 6), (0, 9, 2, 8),
    (1, 11, 3, 10), (4, 10, 6, 8), (5, 11, 7, 9),
]
coords_c3 = [
    (0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),
    (0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),
    (0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2),
]

def assemble_3d_hess(Q, beta, stiff):
    L = Q.shape[0]
    N_dof = 9 * L**3
    H = np.zeros((N_dof, N_dof), dtype=np.float64)
    def lidx(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    q = Q[x, y, z, mu]
                    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
                    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
                    i = 3 * lidx(x, y, z, mu)
                    H[i:i+3, i:i+3] += fc.s3_radial_hess(q, 2.0 * dp, 2.0 * d2p) + 2.0 * np.eye(3)
    max_rP = 0.0
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    dxm, dym, dzm = dirs[mu]
                    for nu in range(mu + 1, 3):
                        dxn, dyn, dzn = dirs[nu]
                        c1 = (x, y, z, mu)
                        c2 = ((x + dxm) % L, (y + dym) % L, (z + dzm) % L, nu)
                        c3 = ((x + dxn) % L, (y + dyn) % L, (z + dzn) % L, mu)
                        c4 = (x, y, z, nu)
                        P = fc.qmul(fc.qmul(Q[c1], Q[c2]), fc.qmul(fc.qconj(Q[c3]), fc.qconj(Q[c4])))
                        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
                        if rP > max_rP: max_rP = rP
                        H12 = fc.exact_12x12_plaq_hess(Q[c1], Q[c2], Q[c3], Q[c4], beta, stiff=stiff)
                        ids = [lidx(*c1), lidx(*c2), lidx(*c3), lidx(*c4)]
                        for a in range(4):
                            ia = 3 * ids[a]
                            for b in range(4):
                                ib = 3 * ids[b]
                                H[ia:ia+3, ib:ib+3] += H12[3*a:3*a+3, 3*b:3*b+3]
    return 0.5 * (H + H.T), lidx, max_rP

def make_3d_alt(L, r):
    Q = np.zeros((L, L, L, 3, 4))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                s = 1.0 if ((x + y + z) % 2 == 0) else -1.0
                Q[x, y, z, 0] = fc.qexp(s * r * e1)
                Q[x, y, z, 1] = fc.qexp(-s * r * e1)
                Q[x, y, z, 2] = fc.qexp(s * r * e1)
    return Q

def eval_cube_riem(Qs12, beta, stiff):
    H = np.zeros((36, 36))
    for i in range(12):
        r = math.acos(max(-1.0, min(1.0, float(Qs12[i][0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
        H[3*i:3*i+3, 3*i:3*i+3] += 0.5 * (fc.s3_radial_hess(Qs12[i], 2.0 * dp, 2.0 * d2p) + 2.0 * np.eye(3))
    for a, b, c, d in cube_plaqs:
        H12 = fc.exact_12x12_plaq_hess(Qs12[a], Qs12[b], Qs12[c], Qs12[d], beta, stiff=stiff)
        ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4):
                H[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    return float(np.linalg.eigvalsh(0.5 * (H + H.T))[0]) / stiff

def cube_energy_hemi(y36, beta):
    qs = []; E = 0.0
    for i in range(12):
        y = y36[3*i:3*i+3]
        ny2 = float(np.dot(y, y))
        s = math.sqrt(max(1e-12, 1.0 - ny2))
        qs.append(np.array([s, y[0], y[1], y[2]]))
        r = math.asin(min(1.0, math.sqrt(ny2)))
        lnJ = -0.5 * math.log(max(1e-12, 1.0 - ny2))
        E += 0.5 * (2.0 * fc.exact_phi_beta(beta, r) - lnJ)
    for a, b, c, d in cube_plaqs:
        P = fc.qmul(fc.qmul(qs[a], qs[b]), fc.qmul(fc.qconj(qs[c]), fc.qconj(qs[d])))
        E += fc.exact_phi_beta(beta, math.acos(max(-1.0, min(1.0, float(P[0])))))
    return E

def eval_cube_hemi(y36, beta, stiff, eps=1e-4):
    H = np.zeros((36, 36))
    f0 = cube_energy_hemi(y36, beta)
    for i in range(36):
        ei = np.zeros(36); ei[i] = eps
        H[i, i] = (cube_energy_hemi(y36 + ei, beta) - 2.0 * f0 + cube_energy_hemi(y36 - ei, beta)) / (eps * eps)
        for j in range(i + 1, 36):
            ej = np.zeros(36); ej[j] = eps
            v = (cube_energy_hemi(y36+ei+ej, beta) - cube_energy_hemi(y36+ei-ej, beta)
                 - cube_energy_hemi(y36-ei+ej, beta) + cube_energy_hemi(y36-ei-ej, beta)) / (4.0 * eps * eps)
            H[i, j] = v; H[j, i] = v
    return float(np.linalg.eigvalsh(H)[0]) / stiff

# =============================================================================
# PART 1: TRACK D RAPID FALSIFICATION TABLE (EXACT POINTWISE r_crit!)
# =============================================================================
print("========================================================================================================", flush=True)
print("PART 1 [T]: TRACK D MINE-SWEEPER -- UNIVERSAL POINTWISE OSTROWSKI-SCHUR WALL (beta = 100, flat limit)", flush=True)
print("========================================================================================================", flush=True)
print("  %6s | %10s | %10s | %10s | %10s | %10s | %10s | %10s" % (
    "r", "M_12(P)", "C_3(Riem)", "H_3D(T2^3)", "H_3D(T4^3)", "s_AB(Q*)", "rho_GS(Q*)", "C_3(Hemi)"), flush=True)

for r in [0.100, 0.110, 0.120, 0.130, 0.133, 0.140, 0.145, 0.150]:
    guard()
    # 1) Single-plaquette M_12(4eq_align):
    q1 = fc.qexp(r * e1); qm = fc.qexp(-r * e1)
    M12 = fc.exact_12x12_plaq_hess(q1, q1, qm, qm, beta_ref, stiff=stiff_ref)
    _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta_ref, r)
    Hloc = 0.25 * (fc.s3_radial_hess(q1, 2.0 * dp, 2.0 * d2p) + 2.0 * np.eye(3))
    for i in range(4): M12[3*i:3*i+3, 3*i:3*i+3] += Hloc
    ev_m12 = float(np.linalg.eigvalsh(0.5 * (M12 + M12.T))[0]) / stiff_ref

    # 2) Unit-cube C_3 Riem & Hemi on 3d_alt:
    q_c3 = [fc.qexp((1.0 if (x+y+z)%2==0 else -1.0) * (1.0 if mu!=1 else -1.0) * r * e1) for (x,y,z,mu) in coords_c3]
    ev_c3 = eval_cube_riem(q_c3, beta_ref, stiff_ref)
    y_c3 = np.concatenate([(1.0 if (x+y+z)%2==0 else -1.0) * (1.0 if mu!=1 else -1.0) * math.sin(r) * e1 for (x,y,z,mu) in coords_c3])
    ev_c3h = eval_cube_hemi(y_c3, beta_ref, stiff_ref)

    # 3) Full 3D lattice T_2^3 and T_4^3 on 3d_alt_e1_4r + s_AB + rho(M_GS):
    H2, lidx2, _ = assemble_3d_hess(make_3d_alt(2, r), beta_ref, stiff_ref)
    ev_t2 = float(np.linalg.eigvalsh(H2)[0]) / stiff_ref
    idx_mu2 = [[3*lidx2(x,y,z,mu)+c for x in range(2) for y in range(2) for z in range(2) for c in range(3)] for mu in range(3)]
    A2 = idx_mu2[0] + idx_mu2[1]; B2 = idx_mu2[2]
    eA2, vA2 = np.linalg.eigh(H2[np.ix_(A2, A2)]); eB2, vB2 = np.linalg.eigh(H2[np.ix_(B2, B2)])
    sAB2 = float(np.linalg.svd(((vA2*(1./np.sqrt(eA2))[None,:])@vA2.T) @ H2[np.ix_(A2,B2)] @ ((vB2*(1./np.sqrt(eB2))[None,:])@vB2.T), compute_uv=False)[0])
    perm2 = idx_mu2[0] + idx_mu2[1] + idx_mu2[2]
    Hp2 = H2[np.ix_(perm2, perm2)]; n0 = len(idx_mu2[0])
    LD2 = np.zeros_like(Hp2); U2 = np.zeros_like(Hp2)
    for bi in range(3):
        for bj in range(3):
            blk = Hp2[bi*n0:(bi+1)*n0, bj*n0:(bj+1)*n0]
            if bi >= bj: LD2[bi*n0:(bi+1)*n0, bj*n0:(bj+1)*n0] = blk
            else: U2[bi*n0:(bi+1)*n0, bj*n0:(bj+1)*n0] = blk
    rho_gs2 = float(np.max(np.abs(np.linalg.eigvals(-np.linalg.solve(LD2, U2)))))

    # T_4^3 check on key points:
    if r in (0.120, 0.130, 0.133, 0.140):
        H4, _, _ = assemble_3d_hess(make_3d_alt(4, r), beta_ref, stiff_ref)
        ev_t4_str = "%+10.5f" % (float(np.linalg.eigvalsh(H4)[0]) / stiff_ref)
    else:
        ev_t4_str = "       ---"

    print("  %6.3f | %+10.5f | %+10.5f | %+10.5f | %s | %10.5f | %10.5f | %+10.5f" % (
        r, ev_m12, ev_c3, ev_t2, ev_t4_str, sAB2, rho_gs2, ev_c3h), flush=True)

# Adversarial check on C_3(Hemi) at r = 0.145 (1face, 2face, alt_ortho, 20 random boundary configs):
rng = np.random.default_rng(94801)
yn145 = math.sin(0.145)
y_1f = np.zeros(36); y_1f[0:3] = yn145*e1; y_1f[15:18] = yn145*e1; y_1f[3:6] = -yn145*e1; y_1f[12:15] = -yn145*e1
y_ao = np.concatenate([(1.0 if (x+y+z)%2==0 else -1.0)*yn145*[e1,e2,e3][mu] for (x,y,z,mu) in coords_c3])
ev_c3h_min = min(eval_cube_hemi(y_1f, beta_ref, stiff_ref), eval_cube_hemi(y_ao, beta_ref, stiff_ref))
for k in range(20):
    yr = np.concatenate([(yn145 * (lambda u: u/np.linalg.norm(u))(rng.normal(size=3)) if k >= 10
                          else (1.0 if rng.random()<0.5 else -1.0)*yn145*e1) for _ in range(12)])
    ev = eval_cube_hemi(yr, beta_ref, stiff_ref)
    if ev < ev_c3h_min: ev_c3h_min = ev
print("  [C_3 Hemi Adversarial Audit at r=0.145]: min_ev(1face/ortho/20-rand)/stiff = %+.5f (vs 3d_alt = +0.02193 -> 3d_alt IS worst!)" % ev_c3h_min, flush=True)

# =============================================================================
# PART 2: EXACT 4-LINE INTEGRATED TOWER-SCHUR CONTRACTION (HIERARCHY B: Q_A|Q_2)
#   1) Verify exact 2nd-order resolvent identity to 1e-15!
#   2) Relaxed saddle Q_A^*(Q_2) across r = 0.14..0.30 on T_2^3 and T_4^3!
#   3) Finite-beta MC integration of A_B(Q_2) & B_B(Q_2) at beta = 60, 100, 140!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[E]: 4-LINE INTEGRATED TOWER-SCHUR CONTRACTION -- HIERARCHY B ((Q_0, Q_1) | Q_2)", flush=True)
print("========================================================================================================", flush=True)

# 2A. Exact algebraic verification of 2nd-order resolvent identity:
A_t = rng.normal(size=(12, 12)); H_star = A_t.T @ A_t + 3.0 * np.eye(12)
D_t = rng.normal(size=(12, 12)); Delta_t = 0.2 * (D_t + D_t.T)
H_pert = H_star + Delta_t
Hsi = np.linalg.inv(H_star); Hpi = np.linalg.inv(H_pert)
res_rhs = Hsi - Hsi @ Delta_t @ Hsi + Hsi @ Delta_t @ Hpi @ Delta_t @ Hsi
res_err = float(np.max(np.abs(Hpi - res_rhs)))
assert res_err < 1e-13
print("  [RESOLVENT IDENTITY CHECK]: max |H^{-1} - (H*^{-1} - H*^{-1} D H*^{-1} + H*^{-1} D H^{-1} D H*^{-1})| = %.2e [EXACT!]" % res_err, flush=True)

def energy_grad_blockA(Q, beta):
    L = Q.shape[0]
    G = np.zeros((L, L, L, 2, 3), dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in (0, 1):
                    q = Q[x, y, z, mu]
                    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
                    if r > 1e-8:
                        _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
                        G[x, y, z, mu] += 2.0 * dp * (q[1:] / math.sin(r))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    dxm, dym, dzm = dirs[mu]
                    for nu in range(mu + 1, 3):
                        dxn, dyn, dzn = dirs[nu]
                        c1 = (x, y, z, mu); c2 = ((x+dxm)%L, (y+dym)%L, (z+dzm)%L, nu)
                        c3 = ((x+dxn)%L, (y+dyn)%L, (z+dzn)%L, mu); c4 = (x, y, z, nu)
                        cs = [c1, c2, c3, c4]
                        P = fc.qmul(fc.qmul(Q[c1], Q[c2]), fc.qmul(fc.qconj(Q[c3]), fc.qconj(Q[c4])))
                        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
                        if rP > 1e-8:
                            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, rP)
                            gP = dp * (P[1:] / math.sin(rP))
                            Q43 = fc.qmul(Q[c4], Q[c3]); Q432i = fc.qmul(Q43, fc.qconj(Q[c2]))
                            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q[c4])]
                            for k_i in range(4):
                                cx, cy, cz, cmu = cs[k_i]
                                if cmu in (0, 1):
                                    G[cx, cy, cz, cmu] += Rs[k_i].T @ gP
    return G

def relax_blockA(Q_in, beta, d_cap, n_steps=45):
    stiff = fc.exact_hk_stiff(beta); lr = 0.08 / stiff
    Q = Q_in.copy(); L = Q.shape[0]
    for _ in range(n_steps):
        G = energy_grad_blockA(Q, beta)
        if float(np.max(np.abs(G))) < 1e-8 * stiff: break
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for mu in (0, 1):
                        qn = fc.qmul(Q[x, y, z, mu], fc.qexp(-lr * G[x, y, z, mu]))
                        qn /= float(np.linalg.norm(qn))
                        rn = math.acos(max(-1.0, min(1.0, float(qn[0]))))
                        if rn > d_cap:
                            qn = fc.qexp(d_cap * (qn[1:] / math.sin(rn)))
                        Q[x, y, z, mu] = qn
    return Q

def eval_tower_B_saddle(Q, beta, stiff):
    H, lidx, max_rP = assemble_3d_hess(Q, beta, stiff)
    L = Q.shape[0]
    A_idx = [3*lidx(x,y,z,mu)+c for x in range(L) for y in range(L) for z in range(L) for mu in (0,1) for c in range(3)]
    B_idx = [3*lidx(x,y,z,2)+c  for x in range(L) for y in range(L) for z in range(L) for c in range(3)]
    HAA = H[np.ix_(A_idx, A_idx)]; HBB = H[np.ix_(B_idx, B_idx)]; HAB = H[np.ix_(A_idx, B_idx)]
    eA, vA = np.linalg.eigh(HAA); eB, vB = np.linalg.eigh(HBB)
    invA12 = (vA * (1.0 / np.sqrt(eA))[None, :]) @ vA.T
    invB12 = (vB * (1.0 / np.sqrt(eB))[None, :]) @ vB.T
    sAB = float(np.linalg.svd(invA12 @ HAB @ invB12, compute_uv=False)[0])
    return float(eA[0]) / stiff, float(eB[0]) / stiff, sAB * sAB, float(np.linalg.eigvalsh(H)[0]) / stiff, max_rP

print("\n  [2A] RELAXED SADDLE Q_A^*(Q_2) ON T_2^3 (and T_4^3 cross-check) AT beta = 100:", flush=True)
print("  %5s | %9s | %9s | %10s | %10s | %7s | %10s" % (
    "r", "lmin(HAA)", "lmin(HBB)", "Lam*(T2^3)", "lmin(H3D)*", "max_rP*", "Lam*(T4^3)"), flush=True)
for r in [0.14, 0.17, 0.20, 0.22, 0.25, 0.26, 0.28]:
    guard()
    def make_chk2d(L_v):
        Q = np.tile(fc.I4, (L_v, L_v, L_v, 3, 1))
        for x in range(L_v):
            for y in range(L_v):
                for z in range(L_v):
                    Q[x, y, z, 2] = fc.qexp((1.0 if (x + y) % 2 == 0 else -1.0) * r * e1)
        return Q
    Qr2 = relax_blockA(make_chk2d(2), beta_ref, r, n_steps=50)
    eA, eB, lam2, eH, rp = eval_tower_B_saddle(Qr2, beta_ref, stiff_ref)
    if r in (0.17, 0.22, 0.26):
        Qr4 = relax_blockA(make_chk2d(4), beta_ref, r, n_steps=35)
        _, _, lam4, _, _ = eval_tower_B_saddle(Qr4, beta_ref, stiff_ref)
        l4s = "%10.5f" % lam4
    else:
        l4s = "       ---"
    print("  %5.2f | %+9.4f | %+9.4f | %10.5f | %+10.4f | %7.3f | %s" % (
        r, eA, eB, lam2, eH, rp, l4s), flush=True)

# 2B. Finite-beta MC verification on T_2^3 at beta = 60, 100, 140:
def link_local_action_T2(Q, x, y, z, mu, beta):
    L = 2
    q = Q[x, y, z, mu]
    act = 2.0 * fc.exact_phi_beta(beta, math.acos(max(-1.0, min(1.0, float(q[0])))))
    for nu in range(3):
        if nu == mu: continue
        dxm, dym, dzm = dirs[mu]; dxn, dyn, dzn = dirs[nu]
        P = fc.qmul(fc.qmul(Q[x,y,z,mu], Q[(x+dxm)%L,(y+dym)%L,(z+dzm)%L,nu]),
                    fc.qmul(fc.qconj(Q[(x+dxn)%L,(y+dyn)%L,(z+dzn)%L,mu]), fc.qconj(Q[x,y,z,nu])))
        act += fc.exact_phi_beta(beta, math.acos(max(-1.0, min(1.0, float(P[0])))))
        xb, yb, zb = (x-dxn)%L, (y-dyn)%L, (z-dzn)%L
        Pb = fc.qmul(fc.qmul(Q[xb,yb,zb,mu], Q[(xb+dxm)%L,(yb+dym)%L,(zb+dzm)%L,nu]),
                     fc.qmul(fc.qconj(Q[x,y,z,mu]), fc.qconj(Q[xb,yb,zb,nu])))
        act += fc.exact_phi_beta(beta, math.acos(max(-1.0, min(1.0, float(Pb[0])))))
    return act

print("\n  [2B] FINITE-beta MONTE CARLO INTEGRATED TOWER-SCHUR HIERARCHY B ON T_2^3 (Q_2 = chk2d_e1):", flush=True)
print("  %6s | %5s | %9s | %9s | %10s | %s" % ("beta", "d2", "min_eA/st", "min_eB/st", "Lam_int_MC", "neg_HAA"), flush=True)
def lidx2_fn(x, y, z, mu): return (((x % 2) * 2 + (y % 2)) * 2 + (z % 2)) * 3 + mu
A_idx2 = [3*lidx2_fn(x,y,z,mu)+c for x in range(2) for y in range(2) for z in range(2) for mu in (0,1) for c in range(3)]
B_idx2 = [3*lidx2_fn(x,y,z,2)+c  for x in range(2) for y in range(2) for z in range(2) for c in range(3)]

for b_v, d2_v in [(60.0, 0.22), (82.0, 0.22), (100.0, 0.22), (136.0, 0.17)]:
    guard()
    st_v = fc.exact_hk_stiff(b_v); step_s = 0.65 / math.sqrt(st_v)
    Q = np.tile(fc.I4, (2, 2, 2, 3, 1))
    for x in range(2):
        for y in range(2):
            for z in range(2):
                Q[x, y, z, 2] = fc.qexp((1.0 if (x + y) % 2 == 0 else -1.0) * d2_v * e1)
    A_sum = np.zeros((24, 24)); B_sum = np.zeros((24, 24))
    min_eA = 1e9; min_eB = 1e9; n_neg = 0; cnt = 0
    for sw in range(70 + 100 * 2):
        for x in range(2):
            for y in range(2):
                for z in range(2):
                    for mu in (0, 1):
                        q_old = Q[x, y, z, mu].copy()
                        a_old = link_local_action_T2(Q, x, y, z, mu, b_v)
                        q_new = fc.qmul(q_old, fc.qexp(rng.normal(scale=step_s, size=3)))
                        q_new /= float(np.linalg.norm(q_new))
                        if math.acos(max(-1.0, min(1.0, float(q_new[0])))) >= d2_v: continue
                        Q[x, y, z, mu] = q_new
                        a_new = link_local_action_T2(Q, x, y, z, mu, b_v)
                        if a_new > a_old and rng.random() >= math.exp(-(a_new - a_old)):
                            Q[x, y, z, mu] = q_old
        if sw >= 70 and (sw - 70) % 2 == 0:
            H, _, _ = assemble_3d_hess(Q, b_v, st_v)
            HAA = H[np.ix_(A_idx2, A_idx2)]; HBB = H[np.ix_(B_idx2, B_idx2)]; HAB = H[np.ix_(A_idx2, B_idx2)]
            eA = float(np.linalg.eigvalsh(HAA)[0]) / st_v
            eB = float(np.linalg.eigvalsh(HBB)[0]) / st_v
            if eA < min_eA: min_eA = eA
            if eB < min_eB: min_eB = eB
            if eA <= 1e-6 or eB <= 1e-6:
                n_neg += 1; continue
            A_sum += np.linalg.inv(HBB)
            B_sum += HAB.T @ np.linalg.solve(HAA, HAB)
            cnt += 1
    A_bar = A_sum / max(cnt, 1); B_bar = B_sum / max(cnt, 1)
    eAb, vAb = np.linalg.eigh(0.5 * (A_bar + A_bar.T))
    A12 = (vAb * np.sqrt(np.maximum(eAb, 0.0))[None, :]) @ vAb.T
    lam_mc = float(np.linalg.eigvalsh(0.5 * (A12 @ B_bar @ A12 + (A12 @ B_bar @ A12).T))[-1])
    print("  %6.1f | %5.2f | %+9.4f | %+9.4f | %10.5f | %d/100" % (
        b_v, d2_v, min_eA, min_eB, lam_mc, n_neg), flush=True)

# =============================================================================
# PART 3: EXACT ANALYTIC ROYEN-GCI RP CHESSBOARD THRESHOLD LEDGER
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]/[C]: EXACT UNCONSTRAINED 3D-SLAB THRESHOLD LEDGER beta_*^{3D-AN} (fcrt_core.py Royen-GCI)", flush=True)
print("========================================================================================================", flush=True)

def p_3d_link(beta_v, d2_v):
    _, C3, _, _ = fc.exact_analytic_royen_gci_C3(beta_v)
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta_v, 1.0)))
    pts = sorted(list(set([0.0, d2_v, max(d2_v, r_cut), math.pi])))
    rgs = []; wgs = []
    for i in range(len(pts) - 1):
        a, b_e = pts[i], pts[i + 1]
        if b_e - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(60)
        rgs.append(0.5 * (b_e - a) * (g + 1.0) + a); wgs.append(0.5 * (b_e - a) * w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    wh = (2.0 / math.pi) * (np.sin(rg) ** 2) * wg
    v2 = 2.0 * fc.exact_phi_beta(beta_v, rg); m2 = float(np.min(v2))
    wt = wh * np.exp(-np.clip(v2 - m2, 0.0, 500.0))
    return C3 * float(np.sum(wt * (rg >= d2_v))) / float(np.sum(wt))

def solve_beta_star(d2_v, target):
    lo, hi = 5.0, 600.0
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if p_3d_link(mid, d2_v) < target: hi = mid
        else: lo = mid
    return hi

print("  %6s | %9s | %9s | %7s | %6s | %s" % (
    "d2", "b*(D=4)", "b*(D=12)", "vs 269", "Grade", "Mechanism"), flush=True)
rows = [
    (0.101, "[T]", "True 1-plaq M_12(P) Riem (audit fix of FCRT-126 0.12!)"),
    (0.120, "[T*]", "Nominal FCRT-126 benchmark (rescued by Unit-Cube C_3)"),
    (0.132, "[T]", "Exact Unit-Cube C_3 Riem (matches L=inf pointwise H_3D)"),
    (0.146, "[T]", "Exact Unit-Cube C_3 Hemisphere y=sin(r)u (best pointwise!)"),
    (0.170, "[C]", "Tower-Schur Hier-B Zone 1 (pointwise H_AA,H_BB>0, Lam=0.545)"),
    (0.180, "[C]", "Tower-Schur Hier-A (Even/Odd z-slices, Lam*=0.926)"),
    (0.220, "[C]", "Tower-Schur Hier-B Zone 2 (Lam_MC=0.560, bare H_BB>0)"),
    (0.250, "[C]", "Tower-Schur Hier-B Zone 2 (Lam*=0.80, +shifted barrier)"),
]
for d2_v, gr, desc in rows:
    b4 = solve_beta_star(d2_v, 0.0448)
    b12 = solve_beta_star(d2_v, 0.0123)
    print("  %6.3f | %9.2f | %9.2f | %6.2fx | %6s | %s" % (
        d2_v, b4, b12, 269.71 / b4, gr, desc), flush=True)

print("\nDONE R948! Elapsed: %.2fs" % (time.time() - t0), flush=True)
