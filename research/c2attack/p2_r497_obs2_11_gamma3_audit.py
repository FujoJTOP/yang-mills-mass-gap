import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# EXACT AUDIT OF gamma_3 = inf_{g in V_rest} <g, H_1P g> / (sum_{i=1}^4 ||P_i^* g||^2)
# ON Z_q (q = 3, 4 -> 81 & 256 states, EXACT GROUP MULTIPLICATION W_{-i} = prod_{j!=i} U_j!)
# AND ON 2T? No, test Z_4 and Q_8 (non-Abelian 8-element quaternion group: 8^4 = 4096? Even Q_8 8^3=512!)
# Test Z_3 (81 states) and S_3 (6-element non-Abelian group: 6^4 = 1296 states — EXACT DENSE MATRIX!)
# ==============================================================================
# Build S_3 (6-element non-Abelian group) multiplication table:
import itertools
perms = list(itertools.permutations([0, 1, 2]))
p2i = {p: idx for idx, p in enumerate(perms)}
MULT6 = np.empty((6, 6), dtype=np.int32)
for i, p in enumerate(perms):
    for j, q in enumerate(perms):
        MULT6[i, j] = p2i[tuple(p[q[k]] for k in range(3))]

def audit_gamma3(q, MULT, p_list, K_vec, label):
    N = q ** 4
    ij = MULT[:, :, None, None]
    kl = MULT[None, None, :, :]
    ijkl = MULT[ij, kl]
    mu = p_list[0][:,None,None,None] * p_list[1][None,:,None,None] * p_list[2][None,None,:,None] * p_list[3][None,None,None,:] * K_vec[ijkl]
    mu /= np.sum(mu)
    sq = np.sqrt(mu).ravel()

    # Build E_0..E_3 and P_0^*..P_3^* (projection onto W_{-a} = product of other 3 elements in cyclic order!)
    # Note: u0*u1*u2*u3 = u0*(u1*u2*u3) = (u0*u1)*u2*u3 etc. For class function K(u0 u1 u2 u3):
    #   a=0: W_{-0} = u1 * u2 * u3
    #   a=1: W_{-1} = u2 * u3 * u0
    #   a=2: W_{-2} = u3 * u0 * u1
    #   a=3: W_{-3} = u0 * u1 * u2
    Es = []
    Pstars = []
    # Precompute 4D coordinate arrays
    c0, c1, c2, c3 = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), np.arange(q), indexing='ij')
    W_arrs = [
        MULT[MULT[c1, c2], c3].ravel(),
        MULT[MULT[c2, c3], c0].ravel(),
        MULT[MULT[c3, c0], c1].ravel(),
        MULT[MULT[c0, c1], c2].ravel(),
    ]
    for a in range(4):
        E = np.zeros((N, N))
        for i0 in range(q):
            for i1 in range(q):
                for i2 in range(q):
                    inds = []
                    for v in range(q):
                        cc = [i0, i1, i2]; cc.insert(a, v)
                        inds.append(((cc[0]*q + cc[1])*q + cc[2])*q + cc[3])
                    w = sq[inds]; w /= np.linalg.norm(w)
                    E[np.ix_(inds, inds)] = np.outer(w, w)
        Es.append(E)
        Ps = np.zeros((N, N))
        wa = W_arrs[a]
        for val in range(q):
            inds = np.where(wa == val)[0]
            w = sq[inds]; w /= np.linalg.norm(w)
            Ps[np.ix_(inds, inds)] = np.outer(w, w)
        Pstars.append(Ps)

    H = 4.0 * np.eye(N) - sum(Es)
    P0 = np.outer(sq, sq)

    # V_add basis:
    B_cols = []
    for a in range(4):
        for v in range(q):
            vec = np.zeros((q, q, q, q)); sl = [slice(None)] * 4; sl[a] = v; vec[tuple(sl)] = 1.0
            B_cols.append(vec.ravel() * sq)
    B = np.column_stack(B_cols)
    B = B - np.outer(sq, sq @ B)
    U_add, s_add, _ = np.linalg.svd(B, full_matrices=False)
    U_add = U_add[:, s_add > 1e-10]
    P_rest = np.eye(N) - P0 - U_add @ U_add.T
    U_rest, s_r, _ = np.linalg.svd(P_rest, full_matrices=False)
    U_rest = U_rest[:, s_r > 1e-10]

    # Exact H_rest and M_star = sum_{a=0}^3 (P_a^* - P0) restricted to V_rest!
    H_rest = U_rest.T @ H @ U_rest
    ev_r, vec_r = np.linalg.eigh(H_rest)
    g_rest = float(ev_r[0])
    M_star = sum(Ps - P0 for Ps in Pstars)
    M_rest = U_rest.T @ M_star @ U_rest
    # gamma_3 = 1 / lambda_max( H_rest^{-1/2} M_rest H_rest^{-1/2} )!
    H_inv_half = (vec_r / np.sqrt(ev_r)[None, :]) @ vec_r.T
    lam_max_3 = float(np.linalg.eigvalsh(H_inv_half @ M_rest @ H_inv_half)[-1])
    gamma_3 = 1.0 / lam_max_3
    # Also lambda_max(M_rest) itself (how orthogonal are P_a^* on V_rest?):
    lam_M_rest = float(np.linalg.eigvalsh(M_rest)[-1])

    # Check exact g_1P, g_add, rho_cond, and our NEW OBS2-11-gamma3 bound!
    g_1P = float(np.linalg.eigvalsh(H)[1])
    g_add = float(np.linalg.eigvalsh(U_add.T @ H @ U_add)[0])
    rc = 0.0
    for a in range(4):
        Ba = B[:, a*q:(a+1)*q]
        Ua, sa, _ = np.linalg.svd(Ba, full_matrices=False); Ua = Ua[:, sa > 1e-10]
        rc = max(rc, float(np.linalg.svd(Es[a] @ Ua, compute_uv=False)[0]))
    a_val = (rc ** 2) / (1.0 - rc ** 2)
    # Optimize t > 0 in min( (1 - t * a/gamma_3) * g_add,  (1 - 1/t) * g_rest ):
    c_eff = a_val / gamma_3
    # Set (1 - c_eff * t) * g_add = (1 - 1/t) * g_rest
    # => c_eff * g_add * t^2 + (g_rest - g_add) * t - g_rest = 0
    disc = (g_rest - g_add)**2 + 4.0 * c_eff * g_add * g_rest
    t_opt = (-(g_rest - g_add) + math.sqrt(disc)) / (2.0 * c_eff * g_add) if c_eff > 1e-15 else 1e9
    g1P_new = (1.0 - c_eff * t_opt) * g_add
    K_ratio = float(np.min(K_vec) / np.max(K_vec))
    print(f"  [{label:16s}] g_1P={g_1P:.5f} | g_add={g_add:.5f}, g_rest={g_rest:.5f} (2*Kr={2*K_ratio:.4f}) | "
          f"gamma_3={gamma_3:.4f} (3*Kr={3*K_ratio:.4f}), lam(M_rest)={lam_M_rest:.4f} | g1P_lb={g1P_new:.5f} (viol={g1P_new-g_1P:+.2e})")
    assert g1P_new <= g_1P + 1e-10

print("=== EXACT NON-ABELIAN S_3 (6^4 = 1296 STATES) AUDIT OF gamma_3 AND OBS2-11-GAMMA3 ===")
# On S_3: class function K_vec(g) = exp(beta * chi_std(g)): identity (0) -> 2, transpositions (1,2,3) -> 0, 3-cycles (4,5) -> -1
chi_s3 = np.array([2.0 if p == (0,1,2) else (-1.0 if (p[0]!=0 and p[1]!=1 and p[2]!=2) else 0.0) for p in perms])
rng = np.random.default_rng(497)
for beta in [0.15, 0.25, 0.35]:
    Kv = np.exp(beta * chi_s3)
    audit_gamma3(6, MULT6, [np.ones(6)/6]*4, Kv, f"S3 Haar b={beta}")
    p_al = np.exp(5.0 * beta * chi_s3); p_al /= np.sum(p_al)
    audit_gamma3(6, MULT6, [p_al]*4, Kv, f"S3 align b={beta}")
    p_rnd = [rng.uniform(0.2, 2.0, size=6) for _ in range(4)]
    for i in range(4): p_rnd[i] /= np.sum(p_rnd[i])
    audit_gamma3(6, MULT6, p_rnd, Kv, f"S3 rand b={beta}")

print("DONE in %.2fs" % (time.time() - t0))
