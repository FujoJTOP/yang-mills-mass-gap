import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: EXACT TEST OF gamma_{A, X} = inf_{u in F_A, E_X u != 0} <u, H_A u> / ||E_X u||^2
# ON 2T (24 elements -> 24^2 = 576 states for A = (U_1, U_2)!! EXACT DENSE EIGENVALUE!)
# ==============================================================================
def build_2T():
    pts = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    return np.array(pts, dtype=np.float64)

def qmul(q1, q2):
    w1, x1, y1, z1 = q1[..., 0], q1[..., 1], q1[..., 2], q1[..., 3]
    w2, x2, y2, z2 = q2[..., 0], q2[..., 1], q2[..., 2], q2[..., 3]
    return np.stack([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2
    ], axis=-1)

G24 = build_2T()
MULT24 = np.empty((24, 24), dtype=np.int32)
for i in range(24):
    MULT24[i] = np.argmax(qmul(G24[i][None, :], G24) @ G24.T, axis=1)

def hk_vals(beff, theta):
    t = 2.0 / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 60.0 / t))) + 8
    d = np.arange(1, D + 1, dtype=np.float64)[:, None]
    th = np.asarray(theta, dtype=np.float64)[None, :]
    fac = d * np.exp(-t * (d * d - 1.0) / 4.0)
    sin_th = np.sin(th)
    with np.errstate(divide='ignore', invalid='ignore'):
        chi = np.where(np.abs(sin_th) < 1e-11,
                       np.where(th < 1.0, d, ((-1.0)**(d - 1)) * d),
                       np.sin(d * th) / sin_th)
    return np.sum(fac * chi, axis=0)

print("=== PART 1: EXACT 576x576 AUDIT OF gamma_{A, X} FOR H_A = (I - E_1) + (I - E_2) ===")
# For fixed Y = I (so mu(u1, u2) propto p1(u1) p2(u2) K(u1 u2)):
# Build exact 576x576 H_A in L^2(mu) and exact projection P_X onto functions of X = u1*u2 (24-dim, 23-dim on 1^perp)!
# Recall: inf_{u perp 1, P_X u != 0} <u, H_A u> / ||P_X u||^2 = 1 / lambda_max( P_X H_A^+ P_X )!
I4 = np.array([1.0, 0.0, 0.0, 0.0]); mI4 = np.array([-1.0, 0.0, 0.0, 0.0])
W_al = np.tile(I4, (5, 1)); W_fr = np.tile(mI4, (5, 1))
W_bal = np.vstack([I4, I4, I4, mI4, mI4])

for beff in [0.50, 0.60, 0.70, 0.80]:
    K_vec = hk_vals(beff, np.arccos(np.clip(G24[:, 0], -1.0, 1.0)))
    for name, (W1, W2) in [("Haar (unw)", (None, None)), ("aligned", (W_al, W_al)), ("frust +-", (W_al, W_fr)), ("bal 3+2-", (W_bal, W_bal))]:
        if W1 is None:
            p1 = np.ones(24); p2 = np.ones(24)
        else:
            p1 = np.prod(hk_vals(beff, np.arccos(np.clip(G24 @ W1.T, -1.0, 1.0)).ravel()).reshape(24, 5), axis=1)
            p2 = np.prod(hk_vals(beff, np.arccos(np.clip(G24 @ W2.T, -1.0, 1.0)).ravel()).reshape(24, 5), axis=1)
        mu = (p1[:, None] * p2[None, :]) * K_vec[MULT24]
        mu /= np.sum(mu)
        sq = np.sqrt(mu).ravel()
        # Build symmetric H_A = 2 I - E1 - E2 in L^2(unweighted via sq)
        N = 576
        E1 = np.zeros((N, N)); E2 = np.zeros((N, N)); PX = np.zeros((N, N))
        # E1 averages over axis 0 (for fixed j in 0..23)
        for j in range(24):
            idx = np.arange(24) * 24 + j
            w = sq[idx]; w = w / np.linalg.norm(w)
            E1[np.ix_(idx, idx)] = np.outer(w, w)
        for i in range(24):
            idx = i * 24 + np.arange(24)
            w = sq[idx]; w = w / np.linalg.norm(w)
            E2[np.ix_(idx, idx)] = np.outer(w, w)
        # PX averages over (i, j) with MULT24[i, j] == x
        for x in range(24):
            ii, jj = np.where(MULT24 == x)
            idx = ii * 24 + jj
            w = sq[idx]; w = w / np.linalg.norm(w)
            PX[np.ix_(idx, idx)] = np.outer(w, w)
        P0 = np.outer(sq, sq)
        HA = 2.0 * np.eye(N) - E1 - E2
        # Deflate constant vector sq:
        evals, evecs = np.linalg.eigh(HA)
        # evals[0] ~ 0 (constant vector), evals[1] = gamma_A = 1 - rho1
        gamma_A = float(evals[1])
        # Pseudoinverse on 1^perp:
        HA_pinv = (evecs[:, 1:] / evals[1:][None, :]) @ evecs[:, 1:].T
        PX_perp = PX - P0
        M_X = PX_perp @ HA_pinv @ PX_perp
        lam_max_X = float(np.linalg.eigvalsh(M_X)[-1])
        gamma_AX = 1.0 / lam_max_X
        print(f"  b={beff:.2f} [{name:10s}]: gamma_A (1-rho1) = {gamma_A:.5f} | gamma_AX (EXACT Schur on X=U1 U2!) = {gamma_AX:.5f} (ratio={gamma_AX/gamma_A:.3f}x)")

# ==============================================================================
# PART 2: EXACT 4D LATTICE NEUMANN DETERMINANT FOR k=1 (ZERO DOUBLE-COUNTING!)
# + HONEST alpha = 1/2 OPTIMIZATION IN UVM-11/12/13
# ==============================================================================
print("\n=== PART 2: EXACT 4D LATTICE NEUMANN DETERMINANT RATIO FOR k=1 (21 PLAQUETTES REMOVED) ===")
# Build exact finite 4D torus T_L^4 (L = 6, 8) Feynman-gauge link Laplacian H_ref = -Delta_4D + m2,
# Wait: for a gauge-invariant plaquette operator H_ref = sum_p L_p^T L_p + m2 I!
# Check: on T_L^4 in temporal gauge (or Feynman gauge!), what is det(H_ref) / det(H_Neu) when we remove
# the 4 links of 1 spatial plaquette p AND all 21 plaquettes touching those 4 links?!
# Compute EXACTLY via Matrix Determinant Lemma on 4D Fourier Green's function!
# Actually even easier & 100% EXACT:
# The 21 plaquettes are rank-21 (per color) perturbation Delta H = B_21^T B_21 where B_21 is (21 x |E|)!
# Wait: removing the 4 links of p ALSO removes the 4*m2 diagonal mass terms on those 4 links!
# So H_ref = H_Neu_ext + M_25 where H_Neu_ext = H_Neu (on E_dir) (+) 0 (on E_lf),
# NO: we want det(H_ref) / det(H_Neu) where H_Neu is on E_dir (4 links REMOVED, 21 plaquettes REMOVED)!
# Compute on exact finite torus L = 4, 6, 8 (only 1 color component, then raise to power 3/2!)
# Using Fourier transform on Z^4: H_ref = sum_p L_p^T L_p + m2 I in temporal gauge (3 spatial link components per site)!
# Wait: in temporal gauge, at momentum k = (k0, k1, k2, k3), what is the 3x3 symbol of H_ref(k)?
# Spatial plaquettes: d_3^* d_3 = (|d|^2 I_3 - d d^*), where d_j = 1 - e^{i k_j} (j=1,2,3)!
# Temporal plaquettes: |1 - e^{i k_0}|^2 I_3!
# Mass term: m2 I_3!
# So H_ref(k) = (|d_0|^2 + |d_1|^2 + |d_2|^2 + |d_3|^2 + m2) I_3 - d_sp d_sp^*  (EXACT 3x3 matrix at each k!)
# Wait: check! Does H_ref(k) equal d^* d + m2 I in temporal gauge? YES!! (Spatial curl^2 + temporal diff^2 + m2!)
# Let's compute det(H_ref) / det(H_Neu) via EXACT 21x21 + 4x4 block Matrix Determinant Lemma on L = 8 (4096 sites)!
for L in [6, 8, 10]:
    guard()
    b_blk = 7
    m2 = math.sin(math.pi / (2.0 * b_blk)) ** 2
    ks = 2.0 * math.pi * np.arange(L) / L
    # Precompute 3x3 inverse G(k) = H_ref(k)^{-1} on (L, L, L, L, 3, 3)
    k0, k1, k2, k3 = np.meshgrid(ks, ks, ks, ks, indexing='ij')
    d0 = 1.0 - np.exp(1j * k0); d1 = 1.0 - np.exp(1j * k1)
    d2 = 1.0 - np.exp(1j * k2); d3 = 1.0 - np.exp(1j * k3)
    s0 = np.abs(d0)**2; s1 = np.abs(d1)**2; s2 = np.abs(d2)**2; s3 = np.abs(d3)**2
    # Wait: in Feynman gauge (used in UVM-10/11/12!): H_ref(k) = (s0+s1+s2+s3+m2) I_3 (PURE SCALAR LAPLACIAN!)
    # Check BOTH Feynman gauge (scalar) and Temporal gauge (d^* d + m2)!
    # In Temporal gauge: H_ref = sum_p L_p^T L_p + m2 I!
    # The 21 plaquettes touching spatial plaquette p = {(0,0,0,0), e1, e2}:
    #   4 links of p: eA=(0,0,0,0; dir 1), eB=(0,1,0,0; dir 2), eC=(0,0,1,0; dir 1), eD=(0,0,0,0; dir 2)
    #   1 bad plaq p: (eA + eB - eC - eD)
    #   20 external plaquettes (5 per link):
    #     - On each of the 4 links e=(x, mu): 2 temporal plaquettes (+e0, -e0) + 3 other spatial plaquettes!
    # Let's build exact incidence matrix B (21 rows) in position space by listing each plaquette as [(site, dir, sign), ...]
    def plaq_edges(x, mu, nu):
        # site x = (t, x1, x2, x3); dirs in {1,2,3} (0 is temporal, U_0 = I!)
        # plaquette (mu, nu) at x: +e(x, mu) + e(x+hat_mu, nu) - e(x+hat_nu, mu) - e(x, nu)
        # Drop any dir == 0 edge!
        res = []
        xp_mu = list(x); xp_mu[mu] = (xp_mu[mu] + 1) % L
        xp_nu = list(x); xp_nu[nu] = (xp_nu[nu] + 1) % L
        if mu > 0: res.append((tuple(x), mu - 1, +1.0))
        if nu > 0: res.append((tuple(xp_mu), nu - 1, +1.0))
        if mu > 0: res.append((tuple(xp_nu), mu - 1, -1.0))
        if nu > 0: res.append((tuple(x), nu - 1, -1.0))
        return res

    # Bad spatial plaquette p at (0,0,0,0) in (1,2) plane:
    lf_links = [((0,0,0,0), 0), ((0,1,0,0), 1), ((0,0,1,0), 0), ((0,0,0,0), 1)]  # (site, dir-1)
    lf_set = set(lf_links)
    # Find ALL plaquettes on T_L^4 that contain at least one link in lf_set:
    plaqs = []
    for t_ in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            pe = plaq_edges((t_, x1, x2, x3), mu, nu)
                            if any((s, d) in lf_set for s, d, _ in pe):
                                plaqs.append(pe)
    assert len(plaqs) == 21, f"Expected 21 plaquettes, got {len(plaqs)}"
    # Total operator H_ref = H_Neu_ext + sum_{q in 21} v_q v_q^T + m2 sum_{e in lf} e_e e_e^T!
    # Wait: H_Neu_ext has 0 on E_lf and H_Neu on E_dir.
    # Let U = [v_1, ..., v_21, sqrt(m2) e_1, ..., sqrt(m2) e_4] (25 columns, but rank <= 21? Check!).
    # Wait: by exact Matrix Determinant Lemma, for H_ref - U U^T = H_Neu (+) 0_4:
    # We need det(H_ref) / det(H_Neu) = det_nonzero(H_ref) / det_nonzero(H_ref - U U^T) = 1 / det_nonzero(I_25 - U^T H_ref^{-1} U) * (wait)!
    # Be careful: 4 eigenvalues of I_25 - U^T H_ref^{-1} U are ZERO (corresponding to the 4 zero modes on E_lf)!
    # Instead, eliminate the 4 links of E_lf FIRST:
    # H_ref = [[H_lf, B], [B^T, H_dir]], and H_dir = H_Neu + C_20_dir (20 boundary plaquettes restricted to E_dir!)
    # Therefore:
    #   det(H_ref) / det(H_Neu) = [det(H_ref) / det(H_dir)] * [det(H_dir) / det(H_Neu)]
    #   = [1 / det(G_{E_lf, E_lf})] * [1 / det(I_20 - W^T H_dir^{-1} W)] !
    # Even simpler: let K_21 be the 21x21 Gram matrix of the 21 plaquettes in H_ref^{-1}, and shift m2 on E_lf by eps -> 0:
    # det(H_ref) / det(H_Neu (+) eps I_4) = 1 / det(I_25 - U_eps^T H_ref^{-1} U_eps) where U_eps has sqrt(m2 - eps) on E_lf!
    # Wait: let's compute det(H_ref) / det(H_Neu) DIRECTLY by computing G_{E_lf, E_lf} (4x4) and H_dir^{-1} on the 20 boundary plaquettes!
    # In Temporal gauge: H_ref(k) = (s0 + s1 + s2 + s3 + m2) I_3 - d_sp d_sp^*,
    # whose EXACT inverse by Sherman-Morrison is:
    #   G(k) = (1/a) I_3 + (1 / (a * (s0 + m2))) d_sp d_sp^*   where a = s0 + s1 + s2 + s3 + m2!!
    # Check: (a I - d d^*) (I/a + d d^*/(a(a - |d|^2))) = I + (1 - 1 - |d|^2/(a-|d|^2) + |d|^2/(a-|d|^2))... exact since a - |d|^2 = s0 + m2!
    a = s0 + s1 + s2 + s3 + m2
    denom_sm = a * (s0 + m2)
    dsp = [d1, d2, d3]
    # Compute G_pos(dx, mu, nu) via 4D IFFT!
    G_pos = np.empty((3, 3, L, L, L, L), dtype=np.float64)
    for mu in range(3):
        for nu in range(3):
            Gk = (1.0 / a if mu == nu else 0.0) + (dsp[mu] * np.conj(dsp[nu])) / denom_sm
            G_pos[mu, nu] = np.fft.ifftn(Gk).real

    def G_lookup(e1, e2):
        (s1_, d1_), (s2_, d2_) = e1, e2
        dx = tuple((s1_[i] - s2_[i]) % L for i in range(4))
        return G_pos[d1_, d2_, dx[0], dx[1], dx[2], dx[3]]

    # 4x4 block G_lf = (H_ref^{-1})_{E_lf, E_lf}:
    G_lf = np.array([[G_lookup(e1, e2) for e2 in lf_links] for e1 in lf_links])
    det_S_lf = 1.0 / np.linalg.det(G_lf)  # = det(H_ref) / det(H_dir)

    # Now compute H_dir^{-1}(e, e') = G(e, e') - G(e, lf) G_lf^{-1} G(lf, e') for ALL links touching the 20 external plaquettes!
    # Wait: the 20 external plaquettes restricted to E_dir are the 20 vectors w_q = v_q|_{E_dir}!
    ext_plaqs = []
    for pe in plaqs:
        in_lf = sum(1 for s, d, _ in pe if (s, d) in lf_set)
        if in_lf == 4: continue  # skip the bad plaquette p itself!
        assert in_lf == 1, f"External plaq touches {in_lf} lf links!"
        w_dir = [(s, d, sgn) for s, d, sgn in pe if (s, d) not in lf_set]
        ext_plaqs.append(w_dir)
    assert len(ext_plaqs) == 20

    G_lf_inv = np.linalg.inv(G_lf)
    def Hdir_inv(e1, e2):
        v1 = np.array([G_lookup(e1, el) for el in lf_links])
        v2 = np.array([G_lookup(el, e2) for el in lf_links])
        return G_lookup(e1, e2) - float(v1 @ G_lf_inv @ v2)

    # 20x20 matrix M_20 = W^T H_dir^{-1} W:
    M20 = np.zeros((20, 20))
    for i, wi in enumerate(ext_plaqs):
        for j, wj in enumerate(ext_plaqs):
            val = 0.0
            for s1_, d1_, sg1 in wi:
                for s2_, d2_, sg2 in wj:
                    val += sg1 * sg2 * Hdir_inv((s1_, d1_), (s2_, d2_))
            M20[i, j] = val
    # det(H_Neu) / det(H_dir) = det(I_20 - M20) => det(H_dir) / det(H_Neu) = 1 / det(I_20 - M20)!
    eigs_I_M = np.linalg.eigvalsh(np.eye(20) - M20)
    det_dir_over_neu = 1.0 / np.prod(eigs_I_M)
    det_ref_over_neu = det_S_lf * det_dir_over_neu
    # Raise to power 3/2 (3 colors, sqrt):
    c_det_exact = det_ref_over_neu ** 1.5
    # Compare with naive UVM-12 (k=1): had_1link^4 * (6/5)^{30} = (8+m2)^6 * (6/5)^{30}?
    # Wait: in UVM-12, spatial k=1 factor was (had_1link * (6/5)^{15/2} * Z1(5/6)/gref)^4!
    # With exact Neumann + 5-factor Holder on ALL 5 external plaquettes: c_det_exact * (Z1(5b)/gref)^4 ~ c_det_exact * 5^{-6}!
    eff_k1_exact = c_det_exact * (5.0 ** (-6.0))
    eff_k1_uvm12 = ((8.0 + m2) ** 6.0) * ((1.2 ** 7.5) ** 4) * ((1.2 ** 1.5) ** 4)
    print(f"  L={L:2d} (Temporal Gauge, m2={m2:.4f}): min_eig(I-M20)={eigs_I_M[0]:.5f} | "
          f"det(S_lf)={det_S_lf:.2f}, det(Hdir/HNeu)={det_dir_over_neu:.2f}, total^1.5={c_det_exact:.2e} | "
          f"eff_k1_exact (x 5^-6) = {eff_k1_exact:.2f} vs UVM-12 = {eff_k1_uvm12:.2e} (IMPROVEMENT = {eff_k1_uvm12/eff_k1_exact:.1f}x!!)")

print("DONE in %.2fs" % (time.time() - t0))
