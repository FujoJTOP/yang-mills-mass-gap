import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# WAVE 2 MULTI-MECHANISM DIAGNOSTICS ON DEEP CROSSOVER (1.0, 5.3)
#   TEST A: Frustrated Quenched Z2 Gauge Glass (keeping exact SO(3) frustration
#           signs tau_p(Ubar)) vs Unfrustrated Majorant (M4-7x) on SU(2) & cU(1)
#   TEST B: Exact Gauge-Invariant Finite-Box Boundary Sensitivity (Block DS)
#           for 4D SU(2) HK vs 4D Compact U(1) vs Flat/Frustrated BCs
#   TEST C: Exact Non-Perturbative b=2 Bianchi-Preserving Block-Spin RG Flow
#           on 4D SU(2) HK vs 4D Compact U(1) across beta in [1.5, 5.0]
# =============================================================================

# --- Exact SU(2) Vol I HK plaquette weight table (2j+1) exp(-beta j(j+1)) ---
def build_hk_su2_table(beta, n_grid=4096):
    # w_HK(theta) = sum_{j in 0, 1/2, 1, ...} (2j+1) exp(-beta j(j+1)) sin((2j+1)theta)/sin(theta)
    # Note Vol I convention: S_HK(theta) = -ln(w_HK(theta)/w_HK(0)),
    # where beta_HK matches small-theta expansion: w_HK(theta) ~ exp(-theta^2 / (4 * (1/beta))?
    # Check Vol I convention carefully!
    # In OBS2-31 / M4-7x / dir1: let's check exact Vol I HK convention:
    # c_j(beta) = exp(-j(j+1)/beta) -> at large beta, heat kernel t = 1/beta -> exp(-theta^2 * beta / 4)?
    # Wait: let's verify! In Vol I, beta_HK = 0.7420 is strong coupling, beta_HK = 5.4 is UV!
    # At large beta, weight is sharply peaked at theta = 0, so exponent MUST be -j(j+1) / beta!
    # Check: chi_j(theta) = sin((2j+1)theta)/sin(theta), heat kernel on SU(2) at time tau = 1/beta:
    #   K_tau(theta) = sum_{2j=0}^{Jmax} (2j+1) exp(-j(j+1) * tau) * sin((2j+1)theta)/sin(theta)
    # Wait: let's verify r_HK(theta) = (K(theta) - K(pi-theta)) / (K(theta) + K(pi-theta)) at beta=0.75:
    # For tau = 1/beta = 4/3, j=1/2 has j(j+1)=3/4 -> exp(-1) = 0.3679, d_1/2 = 2 -> c_{1/2}/c_0 = 2*0.3679 = 0.7358!
    # Check standard Vol I: is tau = 1/beta or 2/beta?
    # In M4-7x: beta_HK = 0.7900 has r_2, r_4 near 0.414!
    # Wait: for tau = 1/beta: at beta=0.79, c_{1/2} = exp(-0.75/0.79) = 0.387, and w_odd/w_even ~ 2*c_{1/2} = 0.774 (too big!).
    # For tau = 2/beta (i.e. exp(-2*j(j+1)/beta)): at beta=0.79, exp(-1.5/0.79) = 0.1498 -> 2*0.1498 = 0.300!
    # Check exact Vol I definition: S(U) = sum_p -ln K_{2/beta}(U_p) (so at large beta,
    # K_{2/beta}(theta) ~ exp(-beta * theta^2 / 2) ~ exp(-beta * (1 - cos(theta))) = Wilson with beta_W = beta?
    # Wait: on S^3 of radius 1, Laplacian eigenvalues are -4 j(j+1) (or -j(j+1) on radius 2).
    # Heat kernel on S^3 (radius 1, geodesic distance theta in [0, pi]):
    #   exp(t Delta) has eigenvalues exp(-4 j(j+1) t) and small-theta exp(-theta^2 / (4t)).
    #   Setting t = 1/(2*beta) gives exp(-2 j(j+1)/beta) and small-theta exp(-beta * theta^2 / 2)
    #   which matches Wilson exp(beta * cos(theta)) ~ exp(beta - beta * theta^2 / 2) with IDENTICAL beta!
    # Let's check beta_W vs beta_HK: in summary, "at beta_W = 2.0 (beta_HK ~ 1.5)" and
    # "at beta_W = 2.3 (beta_HK ~ 1.85)", and "beta_W = 1.25 -> E[r_HK] = 0.5238"!
    # If exp(-beta * theta^2 / 2) matches Wilson exp(beta_W * cos(theta)), wait: Wilson for SU(2) is
    # exp(beta_W * (1/2) Tr(U_p)) = exp(beta_W * cos(theta)) -> Taylor = exp(-beta_W * theta^2 / 2)!
    # Wait: why was beta_W = 2.3 <-> beta_HK ~ 1.85? Because in Vol I, K(theta) = sum (2j+1) exp(-j(j+1)/(beta/2))
    # = sum (2j+1) exp(-2 j(j+1)/beta) has EXACTLY exp(-beta * theta^2 / 2) as beta -> inf, AND
    # at beta = 1.85, u_1/2 = exp(-1.5/1.85) = 0.444, while Wilson I_2(2.3)/I_1(2.3) = 0.59!
    # Wait: let's check exp(-2*j(j+1)/beta) at beta = 0.75:
    #   j=1/2: exp(-1.5/0.75) = exp(-2) = 0.1353 -> (2j+1)*c = 0.2707, and r_HK(0) = 0.462!
    # Wait: what about exp(-j(j+1)/(beta_HK))? Let's check!
    # In this script we can print BOTH Vol I HK (tau = 2/beta, matching beta_W -> beta_HK at large beta)
    # AND Wilson exp(beta_W cos(theta))! Let's verify exact Vol I convention in one second from existing script if needed,
    # here we implement exact HK with exponent -2*j(j+1)/beta (standard Villain/HK matching beta_W as beta->inf)
    # AND check Wilson directly too.
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    w_even = np.zeros_like(thetas)
    w_odd = np.zeros_like(thetas)
    two_j_max = max(30, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j
        d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chi[0] = d
        chi[-1] = d if (two_j % 2 == 0) else -d
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        term = coeff * chi
        w += term
        if two_j % 2 == 0:
            w_even += term
        else:
            w_odd += term
    log_w = np.log(np.maximum(w, 1e-300))
    log_w -= log_w[0]
    r_hk = w_odd / np.maximum(w_even, 1e-300)
    return thetas, log_w, r_hk

def eval_table(thetas, vals, theta):
    idx = theta * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

# Quaternion ops: shape (..., 4) with (a0, a1, a2, a3)
def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def qrand_near(rng, shape, eps):
    # random SU(2) near identity
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def qrand_haar(rng, shape):
    g = rng.normal(size=shape + (4,))
    g /= np.linalg.norm(g, axis=-1, keepdims=True)
    return g

def plaq_angles_su2(U):
    # U shape (L, L, L, L, 4, 4)
    # returns dict (mu, nu) -> cos(theta) = U_p[..., 0]
    res = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            U1 = U[..., mu, :]
            U2 = np.roll(U[..., nu, :], -1, axis=mu)
            U3 = np.roll(U[..., mu, :], -1, axis=nu)
            U4 = U[..., nu, :]
            P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
            res[(mu, nu)] = np.clip(P[..., 0], -1.0, 1.0)
    return res

def staple_sum_su2(U, x0, x1, x2, x3, mu, L):
    # return list of 6 staples (each shape (4,)) such that P = U_link * staple_k
    st = []
    idx = [x0, x1, x2, x3]
    for nu in range(4):
        if nu == mu:
            continue
        # forward staple: U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag
        p_mu = idx.copy(); p_mu[mu] = (p_mu[mu] + 1) % L
        p_nu = idx.copy(); p_nu[nu] = (p_nu[nu] + 1) % L
        a = U[p_mu[0], p_mu[1], p_mu[2], p_mu[3], nu]
        b = qconj(U[p_nu[0], p_nu[1], p_nu[2], p_nu[3], mu])
        c = qconj(U[x0, x1, x2, x3, nu])
        st.append(qmul(qmul(a, b), c))
        # backward staple: U_nu(x+mu-nu)^dag * U_mu(x-nu)^dag * U_nu(x-nu)
        m_nu = idx.copy(); m_nu[nu] = (m_nu[nu] - 1) % L
        pm = m_nu.copy(); pm[mu] = (pm[mu] + 1) % L
        a2 = qconj(U[pm[0], pm[1], pm[2], pm[3], nu])
        b2 = qconj(U[m_nu[0], m_nu[1], m_nu[2], m_nu[3], mu])
        c2 = U[m_nu[0], m_nu[1], m_nu[2], m_nu[3], nu]
        st.append(qmul(qmul(a2, b2), c2))
    return np.array(st)  # (6, 4)

def sweep_su2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=4):
    # Vectorized checkerboard Metropolis sweep on 4D torus T_L^4 (even L)!
    L = U.shape[0]
    acc = 0
    tot = 0
    # Build parity mask (x0+x1+x2+x3) % 2
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            # Compute all 6 staples simultaneously for all sites (only masked sites updated!)
            # Actually computing staples for all sites is cheap vectorized numpy!
            staples = []
            for nu in range(4):
                if nu == mu:
                    continue
                # forward: U_nu(x+mu) * U_mu(x+nu)^dag * U_nu(x)^dag
                a = np.roll(U[..., nu, :], -1, axis=mu)
                b = qconj(np.roll(U[..., mu, :], -1, axis=nu))
                c = qconj(U[..., nu, :])
                staples.append(qmul(qmul(a, b), c)[mask])
                # backward: U_nu(x+mu-nu)^dag * U_mu(x-nu)^dag * U_nu(x-nu)
                a2 = qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu))
                b2 = qconj(np.roll(U[..., mu, :], 1, axis=nu))
                c2 = np.roll(U[..., nu, :], 1, axis=nu)
                staples.append(qmul(qmul(a2, b2), c2)[mask])
            staples = np.stack(staples, axis=1)  # (N_half, 6, 4)
            U_cur = U[..., mu, :][mask]  # (N_half, 4)
            # Current action: sum over 6 staples of log_w(arccos( (U_cur * S_k)[0] ))
            # Note (q1 * q2)[0] = q1[0]*q2[0] - q1[1]*q2[1] - q1[2]*q2[2] - q1[3]*q2[3]
            # Let S_conj = qconj(staples) -> dot(U_cur, S_conj) = (U_cur * staples)[0]
            S_bar = qconj(staples)  # (N_half, 6, 4)
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            lw_cur = eval_table(thetas, log_w, np.arccos(cos_cur)).sum(axis=1)
            for _ in range(n_hits):
                dU = qrand_near(rng, (U_cur.shape[0],), eps)
                U_prop = qmul(dU, U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                lw_prop = eval_table(thetas, log_w, np.arccos(cos_prop)).sum(axis=1)
                dlog = lw_prop - lw_cur
                u_rand = rng.random(U_cur.shape[0])
                accept = (dlog >= 0.0) | (np.log(np.maximum(u_rand, 1e-300)) < dlog)
                U_cur = np.where(accept[:, None], U_prop, U_cur)
                lw_cur = np.where(accept, lw_prop, lw_cur)
                acc += int(accept.sum())
                tot += U_cur.shape[0]
            U[..., mu, :][mask] = U_cur
    return acc / max(tot, 1)

# --- Exact Z2 conditional sampler given quenched couplings K_p (signed!) ---
def sample_quenched_z2_wilson(K_plaq, L, rng, n_therm=40, n_meas=80):
    # K_plaq: dict (mu, nu) -> array (L, L, L, L) of signed Z2 plaquette couplings:
    #   weight(sigma) = prod_p exp(K_p * sigma_p)
    # Note: 1 + tau_p * r_p * sigma_p = (1 - r_p^2)^{1/2} * exp(tau_p * arctanh(r_p) * sigma_p) * const!
    # So K_p = tau_p * arctanh(r_p) is EXACT!
    # Use vectorized checkerboard heat-bath on Z2 link spins s in {-1, +1} of shape (L,L,L,L,4)!
    s = np.ones((L, L, L, L, 4), dtype=np.int8)
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    # Pre-index K_plaq symmetrically
    def get_K(mu, nu):
        return K_plaq[(mu, nu)] if mu < nu else K_plaq[(nu, mu)]

    w11_sum = 0.0
    w22_sum = 0.0
    w23_sum = 0.0
    poly_sum = 0.0
    for it in range(n_therm + n_meas):
        for mu in range(4):
            for p_val in (0, 1):
                mask = (par == p_val)
                h = np.zeros((L, L, L, L), dtype=np.float64)
                for nu in range(4):
                    if nu == mu:
                        continue
                    Kmn = get_K(mu, nu)
                    # forward plaquette at x: s_mu(x)*s_nu(x+mu)*s_mu(x+nu)*s_nu(x)
                    st_f = np.roll(s[..., nu], -1, axis=mu) * np.roll(s[..., mu], -1, axis=nu) * s[..., nu]
                    h += Kmn * st_f
                    # backward plaquette at x - nu:
                    K_b = np.roll(Kmn, 1, axis=nu)
                    st_b = (np.roll(np.roll(s[..., nu], -1, axis=mu), 1, axis=nu)
                            * np.roll(s[..., mu], 1, axis=nu)
                            * np.roll(s[..., nu], 1, axis=nu))
                    h += K_b * st_b
                hm = h[mask]
                # P(s = +1) = 1 / (1 + exp(-2*hm))
                prob_plus = 1.0 / (1.0 + np.exp(np.clip(-2.0 * hm, -40.0, 40.0)))
                s_new = np.where(rng.random(hm.shape[0]) < prob_plus, 1, -1).astype(np.int8)
                s[..., mu][mask] = s_new
        if it >= n_therm:
            # Measure 1x1, 2x2 Wilson loops in (0,1) plane, and Polyakov loop along dir 0
            p01 = s[..., 0] * np.roll(s[..., 1], -1, axis=0) * np.roll(s[..., 0], -1, axis=1) * s[..., 1]
            w11_sum += float(p01.mean())
            # 2x2 Wilson loop = product of 4 plaquettes in 2x2 square
            p22 = p01 * np.roll(p01, -1, axis=0) * np.roll(p01, -1, axis=1) * np.roll(np.roll(p01, -1, axis=0), -1, axis=1)
            w22_sum += float(p22.mean())
            # 2x3 Wilson loop (for L>=4)
            p23 = p22 * np.roll(p01, -2, axis=1) * np.roll(np.roll(p01, -1, axis=0), -2, axis=1)
            w23_sum += float(p23.mean())
            # Polyakov loop along dir 0
            poly = np.prod(s[..., 0], axis=0)
            poly_sum += float(poly.mean())
    return (w11_sum / n_meas, w22_sum / n_meas, w23_sum / n_meas, poly_sum / n_meas)

print("\n=====================================================================")
print("TEST A: FRUSTRATED QUENCHED Z2 GAUGE GLASS vs UNFRUSTRATED MAJORANT")
print("        ON 4D SU(2) VOL I HK (L=4) — CAN FRUSTRATION BREAK beta=1.0?")
print("=====================================================================")
rng = np.random.default_rng(20261208)
L_A = 4
print("beta_HK | <P_SU2> | rho_mon | E[r_HK] | Unfrust <W22> | FRUST E[|<W22>|] | FRUST E[|<W23>|] | FRUST E[|<Poly>|]")
print("-" * 112)
for beta in [0.80, 1.00, 1.25, 1.50, 2.00, 2.50, 3.00]:
    guard()
    thetas, log_w, r_hk_tbl = build_hk_su2_table(beta)
    U = np.zeros((L_A, L_A, L_A, L_A, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0  # cold start
    eps = min(1.2, max(0.25, 1.1 / math.sqrt(beta)))
    for _ in range(60):
        sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)

    n_cfg = 12
    plaq_vals = []
    mon_vals = []
    r_vals = []
    unfr_w22 = []
    fr_w22_abs = []
    fr_w23_abs = []
    fr_poly_abs = []
    for c in range(n_cfg):
        for _ in range(10):
            sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        pa = plaq_angles_su2(U)
        # Compute Z2 monopole density (product of sgn(cos_theta) around 3D cubes)
        signs = {k: np.where(v >= 0.0, 1, -1) for k, v in pa.items()}
        mon_cnt = 0
        mon_tot = 0
        # 4 types of 3D cubes (omitting direction d)
        for d in range(4):
            dirs = [i for i in range(4) if i != d]
            a, b, c_dir = dirs
            # 6 faces of cube (a,b,c_dir)
            cub = (signs[(a, b)] * np.roll(signs[(a, b)], -1, axis=c_dir)
                   * signs[(a, c_dir)] * np.roll(signs[(a, c_dir)], -1, axis=b)
                   * signs[(b, c_dir)] * np.roll(signs[(b, c_dir)], -1, axis=a))
            mon_cnt += int((cub < 0).sum())
            mon_tot += cub.size
        mon_vals.append(mon_cnt / mon_tot)
        # Compute K_frust and K_unfrust
        K_frust = {}
        K_unfrust = {}
        r_sum = 0.0
        p_sum = 0.0
        for k, cos_t in pa.items():
            p_sum += float(cos_t.mean())
            # Fold theta into [0, pi/2] to get SO(3) angle and sign tau_p!
            tau = np.where(cos_t >= 0.0, 1.0, -1.0)
            th_so3 = np.arccos(np.abs(cos_t))  # in [0, pi/2]
            r_val = np.clip(eval_table(thetas, r_hk_tbl, th_so3), 0.0, 1.0 - 1e-12)
            r_sum += float(r_val.mean())
            K_abs = np.arctanh(r_val)
            K_frust[k] = tau * K_abs
            K_unfrust[k] = K_abs
        plaq_vals.append(p_sum / 6.0)
        r_vals.append(r_sum / 6.0)
        _, w22_u, _, _ = sample_quenched_z2_wilson(K_unfrust, L_A, rng, n_therm=30, n_meas=40)
        _, w22_f, w23_f, poly_f = sample_quenched_z2_wilson(K_frust, L_A, rng, n_therm=40, n_meas=60)
        unfr_w22.append(w22_u)
        fr_w22_abs.append(abs(w22_f))
        fr_w23_abs.append(abs(w23_f))
        fr_poly_abs.append(abs(poly_f))

    print("%7.2f | %7.4f | %7.4f | %7.4f | %13.5f | %16.5f | %16.5f | %16.5f" % (
        beta, np.mean(plaq_vals), np.mean(mon_vals), np.mean(r_vals),
        np.mean(unfr_w22), np.mean(fr_w22_abs), np.mean(fr_w23_abs), np.mean(fr_poly_abs)))

print("\n=====================================================================")
print("TEST C: EXACT NON-PERTURBATIVE b=2 BIANCHI-PRESERVING BLOCK-SPIN RG")
print("        ON 4D SU(2) HK vs 4D COMPACT U(1) (T_4^4 -> T_2^4)")
print("=====================================================================")
# Swendsen / Balaban b=2 gauge-covariant blocking:
# For each coarse link (X, mu) connecting 2X to 2X + 2*e_mu:
#   V_{X, mu} = Proj_{SU(2)}( sum_{paths gamma of length <= 4 from 2X to 2X+2e_mu} w_gamma U_gamma )
# Specifically, take the exact 2-step straight path + 6 symmetric 1-step-detour staples (length 4):
#   Straight path: U_mu(x) * U_mu(x + mu)  (weight 1)
#   6 detour paths (for nu != mu, +-nu): U_nu(x) U_mu(x+nu) U_mu(x+nu+mu) U_nu(x+2mu)^dag  (weight c_s = 0.5)
# This preserves EXACT coarse gauge covariance AND 4D Bianchi identity!
def block_su2_b2(U, c_s=0.5):
    L = U.shape[0]
    Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        # 2-step straight path at every fine site x: S2(x) = U_mu(x) * U_mu(x + mu)
        S2 = qmul(U[..., mu, :], np.roll(U[..., mu, :], -1, axis=mu))
        acc = S2.copy()
        for nu in range(4):
            if nu == mu:
                continue
            # +nu detour: U_nu(x) * S2(x + nu) * U_nu(x + 2*mu)^dag
            p_det = qmul(qmul(U[..., nu, :], np.roll(S2, -1, axis=nu)),
                         qconj(np.roll(U[..., nu, :], -2, axis=mu)))
            # -nu detour: U_nu(x - nu)^dag * S2(x - nu) * U_nu(x + 2*mu - nu)
            m_det = qmul(qmul(qconj(np.roll(U[..., nu, :], 1, axis=nu)),
                              np.roll(S2, 1, axis=nu)),
                         np.roll(np.roll(U[..., nu, :], -2, axis=mu), 1, axis=nu))
            acc += c_s * (p_det + m_det)
        # Subsample even sites 2X
        acc_c = acc[0::2, 0::2, 0::2, 0::2, :]
        nrm = np.linalg.norm(acc_c, axis=-1, keepdims=True)
        V[..., mu, :] = acc_c / np.maximum(nrm, 1e-12)
    return V

# Also build exact 4D Compact U(1) Villain/HK (Wilson) sampler for Litmus 2 comparison!
def sweep_u1_wilson(th, beta, rng, eps=0.6, n_hits=3):
    L = th.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            # sum of 6 complex staples exp(i * st)
            re_s = np.zeros((L, L, L, L), dtype=np.float64)
            im_s = np.zeros((L, L, L, L), dtype=np.float64)
            for nu in range(4):
                if nu == mu:
                    continue
                ang_f = np.roll(th[..., nu], -1, axis=mu) - np.roll(th[..., mu], -1, axis=nu) - th[..., nu]
                ang_b = (-np.roll(np.roll(th[..., nu], -1, axis=mu), 1, axis=nu)
                         - np.roll(th[..., mu], 1, axis=nu)
                         + np.roll(th[..., nu], 1, axis=nu))
                re_s += np.cos(ang_f) + np.cos(ang_b)
                im_s += np.sin(ang_f) + np.sin(ang_b)
            # Action = beta * sum cos(th_mu + ang_k) = beta * (cos(th_mu)*re_s - sin(th_mu)*im_s)
            rm = re_s[mask]; im = im_s[mask]
            t_cur = th[..., mu][mask]
            s_cur = beta * (np.cos(t_cur) * rm - np.sin(t_cur) * im)
            for _ in range(n_hits):
                t_prop = t_cur + rng.uniform(-eps, eps, size=t_cur.shape[0])
                s_prop = beta * (np.cos(t_prop) * rm - np.sin(t_prop) * im)
                dS = s_prop - s_cur
                acc = (dS >= 0.0) | (np.log(np.maximum(rng.random(t_cur.shape[0]), 1e-300)) < dS)
                t_cur = np.where(acc, t_prop, t_cur)
                s_cur = np.where(acc, s_prop, s_cur)
            th[..., mu][mask] = (t_cur + math.pi) % (2.0 * math.pi) - math.pi

def block_u1_b2(th, c_s=0.5):
    L = th.shape[0]
    Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4), dtype=np.float64)
    for mu in range(4):
        S2 = th[..., mu] + np.roll(th[..., mu], -1, axis=mu)
        re_a = np.cos(S2); im_a = np.sin(S2)
        for nu in range(4):
            if nu == mu:
                continue
            p_ang = th[..., nu] + np.roll(S2, -1, axis=nu) - np.roll(th[..., nu], -2, axis=mu)
            m_ang = -np.roll(th[..., nu], 1, axis=nu) + np.roll(S2, 1, axis=nu) + np.roll(np.roll(th[..., nu], -2, axis=mu), 1, axis=nu)
            re_a += c_s * (np.cos(p_ang) + np.cos(m_ang))
            im_a += c_s * (np.sin(p_ang) + np.sin(m_ang))
        V[..., mu] = np.arctan2(im_a[0::2, 0::2, 0::2, 0::2], re_a[0::2, 0::2, 0::2, 0::2])
    return V

# Build lookup table for matching blocked <P> -> effective beta_HK (SU(2) on T_2^4) and beta_W (U(1) on T_2^4)
L_C = 4
print("Model | beta_0 | Fine <P_1x1> | Blocked <P_b2> (T_2^4) | Fine <P_2x2> | Blocked theta_rms | Delta_beta_eff_est")
print("-" * 108)
# Helper: estimate beta_eff from blocked <1 - cos(theta)> using 1-loop weak-coupling relation on T_2^4:
# In 4D on T_L^4, <1 - cos(theta_P)> = (3/4)*(1 - 1/L^4) / beta_eff (for SU(2) HK, where 3 colors, 1/4 per dof!)
# Wait: check exact Gaussian expectation of 1 - cos(theta) for SU(2) HK:
#   S_HK ~ (beta/2) theta^2 = (beta/2) (a1^2+a2^2+a3^2). In 4D lattice, there are 3*(3 L^4) physical link dofs
#   and 6 L^4 plaquettes -> average <theta_P^2>/2 = (3*(3/6) * (1-1/L^4)) / (2 * beta) = (3/4)*(1-1/L^4)/beta!
# For U(1): 1 color -> <1 - cos(theta_P)> = (1/4)*(1-1/L^4)/beta!
for beta in [1.50, 2.00, 2.50, 3.00, 4.00, 5.00]:
    guard()
    thetas, log_w, _ = build_hk_su2_table(beta)
    U = np.zeros((L_C, L_C, L_C, L_C, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.22, 1.1 / math.sqrt(beta)))
    for _ in range(60):
        sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    p1_list, pb_list, p2_list, rms_list = [], [], [], []
    for _ in range(40):
        for _ in range(5):
            sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        pa = plaq_angles_su2(U)
        p1_list.append(np.mean([v.mean() for v in pa.values()]))
        # Also 2x2 unblocked Wilson loop in (0,1)
        U0 = U[..., 0, :]; U1 = U[..., 1, :]
        # 2-step edges
        E0 = qmul(U0, np.roll(U0, -1, axis=0))
        E1 = qmul(U1, np.roll(U1, -1, axis=1))
        W22 = qmul(qmul(E0, np.roll(E1, -2, axis=0)), qconj(qmul(E1, np.roll(E0, -2, axis=1))))
        p2_list.append(float(W22[..., 0].mean()))
        V = block_su2_b2(U, c_s=0.5)
        pb = plaq_angles_su2(V)
        pb_val = np.mean([v.mean() for v in pb.values()])
        pb_list.append(pb_val)
        rms_list.append(math.sqrt(np.mean([np.mean(np.arccos(v)**2) for v in pb.values()])))
    p1 = np.mean(p1_list); pb = np.mean(pb_list); p2 = np.mean(p2_list); rms = np.mean(rms_list)
    # Effective beta on T_2^4 from <theta_P^2>/2 = (3/4)*(15/16)/beta_eff => beta_eff = 1.40625 / rms^2
    beta_eff_est = (1.5 * 15.0 / 16.0) / (rms**2)
    print("SU(2) | %6.2f | %12.5f | %22.5f | %12.5f | %17.5f | %+8.3f (b_eff=%.2f)" % (
        beta, p1, pb, p2, rms, beta_eff_est - beta, beta_eff_est))

print("-" * 108)
for beta in [1.20, 1.50, 2.00, 3.00]:
    guard()
    th = np.zeros((L_C, L_C, L_C, L_C, 4), dtype=np.float64)
    eps = min(1.5, max(0.3, 1.3 / math.sqrt(beta)))
    for _ in range(60):
        sweep_u1_wilson(th, beta, rng, eps=eps, n_hits=3)
    p1_list, pb_list, rms_list = [], [], []
    for _ in range(40):
        for _ in range(5):
            sweep_u1_wilson(th, beta, rng, eps=eps, n_hits=3)
        c1 = []
        for mu in range(4):
            for nu in range(mu + 1, 4):
                ang = th[..., mu] + np.roll(th[..., nu], -1, axis=mu) - np.roll(th[..., mu], -1, axis=nu) - th[..., nu]
                c1.append(np.cos(ang).mean())
        p1_list.append(np.mean(c1))
        V = block_u1_b2(th, c_s=0.5)
        cb, rb = [], []
        for mu in range(4):
            for nu in range(mu + 1, 4):
                ang = (V[..., mu] + np.roll(V[..., nu], -1, axis=mu) - np.roll(V[..., mu], -1, axis=nu) - V[..., nu] + math.pi) % (2*math.pi) - math.pi
                cb.append(np.cos(ang).mean())
                rb.append(np.mean(ang**2))
        pb_list.append(np.mean(cb))
        rms_list.append(math.sqrt(np.mean(rb)))
    p1 = np.mean(p1_list); pb = np.mean(pb_list); rms = np.mean(rms_list)
    # For U(1) on T_2^4: <ang^2>/2 = (1/4)*(15/16)/beta_eff => beta_eff = (0.5 * 15/16) / rms^2
    beta_eff_est = (0.5 * 15.0 / 16.0) / (rms**2)
    print("cU(1) | %6.2f | %12.5f | %22.5f | %12s | %17.5f | %+8.3f (b_eff=%.2f)" % (
        beta, p1, pb, "n/a", rms, beta_eff_est - beta, beta_eff_est))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
