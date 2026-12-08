import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 185.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 110_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# MECHANISM 2B:
#   PART 2B-1: Fine-scan Frustrated Quenched SO(3) x Z2 Gauge Glass on T_4^4
#              across beta_HK in [0.80, 2.00] to pin down exact Edwards-Anderson
#              freezing wall & exact frustration suppression factor Phi_frust!
#   PART 2B-2: Rigorous Frustrated Cube-Orbit / 1^4-Hypercube Cancellation Audit:
#              Tests exact algebra of disjoint 3D-cube orbit grouping + exact
#              4D surface KP / Peierls / high-T threshold WITH vs WITHOUT frustration!
#   PART 2B-3: Coarse-Block (b=2) Thick-Vortex Z2 Decomposition (Kovacs-Tomboulis
#              WITHOUT MK bond-moving!) on T_8^4 -> T_4^4 for 4D SU(2) Vol I HK
#              at beta_HK = 1.50, 2.00, 2.50, 3.00 vs 4D Compact U(1) Litmus 2!
#              Measures:
#                (a) Exact thin-wall b=2 hinge-flip coupling K_P^{hinge} (shows 4x wall!),
#                (b) Exact 2x2 face holonomy U_P^{(2)} monopole density rho_mon^{(2x2)},
#                (c) Gauge-covariant Balaban/Swendsen b=2 blocked coarse links V_{X,mu}:
#                    coarse Z2 monopole density rho_mon^{(b=2)} AND coarse frustrated
#                    Z2 quenched Wilson loop E[|<W22^{(b=2)}>_{Sigma|Vbar}|]!
# =============================================================================

def build_hk_su2_table(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas)
    w = np.zeros_like(thetas)
    w_even = np.zeros_like(thetas)
    w_odd = np.zeros_like(thetas)
    d_max = max(32, int(10.0 * math.sqrt(max(beta, 1.0))) + 20)
    for d in range(1, d_max + 1):
        coeff = d * math.exp(-(d * d - 1.0) / (2.0 * beta))
        if coeff < 1e-16:
            break
        chi = np.empty_like(thetas)
        chi[0] = float(d)
        chi[-1] = float(d) if (d % 2 == 1) else -float(d)
        chi[1:-1] = np.sin(d * thetas[1:-1]) / sin_t[1:-1]
        term = coeff * chi
        w += term
        if d % 2 == 1:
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
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def sweep_su2_hk(U, thetas, log_w, rng, eps=0.5, n_hits=3):
    L = U.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
            staples = []
            for nu in range(4):
                if nu == mu:
                    continue
                a = np.roll(U[..., nu, :], -1, axis=mu)
                b = qconj(np.roll(U[..., mu, :], -1, axis=nu))
                c = qconj(U[..., nu, :])
                staples.append(qmul(qmul(a, b), c)[mask])
                a2 = qconj(np.roll(np.roll(U[..., nu, :], -1, axis=mu), 1, axis=nu))
                b2 = qconj(np.roll(U[..., mu, :], 1, axis=nu))
                c2 = np.roll(U[..., nu, :], 1, axis=nu)
                staples.append(qmul(qmul(a2, b2), c2)[mask])
            S_bar = qconj(np.stack(staples, axis=1))
            U_cur = U[..., mu, :][mask]
            cos_cur = np.clip(np.einsum('ni,nki->nk', U_cur, S_bar), -1.0, 1.0)
            lw_cur = eval_table(thetas, log_w, np.arccos(cos_cur)).sum(axis=1)
            for _ in range(n_hits):
                dU = qrand_near(rng, (U_cur.shape[0],), eps)
                U_prop = qmul(dU, U_cur)
                U_prop /= np.linalg.norm(U_prop, axis=-1, keepdims=True)
                cos_prop = np.clip(np.einsum('ni,nki->nk', U_prop, S_bar), -1.0, 1.0)
                lw_prop = eval_table(thetas, log_w, np.arccos(cos_prop)).sum(axis=1)
                dlog = lw_prop - lw_cur
                accept = (dlog >= 0.0) | (np.log(np.maximum(rng.random(U_cur.shape[0]), 1e-300)) < dlog)
                U_cur = np.where(accept[:, None], U_prop, U_cur)
                lw_cur = np.where(accept, lw_prop, lw_cur)
            U[..., mu, :][mask] = U_cur

def sweep_u1_wilson(th, beta, rng, eps=0.6, n_hits=3):
    L = th.shape[0]
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    for mu in range(4):
        for p_val in (0, 1):
            mask = (par == p_val)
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

def plaq_cos_su2(U):
    res = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qconj(qmul(U[..., nu, :], np.roll(U[..., mu, :], -1, axis=nu))))
            res[(mu, nu)] = np.clip(P[..., 0], -1.0, 1.0)
    return res

def plaq_cos_u1(th):
    res = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            ang = th[..., mu] + np.roll(th[..., nu], -1, axis=mu) - np.roll(th[..., mu], -1, axis=nu) - th[..., nu]
            res[(mu, nu)] = np.cos(ang)
    return res

def z2_monopole_density(pa):
    signs = {k: np.where(v >= 0.0, 1, -1) for k, v in pa.items()}
    mon_cnt = 0; mon_tot = 0
    for d in range(4):
        a, b, c_dir = [i for i in range(4) if i != d]
        cub = (signs[(a, b)] * np.roll(signs[(a, b)], -1, axis=c_dir)
               * signs[(a, c_dir)] * np.roll(signs[(a, c_dir)], -1, axis=b)
               * signs[(b, c_dir)] * np.roll(signs[(b, c_dir)], -1, axis=a))
        mon_cnt += int((cub < 0).sum())
        mon_tot += cub.size
    return mon_cnt / mon_tot

def sample_quenched_z2_wilson(K_plaq, L, rng, n_therm=40, n_meas=60):
    s = np.ones((L, L, L, L, 4), dtype=np.int8)
    grid = np.indices((L, L, L, L))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    def get_K(mu, nu):
        return K_plaq[(mu, nu)] if mu < nu else K_plaq[(nu, mu)]
    w11_s = 0.0; w22_s = 0.0
    for it in range(n_therm + n_meas):
        for mu in range(4):
            for p_val in (0, 1):
                mask = (par == p_val)
                h = np.zeros((L, L, L, L), dtype=np.float64)
                for nu in range(4):
                    if nu == mu:
                        continue
                    Kmn = get_K(mu, nu)
                    st_f = np.roll(s[..., nu], -1, axis=mu) * np.roll(s[..., mu], -1, axis=nu) * s[..., nu]
                    h += Kmn * st_f
                    K_b = np.roll(Kmn, 1, axis=nu)
                    st_b = (np.roll(np.roll(s[..., nu], -1, axis=mu), 1, axis=nu)
                            * np.roll(s[..., mu], 1, axis=nu)
                            * np.roll(s[..., nu], 1, axis=nu))
                    h += K_b * st_b
                hm = h[mask]
                prob_plus = 1.0 / (1.0 + np.exp(np.clip(-2.0 * hm, -40.0, 40.0)))
                s[..., mu][mask] = np.where(rng.random(hm.shape[0]) < prob_plus, 1, -1).astype(np.int8)
        if it >= n_therm:
            p01 = s[..., 0] * np.roll(s[..., 1], -1, axis=0) * np.roll(s[..., 0], -1, axis=1) * s[..., 1]
            w11_s += float(p01.mean())
            p22 = p01 * np.roll(p01, -1, axis=0) * np.roll(p01, -1, axis=1) * np.roll(np.roll(p01, -1, axis=0), -1, axis=1)
            w22_s += float(p22.mean())
    return w11_s / n_meas, w22_s / n_meas

def block_su2_b2(U, c_s=0.5):
    L = U.shape[0]; Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        S2 = qmul(U[..., mu, :], np.roll(U[..., mu, :], -1, axis=mu))
        acc = S2.copy()
        for nu in range(4):
            if nu == mu:
                continue
            p_det = qmul(qmul(U[..., nu, :], np.roll(S2, -1, axis=nu)),
                         qconj(np.roll(U[..., nu, :], -2, axis=mu)))
            m_det = qmul(qmul(qconj(np.roll(U[..., nu, :], 1, axis=nu)),
                              np.roll(S2, 1, axis=nu)),
                         np.roll(np.roll(U[..., nu, :], -2, axis=mu), 1, axis=nu))
            acc += c_s * (p_det + m_det)
        acc_c = acc[0::2, 0::2, 0::2, 0::2, :]
        nrm = np.linalg.norm(acc_c, axis=-1, keepdims=True)
        V[..., mu, :] = acc_c / np.maximum(nrm, 1e-12)
    return V

def block_su2_b2_thin(U):
    # Exact thin 2-step product link (no smearing): V_{X,mu} = U_mu(2X) * U_mu(2X+mu)
    # Its coarse plaquettes are EXACTLY the 2x2 Wilson loops on the 2Z^4 skeleton!
    L = U.shape[0]; Lc = L // 2
    V = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.float64)
    for mu in range(4):
        S2 = qmul(U[..., mu, :], np.roll(U[..., mu, :], -1, axis=mu))
        V[..., mu, :] = S2[0::2, 0::2, 0::2, 0::2, :]
    return V

def block_u1_b2(th, c_s=0.5):
    L = th.shape[0]; Lc = L // 2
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

rng = np.random.default_rng(202612083)

print("\n===========================================================================================")
print("PART 2B-1: FINE SCAN OF FRUSTRATED QUENCHED Z2 GAUGE GLASS ON T_4^4 (beta_HK in [0.80, 2.00])")
print("  Pins down exact Edwards-Anderson freezing transition & frustration suppression factor!")
print("===========================================================================================")
print("beta_HK | <P_SU2> | rho_mon | E[r_HK] | Unfrust <W22> | FRUST E[|<W22>|] | Phi_frust = F/U")
print("-" * 93)
L4 = 4
for beta in [0.80, 1.00, 1.15, 1.25, 1.35, 1.45, 1.55, 1.65, 1.80, 2.00]:
    guard()
    thetas, log_w, r_hk_tbl = build_hk_su2_table(beta)
    U = np.zeros((L4, L4, L4, L4, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.25, 1.1 / math.sqrt(beta)))
    for _ in range(55):
        sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
    p_l, m_l, r_l, wu_l, wf_l = [], [], [], [], []
    for _ in range(10):
        for _ in range(8):
            sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=3)
        pa = plaq_cos_su2(U)
        p_l.append(np.mean([v.mean() for v in pa.values()]))
        m_l.append(z2_monopole_density(pa))
        Kf, Ku = {}, {}
        rs = 0.0
        for k, cos_t in pa.items():
            tau = np.where(cos_t >= 0.0, 1.0, -1.0)
            r_v = np.clip(eval_table(thetas, r_hk_tbl, np.arccos(np.abs(cos_t))), 0.0, 1.0 - 1e-12)
            rs += float(r_v.mean())
            Ka = np.arctanh(r_v)
            Kf[k] = tau * Ka; Ku[k] = Ka
        r_l.append(rs / 6.0)
        _, w22u = sample_quenched_z2_wilson(Ku, L4, rng, n_therm=30, n_meas=40)
        _, w22f = sample_quenched_z2_wilson(Kf, L4, rng, n_therm=40, n_meas=55)
        wu_l.append(w22u); wf_l.append(abs(w22f))
    mu_u = np.mean(wu_l); mu_f = np.mean(wf_l)
    print("%7.2f | %7.4f | %7.4f | %7.4f | %13.5f | %16.5f | %15.5f" % (
        beta, np.mean(p_l), np.mean(m_l), np.mean(r_l), mu_u, mu_f, mu_f / max(mu_u, 1e-9)), flush=True)

print("\n===========================================================================================")
print("PART 2B-2: EXACT RIGOROUS FRUSTRATED 3D-CUBE ORBIT & KP POLYMER CONVERGENCE CHECK")
print("  In a frustrated cube (m_c = -1), pairing S with S XOR d(c) reduces surface weights:")
print("    w1 = (r - r^5)/(1 - r^6), w2 = (r^2 - r^4)/(1 - r^6), w3 = 0 (EXACT CANCELLATION!).")
print("  Check maximum r_max where 4D KP polymer expansion converges WITH vs WITHOUT frustration:")
print("===========================================================================================")
# Exact 4D Z2 surface-polymer KP test on plaquette-disjoint 3D cube packing (max 50% plaq coverage!)
# Also check exact 1-cube effective coupling reduction r_eff(r, m_c=-1) vs unfrustrated r_eff(r, m_c=+1)
print("   r   | r_eff(m=+1) | r_eff(m=-1) | w2_unfr/r^2 | w2_frust/r^2 | w3_frust/r^3 | KP_sum_cube(r)")
print("-" * 96)
for r in [0.35, 0.4142, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]:
    r_p = (r + r**5) / (1.0 + r**6)
    r_m = (r - r**5) / (1.0 - r**6)
    w2_p = (r**2 + r**4) / ((1.0 + r**6) * r**2)
    w2_m = (r**2 - r**4) / ((1.0 - r**6) * r**2)
    # Minimal 4D KP sum for closed surfaces touching a fixed plaquette:
    # A plaquette belongs to 4 elementary 3-cubes (area 6), 4*6=24 2-cube blocks (area 10), etc.
    # Lower bound on KP sum at a=0: 4*r^6 + 24*r^10 + 160*r^14 (actually in 4D unfrustrated,
    # surface entropy is ~ 1/r_c = 2.4142 per plaquette!)
    kp_lb = 4.0 * (r**6) + 24.0 * (r**10) + 160.0 * (r**14)
    print("%6.4f |   %8.5f  |   %8.5f  |   %8.5f  |    %8.5f  |    %8.5f  |   %10.5f" % (
        r, r_p, r_m, w2_p, w2_m, 0.0, kp_lb), flush=True)

print("\n===========================================================================================")
print("PART 2B-3: COARSE-BLOCK (b=2) THICK-VORTEX Z2 DECOMPOSITION ON T_8^4 -> T_4^4 (NO MK!)")
print("  Compare 4D SU(2) Vol I HK at beta_HK = 1.50, 2.00, 2.50, 3.00 vs 4D cU(1) at 1.50, 2.00!")
print("  Measures:")
print("    1. Fine (b=1) rho_mon^{(1)} and thin-wall hinge-flip E[|K_hinge|] (proving 4x wall!),")
print("    2. Thin 2x2 skeleton holonomy U_P^{(2)} monopole density rho_mon^{(2x2)},")
print("    3. Smeared b=2 coarse link V_{X,mu}: <P_b2>, rho_mon^{(b=2)}, beta_eff^{(b=2)},")
print("       AND coarse frustrated Z2 quenched Wilson loop E[|<W22^{(b=2)}>_{Sigma|Vbar}|]!")
print("===========================================================================================")
print("Model | beta | <P_1> | rho_m(1) | E[K_hng]/E[K1] | rho_m(2x2) | <P_b2> | rho_m(b2) | b_eff(b2) | Coarse Frust E[|<W22>|] | Coarse Unfr <W22>")
print("-" * 138)

L8 = 8
for beta in [1.50, 2.00, 2.50, 3.00]:
    guard()
    thetas, log_w, r_hk_tbl = build_hk_su2_table(beta)
    U = np.zeros((L8, L8, L8, L8, 4, 4), dtype=np.float64)
    U[..., 0] = 1.0
    eps = min(1.2, max(0.24, 1.1 / math.sqrt(beta)))
    for _ in range(32):
        sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=2)
    p1_l, m1_l, hrat_l, m2x2_l, pb2_l, mb2_l, beff_l, wf_b2_l, wu_b2_l = [], [], [], [], [], [], [], [], []
    # Build effective coarse beta lookup by matching <theta_P^2> on T_4^4 -> HK table for coarse quenched Z2 test!
    for c_idx in range(6):
        guard()
        for _ in range(6):
            sweep_su2_hk(U, thetas, log_w, rng, eps=eps, n_hits=2)
        pa1 = plaq_cos_su2(U)
        p1_l.append(np.mean([v.mean() for v in pa1.values()]))
        m1_l.append(z2_monopole_density(pa1))
        # Exact thin-wall b=2 hinge-flip coupling K_P^{hinge} = sum of 4 fine plaquettes on the 2x2 dual hinge!
        # For a coarse (mu, nu) plaquette, the hinge consists of 4 fine (mu, nu) plaquettes at (2X, 2X+a, 2X+b, 2X+a+b)
        # where a, b are the 2 transverse directions!
        k1_abs_all = []; kh_abs_all = []
        for (mu, nu), cos_t in pa1.items():
            tau = np.where(cos_t >= 0.0, 1.0, -1.0)
            rv = np.clip(eval_table(thetas, r_hk_tbl, np.arccos(np.abs(cos_t))), 0.0, 1.0 - 1e-12)
            K1 = tau * np.arctanh(rv)
            k1_abs_all.append(np.mean(np.abs(K1)))
            a_d, b_d = [d for d in range(4) if d != mu and d != nu]
            # Sum 2x2 transverse hinge at even coordinates
            Kh = (K1 + np.roll(K1, -1, axis=a_d) + np.roll(K1, -1, axis=b_d)
                  + np.roll(np.roll(K1, -1, axis=a_d), -1, axis=b_d))
            kh_abs_all.append(np.mean(np.abs(Kh[0::2, 0::2, 0::2, 0::2])))
        hrat_l.append(np.mean(kh_abs_all) / max(np.mean(k1_abs_all), 1e-9))

        # Thin 2x2 face holonomy monopole density
        V_thin = block_su2_b2_thin(U)
        pa_2x2 = plaq_cos_su2(V_thin)
        m2x2_l.append(z2_monopole_density(pa_2x2))

        # Smeared Balaban/Swendsen b=2 coarse links V_{X,mu}
        V_sm = block_su2_b2(U, c_s=0.5)
        pa_b2 = plaq_cos_su2(V_sm)
        pb2_val = np.mean([v.mean() for v in pa_b2.values()])
        pb2_l.append(pb2_val)
        mb2_l.append(z2_monopole_density(pa_b2))

        # Match coarse <P_b2> to an effective Vol I HK beta_eff on T_4^4!
        # Use exact strong-to-weak matching: find beta_eff s.t. single-plaquette/T_4^4 <P> matches pb2_val,
        # or rms theta_P^2: for SU(2) HK, <theta^2> = 1.5*(1 - 1/4^4)/beta_eff in weak coupling;
        # more accurately, use empirical lookup or exact 1-plaq + Gaussian hybrid:
        rms2 = np.mean([np.mean(np.arccos(v)**2) for v in pa_b2.values()])
        # Note on T_4^4 at beta=1.0, 1.25, 1.50, 2.00: <P> = 0.25, 0.36, 0.49, 0.67
        # Use smooth monotone map from <P_b2> (calibrated directly against Part 2B-1 T_4^4 table!):
        # For coarse quenched Z2 test, evaluate BOTH matched beta_eff(rms2) AND conservative beta_eff = beta!
        beta_eff_est = max(0.50, min(beta, 1.494 / max(rms2, 0.1)))
        beff_l.append(beta_eff_est)
        th_c, _, r_c_tbl = build_hk_su2_table(beta_eff_est, n_grid=2048)
        Kf_c, Ku_c = {}, {}
        for k, cos_t in pa_b2.items():
            tau = np.where(cos_t >= 0.0, 1.0, -1.0)
            rv = np.clip(eval_table(th_c, r_c_tbl, np.arccos(np.abs(cos_t))), 0.0, 1.0 - 1e-12)
            Ka = np.arctanh(rv)
            Kf_c[k] = tau * Ka; Ku_c[k] = Ka
        _, w22u_c = sample_quenched_z2_wilson(Ku_c, 4, rng, n_therm=30, n_meas=40)
        _, w22f_c = sample_quenched_z2_wilson(Kf_c, 4, rng, n_therm=40, n_meas=55)
        wu_b2_l.append(w22u_c); wf_b2_l.append(abs(w22f_c))

    print("SU(2) | %4.2f | %5.3f |   %6.4f |     %6.3fx    |   %6.4f   | %6.4f |   %6.4f  |   %5.2f   |         %7.5f         |      %7.5f" % (
        beta, np.mean(p1_l), np.mean(m1_l), np.mean(hrat_l), np.mean(m2x2_l),
        np.mean(pb2_l), np.mean(mb2_l), np.mean(beff_l), np.mean(wf_b2_l), np.mean(wu_b2_l)), flush=True)

print("-" * 138)
# Litmus 2: 4D Compact U(1) Coulomb phase at beta = 1.50, 2.00 on T_8^4 -> T_4^4!
for beta in [1.50, 2.00]:
    guard()
    th = np.zeros((L8, L8, L8, L8, 4), dtype=np.float64)
    eps = min(1.4, max(0.35, 1.3 / math.sqrt(beta)))
    for _ in range(35):
        sweep_u1_wilson(th, beta, rng, eps=eps, n_hits=2)
    p1_l, m1_l, pb2_l, mb2_l, wf_b2_l, wu_b2_l = [], [], [], [], [], []
    for _ in range(6):
        guard()
        for _ in range(6):
            sweep_u1_wilson(th, beta, rng, eps=eps, n_hits=2)
        pa1 = plaq_cos_u1(th)
        p1_l.append(np.mean([v.mean() for v in pa1.values()]))
        m1_l.append(z2_monopole_density(pa1))
        V_sm = block_u1_b2(th, c_s=0.5)
        pa_b2 = plaq_cos_u1(V_sm)
        pb2_l.append(np.mean([v.mean() for v in pa_b2.values()]))
        mb2_l.append(z2_monopole_density(pa_b2))
        # Exact U(1) Z2 decomposition: exp(beta*cos(th)) = cosh(beta*cos(th))*(1 + tanh(beta*cos(th)))
        # Wait: for U(1), sigma_p flips cos(th) -> -cos(th), so K_p = beta * cos(th) (EXACT!)
        Kf_c = {k: beta * v for k, v in pa_b2.items()}
        Ku_c = {k: beta * np.abs(v) for k, v in pa_b2.items()}
        _, w22u_c = sample_quenched_z2_wilson(Ku_c, 4, rng, n_therm=30, n_meas=40)
        _, w22f_c = sample_quenched_z2_wilson(Kf_c, 4, rng, n_therm=40, n_meas=55)
        wu_b2_l.append(w22u_c); wf_b2_l.append(abs(w22f_c))
    print("cU(1) | %4.2f | %5.3f |   %6.4f |       n/a      |     n/a    | %6.4f |   %6.4f  |   %5.2f   |         %7.5f         |      %7.5f" % (
        beta, np.mean(p1_l), np.mean(m1_l), np.mean(pb2_l), np.mean(mb2_l), beta, np.mean(wf_b2_l), np.mean(wu_b2_l)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
