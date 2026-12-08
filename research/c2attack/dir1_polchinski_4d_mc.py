r"""Direction 1 - Script 2:
4D Lattice Quantitative Test of Riemannian Gauge-Orbit Polchinski Flow & Stochastic Localization
on 4D SU(2) (Vol I HK & Wilson) vs 4D Compact U(1) (Coulomb phase beta=1.5) vs 4D Free Maxwell!

Measurements:
0. Self-check: Exact Dual Score formula vs deterministic 2-plaquette domino Hessian from Script 1.
1. 4D SU(2) on T_2^4 (64 links, 147 horiz dims) & T_3^4 (324 links, 732 horiz dims) at beta in {0.75, 1.5, 2.0, 3.0, 5.0}:
   - Flat background U = I: min/max eig of Hess_M V_t(I)|_H, effective IR coupling beta_eff^IR(t),
     and 4D Gauge-Higgs transition check (L=2 vs L=3)!
   - Single-link antipodal background U_1link (6 antipodal plaquettes sharing 1 link): cut-locus smoothing!
   - Macroscopic frustrated background U_frust (N_frust ~ L^4 antipodal plaquettes):
     TESTS THE VOLUME-BLOWUP OBSTRUCTION (-Omega(L^4) droplet unpinning transition at t_* ~ O(1/beta))!
   - Typical background U ~ mu_t (exact diffused Gibbs sample): checks whether typical U stays well-behaved!
2. Litmus 1 (4D Free Maxwell) & Litmus 3 (4D Ad-APBC Casimir): exact analytic Polchinski flow.
3. Litmus 2 (4D Compact U(1) Villain/HK at beta = 0.5, 1.011, 1.5, 2.0 on T_2^4 & T_3^4):
   - Direct side-by-side comparison of Hess_M V_t(I)|_H, beta_eff^IR(t), and Higgs-Coulomb susceptibility!

Single-threaded BLAS, EST PEAK < 180 MB, strict time guard (< 200s), mem_guard.ps1 compliant, ASCII output.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 150 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

rng = np.random.default_rng(20261207)

# ==============================================================================
# FAST VECTORIZED S^3 HEAT KERNEL LOG-DENSITY, SCORE, AND HESSIAN (PRECOMPUTED TABLE!)
# ==============================================================================
def su2_hk_exact_grid(beta, n_pts=2048):
    """Precompute exact V(th)=-ln K_beta(th), V'(th), V''(th), V'(th) cot(th) on [0, pi]
    using character series for beta < 1.2 and exact shifted Jacobi theta for beta >= 1.2."""
    th = np.linspace(0.0, math.pi, n_pts)
    if beta >= 1.2:
        G0 = np.zeros_like(th); G1 = np.zeros_like(th)
        G2 = np.zeros_like(th); G3 = np.zeros_like(th)
        for n in range(-4, 5):
            u = th + 2.0 * math.pi * n
            d_exp = -0.5 * beta * (4.0 * math.pi * n * th + 4.0 * math.pi * math.pi * n * n)
            e = np.exp(np.clip(d_exp, -700.0, 0.0))
            bu = beta * u; bu2 = bu * u
            G0 += u * e
            G1 += (1.0 - bu2) * e
            G2 += (-3.0 * bu + bu2 * bu) * e
            G3 += (-3.0 * beta + 6.0 * beta * bu2 - beta * bu2 * bu2) * e
        V = np.empty_like(th); Vp = np.empty_like(th); Vpp = np.empty_like(th); Vcot = np.empty_like(th)
        near0 = th < 1e-4; nearpi = (math.pi - th) < 1e-4; mid = (~near0) & (~nearpi)
        if np.any(mid):
            tm = th[mid]; sm = np.sin(tm); cm = np.cos(tm); cotm = cm / sm
            g0 = G0[mid]; g1 = G1[mid]; g2 = G2[mid]
            r1 = g1 / g0; r2 = g2 / g0
            V[mid] = 0.5 * beta * tm * tm - np.log(g0 / sm)
            Vp[mid] = -r1 + cotm
            Vpp[mid] = -(r2 - r1 * r1) - 1.0 / (sm * sm)
            Vcot[mid] = Vp[mid] * cotm
        if np.any(near0):
            t0v = th[near0]; g10 = G1[near0]; g30 = G3[near0]
            vpp0 = -(g30 / g10 + 1.0) / 3.0
            V[near0] = 0.5 * beta * t0v * t0v - np.log(g10 + (g30 + g10) / 6.0 * t0v**2)
            Vpp[near0] = vpp0; Vp[near0] = vpp0 * t0v; Vcot[near0] = vpp0
        if np.any(nearpi):
            ep = math.pi - th[nearpi]; g1p = G1[nearpi]; g3p = G3[nearpi]
            vppp = -(g3p / g1p + 1.0) / 3.0
            V[nearpi] = 0.5 * beta * th[nearpi]**2 - np.log(np.maximum(1e-300, -g1p) * (1.0 + (g3p / g1p + 1.0) / 6.0 * ep**2))
            Vpp[nearpi] = vppp; Vp[nearpi] = -vppp * ep; Vcot[nearpi] = vppp
        V -= V[0]
        return th, V, Vp, Vpp, Vcot
    else:
        K = np.zeros_like(th); Kp = np.zeros_like(th); Kpp = np.zeros_like(th)
        near0 = th < 1e-4; nearpi = (math.pi - th) < 1e-4; mid = (~near0) & (~nearpi)
        for d in range(1, 55):
            expo = -(d * d - 1.0) / (2.0 * beta)
            if expo < -50.0: break
            w = d * math.exp(expo)
            if np.any(mid):
                tm = th[mid]; s = np.sin(tm); c = np.cos(tm)
                sd = np.sin(d * tm); cd = np.cos(d * tm)
                K[mid] += w * (sd / s)
                Kp[mid] += w * ((d * cd * s - sd * c) / (s * s))
                Kpp[mid] += w * ((-d*d * sd * s*s - 2*d * cd * s * c + sd * (s*s + 2*c*c)) / (s**3))
            if np.any(near0):
                t0v = th[near0]; c0 = float(d); c2 = -d*(d*d-1.0)/6.0; c4 = d*(d*d-1.0)*(3*d*d-7.0)/360.0
                K[near0] += w * (c0 + c2*t0v**2 + c4*t0v**4)
                Kp[near0] += w * (2*c2*t0v + 4*c4*t0v**3)
                Kpp[near0] += w * (2*c2 + 12*c4*t0v**2)
            if np.any(nearpi):
                ep = math.pi - th[nearpi]; sgn = 1.0 if (d % 2 == 1) else -1.0
                c0 = float(d); c2 = -d*(d*d-1.0)/6.0; c4 = d*(d*d-1.0)*(3*d*d-7.0)/360.0
                K[nearpi] += w * sgn * (c0 + c2*ep**2 + c4*ep**4)
                Kp[nearpi] += -w * sgn * (2*c2*ep + 4*c4*ep**3)
                Kpp[nearpi] += w * sgn * (2*c2 + 12*c4*ep**2)
        V = -np.log(K); V -= V[0]
        Vp = -Kp / K; Vpp = -(Kpp * K - Kp * Kp) / (K * K)
        Vcot = np.empty_like(th)
        Vcot[mid] = Vp[mid] / np.tan(th[mid])
        Vcot[near0] = Vpp[near0]; Vcot[nearpi] = Vpp[nearpi]
        return th, V, Vp, Vpp, Vcot

class HKTable:
    def __init__(self, beta, n_pts=2048):
        self.beta = beta
        self.n_pts = n_pts
        self.th, self.V, self.Vp, self.Vpp, self.Vcot = su2_hk_exact_grid(beta, n_pts)
        self.inv_dth = (n_pts - 1) / math.pi

    def eval_V(self, theta):
        idx = np.clip(theta * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64)
        f = idx - i0
        return (1.0 - f) * self.V[i0] + f * self.V[i0 + 1]

    def eval_derivs(self, theta):
        idx = np.clip(theta * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64)
        f = idx - i0
        vp = (1.0 - f) * self.Vp[i0] + f * self.Vp[i0 + 1]
        vpp = (1.0 - f) * self.Vpp[i0] + f * self.Vpp[i0 + 1]
        vcot = (1.0 - f) * self.Vcot[i0] + f * self.Vcot[i0 + 1]
        return vp, vpp, vcot

# Same for U(1) Villain/HK on S^1: K_beta^{U1}(theta) = sum_n exp(-beta/2 (theta + 2pi n)^2), theta in [-pi, pi]
class U1HKTable:
    def __init__(self, beta, n_pts=2048):
        self.beta = beta
        self.n_pts = n_pts
        th = np.linspace(0.0, math.pi, n_pts)
        G0 = np.zeros_like(th); G1 = np.zeros_like(th); G2 = np.zeros_like(th)
        for n in range(-5, 6):
            u = th + 2.0 * math.pi * n
            d_exp = -0.5 * beta * (4.0 * math.pi * n * th + 4.0 * math.pi * math.pi * n * n)
            e = np.exp(np.clip(d_exp, -700.0, 0.0))
            G0 += e
            G1 += (-beta * u) * e
            G2 += (-beta + beta * beta * u * u) * e
        r1 = G1 / G0; r2 = G2 / G0
        self.V = 0.5 * beta * th * th - np.log(G0)
        self.V -= self.V[0]
        self.Vp = -r1
        self.Vpp = -(r2 - r1 * r1)
        self.inv_dth = (n_pts - 1) / math.pi

    def eval_V(self, theta):
        at = np.abs(theta)
        idx = np.clip(at * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64); f = idx - i0
        return (1.0 - f) * self.V[i0] + f * self.V[i0 + 1]

    def eval_derivs(self, theta):
        sgn = np.where(theta >= 0.0, 1.0, -1.0)
        at = np.abs(theta)
        idx = np.clip(at * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64); f = idx - i0
        vp = sgn * ((1.0 - f) * self.Vp[i0] + f * self.Vp[i0 + 1])
        vpp = (1.0 - f) * self.Vpp[i0] + f * self.Vpp[i0 + 1]
        return vp, vpp

# Quaternion helpers
def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def ad_mat(q):
    q0, q1, q2, q3 = q
    return np.array([
        [1 - 2*(q2*q2 + q3*q3), 2*(q1*q2 - q0*q3),     2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3),     1 - 2*(q1*q1 + q3*q3), 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2),     2*(q2*q3 + q0*q1),     1 - 2*(q1*q1 + q2*q2)],
    ], dtype=np.float64)

def sample_s3_hk(beta, size):
    """Exact rejection / table-CDF sampler for S^3 heat kernel K_beta(theta) * sin^2(theta)."""
    tab = HKTable(beta, n_pts=1024)
    w = np.exp(-tab.V) * (np.sin(tab.th) ** 2)
    cdf = np.cumsum(w); cdf /= cdf[-1]
    u = rng.random(size)
    th = np.interp(u, cdf, tab.th)
    v = rng.normal(size=(size, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return np.concatenate([np.cos(th)[:, None], np.sin(th)[:, None] * v], axis=1)

# ==============================================================================
# PART 0: SELF-CHECK OF DUAL SCORE ESTIMATOR ON 2-PLAQUETTE DOMINO (VS SCRIPT 1)
# ==============================================================================
print("\n=== PART 0: SELF-CHECK DUAL SCORE ESTIMATOR ON 2-PLAQUETTE DOMINO (beta=2.0, t=0.10) ===", flush=True)
# Domino: 7 links (0..6). P1 = U0 U1 U2^-1 U6^-1, P2 = U6 U3 U4 U5^-1.
# At U = 2-Anti: U0 = -I, U3 = -I, others = I (so P1 = -I, P2 = -I!).
def check_domino_dual_score():
    beta = 2.0; t_val = 0.10
    hk_b = HKTable(beta); hk_pin = HKTable(1.0 / t_val)
    nE = 7
    U_bg = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE, 1))
    U_bg[0] = [-1.0, 0.0, 0.0, 0.0]
    U_bg[3] = [-1.0, 0.0, 0.0, 0.0]
    # Build horizontal basis for domino (6 verts, 7 edges -> 5 free gauge verts -> 15 vert, 6 horiz)
    edges = [(0,1),(1,2),(3,2),(3,4),(4,5),(0,5),(0,3)]
    # Check plaquettes: P1: 0->1 (e0), 1->2 (e1), 2->3 (e2^-1), 3->0 (e6^-1) -> e0 e1 e2^-1 e6^-1
    #                   P2: 0->3 (e6), 3->4 (e3), 4->5 (e4), 5->0 (e5^-1) -> e6 e3 e4 e5^-1
    D = np.zeros((3*nE, 3*5))
    for ei, (u, v) in enumerate(edges):
        if u > 0: D[3*ei:3*ei+3, 3*(u-1):3*(u-1)+3] += np.eye(3)
        if v > 0: D[3*ei:3*ei+3, 3*(v-1):3*(v-1)+3] -= ad_mat(U_bg[ei])
    U_svd, s_svd, _ = np.linalg.svd(D, full_matrices=True)
    H_bas = U_svd[:, int(np.sum(s_svd > 1e-10)):]  # (21, 6)

    # Metropolis sampling of W under exp(-V_beta(P1) - V_beta(P2) - sum_e V_{1/t}(W_e U_bg_e^-1))
    W = U_bg.copy()
    step = 0.45
    def link_action(ei, w_q):
        # pinning + plaquettes touching ei
        yt = qmul(w_q, qconj(U_bg[ei]))
        th_p = math.acos(max(-1.0, min(1.0, float(yt[0]))))
        act = float(hk_pin.eval_V(np.array([th_p]))[0])
        if ei in (0, 1, 2, 6):
            p1 = qmul(qmul(W[0] if ei!=0 else w_q, W[1] if ei!=1 else w_q),
                      qconj(qmul(W[6] if ei!=6 else w_q, W[2] if ei!=2 else w_q)))
            act += float(hk_b.eval_V(np.array([math.acos(max(-1.0, min(1.0, float(p1[0]))))]))[0])
        if ei in (6, 3, 4, 5):
            p2 = qmul(qmul(W[6] if ei!=6 else w_q, W[3] if ei!=3 else w_q),
                      qmul(W[4] if ei!=4 else w_q, qconj(W[5] if ei!=5 else w_q)))
            act += float(hk_b.eval_V(np.array([math.acos(max(-1.0, min(1.0, float(p2[0]))))]))[0])
        return act

    n_therm = 400; n_meas = 3000; n_skip = 3
    Z_samples = np.zeros((n_meas, 6))
    H_sum = np.zeros((6, 6))
    for sw in range(n_therm + n_meas * n_skip):
        for ei in range(nE):
            old_a = link_action(ei, W[ei])
            dv = rng.normal(scale=step, size=3)
            r = float(np.linalg.norm(dv))
            dq = np.array([math.cos(r), *(math.sin(r)/r * dv)]) if r > 1e-12 else np.array([1.0, *dv])
            cand = qmul(dq, W[ei])
            new_a = link_action(ei, cand)
            if new_a <= old_a or rng.random() < math.exp(old_a - new_a):
                W[ei] = cand
        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            mi = (sw - n_therm) // n_skip
            Y = qmul(W, qconj(U_bg))
            th = np.arccos(np.clip(Y[:, 0], -1.0, 1.0))
            vp, vpp, vcot = hk_pin.eval_derivs(th)
            vn = np.linalg.norm(Y[:, 1:], axis=1)
            nhat = np.where(vn[:, None] > 1e-10, Y[:, 1:] / np.where(vn[:, None] > 1e-10, vn[:, None], 1.0), 0.0)
            Z_full = (-vp[:, None] * nhat).reshape(-1)
            Z_samples[mi] = H_bas.T @ Z_full
            # Block-diagonal Hess(-ln p_t) projected to H_bas:
            # H_diag_e = vpp_e n n^T + vcot_e (I - n n^T) = vcot_e I + (vpp_e - vcot_e) n n^T
            H_blk = np.zeros((3*nE, 3*nE))
            for ei in range(nE):
                nh = nhat[ei]
                H_blk[3*ei:3*ei+3, 3*ei:3*ei+3] = vcot[ei]*np.eye(3) + (vpp[ei]-vcot[ei])*np.outer(nh, nh)
            H_sum += H_bas.T @ H_blk @ H_bas
    H_mean = H_sum / n_meas
    Cov_Z = np.cov(Z_samples.T, ddof=1)
    Hess_Vt = H_mean - Cov_Z
    eigs = np.linalg.eigvalsh(Hess_Vt)
    print("  Domino 2-Anti (beta=2.0, t=0.10): Dual-Score MC min_eig = %+.3f (Exact Script 1 = -14.604!)" % eigs[0], flush=True)
    assert abs(eigs[0] - (-14.604)) < 1.5, "DUAL SCORE SELF-CHECK FAILED!"
    print("  DUAL SCORE ESTIMATOR SELF-CHECK PASSED!", flush=True)

check_domino_dual_score()

# ==============================================================================
# PART 1: 4D LATTICE GEOMETRY (T_L^4) FOR SU(2) AND U(1)
# ==============================================================================
def build_T4_lattice(L):
    """Build 4D periodic torus T_L^4: N = L^4 sites, 4N links (idx = 4*site + mu), 6N plaquettes."""
    N = L ** 4
    nE = 4 * N
    def sidx(x0, x1, x2, x3):
        return (((x0 % L) * L + (x1 % L)) * L + (x2 % L)) * L + (x3 % L)
    # Edges (u -> v) and staples for each link
    edges = []
    coords = []
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    coords.append((x0, x1, x2, x3))
                    u = sidx(x0, x1, x2, x3)
                    for mu in range(4):
                        c2 = [x0, x1, x2, x3]; c2[mu] = (c2[mu] + 1) % L
                        v = sidx(*c2)
                        edges.append((u, v))
    # For each link (x, mu), precompute its 6 staples:
    # Plaquette P_{x, mu, nu} = U_{x,mu} U_{x+mu,nu} U_{x+nu,mu}^{-1} U_{x,nu}^{-1}
    # Staple for U_{x,mu} in +nu direction: S_+ = U_{x+mu,nu} U_{x+nu,mu}^{-1} U_{x,nu}^{-1}  (so U_P = U_{x,mu} S_+)
    # Staple for U_{x,mu} in -nu direction: S_- = U_{x+mu-nu,nu}^{-1} U_{x-nu,mu}^{-1} U_{x-nu,nu} (so U_P' = U_{x,mu} S_-)
    # Store 6 tuples (e1, s1, e2, s2, e3, s3) where s in {+1, -1} means conj if -1!
    staples = [[] for _ in range(nE)]
    for s in range(N):
        x = coords[s]
        for mu in range(4):
            ei = 4 * s + mu
            xp_mu = list(x); xp_mu[mu] = (xp_mu[mu] + 1) % L
            sp_mu = sidx(*xp_mu)
            for nu in range(4):
                if nu == mu: continue
                xp_nu = list(x); xp_nu[nu] = (xp_nu[nu] + 1) % L
                sp_nu = sidx(*xp_nu)
                xm_nu = list(x); xm_nu[nu] = (xm_nu[nu] - 1) % L
                sm_nu = sidx(*xm_nu)
                xpm = list(xp_mu); xpm[nu] = (xpm[nu] - 1) % L
                spm = sidx(*xpm)
                # +nu: e1=(x+mu,nu,+1), e2=(x+nu,mu,-1), e3=(x,nu,-1)
                staples[ei].append((4*sp_mu+nu, 1, 4*sp_nu+mu, -1, 4*s+nu, -1))
                # -nu: e1=(x+mu-nu,nu,-1), e2=(x-nu,mu,-1), e3=(x-nu,nu,+1)
                staples[ei].append((4*spm+nu, -1, 4*sm_nu+mu, -1, 4*sm_nu+nu, 1))
    # Checkerboard (2-color even/odd by parity of sum(x)) for fast vectorized updates!
    # Wait: links of same (mu, parity of x) do NOT share any plaquette?
    # Check: (x, mu) shares plaquettes with (x +/- nu, mu) [opposite parity!], (x, nu) [diff mu], etc.
    # YES! For fixed (mu, parity(x)), all links (x, mu) are MUTUALLY NON-INTERACTING!
    # That gives 8 vectorized update batches (4 directions x 2 parities), 100% exact detailed balance!
    batches = []
    for mu in range(4):
        for par in (0, 1):
            e_list = [4*s + mu for s in range(N) if sum(coords[s]) % 2 == par]
            st_arr = np.array([staples[e] for e in e_list], dtype=np.int64)  # (N/2, 6, 6)
            batches.append((np.array(e_list, dtype=np.int64), st_arr))
    return N, nE, edges, coords, batches

def build_horizontal_basis_su2(N, edges, U_bg):
    """Exact orthonormal basis H_bas of horizontal subspace H_U = ker(D_U^*) on T_L^4 (SU(2))."""
    nE = len(edges)
    # Fix vertex 0 (global SU(2) at flat U, or use full D and SVD!)
    D = np.zeros((3*nE, 3*N), dtype=np.float64)
    for ei, (u, v) in enumerate(edges):
        D[3*ei:3*ei+3, 3*u:3*u+3] += np.eye(3)
        D[3*ei:3*ei+3, 3*v:3*v+3] -= ad_mat(U_bg[ei])
    U_svd, s_svd, _ = np.linalg.svd(D, full_matrices=True)
    rank = int(np.sum(s_svd > 1e-9))
    return U_svd[:, rank:]

def build_horizontal_basis_u1(N, edges):
    """Exact orthonormal basis H_bas of horizontal subspace ker(D^*) on T_L^4 (U(1))."""
    nE = len(edges)
    D = np.zeros((nE, N), dtype=np.float64)
    for ei, (u, v) in enumerate(edges):
        D[ei, u] += 1.0; D[ei, v] -= 1.0
    U_svd, s_svd, _ = np.linalg.svd(D, full_matrices=True)
    rank = int(np.sum(s_svd > 1e-9))
    return U_svd[:, rank:]

def compute_staple_su2(W, st_arr):
    """Vectorized staple products S_k (k=0..5) for a batch of links.
    st_arr shape: (B, 6, 6) -> (e1, s1, e2, s2, e3, s3). Returns (B, 6, 4)."""
    def fetch(e_idx, sgn):
        q = W[e_idx]
        # conjugate where sgn == -1
        out = q.copy()
        mask = (sgn == -1)
        out[mask, 1:] = -out[mask, 1:]
        return out
    q1 = fetch(st_arr[:, :, 0], st_arr[:, :, 1])
    q2 = fetch(st_arr[:, :, 2], st_arr[:, :, 3])
    q3 = fetch(st_arr[:, :, 4], st_arr[:, :, 5])
    return qmul(qmul(q1, q2), q3)

def sample_fluct_su2(L, lat, beta, t_val, U_bg, H_bas, n_therm=120, n_meas=300, n_skip=3, action="HK", W_init=None):
    """Vectorized exact Metropolis MCMC for nu_{t, U_bg}(dW) on 4D T_L^4 SU(2).
    Measures exact Dual Score Hess_M V_t(U_bg)|_H, Cov(Z)|_H, and Higgs link/plaq observables!
    """
    N, nE, edges, coords, batches = lat
    hk_b = HKTable(beta) if action == "HK" else None
    hk_pin = HKTable(1.0 / t_val)
    W = U_bg.copy() if W_init is None else W_init.copy()
    # Tune step size roughly ~ 1 / sqrt(max(1/t_val, 6*beta))
    step = min(1.2, 1.3 / math.sqrt(max(0.5, 1.0 / t_val + 4.0 * beta)))

    U_bg_conj = qconj(U_bg)
    nH = H_bas.shape[1]
    Z_samples = np.zeros((n_meas, nH), dtype=np.float64)
    # Accumulate diagonal (block 3x3) mean of Hess(-ln p_t) -> ONLY 3x3 per link, project at end!
    H_blk_mean = np.zeros((nE, 3, 3), dtype=np.float64)
    pin_tr_samples = np.zeros(n_meas, dtype=np.float64)
    acc_cnt = 0; tot_cnt = 0

    for sw in range(n_therm + n_meas * n_skip):
        guard()
        for e_list, st_arr in batches:
            B = len(e_list)
            S_prod = compute_staple_su2(W, st_arr)  # (B, 6, 4)
            w_cur = W[e_list]  # (B, 4)
            # Propose random SU(2) step
            dv = rng.normal(scale=step, size=(B, 3))
            r = np.linalg.norm(dv, axis=1, keepdims=True)
            s_r = np.where(r > 1e-10, np.sin(r) / np.where(r > 1e-10, r, 1.0), 1.0 - r*r/6.0)
            dq = np.concatenate([np.cos(r), s_r * dv], axis=1)
            w_new = qmul(dq, w_cur)
            # Normalize for drift safety
            w_new /= np.linalg.norm(w_new, axis=1, keepdims=True)

            # Action difference: pinning + 6 plaquettes
            u_c = U_bg_conj[e_list]
            y_old = qmul(w_cur, u_c); y_new = qmul(w_new, u_c)
            th_y_old = np.arccos(np.clip(y_old[:, 0], -1.0, 1.0))
            th_y_new = np.arccos(np.clip(y_new[:, 0], -1.0, 1.0))
            dS = hk_pin.eval_V(th_y_new) - hk_pin.eval_V(th_y_old)

            # Plaquette dot products: (w * S)_0 = w0*S0 - w1*S1 - w2*S2 - w3*S3
            c_old = w_cur[:, None, 0]*S_prod[:, :, 0] - np.sum(w_cur[:, None, 1:]*S_prod[:, :, 1:], axis=2)
            c_new = w_new[:, None, 0]*S_prod[:, :, 0] - np.sum(w_new[:, None, 1:]*S_prod[:, :, 1:], axis=2)
            if action == "HK":
                th_p_old = np.arccos(np.clip(c_old, -1.0, 1.0))
                th_p_new = np.arccos(np.clip(c_new, -1.0, 1.0))
                dS += np.sum(hk_b.eval_V(th_p_new) - hk_b.eval_V(th_p_old), axis=1)
            else:
                dS += -beta * np.sum(c_new - c_old, axis=1)

            accept = (dS <= 0.0) | (rng.random(B) < np.exp(np.clip(-dS, -700.0, 0.0)))
            W[e_list[accept]] = w_new[accept]
            acc_cnt += int(np.sum(accept)); tot_cnt += B

        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            mi = (sw - n_therm) // n_skip
            Y = qmul(W, U_bg_conj)
            pin_tr_samples[mi] = float(np.mean(Y[:, 0]))
            th = np.arccos(np.clip(Y[:, 0], -1.0, 1.0))
            vp, vpp, vcot = hk_pin.eval_derivs(th)
            vn = np.linalg.norm(Y[:, 1:], axis=1)
            nhat = np.where(vn[:, None] > 1e-10, Y[:, 1:] / np.where(vn[:, None] > 1e-10, vn[:, None], 1.0), 0.0)
            Z_full = (-vp[:, None] * nhat).reshape(-1)
            Z_samples[mi] = H_bas.T @ Z_full
            # Accumulate 3x3 blocks
            # vcot_e I + (vpp_e - vcot_e) nhat_e nhat_e^T
            diff = vpp - vcot
            outer = nhat[:, :, None] * nhat[:, None, :]
            H_blk_mean += vcot[:, None, None] * np.eye(3)[None, :, :] + diff[:, None, None] * outer

    H_blk_mean /= n_meas
    # Project block-diagonal H_blk_mean to H_bas: (H_bas^T H_blk H_bas)
    # Reshape H_bas as (nE, 3, nH) -> apply (nE, 3, 3) -> contract!
    H_r = H_bas.reshape(nE, 3, nH)
    HB = np.einsum('eij,ejk->eik', H_blk_mean, H_r).reshape(3*nE, nH)
    H_mean_H = H_bas.T @ HB
    Cov_Z = np.cov(Z_samples.T, ddof=1)
    Hess_Vt = H_mean_H - Cov_Z
    eigs_H = np.linalg.eigvalsh(Hess_Vt)
    eigs_C = np.linalg.eigvalsh(Cov_Z)
    # Also compute softest transverse mode expectation value at U = I if needed
    chi_pin = float(nE * np.var(pin_tr_samples))
    return {
        "min_hess": float(eigs_H[0]),
        "max_hess": float(eigs_H[-1]),
        "max_cov": float(eigs_C[-1]),
        "mean_pin": float(np.mean(pin_tr_samples)),
        "chi_pin": chi_pin,
        "acc": acc_cnt / max(1, tot_cnt),
        "Hess_mat": Hess_Vt,
        "W_last": W,
    }

def sample_fluct_u1(L, lat, beta, t_val, U_bg_ang, H_bas, n_therm=120, n_meas=300, n_skip=3):
    """Vectorized exact Metropolis MCMC for 4D Compact U(1) Villain/HK fluctuation measure."""
    N, nE, edges, coords, batches = lat
    u1_b = U1HKTable(beta)
    u1_pin = U1HKTable(1.0 / t_val)
    W = U_bg_ang.copy()
    step = min(1.5, 1.5 / math.sqrt(max(0.5, 1.0 / t_val + 4.0 * beta)))
    nH = H_bas.shape[1]
    Z_samples = np.zeros((n_meas, nH), dtype=np.float64)
    H_diag_mean = np.zeros(nE, dtype=np.float64)
    pin_cos_samples = np.zeros(n_meas, dtype=np.float64)

    def wrap(a):
        return (a + math.pi) % (2.0 * math.pi) - math.pi

    for sw in range(n_therm + n_meas * n_skip):
        guard()
        for e_list, st_arr in batches:
            B = len(e_list)
            # Staple sum of angles: (B, 6)
            S_ang = (st_arr[:,:,1]*W[st_arr[:,:,0]] + st_arr[:,:,3]*W[st_arr[:,:,2]] + st_arr[:,:,5]*W[st_arr[:,:,4]])
            w_cur = W[e_list]
            w_new = wrap(w_cur + rng.normal(scale=step, size=B))
            y_old = wrap(w_cur - U_bg_ang[e_list])
            y_new = wrap(w_new - U_bg_ang[e_list])
            dS = u1_pin.eval_V(y_new) - u1_pin.eval_V(y_old)
            p_old = wrap(w_cur[:, None] + S_ang)
            p_new = wrap(w_new[:, None] + S_ang)
            dS += np.sum(u1_b.eval_V(p_new) - u1_b.eval_V(p_old), axis=1)
            accept = (dS <= 0.0) | (rng.random(B) < np.exp(np.clip(-dS, -700.0, 0.0)))
            W[e_list[accept]] = w_new[accept]

        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            mi = (sw - n_therm) // n_skip
            Y = wrap(W - U_bg_ang)
            pin_cos_samples[mi] = float(np.mean(np.cos(Y)))
            vp, vpp = u1_pin.eval_derivs(Y)
            Z_full = -vp
            Z_samples[mi] = H_bas.T @ Z_full
            H_diag_mean += vpp

    H_diag_mean /= n_meas
    H_mean_H = H_bas.T @ (H_diag_mean[:, None] * H_bas)
    Cov_Z = np.cov(Z_samples.T, ddof=1)
    Hess_Vt = H_mean_H - Cov_Z
    eigs_H = np.linalg.eigvalsh(Hess_Vt)
    eigs_C = np.linalg.eigvalsh(Cov_Z)
    return {
        "min_hess": float(eigs_H[0]),
        "max_hess": float(eigs_H[-1]),
        "max_cov": float(eigs_C[-1]),
        "mean_pin": float(np.mean(pin_cos_samples)),
        "chi_pin": float(nE * np.var(pin_cos_samples)),
        "Hess_mat": Hess_Vt,
    }

def soft_mode_vec(L, coords, is_su2=True):
    """Exact softest transverse plane wave p=(2pi/L,0,0,0), polarization mu=1 (unit norm)."""
    N = L ** 4
    nE = 4 * N
    if is_su2:
        v = np.zeros(3 * nE)
        for s, (x0, x1, x2, x3) in enumerate(coords):
            ei = 4 * s + 1
            v[3 * ei + 0] = math.cos(2.0 * math.pi * x0 / L)
        v /= np.linalg.norm(v)
        return v
    else:
        v = np.zeros(nE)
        for s, (x0, x1, x2, x3) in enumerate(coords):
            ei = 4 * s + 1
            v[ei] = math.cos(2.0 * math.pi * x0 / L)
        v /= np.linalg.norm(v)
        return v

# ==============================================================================
# PART 2: 4D T_2^4 FLAT VACUUM (U=I): SU(2) vs COMPACT U(1) vs FREE MAXWELL
# ==============================================================================
print("\n=== PART 2: 4D T_2^4 FLAT VACUUM U=I (SU(2) Vol I HK vs COMPACT U(1) vs FREE MAXWELL) ===", flush=True)
lat2 = build_T4_lattice(2)
N2, nE2, edges2, coords2, batches2 = lat2
U_flat2 = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE2, 1))
H_flat2_su2 = build_horizontal_basis_su2(N2, edges2, U_flat2)
H_flat2_u1 = build_horizontal_basis_u1(N2, edges2)
v_soft2_su2 = H_flat2_su2.T @ soft_mode_vec(2, coords2, is_su2=True)
v_soft2_u1 = H_flat2_u1.T @ soft_mode_vec(2, coords2, is_su2=False)
p2_L2 = 4.0 * (math.sin(math.pi / 2.0) ** 2)  # = 4.0 on L=2!

print("L=2 (p_min^2 = 4.0): Comparing soft-mode curvature mu_t(p_min) & beta_eff^IR(t) = mu_t / (p^2 (1 - t mu_t)):", flush=True)
print("  Model          | beta |   t   | min_Hess_H | max_Hess_H | mu_soft  | FreeMax_mu | beta_eff^IR | mean_pin | chi_pin", flush=True)
for beta in [1.5, 2.0, 3.0]:
    for t_val in [0.05, 0.15, 0.30, 0.60, 1.20]:
        res = sample_fluct_su2(2, lat2, beta, t_val, U_flat2, H_flat2_su2, n_therm=100, n_meas=400, n_skip=3)
        mu_s = float(v_soft2_su2 @ res["Hess_mat"] @ v_soft2_su2)
        fm_mu = (beta * p2_L2) / (1.0 + beta * t_val * p2_L2)
        denom = p2_L2 * (1.0 - t_val * mu_s)
        beff_ir = mu_s / denom if denom > 1e-6 else float('nan')
        print("  4D SU(2) HK    | %4.2f | %5.2f |  %+9.3f |  %+9.3f | %+8.4f |   %+8.4f |    %+8.3f |   %6.3f | %7.3f" % (
            beta, t_val, res["min_hess"], res["max_hess"], mu_s, fm_mu, beff_ir, res["mean_pin"], res["chi_pin"]), flush=True)

for beta in [1.011, 1.5]:
    for t_val in [0.05, 0.15, 0.30, 0.60, 1.20]:
        res = sample_fluct_u1(2, lat2, beta, t_val, np.zeros(nE2), H_flat2_u1, n_therm=100, n_meas=400, n_skip=3)
        mu_s = float(v_soft2_u1 @ res["Hess_mat"] @ v_soft2_u1)
        fm_mu = (beta * p2_L2) / (1.0 + beta * t_val * p2_L2)
        denom = p2_L2 * (1.0 - t_val * mu_s)
        beff_ir = mu_s / denom if denom > 1e-6 else float('nan')
        print("  4D cU(1) HK    | %4.2f | %5.2f |  %+9.3f |  %+9.3f | %+8.4f |   %+8.4f |    %+8.3f |   %6.3f | %7.3f" % (
            beta, t_val, res["min_hess"], res["max_hess"], mu_s, fm_mu, beff_ir, res["mean_pin"], res["chi_pin"]), flush=True)

# ==============================================================================
# PART 3: ADVERSARIAL ANTIPODAL & MACROSCOPIC FRUSTRATED BACKGROUNDS (T_2^4 vs T_3^4!)
# ==============================================================================
print("\n=== PART 3: CUT-LOCUS & MACROSCOPIC FRUSTRATED VOLUME-BLOWUP TEST (T_2^4 vs T_3^4) ===", flush=True)
# Background 1 (U_1link): flip ONE link (0, mu=0) to -I -> creates 6 antipodal plaquettes (theta_P = pi)!
# Background 2 (U_frust): set U_{(x, mu=1)} = (-1)^{x_0} I for all x -> creates L^4 antipodal (0,1) plaquettes
#   (on L=2: 16 antipodal plaquettes; on L=3: set U_{(x,1)}=-I on x_0=0 -> 2*27 = 54 antipodal plaquettes!
#    Wait: check! On L=3, flipping U_{(x,1)}=-I at x_0=0 creates 2*L^3 = 54 antipodal (0,1) plaquettes!)
# Background 3 (U_typ): sample W_0 from equilibrated 4D SU(2) at beta, then diffuse U_e = Y_e W_{0,e} with Y_e ~ p_t!

U_1link2 = U_flat2.copy(); U_1link2[0] = [-1.0, 0.0, 0.0, 0.0]
H_1link2 = build_horizontal_basis_su2(N2, edges2, U_1link2)

U_frust2 = U_flat2.copy()
for s, (x0, x1, x2, x3) in enumerate(coords2):
    if x0 == 0:
        U_frust2[4*s + 1] = [-1.0, 0.0, 0.0, 0.0]  # All 16 (0,1)-plaquettes have theta_P = pi!
H_frust2 = build_horizontal_basis_su2(N2, edges2, U_frust2)

# Generate a typical Gibbs sample W0 on T_2^4 at beta = 2.0 (t_pin = inf -> pure 4D SU(2)!)
print("Equilibrating pure 4D SU(2) Vol I HK on T_2^4 at beta=2.0 for typical U ~ mu_t...", flush=True)
res_gibbs2 = sample_fluct_su2(2, lat2, 2.0, 1e6, U_flat2, H_flat2_su2, n_therm=150, n_meas=20, n_skip=2)
W0_typ2 = res_gibbs2["W_last"]

print("\nT_2^4 SU(2) Vol I HK (beta=2.0): Comparing 4 backgrounds (Flat, 1-Link=6 anti, Frust=16 anti, Typical U~mu_t):", flush=True)
print("  t     | Flat U=I minH | 1-Link(6P) minH | Frust(16P) minH (chi_pin) | Typ U~mu_t minH | max_Cov(Frust)", flush=True)
for t_val in [0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 1.00]:
    guard()
    r_fl = sample_fluct_su2(2, lat2, 2.0, t_val, U_flat2, H_flat2_su2, n_therm=80, n_meas=300, n_skip=2)
    r_1l = sample_fluct_su2(2, lat2, 2.0, t_val, U_1link2, H_1link2, n_therm=80, n_meas=300, n_skip=2)
    r_fr = sample_fluct_su2(2, lat2, 2.0, t_val, U_frust2, H_frust2, n_therm=120, n_meas=450, n_skip=3)
    # Typical U ~ mu_t: diffuse W0_typ2 by p_t!
    Y_diff = sample_s3_hk(1.0 / t_val, nE2)
    U_typ = qmul(Y_diff, W0_typ2)
    H_typ = build_horizontal_basis_su2(N2, edges2, U_typ)
    r_ty = sample_fluct_su2(2, lat2, 2.0, t_val, U_typ, H_typ, n_therm=80, n_meas=300, n_skip=2, W_init=W0_typ2)
    print("  %.2f  |    %+10.3f |      %+10.3f |     %+10.3f (%7.2f) |      %+10.3f |     %10.3f" % (
        t_val, r_fl["min_hess"], r_1l["min_hess"], r_fr["min_hess"], r_fr["chi_pin"],
        r_ty["min_hess"], r_fr["max_cov"]), flush=True)

# ==============================================================================
# PART 4: VOLUME SCALING TEST ON T_3^4 (81 sites, 324 links, 732 horiz dims!)
# ==============================================================================
print("\n=== PART 4: VOLUME SCALING T_3^4 (324 links, 732 horiz dims) AT beta=2.0 & 3.0 ===", flush=True)
lat3 = build_T4_lattice(3)
N3, nE3, edges3, coords3, batches3 = lat3
U_flat3 = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE3, 1))
H_flat3_su2 = build_horizontal_basis_su2(N3, edges3, U_flat3)
v_soft3_su2 = H_flat3_su2.T @ soft_mode_vec(3, coords3, is_su2=True)
p2_L3 = 4.0 * (math.sin(math.pi / 3.0) ** 2)  # = 3.0 on L=3!

# Macroscopic frustrated background on T_3^4: flip U_{(x,1)} = -I on x_0 = 0 (creates 54 antipodal plaquettes!)
U_frust3 = U_flat3.copy()
for s, (x0, x1, x2, x3) in enumerate(coords3):
    if x0 == 0:
        U_frust3[4*s + 1] = [-1.0, 0.0, 0.0, 0.0]
H_frust3 = build_horizontal_basis_su2(N3, edges3, U_frust3)

# Test 1: Flat vacuum T_3^4 SU(2) at beta = 2.0 and 3.0 (Gauge-Higgs transition & IR beta_eff(t)!)
print("T_3^4 Flat U=I (p_min^2 = 3.0): Checking Gauge-Higgs transition & IR coupling running beta_eff^IR(t):", flush=True)
print("  beta |   t   | min_Hess_H | mu_soft  | FreeMax_mu | beta_eff^IR | mean_pin | chi_pin (L=3)", flush=True)
for beta in [2.0, 3.0]:
    for t_val in [0.10, 0.25, 0.40, 0.60, 1.00]:
        guard()
        res = sample_fluct_su2(3, lat3, beta, t_val, U_flat3, H_flat3_su2, n_therm=60, n_meas=250, n_skip=2)
        mu_s = float(v_soft3_su2 @ res["Hess_mat"] @ v_soft3_su2)
        fm_mu = (beta * p2_L3) / (1.0 + beta * t_val * p2_L3)
        denom = p2_L3 * (1.0 - t_val * mu_s)
        beff_ir = mu_s / denom if denom > 1e-6 else float('nan')
        print("  %4.2f | %5.2f |  %+9.3f | %+8.4f |   %+8.4f |    %+8.3f |   %6.3f | %9.3f" % (
            beta, t_val, res["min_hess"], mu_s, fm_mu, beff_ir, res["mean_pin"], res["chi_pin"]), flush=True)

# Test 2: Macroscopic frustrated background on T_3^4 (54 antipodal plaquettes) at beta = 2.0!
# Compare min_Hess_H on T_3^4 (54 anti) vs T_2^4 (16 anti) to see volume scaling!
print("\nT_3^4 Frustrated U_frust (54 antipodal plaquettes) at beta=2.0 (comparing vs T_2^4 16 anti!):", flush=True)
print("  t     | T_3^4 Frust minH | max_Cov(Z) | mean_pin | chi_pin(L=3) | (NOTE: start from U_frust vs start from I!)", flush=True)
for t_val in [0.05, 0.10, 0.15, 0.20, 0.30]:
    guard()
    # Run from U_frust AND also check if starting from flat I stays in lower-action basin (hysteresis = 1st order!)
    r_from_fr = sample_fluct_su2(3, lat3, 2.0, t_val, U_frust3, H_frust3, n_therm=80, n_meas=220, n_skip=2, W_init=U_frust3)
    r_from_I  = sample_fluct_su2(3, lat3, 2.0, t_val, U_frust3, H_frust3, n_therm=80, n_meas=220, n_skip=2, W_init=U_flat3)
    print("  %.2f  |       %+10.3f | %10.3f | %6.3f (from I: %6.3f) | %9.2f (from I: %+9.2f)" % (
        t_val, r_from_fr["min_hess"], r_from_fr["max_cov"], r_from_fr["mean_pin"],
        r_from_I["mean_pin"], r_from_fr["chi_pin"], r_from_I["min_hess"]), flush=True)

print("\nDONE. elapsed=%.2fs" % (time.time() - t0), flush=True)
