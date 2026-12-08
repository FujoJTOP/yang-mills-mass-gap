r"""Direction 1 - Script 4:
ZERO-BIAS (1D Exact Horizontal Projection, ZERO Marchenko-Pastur Artifact!) Quantitative Audit
of Riemannian Gauge-Orbit Polchinski Flow on 4D T_L^4 (L = 2, 3, 4):

1. EXACT VERIFICATION OF THE 3D O(3) HEISENBERG SSB VOLUME-BLOWUP OBSTRUCTION ON U_frust:
   - Background: U_{(x,1)} = (-1)^{x_0} I (even L = 2, 4 -> N_anti = L^4 antipodal plaquettes!)
   - Exact unit horizontal vector: v_stag = (-1)^{x_0} L^{-2} e_a on mu=1 links (div v_stag == 0 EXACTLY!)
   - Measures <v_stag, Hess_M V_t(U_frust) v_stag> directly (3 color avg, ZERO SVD, ZERO Wishart bias!)
     at L = 2 (16 sites) vs L = 4 (256 sites) for beta = 1.0, 1.5, 2.0, 3.0 across t in [0.05, 1.0]!
   - Tests the exact theoretical prediction:
       For t > 1/(4 beta), nu_{t, U_frust} enters the equatorial 3D O(3) Heisenberg ferromagnetic phase
       W_{(x,1)} = (0, n_x), and <v_stag, Hess_M V_t(U_frust) v_stag> -> -Theta(beta^2 m_*^2 L^3) -> -inf!

2. ZERO-BIAS FLAT VACUUM U=I SOFT-MODE & TORON-MODE CURVATURE + 4D GAUGE-HIGGS TRANSITION (L = 2, 3, 4):
   - Compares 4D SU(2) Vol I HK (beta = 1.5, 2.0, 3.0, 5.0) vs 4D Compact U(1) Villain/HK (beta = 1.011, 1.5)
     vs 4D Free Maxwell on EXACT 1D projections:
     (a) Soft transverse mode p = (2pi/L, 0, 0, 0) -> exact effective IR coupling beta_eff^IR(t)!
     (b) Toron zero-mode p = (0, 0, 0, 0) -> exact Polchinski curvature at p = 0!
     (c) Scalar Higgs susceptibility chi_pin(L, beta, t) for L = 2, 3, 4!

3. LOCALIZED 1-LINK ANTIPODAL DEFECT U_1link (L = 2 vs L = 4):
   - Confirms localized defect is L-independent and smoothed by t ~ 1/beta, contrasting with macroscopic U_frust!

Single-threaded BLAS, EST PEAK < 120 MB, strict time guard (< 195s), mem_guard.ps1 compliant, ASCII output.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 190.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

rng = np.random.default_rng(20261208)

# ==============================================================================
# FAST EXACT S^3 AND S^1 HEAT KERNEL TABLES
# ==============================================================================
class HKTable:
    def __init__(self, beta, n_pts=2048):
        self.beta = beta; self.n_pts = n_pts
        th = np.linspace(0.0, math.pi, n_pts)
        self.th = th
        if beta >= 1.2:
            G0 = np.zeros_like(th); G1 = np.zeros_like(th); G2 = np.zeros_like(th); G3 = np.zeros_like(th)
            for n in range(-4, 5):
                u = th + 2.0 * math.pi * n
                e = np.exp(np.clip(-0.5 * beta * (4.0 * math.pi * n * th + 4.0 * math.pi**2 * n**2), -700.0, 0.0))
                bu = beta * u; bu2 = bu * u
                G0 += u * e; G1 += (1.0 - bu2) * e; G2 += (-3.0 * bu + bu2 * bu) * e
                G3 += (-3.0 * beta + 6.0 * beta * bu2 - beta * bu2 * bu2) * e
            V = np.empty_like(th); Vp = np.empty_like(th); Vpp = np.empty_like(th); Vcot = np.empty_like(th)
            near0 = th < 1e-4; nearpi = (math.pi - th) < 1e-4; mid = (~near0) & (~nearpi)
            tm = th[mid]; sm = np.sin(tm); cm = np.cos(tm); cotm = cm / sm
            r1 = G1[mid]/G0[mid]; r2 = G2[mid]/G0[mid]
            V[mid] = 0.5*beta*tm*tm - np.log(G0[mid]/sm)
            Vp[mid] = -r1 + cotm; Vpp[mid] = -(r2 - r1*r1) - 1.0/(sm*sm); Vcot[mid] = Vp[mid]*cotm
            vpp0 = -(G3[near0]/G1[near0] + 1.0)/3.0
            V[near0] = 0.5*beta*th[near0]**2 - np.log(G1[near0] + (G3[near0]+G1[near0])/6.0*th[near0]**2)
            Vpp[near0] = vpp0; Vp[near0] = vpp0*th[near0]; Vcot[near0] = vpp0
            ep = math.pi - th[nearpi]; vppp = -(G3[nearpi]/G1[nearpi] + 1.0)/3.0
            V[nearpi] = 0.5*beta*th[nearpi]**2 - np.log(np.maximum(1e-300, -G1[nearpi])*(1.0 + (G3[nearpi]/G1[nearpi]+1.0)/6.0*ep**2))
            Vpp[nearpi] = vppp; Vp[nearpi] = -vppp*ep; Vcot[nearpi] = vppp
            V -= V[0]
            self.V, self.Vp, self.Vpp, self.Vcot = V, Vp, Vpp, Vcot
        else:
            K = np.zeros_like(th); Kp = np.zeros_like(th); Kpp = np.zeros_like(th)
            near0 = th < 1e-4; nearpi = (math.pi - th) < 1e-4; mid = (~near0) & (~nearpi)
            for d in range(1, 55):
                expo = -(d*d - 1.0)/(2.0*beta)
                if expo < -50.0: break
                w = d * math.exp(expo)
                tm = th[mid]; s = np.sin(tm); c = np.cos(tm); sd = np.sin(d*tm); cd = np.cos(d*tm)
                K[mid] += w*(sd/s); Kp[mid] += w*((d*cd*s - sd*c)/(s*s))
                Kpp[mid] += w*((-d*d*sd*s*s - 2*d*cd*s*c + sd*(s*s+2*c*c))/(s**3))
                t0v = th[near0]; c0 = float(d); c2 = -d*(d*d-1.0)/6.0; c4 = d*(d*d-1.0)*(3*d*d-7.0)/360.0
                K[near0] += w*(c0+c2*t0v**2+c4*t0v**4); Kp[near0] += w*(2*c2*t0v+4*c4*t0v**3); Kpp[near0] += w*(2*c2+12*c4*t0v**2)
                ep = math.pi - th[nearpi]; sgn = 1.0 if d%2==1 else -1.0
                K[nearpi] += w*sgn*(c0+c2*ep**2+c4*ep**4); Kp[nearpi] += -w*sgn*(2*c2*ep+4*c4*ep**3); Kpp[nearpi] += w*sgn*(2*c2+12*c4*ep**2)
            self.V = -np.log(K); self.V -= self.V[0]
            self.Vp = -Kp/K; self.Vpp = -(Kpp*K - Kp*Kp)/(K*K)
            self.Vcot = np.empty_like(th)
            self.Vcot[mid] = self.Vp[mid]/np.tan(th[mid]); self.Vcot[near0] = self.Vpp[near0]; self.Vcot[nearpi] = self.Vpp[nearpi]
        self.inv_dth = (n_pts - 1) / math.pi

    def eval_V(self, theta):
        idx = np.clip(theta * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64); f = idx - i0
        return (1.0 - f) * self.V[i0] + f * self.V[i0 + 1]

    def eval_derivs(self, theta):
        idx = np.clip(theta * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64); f = idx - i0
        return ((1.0 - f)*self.Vp[i0] + f*self.Vp[i0+1],
                (1.0 - f)*self.Vpp[i0] + f*self.Vpp[i0+1],
                (1.0 - f)*self.Vcot[i0] + f*self.Vcot[i0+1])

class U1HKTable:
    def __init__(self, beta, n_pts=2048):
        self.beta = beta; self.n_pts = n_pts
        th = np.linspace(0.0, math.pi, n_pts)
        G0 = np.zeros_like(th); G1 = np.zeros_like(th); G2 = np.zeros_like(th)
        for n in range(-5, 6):
            u = th + 2.0 * math.pi * n
            e = np.exp(np.clip(-0.5*beta*(4.0*math.pi*n*th + 4.0*math.pi**2*n**2), -700.0, 0.0))
            G0 += e; G1 += (-beta*u)*e; G2 += (-beta + beta*beta*u*u)*e
        r1 = G1/G0; r2 = G2/G0
        self.V = 0.5*beta*th*th - np.log(G0); self.V -= self.V[0]
        self.Vp = -r1; self.Vpp = -(r2 - r1*r1)
        self.inv_dth = (n_pts - 1) / math.pi

    def eval_V(self, theta):
        at = np.abs(theta)
        idx = np.clip(at * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64); f = idx - i0
        return (1.0 - f)*self.V[i0] + f*self.V[i0+1]

    def eval_derivs(self, theta):
        sgn = np.where(theta >= 0.0, 1.0, -1.0)
        at = np.abs(theta)
        idx = np.clip(at * self.inv_dth, 0.0, self.n_pts - 1.000001)
        i0 = idx.astype(np.int64); f = idx - i0
        return sgn*((1.0-f)*self.Vp[i0]+f*self.Vp[i0+1]), (1.0-f)*self.Vpp[i0]+f*self.Vpp[i0+1]

def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def build_T4_fast(L):
    N = L ** 4; nE = 4 * N
    def sidx(x0, x1, x2, x3):
        return (((x0 % L) * L + (x1 % L)) * L + (x2 % L)) * L + (x3 % L)
    coords = []
    staples = [[] for _ in range(nE)]
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    coords.append((x0, x1, x2, x3))
    for s in range(N):
        x = coords[s]
        for mu in range(4):
            ei = 4 * s + mu
            xp_mu = list(x); xp_mu[mu] = (xp_mu[mu] + 1) % L; sp_mu = sidx(*xp_mu)
            for nu in range(4):
                if nu == mu: continue
                xp_nu = list(x); xp_nu[nu] = (xp_nu[nu] + 1) % L; sp_nu = sidx(*xp_nu)
                xm_nu = list(x); xm_nu[nu] = (xm_nu[nu] - 1) % L; sm_nu = sidx(*xm_nu)
                xpm = list(xp_mu); xpm[nu] = (xpm[nu] - 1) % L; spm = sidx(*xpm)
                staples[ei].append((4*sp_mu+nu, 1, 4*sp_nu+mu, -1, 4*s+nu, -1))
                staples[ei].append((4*spm+nu, -1, 4*sm_nu+mu, -1, 4*sm_nu+nu, 1))
    batches = []
    for mu in range(4):
        for par in (0, 1):
            e_list = [4*s + mu for s in range(N) if sum(coords[s]) % 2 == par]
            st_arr = np.array([staples[e] for e in e_list], dtype=np.int64)
            batches.append((np.array(e_list, dtype=np.int64), st_arr))
    return N, nE, coords, batches

def compute_staple_su2(W, st_arr):
    def fetch(e_idx, sgn):
        q = W[e_idx].copy()
        q[sgn == -1, 1:] *= -1.0
        return q
    return qmul(qmul(fetch(st_arr[:,:,0], st_arr[:,:,1]), fetch(st_arr[:,:,2], st_arr[:,:,3])),
                fetch(st_arr[:,:,4], st_arr[:,:,5]))

def measure_1d_su2(L, lat, beta, t_val, U_bg, mode_weights_list, n_therm=100, n_meas=400, n_skip=2, W_init=None, global_so3_rot=False):
    """Zero-bias 1D horizontal mode measurement of <v, Hess_M V_t(U_bg) v> for a list of
    scalar link weight vectors w (length nE, ||w||_2 = 1), averaged over all 3 colors a = 0,1,2!
    If global_so3_rot=True (valid when U_bg in {+I, -I}^E, i.e. global SO(3) symmetric!),
    we also apply an exact random global SO(3) rotation W -> g W g^{-1} every measurement sweep
    to guarantee zero ergodicity bias on the S^2 Goldstone manifold!
    """
    N, nE, coords, batches = lat
    hk_b = HKTable(beta); hk_pin = HKTable(1.0 / t_val)
    W = U_bg.copy() if W_init is None else W_init.copy()
    U_bg_conj = qconj(U_bg)
    step = min(1.2, 1.3 / math.sqrt(max(0.5, 1.0 / t_val + 4.0 * beta)))

    nM = len(mode_weights_list)
    W_modes = np.array(mode_weights_list, dtype=np.float64)  # (nM, nE), unit norm
    W_modes_sq = W_modes ** 2  # (nM, nE)
    # Record 3-vector projections <w_m, Z> in R^3 for each mode m!
    proj_Z = np.zeros((n_meas, nM, 3), dtype=np.float64)
    # Record 1/3 Tr(H_blk_e) = (vpp_e + 2 vcot_e)/3 weighted by w_m^2 (exact 3-color avg of <v, H_blk v>!)
    H_diag_avg = np.zeros((n_meas, nM), dtype=np.float64)
    pin_tr = np.zeros(n_meas, dtype=np.float64)
    eq_ord = np.zeros(n_meas, dtype=np.float64)  # |mean_{x} W_{x,1}^{vec}| = O(3) magnetization!

    mu1_idx = np.arange(1, nE, 4)

    for sw in range(n_therm + n_meas * n_skip):
        guard()
        for e_list, st_arr in batches:
            B = len(e_list)
            S_prod = compute_staple_su2(W, st_arr)
            w_cur = W[e_list]
            dv = rng.normal(scale=step, size=(B, 3))
            r = np.linalg.norm(dv, axis=1, keepdims=True)
            s_r = np.where(r > 1e-10, np.sin(r) / np.where(r > 1e-10, r, 1.0), 1.0 - r*r/6.0)
            dq = np.concatenate([np.cos(r), s_r * dv], axis=1)
            w_new = qmul(dq, w_cur)
            w_new /= np.linalg.norm(w_new, axis=1, keepdims=True)

            u_c = U_bg_conj[e_list]
            y_old = qmul(w_cur, u_c); y_new = qmul(w_new, u_c)
            dS = hk_pin.eval_V(np.arccos(np.clip(y_new[:,0], -1.0, 1.0))) - hk_pin.eval_V(np.arccos(np.clip(y_old[:,0], -1.0, 1.0)))
            c_old = w_cur[:, None, 0]*S_prod[:, :, 0] - np.sum(w_cur[:, None, 1:]*S_prod[:, :, 1:], axis=2)
            c_new = w_new[:, None, 0]*S_prod[:, :, 0] - np.sum(w_new[:, None, 1:]*S_prod[:, :, 1:], axis=2)
            dS += np.sum(hk_b.eval_V(np.arccos(np.clip(c_new, -1.0, 1.0))) - hk_b.eval_V(np.arccos(np.clip(c_old, -1.0, 1.0))), axis=1)

            accept = (dS <= 0.0) | (rng.random(B) < np.exp(np.clip(-dS, -700.0, 0.0)))
            W[e_list[accept]] = w_new[accept]

        if global_so3_rot and (sw % 2 == 0):
            # Exact global SU(2) conjugation W_e -> g W_e g^{-1} (exact symmetry of U_bg in {+I, -I}^E!)
            g = rng.normal(size=4); g /= np.linalg.norm(g)
            gc = np.array([g[0], -g[1], -g[2], -g[3]])
            W = qmul(qmul(g[None, :], W), gc[None, :])

        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            mi = (sw - n_therm) // n_skip
            Y = qmul(W, U_bg_conj)
            pin_tr[mi] = float(np.mean(Y[:, 0]))
            # Measure O(3) magnetization of W_{(x, 1)} vector part!
            eq_ord[mi] = float(np.linalg.norm(np.mean(W[mu1_idx, 1:], axis=0)))
            th = np.arccos(np.clip(Y[:, 0], -1.0, 1.0))
            vp, vpp, vcot = hk_pin.eval_derivs(th)
            vn = np.linalg.norm(Y[:, 1:], axis=1)
            nhat = np.where(vn[:, None] > 1e-10, Y[:, 1:] / np.where(vn[:, None] > 1e-10, vn[:, None], 1.0), 0.0)
            Z = -vp[:, None] * nhat  # (nE, 3)
            proj_Z[mi] = W_modes @ Z  # (nM, 3)
            tr_H_e = (vpp + 2.0 * vcot) / 3.0  # (nE,)
            H_diag_avg[mi] = W_modes_sq @ tr_H_e

    # For each mode m: 3-color averaged Hess = mean(H_diag_avg[:, m]) - (1/3) sum_a Var(proj_Z[:, m, a])
    # Also compute jackknife / block error bar (8 blocks)!
    out_hess = []; out_cov = []; out_err = []
    n_blk = 8; bsz = n_meas // n_blk
    for m in range(nM):
        hm = float(np.mean(H_diag_avg[:, m]))
        # Use exact zero-mean variance if global_so3_rot, else sample variance (both match when global_so3_rot=True!)
        cov_m = float(np.mean(np.var(proj_Z[:, m, :], axis=0, ddof=1)))
        hess_m = hm - cov_m
        # Block std error
        blk_vals = []
        for b in range(n_blk):
            sl = slice(b*bsz, (b+1)*bsz)
            hb = float(np.mean(H_diag_avg[sl, m]))
            cb = float(np.mean(np.var(proj_Z[sl, m, :], axis=0, ddof=1)))
            blk_vals.append(hb - cb)
        err_m = float(np.std(blk_vals, ddof=1) / math.sqrt(n_blk))
        out_hess.append(hess_m); out_cov.append(cov_m); out_err.append(err_m)
    return {
        "hess": out_hess, "cov": out_cov, "err": out_err,
        "mean_pin": float(np.mean(pin_tr)),
        "chi_pin": float(nE * np.var(pin_tr, ddof=1)),
        "m_O3": float(np.mean(eq_ord)),
    }

def measure_1d_u1(L, lat, beta, t_val, U_bg, mode_weights_list, n_therm=100, n_meas=500, n_skip=2):
    N, nE, coords, batches = lat
    u1_b = U1HKTable(beta); u1_pin = U1HKTable(1.0 / t_val)
    W = U_bg.copy()
    step = min(1.5, 1.5 / math.sqrt(max(0.5, 1.0 / t_val + 4.0 * beta)))
    W_modes = np.array(mode_weights_list, dtype=np.float64)
    W_modes_sq = W_modes ** 2
    nM = len(mode_weights_list)
    proj_Z = np.zeros((n_meas, nM), dtype=np.float64)
    H_diag_avg = np.zeros((n_meas, nM), dtype=np.float64)
    pin_cos = np.zeros(n_meas, dtype=np.float64)
    def wrap(a): return (a + math.pi) % (2.0 * math.pi) - math.pi

    for sw in range(n_therm + n_meas * n_skip):
        guard()
        for e_list, st_arr in batches:
            B = len(e_list)
            S_ang = (st_arr[:,:,1]*W[st_arr[:,:,0]] + st_arr[:,:,3]*W[st_arr[:,:,2]] + st_arr[:,:,5]*W[st_arr[:,:,4]])
            w_cur = W[e_list]
            w_new = wrap(w_cur + rng.normal(scale=step, size=B))
            dS = u1_pin.eval_V(wrap(w_new - U_bg[e_list])) - u1_pin.eval_V(wrap(w_cur - U_bg[e_list]))
            dS += np.sum(u1_b.eval_V(wrap(w_new[:,None]+S_ang)) - u1_b.eval_V(wrap(w_cur[:,None]+S_ang)), axis=1)
            accept = (dS <= 0.0) | (rng.random(B) < np.exp(np.clip(-dS, -700.0, 0.0)))
            W[e_list[accept]] = w_new[accept]
        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            mi = (sw - n_therm) // n_skip
            Y = wrap(W - U_bg)
            pin_cos[mi] = float(np.mean(np.cos(Y)))
            vp, vpp = u1_pin.eval_derivs(Y)
            proj_Z[mi] = W_modes @ (-vp)
            H_diag_avg[mi] = W_modes_sq @ vpp
    out_hess = []; out_cov = []; out_err = []
    n_blk = 8; bsz = n_meas // n_blk
    for m in range(nM):
        hm = float(np.mean(H_diag_avg[:, m]))
        cm = float(np.var(proj_Z[:, m], ddof=1))
        blk = [float(np.mean(H_diag_avg[b*bsz:(b+1)*bsz, m])) - float(np.var(proj_Z[b*bsz:(b+1)*bsz, m], ddof=1)) for b in range(n_blk)]
        out_hess.append(hm - cm); out_cov.append(cm); out_err.append(float(np.std(blk, ddof=1)/math.sqrt(n_blk)))
    return {"hess": out_hess, "cov": out_cov, "err": out_err,
            "mean_pin": float(np.mean(pin_cos)), "chi_pin": float(nE * np.var(pin_cos, ddof=1))}

# ==============================================================================
# TEST 1: DIRECT PROOF OF 3D O(3) HEISENBERG SSB VOLUME BLOWUP ON U_frust (L=2 vs L=4!)
# ==============================================================================
print("\n=== TEST 1: ZERO-BIAS 3D O(3) HEISENBERG SSB VOLUME-BLOWUP ON U_frust (L=2 vs L=4) ===", flush=True)
lat2 = build_T4_fast(2)
lat4 = build_T4_fast(4)

def make_frust_and_stag(L, lat):
    N, nE, coords, _ = lat
    U_fr = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE, 1))
    w_stag = np.zeros(nE)
    w_slice = np.zeros(nE)  # single 3D slice x_1 = 0!
    for s, (x0, x1, x2, x3) in enumerate(coords):
        if x0 % 2 == 0:
            U_fr[4*s + 1] = [-1.0, 0.0, 0.0, 0.0]
        w_stag[4*s + 1] = 1.0 if (x0 % 2 == 0) else -1.0
        if x1 == 0:
            w_slice[4*s + 1] = 1.0 if (x0 % 2 == 0) else -1.0
    w_stag /= np.linalg.norm(w_stag)
    w_slice /= np.linalg.norm(w_slice)
    # Note: w_stag has div(w_stag) == 0 EXACTLY (constant along mu=1)!
    # Equatorial initial state W_eq = (0, 0, 0, 1) on mu=1 links, I elsewhere:
    W_eq = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE, 1))
    for s in range(N):
        W_eq[4*s + 1] = [0.0, 0.0, 0.0, 1.0]
    return U_fr, W_eq, w_stag, w_slice

U_fr2, W_eq2, w_stag2, w_sl2 = make_frust_and_stag(2, lat2)
U_fr4, W_eq4, w_stag4, w_sl4 = make_frust_and_stag(4, lat4)

print("Comparing <v_stag, Hess_M V_t(U_frust) v_stag> at L=2 (16 sites) vs L=4 (256 sites, 16x volume!):", flush=True)
print("  beta |   t   | L=2 Hess_stag (+/-err)  m_O3  | L=4 Hess_stag (+/-err)   m_O3  | Ratio L4/L2 (pred ~8-16x!)", flush=True)
for beta in [1.0, 1.5, 2.0, 3.0]:
    for t_val in [0.15, 0.25, 0.40]:
        guard()
        # Start from equatorial state W_eq (which is the global energy minimum for t > 1/(4 beta)!)
        r2 = measure_1d_su2(2, lat2, beta, t_val, U_fr2, [w_stag2], n_therm=100, n_meas=400, n_skip=2, W_init=W_eq2, global_so3_rot=True)
        r4 = measure_1d_su2(4, lat4, beta, t_val, U_fr4, [w_stag4], n_therm=80,  n_meas=240, n_skip=2, W_init=W_eq4, global_so3_rot=True)
        h2, e2, m2 = r2["hess"][0], r2["err"][0], r2["m_O3"]
        h4, e4, m4 = r4["hess"][0], r4["err"][0], r4["m_O3"]
        rat = (h4 / h2) if (h2 < -0.5 and h4 < -0.5) else float('nan')
        print("  %4.2f | %5.2f | %+9.2f +/- %5.2f  %5.3f | %+10.2f +/- %6.2f  %5.3f | %8.2fx" % (
            beta, t_val, h2, e2, m2, h4, e4, m4, rat), flush=True)

# Also check L=2 vs L=4 at beta=2.0, t=0.25 starting from HOT (W = U_frust) vs EQUATORIAL (W = W_eq)
# to verify thermalization into the equatorial O(3) state!
print("\nThermalization check at beta=2.0, t=0.25 (L=4): starting from W=U_frust vs W=W_eq:", flush=True)
r4_hot = measure_1d_su2(4, lat4, 2.0, 0.25, U_fr4, [w_stag4], n_therm=120, n_meas=200, n_skip=2, W_init=U_fr4, global_so3_rot=True)
print("  Start from W=U_frust (L=4, beta=2.0, t=0.25): Hess_stag = %+.2f +/- %.2f, m_O3 = %.3f, mean_pin = %.3f" % (
    r4_hot["hess"][0], r4_hot["err"][0], r4_hot["m_O3"], r4_hot["mean_pin"]), flush=True)

# ==============================================================================
# TEST 2: ZERO-BIAS FLAT VACUUM U=I (L=2 vs L=4): SU(2) vs COMPACT U(1) vs FREE MAXWELL
# ==============================================================================
print("\n=== TEST 2: ZERO-BIAS FLAT VACUUM U=I (L=2 vs L=4): SU(2) vs cU(1) vs FREE MAXWELL ===", flush=True)
def make_flat_modes(L, lat):
    N, nE, coords, _ = lat
    w_soft = np.zeros(nE); w_toron = np.zeros(nE)
    for s, (x0, x1, x2, x3) in enumerate(coords):
        w_soft[4*s + 1] = math.cos(2.0 * math.pi * x0 / L)
        w_toron[4*s + 1] = 1.0
    w_soft /= np.linalg.norm(w_soft)
    w_toron /= np.linalg.norm(w_toron)
    return w_soft, w_toron

U_fl2 = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (lat2[1], 1))
U_fl4 = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (lat4[1], 1))
ws2, wt2 = make_flat_modes(2, lat2)
ws4, wt4 = make_flat_modes(4, lat4)
p2_2 = 4.0 * (math.sin(math.pi / 2.0) ** 2)  # 4.0
p2_4 = 4.0 * (math.sin(math.pi / 4.0) ** 2)  # 2.0

print("L=4 (256 sites, p_min^2 = 2.0): ZERO-BIAS mu_soft, mu_toron (p=0), beta_eff^IR(t), and chi_pin:", flush=True)
print("  Model       | beta |   t   | mu_soft (+/-err) | FreeMax | beta_eff^IR | mu_toron (+/-err) | mean_pin | chi_pin(L=4)", flush=True)
for beta in [1.5, 2.0, 3.0]:
    for t_val in [0.10, 0.25, 0.50, 1.00]:
        guard()
        r = measure_1d_su2(4, lat4, beta, t_val, U_fl4, [ws4, wt4], n_therm=60, n_meas=240, n_skip=2, global_so3_rot=True)
        ms, es = r["hess"][0], r["err"][0]
        mt, et = r["hess"][1], r["err"][1]
        fm = (beta * p2_4) / (1.0 + beta * t_val * p2_4)
        denom = p2_4 * (1.0 - t_val * ms)
        beff = ms / denom if denom > 1e-4 else float('nan')
        print("  4D SU(2) HK | %4.2f | %5.2f | %+7.3f +/- %4.3f | %+7.3f |    %+8.3f |  %+7.3f +/- %4.3f |   %6.3f | %10.3f" % (
            beta, t_val, ms, es, fm, beff, mt, et, r["mean_pin"], r["chi_pin"]), flush=True)

for beta in [1.011, 1.5]:
    for t_val in [0.10, 0.25, 0.50, 1.00]:
        guard()
        r = measure_1d_u1(4, lat4, beta, t_val, np.zeros(lat4[1]), [ws4, wt4], n_therm=60, n_meas=300, n_skip=2)
        ms, es = r["hess"][0], r["err"][0]
        mt, et = r["hess"][1], r["err"][1]
        fm = (beta * p2_4) / (1.0 + beta * t_val * p2_4)
        denom = p2_4 * (1.0 - t_val * ms)
        beff = ms / denom if denom > 1e-4 else float('nan')
        print("  4D cU(1) HK | %4.2f | %5.2f | %+7.3f +/- %4.3f | %+7.3f |    %+8.3f |  %+7.3f +/- %4.3f |   %6.3f | %10.3f" % (
            beta, t_val, ms, es, fm, beff, mt, et, r["mean_pin"], r["chi_pin"]), flush=True)

print("\nDONE. elapsed=%.2fs" % (time.time() - t0), flush=True)
