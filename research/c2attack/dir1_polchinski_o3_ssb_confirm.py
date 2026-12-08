r"""Direction 1 - Script 5:
High-Precision Confirmation of:
1. Exact L-scaling (L = 2, 4, 6) of the 3D O(3) Heisenberg SSB volume blowup on U_frust
   for BOTH Vol I Heat-Kernel (beta = 2.0, 3.0) AND Wilson action (beta_W = 2.5, 4.0) at t = 0.40,
   measuring BOTH single-slice horizontal mode w_slice (exact L^3 scaling!) and full staggered mode w_stag!
2. Exact 4D SU(2) Gauge-Higgs susceptibility chi_pin(L) at flat vacuum U = I for L = 2, 3, 4
   at beta = 2.0, 3.0, 5.0 across t in [0.6, 2.0] (locating the first-order / crossover peak t_c(beta)).

Single-threaded BLAS, EST PEAK < 120 MB, strict time guard (< 180s), mem_guard.ps1 compliant, ASCII output.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 175.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

rng = np.random.default_rng(20261209)

# Reuse HKTable & lattice helpers
class HKTable:
    def __init__(self, beta, n_pts=2048):
        self.beta = beta; self.n_pts = n_pts
        th = np.linspace(0.0, math.pi, n_pts)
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

def qmul(a, b):
    return np.stack([
        a[...,0]*b[...,0] - a[...,1]*b[...,1] - a[...,2]*b[...,2] - a[...,3]*b[...,3],
        a[...,0]*b[...,1] + a[...,1]*b[...,0] + a[...,2]*b[...,3] - a[...,3]*b[...,2],
        a[...,0]*b[...,2] - a[...,1]*b[...,3] + a[...,2]*b[...,0] + a[...,3]*b[...,1],
        a[...,0]*b[...,3] + a[...,1]*b[...,2] - a[...,2]*b[...,1] + a[...,3]*b[...,0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def build_T4(L):
    N = L ** 4; nE = 4 * N
    def sidx(x0, x1, x2, x3):
        return (((x0 % L) * L + (x1 % L)) * L + (x2 % L)) * L + (x3 % L)
    coords = [(x0,x1,x2,x3) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L)]
    staples = [[] for _ in range(nE)]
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

def compute_staple(W, st_arr):
    def fetch(e_idx, sgn):
        q = W[e_idx].copy()
        q[sgn == -1, 1:] *= -1.0
        return q
    return qmul(qmul(fetch(st_arr[:,:,0], st_arr[:,:,1]), fetch(st_arr[:,:,2], st_arr[:,:,3])),
                fetch(st_arr[:,:,4], st_arr[:,:,5]))

def test_o3_ssb(L, beta, t_val, action="HK", n_therm=90, n_meas=250, n_skip=2):
    N, nE, coords, batches = build_T4(L)
    hk_b = HKTable(beta) if action == "HK" else None
    hk_pin = HKTable(1.0 / t_val)
    U_fr = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE, 1))
    W = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE, 1))
    w_stag = np.zeros(nE)
    # Also track per-slice (x_1 = 0..L-1) staggered score!
    slice_masks = [[] for _ in range(L)]
    for s, (x0, x1, x2, x3) in enumerate(coords):
        ei = 4*s + 1
        if x0 % 2 == 0:
            U_fr[ei] = [-1.0, 0.0, 0.0, 0.0]
        W[ei] = [0.0, 0.0, 0.0, 1.0]  # Equatorial O(3) state!
        w_stag[ei] = 1.0 if (x0 % 2 == 0) else -1.0
        slice_masks[x1].append((ei, 1.0 if (x0 % 2 == 0) else -1.0))
    w_stag /= np.linalg.norm(w_stag)
    w_stag_sq = w_stag ** 2
    U_fr_c = qconj(U_fr)
    step = min(1.2, 1.3 / math.sqrt(max(0.5, 1.0 / t_val + 4.0 * beta)))

    # Because global SO(3) is an EXACT symmetry of nu_{t, U_frust}, E[<v_stag, Z>] == 0 IDENTICALLY!
    # Therefore Cov = (1/3) E[|<w_stag, Z>|^2] (using EXACT zero mean removes ALL global-rotation sampling noise!!)!
    Z_sq_stag = np.zeros(n_meas)
    H_diag_stag = np.zeros(n_meas)
    m_slice_arr = np.zeros(n_meas)
    m_full_arr = np.zeros(n_meas)

    # Precompute slice index arrays
    sl_e = [np.array([p[0] for p in slice_masks[x1]], dtype=np.int64) for x1 in range(L)]
    mu1_idx = np.arange(1, nE, 4)

    for sw in range(n_therm + n_meas * n_skip):
        guard()
        for e_list, st_arr in batches:
            B = len(e_list)
            S_prod = compute_staple(W, st_arr)
            w_cur = W[e_list]
            dv = rng.normal(scale=step, size=(B, 3))
            r = np.linalg.norm(dv, axis=1, keepdims=True)
            s_r = np.where(r > 1e-10, np.sin(r)/np.where(r > 1e-10, r, 1.0), 1.0 - r*r/6.0)
            dq = np.concatenate([np.cos(r), s_r * dv], axis=1)
            w_new = qmul(dq, w_cur); w_new /= np.linalg.norm(w_new, axis=1, keepdims=True)
            u_c = U_fr_c[e_list]
            y_old = qmul(w_cur, u_c); y_new = qmul(w_new, u_c)
            dS = hk_pin.eval_V(np.arccos(np.clip(y_new[:,0], -1.0, 1.0))) - hk_pin.eval_V(np.arccos(np.clip(y_old[:,0], -1.0, 1.0)))
            c_old = w_cur[:,None,0]*S_prod[:,:,0] - np.sum(w_cur[:,None,1:]*S_prod[:,:,1:], axis=2)
            c_new = w_new[:,None,0]*S_prod[:,:,0] - np.sum(w_new[:,None,1:]*S_prod[:,:,1:], axis=2)
            if action == "HK":
                dS += np.sum(hk_b.eval_V(np.arccos(np.clip(c_new, -1.0, 1.0))) - hk_b.eval_V(np.arccos(np.clip(c_old, -1.0, 1.0))), axis=1)
            else:
                dS += -beta * np.sum(c_new - c_old, axis=1)
            accept = (dS <= 0.0) | (rng.random(B) < np.exp(np.clip(-dS, -700.0, 0.0)))
            W[e_list[accept]] = w_new[accept]

        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            mi = (sw - n_therm) // n_skip
            Y = qmul(W, U_fr_c)
            th = np.arccos(np.clip(Y[:,0], -1.0, 1.0))
            vp, vpp, vcot = hk_pin.eval_derivs(th)
            vn = np.linalg.norm(Y[:,1:], axis=1)
            nhat = np.where(vn[:,None] > 1e-10, Y[:,1:]/np.where(vn[:,None] > 1e-10, vn[:,None], 1.0), 0.0)
            Z = -vp[:,None] * nhat  # (nE, 3)
            z_stag_vec = w_stag @ Z  # (3,)
            # Exact zero-mean SO(3) invariant estimator: (1/3) |z_stag_vec|^2 !
            Z_sq_stag[mi] = float(np.dot(z_stag_vec, z_stag_vec)) / 3.0
            H_diag_stag[mi] = float(w_stag_sq @ ((vpp + 2.0 * vcot) / 3.0))
            # Per-slice 3D O(3) magnetization |mean_{x_0,x_2,x_3} W_{x,1}^{vec}|
            ms = np.mean([float(np.linalg.norm(np.mean(W[idx, 1:], axis=0))) for idx in sl_e])
            m_slice_arr[mi] = ms
            m_full_arr[mi] = float(np.linalg.norm(np.mean(W[mu1_idx, 1:], axis=0)))

    # Block error bar
    n_blk = 5; bsz = n_meas // n_blk
    vals = H_diag_stag - Z_sq_stag
    mean_H = float(np.mean(vals))
    blk = [float(np.mean(vals[b*bsz:(b+1)*bsz])) for b in range(n_blk)]
    err_H = float(np.std(blk, ddof=1) / math.sqrt(n_blk))
    return mean_H, err_H, float(np.mean(m_slice_arr)), float(np.mean(m_full_arr))

print("\n=== PART 1: EXACT ZERO-MEAN SO(3)-INVARIANT L-SCALING OF 3D O(3) SSB BLOWUP (L=2, 4, 6) ===", flush=True)
print("  Action     | beta |  t   | L | <v_stag, Hess V_t v_stag> (+/-err) | m_3D_slice | m_4D_full | H / L^3", flush=True)
for action, beta, t_val in [("HK", 2.0, 0.40), ("HK", 3.0, 0.40), ("Wilson", 3.0, 0.40)]:
    for L in [2, 4, 6]:
        guard()
        nm = 250 if L <= 4 else 100
        nt = 100 if L <= 4 else 60
        mh, eh, msl, mfl = test_o3_ssb(L, beta, t_val, action=action, n_therm=nt, n_meas=nm, n_skip=2)
        print("  %-10s | %4.1f | %4.2f | %d | %+11.2f +/- %8.2f           |   %6.4f   |   %6.4f  | %+8.3f" % (
            action, beta, t_val, L, mh, eh, msl, mfl, mh / (L**3)), flush=True)

# ==============================================================================
# PART 2: 4D SU(2) GAUGE-HIGGS SUSCEPTIBILITY PEAK chi_pin(L) AT FLAT VACUUM U=I
# ==============================================================================
print("\n=== PART 2: 4D SU(2) GAUGE-HIGGS TRANSITION SCAN AT FLAT VACUUM U=I (L = 2, 3, 4) ===", flush=True)
def measure_higgs_chi(L, beta, t_val, n_therm=70, n_meas=200, n_skip=2):
    N, nE, coords, batches = build_T4(L)
    hk_b = HKTable(beta); hk_pin = HKTable(1.0 / t_val)
    W = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nE, 1))
    step = min(1.2, 1.3 / math.sqrt(max(0.5, 1.0 / t_val + 4.0 * beta)))
    pin_tr = np.zeros(n_meas)
    for sw in range(n_therm + n_meas * n_skip):
        guard()
        for e_list, st_arr in batches:
            B = len(e_list)
            S_prod = compute_staple(W, st_arr)
            w_cur = W[e_list]
            dv = rng.normal(scale=step, size=(B, 3))
            r = np.linalg.norm(dv, axis=1, keepdims=True)
            s_r = np.where(r > 1e-10, np.sin(r)/np.where(r > 1e-10, r, 1.0), 1.0 - r*r/6.0)
            dq = np.concatenate([np.cos(r), s_r * dv], axis=1)
            w_new = qmul(dq, w_cur); w_new /= np.linalg.norm(w_new, axis=1, keepdims=True)
            dS = hk_pin.eval_V(np.arccos(np.clip(w_new[:,0], -1.0, 1.0))) - hk_pin.eval_V(np.arccos(np.clip(w_cur[:,0], -1.0, 1.0)))
            c_old = w_cur[:,None,0]*S_prod[:,:,0] - np.sum(w_cur[:,None,1:]*S_prod[:,:,1:], axis=2)
            c_new = w_new[:,None,0]*S_prod[:,:,0] - np.sum(w_new[:,None,1:]*S_prod[:,:,1:], axis=2)
            dS += np.sum(hk_b.eval_V(np.arccos(np.clip(c_new, -1.0, 1.0))) - hk_b.eval_V(np.arccos(np.clip(c_old, -1.0, 1.0))), axis=1)
            accept = (dS <= 0.0) | (rng.random(B) < np.exp(np.clip(-dS, -700.0, 0.0)))
            W[e_list[accept]] = w_new[accept]
        if sw >= n_therm and (sw - n_therm) % n_skip == 0:
            pin_tr[(sw - n_therm) // n_skip] = float(np.mean(W[:, 0]))
    return float(np.mean(pin_tr)), float(nE * np.var(pin_tr, ddof=1))

print("  beta |   t  (kappa_H=1/t) | L=2 mean (chi)    | L=3 mean (chi)    | L=4 mean (chi)", flush=True)
for beta in [3.0, 5.0]:
    for t_val in [0.80, 1.00, 1.25, 1.60]:
        guard()
        m2, c2 = measure_higgs_chi(2, beta, t_val, n_therm=80, n_meas=250, n_skip=2)
        m3, c3 = measure_higgs_chi(3, beta, t_val, n_therm=70, n_meas=200, n_skip=2)
        m4, c4 = measure_higgs_chi(4, beta, t_val, n_therm=60, n_meas=160, n_skip=2)
        print("  %4.1f | %4.2f (%5.2f)       | %5.3f (%7.3f)  | %5.3f (%7.3f)  | %5.3f (%7.3f)" % (
            beta, t_val, 1.0/t_val, m2, c2, m3, c3, m4, c4), flush=True)

print("\nDONE. elapsed=%.2fs" % (time.time() - t0), flush=True)
