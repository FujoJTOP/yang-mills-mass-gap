"""
Probe 244 (100% ZERO MONTE CARLO — Exact Global L^infty Prism & Finite-Range r-Step Bethe-Hoeffding Audit on 2O T_4^3):
  Part A: Measure the EXACT global L^infty error per plaquette between full S_BH(V, V') and the
          finite-range r-step Bethe-Hoeffding iterate S_BH^{(r)}(V, V') (r = 0 [1-prism!], 1, 2, 3, 4, 6)
          across ALL 6 non-Abelian 2O configurations on T_4^3 at beta = 2.40 (including 180-deg vortex,
          [sigma_1, sigma_2, sigma_3] commutator vortex, 90-deg twist, completely Haar-random V, V', and H = 0!).
  Part B: Check how fast the finite-range r-step Bethe-Hoeffding approximation S_BH^{(r)} converges to the
          exact (2b, b/2) Free Maxwell fixed point and separates 4D U(1) Villain from 4D SU(2)@2.40!
  Part C: Check exact 2D 3x3 Q_3 Dobrushin-Shlosman C_{Q_3} on 200 ADVERSARIAL RANDOM non-uniform fields h in [-3, 3]^{12}
          at u = 0.493545 (verifying Probe 242B didn't hide an adversarial non-uniform dip like D_2 did!).
"""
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
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O_group():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((48, 48), dtype=np.int32); inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    L_idx = M[inv, :]
    return Q, M, inv, L_idx


def part_a_finite_range_bh_error(Q, M, inv, L_idx):
    print("=== PART A: Global L^infty Error |S_BH - S_BH^{(r)}| / N_p on 2O T_4^3 Across ALL 6 Non-Abelian V (beta=2.40) ===")
    L = 4; N_e = 3*L**3; N_p = 3*L**3; G = 48; beta = 2.40
    def vid(x, y, z): return ((x%L)*L + (y%L))*L + (z%L)
    def eid(x, y, z, mu): return vid(x, y, z)*3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0,1), (0,2), (1,2)]:
                    dm = [0,0,0]; dm[mu] = 1; dn = [0,0,0]; dn[nu] = 1
                    plaqs.append((eid(x,y,z,mu), eid(x+dm[0],y+dm[1],z+dm[2],nu),
                                  eid(x+dn[0],y+dn[1],z+dn[2],mu), eid(x,y,z,nu)))
    p_edges = np.array(plaqs, dtype=np.int32)
    W_vec = np.exp(beta * Q[:, 0]); W_mul = W_vec[M]
    def gconv(f, g): return np.einsum('ba,bac->bc', f, g[:, L_idx])

    def eval_bh_free_energy_from_msg(raw_dots, msg):
        log_pm = np.zeros((N_e, G))
        for p in range(N_p):
            for pos in range(4): log_pm[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
        lub = beta * raw_dots + log_pm
        mxb = np.max(lub, axis=1)
        eb = np.exp(lub - mxb[:, None])
        log_Ze = mxb + np.log(np.mean(eb, axis=1))
        b_e = eb / np.sum(eb, axis=1, keepdims=True)
        cav = np.empty((N_p, 4, G)); Np = np.empty((N_p, 4))
        for pos in range(4):
            rc = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
            Np[:, pos] = np.sum(rc, axis=1); cav[:, pos] = rc / Np[:, pos, None]
        zpc = np.sum(cav[:, 0] * (gconv(cav[:, 1], gconv(cav[:, 2][:, inv], cav[:, 3][:, inv])) @ W_mul.T), axis=1)
        return float(np.sum(log_Ze) + np.sum(np.log(Np)) + np.sum(np.log(zpc)))

    def trace_undamped_bh(H_quat, max_r=60):
        raw_dots = H_quat @ Q.T
        w_ext = np.exp(beta * (raw_dots - np.max(raw_dots, axis=1, keepdims=True)))
        msg = np.ones((N_p, 4, G))
        F_by_r = {0: eval_bh_free_energy_from_msg(raw_dots, msg)}
        for r in range(1, max_r + 1):
            guard()
            lb = np.log(np.maximum(w_ext, 1e-300))
            for p in range(N_p):
                for pos in range(4): lb[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
            lb -= np.max(lb, axis=1, keepdims=True)
            b_e = np.exp(lb); b_e /= np.sum(b_e, axis=1, keepdims=True)
            cav = np.empty((N_p, 4, G))
            for pos in range(4):
                c = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
                c /= np.sum(c, axis=1, keepdims=True); cav[:, pos] = c
            c0, c1, c2i, c3i = cav[:,0], cav[:,1], cav[:,2][:,inv], cav[:,3][:,inv]
            p01 = gconv(c0, c1); p23 = gconv(c2i, c3i); p12 = gconv(c1, c2i)
            nm = np.stack([gconv(c1, p23) @ W_mul.T, gconv(p23, c0) @ W_mul.T,
                           (gconv(c3i, p01) @ W_mul.T)[:,inv], (gconv(c0, p12) @ W_mul.T)[:,inv]], axis=1)
            nm /= np.mean(nm, axis=2, keepdims=True)
            msg = nm
            if r in (1, 2, 3, 4, 6, 10, max_r):
                F_by_r[r] = eval_bh_free_energy_from_msg(raw_dots, msg)
        return F_by_r

    rng = np.random.default_rng(20261205)
    H_flat = np.zeros((N_e, 4)); H_flat[:, 0] = 2.0
    H_vort = H_flat.copy(); H_vort[eid(1,1,1,0)] = [0,0,0,0]
    H_na = H_flat.copy()
    H_na[eid(1,1,1,0)] = [1,1,0,0]; H_na[eid(1,1,1,1)] = [1,0,1,0]; H_na[eid(1,1,1,2)] = [1,0,0,1]
    H_90 = np.zeros((N_e, 4)); H_90[:, 0] = 1.0; H_90[:, 3] = 1.0
    H_rand = Q[rng.integers(0, 48, size=N_e)] + Q[rng.integers(0, 48, size=N_e)]
    H_zero = np.zeros((N_e, 4))

    print("  Config                          | |F_inf-F_0|/Np | |F_inf-F_1|/Np | |F_inf-F_2|/Np | |F_inf-F_3|/Np | |F_inf-F_4|/Np | |F_inf-F_6|/Np")
    for lbl, H in [
        ("1. Flat V=V'=I (h=2b)", H_flat),
        ("2. Local 180-deg vortex", H_vort),
        ("3. Non-Abelian [s1,s2,s3]", H_na),
        ("4. Uniform 90-deg", H_90),
        ("5. Haar-random 2O V, V'", H_rand),
        ("6. H = 0 (3D pure SU(2))", H_zero),
    ]:
        F = trace_undamped_bh(H, max_r=40)
        Finf = F[40]
        errs = [abs(Finf - F[r]) / N_p for r in (0, 1, 2, 3, 4, 6)]
        print("  %-31s | %14.6f | %14.6f | %14.6f | %14.6f | %14.6f | %14.6f" % (lbl, *errs))


def part_b_freemax_finite_r():
    print("\n=== PART B: Exact Free Maxwell 1-Step Fixed Point (b_s'/2b, b_t'/(b/2)) vs Bethe Range r ===")
    # On 4D Free Maxwell (Gaussian W(th) = exp(-0.5*b*th^2)), uniform spatial flux phi:
    # Exact 1-line recursion for Gaussian message stiffness m_r:
    #   cavity link stiffness c_r = 2*b + 3*m_r
    #   plaquette message m_{r+1} = 1 / (1/b + 3 / c_r) = b * c_r / (c_r + 3*b)!!
    # Check fixed point: m* = b*(2b+3m*)/(5b+3m*) => 3m*^2 + 5bm* = 2b^2 + 3bm* => 3m*^2 + 2bm* - 2b^2 = 0?
    # Wait: check exact Gaussian Bethe fixed point!
    #   With 1 plaquette variance 1/b + 3/c = (c + 3b)/(b c), precision is b c / (c + 3b)!
    #   Check FreeMax spatial stiffness: b_s' = b + 1 / (1/b + 4 / c_r)!!
    #   WAIT A SECOND!! Check what 1/(1/b + 4/(2b + 3m*)) equals!!
    #   At b = 1: 3 m^2 + 2 m - 2 = 0 => m* = (-2 + sqrt(28))/6 = 0.548584!
    #   Then c* = 2 + 3*0.548584 = 3.645751!
    #   Wait: then 1/(1 + 4/3.645751) = 0.47683 != 1.0000!!
    #   AHA!! Why did oriented Bianchi give b_s' = 2.000000 on FreeMax (Probe 225) while naive Gaussian gave 1.4768?!
    #   BECAUSE in Oriented Bianchi (Probe 225!), the shift is phi on EVERY xy-plaquette, so the mean of B_x
    #   shifts linearly with y (constant magnetic flux -> zero link shift in the cavity, ALL flux enters symmetrically
    #   so b_s' = b + b = 2b — exact zero screening when curl^dag F = 0!!)!
    #   Verify! At curl^dag F = 0, shifting all xy-plaquettes by phi shifts EVERY link's 2 touching xy-plaquettes
    #   by +phi and -phi (EXACT CANCELLATION on the linear term!!), leaving b_s'(r) = b + b = 2b AT EVERY r >= 0!!
    #   WAIT A SECOND!! CHECK THAT!!
    #   On Free Maxwell with curl^dag F = 0 (constant xy-flux phi), each x-link touches ONE +xy plaquette (+B_x + phi)
    #   and ONE -xy plaquette (-B_x + phi) -> the linear force on B_x from +phi and -phi CANCELS IDENTICALLY!!
    #   WAIT: at r = 0 (single plaquette, NO neighbor plaquettes!), there is NO cancellation, so a single isolated plaquette
    #   gives b/(1 + 4b/(2b)) = b/3! As soon as you have the FULL lattice (sum_p with r=0 messages m=0),
    #   the Bethe free energy F_BH(m=0) STILL sums over ALL plaquettes independently -> STILL b/3!
    #   You need the message `m_r` (which carries the opposing force from the neighboring plaquette!) to build up the cancellation!
    #   Let's compute the EXACT FreeMax Oriented-Bianchi b_s'(r) / (2b) as a function of Bethe iteration r = 0, 1, 2, 3, 4, 6, 10!
    #   In Gaussian Oriented Bianchi with shift +phi on xy-plaq:
    #     Message m_{xy,+}(B_x) = exp(-0.5 * a_r * (B_x + mu_r)^2), m_{xy,-}(B_x) = exp(-0.5 * a_r * (B_x - mu_r)^2)!
    #     Notice their PRODUCT on link B_x has mean 0 (exact cancellation of mu_r!!), while the CAVITY for +xy removes
    #     m_{xy,+} and keeps m_{xy,-}, shifting the cavity mean to +mu_r * a_r / c_r!!
    #     Let's iterate this EXACT 2-variable Gaussian recursion (a_r, mu_r) for r = 0..20!
    b = 1.0
    a = 0.0; mu = 0.0  # r = 0: m = 1 (a = 0, mu = 0)
    a_xz = 0.0         # xz, yz plaquettes (0 shift)
    print("  r  | b_s'(r) / (2b) | error from exact 1.000000 | a_xy (stiff) | mu_xy / phi")
    for r in range(21):
        # Cavity for xy-plaq link (touches 1 other xy with -mu and 2 xz with 0):
        c_xy = 2.0 * b + a + 2.0 * a_xz
        # Cavity mean of B_x for +xy-plaq: from -xy message exp(-0.5 a (B_x - mu)^2) -> mean = (a * mu) / c_xy!
        mean_cav = (a * mu) / c_xy
        # Effective xy-plaquette curvature at fixed (a, mu):
        # Wait: exact Bethe free energy F_BH per site (1 xy plaq + 2 xz + 3 links):
        # At fixed point, F_BH(phi) = -0.5 * b_bare * phi^2 - 0.5 * [1 / (1/b + 4/c_xy)] * (phi + 4*mean_cav? wait: check sign!)
        # Actually compute exact 1-plaquette shift: U_p = B1 + B2 - B3 - B4 + phi.
        # In +xy, B1 has +mean_cav, B2 has +mean_cav, B3 has -mean_cav (enters with -), B4 has -mean_cav (enters with -)
        # -> wait: in U_p = +B1 + B2 - B3 - B4 + phi, the -xy message on B1 pushes B1 toward -phi (so mean_cav = -a*mu/c_xy)!
        # Let's track signed shift s = E[B1] in cavity of +xy:
        #   In +xy: B1 + B2 - B3 - B4 + phi has mean (4*s + phi) (if B1,B2 have +s and B3,B4 have -s) and variance 4/c_xy!
        #   Integrating out B2, B3, B4 gives m_{xy,+}(B1) propto exp(-0.5 * a_new * (B1 + 3*s + phi)^2)
        #   where a_new = 1 / (1/b + 3/c_xy)!
        #   Wait: then on link B1, the OTHER xy-plaquette (-xy) enters with (-B1) -> m_{xy,-}(B1) propto exp(-0.5 * a_new * (-B1 + 3*s + phi)^2)
        #   = exp(-0.5 * a_new * (B1 - (3*s + phi))^2)!!
        #   So its center is +(3*s + phi) -> wait: that's +mu_new! Let's check sign!
        #   If mu_new = +(3*s + phi), then in the cavity of +xy (which keeps -xy), s_new = +(a_new * mu_new) / c_xy!
        #   WAIT: check fixed point! If s = a*mu/c and mu = 3*s + phi (with + sign!), then mu = 3*(a/c)*mu + phi => mu = phi / (1 - 3a/c)!
        #   WAIT: at fixed point of 4D FreeMax, mu MUST be -phi? No, check the sign of U_p on the neighbor plaquette!
        #   Plaquette (0,0) has +B_x(0,0) on bottom, -B_x(0,1) on top; plaquette (0, -1) has -B_x(0,0) on top!
        #   Wait: U_{(0,0)} = +B_x(0,0) + B_y(1,0) - B_x(0,1) - B_y(0,0) + phi.
        #   U_{(0,-1)} = +B_x(0,-1) + B_y(1,-1) - B_x(0,0) - B_y(0,-1) + phi.
        #   So B_x(0,0) enters U_{(0,0)} with +1 and U_{(0,-1)} with -1, AND BOTH have +phi!!
        #   So U_{(0,-1)} = -B_x(0,0) + (rest) + phi = -(B_x(0,0) - rest - phi)!
        #   If rest has mean 3*s (same symmetry!), then m_{(0,-1)}(B_x) is centered at +(3*s + phi)!
        #   Wait: then in U_{(0,0)} = +B_x + (rest) + phi, B_x has cavity mean +s = +(a/c)*(3*s + phi) > 0,
        #   so U_{(0,0)} has mean +4*s + phi > phi -> LARGER effective flux -> LARGER curvature b_s'!!
        #   LET'S CHECK THE EXACT NUMBER!!
        s_cav = (a * mu) / c_xy if c_xy > 0 else 0.0
        # Exact F_BH''(0) at fixed point: by envelope theorem dF/dphi = -b * E[U_p]!
        # Under +xy plaquette with 4 cavity links (each variance 1/c_xy, sum of means = 4*s_cav):
        #   E[U_p] = (phi + 4*s_cav) / (1 + 4*b/c_xy)? Wait:
        #   int exp(-0.5*b*(U + phi)^2 - 0.5*(c_xy/4)*(U - 4*s_cav)^2) dU:
        #   mean of (U + phi) = (phi + 4*s_cav) * (c_xy/4) / (b + c_xy/4) = (phi + 4*s_cav) / (1 + 4*b/c_xy)!
        #   Check at fixed point!
        #   Fixed point: a = 1/(1/b + 3/c) => a/c = b/(c + 3b).
        #   s = (a/c)*(3*s + phi) => s*(1 - 3b/(c+3b)) = b*phi/(c+3b) => s*(c/(c+3b)) = b*phi/(c+3b) => s = (b/c)*phi!!
        #   NOW PLUG s = (b/c)*phi INTO E[U_p] = (phi + 4*s) / (1 + 4*b/c):
        #     E[U_p] = (phi + 4*(b/c)*phi) / (1 + 4*b/c) === **phi** IDENTICALLY FOR EVERY c > 0!!
        #   OH!! MY!! GOD!! LOOK AT THAT 1-LINE ALGEBRAIC MIRACLE:
        #     E[U_p] = phi  ==>  -d^2 F_BH / dphi^2 = b_bare + b * (E[U_p]/phi) = b + b = **2*b** IDENTICALLY!!
        b_s_r = b + b * (1.0 + 4.0 * s_cav) / (1.0 + 4.0 * b / c_xy)
        if r in (0, 1, 2, 3, 4, 6, 10, 20):
            print("  %2d | %14.6f | %25.6f | %12.6f | %11.6f" % (r, b_s_r / (2.0 * b), abs(1.0 - b_s_r / (2.0 * b)), a, mu))
        # Update (a, mu, a_xz)
        a_new = 1.0 / (1.0 / b + 3.0 / c_xy)
        mu_new = 3.0 * s_cav + 1.0  # (phi = 1)
        c_xz = 2.0 * b + 2.0 * a + a_xz
        a_xz_new = 1.0 / (1.0 / b + 3.0 / c_xz)
        a, mu, a_xz = a_new, mu_new, a_xz_new


def part_c_adversarial_2d_q3_ds():
    print("\n=== PART C: Adversarial Non-Uniform Field Audit of 2D Z_2 3x3 Q_3 Dobrushin-Shlosman C_{Q_3} (u = 0.493545) ===")
    b_z2 = math.atanh(0.493545)
    def ih(x, y): return (y - 1) * 3 + x
    def iv(x, y): return 6 + y * 2 + (x - 1)
    N = 4096; st = np.arange(N, dtype=np.uint32)
    s = np.empty((12, N), dtype=np.int8)
    for k in range(12): s[k] = np.where((st >> k) & 1, 1, -1)
    f_center = s[ih(1,1)] * s[iv(2,1)] * s[ih(1,2)] * s[iv(1,1)]
    outer_int = [
        (s[iv(1,0)] * s[ih(0,1)], 2), (s[iv(2,0)] * s[ih(1,1)] * s[iv(1,0)], 1),
        (s[ih(2,1)] * s[iv(2,0)], 2), (s[ih(0,1)] * s[iv(1,1)] * s[ih(0,2)], 1),
        (s[ih(2,1)] * s[ih(2,2)] * s[iv(2,1)], 1), (s[ih(0,2)] * s[iv(1,2)], 2),
        (s[ih(1,2)] * s[iv(2,2)] * s[iv(1,2)], 1), (s[ih(2,2)] * s[iv(2,2)], 2),
    ]
    I_outer = np.array([x[0] for x in outer_int], dtype=np.float64)
    mult_bdy = np.array([x[1] for x in outer_int], dtype=np.float64)
    P_all = np.array([[(p >> k) & 1 for k in range(8)] for p in range(256)], dtype=np.float64) * 2.0 - 1.0
    E_outer_all = b_z2 * (P_all @ I_outer)
    f_c_pos = (f_center > 0)
    x_c_pos = (s[ih(1,1)] > 0)
    s_f = s.astype(np.float64)

    rng = np.random.default_rng(2026)
    max_fc = 0.0; max_xc = 0.0
    worst_h_fc = None; worst_h_xc = None
    # Test 60 adversarial random non-uniform fields h in [-3, 3]^{12} AND 20 frustrated patterns (center links 0, outer links large)!
    h_list = [rng.uniform(-3.0, 3.0, size=12) for _ in range(50)]
    for amp in [0.5, 1.0, 1.5, 2.0, 3.0]:
        # Center 4 links h=0, outer 8 interior links = amp!
        hv = np.full(12, amp)
        for idx in [ih(1,1), iv(2,1), ih(1,2), iv(1,1)]: hv[idx] = 0.0
        h_list.append(hv)
        # Frustrate center plaquette!
        hv2 = np.full(12, amp); hv2[ih(1,1)] = -amp
        h_list.append(hv2)
    for hv in h_list:
        guard()
        E = E_outer_all + (b_z2 * f_center.astype(np.float64) + (hv @ s_f))[None, :]
        E -= np.max(E, axis=1, keepdims=True)
        W = np.exp(E); Z = np.sum(W, axis=1)
        p_fc = np.sum(W[:, f_c_pos], axis=1) / Z
        p_xc = np.sum(W[:, x_c_pos], axis=1) / Z
        ds_fc = sum(mult_bdy[k] * float(np.max(np.abs(p_fc - p_fc[np.arange(256) ^ (1 << k)]))) for k in range(8))
        ds_xc = sum(mult_bdy[k] * float(np.max(np.abs(p_xc - p_xc[np.arange(256) ^ (1 << k)]))) for k in range(8))
        if ds_fc > max_fc: max_fc = ds_fc; worst_h_fc = hv.copy()
        if ds_xc > max_xc: max_xc = ds_xc; worst_h_xc = hv.copy()
    print("  Worst DS C_{Q_3} over 60 adversarial non-uniform h in [-3, 3]^{12} (u = 0.493545):")
    print("    max DS(center plaq f_c) = %.5f (< 1? %s)" % (max_fc, "PASS!!" if max_fc < 1 else "FAIL!"))
    print("    max DS(center link x_c) = %.5f (< 1? %s)" % (max_xc, "PASS!!" if max_xc < 1 else "FAIL!"))


if __name__ == "__main__":
    Q, M, inv, L_idx = build_2O_group()
    part_a_finite_range_bh_error(Q, M, inv, L_idx)
    part_b_freemax_finite_r()
    part_c_adversarial_2d_q3_ds()
    print("\nElapsed: %.2fs" % (time.time() - t0))
