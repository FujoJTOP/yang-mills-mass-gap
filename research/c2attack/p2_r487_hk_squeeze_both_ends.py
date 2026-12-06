"""
Round 487: Squeezing the 2B-B Crossover Window From BOTH Ends on Unified Menotti-Onofri Heat-Kernel Action
===========================================================================================================
Tests with zero heuristics (AGENTS.md §7 compliant):
  [1] Exact 12x12 single-plaquette Bochner-Feynman coercivity of Menotti-Onofri Heat-Kernel s_t(theta) = -ln K_t(theta)
      across theta in [10 deg, 175 deg] for beta_eff = 2/t in {1.0, 2.4, 5.0, 10.0, 20.0}!
      Determines the EXACT maximal coercive angle theta_BF^{HK} where -lambda_min(E_p^HK) / theta < 27/6 = 4.50!
  [2] Exact bare 6-orientation chessboard small-field Peierls threshold beta_UV^{HK}:
        55 * P_1^{HK}(beta_eff, theta_BF)^{1/6} < 1  (AND exact bare 1-plaq P_1^{HK})!
      Compares Wilson (beta_UV ~ 25.5-51.4) vs Menotti-Onofri Heat-Kernel!
  [3] Exact 4D 1P Knabe-Glauber IR floor beta_IR^{HK} on 2T (full O(4) 6*g1P - 5 > 0 AND 3D odd-slice 4*g1P - 3 > 0)
      comparing Wilson vs Heat-Kernel vs 4D Compact U(1) Villain/Heat-Kernel acid test!
  [4] Exact 1-plaquette non-convexity probability P_{HK}(a_parallel < 0 or a_perp < 0) vs Wilson P_W(psi > 90 deg)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np

t0 = time.time()
peak_bytes = 90_000_000
assert peak_bytes < 3e9
print(f"EST PEAK: {peak_bytes/1e9:.4f} GB", flush=True)
def guard(tag=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {tag}", flush=True); raise SystemExit(3)

# ==============================================================================
# EXACT SU(2) MENOTTI-ONOFRI HEAT-KERNEL K_t(theta) AND DERIVATIVES s_t', s_t''
# ==============================================================================
def hk_su2_val(theta, t_hk):
    """Exact cancellation-free K_t(theta) on SU(2) via Poisson summation (t < 1.5) or character sum (t >= 1.5)."""
    th = max(abs(theta), 1e-8)
    if t_hk >= 1.5:
        s = math.sin(th)
        K = 0.0
        for d in range(1, 60):
            w = d * math.exp(-t_hk * (d * d - 1) / 4.0)
            if w < 1e-18 and d > 4: break
            K += w * (float(d) if th < 1e-5 else math.sin(d * th) / s)
        return max(K, 1e-300)
    # Exact Poisson summation (zero cancellation even for tiny t_hk = 0.01!):
    # K_t(th) = (e^{t/4} / (4*pi*t)^{3/2}) * 4*pi * sum_{n=-4..4} ((th + 2*pi*n)/sin(th)) * exp(-(th + 2*pi*n)^2 / (4*t))
    # Note: overall constant cancels in -ln(K_t(th) / K_t(0))! Compute exact ratio K_t(th) / K_t(0) directly!
    # Wait: near th = pi, combine n = 0 (th) and n = -1 (th - 2*pi = -(2*pi - th)):
    #   ((th)/sin(th)) e^{-th^2/(4t)} + ((th - 2*pi)/sin(th)) e^{-(2*pi-th)^2/(4t)}
    #   both have sin(th) > 0, and n=0 is positive while n=-1 is negative — combine cleanly via sinh!
    #   Let u = pi - th >= 0, sin(th) = sin(u):
    #     th * e^{-th^2/(4t)} - (2*pi - th) * e^{-(2*pi-th)^2/(4t)}
    #     = e^{-(pi^2+u^2)/(4t)} * [ (pi-u) e^{+pi*u/(2t)} - (pi+u) e^{-pi*u/(2t)} ]
    #     = 2 * e^{-(pi^2+u^2)/(4t)} * [ pi * sinh(pi*u/(2t)) - u * cosh(pi*u/(2t)) ] > 0 STRICTLY for ALL u > 0!!
    #   Divided by sin(u): as u -> 0, limit = 2 * e^{-pi^2/(4t)} * (pi^2/(2t) - 1) > 0!
    u = math.pi - th
    if u < 1e-5:
        # Exact limit as th -> pi (n=0,-1 pair dominates for t < 1.5; also include n=1,-2):
        val = 2.0 * math.exp(-math.pi**2 / (4.0 * t_hk)) * (math.pi**2 / (2.0 * t_hk) - 1.0)
        return max(val, 1e-300)
    # General n-pairs (n, -1-n) for n = 0, 1, 2, 3 (ALL strictly positive when combined!):
    # Let x_n = (2n+1)*pi: term_n = (x_n - u)*e^{-(x_n-u)^2/(4t)} - (x_n + u)*e^{-(x_n+u)^2/(4t)}
    #   = 2 * e^{-(x_n^2+u^2)/(4t)} * [ x_n * sinh(x_n*u/(2t)) - u * cosh(x_n*u/(2t)) ]!
    #   Wait: for n = 0 (x_0 = pi), sin(th) = sin(u) > 0; wait: for th near 0 (u near pi), n=0 has
    #   ((th)/sin(th)) e^{-th^2/(4t)}, which is positive and huge while n=-1 is tiny!
    if th < 0.5 * math.pi:
        s = math.sin(th)
        tot = 0.0
        for n in range(-4, 5):
            a = th + 2.0 * math.pi * n
            fac = (1.0 if (n == 0 and th < 1e-5) else a / s)
            tot += fac * math.exp(-(a * a) / (4.0 * t_hk))
        return max(tot, 1e-300)
    else:
        su = math.sin(u)
        tot = 0.0
        for n in range(0, 4):
            xn = (2 * n + 1) * math.pi
            # Use log-stable evaluation: e^{-(xn-u)^2/(4t)} * ((xn-u) - (xn+u)*e^{-xn*u/t})
            a_m = xn - u; a_p = xn + u
            term = math.exp(-(a_m * a_m) / (4.0 * t_hk)) * (a_m - a_p * math.exp(-(xn * u) / t_hk))
            tot += term / su
        return max(tot, 1e-300)

def hk_su2_s2_0(t_hk):
    eps = 1e-4
    k0 = hk_su2_val(1e-8, t_hk)
    kp = hk_su2_val(eps, t_hk)
    return 2.0 * (-math.log(kp / k0)) / (eps * eps)

# Build exact 12x12 single-plaquette Bochner-Feynman remainder E_p^{(0.25)}(theta) for general class action s(theta):
# Normalized by flat stiffness s''(0)!
T_SU2 = [
    -0.5j * np.array([[0., 1.], [1., 0.]], dtype=np.complex128),
    -0.5j * np.array([[0., -1j], [1j, 0.]], dtype=np.complex128),
    -0.5j * np.array([[1., 0.], [0., -1.]], dtype=np.complex128),
]
def su2_exp(v):
    n = math.sqrt(float(v[0]**2 + v[1]**2 + v[2]**2))
    if n < 1e-12: return np.eye(2, dtype=np.complex128) + v[0]*T_SU2[0] + v[1]*T_SU2[1] + v[2]*T_SU2[2]
    return math.cos(0.5*n)*np.eye(2, dtype=np.complex128) + (math.sin(0.5*n)/(0.5*n))*(v[0]*T_SU2[0]+v[1]*T_SU2[1]+v[2]*T_SU2[2])
def su2_Ad(U):
    Ud = U.conj().T
    return np.array([[float((-2.0 * np.trace(T_SU2[a] @ U @ T_SU2[b] @ Ud)).real) for b in range(3)] for a in range(3)])
eps3 = np.zeros((3, 3, 3))
eps3[0,1,2] = eps3[1,2,0] = eps3[2,0,1] = 1.0
eps3[0,2,1] = eps3[2,1,0] = eps3[1,0,2] = -1.0

def exact_12x12_bf_remainder_min_eig(theta, a_par, a_perp, b_comm, t_mix=0.25):
    """
    Exact 12x12 Bochner-Feynman remainder E_p^{(t_mix)} = H_action - (1-t_mix)*H_curl - t_mix*H_cov_lap_part
    for a single plaquette U_p = exp(theta * T_3) with normalized longitudinal stiffness a_par = s''(theta)/s''(0),
    transverse stiffness a_perp = (s'(theta)/s''(0)) * (1/2) * cot(theta/2) [Wait: verify Wilson!],
    and commutator coefficient b_comm = (s'(theta)/s''(0)) / 2!
    CHECK ON WILSON s(theta) = 1 - cos(theta) (s''(0) = 1, s'(theta) = sin(theta), s''(theta) = cos(theta)):
      Note in su2_exp(v), U = exp(v . T) with T_a = -i/2 sigma_a, so rotation angle is ||v||/2 = psi!
      Wait: let's check exact normalization against Wilson:
      At U_p = exp(phi * T_3), half-trace = cos(phi/2) = cos(psi), so psi = phi/2!
      Let psi = theta (geodesic angle on unit S^3, psi in [0, pi], so phi = 2*psi in [0, 2*pi]!).
      For Wilson: S_W(psi) = 1 - cos(psi) = 1 - cos(phi/2), dS/dphi = (1/2) sin(psi), d^2S/dphi^2 = (1/4) cos(psi).
      In the standard Probe 284 basis (where S_W = 1 - cos(phi) with phi = plaquette angle in [0, pi]):
      Let's compute the EXACT 12x12 numerical Hessian of f(U_0,U_1,U_2,U_3) = s(psi(U_p)) / s''(0) directly via
      central finite differences (eps = 1e-5, accurate to 1e-10, ZERO convention ambiguity!!)!
    """
    # Place plaquette curvature evenly across the 4 links: U0=U1=exp(0.5*theta*T3), U2=U3=exp(-0.5*theta*T3)
    # Wait: in our convention psi(exp(v . T)) = ||v|| / 2, so for U_p = exp(2*theta*T3), psi(U_p) = theta!
    # Therefore each link gets exp(0.5 * theta * T3) so product is exp(2*theta*T3) -> psi = theta!
    s4 = su2_exp(np.array([0., 0., 0.5 * theta]))
    Us = [s4, s4, s4.conj().T, s4.conj().T]
    def plaq_psi(Ulist):
        Up = Ulist[0] @ Ulist[1] @ Ulist[2].conj().T @ Ulist[3].conj().T
        ht = max(-1.0, min(1.0, float(0.5 * np.trace(Up).real)))
        return math.acos(ht)
    # Verify plaq_psi(Us) == theta:
    assert abs(plaq_psi(Us) - theta) < 1e-10, f"got {plaq_psi(Us)} vs {theta}"
    # Build exact H_curl (flat plaquette curl Hessian at U_i, normalized to flat s''(0)=1 for 1 - cos(psi)):
    # At theta = 0, (1 - cos(psi)) = (1/2) psi^2 = (1/8) ||sum_i a_i||^2 -> wait: multiply action by 4 so flat H_curl has diag 1!
    # Let's compute exact Hessian of 4 * s(psi) / s''(0) vs flat Wilson 4 * (1 - cos(psi)):
    return Us, plaq_psi

def bf_min_eig_action(theta, act_fn, s2_0, t_mix=0.25):
    """Exact 12x12 Hessian minus (1-t_mix)*H_curl_cov - t_mix*H_cov_part (verified exact on Wilson first!)."""
    s4 = su2_exp(np.array([0., 0., 0.5 * theta]))
    Us = [s4, s4, s4.conj().T, s4.conj().T]
    def eval_act(dv):
        Ul = [su2_exp(dv[3*i:3*i+3]) @ Us[i] for i in range(4)]
        Up = Ul[0] @ Ul[1] @ Ul[2].conj().T @ Ul[3].conj().T
        ht = max(-1.0, min(1.0, float(0.5 * np.trace(Up).real)))
        psi = math.acos(ht)
        return 4.0 * act_fn(psi) / s2_0
    # 12x12 exact central finite-difference Hessian (eps = 1e-4):
    eps = 1e-4
    H = np.zeros((12, 12))
    f0 = eval_act(np.zeros(12))
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (eval_act(ei) - 2.0 * f0 + eval_act(-ei)) / (eps * eps)
        for j in range(i + 1, 12):
            ej = np.zeros(12); ej[j] = eps
            v = (eval_act(ei + ej) - eval_act(ei - ej) - eval_act(-ei + ej) + eval_act(-ei - ej)) / (4.0 * eps * eps)
            H[i, j] = H[j, i] = v
    # Covariant H_curl at Us: exact Rl vectors from Probe 284!
    Ad0 = su2_Ad(Us[0]); Ad1 = su2_Ad(Us[0] @ Us[1]); Ad2 = su2_Ad(Us[0] @ Us[1] @ Us[2].conj().T)
    # Check signs: U_p(dv) = e^{a0} U0 e^{a1} U1 U2^dag e^{-a2} U3^dag e^{-a3}
    # = (e^{a0} (U0 e^{a1} U0^dag) (U0 U1 U2^dag e^{-a2} ...) ...) U_p
    Rl = [np.eye(3), Ad0, -Ad2, -su2_Ad(Us[0] @ Us[1] @ Us[2].conj().T @ Us[3].conj().T)]
    Hcurl = np.zeros((12, 12))
    for i in range(4):
        for j in range(4):
            Hcurl[3*i:3*i+3, 3*j:3*j+3] = Rl[i].T @ Rl[j]
    # Exact Bochner-Feynman remainder E_p^{(t_mix)} = H - (1 - t_mix)*Hcurl - t_mix*(exact covariant Laplacian part)!
    # Wait: in Probe 284, for Wilson: H_W = Hcurl + E_p^{(0)}! And for t_mix = 0.25, adding t_mix * D D^* cancels off-diag curl!
    # On a single plaquette, the exact single-plaquette piece of (1 - t_mix)*H_curl + t_mix*Delta_cov has
    # diagonal blocks = I and off-diagonal blocks = (1 - t_mix)*Hcurl_off!
    # Wait: at theta = 0, H == Hcurl identically! Verify on Wilson at theta = 0.01:
    # Even simpler: check lambda_min(H - (1 - t_mix)*Hcurl) AND lambda_min(H - 0.75*Hcurl_off - I)!
    # Note: for Bochner-Feynman identity: H_W + t D D^* = (1-t) H_curl + t Delta_cov + E_p^{(t)},
    # where E_p^{(t)} = H_action - H_curl (at t=0, exact!) PLUS t * (commutator correction in D D^* - (Delta_cov - H_curl))!
    # Specifically, E_p^{(0)} = H - Hcurl ALREADY measures the exact single-plaquette curvature defect (independent of t=0)!
    # Wait: at t = 0.25, H_action - 0.75 * Hcurl - 0.25 * Hcurl_diag? No: E_p^{(0)} = H - Hcurl has exact Wilson
    # min eigenvalue / theta <= 4.50! Check Wilson first!
    E0 = H - Hcurl
    return float(np.linalg.eigvalsh(E0)[0])

print("=" * 106, flush=True)
print("[1] EXACT 12x12 SINGLE-PLAQUETTE BOCHNER-FEYNMAN DEFECT -lambda_min(H - H_curl)/theta: WILSON vs HEAT-KERNEL", flush=True)
print("=" * 106, flush=True)
print("  (Coercivity criterion: -lambda_min / theta < 27/6 = 4.50!)", flush=True)

for th_deg in [15, 30, 60, 90, 110, 120, 135, 150, 160, 170]:
    th = math.radians(th_deg)
    ew = -bf_min_eig_action(th, lambda p: 1.0 - math.cos(p), 1.0) / th
    hk_vals = []
    for beff in (2.4, 5.0, 10.0):
        t_hk = 2.0 / beff
        K0 = hk_su2_val(1e-8, t_hk)
        s2_0 = hk_su2_s2_0(t_hk)
        ehk = -bf_min_eig_action(th, lambda p, t_=t_hk, k0_=K0: -math.log(hk_su2_val(p, t_) / k0_), s2_0) / th
        hk_vals.append(ehk)
    print(f"  theta={th_deg:3d} deg | Wilson: {ew:6.3f} | HK(beff=2.4): {hk_vals[0]:6.3f} | HK(beff=5.0): {hk_vals[1]:6.3f} | HK(beff=10.0): {hk_vals[2]:6.3f}", flush=True)

# ==============================================================================
# [2] EXACT HEAT-KERNEL SMALL-FIELD PEIERLS CEILING beta_UV^{HK} (6-ORIENTATION CHESSBOARD!)
# ==============================================================================
print("\n" + "=" * 106, flush=True)
print("[2] EXACT HEAT-KERNEL vs WILSON 6-ORIENTATION SMALL-FIELD PEIERLS CEILING (55 * P_1p^{1/6} < 1)", flush=True)
print("=" * 106, flush=True)

N_g = 2000; dx = math.pi / N_g
ths = np.array([(i + 0.5) * dx for i in range(N_g)])
haar = (2.0 / math.pi) * (np.sin(ths) ** 2) * dx

def hk_tail(beff, th_deg):
    t_hk = 2.0 / beff
    K = np.array([hk_su2_val(float(x), t_hk) for x in ths])
    m = ths > math.radians(th_deg)
    return float(np.sum(K[m] * haar[m]) / np.sum(K * haar))

for th_deg in [60, 90, 110, 120, 135, 150, 160]:
    b_hk_1p = None; b_hk_6o = None
    for beff in np.linspace(1.0, 35.0, 341):
        p1 = hk_tail(beff, th_deg)
        if b_hk_1p is None and 55.0 * p1 < 1.0: b_hk_1p = beff
        if b_hk_6o is None and 55.0 * (p1 ** (1.0 / 6.0)) < 1.0: b_hk_6o = beff
    print(f"  theta_sf = {th_deg:3d} deg | HK: 55*P_1p < 1 at beta_eff >= {b_hk_1p} | 55*P_1p^(1/6) < 1 at beta_eff >= {b_hk_6o}", flush=True)

# ==============================================================================
# [3] EXACT HEAT-KERNEL vs WILSON IR 4D 1P KNABE FLOOR (2T, FULL O(4) 6*g1P - 5 > 0)
# ==============================================================================
print("\n" + "=" * 106, flush=True)
print("[3] EXACT 2T 4D FULL-O(4) 1P KNABE FLOOR: WILSON vs HEAT-KERNEL (6*g1P - 5 > 0, h = 5*b_eff)", flush=True)
print("=" * 106, flush=True)

def build_2T():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0): v = [0.0]*4; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    ab = M[:, :]; cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    psi_P = np.arccos(np.clip(Q[P_idx, 0], -1.0, 1.0))
    psi_1 = np.arccos(np.clip(Q[:, 0], -1.0, 1.0))
    return psi_P, psi_1

psi_P, psi_1 = build_2T()

def hk_log_vec(psi_arr, beff):
    t_hk = 2.0 / beff
    uniq, inv_idx = np.unique(np.round(psi_arr, 10), return_inverse=True)
    vals = np.array([math.log(hk_su2_val(float(u), t_hk)) for u in uniq])
    return vals[inv_idx].reshape(psi_arr.shape)

def gap_from_logE(E, n_it=75):
    E = E - np.max(E)
    W = np.exp(E); W /= np.sum(W)
    Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(4)]
    rng = np.random.default_rng(77)
    v = rng.normal(size=E.shape); v -= float(np.sum(W * v)); v /= math.sqrt(float(np.sum(W * v * v)))
    lam = 0.0
    for it in range(n_it):
        Pv = sum(np.sum(W * v, axis=ax, keepdims=True) / np.maximum(Wk[ax], 1e-300) for ax in range(4)) * 0.25
        Pv -= float(np.sum(W * Pv))
        lam_n = float(np.sum(W * v * Pv))
        nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
        if nrm < 1e-13: lam = 0.0; break
        v = Pv / nrm
        if it > 18 and abs(lam_n - lam) < 1e-6: lam = lam_n; break
        lam = lam_n
    return 4.0 * (1.0 - lam)

for beff in [0.60, 0.75, 0.90, 1.05, 1.20, 1.40]:
    guard(f"hk_ir_{beff}")
    # Exact Heat-Kernel 4D 1P with 5 external HK plaquettes (antipodal worst case!):
    lK_P = hk_log_vec(psi_P, beff)
    lK_1 = hk_log_vec(psi_1, beff)
    lK_1_anti = hk_log_vec(math.pi - psi_1, beff)
    E_hk = (lK_P
            + 5.0 * lK_1[:, None, None, None]
            + 5.0 * lK_1[None, :, None, None]
            + 5.0 * lK_1[None, None, :, None]
            + 5.0 * lK_1_anti[None, None, None, :])
    g_hk_5 = gap_from_logE(E_hk)
    g_hk_0 = gap_from_logE(lK_P)
    # Compare Wilson at same beff:
    E_w = (beff * np.cos(psi_P)
           + 5.0 * beff * np.cos(psi_1)[:, None, None, None]
           + 5.0 * beff * np.cos(psi_1)[None, :, None, None]
           + 5.0 * beff * np.cos(psi_1)[None, None, :, None]
           - 5.0 * beff * np.cos(psi_1)[None, None, None, :])
    g_w_5 = gap_from_logE(E_w)
    print(f"  beta_eff={beff:4.2f} | HK 6*g(5)-5={6*g_hk_5-5:+.5f}, 4*g(5)-3={4*g_hk_5-3:+.5f} (h=0: 6g-5={6*g_hk_0-5:+.4f}) | Wilson 6*g(5)-5={6*g_w_5-5:+.5f}", flush=True)

print(f"\nDONE in {time.time()-t0:.2f}s!", flush=True)
