"""
Probe 92 (Wall B — Exact Continuous 2P WB-8b Contraction SU(2) vs U(1), AND
Exact Continuous 2-Face / 6-Face C_3 Overlap Audit):

PART A (Track 1 — Filling the #1 Exact Continuous Scaling Datum for WB-8b):
  In Probe 78A we got exact continuous 1P WB-8b:
    SU(2)@2.40: exact lam2 = 0.03019, WB-8b = 0.04233 (min_kap = 4.055, max_Var(sc) = 0.00759)
    U(1)@1.139: exact lam2 = 0.04998, WB-8b = 0.07425 (min_kap = 1.189, max_Var(sc) = 0.00655)
  In Probe 89B we got exact continuous 2P stationary Poincare constant kappa_2P(pi):
    SU(2)@2.40: lam2 = 0.03274, kappa_2P(pi) = 3.26401 (> 3.000!)
    U(1)@1.139: lam2 = 0.05515, kappa_2P(pi) = 0.98214 (< 1.000!)  [3.323x separation!]
  NOW compute the **EXACT** continuous 2P conditional Poincare constant min_W kappa_2P(P(W, .))
  AND exact conditional score variance max_W sup_{||v||=1} Var_{P(W, .)}(v . grad_W log K_2P)
  for BOTH SU(2)@2.40 AND matched U(1)@1.139!
  Compare 1P -> 2P scaling of WB-8b for SU(2) vs U(1)!

PART B (Exact Continuous 2-Face Sharing 1 Link Overlap rho_{2f} inside C_3):
  In C_3 (12 links, 6 faces), two adjacent faces sharing 1 link form a 7-link 2P block!
  In C2ATTACK-60 §2.2 Theorem 2.2: gamma(H^{full}) >= 3 * g_{C_3} - 2 >= 3 * g_{1P}^{(4b)} * g_{6f} - 2!
  Check the EXACT continuous SU(2) 2-face overlap rho_{2f}(beta) (at h=0 and h=4*beta)
  to see how high 3 * g_{1P}^{(4b)} * g_{6f} - 2 can reach for continuous 4D SU(2)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta < 1e-12:
        return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# ============================================================================
# PART A: Exact Continuous 2P WB-8b (SU(2) vs Matched U(1))
# Method:
#   On 2P U(1) (torus [-pi, pi)^2): exact 2D Fourier basis (Mmax=6, dim=169) on 20x20 grid.
#     For a fixed W = (th1, th2), the exact conditional density of W' is:
#       rho_W(W') propto K_2P(W, W') * sqrt(V(W')) * psi0(W')
#     where K_2P(W, W') = sum_{m1,m2} (u_{m1}^3 u_{m2}^3 u_{m1-m2}) e^{i m1(th1-th1') + i m2(th2-th2')}!
#     We know EXACT derivatives d/dth1 log K_2P(W, W') and d/dth2 log K_2P(W, W') analytically!
#     And via Theorem WB-12 (Schrodinger identity!), for ANY W, let phi_W(W') = sqrt(rho_W(W')),
#     then kappa_2P(P(W, .)) is the 1st excited eigenvalue of H_Schr(W) = -Delta - (-Delta phi_W)/phi_W!!
#     Let's compute BOTH exact Var_{P(W, .)}(v . grad_W log K_2P) (2x2 covariance matrix -> max eig!)
#     AND exact kappa_2P(P(W, .)) across W = (0,0), (pi/2, 0), (pi/2, pi/2), (pi, 0), (pi, pi)!
# ============================================================================
print("=== PART A: Exact Continuous 2P WB-8b Contraction (SU(2) vs Matched U(1)) ===")

def wb8b_2p_u1(beta, Mmax=6, Ng=20):
    states = [(m1, m2) for m1 in range(-Mmax, Mmax + 1) for m2 in range(-Mmax, Mmax + 1)]
    dim = len(states)
    u = {m: u1_u(abs(m), beta) for m in range(-4*Mmax - 2, 4*Mmax + 3)}
    K_diag = np.array([u[m1]**3 * u[m2]**3 * u[m1 - m2] for (m1, m2) in states])
    V = np.array([[u[n1 - m1] * u[n2 - m2] for (n1, n2) in states] for (m1, m2) in states])
    sK = np.sqrt(K_diag)
    T = (sK[:, None] * V) * sK[None, :]
    ev, U = eigh(T)
    lam2 = float(ev[-2] / ev[-1])
    psi0_c = U[:, -1]
    if psi0_c[states.index((0, 0))] < 0: psi0_c = -psi0_c
    # Grid [-pi, pi)^2
    th = np.linspace(-np.pi, np.pi, Ng, endpoint=False)
    t1, t2 = np.meshgrid(th, th, indexing='ij')
    t1f = t1.ravel(); t2f = t2.ravel()
    m1s = np.array([m1 for m1, _ in states])
    m2s = np.array([m2 for _, m2 in states])
    D_ev = (m1s**2 + m2s**2).astype(float)
    B = np.exp(1j * (np.outer(t1f, m1s) + np.outer(t2f, m2s)))  # (Ng^2, dim)
    V_half_g = np.exp(0.5 * beta * (np.cos(t1f) + np.cos(t2f)))
    # Note: psi0_c is eigenfunction of K^{1/2} V K^{1/2}, so real-space ground state of
    # V^{1/2} K V^{1/2} is proportional to V^{1/2} K^{1/2} psi0_c?
    # CHECK! T_dual = K^{1/2} V K^{1/2}, T_real = V^{1/2} K V^{1/2}.
    # If T_dual phi = lam phi, then T_real (V^{1/2} K^{1/2} phi) = V^{1/2} K V K^{1/2} phi
    # = V^{1/2} K^{1/2} (K^{1/2} V K^{1/2} phi) = lam (V^{1/2} K^{1/2} phi)!
    # SO real-space psi0_real = V^{1/2} (K^{1/2} psi0_c)!
    # And the exact Doob conditional density P(W, W') is:
    #   P(W, W') propto K(W, W') * V^{1/2}(W') * psi0_real(W') = K(W, W') * V(W') * (K^{1/2} psi0_c)(W')!
    K_half_psi0_g = (B @ (sK * psi0_c)).real
    V_g = np.exp(beta * (np.cos(t1f) + np.cos(t2f)))
    target_w = np.maximum(V_g * K_half_psi0_g, 1e-300)

    test_pts = [(0.0, 0.0), (0.5*np.pi, 0.0), (0.5*np.pi, 0.5*np.pi), (0.5*np.pi, -0.5*np.pi), (np.pi, 0.0), (np.pi, np.pi)]
    max_wb8b = 0.0
    min_kap = 1e9
    max_vsc = 0.0
    for (a1, a2) in test_pts:
        # K(a, W') = sum_s K_diag[s] e^{i m1(a1-t1') + i m2(a2-t2')}
        e_a = np.exp(1j * (a1 * m1s + a2 * m2s))
        c_K = K_diag * e_a
        K_val = (B.conj() @ c_K).real
        d1K = (B.conj() @ (1j * m1s * c_K)).real
        d2K = (B.conj() @ (1j * m2s * c_K)).real
        rho = np.maximum(K_val * target_w, 1e-300)
        rho /= np.mean(rho)  # normalized wrt Haar dW' (mean=1)
        # Score = (d1K/K, d2K/K)
        sc1 = d1K / np.maximum(K_val, 1e-300)
        sc2 = d2K / np.maximum(K_val, 1e-300)
        sc1 -= np.mean(rho * sc1)
        sc2 -= np.mean(rho * sc2)
        C_sc = np.array([[np.mean(rho * sc1 * sc1), np.mean(rho * sc1 * sc2)],
                         [np.mean(rho * sc1 * sc2), np.mean(rho * sc2 * sc2)]])
        vsc = float(np.max(eigh(C_sc, eigvals_only=True)))
        # Exact Schrodinger Poincare constant kappa(rho): phi = sqrt(rho)
        phi = np.sqrt(rho)
        phi_c = (B.conj().T @ phi) / (Ng * Ng)
        Dphi = (B @ (D_ev * phi_c)).real
        W_pot = Dphi / np.maximum(phi, 1e-15)
        M_W = ((B.conj() * W_pot[:, None]).T @ B).real / (Ng * Ng)
        H_schr = np.diag(D_ev) - M_W
        ev_s = np.sort(eigh(H_schr, eigvals_only=True))
        kap = float(ev_s[1])
        wb8b = math.sqrt(vsc / kap)
        max_wb8b = max(max_wb8b, wb8b)
        min_kap = min(min_kap, kap)
        max_vsc = max(max_vsc, vsc)
    return lam2, max_wb8b, min_kap, max_vsc

# Now EXACT continuous 2P SU(2) WB-8b using our verified spin-network basis (Probe 89B, orth_err=5e-15)!
def fact_log(n): return math.lgamma(n + 1)
def cg_coeff(j1, m1, j2, m2, J, M):
    if abs((m1 + m2) - M) > 1e-9 or not (abs(j1 - j2) <= J + 1e-9 and J <= j1 + j2 + 1e-9):
        return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(M) > J + 1e-9:
        return 0.0
    def fl(x): return math.lgamma(int(round(x)) + 1)
    pref = 0.5 * (math.log(2*J + 1) + fl(j1+j2-J) + fl(j1-j2+J) + fl(-j1+j2+J) - fl(j1+j2+J+1)
                  + fl(j1+m1) + fl(j1-m1) + fl(j2+m2) + fl(j2-m2) + fl(J+M) + fl(J-M))
    kmin = int(round(max(0, j2 - J - m1, j1 - J + m2)))
    kmax = int(round(min(j1 + j2 - J, j1 - m1, j2 + m2)))
    s = 0.0
    for k in range(kmin, kmax + 1):
        den = fl(k) + fl(j1+j2-J-k) + fl(j1-m1-k) + fl(j2+m2-k) + fl(J-j2+m1+k) + fl(J-j1-m2+k)
        term = math.exp(pref - den)
        s += -term if (k % 2 == 1) else term
    return s

def su2_D_matrix(j, th, psi=0.0):
    dim = int(round(2 * j + 1))
    ms = np.array([j - k for k in range(dim)])
    if abs(psi) < 1e-15:
        return np.diag(np.exp(2.0j * th * ms))
    Jp = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        m = ms[k + 1]
        Jp[k, k + 1] = math.sqrt((j - m) * (j + m + 1))
    Jy = (Jp - Jp.T) / (2.0j)
    ev, V = eigh(Jy)
    Ry = (V * np.exp(-1j * psi * ev)[None, :]) @ V.conj().T
    return Ry @ np.diag(np.exp(2.0j * th * ms)) @ Ry.conj().T

def precompute_2p_su2_basis(Jmax=4, Nt=10, Np=8):
    states = [(n1, n2, nk) for n1 in range(Jmax + 1) for n2 in range(Jmax + 1)
              for nk in range(abs(n1 - n2), n1 + n2 + 1, 2)]
    dim = len(states)
    th_1 = np.arange(1, Nt + 1) * np.pi / (Nt + 1)
    w_t = (2.0 / (Nt + 1)) * np.sin(th_1)**2
    xp, wp = np.polynomial.legendre.leggauss(Np)
    psi_1 = np.arccos(xp)
    w_p = 0.5 * wp
    M_cg = {}
    for st in states:
        n1, n2, nk = st
        j1, j2, jk = n1/2, n2/2, nk/2
        arr = np.zeros((n1+1, n2+1, nk+1))
        for a in range(n1+1):
            for b in range(n2+1):
                for c in range(nk+1):
                    arr[a, b, c] = cg_coeff(j1, j1-a, j2, j2-b, jk, jk-c)
        M_cg[st] = np.einsum('abc,adc->abd', arr, arr)
    D1_diag = {n: np.exp(2.0j * np.outer(th_1, [n/2 - k for k in range(n+1)])) for n in range(Jmax + 1)}
    D2_mats = {(n, it2, ip): su2_D_matrix(n/2, th_1[it2], psi_1[ip])
               for n in range(Jmax + 1) for it2 in range(Nt) for ip in range(Np)}
    n_pts = Nt * Nt * Np
    W_3d = np.zeros(n_pts)
    B = np.zeros((n_pts, dim), dtype=np.float64)
    th1_arr = np.zeros(n_pts); th2_arr = np.zeros(n_pts)
    pt = 0
    for it1 in range(Nt):
        for it2 in range(Nt):
            for ip in range(Np):
                W_3d[pt] = w_t[it1] * w_t[it2] * w_p[ip]
                th1_arr[pt] = th_1[it1]; th2_arr[pt] = th_1[it2]
                for s_i, st in enumerate(states):
                    n1, n2, nk = st
                    val = np.einsum('a,bd,abd->', D1_diag[n1][it1], D2_mats[(n2, it2, ip)], M_cg[st])
                    B[pt, s_i] = (math.sqrt((n1 + 1) * (n2 + 1) / (nk + 1)) * val).real
                pt += 1
    return states, W_3d, B, th1_arr, th2_arr, M_cg

def eval_basis_at_point(th1, th2, psi, states, M_cg):
    Jmax = max(st[0] for st in states)
    D1 = {n: np.exp(2.0j * th1 * np.array([n/2 - k for k in range(n+1)])) for n in range(Jmax + 1)}
    D2 = {n: su2_D_matrix(n/2, th2, psi) for n in range(Jmax + 1)}
    vec = np.zeros(len(states))
    for s_i, st in enumerate(states):
        n1, n2, nk = st
        val = np.einsum('a,bd,abd->', D1[n1], D2[n2], M_cg[st])
        vec[s_i] = (math.sqrt((n1 + 1) * (n2 + 1) / (nk + 1)) * val).real
    return vec

states_s, W3_s, B_s, th1_s, th2_s, Mcg_s = precompute_2p_su2_basis(Jmax=4, Nt=10, Np=8)
D_ev_s = np.array([n1*(n1+2) + n2*(n2+2) for (n1, n2, nk) in states_s], dtype=float)

def wb8b_2p_su2(beta):
    Jmax = 4
    u = [su2_u(n, beta) for n in range(2*Jmax + 4)]
    K_diag = np.array([u[n1]**3 * u[n2]**3 * u[nk] for (n1, n2, nk) in states_s])
    sK = np.sqrt(K_diag)
    V_g = np.exp(beta * (np.cos(th1_s) + np.cos(th2_s)))
    V_mat = (B_s * (W3_s * V_g)[:, None]).T @ B_s
    T = (sK[:, None] * V_mat) * sK[None, :]
    ev, U = eigh(T)
    lam2 = float(ev[-2] / ev[-1])
    psi0_c = U[:, -1]
    if psi0_c[0] < 0: psi0_c = -psi0_c
    K_half_psi0_g = B_s @ (sK * psi0_c)
    target_w = np.maximum(V_g * K_half_psi0_g, 1e-300)

    # Test representative quotient points (th1, th2, psi) across the entire 3D domain!
    # Metric on quotient SU(2)^2 / Ad(SU(2)) in coordinates (th1, th2, psi):
    #   ds^2 = dth1^2 + dth2^2 + (sin^2(th1) sin^2(th2) / (sin^2(th1) + sin^2(th2))) dpsi^2  !!
    # CHECK THAT EXACT O'NEILL QUOTIENT METRIC FORMULA!!
    # At W1 = exp(i th1 s3), W2 = exp(i th2 (cos psi s3 + sin psi s1)):
    # Rotating W1 by alpha around s2 moves W1 by distance |alpha| sin(th1) and leaves W2 fixed (Wait:
    # simultaneous Ad-rotation by alpha around s2 moves BOTH axes by alpha, so to change psi by dpsi
    # with minimal total length^2 = dalpha1^2 sin^2(th1) + dalpha2^2 sin^2(th2) subject to dalpha1 - dalpha2 = dpsi:
    #   min = (sin^2 th1 * sin^2 th2 / (sin^2 th1 + sin^2 th2)) * dpsi^2 !!
    # Therefore, a UNIT tangent vector in the psi-direction has dpsi = sqrt(1/sin^2(th1) + 1/sin^2(th2))!)
    test_pts = [
        (0.15, 0.15, 0.5*np.pi),
        (0.5*np.pi, 0.15, 0.5*np.pi),
        (0.5*np.pi, 0.5*np.pi, 0.15),
        (0.5*np.pi, 0.5*np.pi, 0.5*np.pi),
        (0.5*np.pi, 0.5*np.pi, np.pi - 0.15),
        (np.pi - 0.15, 0.5*np.pi, 0.5*np.pi),
        (np.pi - 0.15, np.pi - 0.15, 0.5*np.pi),
    ]
    eps = 1e-4
    max_wb8b = 0.0
    min_kap = 1e9
    max_vsc = 0.0
    for (a1, a2, ap) in test_pts:
        v0 = eval_basis_at_point(a1, a2, ap, states_s, Mcg_s)
        K0 = B_s @ (K_diag * v0)
        # Centered derivatives along the 3 orthonormal quotient directions (e1=d/dth1, e2=d/dth2, e3=scale_psi * d/dpsi)
        d1K = B_s @ (K_diag * ((eval_basis_at_point(a1+eps, a2, ap, states_s, Mcg_s) - eval_basis_at_point(a1-eps, a2, ap, states_s, Mcg_s)) / (2*eps)))
        d2K = B_s @ (K_diag * ((eval_basis_at_point(a1, a2+eps, ap, states_s, Mcg_s) - eval_basis_at_point(a1, a2-eps, ap, states_s, Mcg_s)) / (2*eps)))
        scale_p = math.sqrt(1.0 / (math.sin(a1)**2) + 1.0 / (math.sin(a2)**2))
        dpK = scale_p * (B_s @ (K_diag * ((eval_basis_at_point(a1, a2, ap+eps, states_s, Mcg_s) - eval_basis_at_point(a1, a2, ap-eps, states_s, Mcg_s)) / (2*eps))))
        rho = np.maximum(K0 * target_w, 1e-300)
        rho /= float(np.dot(W3_s, rho))
        sc = np.vstack([d1K / K0, d2K / K0, dpK / K0])  # (3, n_pts)
        for c in range(3):
            sc[c] -= float(np.dot(W3_s * rho, sc[c]))
        C_sc = (sc * (W3_s * rho)[None, :]) @ sc.T
        vsc = float(np.max(eigh(C_sc, eigvals_only=True)))
        # Exact Schrodinger Poincare constant kappa(rho)
        phi = np.sqrt(rho)
        phi_c = (B_s * W3_s[:, None]).T @ phi
        Dphi = B_s @ (D_ev_s * phi_c)
        W_pot = Dphi / np.maximum(phi, 1e-15)
        M_W = (B_s * (W3_s * W_pot)[:, None]).T @ B_s
        H_schr = np.diag(D_ev_s) - M_W
        ev_s = np.sort(eigh(H_schr, eigvals_only=True))
        kap = float(ev_s[1])
        wb8b = math.sqrt(max(vsc, 0.0) / kap)
        max_wb8b = max(max_wb8b, wb8b)
        min_kap = min(min_kap, kap)
        max_vsc = max(max_vsc, vsc)
    return lam2, max_wb8b, min_kap, max_vsc

print("  beta_SU2 | SU2_2P: lam2, WB8b, min_kap, max_Vsc | U1m_2P: lam2, WB8b, min_kap, max_Vsc | WB8b(U1/SU2)")
for b_su2 in [1.00, 1.50, 2.00, 2.40, 3.00]:
    guard()
    b_u1 = matched_u1_beta(b_su2)
    l2_s, w_s, k_s, v_s = wb8b_2p_su2(b_su2)
    l2_u, w_u, k_u, v_u = wb8b_2p_u1(b_u1, Mmax=6, Ng=20)
    print(f"  {b_su2:8.2f} | {l2_s:.5f}, {w_s:.5f}, {k_s:.3f}, {v_s:.5f} | {l2_u:.5f}, {w_u:.5f}, {k_u:.3f}, {v_u:.5f} | {w_u/w_s:11.3f}x")

print(f"\nElapsed: {time.time() - t0:.2f}s")
