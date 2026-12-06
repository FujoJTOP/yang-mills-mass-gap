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
# CORE CROSSOVER ACID TEST: 4D SU(2) vs 4D U(1) OS TRANSFER MATRIX ON A SINGLE 3-CUBE!
# Compare the EXACT OS transfer matrix T_{beff} = e^{-S_3D/2} e^{t Delta_G} e^{-S_3D/2}
# on a single 3D spatial cube (6 spatial plaquettes, gauge-fixed on a spanning tree of the cube:
# 8 vertices -> 7 tree links = I, leaving 12 - 7 = 5 physical spatial links U_1..U_5!).
# Wait: on 1 spatial cube with 5 physical links, let's check BOTH:
#   (A) Exact 1-plaquette 3D slice (1 link U on S^3 vs S^1): T = e^{-S(U)/2} e^{t Delta} e^{-S(U)/2}
#   (B) Exact 2-plaquette sharing 1 link / 3D elementary cube (radial/character & continuous-time KS Hamiltonian!)
#   (C) Exact 4D U(1) vs 4D SU(2) Wilson/Heat-Kernel 1-link & 2-link Ricci curvature / orbit-space Jacobian!
# ==============================================================================

# PART A: Exact 1-plaquette OS Transfer Matrix T(b) = e^{-S(U)/2} e^{t Delta} e^{-S(U)/2}
# On S^3 (SU(2), radial measure (2/pi) sin^2(psi) dpsi, character basis chi_d(psi) = sin(d*psi)/sin(psi), d=1..D)
# vs S^1 (U(1), uniform measure (1/pi) dtheta, Fourier basis cos(n*theta), n=0..N)!
# Wait: notice that on a single plaquette, T_SU2 acts on class functions (S^3 radial) with eigenvalues!
def single_plaq_os_transfer_gap(group, beff, M=60):
    # Quadrature on [0, pi]
    if group == "SU2":
        # Exact orthonormal basis phi_d(psi) = sin(d*psi) / sin(psi), d=1..M w.r.t. (2/pi) sin^2(psi) dpsi
        # Wait: phi_d(psi) * sqrt(2/pi) * sin(psi) = sqrt(2/pi) sin(d*psi), orthonormal on [0, pi] w.r.t. dpsi!
        # Use Gauss-Chebyshev / midpoint quadrature with Nq = 400
        Nq = 400
        psi = (np.arange(Nq) + 0.5) * (math.pi / Nq)
        w = (math.pi / Nq)
        # Orthonormal basis in L^2([0,pi], dpsi): B[d, k] = sqrt(2/pi) sin((d+1)*psi_k) * sqrt(w)
        d_arr = np.arange(1, M + 1, dtype=np.float64)[:, None]
        B = math.sqrt(2.0 / math.pi) * np.sin(d_arr * psi[None, :]) * math.sqrt(w)  # (M, Nq)
        # Heat kernel operator e^{t Delta} on 4 links? For 1 plaquette of 4 links:
        # Each of the 4 links evolves by e^{t Delta}, so on chi_d(U_1 U_2 U_3 U_4) the eigenvalue is u_d(t)^4 = exp(-t*(d^2-1))!
        t = 2.0 / beff
        # Wait: let's check BOTH 1-link (temporal plaquette: u_d(t)^1) and 4-link loop (u_d(t)^4)!
        # For Heat-Kernel action S_HK(psi) = -ln(K_t(psi)/K_t(0)):
        # Compute K_t(psi)/K_t(0) via Jacobi for stability!
        inv_t = 0.5 * beff
        ns = np.arange(-4, 5, dtype=np.float64)[:, None]
        arg = psi[None, :] + 2.0 * math.pi * ns
        num = np.sum(arg * np.exp(-(arg**2) * inv_t), axis=0)
        a0 = 2.0 * math.pi * ns[:, 0]
        den = float(np.sum((1.0 - 2.0 * (a0**2) * inv_t) * np.exp(-(a0**2) * inv_t)))
        K_ratio = np.maximum(num / (np.sin(psi) * den), 1e-300)
        sqrt_w_p = np.sqrt(K_ratio)  # e^{-S_HK(psi)/2}
        # In character basis: (e^{-S/2})_{dd'} = sum_k B[d,k] * sqrt_w_p[k] * B[d',k]
        V_half = (B * sqrt_w_p[None, :]) @ B.T
        # 4-link loop evolution: D_4 = diag(exp(-t * (d^2 - 1)))  (since 4 links * (d^2-1)/4 = d^2-1!)
        D_4 = np.exp(-t * (d_arr[:, 0]**2 - 1.0))
        T_mat = (V_half * D_4[None, :]) @ V_half.T
        evals = np.linalg.eigvalsh(T_mat)[::-1]
        gap_4 = -math.log(max(evals[1] / evals[0], 1e-300))
        # Also 1-link evolution (d^2-1)/4:
        D_1 = np.exp(-t * (d_arr[:, 0]**2 - 1.0) / 4.0)
        T1 = (V_half * D_1[None, :]) @ V_half.T
        ev1 = np.linalg.eigvalsh(T1)[::-1]
        gap_1 = -math.log(max(ev1[1] / ev1[0], 1e-300))
        return gap_4, gap_1, evals[1] / evals[0]
    else:
        # U(1): S^1, theta in [0, pi] (even parity cos(n*theta), n=0..M-1)
        # Heat kernel on U(1) with SAME curvature scaling S(theta) ~ (beff/2) theta^2:
        # Villain / Heat-Kernel on S^1: K_t^{U1}(theta) = sum_{n in Z} exp(-t*n^2/2) cos(n*theta), t = 1/beff!
        # Wait: match small-angle quadratic action!
        # On SU(2): S_HK(psi) ~ (beff/2) * (2*psi)^2 / 4? Check: at small psi, K_t(psi)/K_t(0) ~ exp(-psi^2 / t) = exp(-(beff/2)*psi^2)!
        # On U(1): with K_t^{U1}(theta) ~ exp(-theta^2 / (2*t_u1)), matching exp(-(beff/2)*theta^2) means t_u1 = 1/beff!
        # Eigenvalues of e^{t_u1 Delta_{S^1}} on cos(n*theta) are exp(-t_u1 * n^2 / 2) = exp(-n^2 / (2*beff))!
        # On 4 links: exp(-4 * n^2 / (2*beff)) = exp(-2 * n^2 / beff)!
        # Wait: compare with SU(2) 4-link: exp(-t*(d^2-1)) = exp(-2*(d^2-1)/beff) -> for d=2: exp(-6/beff), vs U(1) n=1: exp(-2/beff)!
        Nq = 400
        th = (np.arange(Nq) + 0.5) * (math.pi / Nq)
        w = (math.pi / Nq)
        n_arr = np.arange(0, M, dtype=np.float64)[:, None]
        norm = np.where(n_arr == 0, math.sqrt(1.0 / math.pi), math.sqrt(2.0 / math.pi))
        B = norm * np.cos(n_arr * th[None, :]) * math.sqrt(w)
        inv_2tu1 = 0.5 * beff
        ns = np.arange(-4, 5, dtype=np.float64)[:, None]
        arg = th[None, :] + 2.0 * math.pi * ns
        num = np.sum(np.exp(-(arg**2) * inv_2tu1), axis=0)
        a0 = 2.0 * math.pi * ns[:, 0]
        den = float(np.sum(np.exp(-(a0**2) * inv_2tu1)))
        K_ratio = np.maximum(num / den, 1e-300)
        sqrt_w_p = np.sqrt(K_ratio)
        V_half = (B * sqrt_w_p[None, :]) @ B.T
        D_4 = np.exp(-2.0 * (n_arr[:, 0]**2) / beff)
        T_mat = (V_half * D_4[None, :]) @ V_half.T
        evals = np.linalg.eigvalsh(T_mat)[::-1]
        gap_4 = -math.log(max(evals[1] / evals[0], 1e-300))
        D_1 = np.exp(-0.5 * (n_arr[:, 0]**2) / beff)
        T1 = (V_half * D_1[None, :]) @ V_half.T
        ev1 = np.linalg.eigvalsh(T1)[::-1]
        gap_1 = -math.log(max(ev1[1] / ev1[0], 1e-300))
        return gap_4, gap_1, evals[1] / evals[0]

print("=== PART A: SINGLE-PLAQUETTE OS TRANSFER MATRIX GAP (SU(2) vs U(1), MATCHED QUADRATIC ACTION) ===")
print(f"  {'beff':>5s} | {'SU2 gap4':>9s} {'U1 gap4':>9s} {'ratio':>7s} | {'SU2 gap1':>9s} {'U1 gap1':>9s} {'ratio1':>7s} | {'1D HO exact':>11s}")
for beff in [0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
    guard()
    s4, s1, _ = single_plaq_os_transfer_gap("SU2", beff)
    u4, u1, _ = single_plaq_os_transfer_gap("U1", beff)
    # Note: for 1D harmonic oscillator T = e^{-beff*x^2/4} e^{(2/beff) d^2/dx^2} e^{-beff*x^2/4},
    # H = -2/beff d^2/dx^2 + beff/2 x^2 -> omega = sqrt(2 * (2/beff) * (beff/2))?
    # Wait: for 4-link loop, kinetic = (2/beff)*(-d^2) with m_eff^-1 = 4/beff -> omega = sqrt(4) = 2.0 (INDEPENDENT OF beff!!)!
    # Check 3D radial HO (SU(2) tangent space R^3!):
    # On R^3, radial even modes have spacing 2*omega (n=0,2,4 -> gap = 2*omega = 4.0? Wait: on S^3, psi->0 has centrifugal 2/psi^2,
    # so radial 3D HO has ground state E_0 = 3/2 omega and first radial excited state E_1 = 7/2 omega -> gap = 2*omega!!
    # Whereas 1D U(1) even modes ALSO have spacing 2*omega (n=0 -> n=2), EXCEPT odd mode sin(theta) has spacing 1*omega!!)!
    # WAIT A SECOND!! CHECK ODD MODES ON U(1) TOO!!
    # On SU(2) = S^3, ALL class functions chi_d(psi) = sin(d*psi)/sin(psi) are EVEN in psi (because U and U^{-1} are conjugate in SU(2)!!)!
    # On U(1) = S^1, U and U^{-1} are NOT conjugate (charge conjugation C is a Z_2 symmetry, NOT a gauge symmetry!),
    # so U(1) HAS an ODD sector sin(n*theta) (the photon!!), whereas SU(2) class functions ONLY have even radial parity!
    print(f"  {beff:5.2f} | {s4:9.5f} {u4:9.5f} {s4/u4:7.3f} | {s1:9.5f} {u1:9.5f} {s1/u1:7.3f} | {'2.0 / 1.0':>11s}")

# PART B: EXACT 1-PLAQUETTE ODD SECTOR (U(1) PHOTON MODE sin(theta)) vs SU(2) ADJOINT/FUNDAMENTAL!
# AND CHECK MULTI-PLAQUETTE 3D CHAIN OF N PLAQUETTES (Bianchi constraint on a 3D cube = 6 plaquettes sharing 12 links!)
print("\n=== PART B: U(1) ODD (PHOTON) SECTOR vs SU(2) FUNDAMENTAL SECTOR ===")
for beff in [0.5, 1.0, 2.0, 4.0, 8.0]:
    Nq = 400; M = 50
    th = (np.arange(Nq) + 0.5) * (math.pi / Nq); w = math.pi / Nq
    inv_2tu1 = 0.5 * beff
    ns = np.arange(-4, 5, dtype=np.float64)[:, None]
    arg = th[None, :] + 2.0 * math.pi * ns
    num = np.sum(np.exp(-(arg**2) * inv_2tu1), axis=0)
    a0 = 2.0 * math.pi * ns[:, 0]
    den = float(np.sum(np.exp(-(a0**2) * inv_2tu1)))
    sw = np.sqrt(np.maximum(num / den, 1e-300))
    # Even U(1) top eval:
    n_e = np.arange(0, M, dtype=np.float64)[:, None]
    Be = np.where(n_e == 0, math.sqrt(1.0/math.pi), math.sqrt(2.0/math.pi)) * np.cos(n_e * th[None, :]) * math.sqrt(w)
    Ve = (Be * sw[None, :]) @ Be.T
    De = np.exp(-2.0 * (n_e[:, 0]**2) / beff)
    ev_e = np.linalg.eigvalsh((Ve * De[None, :]) @ Ve.T)[::-1]
    # Odd U(1) top eval (sin(n*theta), n=1..M):
    n_o = np.arange(1, M + 1, dtype=np.float64)[:, None]
    Bo = math.sqrt(2.0/math.pi) * np.sin(n_o * th[None, :]) * math.sqrt(w)
    Vo = (Bo * sw[None, :]) @ Bo.T
    Do = np.exp(-2.0 * (n_o[:, 0]**2) / beff)
    ev_o = np.linalg.eigvalsh((Vo * Do[None, :]) @ Vo.T)[::-1]
    u1_odd_gap = -math.log(ev_o[0] / ev_e[0])
    su2_gap4, _, _ = single_plaq_os_transfer_gap("SU2", beff, M=M)
    print(f"  b_eff={beff:4.1f}: U(1) photon-odd gap = {u1_odd_gap:.5f} (asympt -> 2.0) | SU(2) 0++ glueball gap = {su2_gap4:.5f} (asympt -> 4.0) | ratio = {su2_gap4/u1_odd_gap:.3f}")

print("DONE in %.2fs" % (time.time() - t0))
