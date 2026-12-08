import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 605B: EXACT 4D CONTINUUM 1-LOOP c_B (LUSCHER-DE TURCK FLOW & ORBIT-SPACE FLOW!)
#
# Fixes TWO things caught by TEST 0c & p=0 check in R605:
#   1. Broadcast bug A[..., nu, None, :] in pseudospectral TEST 0c!
#   2. Include the EXACT de Turck 3-gluon vertex -2 A_mu x (div A) in V3_deturck!
#      Remember: for A_1(p1) e_b and A_2(p2) e_c:
#        -2 eps_{abc} [ A_1_mu (i p2 . A_2) - A_2_mu (i p1 . A_1) ]
#        = -2 i eps_{abc} [ (p2 . u2) u1_mu - (p1 . u1) u2_mu ]!
#      Add to V3_YM(p1, u1, p2, u2) = (p1 + 2 p2).u1 u2_mu - (2 p1 + p2).u2 u1_mu + (u1.u2)(p1 - p2)_mu:
#        V3_dT(p1, u1, p2, u2) = (2 p2).u1 u2_mu - (2 p1).u2 u1_mu + (u1.u2)(p1 - p2)_mu!!
#      WAIT A SECOND! LOOK HOW STUNNINGLY SIMPLE V3_dT IS:
#        V3_dT(p1, u1, p2, u2) = 2 (p2.u1) u2 - 2 (p1.u2) u1 + (u1.u2)(p1 - p2)!!
#        (Because (p1+2p2).u1 - p1.u1 = 2 p2.u1, and -(2p1+p2).u2 + p2.u2 = -2 p1.u2!!)
#      Notice: on a pair of TRANSVERSE modes (p1.u1 = p2.u2 = 0), V3_dT === V3_YM!
#      It ONLY differs on the intermediate mode B_1(q = p+k) which is NOT transverse (q.B1 != 0)!!
#
#   3. Also check BOTH:
#      - Delta_{A_0} over ALL 4 polarizations (full de Turck Laplacian = 4 polarizations -> check p=0 = 0!)
#      - Delta_{B} over ONLY the 3 TRANSVERSE polarizations (orbit-space Laplacian P_perp(k)!)
# =============================================================================

def P_perp_mat(k):
    k2 = float(np.dot(k, k))
    if k2 < 1e-30:
        return np.eye(4)
    return np.eye(4) - np.outer(k, k) / k2

def V3_YM(p1, u1, p2, u2):
    return np.dot(p1 + 2.0 * p2, u1) * u2 - np.dot(2.0 * p1 + p2, u2) * u1 + np.dot(u1, u2) * (p1 - p2)

def V3_dT(p1, u1, p2, u2):
    return 2.0 * np.dot(p2, u1) * u2 - 2.0 * np.dot(p1, u2) * u1 + np.dot(u1, u2) * (p1 - p2)

# TEST 0c: Exact pseudospectral verification on T_4^4 (with fixed None broadcasting!)
def pseudospectral_verify(L=4):
    coords = np.indices((L, L, L, L))
    freq = 2.0 * math.pi * np.fft.fftfreq(L)
    k0, k1, k2, k3 = np.meshgrid(freq, freq, freq, freq, indexing="ij")
    Kvec = np.stack([k0, k1, k2, k3], axis=-1)
    K2 = np.sum(Kvec ** 2, axis=-1)

    def drift(A, mode="deturck"):
        Ak = np.fft.fftn(A, axes=(0, 1, 2, 3))
        dA = np.empty((L, L, L, L, 4, 4, 3), dtype=np.float64)
        for nu in range(4):
            dA[..., nu, :, :] = np.fft.ifftn(1j * Kvec[..., nu, None, None] * Ak, axes=(0, 1, 2, 3)).real
        F = np.empty_like(dA)
        for nu in range(4):
            for mu in range(4):
                F[..., nu, mu, :] = dA[..., nu, mu, :] - dA[..., mu, nu, :] - 2.0 * np.cross(A[..., nu, :], A[..., mu, :])
        Fk = np.fft.fftn(F, axes=(0, 1, 2, 3))
        dF = np.zeros_like(A)
        for nu in range(4):
            dF += np.fft.ifftn(1j * Kvec[..., nu, None, None] * Fk[..., nu, :, :], axes=(0, 1, 2, 3)).real
        comm = np.zeros_like(A)
        for nu in range(4):
            comm -= 2.0 * np.cross(A[..., nu, None, :], F[..., nu, :, :])
        out = dF + comm
        if mode == "deturck":
            divA = np.zeros((L, L, L, L, 3), dtype=np.float64)
            for nu in range(4): divA += dA[..., nu, nu, :]
            divAk = np.fft.fftn(divA, axes=(0, 1, 2, 3))
            for mu in range(4):
                out[..., mu, :] += np.fft.ifftn(1j * Kvec[..., mu, None] * divAk, axes=(0, 1, 2, 3)).real - 2.0 * np.cross(A[..., mu, :], divA)
        elif mode == "hor":
            ok = np.fft.fftn(out, axes=(0, 1, 2, 3))
            dot = np.sum(Kvec[..., :, None] * ok, axis=-2)
            safe = np.where(K2 > 1e-12, K2, 1.0)
            ok = ok - Kvec[..., :, None] * (dot / safe[..., None])[..., None, :]
            out = np.fft.ifftn(ok, axes=(0, 1, 2, 3)).real
        return out

    p_v = 2.0 * math.pi * np.array([1, 0, 0, 0]) / L
    k_v = 2.0 * math.pi * np.array([0, 1, 1, 0]) / L
    A_v = np.array([0.0, 1.0, 0.0, 0.0])
    # Pick a non-trivial transverse polarization of k_v = (0, pi/2, pi/2, 0): u = (0, 1, -1, 0)/sqrt(2)!
    u_v = np.array([0.0, 1.0, -1.0, 0.0]) / math.sqrt(2.0)

    lam = 1e-3; eps = 1e-3
    A0 = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    A0[..., 1, 2] = lam * np.cos(p_v[0] * coords[0])
    phase_k = k_v[0]*coords[0] + k_v[1]*coords[1] + k_v[2]*coords[2] + k_v[3]*coords[3]
    z0 = np.zeros_like(A0)
    for mu in range(4):
        z0[..., mu, 0] = math.sqrt(2.0 / (L ** 4)) * np.cos(phase_k) * u_v[mu]

    def flow(A_in, T, n_st, mode):
        dt = T / n_st; A = A_in.copy()
        for _ in range(n_st):
            k1 = drift(A, mode)
            k2 = drift(A + 0.5 * dt * k1, mode)
            k3 = drift(A + 0.5 * dt * k2, mode)
            k4 = drift(A + dt * k3, mode)
            A = A + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
        return A

    T = 0.05; n_st = 20
    s_nodes, s_w = np.polynomial.legendre.leggauss(12)
    s2_pts = 0.5 * T * (s_nodes + 1.0); s2_w = 0.5 * T * s_w
    k2 = float(np.dot(k_v, k_v)); p2 = float(np.dot(p_v, p_v))
    tad_int = (1.0 - math.exp(-2.0 * T * k2)) / (2.0 * k2)
    tad_val = (8.0 / (L**4)) * (float(np.dot(u_v, A_v))**2 - 1.0) * tad_int

    for mode in ["hor", "deturck"]:
        Ab = flow(A0, T, n_st, mode)
        Ap = flow(A0 + eps * z0, T, n_st, mode)
        Am = flow(A0 - eps * z0, T, n_st, mode)
        w = (Ap + Am - 2.0 * Ab) / (eps * eps)
        ratio_num = float(np.sum(Ab * w)) / float(np.sum(Ab * Ab))
        sun_val = 0.0
        Vfun = V3_YM if mode == "hor" else V3_dT
        for s2, w2 in zip(s2_pts, s2_w):
            s1_pts = 0.5 * s2 * (s_nodes + 1.0); s1_w = 0.5 * s2 * s_w
            for s1, w1 in zip(s1_pts, s1_w):
                for sgn in [+1.0, -1.0]:
                    kv = sgn * k_v; q = p_v + kv; q2 = float(np.dot(q, q))
                    Gq = P_perp_mat(q) * math.exp(-(s2 - s1) * q2) if mode == "hor" else np.eye(4) * math.exp(-(s2 - s1) * q2)
                    v1 = Vfun(p_v, A_v, kv, u_v)
                    b1 = Gq @ v1
                    v2 = Vfun(q, b1, -kv, u_v)
                    sun_val += w2 * w1 * float(np.dot(A_v, v2)) * math.exp((s2 - s1) * p2 - (s1 + s2) * k2)
        sun_val *= (4.0 / (L ** 4))
        ana_tot = tad_val + sun_val
        print("TEST 0c (%-7s): num=%+.10f  ana=%+.10f  rel_err=%.2e" % (
            mode, ratio_num, ana_tot, abs(ratio_num - ana_tot) / max(abs(ratio_num), 1e-12)), flush=True)

pseudospectral_verify(4)

def eval_TdFdT_exact(p_mag, mode="deturck", n_pol=4, n_r=36, n_th=24):
    # mode = "deturck" (exact Luscher-de Turck flow with V3_dT!) or "hor" (naive flat P_perp)
    # n_pol = 4 (ALL 4 polarizations = full Delta_{A_0}!) or 3 (ONLY transverse polarizations = Delta_B!)
    r_nodes, r_w = np.polynomial.legendre.leggauss(n_r)
    r_pts = 4.0 * (r_nodes + 1.0); r_wt = 4.0 * r_w
    th_nodes, th_w = np.polynomial.legendre.leggauss(n_th)
    th_pts = 0.5 * math.pi * (th_nodes + 1.0); th_wt = 0.5 * math.pi * th_w
    ph_nodes, ph_w = np.polynomial.legendre.leggauss(12)
    ph_pts = 0.5 * math.pi * (ph_nodes + 1.0); ph_wt = 0.5 * math.pi * ph_w

    p_vec = np.array([p_mag, 0.0, 0.0, 0.0])
    p2 = p_mag * p_mag
    A_vec = np.array([0.0, 1.0, 0.0, 0.0])
    inv_8pi3 = 1.0 / (8.0 * (math.pi ** 3))

    # Exact tadpole at T=1:
    # For n_pol = 3: sum_u (u.A)^2 - |u|^2 |A|^2 = A.(P_perp A) - 3 = (3/4 - 3) = -9/4 -> -9/(16 pi^2)
    # For n_pol = 4: sum_u (u.A)^2 - |u|^2 |A|^2 = 1 - 4 = -3 -> -12/(16 pi^2) = -3/(4 pi^2)!
    tad_exact = (-9.0 / (16.0 * math.pi**2)) if n_pol == 3 else (-12.0 / (16.0 * math.pi**2))

    Vfun = V3_dT if mode == "deturck" else V3_YM
    sun_total = 0.0
    for th, wth in zip(th_pts, th_wt):
        sth = math.sin(th); cth = math.cos(th)
        w_th = (sth * sth) * wth
        for ph, wph in zip(ph_pts, ph_wt):
            sph = math.sin(ph); cph = math.cos(ph)
            w_ang = w_th * sph * wph * inv_8pi3
            khat = np.array([cth, sth * cph, sth * sph, 0.0])
            if n_pol == 3:
                Pk = np.eye(4) - np.outer(khat, khat)
                ev, ec = np.linalg.eigh(Pk)
                pols = ec[:, ev > 0.5].T
            else:
                pols = np.eye(4)
            for r, wr in zip(r_pts, r_wt):
                k_vec = r * khat; k2 = r * r
                q = p_vec + k_vec; q2 = float(np.dot(q, q))
                Pq = P_perp_mat(q)
                c_val = 0.0
                for uv in pols:
                    v1 = Vfun(p_vec, A_vec, k_vec, uv)
                    b1 = v1 if mode == "deturck" else (Pq @ v1)
                    v2 = Vfun(q, b1, -k_vec, uv)
                    c_val += float(np.dot(A_vec, v2))
                alpha = p2 + k2 - q2
                iu = (1.0 + 0.5 * alpha + (alpha * alpha) / 6.0) if abs(alpha) < 1e-8 else ((math.exp(alpha) - 1.0) / alpha)
                sun_total += 16.0 * w_ang * (r ** 3) * wr * math.exp(-2.0 * k2) * c_val * iu
    return tad_exact + sun_total, tad_exact, sun_total

print("\n================================================================================================================", flush=True)
print("ROUND 605B: EXACT 4D CONTINUUM 1-LOOP c_B = 2 * lim_{p->0} (F(p)-F(0))/p^2!", flush=True)
print("            Benchmarks: 11/(3*pi^2)=0.371506 (22/(6*pi^2)), 3/pi^2=0.303964 (18/(6*pi^2)), 17/(6*pi^2)=0.287077", flush=True)
print("================================================================================================================", flush=True)

for mode, n_pol, label in [
    ("deturck", 4, "EXACT LUSCHER-DE TURCK FLOW + FULL Delta_{A_0} (n_pol=4, 100% GAUGE-COVARIANT!)"),
    ("deturck", 3, "EXACT LUSCHER-DE TURCK FLOW + TRANSVERSE Delta_B (n_pol=3!)"),
]:
    f0, tad0, sun0 = eval_TdFdT_exact(0.0, mode=mode, n_pol=n_pol)
    print("\n--- %s ---" % label, flush=True)
    print("  p = 0 GAUGE-INVARIANCE CHECK: Tad=%+.10f  Sun=%+.10f  SUM=%+.2e" % (tad0, sun0, f0), flush=True)
    for pm in [0.1, 0.05, 0.02]:
        fp, _, _ = eval_TdFdT_exact(pm, mode=mode, n_pol=n_pol)
        cb_est = 2.0 * (fp - f0) / (pm * pm)
        print("  p = %.3f -> c_B = %+.8f   (c_B * pi^2 = %+.6f,  c_B * 6*pi^2 = %+.6f)" % (
            pm, cb_est, cb_est * (math.pi ** 2), cb_est * 6.0 * (math.pi ** 2)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
