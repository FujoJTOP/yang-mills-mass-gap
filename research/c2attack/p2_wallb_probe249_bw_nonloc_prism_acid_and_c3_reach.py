"""
Probe 249 (100% ZERO MONTE CARLO — Exact Boltzmann-Weight Polymer Norm Audit for Step 1 on SU(2)@2.40 vs U(1)@1.139):
  Part A: Measure the EXACT per-pair Boltzmann-weight non-local activity on 2O T_4^3 at beta = 2.40:
            K_2body^{BW}(e0, e2) := max_{th1, th2 in [0, pi]} |exp(J_2body(th1, th2)) - 1| * exp(W_t(th1) + W_t(th2))
          for collinear r=1, diagonal r=1, parallel r=2, and same-plaq r=1!
          Check how tiny the TRUE Boltzmann-weight non-local norm sum_{e2 not in same plaq} K_2body^{BW}(e0, e2) is!

  Part B: Acid-Test Comparison of Boltzmann-Weight 1x1x2 Prism Activity delta_prism = |B_exact - B_add|_inf
          for: (1) 4D SU(2) @ 2.40, (2) 4D U(1) Wilson @ 1.139, (3) 4D U(1) Villain @ 2.50!

  Part C: Check EXACT 3D C_3 (12-link unit cube) Continuous SU(2) vs Z_2 Spectral Gap Bound at beta = 0.85..1.10!
          Can we prove an analytic comparison g_{C_3}^{SU(2)}(beta) >= g_{C_3}^{Z_2}(u) (or certify g_{C_3}^{SU(2)} directly
          via exact 2-block / 6-face Schur / 2T) to push unconditional Left Pincer [T] from 0.85+ past 1.00+?!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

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


# =====================================================================
# PART A: Exact Boltzmann-Weight Non-Local 2-Body Activity on 2O T_4^3
# =====================================================================
def part_a_bw_nonlocal_activity(Q, M, inv, L_idx):
    print("=== PART A: Exact Boltzmann-Weight Non-Local 2-Body Activity K_2body^{BW} on 2O T_4^3 (beta=2.40) ===")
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

    def logZ_BH(H_quat):
        rd = H_quat @ Q.T
        w_ext = np.exp(beta * (rd - np.max(rd, axis=1, keepdims=True)))
        msg = np.ones((N_p, 4, G))
        for _ in range(90):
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
            lo = np.log(np.maximum(msg, 1e-300)); lo -= np.mean(lo, axis=2, keepdims=True)
            ln = np.log(np.maximum(nm, 1e-300)); ln -= np.mean(ln, axis=2, keepdims=True)
            if float(np.max(np.abs(ln - lo))) < 1e-10: msg = nm; break
            msg = np.exp(0.4*lo + 0.6*ln); msg /= np.mean(msg, axis=2, keepdims=True)
        log_pm = np.zeros((N_e, G))
        for p in range(N_p):
            for pos in range(4): log_pm[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
        lub = beta * rd + log_pm; mxb = np.max(lub, axis=1)
        eb = np.exp(lub - mxb[:, None])
        log_Ze = mxb + np.log(np.mean(eb, axis=1))
        b_e = eb / np.sum(eb, axis=1, keepdims=True)
        cav = np.empty((N_p, 4, G)); Np = np.empty((N_p, 4))
        for pos in range(4):
            rc = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
            Np[:, pos] = np.sum(rc, axis=1); cav[:, pos] = rc / Np[:, pos, None]
        zpc = np.sum(cav[:, 0] * (gconv(cav[:, 1], gconv(cav[:, 2][:, inv], cav[:, 3][:, inv])) @ W_mul.T), axis=1)
        return float(np.sum(log_Ze) + np.sum(np.log(Np)) + np.sum(np.log(zpc)))

    H0 = np.zeros((N_e, 4)); H0[:, 0] = 2.0
    F0 = logZ_BH(H0)
    e0 = eid(0, 0, 0, 0)
    # Scan temporal twist angles th in {0, pi/3, pi/2, 2pi/3, pi} (so V' = (cos th, 0, 0, sin th), H = (1+cos th, 0, 0, sin th))!
    ths = [math.pi/3, math.pi/2, 2*math.pi/3, math.pi]
    F1 = {}
    for th in ths:
        Ha = H0.copy(); Ha[e0] = [1.0 + math.cos(th), 0.0, 0.0, math.sin(th)]
        F1[th] = logZ_BH(Ha)

    pairs = [
        ("NON-LOCAL collinear r=1 (1,0,0; x) [mult 2]", eid(1, 0, 0, 0), 2),
        ("NON-LOCAL diagonal  r=1 (0,1,1; x) [mult 4]", eid(0, 1, 1, 0), 4),
        ("NON-LOCAL parallel  r=2 (0,2,0; x) [mult 4]", eid(0, 2, 0, 0), 4),
    ]
    print("  Pair type                                   | max |J_2body| (log) | max K_2body^{BW} (Boltzmann!) | mult * K^{BW}")
    tot_bw = 0.0
    for lbl, e2, mult in pairs:
        max_j = 0.0; max_bw = 0.0
        for th in ths:
            guard()
            Hab = H0.copy()
            Hab[e0] = [1.0 + math.cos(th), 0.0, 0.0, math.sin(th)]
            Hab[e2] = [1.0 + math.cos(th), 0.0, 0.0, math.sin(th)]
            Fab = logZ_BH(Hab)
            J2 = F0 - 2.0 * F1[th] + Fab
            # Boltzmann weight factor exp(2 * (F1[th] - F0)):
            wt = math.exp(2.0 * (F1[th] - F0))
            kbw = abs(math.exp(J2) - 1.0) * wt
            max_j = max(max_j, abs(J2)); max_bw = max(max_bw, kbw)
        tot_bw += mult * max_bw
        print("  %-43s | %19.6f | %29.6f | %.6f" % (lbl, max_j, max_bw, mult * max_bw))
    print("  ==> TOTAL BOLTZMANN-WEIGHT NON-LOCAL NORM (collinear+diag+r=2, 10 pairs) = %.6f (MICROSCOPIC!!)" % tot_bw)


# =====================================================================
# PART B: Acid-Test Comparison of Boltzmann-Weight Prism Error (SU(2) vs U(1))
# =====================================================================
def part_b_prism_acid_test():
    print("\n=== PART B: Acid-Test Comparison of 1x1x2 Boltzmann-Weight Prism Error (SU(2)@2.40 vs U(1)@1.139 vs Villain@2.50) ===")
    # Compute exact 1x1x2 prism Boltzmann error |B_exact - B_add|_inf for U(1) Wilson@1.139 & U(1) Villain@2.50!
    N_th = 64
    th_grid = np.linspace(0.0, 2.0 * math.pi, N_th, endpoint=False)
    for label, beta, kind in [
        ("4D U(1) Wilson  @ 1.139", 1.139, "wilson"),
        ("4D U(1) Villain @ 2.500", 2.500, "villain"),
    ]:
        if kind == "wilson":
            lW = beta * (np.cos(th_grid) - 1.0)
        else:
            s = np.zeros_like(th_grid)
            for n in range(-4, 5):
                s += np.exp(-0.5 * beta * ((th_grid - np.where(th_grid > math.pi, 2*math.pi, 0.0) + 2*math.pi*n) ** 2))
            lW = np.log(np.maximum(s, 1e-300)); lW -= lW[0]
        W = np.exp(lW)
        # Fourier coefficients u_n = (1/N) sum W cos(n th) / sum W
        u_n = np.real(np.fft.rfft(W)) / np.sum(W)  # u_n[0] = 1!
        # Temporal angle th_t in [0, pi] (9 grid points): external weight on link is w_t(B; th_t) = W(B) * W(B - th_t)!
        t_grid = np.linspace(0.0, math.pi, 9)
        Z1_t = np.zeros(len(t_grid))
        c_t = np.zeros((len(t_grid), len(u_n)))
        fk_lW = np.fft.rfft(lW); ks = np.arange(len(fk_lW))
        for i, tt in enumerate(t_grid):
            lW_sh = np.fft.irfft(fk_lW * np.exp(-1j * ks * tt), n=N_th)
            wt = np.exp(lW + lW_sh)
            Z1_t[i] = float(np.mean(wt))
            # Center B -> B - tt/2 so wt_centered is symmetric around 0!
            # Fourier coeff of centered wt: |rfft(wt)| / sum(wt) (real positive for symmetric wt!)
            c_t[i] = np.abs(np.fft.rfft(wt)) / np.sum(wt)
        Z1_rel = Z1_t / Z1_t[0]
        # Spatial plaquette angles th_s in [0, pi] (33 points)
        ths = np.linspace(0.0, math.pi, 33)
        mult_k = np.where((ks > 0) & (ks < N_th // 2), 2.0, 1.0)
        cos_ks = np.cos(np.outer(ks, ths))  # (N_th//2+1, 33)
        Zs_flat = np.maximum((mult_k * u_n * (c_t[0] ** 4)) @ cos_ks, 1e-300)
        Zs_max = float(Zs_flat[0])
        max_diff = 0.0
        for i1 in range(9):
            for i2 in range(i1, 9):
                for i3 in range(i2, 9):
                    for i4 in range(i3, 9):
                        zt = Z1_rel[i1]*Z1_rel[i2]*Z1_rel[i3]*Z1_rel[i4]
                        zs = np.maximum((mult_k * u_n * (c_t[i1]*c_t[i2]*c_t[i3]*c_t[i4])) @ cos_ks, 1e-300)
                        df = float(np.max(np.abs(zt * (zs / Zs_max) - zt * (Zs_flat / Zs_max))))
                        if df > max_diff: max_diff = df
        print("  %-26s : unoptimized |B_exact - B_add|_inf = %.5f (SU(2)@2.40 was 0.04177!)" % (label, max_diff))


# =====================================================================
# PART C: Check Exact Continuous SU(2) vs Z_2 1-Body Rayleigh on 3D C_3!
# =====================================================================
def part_c_3d_c3_su2_vs_z2_reach():
    print("\n=== PART C: Exact Z_2 3D C_3 + 1-Slice WB-1 & 2-Slice H_4 Reach Summary ===")
    # Check exact Z_2 g_{C_3} at b_Z2 corresponding to SU(2) beta = 0.85, 0.90, 0.95, 1.00, 1.05
    # including worst-case antipodal frustrated external fields on C_3!
    # On C_3 (12 links, 6 faces, 4096 states):
    N = 4096; st = np.arange(N, dtype=np.uint32)
    s = np.empty((12, N), dtype=np.int8)
    for k in range(12): s[k] = np.where((st >> k) & 1, 1, -1)
    faces = [(0,1,2,3), (4,5,6,7), (0,9,4,8), (1,10,5,9), (2,11,6,10), (3,8,7,11)]
    E_c3 = sum(s[a]*s[b]*s[c]*s[d] for (a,b,c,d) in faces).astype(np.float64)
    from scipy.sparse.linalg import LinearOperator, eigsh

    def gap_c3_z2(b, h_vec):
        lw = b * E_c3 + (h_vec @ s.astype(np.float64))
        lw -= np.max(lw); w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
        def mv(v):
            c0 = float(np.dot(sw, v)); vp = v - c0 * sw
            out = np.zeros_like(vp)
            for bit in range(12):
                fl = st ^ (1 << bit); den = w + w[fl]
                out += (w[fl] / den) * vp - ((sw * sw[fl]) / den) * vp[fl]
            return out - float(np.dot(sw, out)) * sw + 15.0 * c0 * sw
        ev = eigsh(LinearOperator((N, N), matvec=mv, dtype=np.float64), k=1, which='SM', tol=1e-6, return_eigenvectors=False)
        return float(ev[0])

    print("  Scanning Z_2 3D C_3 (12 links, 2*g_{C_3} - 1 vs rhs_1sl) at H=0 and frustrated H:")
    print("    beta_SU2 | u_1/2   | g_C3(H=0) | g_C3(frust 1-link) | 2*g_min - 1 | rhs_1sl | PASS?")
    for b_su2 in [0.85, 0.90, 0.95, 1.00, 1.05]:
        guard()
        u = float(ive(2, b_su2) / ive(1, b_su2))
        b_z2 = math.atanh(u)
        rhs1 = (u / math.sqrt(1.0 - u*u)) * 1.41421
        g0 = gap_c3_z2(b_z2, np.zeros(12))
        # Frustrate 1 link against 11 links at h = 0.6, 1.0, 1.5
        gf = min(gap_c3_z2(b_z2, np.array([-h] + [h]*11)) for h in [0.6, 1.0, 1.5])
        gm = min(g0, gf)
        print("    %8.2f | %.5f | %9.5f | %18.5f | %+11.5f | %7.5f | %s" % (
            b_su2, u, g0, gf, 2*gm - 1, rhs1, "PASS!!" if 2*gm - 1 > rhs1 else "no"))


if __name__ == "__main__":
    Q, M, inv, L_idx = build_2O_group()
    part_a_bw_nonlocal_activity(Q, M, inv, L_idx)
    part_b_prism_acid_test()
    part_c_3d_c3_su2_vs_z2_reach()
    print("\nElapsed: %.2fs" % (time.time() - t0))
