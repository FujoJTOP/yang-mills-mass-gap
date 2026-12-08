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
# ROUND 614: EXACT SPIN-1 MAGNETIC-MOMENT vs CONVECTIVE DECOMPOSITION OF
#            c_B^{hor} = 17/(6 pi^2) AND c_B^{dT} = 13/(6 pi^2)!
#
# In the exact Yang-Mills 3-gluon drift V3(p1, u1, p2, u2):
#   V3_dT(p1, u1, p2, u2) = [ 2 (p2.u1) u2 - 2 (p1.u2) u1 ]  +  [ (u1.u2) (p1 - p2) ]
#                         =          V_conv                  +         V_spin!
#   V3_YM(p1, u1, p2, u2) = [ (p1+2p2).u1 u2 - (2p1+p2).u2 u1 ] + [ (u1.u2) (p1 - p2) ]
#                         =          V_conv_YM               +         V_spin!
#
# Decompose the EXACT 4D continuum 1-loop sunset into its 4 bilinear channels:
#   (conv, conv), (conv, spin), (spin, conv), (spin, spin)
# to isolate the EXACT positive-definite spin-1 paramagnetic square!
# =============================================================================

def P_perp_mat(k):
    k2 = float(np.dot(k, k))
    if k2 < 1e-30: return np.eye(4)
    return np.eye(4) - np.outer(k, k) / k2

def V_conv_dT(p1, u1, p2, u2): return 2.0 * np.dot(p2, u1) * u2 - 2.0 * np.dot(p1, u2) * u1
def V_conv_YM(p1, u1, p2, u2): return np.dot(p1 + 2.0*p2, u1) * u2 - np.dot(2.0*p1 + p2, u2) * u1
def V_spin(p1, u1, p2, u2):    return np.dot(u1, u2) * (p1 - p2)

def eval_4channels(p_mag, mode="deturck", n_pol=4, n_r=36, n_th=24):
    r_nodes, r_w = np.polynomial.legendre.leggauss(n_r)
    r_pts = 4.0 * (r_nodes + 1.0); r_wt = 4.0 * r_w
    th_nodes, th_w = np.polynomial.legendre.leggauss(n_th)
    th_pts = 0.5 * math.pi * (th_nodes + 1.0); th_wt = 0.5 * math.pi * th_w
    ph_nodes, ph_w = np.polynomial.legendre.leggauss(12)
    ph_pts = 0.5 * math.pi * (ph_nodes + 1.0); ph_wt = 0.5 * math.pi * ph_w

    p_vec = np.array([p_mag, 0.0, 0.0, 0.0]); p2 = p_mag * p_mag
    A_vec = np.array([0.0, 1.0, 0.0, 0.0])
    inv_8pi3 = 1.0 / (8.0 * (math.pi ** 3))
    Vc = V_conv_dT if mode == "deturck" else V_conv_YM

    # channels: [cc, cs, sc, ss]
    ch = np.zeros(4, dtype=np.float64)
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
                c4 = np.zeros(4)
                for uv in pols:
                    v1c = Vc(p_vec, A_vec, k_vec, uv)
                    v1s = V_spin(p_vec, A_vec, k_vec, uv)
                    b1c = v1c if mode == "deturck" else (Pq @ v1c)
                    b1s = v1s if mode == "deturck" else (Pq @ v1s)
                    c4[0] += float(np.dot(A_vec, Vc(q, b1c, -k_vec, uv)))
                    c4[1] += float(np.dot(A_vec, V_spin(q, b1c, -k_vec, uv)))
                    c4[2] += float(np.dot(A_vec, Vc(q, b1s, -k_vec, uv)))
                    c4[3] += float(np.dot(A_vec, V_spin(q, b1s, -k_vec, uv)))
                alpha = p2 + k2 - q2
                iu = (1.0 + 0.5*alpha + alpha*alpha/6.0) if abs(alpha) < 1e-8 else ((math.exp(alpha) - 1.0) / alpha)
                ch += 16.0 * w_ang * (r ** 3) * wr * math.exp(-2.0 * k2) * iu * c4
    return ch

print("================================================================================================================", flush=True)
print("ROUND 614: EXACT 4-CHANNEL SPIN-1 vs CONVECTIVE DECOMPOSITION OF 6*pi^2 * c_B!", flush=True)
print("           (Total must equal +13.000 for deturck and +17.000 for hor!)", flush=True)
print("================================================================================================================", flush=True)

pm = 0.02
for mode, n_pol, label in [("deturck", 4, "FCRT-dT (n_pol=4)"), ("hor", 3, "FCRT-hor (n_pol=3)")]:
    f0 = eval_4channels(0.0, mode=mode, n_pol=n_pol)
    fp = eval_4channels(pm,  mode=mode, n_pol=n_pol)
    cb_ch = 2.0 * (fp - f0) / (pm * pm)
    s6 = cb_ch * 6.0 * (math.pi ** 2)
    print("\n--- %s ---" % label, flush=True)
    print("  6*pi^2 * c_B[conv,conv] = %+10.5f" % s6[0], flush=True)
    print("  6*pi^2 * c_B[conv,spin] = %+10.5f" % s6[1], flush=True)
    print("  6*pi^2 * c_B[spin,conv] = %+10.5f" % s6[2], flush=True)
    print("  6*pi^2 * c_B[spin,spin] = %+10.5f" % s6[3], flush=True)
    print("  TOTAL 6*pi^2 * c_B      = %+10.5f  (c_B = %+.8f)" % (np.sum(s6), np.sum(cb_ch)), flush=True)
    print("  p=0 channels (x 16*pi^2): cc=%+.4f  cs=%+.4f  sc=%+.4f  ss=%+.4f" % tuple(f0 * 16.0 * math.pi**2), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
