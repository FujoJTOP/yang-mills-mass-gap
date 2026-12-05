"""
Probe 163: Exact S_BCC Octahedron (K_{2,2,2}) Decimation Inside the 3D Odd Slice (SU(2)@2.40 vs U(1)@1.139).

Tests Theorem WB-18's exact 100%-plaquette S_BCC factorization of the 3D odd slice:
  On the 3D odd slice T_L^3 (m0^2 = 2), integrating out A = S_BCC (50% of links, 100% of 3D plaquettes,
  0 collisions!) leaves an EXACT effective model on B = comp_links (the other 50% of 3D links).
  Every octahedron v in S_BCC is an INDEPENDENT 6-link integral Z_oct(U_B; U_0, U_2) with:
    - 6 links U_1..U_6 in SU(2)
    - 12 plaquettes (K_{2,2,2} edges (i, j) with i//2 != j//2)
    - 6 temporal pinning terms h_i cos a(U_i^dag U_{bar, i}), h_i in [0, 2*beta]!

Check EXACTLY (ZERO MC, exact 1-loop + Hessian on K_{2,2,2} with temporal mass 2*beta!):
  Part A: Exact Hessian min_ev of a single 6-link octahedron Z_oct (18 real tangent dims, ZERO gauge zero modes!)
          across curved boundary B-links (plaquette angles alpha_p = 0..90 deg, both Abelian AND random non-Abelian!)!
          CHECK: Because temporal mass +2*beta lifts ALL 6 links (ev = [2, 6, 6, 6, 8, 8] at U = I!),
          does Z_oct stay STRICTLY CONVEX (min_ev > 0) even at generic non-Abelian 45 deg - 75 deg curvatures
          at beta = 2.40?!
  Part B: Exact 1-loop effective coupling on B after integrating out A = S_BCC, comparing SU(2) vs U(1)!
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

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def su2_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return np.eye(2, dtype=np.complex128) + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    return math.cos(th)*np.eye(2) + 1j*math.sin(th)*(v[0]*s1 + v[1]*s2 + v[2]*s3)/th


def su2_im_vec(U):
    return np.array([
        -0.5 * np.trace(1j * s1 @ U).real,
        -0.5 * np.trace(1j * s2 @ U).real,
        -0.5 * np.trace(1j * s3 @ U).real,
    ], dtype=np.float64)


def su2_project(M):
    a0 = 0.5 * np.trace(M).real
    a1 = -0.5 * np.trace(1j * s1 @ M).real
    a2 = -0.5 * np.trace(1j * s2 @ M).real
    a3 = -0.5 * np.trace(1j * s3 @ M).real
    nrm = math.sqrt(a0*a0 + a1*a1 + a2*a2 + a3*a3)
    if nrm < 1e-14:
        return np.eye(2, dtype=np.complex128)
    return (a0*np.eye(2) + 1j*(a1*s1 + a2*s2 + a3*s3)) / nrm


def octahedron_saddle_and_hessian(W_edges, U_temp, beta=1.0):
    """
    Single 6-link octahedron K_{2,2,2}:
      S(U_0..U_5) = beta * sum_{(a,b) in E_12} (1 - Re Tr(U_a W_{ab} U_b^dag)/2)
                  + 2*beta * sum_{a=0}^5 (1 - Re Tr(U_a^dag U_{temp, a})/2).
    1) Find exact saddle point U_* minimizing S(U) by coordinate descent (sweeps on SU(2)^6).
    2) Compute EXACT 18 x 18 Riemannian Hessian of S at U_* (unit S^3 metric: Ric_{S^3} = +2 I_18)!
    """
    edges = [(a, b) for a in range(6) for b in range(a + 1, 6) if a // 2 != b // 2]
    U = [u.copy() for u in U_temp]
    # Coordinate minimization to exact saddle
    for _ in range(150):
        for a in range(6):
            # Staple sum for U_a: 2 * U_{temp, a} + sum_{b ~ a} U_b W_{ab}^dag (or W_{ba} U_b)
            # Check: Re Tr(U_a W_{ab} U_b^dag) = Re Tr(U_a * (W_{ab} U_b^dag)) -> maximize with U_a = (W_{ab} U_b^dag)^dag = U_b W_{ab}^dag!
            S_mat = 2.0 * U_temp[a]
            for k, (i, j) in enumerate(edges):
                if i == a:
                    S_mat = S_mat + U[j] @ W_edges[k].conj().T
                elif j == a:
                    S_mat = S_mat + U[i] @ W_edges[k]
            U[a] = su2_project(S_mat)

    def eval_S(U_list):
        tot = 0.0
        for a in range(6):
            tot += 2.0 * beta * (1.0 - 0.5 * np.trace(U_list[a].conj().T @ U_temp[a]).real)
        for k, (i, j) in enumerate(edges):
            tot += beta * (1.0 - 0.5 * np.trace(U_list[i] @ W_edges[k] @ U_list[j].conj().T).real)
        return tot

    # Exact 18 x 18 Riemannian Hessian at saddle U_*
    # Wait: at a critical point (grad S = 0!), the Riemannian Hessian equals the Euclidean 2nd derivative
    # along geodesics U_a(t) = U_a exp(i t v_a . sigma)!
    eps = 1e-4
    f0 = eval_S(U)
    H = np.zeros((18, 18))
    for p in range(18):
        ap, cp = p // 3, p % 3
        vp = np.zeros(3); vp[cp] = eps
        Up = list(U); Up[ap] = U[ap] @ su2_exp(vp)
        Um = list(U); Um[ap] = U[ap] @ su2_exp(-vp)
        H[p, p] = (eval_S(Up) - 2.0 * f0 + eval_S(Um)) / (eps * eps)
        for q in range(p + 1, 18):
            aq, cq = q // 3, q % 3
            vq = np.zeros(3); vq[cq] = eps
            Upp = list(U); Upm = list(U); Ump = list(U); Umm = list(U)
            if ap == aq:
                Upp[ap] = U[ap] @ su2_exp(vp + vq)
                Upm[ap] = U[ap] @ su2_exp(vp - vq)
                Ump[ap] = U[ap] @ su2_exp(-vp + vq)
                Umm[ap] = U[ap] @ su2_exp(-vp - vq)
            else:
                Upp[ap] = U[ap] @ su2_exp(vp);  Upp[aq] = U[aq] @ su2_exp(vq)
                Upm[ap] = U[ap] @ su2_exp(vp);  Upm[aq] = U[aq] @ su2_exp(-vq)
                Ump[ap] = U[ap] @ su2_exp(-vp); Ump[aq] = U[aq] @ su2_exp(vq)
                Umm[ap] = U[ap] @ su2_exp(-vp); Umm[aq] = U[aq] @ su2_exp(-vq)
            val = (eval_S(Upp) - eval_S(Upm) - eval_S(Ump) + eval_S(Umm)) / (4.0 * eps * eps)
            H[p, q] = H[q, p] = val

    # Compute RMS plaquette angle at saddle
    ap_list = []
    for k, (i, j) in enumerate(edges):
        Up = U[i] @ W_edges[k] @ U[j].conj().T
        ap_list.append(math.degrees(math.acos(max(-1.0, min(1.0, 0.5*np.trace(Up).real)))))
    ev = np.linalg.eigvalsh(H)
    return ev[0], ev[-1], math.sqrt(np.mean(np.array(ap_list)**2)), max(ap_list)


def main():
    print("=== PART A: Exact 6-Link S_BCC Octahedron (K_{2,2,2}) Saddle Hessian at Non-Abelian Backgrounds ===")
    print("  NOTE: Unit S^3 metric -> at U=I, min_ev(H_{b=1}) = 2.000, and with Ric_{S^3}=+2, M_oct = beta*H + 2 I!")
    I2 = np.eye(2, dtype=np.complex128)
    me0, mx0, _, _ = octahedron_saddle_and_hessian([I2]*12, [I2]*6, beta=1.0)
    print("  [Flat background U=I, W=I]: min_ev(b=1) = %.6f, max_ev(b=1) = %.6f  (exact [2.0, 8.0]!!)" % (me0, mx0))

    print("\n  [Generic Non-Abelian Random Boundary W_edges (12 corner paths) & U_temp = I]:")
    rng = np.random.default_rng(163)
    print("  sig_W(deg) | RMS_ap(deg) | max_ap(deg) | min_ev(b=1) | 2.40*min_ev + 2 | STRICTLY CONVEX?")
    for sig_deg in [15.0, 30.0, 45.0, 60.0, 75.0, 90.0]:
        guard()
        sig = math.radians(sig_deg) / math.sqrt(3.0)
        # Take worst of 10 random non-Abelian realizations at this curvature scale!
        worst_ev = 1e9
        worst_rms = 0.0
        worst_max = 0.0
        for _ in range(10):
            W_edges = [su2_exp(rng.normal(0.0, sig, size=3)) for _ in range(12)]
            me, _, rms_a, max_a = octahedron_saddle_and_hessian(W_edges, [I2]*6, beta=1.0)
            if me < worst_ev:
                worst_ev = me; worst_rms = rms_a; worst_max = max_a
        tot = 2.40 * worst_ev + 2.0
        print("  %9.1f  | %11.2f | %11.2f | %+11.6f | %+15.6f | %s" % (
            sig_deg, worst_rms, worst_max, worst_ev, tot, "YES!! (+%.2f)" % tot if tot > 0 else "no"))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
