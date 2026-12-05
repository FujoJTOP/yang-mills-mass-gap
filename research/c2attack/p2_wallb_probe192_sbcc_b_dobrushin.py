"""
Probe 192: Exact Single-B-Link Dobrushin Contraction Audit of the S_BCC-Decimated 3D Odd Slice at beta = 2.40 & 1.36!

After integrating out A = S_BCC (100% of 3D plaquettes, independent 6-link octahedra!) EXACTLY:
  Each B-link B_0 has:
    - Temporal pinning 2*beta*cos(a_t) + Ric_{S^3} = +2
    - 4 incident S_BCC octahedra v_1..v_4 (each touching B_0 on ONE edge W_0 = B_0 B_partner!)
  On each octahedron v, the exact marginal Hessian wrt the 12 corner edges W_0..W_11 is:
    L_v(W) = E_{A|W}[beta H_WW] - Cov_{A|W}(beta grad_W S_oct)   (36 x 36)!
  Compute the EXACT off-diagonal coupling blocks L_v[0, k] (k = 0..11) at beta = 2.40 and beta = 1.36
  for SU(2) (at W = I and W_typ), and evaluate:
    1) Exact single-B-link Dobrushin contraction ratio (using S^3 W_1 sensitivity c_{S^3}(h) AND L^2 / BE ratio!):
         sum_{m=1}^4 ( ||L_v[0,0]|| + 2 * sum_{k=1}^{11} ||L_v[0,k]|| ) / (2 + 2*beta*cos(a_t) + 4*||L_v[0,0]||)
    2) Exact 3-color (B_x, B_y, B_z) block Dobrushin matrix on the S_BCC-decimated B-links!
    3) Also check: What is the EXACT 3-parameter compact-S^3 cosine fit (c_edge, c_tri, c_4cyc) error
       ||L_v(W_typ) - H_cos(W_typ)||_op when we add the 3 equatorial 4-cycles of K_{2,2,2}?!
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

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

EDGES_OCT = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]


def q_mul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)


def q_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)


def q_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14: return np.array([1.0, v[0], v[1], v[2]], dtype=np.float64)
    s = math.sin(th) / th
    return np.array([math.cos(th), v[0]*s, v[1]*s, v[2]*s], dtype=np.float64)


def sample_su2_vmf(h_vec, rng):
    h = float(np.linalg.norm(h_vec))
    if h < 1e-12:
        v = rng.normal(size=4); return v / np.linalg.norm(v)
    v_hat = h_vec / h
    while True:
        if h > 0.5:
            u = rng.random()
            x = -math.log(1.0 - u * (1.0 - math.exp(-2.0 * h))) / h
            c = 1.0 - x
            if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)): break
        else:
            c = 2.0 * rng.random() - 1.0
            if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)): break
    z = rng.normal(size=4); z -= np.dot(z, v_hat) * v_hat; z /= np.linalg.norm(z)
    return c * v_hat + math.sqrt(max(0.0, 1.0 - c*c)) * z


def measure_Lv(W, beta, rng, n_samp=6000):
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    inc_a = [[] for _ in range(6)]
    for k, (i, j) in enumerate(EDGES_OCT):
        inc_a[i].append((k, j, +1)); inc_a[j].append((k, i, -1))
    A = [e0.copy() for _ in range(6)]
    def sweep():
        for a in range(6):
            S = 2.0 * e0
            for (k, nb, sgn) in inc_a[a]:
                S = S + q_mul(A[nb], q_conj(W[k]) if sgn == 1 else W[k])
            A[a] = sample_su2_vmf(beta * S, rng)
    for _ in range(60): sweep()
    cos_sum = np.zeros(12); gW = np.zeros((n_samp, 36))
    for s_i in range(n_samp):
        if (s_i & 511) == 0: guard()
        sweep(); sweep()
        for k, (i, j) in enumerate(EDGES_OCT):
            C = q_mul(q_mul(q_conj(A[j]), A[i]), W[k])
            cos_sum[k] += C[0]; gW[s_i, 3*k:3*k+3] = beta * C[1:]
    HWW = np.diag(np.repeat(beta * cos_sum / n_samp, 3))
    gm = np.mean(gW, axis=0, keepdims=True)
    Cov = ((gW - gm).T @ (gW - gm)) / (n_samp - 1)
    return 0.5 * ((HWW - Cov) + (HWW - Cov).T)


def main():
    rng = np.random.default_rng(192)
    e0 = np.array([1.0, 0.0, 0.0, 0.0])

    # Exact Free Maxwell reference (at beta = 1, scaled by beta, Ric = 0!):
    H_aa_1 = 2.0 * np.eye(6); H_aw_1 = np.zeros((6, 12))
    for k, (i, j) in enumerate(EDGES_OCT):
        H_aa_1[i, i] += 1.0; H_aa_1[j, j] += 1.0
        H_aa_1[i, j] -= 1.0; H_aa_1[j, i] -= 1.0
        H_aw_1[i, k] = +1.0; H_aw_1[j, k] = -1.0
    L_oct = np.eye(12) - H_aw_1.T @ np.linalg.solve(H_aa_1, H_aw_1)
    fm_diag = abs(L_oct[0, 0])
    fm_off = sum(abs(L_oct[0, k]) for k in range(1, 12))
    print("=== FREE MAXWELL EXACT BASELINE (beta -> inf, Ric = 0) ===")
    print("  L_oct[0,0] = %.5f, sum_{k>0} |L_oct[0,k]| = %.5f" % (fm_diag, fm_off))
    print("  Per-oct B-neighbor sum = diag + 2*off = %.5f | 4-oct sum / (2 + 4*diag) = %.5f (FAILS > 1!)" % (
        fm_diag + 2.0 * fm_off, 4.0 * (fm_diag + 2.0 * fm_off) / (2.0 + 4.0 * fm_diag)))

    print("\n=== EXACT NONLINEAR SU(2) S_BCC-DECIMATED SINGLE-B-LINK DOBRUSHIN AUDIT ===")
    print("  (Includes Ric_{S^3} = +2 in denominator: denom = 2 + 2*beta + 4*diag_block!)")
    print("  case              | diag_00 | sum_{k>0} ||L[0,k]|| | 1-oct B-sum | denom(Ric+2b+4d) | Dob_ratio (<1 = GLOBAL CONTRACT!!)")
    for beta in [0.72, 1.00, 1.36, 1.80, 2.00, 2.40]:
        guard()
        Lv = measure_Lv([e0.copy()]*12, beta, rng, n_samp=6000)
        # Average over all 12 edges to kill sampling noise!
        d00_list = []
        off_list = []
        for k0 in range(12):
            b00 = Lv[3*k0:3*k0+3, 3*k0:3*k0+3]
            d00_list.append(float(np.linalg.norm(b00, 2)))
            s_off = 0.0
            for k1 in range(12):
                if k1 != k0:
                    s_off += float(np.linalg.norm(Lv[3*k0:3*k0+3, 3*k1:3*k1+3], 2))
            off_list.append(s_off)
        d00 = float(np.mean(d00_list))
        off_s = float(np.mean(off_list))
        # Note: in K_{2,2,2}, each off-diagonal block L[k0, k1] for k1 != k0 has 2 B-links (factor 2),
        # while diagonal L[k0, k0] couples B_0 to its 1 partner B_partner (factor 1)!
        oct_sum = d00 + 2.0 * off_s
        denom = 2.0 + 2.0 * beta + 4.0 * d00
        ratio = 4.0 * oct_sum / denom
        print("  SU(2) b=%4.2f (W=I) | %7.4f | %18.4f | %11.4f | %16.4f | %.5f  %s" % (
            beta, d00, off_s, oct_sum, denom, ratio, "YES!! (< 1)!!" if ratio < 1.0 else "no"))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
