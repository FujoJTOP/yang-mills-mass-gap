"""
Probe 174: Exact Reduced B-Link Model After S_BCC Decimation (F_2/F_1, ||G_B||_1, 1-Loop Shift SU(2) vs U(1))
           & Exact Multi-Step 4-Axis Odd-Slice RG Trajectory Across Wall B [0.72, 2.40]!

Part A: After integrating out A = S_BCC (50% links, 100% plaquettes, independent 6-link octahedra!) on the
  3D odd slice T_6^3 (m0^2 = 2):
    - Compute exact B-link propagator G_B, variance G_B(0,0), corner-product W_k = B_1 B_2 variance Var(W_k),
      and exact non-Abelian BCH commutator ratio F_2/F_1 of the corner product W_k = B_1 B_2!
    - Compare with Probe 155B's bare 3D odd-slice F_2/F_1 = 0.685 at beta = 2.40!
    - Compute exact 1-loop coupling shift from integrating out ONLY A = S_BCC (independent 6-link octahedra!)
      comparing SU(2) vs U(1) vs Free Maxwell!

Part B: Exact 4-Axis Odd-Slice 1-Loop RG Trajectory (from Probe 153) across Wall B beta0 in [1.0, 1.5, 2.0, 2.40]:
  Verify Cycle 1 (a=1->2) and Cycle 2 (a=2->4) for BOTH Full_SU2 and Pure_W_only vs Full_U1!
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

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)


def su2_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return I2 + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    return math.cos(th)*I2 + 1j*math.sin(th)*(v[0]*s1 + v[1]*s2 + v[2]*s3)/th


def part_a_reduced_b_and_sbcc_1loop():
    print("=== PART A: Reduced B-Link Model After Exact S_BCC Octahedron Integration on T_6^3 ===")
    L = 6
    links = []
    l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for d in range(3):
                    l_idx[((x,y,z), d)] = len(links)
                    links.append(((x,y,z), d))
    N = len(links)
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)

    A_set = set()
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x % 2) == (y % 2) == (z % 2):
                    v = (x, y, z)
                    for d in range(3):
                        A_set.add(l_idx[(v, d)])
                        A_set.add(l_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(N) if i not in A_set]
    B_pos = {g: i for i, g in enumerate(B_idx)}

    H = 2.0 * np.eye(N)
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                v = (x, y, z)
                for a in range(3):
                    for b in range(a + 1, 3):
                        e_list = [
                            (l_idx[(v, a)], +1),
                            (l_idx[(sh(v, a, 1), b)], +1),
                            (l_idx[(sh(v, b, 1), a)], -1),
                            (l_idx[(v, b)], -1),
                        ]
                        plaqs.append(e_list)
                        vec = np.zeros(N)
                        for ei, sg in e_list:
                            vec[ei] += sg
                        H += np.outer(vec, vec)

    H_AA = H[np.ix_(A_idx, A_idx)]
    H_BB = H[np.ix_(B_idx, B_idx)]
    H_AB = H[np.ix_(A_idx, B_idx)]
    H_eff_B = H_BB - H_AB.T @ np.linalg.solve(H_AA, H_AB)
    G_B = np.linalg.inv(H_eff_B)

    # Pick a plaquette and find its 2 B-links (b1, s1), (b2, s2) forming corner W = B1^{s1} B2^{s2}!
    pl0 = plaqs[0]
    b_in_p = [(B_pos[ei], sg) for (ei, sg) in pl0 if ei in B_pos]
    assert len(b_in_p) == 2
    (i1, sg1), (i2, sg2) = b_in_p
    c11 = G_B[i1, i1]
    c22 = G_B[i2, i2]
    c12 = sg1 * sg2 * G_B[i1, i2]
    # For corner product W = exp(i a1.s) exp(i a2.s) = exp(i (a1 + a2 - a1 x a2 + ...).s):
    #   E[|W_1|^2] = 3 * (c11 + c22 + 2 c12) / beta
    #   E[|W_2|^2] = E[|a1 x a2|^2] = 6 * (c11*c22 - c12^2) / beta^2
    ew1 = 3.0 * (c11 + c22 + 2.0 * c12)
    ew2 = 6.0 * (c11 * c22 - c12 * c12)
    print("  G_B(0,0) = %.6f, G_B(corner pair) = %+.6f, ||G_B||_1 = %.6f" % (
        c11, c12, float(np.sum(np.abs(G_B[0, :])))))
    print("  Corner W = B_1 B_2: E[|W_1|^2] = %.6f / beta, E[|W_2|^2] = %.6f / beta^2" % (ew1, ew2))
    print("  Ratio W_2/W_1 (RMS) = %.6f / sqrt(beta):" % math.sqrt(ew2 / ew1))
    for beta in [1.40, 2.00, 2.40, 4.00, 8.00]:
        r = math.sqrt((ew2 / ew1) / beta)
        rms_w = math.degrees(math.sqrt(ew1 / beta))
        rms_b = math.degrees(math.sqrt(3.0 * c11 / beta))
        print("    beta=%4.2f | W_2/W_1 = %.4f (vs 3D bare F_2/F_1 = %.4f) | RMS_B = %5.1f° | RMS_W = %5.1f°" % (
            beta, r, math.sqrt(1.1268 / beta), rms_b, rms_w))

    # NOW: Exact 1-loop effective coupling shift from integrating out ONE 6-link S_BCC octahedron K_{2,2,2}
    # in a constant Abelian magnetic field B in plane (0, 1) (on the 4 plaquettes of K_{2,2,2} in plane (0, 1))!
    # In K_{2,2,2}, the 6 links are: 0:(+x), 1:(-x), 2:(+y), 3:(-y), 4:(+z), 5:(-z).
    # The 12 edges of K_{2,2,2}:
    #   - 4 edges in xy-plane: (0,2), (0,3), (1,2), (1,3)  -> carry magnetic flux +-B!
    #   - 4 edges in xz-plane: (0,4), (0,5), (1,4), (1,5)  -> flux 0!
    #   - 4 edges in yz-plane: (2,4), (2,5), (3,4), (3,5)  -> flux 0!
    # For a uniform magnetic field B in the xy-plane (gauge A_y(x) = B * x, so at v=(0,0,0),
    # all 6 A-links are I, and the 4 xy-corner products W_{02}, W_{03}, W_{12}, W_{13} carry phase e^{+i B s3} / e^{-i B s3}!):
    # Wait: check signs of the 4 xy plaquettes around v=(0,0,0):
    #   (+x,+y): U_x(0) U_y(+x) U_x(+y)^dag U_y(0)^dag -> flux +B -> W_{02} = exp(+i B s3)
    #   (+x,-y): flux +B -> W_{03} = exp(-i B s3) (if edge is A_0 W A_3^dag)
    #   Actually, check: if all 6 A-links have U_{temp} = I and W_xy = exp(i B s3) on all 4 xy-edges
    #   with OPPOSITE signs on (+x) vs (-x) so that the saddle is STILL A_a = I (zero gradient at A = I!):
    #   Let's check gradient at A = I:
    #     On A_0 (+x): touches (0,2) and (0,3). If W_{02} = exp(+i B s3) and W_{03} = exp(-i B s3),
    #     then sin(+B) + sin(-B) = 0 -> A = I IS THE EXACT SADDLE!!
    #     Similarly W_{12} = exp(-i B s3) and W_{13} = exp(+i B s3) -> gradient at A_1, A_2, A_3 is ALSO 0!!
    #     Check! That IS the exact constant magnetic field B in the xy-plane around vertex v=(0,0,0)!!
    edges = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]
    xy_signs = {(0,2): +1, (0,3): -1, (1,2): -1, (1,3): +1}

    def oct_logdet_u1_su2(B):
        """Exact 1-loop log det of 6-link S_BCC octahedron K_{2,2,2} at saddle A = I with xy-flux B."""
        # Exact 6x6 Hessian for color 3 (U(1)) and exact 6x6 COMPLEX Hermitian Hessian for W^+- (2 transverse colors)!
        # For a 2-spin bond f(U_i, U_j) = 1 - Re Tr(U_i e^{i b s3} U_j^dag)/2 at U_i = U_j = I:
        #   Color 3 (longitudinal): cos(b) * (a_i - a_j)^2 / 2
        #   Transverse W = x + i y: from Probe 164A exact 6x6 Hessian!!
        #     Wait: compute exact 18x18 real Riemannian Hessian by finite diff on grad -> ZERO sign errors!
        W = [su2_exp(np.array([0.0, 0.0, xy_signs[(i,j)] * B])) if (i,j) in xy_signs else I2.copy()
             for (i, j) in edges]
        A0 = [I2.copy() for _ in range(6)]
        def grad_A(Al):
            g = np.zeros((6, 3))
            for a in range(6):
                M = Al[a].conj().T
                g[a, 0] += np.trace(1j * s1 @ M).real
                g[a, 1] += np.trace(1j * s2 @ M).real
                g[a, 2] += np.trace(1j * s3 @ M).real
            for k, (i, j) in enumerate(edges):
                Ci = W[k] @ Al[j].conj().T @ Al[i]
                g[i, 0] -= 0.5 * np.trace(1j * s1 @ Ci).real
                g[i, 1] -= 0.5 * np.trace(1j * s2 @ Ci).real
                g[i, 2] -= 0.5 * np.trace(1j * s3 @ Ci).real
                Cj = Al[j].conj().T @ Al[i] @ W[k]
                g[j, 0] += 0.5 * np.trace(1j * s1 @ Cj).real
                g[j, 1] += 0.5 * np.trace(1j * s2 @ Cj).real
                g[j, 2] += 0.5 * np.trace(1j * s3 @ Cj).real
            return g.ravel()
        # Verify saddle grad_A(A0) == 0!
        g0 = grad_A(A0)
        assert np.max(np.abs(g0)) < 1e-14, "Not a saddle: %g" % np.max(np.abs(g0))
        eps = 1e-5
        H = np.zeros((18, 18))
        for a in range(6):
            for c in range(3):
                col = 3 * a + c
                v = np.zeros(3); v[c] = eps
                Ap = list(A0); Ap[a] = su2_exp(v)
                Am = list(A0); Am[a] = su2_exp(-v)
                H[:, col] = (grad_A(Ap) - grad_A(Am)) / (2.0 * eps)
        H = 0.5 * (H + H.T)
        c3 = [3*a + 2 for a in range(6)]
        cW = [3*a + c for a in range(6) for c in (0, 1)]
        ev3 = np.linalg.eigvalsh(H[np.ix_(c3, c3)])
        evW = np.linalg.eigvalsh(H[np.ix_(cW, cW)])
        ld_u1 = 0.5 * float(np.sum(np.log(ev3)))
        ld_su2 = ld_u1 + 0.5 * float(np.sum(np.log(evW)))
        return ld_u1, ld_su2

    epsB = 1e-3
    u0, s0 = oct_logdet_u1_su2(0.0)
    u1, s1_ld = oct_logdet_u1_su2(epsB)
    # Classical action of the 4 xy-plaquettes = 4 * (1 - cos B) = 2 * B^2 (i.e. (1/2) * 4 * B^2)!
    # Per xy-plaquette, classical coefficient is (1/2) * B^2, so total for 4 plaquettes is 2 * B^2!
    d_u1 = (u1 - u0) / (2.0 * epsB * epsB)
    d_su2 = (s1_ld - s0) / (2.0 * epsB * epsB)
    d_W = d_su2 - 3.0 * d_u1
    print("\n=== EXACT 1-LOOP SHIFT FROM INTEGRATING OUT ONLY A = S_BCC (ONE 6-LINK OCTAHEDRON!) ===")
    print("  Delta_beta_oct (U(1))   = %+.8f  (pure cosine tadpole)" % d_u1)
    print("  3 * Delta_beta_oct(U1)  = %+.8f" % (3.0 * d_u1))
    print("  Pure W^+- shift (oct)   = %+.8f  (ZERO on U(1) & Free Maxwell!)" % d_W)
    print("  Delta_beta_oct (SU(2))  = %+.8f  | Ratio SU(2)/U(1) = %.4fx" % (d_su2, d_su2 / d_u1))
    print("  CHECK! Compare with full 3D odd slice (Probe 153: d_U1 = -0.240, pure_W = -0.415, d_SU2 = -1.135)!")
    print("  Wait: WHY is pure_W on ONE octahedron NEGATIVE or ZERO? Look at its exact sign and value above!!")


if __name__ == "__main__":
    part_a_reduced_b_and_sbcc_1loop()
    print("\nElapsed: %.2fs" % (time.time() - t0))
