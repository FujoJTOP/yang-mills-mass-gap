import math, os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

peak_bytes = 200_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2attack61_core as C
import c2attack61_verify as V

tr = C.CB4DJ1Tier(J=3, Nx_in=14, Ns_in=12, Nx_out=28, Ns_out=26, c0_C=0.00, c0_B=0.30)
for m in (0, 1, 2, 3):
    ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr.sec_data[m]
    im_B = max(float(np.max(np.abs(B.imag))) if B.size else 0.0 for B in Bb)
    im_C = max(float(np.max(np.abs(B.imag))) if B.size else 0.0 for B in Cb)
    im_CB = float(np.max(np.abs(CB.imag)))
    im_CC = float(np.max(np.abs(CC.imag)))
    print(f"m={m}: max|Bb.imag|={im_B:.2e}, max|Cb.imag|={im_C:.2e}, max|CB.imag|={im_CB:.2e}, max|CC.imag|={im_CC:.2e}", flush=True)

# Check if Bb/Cb across m=0..3 are identical subspaces (same span up to unitary)!
# Specifically check for each s_val in (0, 1, 2, 3), compare all Bb[a] that have same rank!
by_rk = {}
for m in (0, 1, 2, 3):
    Bb = tr.sec_data[m][2]
    for a in (0, 3, 4):
        rk = Bb[a].shape[0]
        by_rk.setdefault(rk, []).append((m, a, Bb[a]))
for rk, lst in sorted(by_rk.items()):
    B0 = lst[0][2]
    diffs = []
    for (m, a, B) in lst[1:]:
        # Check if B == B0 directly or B == B0.conj() or B = Q @ B0!
        d_dir = float(np.max(np.abs(B - B0)))
        d_cnj = float(np.max(np.abs(B - B0.conj())))
        Q = (B * tr.W_o[None, :]) @ B0.conj().T
        d_sp = float(np.max(np.abs(B - Q @ B0)))
        diffs.append(f"(m={m},a={a}):dir={d_dir:.1e},cnj={d_cnj:.1e},span={d_sp:.1e}")
    print(f"rk={rk} (ref m={lst[0][0]},a={lst[0][1]}): " + " | ".join(diffs), flush=True)
