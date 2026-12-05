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
sw = np.sqrt(tr.W_o)

# Test REAL SVD compression of EVERY (m_glob, a) basis!
for m_glob in (0, 1, 2, 3):
    ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr.sec_data[m_glob]
    for side, bases in [("B", Bb), ("C", Cb)]:
        for a, B in enumerate(bases):
            if B.shape[0] == 0: continue
            rk_c = B.shape[0]
            Ar = np.vstack([B.real, B.imag]) * sw[None, :]
            _, Sr, Vhr = np.linalg.svd(Ar, full_matrices=False)
            rk_r = int(np.sum(Sr > 1e-11 * Sr[0]))
            Phi_r = Vhr[:rk_r, :] / sw[None, :]
            Q = (B * tr.W_o[None, :]) @ Phi_r.T
            err = float(np.max(np.abs(B - Q @ Phi_r)))
            if rk_r != rk_c or err > 1e-11:
                print(f"MISMATCH m={m_glob} {side} a={a}: rk_c={rk_c} rk_r={rk_r} err={err:.2e}", flush=True)
print("REAL SUBSPACE EXACTNESS CHECK COMPLETE (0 mismatches if nothing printed above!)", flush=True)

# Now benchmark REAL float64 assemble_gram vs complex128 assemble_gram_fast AND shared-sector Gram!
# Build canonical shared REAL bases Phi_B[s], Phi_C[s] for s = abs(m_glob - s5_A[a]) in {0, 1, 2, 3, 4}!
# Check: for B-side, raw_B[a] for m_glob depends ONLY on |m_glob - s5_A[a]|! Wait: check whether (m=0, a=3) vs (m=0, a=4) have exact same span!
# Earlier we saw span diff = 2.2e-12! So YES: |m_glob - s5_A[a]| uniquely determines the REAL subspace!
def build_shared_real(side_idx):
    # side_idx=2 for B (s5_A=[0,0,0,1,-1]), side_idx=6 for C (s5_B=[0,0,0,-1,1])
    s5 = [0, 0, 0, 1, -1] if side_idx == 2 else [0, 0, 0, -1, 1]
    by_s = {}
    for m_glob in (0, 1, 2, 3):
        bases = tr.sec_data[m_glob][side_idx]
        for a, B in enumerate(bases):
            if B.shape[0] == 0: continue
            s = abs(m_glob - s5[a])
            if s not in by_s:
                Ar = np.vstack([B.real, B.imag]) * sw[None, :]
                _, Sr, Vhr = np.linalg.svd(Ar, full_matrices=False)
                rk_r = int(np.sum(Sr > 1e-11 * Sr[0]))
                by_s[s] = np.ascontiguousarray(Vhr[:rk_r, :] / sw[None, :])
            else:
                Phi_r = by_s[s]
                Q = (B * tr.W_o[None, :]) @ Phi_r.T
                err = float(np.max(np.abs(B - Q @ Phi_r)))
                assert err < 1e-11, f"Shared s={s} failed for side={side_idx} m={m_glob} a={a}: err={err}"
    return by_s

phiB = build_shared_real(2)
phiC = build_shared_real(6)
print("SHARED REAL BASES VERIFIED < 1e-11! ranks:", {s: phiB[s].shape[0] for s in sorted(phiB)}, flush=True)

# Benchmark: compute ALL 4 sectors' Grams for nd=4 (dW_B_stk) in BOTH ways!
rng = np.random.default_rng(7)
wqs = rng.standard_normal((4, 5, 5, tr.M_o))
wqs = 0.5 * (wqs + np.swapaxes(wqs, 1, 2))

t1 = time.perf_counter()
for _ in range(10):
    res_old = [tr.assemble_gram_fast(tr.sec_gram[m][0], wqs) for m in (0, 1, 2, 3)]
t_old = (time.perf_counter() - t1) / 10.0

# New: assemble ALL distinct (s, t, a, b) blocks ONCE using REAL float64 DGEMM!
# Wait: for m in (0,1,2,3), which (s_a, s_b, a, b) blocks exist?
# s5_A = [0, 0, 0, 1, -1]:
#   m=0: s = [0, 0, 0, 1, 1]
#   m=1: s = [1, 1, 1, 0, 2]
#   m=2: s = [2, 2, 2, 1, 3]
#   m=3: s = [3, 3, 3, 2, 4]
# Notice:
#   - For each s in {0,1,2,3}: blocks ({0,1,2}, {0,1,2}) use Phi[s] x Phi[s] (6 blocks of wqs[:,0..2,0..2]) -> 1 DGEMM per s!
#   - Cross blocks ({0,1,2}, 3) use (s=m, s3=|m-1|); ({0,1,2}, 4) use (s=m, s4=m+1) -> 1 DGEMM each!
#   - Blocks (3,3), (3,4), (4,4) -> tiny!
# EVEN SIMPLER: stack Phi_all = vstack([Phi[0], Phi[1], Phi[2], Phi[3], Phi[4]]) -> shape (45, M_o) REAL float64!
# Wait: for any single w(M_o,), (Phi_all * w) @ Phi_all.T is (45 x 728) @ (728 x 45) = 1.47M FLOPs!
# Across 15 unique (a, b) pairs and nd=4: 60 * 1.47M = 88M FLOPs = 2 ms!!
# Even better: do ONLY the needed (s, t) blocks per (a, b) — OR check Phi_all directly!
Phi_all = np.ascontiguousarray(np.vstack([phiB[s] for s in range(5)]))
Phi_all_T = np.ascontiguousarray(Phi_all.T)
offs_s = [0]
for s in range(5): offs_s.append(offs_s[-1] + phiB[s].shape[0])
R_tot = offs_s[-1]
# Map for each (a, b) with a <= b, which row-subsets of Phi_all are needed!
#   (0..2, 0..2): only diagonal blocks (s, s) for s=0..3! (4*6=24 small blocks, vs full 45x45)
#   Let's benchmark BOTH: (A) per-s real float64, (B) single stacked real DGEMM!
g6_a = np.array([0, 0, 0, 1, 1, 2], dtype=np.intp)
g6_b = np.array([0, 1, 2, 1, 2, 2], dtype=np.intp)
phiB_T = {s: np.ascontiguousarray(phiB[s].T) for s in range(5)}

def assemble_all4_real(wqs_):
    nd = wqs_.shape[0]
    # Step 1: for each s in 0..3, compute 6 (a,b in 0..2) blocks via 1 real DGEMM (nd*6*rs, M_o) @ (M_o, rs):
    w6 = np.ascontiguousarray(wqs_[:, g6_a, g6_b, :])  # (nd, 6, M_o) float64
    diag012 = {}
    for s in range(4):
        Ps = phiB[s]; rs = Ps.shape[0]
        # (nd, 6, rs, M_o) -> (nd*6*rs, M_o) @ (M_o, rs)
        tmp = (w6[:, :, None, :] * Ps[None, None, :, :]).reshape(nd * 6 * rs, tr.M_o)
        diag012[s] = (tmp @ phiB_T[s]).reshape(nd, 6, rs, rs)
    # Step 2: for each m in 0..3, blocks ({0,1,2}, 3), ({0,1,2}, 4), (3,3), (3,4), (4,4):
    # Note: (3,3) for m=0,2 uses s=1; (3,3) for m=1 uses s=0; (4,4) for m=0 uses s=1, etc. -> cache (a,b,sa,sb)!
    out = []
    blk_cache = {}
    for m in range(4):
        s_vec = [m, m, m, abs(m - 1), m + 1]
        offs = [0]
        for a in range(5): offs.append(offs[-1] + phiB[s_vec[a]].shape[0])
        rt = offs[-1]; r0 = offs[1]; r03 = 3 * r0
        G = np.empty((nd, rt, rt), dtype=np.float64)
        b6 = diag012[m]
        for idx_, (a, b_) in enumerate(((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))):
            ra0, ra1 = offs[a], offs[a+1]; rb0, rb1 = offs[b_], offs[b_+1]
            blk = b6[:, idx_]
            G[:, ra0:ra1, rb0:rb1] = blk
            if a != b_: G[:, rb0:rb1, ra0:ra1] = np.swapaxes(blk, 1, 2)
        # ({0,1,2}, 3) and ({0,1,2}, 4):
        Pm = phiB[m]
        for b_ in (3, 4):
            rb0, rb1 = offs[b_], offs[b_+1]; rb = rb1 - rb0; sb = s_vec[b_]
            w3 = np.ascontiguousarray(wqs_[:, :3, b_, :])
            blk3 = ((w3[:, :, None, :] * Pm[None, None, :, :]).reshape(nd * r03, tr.M_o) @ phiB_T[sb]).reshape(nd, r03, rb)
            G[:, :r03, rb0:rb1] = blk3
            G[:, rb0:rb1, :r03] = np.swapaxes(blk3, 1, 2)
        # (3,3), (3,4), (4,4):
        for a in (3, 4):
            ra0, ra1 = offs[a], offs[a+1]; ra = ra1 - ra0; sa = s_vec[a]
            for b_ in range(a, 5):
                rb0, rb1 = offs[b_], offs[b_+1]; sb = s_vec[b_]
                key = (a, b_, sa, sb)
                blk = blk_cache.get(key)
                if blk is None:
                    blk = ((phiB[sa][None, :, :] * wqs_[:, a, b_, None, :]).reshape(nd * ra, tr.M_o) @ phiB_T[sb]).reshape(nd, ra, rb1 - rb0)
                    blk_cache[key] = blk
                G[:, ra0:ra1, rb0:rb1] = blk
                if a != b_: G[:, rb0:rb1, ra0:ra1] = np.swapaxes(blk, 1, 2)
        out.append(0.5 * (G + np.swapaxes(G, 1, 2)))
    return out

t2 = time.perf_counter()
for _ in range(10):
    res_new = assemble_all4_real(wqs)
t_new = (time.perf_counter() - t2) / 10.0

# Also test: what if we use einsum or (M_o, nd*6) layout to avoid 4D broadcast?
def assemble_all4_real_v2(wqs_):
    nd = wqs_.shape[0]
    w6 = np.ascontiguousarray(wqs_[:, g6_a, g6_b, :].reshape(nd * 6, tr.M_o))  # (nd*6, M_o)
    # Wait: for each s, we want sum_j w[k, j] * Ps[p, j] * Ps[q, j] = (Ps * w[k]) @ Ps.T!
    # Loop over k in range(nd*6) vs broadcast: let's test!
    diag012 = {}
    for s in range(4):
        Ps = phiB[s]; PsT = phiB_T[s]; rs = Ps.shape[0]
        arr = np.empty((nd * 6, rs, rs), dtype=np.float64)
        for k in range(nd * 6):
            arr[k] = (Ps * w6[k][None, :]) @ PsT
        diag012[s] = arr.reshape(nd, 6, rs, rs)
    out = []
    blk_cache = {}
    for m in range(4):
        s_vec = [m, m, m, abs(m - 1), m + 1]
        offs = [0]
        for a in range(5): offs.append(offs[-1] + phiB[s_vec[a]].shape[0])
        rt = offs[-1]; r0 = offs[1]; r03 = 3 * r0
        G = np.empty((nd, rt, rt), dtype=np.float64)
        b6 = diag012[m]
        for idx_, (a, b_) in enumerate(((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))):
            ra0, ra1 = offs[a], offs[a+1]; rb0, rb1 = offs[b_], offs[b_+1]
            blk = b6[:, idx_]
            G[:, ra0:ra1, rb0:rb1] = blk
            if a != b_: G[:, rb0:rb1, ra0:ra1] = np.swapaxes(blk, 1, 2)
        Pm = phiB[m]
        for b_ in (3, 4):
            rb0, rb1 = offs[b_], offs[b_+1]; rb = rb1 - rb0; sb = s_vec[b_]; PbT = phiB_T[sb]
            w3 = wqs_[:, :3, b_, :]
            blk3 = np.empty((nd, 3, r0, rb), dtype=np.float64)
            for d_ in range(nd):
                for a_ in range(3):
                    blk3[d_, a_] = (Pm * w3[d_, a_][None, :]) @ PbT
            blk3 = blk3.reshape(nd, r03, rb)
            G[:, :r03, rb0:rb1] = blk3
            G[:, rb0:rb1, :r03] = np.swapaxes(blk3, 1, 2)
        for a in (3, 4):
            ra0, ra1 = offs[a], offs[a+1]; sa = s_vec[a]; Pa = phiB[sa]
            for b_ in range(a, 5):
                rb0, rb1 = offs[b_], offs[b_+1]; sb = s_vec[b_]; PbT = phiB_T[sb]
                key = (a, b_, sa, sb)
                blk = blk_cache.get(key)
                if blk is None:
                    blk = np.empty((nd, ra1 - ra0, rb1 - rb0), dtype=np.float64)
                    for d_ in range(nd):
                        blk[d_] = (Pa * wqs_[d_, a, b_][None, :]) @ PbT
                    blk_cache[key] = blk
                G[:, ra0:ra1, rb0:rb1] = blk
                if a != b_: G[:, rb0:rb1, ra0:ra1] = np.swapaxes(blk, 1, 2)
        out.append(0.5 * (G + np.swapaxes(G, 1, 2)))
    return out

t3 = time.perf_counter()
for _ in range(10):
    res_v2 = assemble_all4_real_v2(wqs)
t_v2 = (time.perf_counter() - t3) / 10.0

print(f"ALL 4 SECTORS (nd=4) Gram assembly: old_complex={t_old*1000:.2f}ms | new_real_v1={t_new*1000:.2f}ms ({t_old/t_new:.2f}x) | new_real_v2={t_v2*1000:.2f}ms ({t_old/t_v2:.2f}x)", flush=True)
