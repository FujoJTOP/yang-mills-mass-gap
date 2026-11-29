import numpy as np, io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.3 GB")
print("=" * 78)
print("Multi-matrix Itzykson-Zuber for SU(2):  CLOSED FORM")
print("  int dU exp( beta * sum_i (1/2)tr(U A U^-1 B_i) )")
print("  claim:  exp(beta * w_A * sum_i w_i) * sinh(beta*|v_A|*|V|)/(beta*|v_A|*|V|)")
print("          where  B_i = (w_i, vec_i) as a unit quaternion,  V = sum_i vec_i")
print("          and    A   = (w_A,  vec_A)")
print("=" * 78)
print()
rng = np.random.default_rng(2026)


def rand_quat(n):
    q = rng.normal(size=(n, 4))
    return q / np.linalg.norm(q, axis=1, keepdims=True)


def q2m(q):
    w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    M = np.empty((q.shape[0], 2, 2), dtype=complex)
    M[:, 0, 0] = w + 1j * z
    M[:, 0, 1] = y + 1j * x
    M[:, 1, 0] = -y + 1j * x
    M[:, 1, 1] = w - 1j * z
    return M


def closed(A, Bs, beta):
    wA = A[0]
    vA = np.array(A[1:])
    ws = np.array([b[0] for b in Bs])
    V = np.array([b[1:] for b in Bs]).sum(axis=0)
    x = beta * np.linalg.norm(vA) * np.linalg.norm(V)
    g = 1.0 if abs(x) < 1e-12 else np.sinh(x) / x
    return np.exp(beta * wA * ws.sum()) * g


N = 400000
print("  %-8s %-6s %-20s %-20s %-12s" % ("beta", "nB", "MonteCarlo", "closed form", "rel.diff"))
for beta in (1.0, 3.0):
    for nB in (1, 2, 3):
        A = rand_quat(1)[0]
        Bq = rand_quat(nB)
        U = rand_quat(N)
        UM = q2m(U)
        AM = q2m(A[None, :])[0]
        UAU = UM @ AM @ np.conj(np.transpose(UM, (0, 2, 1)))
        tot = np.zeros(N)
        for k in range(nB):
            Bk = q2m(Bq[k][None, :])[0]
            tot += 0.5 * np.real(np.trace(UAU @ Bk, axis1=1, axis2=2))
        mc = np.mean(np.exp(beta * tot))
        cf = closed(A, Bq, beta)
        print("  %-8.1f %-6d %-20.10e %-20.10e %-12.3e"
              % (beta, nB, mc, cf, abs(mc - cf) / abs(cf)))
print()
print("  if rel.diff is at the Monte-Carlo level, the closed form holds.")
