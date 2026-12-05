# Vectorised Haar MC for D(s) = Var_0(S|pi-s) - Var_0(S|s) in 4D SU(2) at beta=0.
# theta-dependence is local: only the 6 plaquettes through the constrained link A matter,
# and Cov(c_p,c_q)=0 unless p,q share a link => D = dVar(Y) + 2 dCov(Y,Z),  Y over P_A, Z over R\P_A.
import time, sys
t0 = time.time()
def guard():
    if time.time() - t0 > 175:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)
import numpy as np
L = 4; B = 400; NBATCH = int(sys.argv[1]) if len(sys.argv) > 1 else 250
peak = B * 4 * L**4 * 4 * 16 * 3
assert peak < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2e GB   N=%d" % (peak / 1e9, B * NBATCH))
rng = np.random.default_rng(999)

def dag(X): return np.conj(np.swapaxes(X, -1, -2))

def haar_batch(n):
    q = rng.normal(size=(n, 4, L, L, L, L, 4))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a, b, c, d = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    U = np.empty((n, 4, L, L, L, L, 2, 2), dtype=np.complex128)
    U[..., 0, 0] = a + 1j * b; U[..., 0, 1] = c + 1j * d
    U[..., 1, 0] = -c + 1j * d; U[..., 1, 1] = a - 1j * b
    return U

PLANES = [(mu, nu) for mu in range(4) for nu in range(mu + 1, 4)]
def flat(x): return ((x[0] * L + x[1]) * L + x[2]) * L + x[3]

def add(x, ax): y = list(x); y[ax] = (y[ax] + 1) % L; return tuple(y)
def links_of(x, mu, nu):
    return [(mu, x), (nu, add(x, mu)), (mu, add(x, nu)), (nu, x)]

ALL = []
for (mu, nu) in PLANES:
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    x = (x0, x1, x2, x3)
                    ALL.append(((mu, nu), flat(x), set(links_of(x, mu, nu))))
linkA = (0, (0, 0, 0, 0))
PA = [i for i, t in enumerate(ALL) if linkA in t[2]]
rel = set()
for i in PA: rel |= ALL[i][2]
R = [i for i, t in enumerate(ALL) if t[2] & rel]
Z = [i for i in R if i not in set(PA)]
print("P_A=%d  R=%d  Z=%d" % (len(PA), len(R), len(Z)))
# group indices by plane for fast lookup
pa_by_plane = {p: [] for p in PLANES}; z_by_plane = {p: [] for p in PLANES}
for i in PA: pa_by_plane[ALL[i][0]].append(ALL[i][1])
for i in Z: z_by_plane[ALL[i][0]].append(ALL[i][1])

def cfield(U, th):
    # constrain link A = U_0(0) to V_theta, return c = 1 - 0.5 Re tr(V_p) field (n,L,L,L,L) per plane dict
    fD = U[:, 1, :, 0, 0, 0].copy(); fC = U[:, 0, :, 0, 1, 0].copy(); fB = U[:, 1, :, 1, 0, 0].copy()
    V = np.zeros((2, 2), dtype=np.complex128); V[0, 0] = np.exp(1j * th); V[1, 1] = np.exp(-1j * th)
    U[:, 0, :, 0, 0, 0] = V @ (fD @ fC @ dag(fB))
    out = {}
    for (mu, nu) in PLANES:
        W = U[:, mu] @ np.roll(U[:, nu], -1, axis=mu + 2) @ dag(np.roll(U[:, mu], -1, axis=nu + 2)) @ dag(U[:, nu])
        out[(mu, nu)] = (1.0 - 0.5 * np.real(W[..., 0, 0] + W[..., 1, 1])).reshape(U.shape[0], L**4)
    return out

def YZ(U, th):
    F = cfield(U, th)
    Y = np.zeros(U.shape[0]); Zs = np.zeros(U.shape[0])
    for p in PLANES:
        if pa_by_plane[p]: Y += F[p][:, pa_by_plane[p]].sum(axis=1)
        if z_by_plane[p]: Zs += F[p][:, z_by_plane[p]].sum(axis=1)
    return Y, Zs

s_list = [0.30, 0.70, 1.20]
print()
print("%-6s %-14s %-14s %-12s %-12s %-12s" % ("s", "Delta(0)", "D", "se(D)", "2cos s", "Delta(0)-2cos s"))
for s in s_list:
    ths, thp = s, np.pi - s
    ysq = []; zp = []; acc = {k: [] for k in ["Ys", "Yp", "Zs", "Zp"]}
    for _ in range(NBATCH):
        U = haar_batch(B)
        Ys, Zs = YZ(U, ths); Yp, Zp = YZ(U, thp)
        acc["Ys"].append(Ys); acc["Yp"].append(Yp); acc["Zs"].append(Zs); acc["Zp"].append(Zp)
        guard()
    Ys = np.concatenate(acc["Ys"]); Yp = np.concatenate(acc["Yp"])
    Zs = np.concatenate(acc["Zs"]); Zp = np.concatenate(acc["Zp"])
    n = len(Ys)
    d0 = Yp.mean() - Ys.mean()
    DY = Yp.var() - Ys.var()
    DZc = np.mean((Yp - Yp.mean()) * (Zp - Zp.mean())) - np.mean((Ys - Ys.mean()) * (Zs - Zs.mean()))
    D = DY + 2 * DZc
    infl = ((Yp - Yp.mean())**2 - (Ys - Ys.mean())**2) + 2 * ((Yp - Yp.mean())*(Zp - Zp.mean()) - (Ys - Ys.mean())*(Zs - Zs.mean()))
    se = infl.std() / np.sqrt(n)
    print("%-6.2f %-14.6f %-14.6f %-12.6f %-12.6f %-12.6f" % (s, d0, D, se, 2 * np.cos(s), d0 - 2 * np.cos(s)))
    print("        dVar(Y)=%+.5f  2*dCov(Y,Z)=%+.5f   (n=%d)" % (DY, 2 * DZc, n))
print("Elapsed %.1fs" % (time.time() - t0))
