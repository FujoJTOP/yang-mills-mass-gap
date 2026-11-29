# isolate the staple: compare staple_sum() against a matrix-based brute force
import numpy as np
np.random.seed(3)
d, L = 4, (2, 2, 2, 2)

def qmul(a, b):
    a0 = a[..., 0]; av = a[..., 1:]; b0 = b[..., 0]; bv = b[..., 1:]
    r0 = a0 * b0 - np.sum(av * bv, axis=-1)
    rv = a0[..., None] * bv + b0[..., None] * av - np.cross(av, bv)
    return np.concatenate([r0[..., None], rv], axis=-1)

def qconj(a):
    r = a.copy(); r[..., 1:] *= -1.0; return r

def randq(shape):
    u = np.random.randn(*shape, 4)
    return u / np.linalg.norm(u, axis=-1, keepdims=True)

def shift(A, mu, s):
    return np.roll(A, -s, axis=mu)

U = [randq(L) for _ in range(d)]

def staple_sum(mu):
    tot = np.zeros(L)
    for nu in range(d):
        if nu == mu:
            continue
        q1 = qmul(qmul(U[mu], shift(U[nu], mu, 1)),
                  qmul(qconj(shift(U[mu], nu, 1)), qconj(U[nu])))[..., 0]
        Um = shift(U[mu], nu, -1)
        Un = shift(U[nu], nu, -1)
        Unpm = shift(Un, mu, 1)
        q2 = qmul(qmul(Um, Unpm), qmul(qconj(U[mu]), qconj(Un)))[..., 0]
        tot = tot + q1 + q2
    return tot

# independent brute force: enumerate all plaquettes by their four link keys
def link(i, x):
    return (i, tuple(x))

def sh(x, mu):
    return tuple((x[k] + (1 if k == mu else 0)) % L[k] for k in range(d))

def brute(mu0, x0):
    tot = 0.0
    for a in range(d):
        for b in range(a + 1, d):
            for w in np.ndindex(L):
                Lset = {(a, w), (b, sh(w, a)), (a, sh(w, b)), (b, w)}
                if (mu0, x0) not in Lset:
                    continue
                q = qmul(qmul(U[a][w], U[b][sh(w, a)]),
                         qmul(qconj(U[a][sh(w, b)]), qconj(U[b][w])))[0]
                tot += q
    return tot

# NOTE pt(a) = w + e_a ; L1 = (a,w) etc.  -> links: (a,w),(b,w+e_a),(a,w+e_b),(b,w)
errs = []
for _ in range(10):
    mu = np.random.randint(0, d)
    x = tuple(np.random.randint(0, L[i]) for i in range(d))
    a = float(staple_sum(mu)[x])
    b = brute(mu, x)
    errs.append(abs(a - b))
print("max |staple_sum - brute| over 10 links:", max(errs))

# linearity / coefficient
mask = np.zeros(L, dtype=bool); mask[(0, 0, 0, 0)] = True
Kex = np.zeros((1, 4))
saved = U[0][mask].copy()
for k in range(4):
    e = np.zeros(4); e[k] = 1.0
    U[0][mask] = e
    Kex[0, k] = staple_sum(0)[mask][0]
U[0][mask] = saved
# analytic
mu = 0
K = np.zeros(4)
for nu in range(d):
    if nu == mu:
        continue
    M1 = qmul(qmul(shift(U[nu], mu, 1), qconj(shift(U[mu], nu, 1))), qconj(U[nu]))
    M2 = qmul(qconj(shift(U[nu], nu, -1)), shift(U[mu], nu, -1))
    K += qconj(M1[0, 0, 0, 0]) + M2[0, 0, 0, 0]
print("K_exact  =", Kex[0])
print("K_analytic=", K)
print("u.K_exact=", float(np.dot(U[0][0, 0, 0, 0], Kex[0])), " sum q_P=", float(staple_sum(0)[0, 0, 0, 0]))

# ---------- split test: family q1 and family q2 separately ----------
def family(eq, mu0, x0):
    tot = 0.0
    for nu in range(d):
        if nu == mu0:
            continue
        q1 = qmul(qmul(U[mu0], shift(U[nu], mu0, 1)),
                  qmul(qconj(shift(U[mu0], nu, 1)), qconj(U[nu])))[x0][0]
        Um = shift(U[mu0], nu, -1); Un = shift(U[nu], nu, -1); Unpm = shift(Un, mu0, 1)
        q2 = qmul(qmul(Um, Unpm), qmul(qconj(U[mu0]), qconj(Un)))[x0][0]
        tot += q1 if eq == 1 else q2
    return tot

x0 = (0, 0, 0, 0)
for eq in (1, 2):
    # coefficient by 4 evaluations
    Kf = np.zeros(4)
    saved = U[0][x0].copy()
    for k in range(4):
        e = np.zeros(4); e[k] = 1.0
        U[0][x0] = e
        Kf[k] = family(eq, 0, x0)
    U[0][x0] = saved
    if eq == 1:
        Ka = np.zeros(4)
        for nu in range(d):
            if nu == 0:
                continue
            M1 = qmul(qmul(shift(U[nu], 0, 1), qconj(shift(U[0], nu, 1))), qconj(U[nu]))
            Ka += qconj(M1[x0])
    else:
        Ka = np.zeros(4)
        for nu in range(d):
            if nu == 0:
                continue
            M2 = qmul(qmul(qconj(shift(U[nu], nu, -1)[x0]),
                           shift(U[0], nu, -1)[x0]),
                      shift(shift(U[nu], nu, -1), 0, 1)[x0])
            Ka += M2
    print("family %d: exact=%s  analytic=%s  maxdiff=%.3e"
          % (eq, np.round(Kf, 6), np.round(Ka, 6), np.abs(Kf - Ka).max()))
