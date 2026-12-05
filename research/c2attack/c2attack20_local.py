# C2ATTACK-20b: local models for the theta-profile derivative
#  (A) face model (M6): F_m'(theta) = E[a3(U_1) | prod U = V_theta]  (exact identity, test by MC)
#      and E[sin eps_1] vs Haar value 8/(3pi) = 0.848826
#  (B) 2x2 block model (b=2 patch with 4 boundary coarse links + 4 interior links):
#      Phi'(theta) = E[a3(P10)]  under Gibbs weight e^{-beta A}
import time
import numpy as np

rng = np.random.default_rng(20261130)
t0 = time.time()


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD", tag, time.time() - t0)
        raise SystemExit(3)


print("EST PEAK: %.3f GB" % ((8 * 200000 * 4 * 8) / 1e9))


def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    ], axis=-1)


def qconj(a):
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def qrand(n, gen):
    x = gen.normal(size=(n, 4))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def qperturb(n, eps, gen):
    # random small quaternion near identity
    ax = gen.normal(size=(n, 4))
    ax[:, 0] = 0.0
    ax /= np.linalg.norm(ax, axis=1, keepdims=True) + 1e-300
    th = gen.uniform(0, eps, size=(n, 1))
    return np.concatenate([np.cos(th), np.sin(th) * ax], axis=1)


def plaquette(h, v, i, j):
    # U = h[i,j] v[i+1,j] h[i,j+1]^{-1} v[i,j]^{-1}
    return qmul(qmul(h[i, j], v[i + 1, j]), qmul(qconj(h[i, j + 1]), qconj(v[i, j])))


# ---------------- (A) face model ----------------
def face_mc(beta, theta, nsweep=900, nchain=300, burn=250, every=2):
    m = 4
    Vth = np.array([[np.cos(theta), np.sin(theta), 0.0, 0.0]])
    Vth = np.repeat(Vth, nchain, axis=0)
    U = [qrand(nchain, rng) for _ in range(3)]
    A = None
    A0 = np.zeros(nchain)
    acc = np.zeros(3)
    att = np.zeros(3)
    # measure
    a3sum = 0.0
    sinsum = 0.0
    Asum = 0.0
    ns = 0

    def action(U):
        U4 = qmul(qconj(qmul(qmul(U[0], U[1]), U[2])), Vth)
        qs = [U[0][:, 0], U[1][:, 0], U[2][:, 0], U4[:, 0]]
        return sum(1.0 - q for q in qs), U4

    Acur, U4 = action(U)
    for it in range(nsweep):
        for k in range(3):
            prop = qmul(U[k], qperturb(nchain, 0.6 / np.sqrt(max(beta, 0.05)), rng))
            old = U[k]
            U[k] = prop
            Anew, U4n = action(U)
            dA = Anew - Acur
            p = np.exp(-beta * dA)
            acc_mask = rng.random(nchain) < np.minimum(1.0, p)
            U[k] = np.where(acc_mask[:, None], prop, old)
            Anew = np.where(acc_mask, Anew, Acur)
            U4n = np.where(acc_mask[:, None], U4n, U4)
            Acur = Anew
            U4 = U4n
            acc[k] += acc_mask.sum()
            att[k] += nchain
        if it >= burn and it % every == 0:
            Asum += Acur.sum()
            a3sum += U[0][:, 3].sum()
            sinsum += np.sqrt(np.maximum(0.0, 1.0 - U[0][:, 0] ** 2)).sum()
            ns += nchain
        guard("face")
    return Asum / ns, a3sum / ns, sinsum / ns, (acc / att)


print("\n== (A) face model m=4: MC check F'=E[a3(U1)], E[sin eps_1] ==")
print("beta | theta | F_mc | F'=E[a3] | E[sin eps1] | Haar 8/(3pi)=0.848826 | acc")
haar = 8 / (3 * np.pi)
for beta in [0.1, 1.0, 2.3, 10.0]:
    for theta in [np.pi / 2, 2.5, np.pi]:
        Fm, a3, sn, acc = face_mc(beta, theta)
        print("  %5.2f | %6.3f | %9.5f | %9.5f | %9.5f | %9.5f | %s" %
              (beta, theta, Fm, a3, sn, haar, np.round(acc, 3)))
        guard("faceb")

# ---------------- (B) block model ----------------
def block_mc(beta, theta, nsweep=900, nchain=300, burn=250, every=2):
    # boundary pairs: V1=V_theta, V2=V3=V4=1
    Vth = np.array([[np.cos(theta), np.sin(theta), 0.0, 0.0]])
    Vth = np.repeat(Vth, nchain, axis=0)
    one = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (nchain, 1))
    b0 = qrand(nchain, rng)
    r0 = qrand(nchain, rng)
    t0 = qrand(nchain, rng)
    l0 = qrand(nchain, rng)
    h01 = qrand(nchain, rng)
    h11 = qrand(nchain, rng)
    v10 = qrand(nchain, rng)
    v11 = qrand(nchain, rng)

    def build(b0, r0, t0, l0, h01, h11, v10, v11):
        h = np.empty((3, 3, nchain, 4))
        v = np.empty((3, 3, nchain, 4))
        h[0, 0] = b0
        h[1, 0] = qmul(qconj(b0), Vth)
        h[0, 1] = h01
        h[1, 1] = h11
        h[0, 2] = t0
        h[1, 2] = qconj(t0)
        v[2, 0] = r0
        v[2, 1] = qconj(r0)
        v[0, 0] = l0
        v[0, 1] = qconj(l0)
        v[1, 0] = v10
        v[1, 1] = v11
        h[2, :] = one
        v[:, 2] = one
        # h[2,j], v[i,2] unused / identity
        P00 = plaquette(h, v, 0, 0)
        P10 = plaquette(h, v, 1, 0)
        P01 = plaquette(h, v, 0, 1)
        P11 = plaquette(h, v, 1, 1)
        return [P00, P10, P01, P11], h, v

    def action(P):
        return sum(1.0 - P[k][:, 0] for k in range(4))

    P, h, v = build(b0, r0, t0, l0, h01, h11, v10, v11)
    Acur = action(P)
    names = ["b0", "r0", "t0", "l0", "h01", "h11", "v10", "v11"]
    vals = [b0, r0, t0, l0, h01, h11, v10, v11]
    acc = np.zeros(8)
    att = np.zeros(8)
    Asum = 0.0
    a3sum = 0.0
    ns = 0
    for it in range(nsweep):
        for k in range(8):
            old = vals[k]
            prop = qmul(old, qperturb(nchain, 0.6 / np.sqrt(max(beta, 0.05)), rng))
            vals[k] = prop
            P2, _, _ = build(*vals)
            Anew = action(P2)
            p = np.exp(-beta * (Anew - Acur))
            mask = rng.random(nchain) < np.minimum(1.0, p)
            vals[k] = np.where(mask[:, None], prop, old)
            Acur = np.where(mask, Anew, Acur)
            P = [np.where(mask[:, None], P2[t], P[t]) for t in range(4)]
            acc[k] += mask.sum()
            att[k] += nchain
        if it >= burn and it % every == 0:
            Asum += Acur.sum()
            a3sum += P[1][:, 3].sum()
            ns += nchain
        guard("block")
    return Asum / ns, a3sum / ns, acc / att


print("\n== (B) 2x2 block model b=2: Phi and Phi'=E[a3(P10)] ==")
print("beta | theta | Phi_mc | Phi'=E[a3(P10)] | acc")
for beta in [0.1, 1.0, 2.3, 10.0]:
    for theta in [np.pi / 4, np.pi / 2, np.pi]:
        A, a3, acc = block_mc(beta, theta)
        print("  %5.2f | %6.3f | %10.6f | %12.6f | %s" %
              (beta, theta, A, a3, np.round(acc, 3)))
        guard("blockb")

print("\ndone %.1fs" % (time.time() - t0))
