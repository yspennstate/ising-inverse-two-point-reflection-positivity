"""Illustrations: both sides of the reflection and bond inequalities in small boxes, and K on an infinite cylinder."""
import itertools
import math
import numpy as np


def box(shape, b, bc):
    sites = list(itertools.product(*map(range, shape)))
    ix = {a: i for i, a in enumerate(sites)}
    n = len(sites)
    st = (1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) & 1)).astype(float)
    e = np.zeros(2**n)
    for a in sites:
        for k in range(len(shape)):
            for d in (1, -1):
                c = a[:k] + (a[k] + d,) + a[k + 1:]
                if c in ix:
                    e += 0.5 * b * st[:, ix[a]] * st[:, ix[c]]
                else:
                    e += bc * b * st[:, ix[a]]
    w = np.exp(e - e.max())
    w /= w.sum()
    mu = np.einsum("i,ij->j", w, st)
    G = np.einsum("i,ij,ik->jk", w, st, st, optimize=True) - np.outer(mu, mu)
    return sites, ix, G


for shape, b in (((4, 4), .44), ((3, 5), .44), ((2, 3, 3), .2217)):
    for bc in (0, 1):
        sites, ix, G = box(shape, b, bc)
        D = np.linalg.inv(G)
        planes = {"coordinate": lambda a: (shape[0] - 1 - a[0],) + a[1:]}
        if shape[0] == shape[1]:
            planes["diagonal"] = lambda a: (a[1], a[0]) + a[2:]
        for name, th in planes.items():
            side = [a for a in sites if a > th(a)]
            A = np.array([[-D[ix[p], ix[th(q)]] for q in side] for p in side])
            print(shape, "plus" if bc else "free", name, "smallest eigenvalue %.2e" % np.linalg.eigvalsh((A + A.T) / 2)[0])
        if shape[0] % 2 == 0 and not bc:
            t, k = math.tanh(b), shape[0] // 2
            pairs = [(ix[a], ix[(k,) + a[1:]]) for a in sites if a[0] == k - 1]
            print("   bond inequality, smallest difference %.2e" % min(-D[i, j] - t / (1 + t * t - 2 * t * G[i, j]) for i, j in pairs))

L, b = 8, 0.5 * math.log(1 + math.sqrt(2))
st = (1 - 2 * ((np.arange(2**L)[:, None] >> np.arange(L)) & 1)).astype(float)
v = np.exp(0.5 * b * (st * np.roll(st, 1, axis=1)).sum(1))
val, vec = np.linalg.eigh(v[:, None] * np.exp(b * np.einsum("ia,ja->ij", st, st)) * v[None, :])
lam, p0 = val / val[-1], vec[:, -1]
P = 4096
ang = 2 * np.pi * np.arange(P) / P
Dn = np.zeros((13, L))
for k in range(L):
    amp = np.einsum("i,ij->j", p0 * np.einsum("ia,a->i", st, np.exp(2j * np.pi * k * np.arange(L) / L)), vec.astype(complex))
    wt = np.abs(amp)**2 / L
    wt[-1] = 0.0
    g = sum(w * (1 - l * l) / (1 - 2 * l * np.cos(ang) + l * l) for w, l in zip(wt, lam) if w > 1e-15)
    Dn[:, k] = [np.mean(np.cos(n * ang) / g) for n in range(13)]
K = np.array([[-np.mean(Dn[n] * np.cos(2 * np.pi * np.arange(L) * u / L)) for u in range(L)] for n in range(13)])
print("cylinder of circumference", L, " D(0) = %.6f" % -K[0, 0], " q = %.6f" % (-K[1, 0] / K[0, 0]))
for n in range(1, 9):
    print("n =", n, " K(n,u), u=0..4:", " ".join("% .3e" % a for a in K[n, :5]))
