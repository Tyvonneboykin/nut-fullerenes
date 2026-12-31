#!/usr/bin/env python3
"""Nullity modulo 2^61-1 of every tube with t < TMAX layers, from the layer map T (uses recheck.py).

Usage: python dense.py [TMAX]     (default 1500, a few seconds)
For t = t0 mod 3 the nullity should always be 1. Together with the splicing lemma this proves the denser families for those t.
"""
import sys

import recheck as R

p = R.BIGP


def solutions(G, D, s1, s2=None):
    """Solutions of the equations at the atoms D, read off at the cuts s1 (and s2)."""
    cuts = [R.cut(G, s) for s in (s1, s2) if s is not None]
    U = set(D)
    for a in D:
        U |= set(G.nbr[a])
    U = sorted(U, key=lambda a: a[::-1])
    ix = {a: i for i, a in enumerate(U)}
    W = R.nullspace([{ix[b]: 1 for b in G.nbr[a]} for a in D], range(len(U)), p)
    return [[[w[ix[a]] for a in R.order(C)] for w in W] for C in cuts]


def main(tmax):
    for name, claim in R.CLAIMS.items():
        c = claim["c"]
        k0, P, _ = R.periodic_part(c)
        L0 = (claim["n0"] + 4) // 2 - 2 * len(c)
        G = R.Fullerene(c + "6" * L0 + c[::-1])
        t0 = (G.nf - len(c) - k0) // P
        X, Y = solutions(G, [a for a in G.atoms if k0 <= a[2] < k0 + P], k0, k0 + P)
        T = R.mmul(R.minv(X, p), Y, p)
        near, = solutions(G, [a for a in G.atoms if a[2] < k0], k0)
        far, = solutions(G, [a for a in G.atoms if a[2] >= k0 + t0 * P], k0 + t0 * P)
        A, bad, tested = near, [], []
        for t in range(tmax):
            if t % 3 == t0 % 3:
                d = len(near) + len(far) - R.mrank(A + far, p)
                tested.append(claim["n0"] + 2 * P * (t - t0))
                if d != 1:
                    bad.append((t, d))
            A = R.mmul(A, T, p)
        print(f"{name}: t0 = {t0}, {len(tested)} sizes {tested[0]}, {tested[1]}, ..., {tested[-1]} atoms;",
              f"nullity other than 1: {bad or 'never'}", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1500)
