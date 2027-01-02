#!/usr/bin/env python3
"""Certificate that a capped-tube family contains infinitely many nut fullerenes of one frustration.

Setting. G_t has t repeats of a fixed layer between two fixed caps. The state at a cut is the vector of kernel values at
both ends of every bond that crosses the cut.

Lemma. Suppose
  (a) the kernel equations of one layer define an invertible map T of the states modulo a prime p;
  (b) for some t0 the adjacency matrix of G_t0 has nullity 1 modulo p;
  (c) G_t0 has an integer kernel vector with no zero entry whose states at two cuts q layers apart are equal.
Then G_t is a nut graph for every t = t0 + lcm(q, N) r, r >= 0, where N is the order of T modulo p.
Proof. By (c) the q layers between the two cuts can be repeated, so G_(t0+qr) has a kernel vector with the same set of
values, hence no zero. By (a) the left cap, seen from the right cap, is the space T^t U for a fixed U, so the nullity
modulo p depends only on t mod N and is 1 at t0 + Nr. The nullity over the rationals is at most that. QED

Usage: python prove_family.py LEFTCAP [RIGHTCAP]
"""
import sys
from math import gcd

import numpy as np

import certify as ct
import nut_tubes as nt
from families import frustration


def transfer(fam, nb, cuts, p):
    """T with state(cut 2) = T state(cut 1) modulo p, or None when the layer equations are not an invertible map."""
    k1, k2 = cuts[1][1] + cuts[1][2], cuts[2][1] + cuts[2][2]
    step = sorted(cuts[2][0] - cuts[1][0])
    K = len(k1)
    if len(set(k1)) != K or len(k2) != K:
        return None
    ident = [[int(i == j) for j in range(K)] for i in range(K)]
    basis, lost = ct.solve_piece(nb, step, ident, k1, k1 + k2, p)
    if lost or len(basis) != K:
        return None
    red = ct.rref(basis, p)
    if [r[:K] for r in red] != ident:
        return None
    T = np.array([r[K:] for r in red], dtype=np.int64).T
    return T if len(ct.rref(T.tolist(), p)) == K else None


def order(T, p, limit=400000):
    M, one = T.copy(), np.eye(len(T), dtype=np.int64)
    for n in range(1, limit + 1):
        if (M == one).all():
            return n
        M = M @ T % p
    return None


def nullity_mod(nb, p):
    n = len(nb)
    rows = [[0] * n for _ in nb]
    for i, r in enumerate(nb):
        for j in r:
            rows[i][j] = 1
    A = np.array(rows, dtype=np.int64)
    r = 0
    for c in range(n):
        piv = np.flatnonzero(A[r:, c])
        if not len(piv):
            continue
        i = r + piv[0]
        A[[r, i]] = A[[i, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        f = A[:, c].copy()
        f[r] = 0
        A = (A - np.outer(f, A[r])) % p
        r += 1
        if r == n:
            break
    return n - r


def main(left, right):
    fam = ct.Family(left, right)
    T0 = 9
    for tail in range(fam.P):
        g = fam.build(T0, tail)
        if g:
            break
    else:
        print("the right cap never closes on the long tube")
        return
    sp, dual, nb, tri = g
    cuts = [fam.cut(nb, tri, j) for j in range(4)]
    print(f"layer {fam.P} faces = {2*fam.P} atoms, {len(cuts[1][1] + cuts[1][2])} boundary values")
    nuts = []
    for t in range(3, T0 + 1):
        gt = fam.build(t, tail)
        kind, z = nt.classify(gt[2])
        if kind == "NUT":
            nuts.append((t, z, gt))
    print("exact nuts among", [2 * len(fam.build(t, tail)[0]) - 4 for t in range(3, T0 + 1)], "atoms:", [len(x[2][2]) for x in nuts])
    print("frustration at those sizes:", [frustration(x[2][0], x[2][1]) for x in nuts])
    print("frustration the same on every longer tube:", ct.constant_frustration(sp, dual))
    # the cuts used for the layer map must have the same shape, shifted by one layer
    shape = [[tuple(x - fam.m - j * fam.P for x in tri[v]) for v in cuts[j][1] + cuts[j][2]] for j in range(4)]
    if any(x != shape[1] for x in shape[1:]):
        print("the cuts do not correspond")
        return
    # sizes whose kernel vector has equal states at two cuts q layers apart
    repeats = []
    for t, z, gt in nuts:
        for q, j in ((q, j) for q in (1, 2, 3, 4, 6) for j in range(0, t - q)):
            a, b = fam.cut(gt[2], gt[3], j), fam.cut(gt[2], gt[3], j + q)
            sa = [tuple(x - fam.m - j * fam.P for x in gt[3][v]) for v in a[1] + a[2]]
            sb = [tuple(x - fam.m - (j + q) * fam.P for x in gt[3][v]) for v in b[1] + b[2]]
            if sa == sb and [z[v] for v in a[1] + a[2]] == [z[v] for v in b[1] + b[2]]:
                repeats.append((t, q, gt))
                break
    print("kernel state repeats (layers, q):", [(t, q) for t, q, _ in repeats])
    if not repeats:
        return
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        T = transfer(fam, nb, cuts, p)
        if T is None:
            print(f"p={p}: the layer map is not invertible")
            continue
        # the same tube must have the repeating kernel vector and nullity 1 mod p
        good = [(q, len(gt[2])) for t, q, gt in repeats if nullity_mod(gt[2], p) == 1]
        if good:
            q, n0 = good[0]
            N = order(T, p)
            step = f"{2 * fam.P * (q * N // gcd(q, N))}" if N else "(a finite step, not computed)"
            print(f"PROVED with p={p}: layer map invertible, nullity 1 mod p at {n0} atoms, order N={N}, q={q}. "
                  f"Nut fullerenes at {n0} + {step} r atoms for every r >= 0.")
            return
    print("no prime worked")


if __name__ == "__main__":
    c = [[int(x) for x in a] for a in sys.argv[1:]]
    main(c[0], c[-1][::-1])
