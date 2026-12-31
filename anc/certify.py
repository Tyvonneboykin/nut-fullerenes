#!/usr/bin/env python3
"""Finite certificate that a capped-tube family contains infinitely many nut fullerenes.

Family: G_t has face spiral  c + 6^(L0 + P t) + d,  where the spiral boundary repeats every P hexagons.

(1) Full kernel vector for all t = t0 mod q. For t0 an exact integer kernel vector of G_t0 is found whose values around
    two cuts q periods apart agree. The part between the cuts can then be repeated, so G_(t0+qr) has a kernel vector
    with the same set of values, none of them zero.
(2) Nullity at most 1 for all t. Work modulo a small prime p. Let S_t be the space of boundary values (both ends of every
    bond that crosses the cut) of solutions on the left part. S_(t+1) depends only on S_t, and there are finitely many
    subspaces, so the sequence S_t is eventually periodic. Checking one full cycle settles every t.
    The nullity over the rationals is at most the nullity modulo p.
(3) Frustration = cheapest pairing of the 12 pentagons in the dual. A pairing that crosses the tube crosses it at least
    twice. Once the tube is longer than half the within-cap cost times the largest step, crossing never helps.

Usage: python certify.py LEFTCAP [RIGHTCAP] [--primes 5,7]      the right cap defaults to the left cap; both are read from
                                                                their own end of the tube
"""
import itertools
import sys
from collections import deque
from math import lcm

import nut_tubes as nt
from families import frustration, triangles


def ring_period(cap, extra=400):
    """(m, P): from face m on, the open boundary (relative face numbers, free sides) repeats every P faces."""
    seen = {}
    F = len(cap) + extra
    spiral = cap + [6] * extra
    adj, left = [set() for _ in range(F)], list(spiral)

    def join(u, v):
        adj[u].add(v); adj[v].add(u); left[u] -= 1; left[v] -= 1
    join(0, 1)
    ring = deque([0, 1])
    for k in range(2, F):
        join(k, ring[-1]); join(k, ring[0])
        while left[ring[0]] == 0:
            ring.popleft()
            if not ring or ring[0] in adj[k]:
                return None
            join(k, ring[0])
        while left[ring[-1]] == 0:
            ring.pop()
            if not ring or ring[-1] in adj[k]:
                return None
            join(k, ring[-1])
        if left[k] < 1:
            return None
        ring.append(k)
        if k >= len(cap):
            state = tuple((k - r, left[r]) for r in ring)
            if state in seen:
                return seen[state], k - seen[state], len(ring)
            seen[state] = k
    return None


def rref(rows, p):
    rows, out, col = [r[:] for r in rows], [], 0
    width = len(rows[0]) if rows else 0
    while rows and col < width:
        i = next((i for i, r in enumerate(rows) if r[col] % p), None)
        if i is None:
            col += 1
            continue
        r = rows.pop(i)
        inv = pow(r[col], -1, p)
        r = [x * inv % p for x in r]
        rows = [[(x - s[col] * y) % p for x, y in zip(s, r)] if s[col] else s for s in rows]
        out = [[(x - s[col] * y) % p for x, y in zip(s, r)] if s[col] else s for s in out]
        out.append(r)
        col += 1
    return out


def nullspace(rows, width, p):
    red = rref(rows, p) if rows else []
    piv = [next(j for j, x in enumerate(r) if x) for r in red]
    free = [j for j in range(width) if j not in piv]
    basis = []
    for f in free:
        v = [0] * width
        v[f] = 1
        for r, c in zip(red, piv):
            v[c] = -r[f] % p
        basis.append(v)
    return basis


def solve_piece(nb, atoms, known_basis, known_vars, keep, p):
    """Solutions on known_vars + everything touched by `atoms`, equations at `atoms`, start space spanned by known_basis.
    Returns (basis of the projection to keep, dimension lost in the projection)."""
    new = sorted({v for a in atoms for v in nb[a]} | set(atoms) | set(keep))
    new = [v for v in new if v not in known_vars]
    k = len(known_basis)
    col = {v: k + i for i, v in enumerate(new)}
    width = k + len(new)

    def expr(v):
        if v in col:
            e = [0] * width
            e[col[v]] = 1
            return e
        i = known_vars.index(v)
        return [b[i] for b in known_basis] + [0] * len(new)
    eqs = [[sum(t) % p for t in zip(*(expr(v) for v in nb[a]))] for a in atoms]
    sols = nullspace(eqs, width, p)
    if not keep:
        return [], len(sols)
    ex = [expr(v) for v in keep]
    proj = rref([[sum(a * b for a, b in zip(e, s)) % p for e in ex] for s in sols], p) if sols else []
    return proj, len(sols) - len(proj)


class Family:
    def __init__(self, left, right):
        self.c, self.d = left, right
        self.m, self.P, self.ring = ring_period(left)
        self.m += 2 * self.P                         # keep the first cut clear of the cap
        self.start = self.m + 1 - len(left)          # hexagons before the first cut

    def build(self, t, tail):
        """Cage with cuts after faces m, m+P, ..., m+tP and `tail` hexagons before the right cap."""
        L = self.start + t * self.P + tail
        sp = self.c + [6] * L + self.d
        dual = nt.windup(sp)
        nb = nt.cubic(dual) if dual else None
        return (sp, dual, nb, triangles(dual)) if nb else None

    def cut(self, nb, tri, j):
        """Atoms born by face m+jP, with the boundary atoms in an order that does not depend on j."""
        e = self.m + j * self.P
        inside = [i for i, x in enumerate(tri) if x[2] <= e]
        ins = set(inside)
        ordk = lambda i: tuple(x - e for x in tri[i])
        I = sorted({i for i in inside if any(v not in ins for v in nb[i])}, key=ordk)
        O = sorted({v for i in inside for v in nb[i] if v not in ins}, key=ordk)
        return ins, I, O


def constant_frustration(spiral, dual):
    """Check, on one long tube, the inequalities that make the frustration the same on every longer tube."""
    pent = [i for i, x in enumerate(spiral) if x == 5]
    left, right = pent[:6], pent[6:]
    step = max(abs(u - v) for u in range(len(dual)) for v in dual[u])
    tube = right[0] - left[-1]

    def dist(p):
        d, q = {p: 0}, deque([p])
        while q:
            u = q.popleft()
            for v in dual[u]:
                if v not in d:
                    d[v] = d[u] + 1
                    q.append(v)
        return d
    D = {p: dist(p) for p in pent}

    def pair(ps):
        return 0 if not ps else min(D[ps[0]][x] + pair([y for y in ps[1:] if y != x]) for x in ps[1:])
    inside = pair(left) + pair(right)
    widest = max(max(D[a][b] for a in g for b in g) for g in (left, right))
    # paths inside one cap cannot reach the other end, and two crossings already cost more than pairing inside the caps
    ok = widest * step < tube and 2 * tube >= inside * step
    return ok, f"caps {pair(left)}+{pair(right)}, tube {tube} faces, step {step}, widest {widest}"


def certify(left, right, tmax=4000, primes=(2, 3, 5, 7, 11, 13), verbose=True):
    fam = Family(left, right)
    say = print if verbose else (lambda *a: None)
    say(f"left cap {left}\nright cap {right}\nboundary repeats every {fam.P} faces ({2*fam.P} atoms), ring length {fam.ring}")
    results = []
    for tail in range(fam.P):
        T = 9
        got = fam.build(T, tail)
        if not got:
            say(f"  tail {tail}: the right cap does not close")
            continue
        sp, dual, nb, tri = got
        # outside atoms of the last cut must look the same as those of earlier cuts
        cuts = [fam.cut(nb, tri, j) for j in range(T + 1)]
        shape = [[tuple(x - fam.m - j * fam.P for x in tri[v]) for v in cuts[j][1] + cuts[j][2]] for j in range(T + 1)]
        good = [j for j in range(T + 1) if shape[j] == shape[0]]
        J = max(j for j in range(T + 1) if all(i in good for i in range(j + 1)))
        if J < 6:
            say(f"  tail {tail}: cuts do not line up (good cuts {good})")
            continue
        # (1) exact kernel vectors at small sizes, with a repeat
        exact = {}
        for t in range(T + 1):
            g = fam.build(t, tail)
            kind, z = nt.classify(g[2])
            exact[t] = (kind, z, g)
        # (2) modular automaton: layer between cuts 1 and 2 as the generic layer, cap after cut J as the right part
        ins0, I0, O0 = cuts[0]
        step_atoms = sorted(cuts[2][0] - cuts[1][0])
        k1 = cuts[1][1] + cuts[1][2]
        k2 = cuts[2][1] + cuts[2][2]
        right_atoms = sorted(set(range(len(nb))) - cuts[J][0])
        kJ = cuts[J][1] + cuts[J][2]
        nullity = {}
        cyc = {}
        for p in primes:
            S, lost = solve_piece(nb, sorted(ins0), [], [], I0 + O0, p)
            seen, seq = {}, []
            t = 0
            while t <= tmax:
                key = tuple(map(tuple, S))
                if key in seen:
                    break
                seen[key] = t
                _, end = solve_piece(nb, right_atoms, S, kJ, [], p)
                S2, l2 = solve_piece(nb, step_atoms, S, k1, k2, p)
                seq.append((lost, end, l2))
                lost += l2
                S = S2
                t += 1
            else:
                continue
            pre = seen[key]
            loss_in_cycle = sum(x[2] for x in seq[pre:])
            cyc[p] = (pre, t - pre, loss_in_cycle)
            nullity[p] = [a + b for a, b, _ in seq]
        offset = T - J                                  # automaton index t means J->t: cage has t + (T-J) periods
        # cross-check the automaton against direct elimination modulo the 61-bit prime where both are available
        for t in range(offset, T + 1):
            direct = nt.kernel_mod(exact[t][2][2])[0]
            for p in nullity:
                if t - offset < len(nullity[p]):
                    assert nullity[p][t - offset] >= direct, (tail, t, p)
        nuts = [t for t in range(T + 1) if exact[t][0] == "NUT"]
        partial = []
        for q in (1, 2, 3, 4, 6):
            for r in range(q):
                fam_t = [t for t in nuts if t % q == r]
                if not fam_t or set(range(max(nuts) - (max(nuts) - r) % q, 2, -q)) - set(nuts):
                    continue
                # periodic splice
                t0 = max(fam_t)
                z = exact[t0][1]
                g = exact[t0][2]
                splice = None
                for j in range(0, t0 - q + 1):
                    a, b = fam.cut(g[2], g[3], j), fam.cut(g[2], g[3], j + q)
                    sa = [tuple(x - fam.m - j * fam.P for x in g[3][v]) for v in a[1] + a[2]]
                    sb = [tuple(x - fam.m - (j + q) * fam.P for x in g[3][v]) for v in b[1] + b[2]]
                    va, vb = [z[v] for v in a[1] + a[2]], [z[v] for v in b[1] + b[2]]
                    if sa == sb and va == vb:
                        splice = j
                        break
                if splice is None:
                    continue
                # nullity one for every t = r mod q: every case must be settled by one of the primes
                use = {p: v for p, v in cyc.items() if not v[2]}
                val = lambda p, s: nullity[p][s] if s < use[p][0] + use[p][1] else nullity[p][use[p][0] + (s - use[p][0]) % use[p][1]]
                first = min(fam_t) - offset
                proof = None
                for size in (1, 2, 3):
                    for ps in itertools.combinations(use, size):
                        full = lcm(q, *(use[p][1] for p in ps))
                        lo = max(first, 0)
                        hi = max([lo] + [use[p][0] for p in ps]) + full
                        if hi > 400000:
                            continue
                        idx = [s for s in range(lo, hi) if (s + offset) % q == r]
                        if all(any(val(p, s) == 1 for p in ps) for s in idx):
                            proof = (ps, full, len(idx))
                            break
                    if proof:
                        break
                if proof:
                    sizes = [len(exact[t][2][2]) for t in fam_t]
                    fr = {frustration(exact[t][2][0], exact[t][2][1]) for t in fam_t}
                    ok, why = constant_frustration(exact[T][2][0], exact[T][2][1])
                    results.append((tail, q, r, sizes, 2 * fam.P * q, proof, fr, ok))
                    say(f"  PROVED: {sizes[0]} + {2*fam.P*q} r atoms, every r >= 0 (checked directly to {sizes[-1]}); kernel repeats from cut {splice}; "
                        f"nullity 1 by primes {proof[0]}, {proof[2]} cases; frustration {sorted(fr)}, constant for all r: {ok} ({why})")
                elif splice is not None:
                    # weaker but enough for "infinitely many": one prime, one residue class of its cycle
                    best = None
                    for p in use:
                        full = lcm(q, use[p][1])
                        for t in fam_t:
                            if t - offset >= use[p][0] and val(p, t - offset) == 1 and (best is None or full < best[0]):
                                best = (full, p, t)
                    if best:
                        full, p, t = best
                        fr = {frustration(exact[x][2][0], exact[x][2][1]) for x in fam_t}
                        ok, why = constant_frustration(exact[T][2][0], exact[T][2][1])
                        partial.append((full * 2 * fam.P, f"  PROVED (sparser): {len(exact[t][2][2])} + {full*2*fam.P} r atoms, every r >= 0; nuts found directly at "
                                        f"{[len(exact[x][2][2]) for x in fam_t]}; kernel repeats from cut {splice}; nullity 1 mod {p}, cycle {use[p][1]}; "
                                        f"frustration {sorted(fr)}, constant for all r: {ok} ({why})"))
            if any(x[0] == tail and x[1] == q for x in results):
                break
        else:
            if partial:
                step, text = min(partial)
                say(text)
                results.append((tail, step))
            else:
                say(f"  tail {tail}: nuts at {[len(exact[t][2][2]) for t in nuts]}, no proof found; cycles {cyc}")
    return fam, results


if __name__ == "__main__":
    args = sys.argv[1:]
    primes = (3, 5, 7, 11, 13)
    if "--primes" in args:
        i = args.index("--primes")
        primes = tuple(int(x) for x in args[i + 1].split(","))
        del args[i:i + 2]
    caps = [[int(x) for x in a] for a in args]
    certify(caps[0], caps[-1][::-1], primes=primes)
