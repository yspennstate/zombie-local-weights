"""Second implementation of the occupancy weights, for small cases.

usage: python3 check_occ2.py d m r q        (q a fraction such as 5664/10000)

A type is the sorted tuple of (site, age) pairs, minimal over all signed permutations of the
coordinates. The weights are found in floating point and the inequality is then checked with
exact rationals.
"""
import itertools
import sys
from fractions import Fraction
from math import ceil

d, m, r = map(int, sys.argv[1:4])
q = Fraction(sys.argv[4])
E = [tuple((s if k == i else 0) for k in range(d)) for i in range(d) for s in (1, -1)]
SYM = [(p, s) for p in itertools.permutations(range(d)) for s in itertools.product((1, -1), repeat=d)]


def canon(t):
    return min(tuple(sorted((tuple(s[i] * v[p[i]] for i in range(d)), a) for v, a in t)) for p, s in SYM)


def child(t, B, y):
    facts = {}

    def put(site, age):
        v = tuple(site[k] - y[k] for k in range(d))       # relative to the new vertex
        if sum(map(abs, v)) <= r:
            facts[v] = min(age, facts.get(v, age))

    put((0,) * d, 1)
    for e in E:
        if e not in B:
            put(e, 1)
    for v, a in t:
        if a < m:
            put(v, a + 1)
    return canon(facts.items())


def subsets(A):
    for n in range(1, len(A) + 1):
        for B in itertools.combinations(A, n):
            yield B


types = {(): 0}
order = [()]
table = []                      # table[i] = list of (B, [(y, child index)])
i = 0
while i < len(order):
    t = order[i]
    occupied = {v for v, a in t}
    A = [e for e in E if e not in occupied]
    rows = []
    for B in subsets(A):
        ys = []
        for y in B:
            c = child(t, set(B), y)
            if c not in types:
                types[c] = len(order)
                order.append(c)
            ys.append((y, types[c]))
        rows.append((B, ys))
    table.append(rows)
    i += 1
N = len(order)
print('types', N)


def apply(h, q, zero):
    out = []
    for rows in table:
        V = {(): zero}
        full = ()
        for B, ys in rows:
            rest = [V[tuple(e for e in B if e != y)] for y, c in ys]
            total = sum(h[c] for y, c in ys) + sum(rest)
            V[B] = max(max(rest), q * total / len(ys))
            full = B
        out.append(V[full])
    return out


h = [1.0] * N
for it in range(600):
    g = apply(h, float(q), 0.0)
    mh, mg = max(h), max(g)
    h = [0.5 * (a / mh + b / mg) for a, b in zip(h, g)]
    if it > 20 and it % 10 == 0 and max(abs(b / mg - a / mh) for a, b in zip(h, apply(h, float(q), 0.0))) < 1e-10:
        break
top = max(h)
h = [10 ** 8 * x / top + 1.0 for x in h]
for it in range(2000):
    g = apply(h, float(q), 0.0)
    if all(a + 0.5 < b for a, b in zip(g, h)):
        break
    h = [a + 1.0 for a in g]
H = [Fraction(ceil(x * 10 ** 4), 10 ** 4) for x in h]
G = apply(H, q, Fraction(0))
bad = sum(1 for a, b in zip(G, H) if a > b)
print('d=%d m=%d r=%d types=%d q=%s violations=%d %s' % (d, m, r, N, q, bad, 'FAIL' if bad else 'PASS'))
sys.exit(1 if bad else 0)
