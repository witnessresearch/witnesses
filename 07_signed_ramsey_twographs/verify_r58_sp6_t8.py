#!/usr/bin/env python3
"""Independent <50-line zero-dependency verifier: r_pm(5, 8) >= 29 via comp(T(8))."""
from itertools import combinations

verts = list(combinations(range(8), 2))  # 28 edges of K_8
n = len(verts)
sign = [[-1 if (set(verts[i]) & set(verts[j])) else 1 for j in range(n)] for i in range(n)]

def max_clique(adj, m):
    best = 0
    def bk(P, d):
        nonlocal best
        if not P:
            if d > best: best = d
            return
        if d + P.bit_count() <= best: return
        u, md, tmp = -1, -1, P
        while tmp:
            b = tmp & -tmp; v = b.bit_length() - 1
            deg = (P & adj[v]).bit_count()
            if deg > md: md, u = deg, v
            tmp ^= b
        cand = P & ~adj[u]
        while cand:
            b = cand & -cand; v = b.bit_length() - 1
            bk(P & adj[v], d + 1); P ^= b; cand ^= b
    bk((1 << m) - 1, 0)
    return best

max_bal = max_anti = 0
for v0 in range(n):
    oth = [u for u in range(n) if u != v0]
    m = len(oth)
    pos, neg = [0] * m, [0] * m
    for i in range(m):
        for j in range(i + 1, m):
            s = sign[v0][oth[i]] * sign[v0][oth[j]] * sign[oth[i]][oth[j]]
            if s == 1: pos[i] |= 1 << j; pos[j] |= 1 << i
            else:      neg[i] |= 1 << j; neg[j] |= 1 << i
    max_bal = max(max_bal, 1 + max_clique(pos, m))
    max_anti = max(max_anti, 1 + max_clique(neg, m))

assert max_bal == 4 and max_anti == 7, (max_bal, max_anti)
print(f"VERIFIED n={n} comp(T(8)) [Sp(6,2)]: max_balanced={max_bal}, max_antibalanced={max_anti} => r_pm(5, 8) >= 29")
