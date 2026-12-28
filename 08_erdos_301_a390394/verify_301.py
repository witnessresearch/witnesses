#!/usr/bin/env python3
import hashlib, json, sys
from fractions import Fraction

def prune_padic(a: int, cands: list[int], N: int) -> list[int]:
    primes = [p for p in range(2, N + 1) if all(p % d for d in range(2, int(p**0.5) + 1))]
    changed = True
    while changed:
        changed = False
        for p in primes:
            ae, x = 0, a
            while x % p == 0: x //= p; ae += 1
            me = 0
            for b in cands:
                e, y = 0, b
                while y % p == 0: y //= p; e += 1
                if e > me: me = e
            if me <= ae: continue
            q = p ** me
            idx = [i for i, b in enumerate(cands) if b % q == 0]
            if len(idx) == 1:
                cands.pop(idx[0]); changed = True; continue
            invs = [pow((cands[i] // q) % p, p - 2, p) for i in idx]
            r = len(idx)
            pref = [[0] * p for _ in range(r + 1)]; pref[0][0] = 1
            for j, w in enumerate(invs):
                for rem in range(p):
                    if pref[j][rem]: pref[j+1][rem] = pref[j+1][(rem+w)%p] = 1
            suff = [[0] * p for _ in range(r + 1)]; suff[r][0] = 1
            for j in range(r - 1, -1, -1):
                w = invs[j]
                for rem in range(p):
                    if suff[j+1][rem]: suff[j][rem] = suff[j][(rem+w)%p] = 1
            bad = [idx[j] for j, w in enumerate(invs)
                   if not any(pref[j][rem] and suff[j+1][((p - w) % p - rem) % p] for rem in range(p))]
            for pos in reversed(bad): cands.pop(pos); changed = True
    return cands

def has_unit_decomp(a: int, cands: list[int]) -> bool:
    target = Fraction(1, a)
    if sum(Fraction(1, b) for b in cands) < target: return False
    m1 = len(cands) // 2
    L, R = {Fraction(0)}, {Fraction(0)}
    for b in cands[:m1]:
        f = Fraction(1, b)
        L |= {s + f for s in L if s + f <= target}
    for b in cands[m1:]:
        f = Fraction(1, b)
        R |= {s + f for s in R if s + f <= target}
    return any((target - r) in L and (r > 0 or target in L) for r in R)

def verify_witness(N: int, A: list[int]):
    assert A == sorted(set(A)) and all(1 <= x <= N for x in A)
    for i, a in enumerate(A):
        cands = prune_padic(a, A[i + 1:], N)
        assert not has_unit_decomp(a, cands), f"FAIL: 1/{a} decomposed in A_{N}"

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "witness_301_N77.json"
    raw = open(path, "rb").read()
    data = json.loads(raw)
    N_max = data["new_exact_max_N"]
    gv = {int(k): v for k, v in data["g_values"].items()}
    assert gv[72] == 53
    for n in range(2, N_max + 1):
        assert gv[n - 1] <= gv[n] <= gv[n - 1] + 1
    for n in range(72, N_max + 1):
        A = data["witnesses"][str(n)]
        assert len(A) == gv[n]
        verify_witness(n, A)
    print(f"PASS | Erdos #301 (OEIS A390394) | verified N=72..{N_max} | g({N_max})={gv[N_max]}")
    print(f"SHA-256: {hashlib.sha256(raw).hexdigest()}")

if __name__ == "__main__":
    main()
