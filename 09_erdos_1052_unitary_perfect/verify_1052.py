#!/usr/bin/env python3
import hashlib, json, math, sys

def is_prime(n: int) -> bool:
    if n < 2: return False
    if n in (2, 3): return True
    if n % 2 == 0 or n % 3 == 0: return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0: return False
        i += 6
    return True

def factor(n: int) -> dict[int, int]:
    d, f = {}, 2
    while f * f <= n:
        while n % f == 0:
            d[f] = d.get(f, 0) + 1; n //= f
        f += 1 if f == 2 else 2
    if n > 1: d[n] = d.get(n, 0) + 1
    return d

def independent_search(B: int) -> list[int]:
    found = []
    def dfs(num: int, den: int, used: set[int], prod: int):
        g = math.gcd(num, den); num //= g; den //= g
        if num == 1 and den == 1: found.append(prod); return
        if num < den or num % 2 != 0 or den % 2 == 0: return
        R = (num & -num).bit_length() - 1
        cands = []
        for p, d_req in factor(den).items():
            if p in used or p ** d_req > B: return
            exps, pw, e = [], p ** d_req, d_req
            while pw <= B:
                if ((pw + 1) & -(pw + 1)).bit_length() - 1 <= R: exps.append((e, pw))
                pw *= p; e += 1
            if not exps: return
            cands.append((len(exps), -p, p, exps))
        if not cands: return
        _, _, p, exps = min(cands)
        used.add(p)
        for e, q in exps: dfs(num * q, den * (q + 1), used, prod * q)
        used.remove(p)
    a = 1
    while (1 << a) <= B:
        q = 1 << a; dfs(2 * q, q + 1, {2}, q); a += 1
    return sorted(found)

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "witness_1052_B1e9.json"
    raw = open(path, "rb").read()
    data = json.loads(raw)
    B, seen = data["component_box_B"], set()
    for sol in data["solutions"]:
        n, sig, primes = 1, 1, set()
        for p, e in sol:
            assert is_prime(p) and e >= 1 and p not in primes and p ** e <= B
            primes.add(p); n *= p ** e; sig *= p ** e + 1
        assert sig == 2 * n, f"FAIL: sigma*({n}) != 2*{n}"
        seen.add(n)
    assert seen == {6, 60, 90, 87360, 146361946186458562560000}
    assert independent_search(100000) == [6, 60, 90, 87360]
    print(f"PASS | Erdos #1052 | B={B} | solutions={len(seen)} | spot(1e5)=OK")
    print(f"SHA-256: {hashlib.sha256(raw).hexdigest()}")

if __name__ == "__main__":
    main()
