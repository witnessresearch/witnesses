#!/usr/bin/env python3
"""Zero-dependency verifier for all 15 modular and integer 3-AP-free sets in r3_15_records.json."""
import json, os

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(here, "r3_15_records.json")))
    pairs = 0
    for rec in data["modular"]:
        K, M, A = rec["K"], rec["M"], rec["A"]
        assert len(A) == K and A == sorted(set(A)) and A[0] >= 0 and A[-1] < M
        S = set(A)
        if M % 2 == 0:
            for x in A:
                assert (x + M // 2) % M not in S
        for i in range(K):
            for j in range(i + 1, K):
                pairs += 1
                a, c = A[i], A[j]
                assert (2 * a - c) % M not in S and (2 * c - a) % M not in S
        print(f"PASS modular m({K:3d}) <= {M:4d} (antipodal-free)")
    for rec in data["integer"]:
        K, N, A = rec["K"], rec["N"], rec["A"]
        assert len(A) == K and A == sorted(set(A)) and A[0] >= 1 and A[-1] <= N
        S = set(A)
        for i in range(K):
            for j in range(i + 1, K):
                pairs += 1
                s = A[i] + A[j]
                if (s & 1) == 0:
                    assert (s >> 1) not in S
        print(f"PASS integer a({K:4d}) <= {N:5d}  (r_3({N}) >= {K})")
    print(f"ALL 15 3-AP-FREE SETS VERIFIED ({pairs:,} pairs checked, 0 violations).")
