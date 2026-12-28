#!/usr/bin/env python3
"""Zero-dependency verifier for all 28 finite B_3, B_2[2], B_2[3] sets in sidon_28_records.json."""
import hashlib, itertools, json, os
from collections import Counter

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(here, "sidon_28_records.json")))
    for fam, h, g in [("B3", 3, 1), ("B2_2", 2, 2), ("B2_3", 2, 3)]:
        for rec in data[fam]:
            k, D, A = rec["k"], rec["D"], rec["A"]
            assert len(A) == k and A[0] == 0 and A[-1] == D and A == sorted(set(A))
            counts = Counter(sum(tup) for tup in itertools.combinations_with_replacement(A, h))
            assert max(counts.values()) <= g, f"{fam} k={k} exceeds g={g}"
            sha = hashlib.sha256(",".join(map(str, A)).encode()).hexdigest()
            assert sha == rec["sha256_csv"]
            print(f"PASS {fam:4s} k={k:2d} D={D:5d} N={D+1:5d} max_r={max(counts.values())} SHA256={sha[:12]}")
    print("ALL 28 SIDON SETS VERIFIED.")
