#!/usr/bin/env python3
"""Zero-dependency verifier for all 24 optimal (n, w, 1)-OOCs in ooc_24_records.json."""
import hashlib, json, os

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(here, "ooc_24_records.json")))
    assert len(data) == 24
    for rec in data:
        n, w, M, blocks = rec["n"], rec["w"], rec["M"], rec["blocks"]
        assert M == len(blocks) == (n - 1) // (w * (w - 1))
        diffs = set()
        for b in blocks:
            assert len(b) == w and len(set(b)) == w and all(0 <= x < n for x in b)
            for i in range(w):
                for j in range(w):
                    if i != j:
                        d = (b[i] - b[j]) % n
                        assert d != 0 and d not in diffs
                        diffs.add(d)
        assert len(diffs) == M * w * (w - 1)
        canon = f"OOC({n},{w},1,1)|M={M}|" + ";".join(",".join(map(str, b)) for b in blocks)
        assert hashlib.sha256(canon.encode()).hexdigest() == rec["sha256"]
        print(f"PASS ({n:3d},{w},1)-OOC  M={M:2d}  diffs={len(diffs):3d}  SHA256={rec['sha256'][:12]}")
    print("ALL 24 OPTIMAL OOCs VERIFIED.")
