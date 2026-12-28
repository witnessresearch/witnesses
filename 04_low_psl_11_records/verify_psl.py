#!/usr/bin/env python3
"""Zero-dependency verifier for the 11 low-PSL binary sequences in low_psl_11_records.txt."""
import os, re
from fractions import Fraction

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    lines = [l.strip() for l in open(os.path.join(here, "low_psl_11_records.txt")) if l.strip()]
    assert len(lines) == 11
    for line in lines:
        parts = dict(re.findall(r"(\w+)=\s*([^\s]+)", line))
        N, exp_psl, exp_E, hx = int(parts["N"]), int(parts["PSL"]), int(parts["E"]), parts["HEX"]
        val = int(hx, 16)
        assert (val >> N) == 0, f"Nonzero left padding for N={N}"
        seq = [1 if ((val >> (N - 1 - i)) & 1) else -1 for i in range(N)]
        ck = [sum(seq[i] * seq[i + k] for i in range(N - k)) for k in range(1, N)]
        psl = max(abs(c) for c in ck)
        E = sum(c * c for c in ck)
        assert psl == exp_psl and E == exp_E
        mf = Fraction(N * N, 2 * E)
        print(f"PASS N={N:3d}  PSL={psl:2d}  E={E:5d}  MF={float(mf):.6f}")
    print("ALL 11 LOW-PSL SEQUENCES VERIFIED.")
