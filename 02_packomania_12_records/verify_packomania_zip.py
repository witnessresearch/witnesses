#!/usr/bin/env python3
"""
Pre-send stdlib-only verifier for packomania_submission_2026.zip (run BEFORE emailing Eckard Specht).
Supports both:
  1. Packomania download-style .txt files (# comments + rows "idx x y r")
  2. Packomania .pck files (Line 1 = bare radius, Line 2 = author name, Lines 3+ = "x y" or "idx x y")
Verifies:
  - SHA256SUMS.txt matches every coordinate file in the ZIP (if present)
  - Exact circle count N matching filename (csq<N> / cci<N>), consecutive indices, uniform radius r
  - Exact 60-digit Decimal boundary clearance >= 0 and pairwise distance >= 2r across all N(N-1)/2 pairs
"""
import hashlib
import os
import re
import sys
import zipfile
from decimal import Decimal, getcontext

getcontext().prec = 60


def parse_packing(name, text):
    raw_lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    data_lines = [ln for ln in raw_lines if not ln.startswith("#")]
    assert len(data_lines) >= 3, f"{name}: too few data lines"

    # Format 1: Packomania download-style .txt ("idx x y r")
    first_parts = data_lines[0].split()
    if len(first_parts) == 4 and first_parts[0].isdigit():
        coords = []
        radii = set()
        for ln in data_lines:
            parts = ln.split()
            assert len(parts) == 4, f"{name}: expected 4 columns, got {ln!r}"
            idx = int(parts[0])
            assert idx == len(coords) + 1, f"{name}: expected index {len(coords)+1}, got {idx}"
            coords.append((Decimal(parts[1]), Decimal(parts[2])))
            radii.add(Decimal(parts[3]))
        assert len(radii) == 1, f"{name}: non-uniform radii ({len(radii)} distinct)"
        return coords, next(iter(radii)), "txt-4col"

    # Format 2: Packomania .pck (line 1 = radius, line 2 = author, lines 3+ = coords)
    r = Decimal(data_lines[0])
    coords = []
    for ln in data_lines[2:]:
        parts = ln.split()
        if len(parts) == 2:
            x, y = Decimal(parts[0]), Decimal(parts[1])
        elif len(parts) == 3:
            x, y = Decimal(parts[1]), Decimal(parts[2])
        else:
            raise ValueError(f"{name}: unexpected .pck line {ln!r}")
        coords.append((x, y))
    return coords, r, "pck"


def verify_packing(name, raw_bytes, expected_sha=None):
    sha = hashlib.sha256(raw_bytes).hexdigest()
    if expected_sha is not None:
        assert sha == expected_sha, f"{name}: SHA-256 mismatch ({sha} != {expected_sha})"

    base = os.path.basename(name)
    m = re.match(r"^(csq|cci)(\d+)\.(txt|pck)$", base, re.IGNORECASE)
    assert m, f"{name}: unexpected coordinate filename"
    fam, exp_n = m.group(1).lower(), int(m.group(2))

    coords, r, fmt = parse_packing(base, raw_bytes.decode("utf-8"))
    assert len(coords) == exp_n, f"{base}: count {len(coords)} != {exp_n}"

    # Exact 60-digit boundary check (zero tolerance: must be >= 0)
    min_bnd = None
    if fam == "csq":
        half = Decimal("0.5")
        for x, y in coords:
            b = min(half - abs(x) - r, half - abs(y) - r)
            if min_bnd is None or b < min_bnd:
                min_bnd = b
    else:
        one = Decimal("1")
        for x, y in coords:
            b = (one - (x * x + y * y).sqrt()) - r
            if min_bnd is None or b < min_bnd:
                min_bnd = b
    assert min_bnd >= 0, f"{base}: BOUNDARY VIOLATION ({min_bnd})"

    # Exact 60-digit sweep-and-prune check over all N(N-1)/2 pairs
    two_r = Decimal(2) * r
    two_r_sq = two_r * two_r
    pts = sorted(coords, key=lambda p: p[0])
    n = len(pts)
    min_pair = None
    for i in range(n):
        xi, yi = pts[i]
        for j in range(i + 1, n):
            xj, yj = pts[j]
            dx = xj - xi
            if dx >= two_r:
                break
            dy = abs(yj - yi)
            if dy < two_r:
                d2 = dx * dx + dy * dy
                assert d2 >= two_r_sq, f"{base}: OVERLAP ({i},{j})"
                margin = d2.sqrt() - two_r
                if min_pair is None or margin < min_pair:
                    min_pair = margin

    pairs = n * (n - 1) // 2
    print(f"PASS {base:11s} [{fmt}] N={n:4d} r={str(r)[:22]} min_bnd={min_bnd:.3e} min_pair={min_pair:.3e} SHA={sha[:10]}")
    return n, pairs


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 verify_packomania_zip.py <packomania_submission_2026.zip>")
        sys.exit(1)

    with zipfile.ZipFile(sys.argv[1]) as zf:
        names = [i.filename for i in zf.infolist() if not i.is_dir() and not i.filename.startswith("__MACOSX")]
        sha_map = {}
        if "SHA256SUMS.txt" in names:
            for ln in zf.read("SHA256SUMS.txt").decode("utf-8").splitlines():
                if ln.strip():
                    h, fn = ln.split()
                    sha_map[fn] = h

        coord_files = sorted(
            f for f in names
            if re.match(r"^(csq|cci)\d+\.(txt|pck)$", os.path.basename(f), re.IGNORECASE)
        )
        assert coord_files, "No csq*/cci* coordinate files found in ZIP!"
        total_n, total_pairs = 0, 0
        for f in coord_files:
            n, pairs = verify_packing(f, zf.read(f), sha_map.get(os.path.basename(f)))
            total_n += n
            total_pairs += pairs

    print(f"\nALL {len(coord_files)} PACKOMANIA FILES VERIFIED ({total_n:,} circles, {total_pairs:,} pairs, 0 overlaps, 0 boundary violations).")
