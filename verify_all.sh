#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== [1/6] GF(8) [92, 9, 66]_8 algebraic check ==="
python3 "$ROOT/01_codetables_F8_92_9_66/verify_f8_zero_trust.py"

echo ""
echo "=== [2/6] Packomania 12 equal-circle packings (60-digit exact Decimal) ==="
python3 "$ROOT/02_packomania_12_records/verify_packomania_zip.py" "$ROOT/02_packomania_12_records/packomania_submission_2026.zip"

echo ""
echo "=== [3/6] 24 optimal (n, w, 1)-OOCs ==="
python3 "$ROOT/03_ooc_24_records/verify_ooc.py"

echo ""
echo "=== [4/6] 11 low-PSL binary sequences ==="
python3 "$ROOT/04_low_psl_11_records/verify_psl.py"

echo ""
echo "=== [5/6] 28 finite B_3 / B_2[2] / B_2[3] Sidon sets ==="
python3 "$ROOT/05_sidon_28_records/verify_sidon.py"

echo ""
echo "=== [6/6] 15 modular and integer 3-AP-free sets ==="
python3 "$ROOT/06_r3_15_records/verify_r3.py"

echo ""
echo "ALL 6/6 WITNESS SUITES VERIFIED CLEANLY."
