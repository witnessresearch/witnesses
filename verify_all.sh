#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== [1/9] GF(8) [92, 9, 66]_8 algebraic check ==="
python3 "$ROOT/01_codetables_F8_92_9_66/verify_f8_zero_trust.py"

echo ""
echo "=== [2/9] Packomania 12 equal-circle packings (60-digit exact Decimal) ==="
python3 "$ROOT/02_packomania_12_records/verify_packomania_zip.py" "$ROOT/02_packomania_12_records/packomania_submission_2026.zip"

echo ""
echo "=== [3/9] 24 optimal (n, w, 1)-OOCs ==="
python3 "$ROOT/03_ooc_24_records/verify_ooc.py"

echo ""
echo "=== [4/9] 11 low-PSL binary sequences ==="
python3 "$ROOT/04_low_psl_11_records/verify_psl.py"

echo ""
echo "=== [5/9] 28 finite B_3 / B_2[2] / B_2[3] Sidon sets ==="
python3 "$ROOT/05_sidon_28_records/verify_sidon.py"

echo ""
echo "=== [6/9] 15 modular and integer 3-AP-free sets ==="
python3 "$ROOT/06_r3_15_records/verify_r3.py"

echo ""
echo "=== [7/9] Signed Ramsey r_pm(5, 8) >= 29 (Sp(6,2) / comp(T(8)), all 28 roots) ==="
python3 "$ROOT/07_signed_ramsey_twographs/verify_r58_sp6_t8.py"

echo ""
echo "=== [8/9] Erdos #301 / OEIS A390394 (feasible lower-bound witnesses, exact Fraction check) ==="
python3 "$ROOT/08_erdos_301_a390394/verify_301.py" "$ROOT/08_erdos_301_a390394/witness_301_N77.json"

echo ""
echo "=== [9/9] Erdos #1052 unitary perfect numbers (max p^e > 10^9) ==="
python3 "$ROOT/09_erdos_1052_unitary_perfect/verify_1052.py" "$ROOT/09_erdos_1052_unitary_perfect/witness_1052_B1e9.json"

echo ""
echo "ALL 9/9 WITNESS SUITES VERIFIED CLEANLY."
