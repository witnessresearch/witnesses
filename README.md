# Witness Research — Verified Combinatorial & Coding Exhibits

[![Verify All Witnesses](https://github.com/witnessresearch/witnesses/actions/workflows/verify.yml/badge.svg)](https://github.com/witnessresearch/witnesses/actions/workflows/verify.yml)

Zero-dependency witness files and independent verifiers for six mathematical and combinatorial construction suites by **Witness Research** (founded by Aarav Shah).

Every exhibit in this repository can be verified locally from scratch using Python 3 standard library (and optionally `g++` / Magma for the exhaustive $\mathbb{F}_8$ linear code weight check):

```bash
bash verify_all.sh
```

## Contents

| Directory | Exhibit | Key Verified Result | Verifier |
| :--- | :--- | :--- | :--- |
| [`01_codetables_F8_92_9_66/`](01_codetables_F8_92_9_66/) | Bordered 13-QC Linear Code over $\mathbb{F}_8$ | `[92, 9, 66]_8` improving `codetables.de` lower bound (`65 -> 66`); exhaustive check over all $8^9 - 1$ codewords (`A_66 = 4732`). | `verify_f8_zero_trust.py`, `verify_f8_zero_trust.cpp`, `codetables_F8_92_9_66.magma` |
| [`02_packomania_12_records/`](02_packomania_12_records/) | 12 Equal-Circle Packings (`csq` & `cci`) | 8 unit-square (`csq746, 787, 838, 843, 910, 917, 943, 947`) and 4 unit-circle (`cci936, 1050, 1071, 1087`) packings; verified in 60-digit exact `Decimal` across all `11,075` circles and `5,169,978` pairs (`0` overlaps, `0` boundary violations, `12/12` SHA-256 match). | `verify_packomania_zip.py` |
| [`03_ooc_24_records/`](03_ooc_24_records/) | 24 Optimal $(n, w, 1)$-OOCs ($w \in \{5, 6, 7\}$) | Johnson-bound difference packings including $n \in \{143, 144, 146, 163, 167\}$ ($w=5$) plus 19 additional lengths up to `(211,5,1)`, `(196,6,1)`, `(200,7,1)`; `0` cyclic difference collisions, `24/24` SHA-256 match. | `verify_ooc.py` |
| [`04_low_psl_11_records/`](04_low_psl_11_records/) | 11 Low-PSL Binary Sequences ($307 \le N \le 405$) | `PSL = 11` up to $N = 311$, `PSL = 12` up to $N = 352$, `PSL = 13` at $N \in \{390, 400, 405\}$; verified across all `3,855` aperiodic autocorrelation lags. | `verify_psl.py` |
| [`05_sidon_28_records/`](05_sidon_28_records/) | 28 Finite $B_3$, $B_2[2]$, & $B_2[3]$ Sidon Sets | 10 finite $B_3$ sets ($k = 29..38$, incl. $D(29) \le 15504$, $D(30) \le 17023$), 12 $B_2[2]$ ($k = 19..30$), 6 $B_2[3]$ ($k = 20..30$); exhaustively verified over all unordered $h$-sums. | `verify_sidon.py` |
| [`06_r3_15_records/`](06_r3_15_records/) | 15 Modular & Integer 3-AP-Free Sets | 10 antipodal-free modular sets (incl. $m(81) \le 825$) and 5 integer milestones ($a(78) \le 470$ through $a(1024) \le 25948$); exhaustively verified across `744,133` pairs. | `verify_r3.py` |

## Notes on Verification
- `verify_all.sh` runs only Python 3 standard-library verifiers (no third-party packages required).
- For `01_codetables_F8_92_9_66`, you can additionally compile and run the exhaustive $8^9 - 1$ codeword check with `g++ -O3 -std=c++17 01_codetables_F8_92_9_66/verify_f8_zero_trust.cpp -o /tmp/verify_f8 && /tmp/verify_f8`.
- `02_packomania_12_records/packomania_submission_2026.zip` is preserved verbatim as exported; `verify_packomania_zip.py` performs an independent stdlib 60-digit `Decimal` verification of all 12 coordinate files and `SHA256SUMS.txt` without executing any script inside the archive.

## Contact
**Witness Research** — Founded by Aarav Shah  
Email: `witnessresearchlive@gmail.com`  
GitHub: `https://github.com/witnessresearch`
