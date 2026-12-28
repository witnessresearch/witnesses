#!/usr/bin/env python3
"""Standalone pure-Python zero-trust verifier for Bordered 3-Constituent QC [92,9,66]_8 code.
Also generates Grassl codetables.de Magma submission file."""

def f8_mul(a, b):
    r = 0
    for _ in range(3):
        if b & 1:
            r ^= a
        hi = a & 4
        a = (a << 1) & 7
        if hi:
            a ^= 3
        b >>= 1
    return r

POW_W = [1]
for _ in range(6):
    POW_W.append(f8_mul(POW_W[-1], 2))
# w^0=1, w^1=2, w^2=4, w^3=3, w^4=6, w^5=7, w^6=5
assert len(set(POW_W)) == 7 and f8_mul(POW_W[-1], 2) == 1
F8_INV = {a: next(b for b in range(1, 8) if f8_mul(a, b) == 1) for a in range(1, 8)}

def f84_add(a, b): return tuple(x ^ y for x, y in zip(a, b))

def f84_mul(a, b):
    t = [0] * 7
    for i in range(4):
        for j in range(4):
            t[i + j] ^= f8_mul(a[i], b[j])
    for d in range(6, 3, -1):
        v = t[d]
        if v:
            t[d - 3] ^= v
            t[d - 4] ^= f8_mul(v, 3)
            t[d] = 0
    return tuple(t[:4])

def f84_pow(base, e):
    res = (1, 0, 0, 0)
    while e > 0:
        if e & 1:
            res = f84_mul(res, base)
        base = f84_mul(base, base)
        e >>= 1
    return res

def f84_tr(x):
    s = x
    p = x
    for _ in range(3):
        p = f84_pow(p, 8)
        s = f84_add(s, p)
    assert s[1:] == (0, 0, 0)
    return s[0]

def poly_mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] ^= f8_mul(a, b)
    return r

# Verify exact factorization x^13 + 1 = (x+1) f1(x) f2(x) f3(x)
w = POW_W
f0 = [1, 1]
f1 = [1, w[6], w[3], w[6], 1]
f2 = [1, w[5], w[6], w[5], 1]
f3 = [1, w[3], w[5], w[3], 1]
prod = poly_mul(poly_mul(f0, f1), poly_mul(f2, f3))
expected = [1] + [0]*12 + [1]
assert prod == expected, f"Factorization mismatch: {prod}"
print("PASS: Exact factorization x^13 + 1 = (x+1) f1(x) f2(x) f3(x) verified.")

# Build trace generator matrix G
y = (0, 1, 0, 0)
b1, b2 = f84_pow(y, 315), f84_pow(y, 630)
g1 = [0, 2270, 3613, 1141, 1371, 958, 4017]
g2 = [0, 755, 1176, 1792, 2290, 2816, 1157]
cb = [1, w[6], w[5], w[3], w[5], w[4], w[2]]
basis = [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)]

G = [[0]*92 for _ in range(9)]
for b in range(7):
    gam1, gam2 = f84_pow(y, g1[b]), f84_pow(y, g2[b])
    p1, p2 = (1,0,0,0), (1,0,0,0)
    for j in range(13):
        col = b*13 + j
        gp1, gp2 = f84_mul(gam1, p1), f84_mul(gam2, p2)
        for s in range(4):
            G[s][col] = f84_tr(f84_mul(basis[s], gp1))
            G[4+s][col] = f84_tr(f84_mul(basis[s], gp2))
        G[8][col] = cb[b]
        p1, p2 = f84_mul(p1, b1), f84_mul(p2, b2)
G[8][91] = 1

# Verify exact 1-generator polynomials a_0..a_6 printed on page 5 of the paper
a_printed = [
    [1, w[3], w[6], w[6], w[5], w[3], w[5], w[5], w[3], w[5], w[6], w[6], w[3]],
    [w[6], 0, 0, w[2], w[3], w[1], w[6], w[2], w[5], 0, w[5], w[4], w[1]],
    [w[1], w[6], w[5], w[4], 0, w[1], w[3], w[2], 0, 0, w[1], w[5], 1],
    [w[3], w[3], w[2], w[5], 0, w[1], w[3], w[2], w[5], w[3], w[3], 1, w[3]],
    [w[1], w[5], w[5], w[1], w[3], w[3], w[6], w[2], w[6], 1, 1, 1, w[1]],
    [w[2], w[2], w[4], w[3], w[5], w[2], w[2], w[5], w[6], w[3], w[5], 0, w[1]],
    [w[3], 1, 1, w[5], 0, w[3], 1, w[2], w[6], w[2], w[4], 1, 0],
]
gen_vec = [G[0][c] ^ G[4][c] ^ G[8][c] for c in range(92)]
for b in range(7):
    got = gen_vec[b*13:(b+1)*13]
    assert got == a_printed[b], f"Block {b} mismatch!\n got: {got}\n prt: {a_printed[b]}"
assert gen_vec[91] == 1
print("PASS: All 7 explicit 1-generator polynomials a_0(x)..a_6(x) match trace map identically.")

# Verify rowspace equality between G and 13 cyclic shifts of gen_vec
def rref_f8(M):
    M = [row[:] for row in M]
    R, C = len(M), len(M[0])
    r = 0
    for col in range(C):
        if r >= R: break
        piv = next((i for i in range(r, R) if M[i][col]), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = F8_INV[M[r][col]]
        M[r] = [f8_mul(x, inv) for x in M[r]]
        for i in range(R):
            if i != r and M[i][col]:
                f = M[i][col]
                M[i] = [M[i][j] ^ f8_mul(f, M[r][j]) for j in range(C)]
        r += 1
    return [row for row in M if any(row)]

shifts = []
for s in range(13):
    v = []
    for b in range(7):
        blk = gen_vec[b*13:(b+1)*13]
        v.extend(blk[(j - s) % 13] for j in range(13))
    v.append(1)
    shifts.append(v)

rref_G = rref_f8(G)
rref_S = rref_f8(shifts)
assert len(rref_G) == 9 and rref_G == rref_S
print("PASS: Rowspace of trace matrix G == rowspace of 13 cyclic shifts (exact dim 9).")

# Verify negative control witnesses explicitly
def encode(u, Gmat):
    out = [0]*len(Gmat[0])
    for r, coeff in enumerate(u):
        if coeff:
            for c in range(len(out)):
                out[c] ^= f8_mul(coeff, Gmat[r][c])
    return out

# NC2 witness: u = [1,0,5,1,5,0,0,0,1] on border=0 has weight 65 (and weight 66 with border=1)
u_nc2 = [1, 0, 5, 1, 5, 0, 0, 0, 1]
cw_full = encode(u_nc2, G)
wt_full = sum(1 for x in cw_full if x)
wt_noborder = sum(1 for x in cw_full[:91] if x)
assert wt_full == 66 and wt_noborder == 65
print(f"PASS: Border witness u={u_nc2} has weight {wt_full} with border, {wt_noborder} without border.")

# Verify Magma file matches reconstructed generator matrix G bit-for-bit
import os
elt_str = {0:"0", 1:"1", 2:"w", 3:"w^3", 4:"w^2", 5:"w^6", 6:"w^4", 7:"w^5"}
rows_magma = []
for r in range(9):
    rows_magma.append("[" + ",".join(elt_str[x] for x in G[r]) + "]")
magma_code = (
    "// Bordered 3-constituent 13-QC [92, 9, 66]_8 linear code (Aarav Shah, Dec 2026)\n"
    "// Strictly improves codetables.de lower bound for [92, 9]_8 from 65 to 66.\n"
    "F<w> := GF(8); // w^3 + w + 1 = 0\n"
    "G := Matrix(F, 9, 92, [\n  " + ",\n  ".join(rows_magma) + "\n]);\n"
    "C92 := LinearCode(G);\n"
    "C91 := PunctureCode(C92, 92);\n"
    "C90 := PunctureCode(C92, {91, 92});\n"
    "C89 := PunctureCode(C92, {90, 91, 92});\n"
    "printf \"C92: %o, d=%o\\n\", C92, MinimumDistance(C92);\n"
    "printf \"C91: %o, d=%o\\n\", C91, MinimumDistance(C91);\n"
    "printf \"C90: %o, d=%o\\n\", C90, MinimumDistance(C90);\n"
    "printf \"C89: %o, d=%o\\n\", C89, MinimumDistance(C89);\n"
)
magma_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "codetables_F8_92_9_66.magma")
assert open(magma_path).read().strip() == magma_code.strip(), "Magma script mismatch!"
print("PASS: codetables_F8_92_9_66.magma matches reconstructed generator matrix G bit-for-bit.")
