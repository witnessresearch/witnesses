#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cassert>

// Standalone zero-trust C++20 verifier for Bordered Three-Constituent QC [92,9,66]_8 code
// and its punctured descendants [91,9,65]_8, [90,9,64]_8, [89,9,63]_8.
// Zero orbit shortcuts: enumerates all (8^9 - 1) / 7 = 19,173,961 projective codewords.

static uint8_t f8_mul_tbl[8][8];
static uint8_t f8_inv_tbl[8];

static uint8_t f8_mul_raw(uint8_t a, uint8_t b) {
    uint8_t r = 0;
    for (int i = 0; i < 3; ++i) {
        if (b & 1) r ^= a;
        bool hi = (a & 4) != 0;
        a = (a << 1) & 7;
        if (hi) a ^= 3; // t^3 + t + 1 = 0
        b >>= 1;
    }
    return r;
}

static void init_f8() {
    for (int a = 0; a < 8; ++a)
        for (int b = 0; b < 8; ++b)
            f8_mul_tbl[a][b] = f8_mul_raw(a, b);
    // Exhaustively check F8 field axioms
    for (int a = 0; a < 8; ++a)
        for (int b = 0; b < 8; ++b)
            for (int c = 0; c < 8; ++c) {
                assert(f8_mul_tbl[f8_mul_tbl[a][b]][c] == f8_mul_tbl[a][f8_mul_tbl[b][c]]);
                assert(f8_mul_tbl[a][b ^ c] == (f8_mul_tbl[a][b] ^ f8_mul_tbl[a][c]));
            }
    f8_inv_tbl[0] = 0;
    for (int a = 1; a < 8; ++a) {
        int found = 0;
        for (int b = 1; b < 8; ++b)
            if (f8_mul_tbl[a][b] == 1) { f8_inv_tbl[a] = b; ++found; }
        assert(found == 1);
    }
}

struct F84 {
    std::array<uint8_t, 4> c{0, 0, 0, 0}; // c0 + c1*y + c2*y^2 + c3*y^3, y^4 = y + (w+1) = y + 3
    bool operator==(const F84& o) const { return c == o.c; }
    bool operator!=(const F84& o) const { return c != o.c; }
};

static F84 f84_add(const F84& a, const F84& b) {
    return {{uint8_t(a.c[0]^b.c[0]), uint8_t(a.c[1]^b.c[1]), uint8_t(a.c[2]^b.c[2]), uint8_t(a.c[3]^b.c[3])}};
}

static F84 f84_mul(const F84& a, const F84& b) {
    uint8_t t[7] = {0};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            t[i + j] ^= f8_mul_tbl[a.c[i]][b.c[j]];
    for (int d = 6; d >= 4; --d) {
        uint8_t v = t[d];
        if (v) {
            t[d - 3] ^= v;                 // * y
            t[d - 4] ^= f8_mul_tbl[v][3];  // * (w + 1)
            t[d] = 0;
        }
    }
    return {{t[0], t[1], t[2], t[3]}};
}

static F84 f84_pow(F84 base, int exp) {
    F84 res{{1, 0, 0, 0}};
    while (exp > 0) {
        if (exp & 1) res = f84_mul(res, base);
        base = f84_mul(base, base);
        exp >>= 1;
    }
    return res;
}

static uint8_t f84_tr(const F84& x) {
    F84 s = x, p = x;
    for (int i = 0; i < 3; ++i) {
        p = f84_pow(p, 8);
        s = f84_add(s, p);
    }
    assert(s.c[1] == 0 && s.c[2] == 0 && s.c[3] == 0);
    return s.c[0];
}

static int rank_f8(std::vector<std::vector<uint8_t>> M) {
    int R = (int)M.size(), C = (int)M[0].size(), r = 0;
    for (int col = 0; col < C && r < R; ++col) {
        int piv = -1;
        for (int i = r; i < R; ++i) if (M[i][col]) { piv = i; break; }
        if (piv == -1) continue;
        std::swap(M[r], M[piv]);
        uint8_t inv = f8_inv_tbl[M[r][col]];
        for (int j = col; j < C; ++j) M[r][j] = f8_mul_tbl[M[r][j]][inv];
        for (int i = 0; i < R; ++i) {
            if (i != r && M[i][col]) {
                uint8_t f = M[i][col];
                for (int j = col; j < C; ++j) M[i][j] ^= f8_mul_tbl[f][M[r][j]];
            }
        }
        ++r;
    }
    return r;
}

struct EnumResult {
    int d[4];
    uint64_t Ad[4][4]; // Ad[idx][delta] for w = d[idx] + delta
};

static EnumResult exhaustive_enum(const std::vector<std::vector<uint8_t>>& G) {
    // Bit-slice rows into 2 x 64-bit words per bit-plane (3 bit planes for F8)
    uint64_t R_lo[9][3] = {{0}}, R_hi[9][3] = {{0}};
    for (int r = 0; r < 9; ++r) {
        for (int col = 0; col < 92; ++col) {
            uint8_t v = G[r][col];
            for (int bit = 0; bit < 3; ++bit) {
                if ((v >> bit) & 1) {
                    if (col < 64) R_lo[r][bit] |= (1ULL << col);
                    else          R_hi[r][bit] |= (1ULL << (col - 64));
                }
            }
        }
    }
    // Precompute scaled rows R_sc[r][a][bit] for a in 0..7
    uint64_t Slo[9][8][3] = {{{0}}}, Shi[9][8][3] = {{{0}}};
    for (int r = 0; r < 9; ++r) {
        for (int a = 0; a < 8; ++a) {
            for (int col = 0; col < 92; ++col) {
                uint8_t v = f8_mul_tbl[a][G[r][col]];
                for (int bit = 0; bit < 3; ++bit) {
                    if ((v >> bit) & 1) {
                        if (col < 64) Slo[r][a][bit] |= (1ULL << col);
                        else          Shi[r][a][bit] |= (1ULL << (col - 64));
                    }
                }
            }
        }
    }
    uint64_t hist[4][93] = {{0}};
    const uint64_t mask_hi[4] = {
        (1ULL << 28) - 1, // n=92 -> 28 hi bits
        (1ULL << 27) - 1, // n=91 -> 27 hi bits
        (1ULL << 26) - 1, // n=90 -> 26 hi bits
        (1ULL << 25) - 1  // n=89 -> 25 hi bits
    };
    // Enumerate all projective messages: leading nonzero coordinate = 1 at position lead in 0..8
    uint64_t total_proj = 0;
    for (int lead = 0; lead < 9; ++lead) {
        int rem = 8 - lead;
        uint64_t count = 1ULL << (3 * rem);
        for (uint64_t mask = 0; mask < count; ++mask) {
            uint64_t lo0 = Slo[lead][1][0], lo1 = Slo[lead][1][1], lo2 = Slo[lead][1][2];
            uint64_t hi0 = Shi[lead][1][0], hi1 = Shi[lead][1][1], hi2 = Shi[lead][1][2];
            uint64_t m = mask;
            for (int r = lead + 1; r < 9; ++r) {
                uint8_t a = m & 7;
                m >>= 3;
                if (a) {
                    lo0 ^= Slo[r][a][0]; lo1 ^= Slo[r][a][1]; lo2 ^= Slo[r][a][2];
                    hi0 ^= Shi[r][a][0]; hi1 ^= Shi[r][a][1]; hi2 ^= Shi[r][a][2];
                }
            }
            uint64_t nz_lo = lo0 | lo1 | lo2;
            uint64_t nz_hi = hi0 | hi1 | hi2;
            int wlo = __builtin_popcountll(nz_lo);
            for (int k = 0; k < 4; ++k) {
                int w = wlo + __builtin_popcountll(nz_hi & mask_hi[k]);
                hist[k][w] += 7; // 7 nonzero scalar multiples in F8*
            }
            ++total_proj;
        }
    }
    assert(total_proj == 19173961ULL);
    EnumResult res{};
    for (int k = 0; k < 4; ++k) {
        int d = 1;
        while (d <= 92 && hist[k][d] == 0) ++d;
        res.d[k] = d;
        for (int del = 0; del < 4; ++del)
            res.Ad[k][del] = (d + del <= 92) ? hist[k][d + del] : 0;
    }
    return res;
}

static std::vector<std::vector<uint8_t>> build_G(
    const std::array<int, 7>& g1, const std::array<int, 7>& g2,
    const std::array<uint8_t, 7>& cb, uint8_t border_val) {
    F84 y{{0, 1, 0, 0}};
    F84 b1 = f84_pow(y, 315), b2 = f84_pow(y, 630);
    F84 basis[4] = {{{1,0,0,0}}, {{0,1,0,0}}, {{0,0,1,0}}, {{0,0,0,1}}};
    std::vector<std::vector<uint8_t>> G(9, std::vector<uint8_t>(92, 0));
    for (int b = 0; b < 7; ++b) {
        F84 gam1 = f84_pow(y, g1[b]);
        F84 gam2 = f84_pow(y, g2[b]);
        F84 p1{{1,0,0,0}}, p2{{1,0,0,0}};
        for (int j = 0; j < 13; ++j) {
            int col = b * 13 + j;
            F84 gp1 = f84_mul(gam1, p1);
            F84 gp2 = f84_mul(gam2, p2);
            for (int s = 0; s < 4; ++s) {
                G[s][col]     = f84_tr(f84_mul(basis[s], gp1));
                G[4 + s][col] = f84_tr(f84_mul(basis[s], gp2));
            }
            G[8][col] = cb[b];
            p1 = f84_mul(p1, b1);
            p2 = f84_mul(p2, b2);
        }
    }
    G[8][91] = border_val;
    return G;
}

int main() {
    init_f8();
    F84 y{{0, 1, 0, 0}}, one{{1, 0, 0, 0}};
    // Verify primitivity of y (order 4095 = 3^2 * 5 * 7 * 13)
    assert(f84_pow(y, 4095) == one);
    for (int d : {4095/3, 4095/5, 4095/7, 4095/13}) assert(f84_pow(y, d) != one);
    F84 b1 = f84_pow(y, 315), b2 = f84_pow(y, 630);
    assert(f84_pow(b1, 13) == one && b1 != one);
    assert(f84_pow(b2, 13) == one && b2 != one);

    // w = 2, w^2 = 4, w^3 = 3, w^4 = 6, w^5 = 7, w^6 = 5
    std::array<int, 7> g1 = {0, 2270, 3613, 1141, 1371, 958, 4017};
    std::array<int, 7> g2 = {0, 755, 1176, 1792, 2290, 2816, 1157};
    std::array<uint8_t, 7> cb = {1, 5, 7, 3, 7, 6, 4};

    auto G = build_G(g1, g2, cb, 1);
    for (int k = 0; k < 4; ++k) {
        int n = 92 - k;
        std::vector<std::vector<uint8_t>> Gn(9, std::vector<uint8_t>(n));
        for (int r = 0; r < 9; ++r)
            for (int c = 0; c < n; ++c) Gn[r][c] = G[r][c];
        assert(rank_f8(Gn) == 9);
    }
    auto res = exhaustive_enum(G);
    int ns[4] = {92, 91, 90, 89};
    int exp_d[4] = {66, 65, 64, 63};
    uint64_t exp_Ad[4] = {4732, 3276, 2387, 1736};
    for (int k = 0; k < 4; ++k) {
        std::cout << "[" << ns[k] << ", 9, " << res.d[k] << "]_8: A_" << res.d[k]
                  << "=" << res.Ad[k][0] << ", A_" << (res.d[k]+1) << "=" << res.Ad[k][1]
                  << ", A_" << (res.d[k]+2) << "=" << res.Ad[k][2] << "\n";
        assert(res.d[k] == exp_d[k]);
        assert(res.Ad[k][0] == exp_Ad[k]);
    }
    assert(res.Ad[0][1] == 10556 && res.Ad[0][2] == 23478);

    // Negative controls
    auto g1_nc1 = g1; g1_nc1[1] = 2271;
    auto res_nc1 = exhaustive_enum(build_G(g1_nc1, g2, cb, 1));
    std::cout << "NC1 (g1,1=2271): d=" << res_nc1.d[0] << " (expected 64 < 66, REJECTED)\n";
    assert(res_nc1.d[0] == 64);

    auto res_nc2 = exhaustive_enum(build_G(g1, g2, cb, 0));
    std::cout << "NC2 (border=0): d=" << res_nc2.d[0] << " (expected 65 < 66, REJECTED)\n";
    assert(res_nc2.d[0] == 65);

    auto G_nc3 = G;
    for (int c = 0; c < 92; ++c) G_nc3[8][c] = G[0][c] ^ G[4][c];
    int rk_nc3 = rank_f8(G_nc3);
    std::cout << "NC3 (rank drop): rank=" << rk_nc3 << " (expected 8 < 9, REJECTED)\n";
    assert(rk_nc3 == 8);

    std::cout << "ALL ZERO-TRUST CHECKS AND NEGATIVE CONTROLS PASSED!\n";
    return 0;
}
