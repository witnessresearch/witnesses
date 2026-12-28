#include <bits/stdc++.h>
using namespace std;

// Exact clique & independence number via Bron-Kerbosch with pivoting (bitset)
template<int MAXN>
struct MaxClique {
    int n;
    bitset<MAXN> adj[MAXN];
    int best;
    void init(int _n) { n = _n; for (int i = 0; i < n; i++) adj[i].reset(); }
    void add_edge(int u, int v) { adj[u].set(v); adj[v].set(u); }
    void bk(bitset<MAXN> P, bitset<MAXN> X, int depth) {
        if (P.none() && X.none()) { if (depth > best) best = depth; return; }
        if (depth + (int)P.count() <= best) return;
        bitset<MAXN> PX = P | X;
        int u = PX._Find_first(), max_d = -1;
        for (int v = PX._Find_first(); v < n; v = PX._Find_next(v)) {
            int d = (P & adj[v]).count();
            if (d > max_d) { max_d = d; u = v; }
        }
        bitset<MAXN> cand = P & (~adj[u]);
        for (int v = cand._Find_first(); v < n; v = cand._Find_next(v)) {
            bk(P & adj[v], X & adj[v], depth + 1);
            P.reset(v); X.set(v);
        }
    }
    int solve(int lb = 0) {
        best = lb;
        bitset<MAXN> P, X;
        for (int i = 0; i < n; i++) P.set(i);
        bk(P, X, 0);
        return best;
    }
};

struct Fq2 { int a, b; };
int Q, NR;
Fq2 add_fq2(Fq2 x, Fq2 y) { return {(x.a + y.a) % Q, (x.b + y.b) % Q}; }
Fq2 mul_fq2(Fq2 x, Fq2 y) {
    return {((x.a * y.a + x.b * y.b % Q * NR) % Q + Q) % Q,
            ((x.a * y.b + x.b * y.a) % Q + Q) % Q};
}
Fq2 conj_q(Fq2 x) { return {x.a, (Q - x.b) % Q}; }
Fq2 pow_fq2(Fq2 x, int e) {
    Fq2 r = {1, 0};
    while (e > 0) { if (e & 1) r = mul_fq2(r, x); x = mul_fq2(x, x); e >>= 1; }
    return r;
}
bool is_sq_fq2(Fq2 x) {
    Fq2 p = pow_fq2(x, (Q * Q - 1) / 2);
    return (p.a == 1 && p.b == 0);
}

void test_unitary(int q, int nr) {
    Q = q; NR = nr;
    auto norm_q = [&](Fq2 x) { return (x.a * x.a - (x.b * x.b % Q) * NR % Q + Q * Q) % Q; };
    vector<Fq2> elems;
    for (int a = 0; a < Q; a++) for (int b = 0; b < Q; b++) elems.push_back({a, b});
    vector<array<Fq2, 3>> pts;
    for (auto x1 : elems) for (auto x2 : elems)
        if ((1 + norm_q(x1) + norm_q(x2)) % Q == 0) pts.push_back({Fq2{1,0}, x1, x2});
    for (auto x2 : elems)
        if ((1 + norm_q(x2)) % Q == 0) pts.push_back({Fq2{0,0}, Fq2{1,0}, x2});

    int n = pts.size();
    auto herm = [&](int u, int v) {
        Fq2 s = {0, 0};
        for (int k = 0; k < 3; k++) s = add_fq2(s, mul_fq2(pts[u][k], conj_q(pts[v][k])));
        return s;
    };
    auto triple_chi = [&](int a, int b, int c) {
        Fq2 p = mul_fq2(mul_fq2(herm(a, b), herm(b, c)), herm(c, a));
        return is_sq_fq2(p) ? 1 : -1;
    };
    int m = n - 1;
    vector<vector<int>> adj(m, vector<int>(m, 0));
    for (int u = 1; u < n; u++)
        for (int v = u + 1; v < n; v++)
            if (triple_chi(0, u, v) == -1) adj[u-1][v-1] = adj[v-1][u-1] = 1;

    bool cocycle = true;
    for (int u = 1; u < n && cocycle; u++)
        for (int v = u + 1; v < n && cocycle; v++)
            for (int w = v + 1; w < n && cocycle; w++) {
                int sw = ((adj[u-1][v-1] + adj[v-1][w-1] + adj[w-1][u-1]) % 2 == 0) ? 1 : -1;
                if (sw != triple_chi(u, v, w)) cocycle = false;
            }

    int deg0 = accumulate(adj[0].begin(), adj[0].end(), 0);
    MaxClique<128> mc, mi;
    mc.init(m); mi.init(m);
    for (int i = 0; i < m; i++)
        for (int j = i + 1; j < m; j++) {
            if (adj[i][j]) mc.add_edge(i, j);
            else mi.add_edge(i, j);
        }
    int w = mc.solve();
    int al = mi.solve();
    cout << "Unitary PGU_3(" << q << ") n=" << n << " (desc m=" << m << ", k=" << deg0
         << ", cocycle=" << cocycle << "): omega=" << w << ", alpha=" << al
         << " => r_pm(" << (w+2) << ", " << (al+2) << ") >= " << (n+1) << endl;
}

void test_mclaughlin_co3() {
    uint32_t gen[12];
    int qr11[11] = {1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 0};
    gen[0] = (1u << 0);
    for (int j = 1; j < 12; j++) gen[0] |= (1u << (12 + j));
    for (int i = 1; i < 12; i++) {
        gen[i] = (1u << i) | (1u << 12);
        for (int j = 1; j < 12; j++) {
            int diff = ((j - i) % 11 + 11) % 11;
            if (qr11[diff]) gen[i] |= (1u << (12 + j));
        }
    }
    vector<uint32_t> octads;
    int min_w = 24;
    for (int mask = 1; mask < 4096; mask++) {
        uint32_t cw = 0;
        for (int b = 0; b < 12; b++) if (mask & (1 << b)) cw ^= gen[b];
        int w = __builtin_popcount(cw);
        if (w < min_w) min_w = w;
        if (w == 8) octads.push_back(cw);
    }
    assert(min_w == 8 && octads.size() == 759);

    vector<int> pts;
    vector<uint32_t> B, C;
    for (int p = 2; p < 24; p++) pts.push_back(p);
    for (uint32_t o : octads) {
        bool has0 = (o & 1u) != 0, has1 = (o & 2u) != 0;
        if (has0 && has1) B.push_back(o & ~3u);
        else if (has0 && !has1) C.push_back(o & ~1u);
    }
    assert(pts.size() == 22 && B.size() == 77 && C.size() == 176);

    vector<bitset<275>> G(275);
    for (int i = 0; i < 22; i++) {
        uint32_t bit = 1u << pts[i];
        for (int j = 0; j < 77; j++)
            if ((B[j] & bit) == 0) { G[i].set(22 + j); G[22 + j].set(i); }
        for (int j = 0; j < 176; j++)
            if ((C[j] & bit) != 0) { G[i].set(99 + j); G[99 + j].set(i); }
    }
    for (int i = 0; i < 77; i++)
        for (int j = i + 1; j < 77; j++)
            if (__builtin_popcount(B[i] & B[j]) == 0) { G[22 + i].set(22 + j); G[22 + j].set(22 + i); }
    for (int i = 0; i < 77; i++)
        for (int j = 0; j < 176; j++)
            if (__builtin_popcount(B[i] & C[j]) == 3) { G[22 + i].set(99 + j); G[99 + j].set(22 + i); }
    for (int i = 0; i < 176; i++)
        for (int j = i + 1; j < 176; j++)
            if (__builtin_popcount(C[i] & C[j]) == 1) { G[99 + i].set(99 + j); G[99 + j].set(99 + i); }

    for (int i = 0; i < 275; i++) {
        assert((int)G[i].count() == 112);
        for (int j = i + 1; j < 275; j++) {
            int cn = (G[i] & G[j]).count();
            assert(G[i].test(j) ? cn == 30 : cn == 56);
        }
    }
    int max_w = 0;
    for (int v = 0; v < 275; v++) {
        vector<int> Nv;
        for (int u = 0; u < 275; u++) if (G[v].test(u)) Nv.push_back(u);
        MaxClique<128> mc;
        mc.init(Nv.size());
        for (size_t i = 0; i < Nv.size(); i++)
            for (size_t j = i + 1; j < Nv.size(); j++)
                if (G[Nv[i]].test(Nv[j])) mc.add_edge(i, j);
        max_w = max(max_w, 1 + mc.solve());
    }
    vector<int> M0;
    for (int i = 1; i < 275; i++) if (!G[0].test(i)) M0.push_back(i);
    MaxClique<275> mi_M0;
    mi_M0.init(M0.size());
    for (size_t i = 0; i < M0.size(); i++)
        for (size_t j = i + 1; j < M0.size(); j++)
            if (!G[M0[i]].test(M0[j])) mi_M0.add_edge(i, j);
    int alpha_McL = 1 + mi_M0.solve(21);
    assert(max_w == 5 && alpha_McL == 22);
    cout << "EXACTLY VERIFIED Conway Co_3 276-vertex Regular Two-Graph (McLaughlin srg(275,112,30,56)): "
         << "omega=" << max_w << ", alpha=" << alpha_McL << " => r_pm(7, 24) >= 277" << endl;
}

int main() {
    test_unitary(3, 2);
    test_unitary(5, 2);
    test_mclaughlin_co3();
    return 0;
}
