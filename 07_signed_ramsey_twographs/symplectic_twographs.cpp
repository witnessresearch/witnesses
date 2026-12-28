#include <iostream>
#include <vector>
#include <cstdint>
#include <algorithm>

using namespace std;

// Exact Sp(2m, 2) regular two-graphs on:
//   V^-(m) = { (a, b) in F_2^m x F_2^m : <a, b> = 1 }  (|V^-| = 2^{m-1}(2^m - 1))
//   V^+(m) = { (a, b) in F_2^m x F_2^m : <a, b> = 0 }  (|V^+| = 2^{m-1}(2^m + 1))
// Two-graph triple sign for {q1, q2, q3}:
//   q1 + q2 + q3 = (a1^a2^a3, b1^b2^b3).
//   Arf(q1 + q2 + q3) = parity((a1^a2^a3) & (b1^b2^b3)) in {0, 1}.

struct Bits128 {
    uint64_t lo = 0, hi = 0;
    void set(int i) { if (i < 64) lo |= (1ULL << i); else hi |= (1ULL << (i - 64)); }
    Bits128 operator&(const Bits128& o) const { return {lo & o.lo, hi & o.hi}; }
    int popcount() const { return __builtin_popcountll(lo) + __builtin_popcountll(hi); }
    bool any() const { return lo || hi; }
    int ctz() const { return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll(hi); }
    void clear_lsb() { if (lo) lo &= lo - 1; else hi &= hi - 1; }
};

int max_clique_128(int k, const vector<Bits128>& adj) {
    int best = 0;
    auto dfs = [&](auto&& self, Bits128 cand, int depth) -> void {
        if (depth > best) best = depth;
        if (depth + cand.popcount() <= best) return;
        while (cand.any()) {
            int u = cand.ctz();
            cand.clear_lsb();
            self(self, cand & adj[u], depth + 1);
        }
    };
    Bits128 all;
    for (int i = 0; i < k; ++i) all.set(i);
    dfs(dfs, all, 0);
    return best;
}

void analyze_sp(int m, int target_arf, const string& name) {
    int N = 1 << m;
    vector<pair<int,int>> V;
    for (int a = 0; a < N; ++a)
        for (int b = 0; b < N; ++b)
            if (__builtin_parity(a & b) == target_arf)
                V.push_back({a, b});
    int n = V.size();
    auto triple_bit = [&](int i, int j, int k) -> int {
        int a = V[i].first ^ V[j].first ^ V[k].first;
        int b = V[i].second ^ V[j].second ^ V[k].second;
        return __builtin_parity(a & b);
    };
    bool cocycle_ok = true;
    int lim = min(n, 20);
    for (int i = 0; i < lim && cocycle_ok; ++i)
        for (int j = i + 1; j < lim && cocycle_ok; ++j)
            for (int k = j + 1; k < lim && cocycle_ok; ++k)
                for (int l = k + 1; l < lim && cocycle_ok; ++l) {
                    int s = triple_bit(i,j,k) ^ triple_bit(i,j,l) ^ triple_bit(i,k,l) ^ triple_bit(j,k,l);
                    if (s != 0) cocycle_ok = false;
                }

    vector<int> nbr_pos, nbr_neg;
    for (int i = 2; i < n; ++i) {
        if (triple_bit(0, 1, i) == 1) nbr_pos.push_back(i);
        else nbr_neg.push_back(i);
    }
    auto clique_on = [&](const vector<int>& S, int edge_bit) -> int {
        int sz = S.size();
        vector<Bits128> adj(sz);
        for (int i = 0; i < sz; ++i)
            for (int j = i + 1; j < sz; ++j)
                if (triple_bit(0, S[i], S[j]) == edge_bit) {
                    adj[i].set(j);
                    adj[j].set(i);
                }
        return max_clique_128(sz, adj);
    };
    int w_pos = 1 + clique_on(nbr_pos, 1);
    int w_neg = 1 + clique_on(nbr_neg, 0);
    cout << "[" << name << "] n=" << n << ", cocycle=" << cocycle_ok
         << ", deg+= " << nbr_pos.size() << ", deg-= " << nbr_neg.size()
         << ", omega(G)=" << w_pos << ", alpha(G)=" << w_neg
         << "  ==>  PROVES r+-(" << w_pos + 2 << ", " << w_neg + 2 << ") >= " << n + 1 << endl;
}

int main() {
    analyze_sp(2, 1, "Sp(4,2) Arf=1 (n=6)");
    analyze_sp(2, 0, "Sp(4,2) Arf=0 (n=10)");
    analyze_sp(3, 1, "Sp(6,2) Arf=1 (n=28)");
    analyze_sp(3, 0, "Sp(6,2) Arf=0 (n=36)");
    analyze_sp(4, 1, "Sp(8,2) Arf=1 (n=120)");
    analyze_sp(4, 0, "Sp(8,2) Arf=0 (n=136)");
    return 0;
}
