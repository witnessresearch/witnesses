#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <omp.h>
#include <set>
#include <string>
#include <vector>

using namespace std;

// Exact arbitrary-precision unsigned integer (base 2^32), zero floating-point arithmetic
struct BigUInt {
    vector<uint32_t> d;
    BigUInt(uint64_t v = 1) {
        if (v == 0) return;
        d.push_back((uint32_t)(v & 0xFFFFFFFFULL));
        if (v >> 32) d.push_back((uint32_t)(v >> 32));
    }
    void mul(uint64_t m) {
        if (d.empty() || m == 1) return;
        if (m == 0) { d.clear(); return; }
        uint64_t carry = 0;
        for (size_t i = 0; i < d.size(); ++i) {
            __uint128_t cur = (__uint128_t)d[i] * m + carry;
            d[i] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = (uint64_t)(cur >> 32);
        }
        while (carry) {
            d.push_back((uint32_t)(carry & 0xFFFFFFFFULL));
            carry >>= 32;
        }
    }
    bool operator<(const BigUInt& o) const {
        if (d.size() != o.d.size()) return d.size() < o.d.size();
        for (int i = (int)d.size() - 1; i >= 0; --i) {
            if (d[i] != o.d[i]) return d[i] < o.d[i];
        }
        return false;
    }
};

static vector<uint32_t> small_primes;

static void init_primes(uint32_t limit) {
    vector<uint8_t> is_comp(limit + 1, 0);
    for (uint32_t i = 2; i * i <= limit; ++i) {
        if (!is_comp[i]) {
            for (uint32_t j = i * i; j <= limit; j += i) is_comp[j] = 1;
        }
    }
    for (uint32_t i = 2; i <= limit; ++i) {
        if (!is_comp[i]) small_primes.push_back(i);
    }
}

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
static bool is_prime_u64(uint64_t n) {
    if (n < 2) return false;
    for (uint64_t p : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    uint64_t d = n - 1;
    int s = __builtin_ctzll(d);
    d >>= s;
    for (uint64_t a : {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL}) {
        if (a % n == 0) continue;
        uint64_t x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a;
}
static uint64_t pollard_rho(uint64_t n) {
    if ((n & 1) == 0) return 2;
    for (uint64_t c = 1; ; ++c) {
        uint64_t x = 2, y = 2, d = 1;
        auto f = [&](uint64_t v) { return (mulmod(v, v, n) + c) % n; };
        while (d == 1) {
            x = f(x);
            y = f(f(y));
            d = gcd_u64(x > y ? x - y : y - x, n);
        }
        if (d != n) return d;
    }
}
static void factor_rec(uint64_t n, vector<uint64_t>& out) {
    if (n <= 1) return;
    if (is_prime_u64(n)) { out.push_back(n); return; }
    uint64_t d = pollard_rho(n);
    factor_rec(d, out);
    factor_rec(n / d, out);
}
static vector<pair<uint64_t, int>> factorize(uint64_t n) {
    vector<pair<uint64_t, int>> res;
    int c2 = __builtin_ctzll(n);
    if (c2 > 0) { res.push_back({2, c2}); n >>= c2; }
    for (uint32_t p : small_primes) {
        if (p == 2) continue;
        if ((uint64_t)p * p > n) break;
        if (n % p == 0) {
            int cnt = 0;
            while (n % p == 0) { n /= p; ++cnt; }
            res.push_back({p, cnt});
        }
    }
    if (n > 1) {
        if (is_prime_u64(n)) res.push_back({n, 1});
        else {
            vector<uint64_t> pf;
            factor_rec(n, pf);
            sort(pf.begin(), pf.end());
            for (uint64_t p : pf) {
                if (!res.empty() && res.back().first == p) res.back().second++;
                else res.push_back({p, 1});
            }
        }
    }
    return res;
}

struct WorkerState {
    uint64_t B_LIMIT;
    uint64_t nodes = 0;
    uint64_t exact_cmp_calls = 0;
    vector<vector<pair<uint64_t, int>>> solutions;

    bool is_N_less_than_D_exact(const map<uint64_t, int>& fac) {
        int64_t n_lo = 0, n_hi = 0, d_lo = 0, d_hi = 0;
        for (auto& [p, e] : fac) {
            int fl = 63 - __builtin_clzll(p);
            int cl = fl + ((p & (p - 1)) != 0 ? 1 : 0);
            if (e > 0) { n_lo += (int64_t)fl * e; n_hi += (int64_t)cl * e; }
            else if (e < 0) { d_lo += (int64_t)fl * (-e); d_hi += (int64_t)cl * (-e); }
        }
        if (n_hi < d_lo) return true;
        if (n_lo > d_hi) return false;
        exact_cmp_calls++;
        BigUInt N(1), D(1);
        for (auto& [p, e] : fac) {
            if (e > 0) { for (int i = 0; i < e; ++i) N.mul(p); }
            else if (e < 0) { for (int i = 0; i < -e; ++i) D.mul(p); }
        }
        return N < D;
    }

    void dfs(map<uint64_t, int>& fac, set<uint64_t>& used_primes, vector<pair<uint64_t, int>>& chosen) {
        nodes++;
        if (fac.empty()) { solutions.push_back(chosen); return; }

        auto it2 = fac.find(2);
        if (it2 == fac.end() || it2->second <= 0) return;
        int R = it2->second;

        struct BranchCand {
            uint64_t p;
            vector<pair<int, uint64_t>> valid_exps;
            int min_v2;
        };
        vector<BranchCand> cands;
        int sum_min_v2 = 0;

        for (auto& [p, e] : fac) {
            if (e >= 0) continue;
            int d_req = -e;
            if (used_primes.count(p)) return;
            __uint128_t pw = 1;
            for (int i = 0; i < d_req; ++i) { pw *= p; if (pw > B_LIMIT) return; }

            BranchCand bc;
            bc.p = p;
            bc.min_v2 = 1000;
            int cur_e = d_req;
            while (pw <= B_LIMIT) {
                uint64_t q = (uint64_t)pw;
                int v2 = __builtin_ctzll(q + 1);
                if (v2 <= R) {
                    bc.valid_exps.push_back({cur_e, q});
                    if (v2 < bc.min_v2) bc.min_v2 = v2;
                }
                if (pw > B_LIMIT / p) break;
                pw *= p;
                cur_e++;
            }
            if (bc.valid_exps.empty()) return;
            sum_min_v2 += bc.min_v2;
            if (sum_min_v2 > R) return;
            cands.push_back(std::move(bc));
        }

        if (cands.empty()) return;
        if (is_N_less_than_D_exact(fac)) return;

        int best_idx = 0;
        for (int i = 1; i < (int)cands.size(); ++i) {
            if (cands[i].valid_exps.size() < cands[best_idx].valid_exps.size() ||
                (cands[i].valid_exps.size() == cands[best_idx].valid_exps.size() && cands[i].p > cands[best_idx].p))
                best_idx = i;
        }
        const auto& cc = cands[best_idx];
        uint64_t p = cc.p;
        int other_min_v2 = sum_min_v2 - cc.min_v2;

        used_primes.insert(p);
        for (auto [e, q] : cc.valid_exps) {
            int v2 = __builtin_ctzll(q + 1);
            if (v2 + other_min_v2 > R) continue;
            auto pf_q1 = factorize(q + 1);
            fac[p] += e; if (fac[p] == 0) fac.erase(p);
            for (auto& [r, m] : pf_q1) { fac[r] -= m; if (fac[r] == 0) fac.erase(r); }
            chosen.push_back({p, e});
            dfs(fac, used_primes, chosen);
            chosen.pop_back();
            for (auto& [r, m] : pf_q1) { fac[r] += m; if (fac[r] == 0) fac.erase(r); }
            fac[p] -= e; if (fac[p] == 0) fac.erase(p);
        }
        used_primes.erase(p);
    }
};

int main(int argc, char** argv) {
    uint64_t B_LIMIT = (argc >= 2) ? strtoull(argv[1], nullptr, 10) : 200000000ULL;
    string out_json = (argc >= 3) ? argv[2] : "witness_1052_B2e8.json";
    auto t0 = chrono::steady_clock::now();

    uint32_t sieve_lim = (uint32_t)sqrt((double)B_LIMIT) + 100;
    if (sieve_lim < 100000) sieve_lim = 100000;
    init_primes(sieve_lim);

    int max_a = 0;
    while ((1ULL << (max_a + 1)) <= B_LIMIT) max_a++;

    vector<uint64_t> per_a_nodes(max_a + 1, 0);
    vector<uint64_t> per_a_cmps(max_a + 1, 0);
    vector<vector<vector<pair<uint64_t, int>>>> per_a_sols(max_a + 1);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int a = max_a; a >= 1; --a) {
        WorkerState ws;
        ws.B_LIMIT = B_LIMIT;
        uint64_t q2 = 1ULL << a;
        map<uint64_t, int> fac;
        fac[2] = a + 1;
        auto pf = factorize(q2 + 1);
        for (auto& [r, m] : pf) { fac[r] -= m; if (fac[r] == 0) fac.erase(r); }
        set<uint64_t> used_primes = {2};
        vector<pair<uint64_t, int>> chosen = {{2, a}};
        ws.dfs(fac, used_primes, chosen);
        per_a_nodes[a] = ws.nodes;
        per_a_cmps[a] = ws.exact_cmp_calls;
        per_a_sols[a] = std::move(ws.solutions);
    }

    uint64_t total_nodes = 0, total_cmps = 0;
    vector<vector<pair<uint64_t, int>>> solutions;
    for (int a = 1; a <= max_a; ++a) {
        total_nodes += per_a_nodes[a];
        total_cmps += per_a_cmps[a];
        for (auto& s : per_a_sols[a]) solutions.push_back(s);
    }

    auto t1 = chrono::steady_clock::now();
    double total_s = chrono::duration<double>(t1 - t0).count();
    cout << "DONE B=" << B_LIMIT << " (max_a=" << max_a << ", OpenMP threads=" << omp_get_max_threads()
         << ") in " << total_s << "s | total_nodes=" << total_nodes
         << " | exact_cmp_calls=" << total_cmps << " | solutions=" << solutions.size() << "\n";

    ofstream f(out_json);
    f << "{\n";
    f << "  \"problem\": \"Erdos #1052 (Unitary Perfect Numbers)\",\n";
    f << "  \"component_box_B\": " << B_LIMIT << ",\n";
    f << "  \"max_a\": " << max_a << ",\n";
    f << "  \"total_nodes\": " << total_nodes << ",\n";
    f << "  \"exact_bigint_cmp_calls\": " << total_cmps << ",\n";
    f << "  \"runtime_seconds\": " << total_s << ",\n";
    f << "  \"per_a_nodes\": [";
    for (int a = 1; a <= max_a; ++a) {
        if (a > 1) f << ", ";
        f << "{\"a\": " << a << ", \"nodes\": " << per_a_nodes[a] << "}";
    }
    f << "],\n";
    f << "  \"solutions\": [\n";
    for (size_t i = 0; i < solutions.size(); ++i) {
        auto s = solutions[i];
        sort(s.begin(), s.end());
        f << "    [";
        for (size_t j = 0; j < s.size(); ++j) {
            if (j) f << ", ";
            f << "[" << s[j].first << ", " << s[j].second << "]";
        }
        f << "]" << (i + 1 < solutions.size() ? "," : "") << "\n";
    }
    f << "  ]\n";
    f << "}\n";
    return 0;
}
