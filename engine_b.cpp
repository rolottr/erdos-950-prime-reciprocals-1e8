#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <thread>
#include <vector>
using namespace std;
using u64 = uint64_t;
using u32 = uint32_t;
using u128 = __uint128_t;

// Engine B for Erdos #950 (completely independent implementation):
// - Independent 61-bit NTT prime P2 = 27 * 2^56 + 1 = 1945555039024054273 (g = 5)
// - Plain __uint128_t modular arithmetic (NO Montgomery REDC)
// - Independent block size B_BITS = 21 (T = 2^22) vs B_BITS = 22 in Engine A
// - Independent Gentleman-Sande / DIF-DIT butterfly order and odd-only prime sieve

static constexpr u64 P2 = 1945555039024054273ULL; // 27 * 2^56 + 1
static constexpr u64 G2 = 5ULL;
static constexpr u64 Q = 1000000000000ULL;

static inline u64 add_m(u64 a, u64 b) { u64 s = a + b; return s >= P2 ? s - P2 : s; }
static inline u64 sub_m(u64 a, u64 b) { return a >= b ? a - b : a + P2 - b; }
static inline u64 mul_m(u64 a, u64 b) { return (u64)(((u128)a * b) % P2); }
static u64 pow_m(u64 a, u64 e) {
    u64 r = 1;
    while (e) {
        if (e & 1) r = mul_m(r, a);
        a = mul_m(a, a);
        e >>= 1;
    }
    return r;
}

static void ntt_b(vector<u64>& a, bool invert) {
    size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        u64 wlen = pow_m(G2, (P2 - 1) / len);
        if (invert) wlen = pow_m(wlen, P2 - 2);
        size_t half = len >> 1;
        vector<u64> roots(half);
        roots[0] = 1;
        for (size_t j = 1; j < half; ++j) roots[j] = mul_m(roots[j - 1], wlen);
        for (size_t i = 0; i < n; i += len) {
            u64* u_ptr = a.data() + i;
            u64* v_ptr = u_ptr + half;
            for (size_t j = 0; j < half; ++j) {
                u64 u = u_ptr[j];
                u64 v = mul_m(v_ptr[j], roots[j]);
                u_ptr[j] = add_m(u, v);
                v_ptr[j] = sub_m(u, v);
            }
        }
    }
    if (invert) {
        u64 inv_n = pow_m(n, P2 - 2);
        for (u64& x : a) x = mul_m(x, inv_n);
    }
}

int main(int argc, char** argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], nullptr, 10) : 2000000U;
    u32 B_BITS = (argc > 2) ? (u32)atoi(argv[2]) : (N <= 4000000U ? 19U : 21U);
    auto t0 = chrono::steady_clock::now();

    vector<uint8_t> is_comp(N + 1, 0);
    is_comp[0] = is_comp[1] = 1;
    for (u32 i = 4; i <= N; i += 2) is_comp[i] = 1;
    for (u32 i = 3; (u64)i * i <= N; i += 2)
        if (!is_comp[i])
            for (u32 j = i * i; j <= N; j += 2 * i) is_comp[j] = 1;

    vector<u32> pi(N + 1, 0);
    for (u32 i = 1; i <= N; ++i) pi[i] = pi[i - 1] + (!is_comp[i] ? 1 : 0);

    size_t B = (size_t)1 << B_BITS;
    size_t T = B << 1;
    size_t n_blks = ((size_t)N + B) / B;

    vector<vector<u64>> A_hat(n_blks), B_hat(n_blks);
    {
        atomic<size_t> next_i{0};
        auto fwd = [&]() {
            while (true) {
                size_t k = next_i.fetch_add(1);
                if (k >= 2 * n_blks) break;
                if (k < n_blks) {
                    vector<u64> buf(T, 0);
                    size_t start = k * B, end = min((size_t)N + 1, start + B);
                    for (size_t i = start; i < end; ++i) if (!is_comp[i]) buf[i - start] = 1;
                    ntt_b(buf, false);
                    A_hat[k] = std::move(buf);
                } else {
                    size_t bi = k - n_blks;
                    vector<u64> buf(T, 0);
                    size_t start = bi * B, end = min((size_t)N + 1, start + B);
                    for (size_t d = max((size_t)1, start); d < end; ++d) buf[d - start] = Q / d;
                    ntt_b(buf, false);
                    B_hat[bi] = std::move(buf);
                }
            }
        };
        thread t1(fwd), t2(fwd);
        t1.join(); t2.join();
    }

    vector<u64> carry(B, 0);
    u64 min_L = UINT64_MAX; u32 min_n = 0; u32 min_k = 0;
    u64 max_L = 0;          u32 max_n = 0; u32 max_k = 0;
    u64 fnv = 14695981039346656037ULL;

    auto compute_Ck = [&](size_t k, vector<u64>& out) {
        out.assign(T, 0);
        for (size_t i = 0; i <= k; ++i) {
            size_t j = k - i;
            const u64* a = A_hat[i].data();
            const u64* b = B_hat[j].data();
            u64* c = out.data();
            for (size_t t = 0; t < T; ++t) c[t] = add_m(c[t], mul_m(a[t], b[t]));
        }
        ntt_b(out, true);
    };

    for (size_t k = 0; k < n_blks; k += 2) {
        vector<u64> C0, C1;
        bool has1 = (k + 1 < n_blks);
        if (has1) {
            thread th0(compute_Ck, k, ref(C0));
            thread th1(compute_Ck, k + 1, ref(C1));
            th0.join(); th1.join();
        } else {
            compute_Ck(k, C0);
        }
        auto consume = [&](size_t blk_k, const vector<u64>& C) {
            size_t base_n = blk_k * B;
            size_t lim = min((size_t)N + 1, base_n + B);
            for (size_t n = max((size_t)3, base_n); n < lim; ++n) {
                size_t off = n - base_n;
                u64 Ln = C[off] + carry[off];
                u32 kn = pi[n - 1];
                fnv ^= Ln ^ ((u64)n << 40);
                fnv *= 1099511628211ULL;
                if (Ln < min_L) { min_L = Ln; min_n = (u32)n; min_k = kn; }
                if (Ln > max_L) { max_L = Ln; max_n = (u32)n; max_k = kn; }
            }
            for (size_t off = 0; off < B; ++off) carry[off] = C[B + off];
        };
        consume(k, C0);
        if (has1) consume(k + 1, C1);
    }

    auto t1 = chrono::steady_clock::now();
    cout << "ENGINE=B N=" << N << " P=" << P2 << " B_BITS=" << B_BITS
         << " pi=" << pi[N]
         << " min=" << min_n << ":" << min_L << "+" << min_k
         << " max=" << max_n << ":" << max_L << "+" << max_k
         << " HASH=" << hex << fnv << dec
         << " total_s=" << fixed << setprecision(3)
         << chrono::duration<double>(t1 - t0).count() << "\n";
    return 0;
}
