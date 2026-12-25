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

// Engine A for Erdos #950:
// Exact integer overlap-add NTT convolution computing L(n) = sum_{p < n} floor(Q / (n - p))
// for ALL 3 <= n <= N (Q = 10^12), certifying exact intervals [L(n)/Q, (L(n)+pi(n-1))/Q) for f(n).
// Uses NTT prime P1 = 29 * 2^57 + 1 = 4179340454199820289 (g = 3), 64-bit Montgomery REDC,
// block size B = 2^22 (transform length T = 2^23) so N = 10^8 uses ~3.3 GB RAM and ~35s on 2 cores!

static constexpr u64 P = 4179340454199820289ULL; // 29 * 2^57 + 1
static constexpr u64 G = 3ULL;
static constexpr u64 Q = 1000000000000ULL;       // 10^12

struct Mont {
    u64 ninv, r1, r2;
    Mont() {
        u64 x = P;
        for (int i = 0; i < 5; ++i) x *= 2ULL - P * x;
        ninv = -x;
        r1 = (-P) % P;
        r2 = (u64)(((u128)r1 * r1) % P);
    }
    inline u64 mul(u64 a, u64 b) const {
        u128 t = (u128)a * b;
        u64 m = (u64)t * ninv;
        u128 u = t + (u128)m * P;
        u64 res = (u64)(u >> 64);
        if (u < t || res >= P) res -= P;
        return res;
    }
    inline u64 to(u64 a) const { return mul(a, r2); }
    inline u64 from(u64 a) const { return mul(a, 1); }
    inline u64 add(u64 a, u64 b) const { u64 s = a + b; return s >= P ? s - P : s; }
    inline u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + P - b; }
    u64 pow_m(u64 a, u64 e) const {
        u64 res = r1;
        while (e) {
            if (e & 1) res = mul(res, a);
            a = mul(a, a);
            e >>= 1;
        }
        return res;
    }
};

static const Mont M;

static void ntt(vector<u64>& a, bool invert) {
    size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    u64 g_m = M.to(G);
    for (size_t len = 2; len <= n; len <<= 1) {
        u64 wlen = M.pow_m(g_m, (P - 1) / len);
        if (invert) wlen = M.pow_m(wlen, P - 2);
        size_t half = len >> 1;
        // Precompute roots for this stage
        vector<u64> roots(half);
        roots[0] = M.r1;
        for (size_t j = 1; j < half; ++j) roots[j] = M.mul(roots[j - 1], wlen);
        for (size_t i = 0; i < n; i += len) {
            u64* u_ptr = a.data() + i;
            u64* v_ptr = u_ptr + half;
            for (size_t j = 0; j < half; ++j) {
                u64 u = u_ptr[j];
                u64 v = M.mul(v_ptr[j], roots[j]);
                u_ptr[j] = M.add(u, v);
                v_ptr[j] = M.sub(u, v);
            }
        }
    }
    if (invert) {
        u64 inv_n = M.pow_m(M.to(n), P - 2);
        for (u64& x : a) x = M.mul(x, inv_n);
    }
}

int main(int argc, char** argv) {
    u32 N = (argc > 1) ? (u32)strtoul(argv[1], nullptr, 10) : 2000000U;
    u32 B_BITS = (argc > 2) ? (u32)atoi(argv[2]) : (N <= 4000000U ? 20U : 22U);
    auto t0 = chrono::steady_clock::now();

    // 1. Sieve primes up to N
    vector<uint8_t> is_comp(N + 1, 0);
    is_comp[0] = is_comp[1] = 1;
    for (u32 i = 2; (u64)i * i <= N; ++i)
        if (!is_comp[i])
            for (u32 j = i * i; j <= N; j += i) is_comp[j] = 1;

    vector<u32> pi(N + 1, 0);
    for (u32 i = 1; i <= N; ++i) pi[i] = pi[i - 1] + (!is_comp[i] ? 1 : 0);

    // 2. Overlap-add exact NTT convolution:
    // A[i] = 1 if i is prime else 0 (0 <= i <= N)
    // B[d] = floor(Q / d) for 1 <= d <= N, B[0] = 0
    // L[n] = sum_{p < n} floor(Q / (n - p)) = (A * B)[n]
    size_t B = (size_t)1 << B_BITS;
    size_t T = B << 1;
    size_t n_blks = ((size_t)N + B) / B;

    vector<vector<u64>> A_hat(n_blks), B_hat(n_blks);
    // Compute forward NTTs in 2 threads!
    {
        atomic<size_t> next_i{0};
        auto fwd_worker = [&]() {
            while (true) {
                size_t k = next_i.fetch_add(1);
                if (k >= 2 * n_blks) break;
                if (k < n_blks) {
                    size_t bi = k;
                    vector<u64> buf(T, 0);
                    size_t start = bi * B;
                    size_t end = min((size_t)N + 1, start + B);
                    for (size_t i = start; i < end; ++i)
                        if (!is_comp[i]) buf[i - start] = M.r1; // to(1) == r1
                    ntt(buf, false);
                    A_hat[bi] = std::move(buf);
                } else {
                    size_t bi = k - n_blks;
                    vector<u64> buf(T, 0);
                    size_t start = bi * B;
                    size_t end = min((size_t)N + 1, start + B);
                    for (size_t d = max((size_t)1, start); d < end; ++d)
                        buf[d - start] = M.to(Q / d);
                    ntt(buf, false);
                    B_hat[bi] = std::move(buf);
                }
            }
        };
        thread t1(fwd_worker), t2(fwd_worker);
        t1.join(); t2.join();
    }
    auto t1 = chrono::steady_clock::now();

    // 3. For each output block k = 0..n_blks-1, compute C_k = IFFT(sum_{i+j=k} A_hat[i]*B_hat[j])
    // Note: C_k contributes to indices [k*B, k*B + T), so block m in [0, n_blks) receives
    // lower half of C_m PLUS upper half of C_{m-1}!
    // Compute C_k sequentially in pairs (2 threads computing C_k and C_{k+1}, storing only upper half carry!)
    // Actually store C_hi[k] = upper half of C_k (only B elements = 32 MB), or compute each block in parallel!
    // Even cleaner: compute C_k in 2 threads, storing ONLY the statistics per output block after combining!
    // To keep peak RAM tiny: compute C_0..C_{n_blks-1} sequentially? No, 2 threads compute C_{2t}, C_{2t+1} ->
    // only need 2 active buffers of size T (128 MB) + overlap carry of size B (32 MB)!
    // Wait: we want exact L[n] for ALL n in [3, N] to collect min, max, prefix records, moments, and FNV-64 hash!
    // Compute C_k for k = 0 .. n_blks - 1 in batches of 2 (using 2 threads)!
    vector<u64> carry(B, 0);

    // Track exact decade checkpoints: 10^4, 10^5, 10^6, 2e6, 10^7, 2e7, 5e7, 10^8
    vector<u32> cks = {10000, 100000, 1000000, 2000000, 10000000, 20000000, 50000000, 100000000};
    vector<u32> active_cks;
    for (u32 x : cks) if (x <= N) active_cks.push_back(x);
    if (active_cks.empty() || active_cks.back() != N) active_cks.push_back(N);
    size_t ck_idx = 0;

    u64 min_L = UINT64_MAX; u32 min_n = 0; u32 min_k = 0;
    u64 min2_L = UINT64_MAX; u32 min2_n = 0;
    u64 max_L = 0;          u32 max_n = 0; u32 max_k = 0;
    u64 max2_U = 0;         u32 max2_n = 0; // max of (L + k) among all n != max_n!
    // Also track min for n >= 1000, n >= 10000, n >= 1000000 (to watch liminf -> 1!)
    u64 min_gt1k_L = UINT64_MAX; u32 min_gt1k_n = 0;
    u64 min_gt1m_L = UINT64_MAX; u32 min_gt1m_n = 0;
    // Track second-moment variance V(X) = (1/X) sum_{n<=X} (f(n)-1)^2 and prime mean D(X)
    long double sum_f = 0.0L, sum_f2 = 0.0L, sum_fp = 0.0L, sum_fp2 = 0.0L;
    u64 cnt_all = 0, cnt_p = 0;
    u64 fnv = 14695981039346656037ULL;

    // Record strict max records (and min records)
    vector<tuple<u32, u64, u32>> max_recs;

    auto compute_Ck = [&](size_t k, vector<u64>& out) {
        out.assign(T, 0);
        for (size_t i = 0; i <= k; ++i) {
            size_t j = k - i;
            const u64* a = A_hat[i].data();
            const u64* b = B_hat[j].data();
            u64* c = out.data();
            for (size_t t = 0; t < T; ++t) {
                c[t] = M.add(c[t], M.mul(a[t], b[t]));
            }
        }
        ntt(out, true);
        for (size_t t = 0; t < T; ++t) out[t] = M.from(out[t]);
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

                long double fn_mid = ((long double)Ln + 0.5L * (long double)kn) / (long double)Q;
                long double diff = fn_mid - 1.0L;
                sum_f += fn_mid;
                sum_f2 += diff * diff;
                ++cnt_all;
                if (!is_comp[n]) {
                    sum_fp += diff;
                    sum_fp2 += diff * diff;
                    ++cnt_p;
                }

                if (Ln < min_L) {
                    if (min_n != 0 && min_L < min2_L) { min2_L = min_L; min2_n = min_n; }
                    min_L = Ln; min_n = (u32)n; min_k = kn;
                } else if (Ln < min2_L) {
                    min2_L = Ln; min2_n = (u32)n;
                }
                if (n >= 1000 && Ln < min_gt1k_L) { min_gt1k_L = Ln; min_gt1k_n = (u32)n; }
                if (n >= 1000000 && Ln < min_gt1m_L) { min_gt1m_L = Ln; min_gt1m_n = (u32)n; }
                if (Ln > max_L) {
                    if (max_n != 0 && max_L + max_k > max2_U) { max2_U = max_L + max_k; max2_n = max_n; }
                    max_L = Ln; max_n = (u32)n; max_k = kn;
                    if (n >= 1000000) max_recs.push_back({(u32)n, Ln, kn});
                } else if (Ln + kn > max2_U) {
                    max2_U = Ln + kn; max2_n = (u32)n;
                }

                if (ck_idx < active_cks.size() && n == active_cks[ck_idx]) {
                    long double V = sum_f2 / (long double)cnt_all;
                    long double Dp = cnt_p ? (sum_fp / (long double)cnt_p) : 0.0L;
                    long double Vp = cnt_p ? (sum_fp2 / (long double)cnt_p) : 0.0L;
                    cout << "DEC X=" << n << " pi=" << pi[n]
                         << " min=" << min_n << ":" << min_L << "+" << min_k
                         << " (sep_min=" << ((min_L + min_k < min2_L) ? "UNIQUE" : "TIE") << ",2nd=" << min2_n << ":" << min2_L << ")"
                         << " max=" << max_n << ":" << max_L << "+" << max_k
                         << " (sep_max=" << ((max_L > max2_U) ? "UNIQUE" : "TIE") << ",2nd=" << max2_n << ":" << max2_U << ")"
                         << " min1k=" << min_gt1k_n << ":" << min_gt1k_L
                         << " min1m=" << min_gt1m_n << ":" << min_gt1m_L
                         << " V=" << fixed << setprecision(6) << (double)V
                         << " Dp=" << (double)Dp << " Vp=" << (double)Vp << "\n";
                    ++ck_idx;
                }
            }
            for (size_t off = 0; off < B; ++off) carry[off] = C[B + off];
        };
        consume(k, C0);
        if (has1) consume(k + 1, C1);
    }

    auto t2 = chrono::steady_clock::now();
    cout << "ENGINE=A N=" << N << " P=" << P << " B_BITS=" << B_BITS
         << " HASH=" << hex << fnv << dec
         << " fwd_s=" << fixed << setprecision(3) << chrono::duration<double>(t1 - t0).count()
         << " total_s=" << chrono::duration<double>(t2 - t0).count() << "\n";
    for (auto [rn, rL, rk] : max_recs) {
        cout << "MAXREC " << rn << " " << rL << " " << rk << "\n";
    }
    return 0;
}
