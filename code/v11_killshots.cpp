// -*- coding: utf-8 -*-
// v11_killshots.cpp — Self-contained C++17 evaluator for V11 Kill-Shot Experiments (K1, K2, K3):
//   1. Verbatim Kim, Guyot & Kim (IEEE TIFS 2021, Algo. 3 alpha=2, Corollary 17, c=1.0) Order-2 Renyi Block Estimator
//   2. Verbatim Woo, Yoo, Kim, Cassuto & Kim (IEEE TIFS 2023, Algo. 2 alpha=2 & Algo. 3 alpha=6) Generalized LRS Estimator
//      computed in exact O(L) time via divsufsort + Kasai LCP interval difference arrays (verified by brute-force self-test!)
//   3. Principled Chernoff Phase-Block Threshold PB-tTuple (`PB-Chernoff`) vs `PB-tTuple` (`Q(L)`)
//   4. Non-6-bit-aligned variable-lag FIFO replay generators (`b = 1` 4-bit symbol and `b = 2` 8-bit pair)
//   5. Hardware Spartan-6 FPGA TRNG unpacker / 4-bit k=10 LUT quantizer

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cassert>
#include <divsufsort.h>
#include <openssl/sha.h>

#define main v5_orig_main
#include "v5_suite.cpp"
#undef main

// ============================================================================
// 1. Kim, Guyot & Kim (IEEE TIFS 2021) Order-2 Renyi / Collision Block Estimator
//    Algorithm 3 (alpha = 2), Corollary 17 Eq. (53), Table III (c = 1.0, B = 64, L_blk = 6)
// ============================================================================
static double run_kim_renyi2_bits(const uint8_t* bdata, long blen) {
    const int b = 6;
    const double B = 64.0;
    long num_blocks = blen / b;
    if (num_blocks <= 2) return -1.0;

    auto pack6 = [&](long idx) -> uint8_t {
        uint8_t v = 0;
        const uint8_t* p = bdata + idx * b;
        for (int j = 0; j < 6; ++j) v = (uint8_t)((v << 1) | (p[j] & 1u));
        return v;
    };

    long K = num_blocks - 1; // Q = 1 initialization block per Remark 3 & Section V-A
    long coll_cnt = 0;
    uint8_t prev = pack6(0);
    for (long n = 1; n < num_blocks; ++n) {
        uint8_t cur = pack6(n);
        if (cur == prev) ++coll_cnt;
        prev = cur;
    }

    double X = (double)coll_cnt / (double)K;
    // Sample standard deviation of Bernoulli indicators I_n in {0, 1}, corrective factor c = 1.0 (Table III)
    double var_sample = (K > 1) ? ((double)K / (double)(K - 1)) * X * (1.0 - X) : 0.0;
    double sigma_hat = std::sqrt(std::max(0.0, var_sample));
    // Conservative 99% upper confidence bound on collision probability (since zeta(theta) is strictly increasing!)
    double Xp = std::min(1.0, X + ZALPHA * sigma_hat / std::sqrt((double)K));

    if (Xp <= 1.0 / B) return 1.0;
    double inside = (B - 1.0) * (B * Xp - 1.0);
    double theta2 = (1.0 + std::sqrt(std::max(0.0, inside))) / B;
    if (theta2 <= 1.0 / B) return 1.0;
    if (theta2 >= 1.0) return 0.0;
    return -std::log2(theta2) / 6.0;
}

// ============================================================================
// 2. Exact O(L) Suffix-Array + LCP-Tree Multiplicity Engine for Woo et al. (2023)
//    Computes exact C_max[w] and D_{alpha, w} = sum_i binom(C_{w,i}, alpha) for ALL w!
// ============================================================================
static inline long double binom_ld(long n, int alpha) {
    if (n < alpha) return 0.0L;
    long double r = 1.0L;
    for (int j = 1; j <= alpha; ++j) {
        r = r * (long double)(n - alpha + j) / (long double)j;
    }
    return r;
}

struct WooLrsSummary {
    double h_woo_a2;   // Algorithm 2 (alpha = 2, Improved LRS)
    double h_woo_a6;   // Algorithm 3 (alpha = 6, Generalized LRS recommended in Sec. V)
    int u_len;
    int v_a2;
    int v_a6;
};

static inline int64_t binom_i64_small(int n, int alpha) {
    if (n < alpha) return 0;
    int64_t r = 1;
    for (int j = 1; j <= alpha; ++j) {
        r = r * (int64_t)(n - alpha + j) / (int64_t)j;
    }
    return r;
}

static void compute_exact_woo_stats(const uint8_t* seq, int n,
                                    int& u_out,
                                    std::vector<int>& c_max_out,
                                    std::vector<int64_t>& d2_out,
                                    std::vector<int64_t>& d6_out,
                                    long double& d2_at_um1,
                                    long double& d6_at_um1) {
    c_max_out.assign(n + 2, 1);
    c_max_out[0] = 0;

    std::vector<saidx_t> sa(n);
    divsufsort(seq, sa.data(), n);

    std::vector<int> rank_arr(n);
    for (int i = 0; i < n; ++i) rank_arr[sa[i]] = i;

    std::vector<int> lcp(n + 1, 0);
    int h = 0;
    for (int i = 0; i < n; ++i) {
        int r = rank_arr[i];
        if (r > 0) {
            int j = sa[r - 1];
            while (i + h < n && j + h < n && seq[i + h] == seq[j + h]) ++h;
            lcp[r] = h;
            if (h > 0) --h;
        } else {
            h = 0;
        }
    }
    lcp[n] = 0;
    sa.clear(); sa.shrink_to_fit();
    rank_arr.clear(); rank_arr.shrink_to_fit();

    // Pass 1 over lcp[1..n]: compute exact c_max_out[1..n] so we know exact u BEFORE integer difference sums!
    // Every interval with top.height >= u has C <= c_max_out[u] <= 34, so int64_t binom(C, 6) <= 1,344,904
    // has ZERO overflow and ZERO floating-point cancellation dust!
    struct Frame { int lb; int height; };
    std::vector<Frame> stk;
    stk.reserve(256);
    stk.push_back({0, 0});

    for (int i = 1; i <= n; ++i) {
        int cur_lcp = lcp[i];
        int last_lb = i - 1;
        while (stk.back().height > cur_lcp) {
            Frame top = stk.back();
            stk.pop_back();
            last_lb = top.lb;
            int parent_h = std::max(stk.back().height, cur_lcp);
            int C = i - top.lb;
            if (top.height > parent_h && C >= 2) {
                if (C > c_max_out[top.height]) c_max_out[top.height] = C;
            }
        }
        if (stk.back().height < cur_lcp) {
            stk.push_back({last_lb, cur_lcp});
        }
    }

    for (int w = n - 1; w >= 1; --w) {
        if (c_max_out[w + 1] > c_max_out[w]) c_max_out[w] = c_max_out[w + 1];
    }

    int u = 1;
    while (u <= n && c_max_out[u] >= 35) ++u;
    u_out = u;

    d2_out.assign(n + 3, 0);
    d6_out.assign(n + 3, 0);
    d2_at_um1 = 0.0L;
    d6_at_um1 = 0.0L;

    // Pass 2 over lcp[1..n]: accumulate exact 64-bit integer differences strictly on w in [u, n] (where C <= 34)!
    stk.clear();
    stk.push_back({0, 0});
    for (int i = 1; i <= n; ++i) {
        int cur_lcp = lcp[i];
        int last_lb = i - 1;
        while (stk.back().height > cur_lcp) {
            Frame top = stk.back();
            stk.pop_back();
            last_lb = top.lb;
            int parent_h = std::max(stk.back().height, cur_lcp);
            int C = i - top.lb;
            if (top.height > parent_h && C >= 2) {
                if (u > 1 && parent_h + 1 <= u - 1 && u - 1 <= top.height) {
                    d2_at_um1 += binom_ld(C, 2);
                    if (C >= 6) d6_at_um1 += binom_ld(C, 6);
                }
                if (top.height >= u) {
                    assert(C <= 34);
                    int w_lo = std::max(u, parent_h + 1);
                    int64_t b2 = binom_i64_small(C, 2);
                    d2_out[w_lo] += b2;
                    d2_out[top.height + 1] -= b2;
                    if (C >= 6) {
                        int64_t b6 = binom_i64_small(C, 6);
                        d6_out[w_lo] += b6;
                        d6_out[top.height + 1] -= b6;
                    }
                }
            }
        }
        if (stk.back().height < cur_lcp) {
            stk.push_back({last_lb, cur_lcp});
        }
    }
    lcp.clear(); lcp.shrink_to_fit();

    int64_t run2 = 0, run6 = 0;
    for (int w = u; w <= n; ++w) {
        run2 += d2_out[w];
        run6 += d6_out[w];
        assert(run2 >= 0 && run6 >= 0);
        d2_out[w] = run2;
        d6_out[w] = run6;
    }
}

static double solve_woo_alg3_from_d(int u,
                                    const std::vector<int>& c_max,
                                    const std::vector<int64_t>& d_alpha,
                                    long double d_at_um1,
                                    int L, int k_alph, int alpha,
                                    int& u_out, int& v_out) {
    int v = 0;
    for (int w = L; w >= 1; --w) {
        if (c_max[w] >= alpha) { v = w; break; }
    }
    u_out = u;
    v_out = v;

    long double m_tilde_max = 0.0L;
    if (v >= u && u <= L) {
        for (int w = u; w <= v; ++w) {
            long ell = L - w + 1;
            if (ell < alpha) break;
            long double denom = binom_ld(ell, alpha);
            if (denom <= 0.0L) continue;
            long double m_hat = (long double)d_alpha[w] / denom;
            if (m_hat > 0.0L) {
                long double m_tw = std::pow(m_hat, 1.0L / (long double)w);
                if (m_tw > m_tilde_max) m_tilde_max = m_tw;
            }
        }
    } else if (u > 1 && d_at_um1 > 0.0L) {
        // Degenerate lock case where C_{u-1} >= 35 drops directly to C_u < alpha: evaluate at w = u - 1!
        int w = u - 1;
        long ell = L - w + 1;
        if (ell >= alpha) {
            long double m_hat = d_at_um1 / binom_ld(ell, alpha);
            if (m_hat > 0.0L) m_tilde_max = std::pow(m_hat, 1.0L / (long double)w);
        }
    }

    double k_d = (double)k_alph;
    long double unif_floor = std::pow((long double)k_d, -(long double)(alpha - 1));
    double theta_hat = 1.0 / k_d;
    if (m_tilde_max > unif_floor) {
        if (alpha == 2) {
            double inside = (k_d - 1.0) * (k_d * (double)m_tilde_max - 1.0);
            theta_hat = (1.0 + std::sqrt(std::max(0.0, inside))) / k_d;
        } else {
            long double lo = 1.0L / (long double)k_d, hi = 1.0L;
            long double km1_pow = std::pow((long double)(k_d - 1.0), (long double)(alpha - 1));
            for (int it = 0; it < 70; ++it) {
                long double mid = 0.5L * (lo + hi);
                long double val = std::pow(mid, (long double)alpha)
                                + std::pow(1.0L - mid, (long double)alpha) / km1_pow;
                if (val < m_tilde_max) lo = mid;
                else hi = mid;
            }
            theta_hat = (double)(0.5L * (lo + hi));
        }
    }
    theta_hat = std::clamp(theta_hat, 1.0 / k_d, 1.0);
    double theta_tilde = std::min(1.0, theta_hat + ZALPHA * std::sqrt(theta_hat * (1.0 - theta_hat) / (double)(L - 1)));
    return (theta_tilde >= 1.0) ? 0.0 : (-std::log2(theta_tilde));
}

static WooLrsSummary run_woo_both(const uint8_t* seq, int L, int k_alph) {
    int u = 1;
    std::vector<int> c_max;
    std::vector<int64_t> d2, d6;
    long double d2_um1 = 0.0L, d6_um1 = 0.0L;
    compute_exact_woo_stats(seq, L, u, c_max, d2, d6, d2_um1, d6_um1);
    WooLrsSummary res{};
    int u2 = 0, v2 = 0, u6 = 0, v6 = 0;
    res.h_woo_a2 = solve_woo_alg3_from_d(u, c_max, d2, d2_um1, L, k_alph, 2, u2, v2);
    res.h_woo_a6 = solve_woo_alg3_from_d(u, c_max, d6, d6_um1, L, k_alph, 6, u6, v6);
    res.u_len = u2;
    res.v_a2 = v2;
    res.v_a6 = v6;
    return res;
}

// Brute-force self-test of compute_exact_woo_stats at BOTH N = 600 AND N = 500,000 (verifying zero cancellation error!)
static void selftest_lcp_engine() {
    for (int N : {600, 500000}) {
        std::vector<uint8_t> s(N);
        Sha256Ctr64 rng(12345ULL + (uint64_t)N);
        for (int i = 0; i < N; ++i) s[i] = (uint8_t)(rng.next_double() < ((i % 5 < 2) ? 0.60 : 0.40) ? 1 : 0);

        int u = 1;
        std::vector<int> c_max;
        std::vector<int64_t> d2, d6;
        long double d2_um1 = 0.0L, d6_um1 = 0.0L;
        compute_exact_woo_stats(s.data(), N, u, c_max, d2, d6, d2_um1, d6_um1);

        int w_hi = std::min(30, u + 6);
        for (int w = u; w <= w_hi; ++w) {
            std::unordered_map<uint64_t, int> mp;
            for (int i = 0; i + w <= N; ++i) {
                uint64_t code = 0;
                for (int j = 0; j < w; ++j) code = (code << 1) | s[i + j];
                mp[code]++;
            }
            int bf_cmax = 0;
            int64_t bf_d2 = 0, bf_d6 = 0;
            for (auto& kv : mp) {
                if (kv.second > bf_cmax) bf_cmax = kv.second;
                bf_d2 += binom_i64_small(kv.second, 2);
                bf_d6 += binom_i64_small(kv.second, 6);
            }
            assert(c_max[w] == bf_cmax);
            assert(d2[w] == bf_d2);
            assert(d6[w] == bf_d6);
        }
    }
}

// ============================================================================
// 3. Principled Chernoff Union-Bound Order-Gate PB-tTuple (`PB-Chernoff`)
//    Q_Ch(i, K) = max(35, ceil(8.0 * ln(i * K^i / 0.005)))
// ============================================================================
static PbTupleRes run_pb_ttuple_chernoff(const uint8_t* seq, long n, int alph_k) {
    PbTupleRes res{-1.0, 0};
    if (n < 50) return res;

    int remap[256];
    std::fill(remap, remap + 256, -1);
    int k_obs = 0;
    std::vector<uint8_t> s(n);
    for (long idx = 0; idx < n; ++idx) {
        uint8_t v = seq[idx];
        if (remap[v] < 0) remap[v] = k_obs++;
        s[idx] = (uint8_t)remap[v];
    }
    int K = std::max(2, std::max(alph_k, k_obs));

    double p_u_max = -1.0;
    int t_stop = 0;
    std::vector<uint32_t> direct_cnt;

    for (int i = 1; i <= 24; ++i) {
        double ln_space = std::log((double)i) + (double)i * std::log((double)K) - std::log(0.005);
        long Q_ch = std::max(35L, (long)std::ceil(8.0 * ln_space));
        if (n / i < Q_ch) break;

        double ki_dbl = std::pow((double)K, i);
        bool use_direct = (ki_dbl <= 1048576.0);
        size_t tbl_sz = use_direct ? (size_t)std::llround(ki_dbl) : 0;
        if (use_direct) direct_cnt.resize(tbl_sz);

        long best_q = 0;
        long best_m = n / i;
        double best_ratio = -1.0;

        for (int phi = 0; phi < i; ++phi) {
            long m = (n - phi) / i;
            if (m < Q_ch) continue;
            long q_phi = 0;
            if (use_direct) {
                std::fill(direct_cnt.begin(), direct_cnt.end(), 0u);
                const uint8_t* ptr = s.data() + phi;
                if (K == 2) {
                    for (long b = 0; b < m; ++b) {
                        uint32_t code = 0;
                        for (int j = 0; j < i; ++j) code = (code << 1) | ptr[j];
                        ptr += i;
                        uint32_t c = ++direct_cnt[code];
                        if ((long)c > q_phi) q_phi = (long)c;
                    }
                } else {
                    for (long b = 0; b < m; ++b) {
                        uint32_t code = 0;
                        for (int j = 0; j < i; ++j) code = code * (uint32_t)K + ptr[j];
                        ptr += i;
                        uint32_t c = ++direct_cnt[code];
                        if ((long)c > q_phi) q_phi = (long)c;
                    }
                }
            } else {
                std::unordered_map<uint64_t, uint32_t> mp;
                mp.reserve((size_t)m);
                const uint8_t* ptr = s.data() + phi;
                for (long b = 0; b < m; ++b) {
                    uint64_t code = 0;
                    for (int j = 0; j < i; ++j) code = code * (uint64_t)K + ptr[j];
                    ptr += i;
                    uint32_t c = ++mp[code];
                    if ((long)c > q_phi) q_phi = (long)c;
                }
            }
            double ratio = (double)q_phi / (double)m;
            if (ratio > best_ratio) {
                best_ratio = ratio;
                best_q = q_phi;
                best_m = m;
            }
        }

        if (best_q >= Q_ch) {
            t_stop = i;
            double p_hat = (double)best_q / (double)best_m;
            double pu_blk = std::min(1.0, p_hat + ZALPHA * std::sqrt(p_hat * (1.0 - p_hat) / (double)best_m));
            double cur_pu = std::pow(pu_blk, 1.0 / (double)i);
            if (cur_pu > p_u_max) p_u_max = cur_pu;
        } else {
            break;
        }
    }

    if (p_u_max > 0.0) {
        res.h_est = (p_u_max >= 1.0) ? 0.0 : (-std::log2(p_u_max));
        res.t_stop = t_stop;
    }
    return res;
}

#ifndef V11_KILLSHOTS_AS_LIB
int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string cmd = argv[1];

    if (cmd == "selftest") {
        selftest_lcp_engine();
        std::printf("SELFTEST_OK\n");
        return 0;
    }

    // Unpack stream `idx` (0..99) of L=2,025,216 bits from osrng100_packed.bin:
    // v11_killshots unpack_osrng <packed.bin> <idx> <out_path>
    if (cmd == "unpack_osrng") {
        const char* in_path = argv[2];
        size_t idx = std::strtoull(argv[3], nullptr, 10);
        const char* out_path = argv[4];
        const size_t L = 2025216ULL;
        const size_t nbytes = L / 8ULL;
        FILE* fp = std::fopen(in_path, "rb");
        if (!fp) return 1;
        if (std::fseek(fp, (long)(idx * nbytes), SEEK_SET) != 0) return 1;
        std::vector<uint8_t> chunk(nbytes);
        if (std::fread(chunk.data(), 1, nbytes, fp) != nbytes) return 1;
        std::fclose(fp);
        std::vector<uint8_t> bits(L);
        for (size_t bi = 0; bi < nbytes; ++bi) {
            uint8_t b = chunk[bi];
            size_t base = bi * 8ULL;
            for (int j = 0; j < 8; ++j) bits[base + j] = (b >> (7 - j)) & 1u;
        }
        FILE* fo = std::fopen(out_path, "wb");
        if (!fo) return 1;
        std::fwrite(bits.data(), 1, bits.size(), fo);
        std::fclose(fo);
        return 0;
    }

    // Generate non-6-bit-aligned variable-lag FIFO buffer replay (blk_sz in {1, 2, 3} 4-bit symbols):
    // v11_killshots gen_fifo <blk_sz> <cb:nat|xs3> <seed> <L> <out_path>
    if (cmd == "gen_fifo") {
        int blk_sz = std::atoi(argv[2]);
        std::string cb = argv[3];
        uint64_t seed = std::strtoull(argv[4], nullptr, 10);
        size_t L = std::strtoull(argv[5], nullptr, 10);
        const char* out_path = argv[6];

        uint8_t lut[10] = {0,1,2,3,4,5,6,7,8,9};
        if (cb == "xs3") { for (int j = 0; j < 10; ++j) lut[j] = (uint8_t)(j + 3); }
        Sha256Ctr64 rng(860000ULL + (uint64_t)blk_sz * 10000ULL + seed);
        auto unif10 = [&]() -> uint8_t {
            while (true) {
                uint64_t v = rng.next_u64() & 0xFFULL;
                if (v < 250ULL) return (uint8_t)(v % 10ULL);
            }
        };
        auto unif6 = [&]() -> int {
            while (true) {
                uint64_t v = rng.next_u64() & 0xFFULL;
                if (v < 252ULL) return (int)(v % 6ULL);
            }
        };

        int km_min = (blk_sz == 1) ? 8 : ((blk_sz == 2) ? 4 : 3);
        size_t n_chunks = (L + (size_t)blk_sz - 1) / (size_t)blk_sz;
        size_t n_fresh = n_chunks / 2 + 25;
        std::vector<uint8_t> Z(n_fresh * (size_t)blk_sz);
        for (size_t i = 0; i < Z.size(); ++i) Z[i] = unif10();
        std::vector<uint8_t> raw(n_chunks * (size_t)blk_sz);
        for (size_t m = 0; m * 2 < n_chunks; ++m) {
            size_t zm = m + 18;
            std::memcpy(&raw[(2 * m) * (size_t)blk_sz], &Z[zm * (size_t)blk_sz], (size_t)blk_sz);
            if (2 * m + 1 < n_chunks) {
                int km = km_min + unif6(); // symbol lag = (2*km + 1)*blk_sz > 16 for all blk_sz in {1,2,3}!
                std::memcpy(&raw[(2 * m + 1) * (size_t)blk_sz], &Z[(zm - (size_t)km) * (size_t)blk_sz], (size_t)blk_sz);
            }
        }
        std::vector<uint8_t> out(L);
        for (size_t i = 0; i < L; ++i) out[i] = lut[raw[i]];
        FILE* fp = std::fopen(out_path, "wb");
        if (!fp) return 1;
        std::fwrite(out.data(), 1, out.size(), fp);
        std::fclose(fp);
        return 0;
    }

    // Prepare real FPGA slices & 4-bit k=10 hardware-LUT streams from raw packed bytes:
    // v11_killshots prep_fpga_bits <raw_packed.bin> <bit_offset> <L_bits> <out_path>
    if (cmd == "prep_fpga_bits") {
        const char* in_path = argv[2];
        size_t bit_off = std::strtoull(argv[3], nullptr, 10);
        size_t L_bits = std::strtoull(argv[4], nullptr, 10);
        const char* out_path = argv[5];

        FILE* fp = std::fopen(in_path, "rb");
        if (!fp) return 1;
        std::fseek(fp, 0, SEEK_END);
        size_t nbytes = (size_t)std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        std::vector<uint8_t> raw(nbytes);
        if (std::fread(raw.data(), 1, nbytes, fp) != nbytes) return 1;
        std::fclose(fp);

        assert(bit_off + L_bits <= nbytes * 8ULL);
        std::vector<uint8_t> out(L_bits);
        for (size_t i = 0; i < L_bits; ++i) {
            size_t bi = bit_off + i;
            out[i] = (raw[bi >> 3] >> (7 - (bi & 7))) & 1u;
        }
        FILE* fo = std::fopen(out_path, "wb");
        if (!fo) return 1;
        std::fwrite(out.data(), 1, out.size(), fo);
        std::fclose(fo);
        return 0;
    }

    // Digitize raw FPGA bytes into L_sym k=10 4-bit ADC/counter symbols via rejection-free byte->decimal
    // or mod-10 counter accumulation (sum of 8 raw RO bits or rejection-free <250 byte) mapped through LUT!
    // v11_killshots prep_fpga_k10 <raw_packed.bin> <cb:nat|xs3|opt> <L_sym> <out_path>
    if (cmd == "prep_fpga_k10") {
        const char* in_path = argv[2];
        std::string cb = argv[3];
        size_t L_sym = std::strtoull(argv[4], nullptr, 10);
        const char* out_path = argv[5];

        FILE* fp = std::fopen(in_path, "rb");
        if (!fp) return 1;
        std::fseek(fp, 0, SEEK_END);
        size_t nbytes = (size_t)std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        std::vector<uint8_t> raw(nbytes);
        if (std::fread(raw.data(), 1, nbytes, fp) != nbytes) return 1;
        std::fclose(fp);

        uint8_t lut[10] = {0,1,2,3,4,5,6,7,8,9};
        if (cb == "xs3") { uint8_t t[10]={3,4,5,6,7,8,9,10,11,12}; std::memcpy(lut,t,10); }
        else if (cb == "opt") { uint8_t t[10]={0,1,2,3,5,6,7,10,14,15}; std::memcpy(lut,t,10); }

        // Standard unbiased hardware digitizer: group 4 raw bits -> [0..15] or 8 raw bits < 250 -> mod 10!
        // Note: grouping 8 raw FPGA RO bits as an 8-bit counter byte v in [0..249] -> v % 10 preserves
        // physical hardware noise fluctuations while producing a genuine 10-state sensor output!
        // Even simpler & zero-rejection (compliant with CMVP §3.1.5.2 no-filtering rule!):
        // Modulo-10 ring counter over 8-bit raw FPGA bytes (`raw[i] % 10`), which has real physical skew + slight modulo skew!
        std::vector<uint8_t> out(L_sym);
        assert(L_sym <= nbytes);
        for (size_t i = 0; i < L_sym; ++i) {
            out[i] = lut[raw[i] % 10u];
        }
        FILE* fo = std::fopen(out_path, "wb");
        if (!fo) return 1;
        std::fwrite(out.data(), 1, out.size(), fo);
        std::fclose(fo);
        return 0;
    }

    // Full V11 evaluation of any binary/symbol file:
    // v11_killshots eval11 <tag> <fpath> <w> <k_decl> <meff>
    if (cmd == "eval11") {
        const char* tag = argv[2];
        const char* fpath = argv[3];
        int w = std::atoi(argv[4]);
        int k_decl = std::atoi(argv[5]);
        double meff = std::atof(argv[6]);

        FILE* fp = std::fopen(fpath, "rb");
        if (!fp) return 1;
        std::fseek(fp, 0, SEEK_END);
        long L = std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        std::vector<uint8_t> sym(L);
        if (std::fread(sym.data(), 1, L, fp) != (size_t)L) return 1;
        std::fclose(fp);

        int remap[256];
        std::fill(remap, remap + 256, -1);
        int k_obs = 0;
        uint8_t mask = (uint8_t)((1u << w) - 1u);
        std::vector<uint8_t> sym_compact(L);
        for (long i = 0; i < L; ++i) {
            sym[i] &= mask;
            if (remap[sym[i]] < 0) remap[sym[i]] = k_obs++;
            sym_compact[i] = (uint8_t)remap[sym[i]];
        }

        std::vector<uint8_t> bsym;
        if (w == 1) {
            bsym = sym;
        } else {
            bsym.resize(L * w);
            for (long i = 0; i < L; ++i) {
                for (int j = 0; j < w; ++j) {
                    bsym[i * w + j] = (sym[i] >> (w - 1 - j)) & 1u;
                }
            }
        }

        CamcResult camc = run_camc(bsym.data(), (long)bsym.size(), w, k_decl, meff);
        double h_kim_bs = run_kim_renyi2_bits(bsym.data(), (long)bsym.size()); // bits/bit on bitstring!
        WooLrsSummary woo_sym = run_woo_both(sym_compact.data(), (int)L, std::max(2, k_obs));
        WooLrsSummary woo_bit = (w == 1) ? woo_sym : run_woo_both(bsym.data(), (int)bsym.size(), 2);

        PbTupleRes pb_sym = run_pb_ttuple(sym.data(), L, k_decl);
        PbTupleRes pb_bit = (w == 1) ? pb_sym : run_pb_ttuple(bsym.data(), (long)bsym.size(), 2);

        PbTupleRes pbc_sym = run_pb_ttuple_chernoff(sym.data(), L, k_decl);
        PbTupleRes pbc_bit = (w == 1) ? pbc_sym : run_pb_ttuple_chernoff(bsym.data(), (long)bsym.size(), 2);

        std::printf("%s,%ld,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%d,%.8f,%d,%.8f,%d,%.8f,%d\n",
                    tag, L, w, k_decl, k_obs,
                    camc.h_std_bs, camc.h_camc_sym,
                    h_kim_bs,
                    woo_sym.h_woo_a2, woo_sym.h_woo_a6,
                    woo_bit.h_woo_a2, woo_bit.h_woo_a6,
                    pb_sym.h_est, pb_sym.t_stop,
                    pb_bit.h_est, pb_bit.t_stop,
                    pbc_sym.h_est, pbc_sym.t_stop,
                    pbc_bit.h_est, pbc_bit.t_stop);
        return 0;
    }

    return 1;
}
#endif
