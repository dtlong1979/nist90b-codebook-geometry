// Standalone C++17 evaluator for:
//   1. Non-sequential Phase-Binned Chernoff screen (`PB-Chernoff`, Section IV-B)
//   2. Order-2 Renyi 6-bit block collision estimator (`Kim-Renyi2`, Kim et al., IEEE TIFS 2021)
//   3. Generalized LRS estimator (`Woo-GenLRS`, alpha=6, Woo et al., IEEE TIFS 2023)
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>
#include <divsufsort.h>

static constexpr double Z_ALPHA_995 = 2.5758293035489004;

struct PbResult {
    double h_est;
    int max_passed_order;
    long order_p_max_count;
};

static PbResult run_pb_chernoff(const uint8_t* seq, long n, int alph_k, int query_order = 0) {
    PbResult res{-1.0, 0, 0};
    if (n < 50) return res;

    int remap[256];
    std::fill(remap, remap + 256, -1);
    int k_obs = 0;
    std::vector<uint8_t> s(n);
    for (long idx = 0; idx < n; ++idx) {
        uint8_t v = seq[idx];
        if (remap[v] < 0) remap[v] = k_obs++;
        s[idx] = static_cast<uint8_t>(remap[v]);
    }
    int K = std::max(2, std::max(alph_k, k_obs));
    double p_u_max = -1.0;
    std::vector<uint32_t> direct_cnt;

    for (int i = 1; i <= 18; ++i) {
        double ln_space = std::log(static_cast<double>(i)) + static_cast<double>(i) * std::log(static_cast<double>(K)) - std::log(0.005);
        long Q_gate = std::max(35L, static_cast<long>(std::ceil(8.0 * ln_space)));
        if (n / i < Q_gate) break;

        double ki_dbl = std::pow(static_cast<double>(K), i);
        if (ki_dbl > 262144.0) break;
        size_t tbl_sz = static_cast<size_t>(std::llround(ki_dbl));
        direct_cnt.resize(tbl_sz);

        long best_q = 0;
        long best_m = n / i;
        double best_ratio = -1.0;

        for (int phi = 0; phi < i; ++phi) {
            long m = (n - phi) / i;
            if (m < Q_gate) continue;
            long q_phi = 0;
            std::fill(direct_cnt.begin(), direct_cnt.end(), 0u);
            const uint8_t* ptr = s.data() + phi;
            if (K == 2) {
                for (long b = 0; b < m; ++b) {
                    uint32_t code = 0;
                    for (int j = 0; j < i; ++j) code = (code << 1) | ptr[j];
                    ptr += i;
                    uint32_t c = ++direct_cnt[code];
                    if (static_cast<long>(c) > q_phi) q_phi = static_cast<long>(c);
                }
            } else {
                for (long b = 0; b < m; ++b) {
                    uint32_t code = 0;
                    for (int j = 0; j < i; ++j) code = code * static_cast<uint32_t>(K) + ptr[j];
                    ptr += i;
                    uint32_t c = ++direct_cnt[code];
                    if (static_cast<long>(c) > q_phi) q_phi = static_cast<long>(c);
                }
            }
            double ratio = static_cast<double>(q_phi) / static_cast<double>(m);
            if (ratio > best_ratio) {
                best_ratio = ratio;
                best_q = q_phi;
                best_m = m;
            }
        }
        if (i == query_order) res.order_p_max_count = best_q;
        if (best_q >= Q_gate) {
            res.max_passed_order = i;
            double p_hat = static_cast<double>(best_q) / static_cast<double>(best_m);
            double pu_blk = std::min(1.0, p_hat + Z_ALPHA_995 * std::sqrt(p_hat * (1.0 - p_hat) / static_cast<double>(best_m)));
            double cur_pu = std::pow(pu_blk, 1.0 / static_cast<double>(i));
            if (cur_pu > p_u_max) p_u_max = cur_pu;
        }
    }
    if (p_u_max > 0.0) {
        res.h_est = (p_u_max >= 1.0) ? 0.0 : (-std::log2(p_u_max));
    }
    return res;
}

static double run_kim_renyi2_bits(const uint8_t* bdata, long blen) {
    const int b = 6;
    const double B = 64.0;
    long num_blocks = blen / b;
    if (num_blocks <= 2) return -1.0;
    auto pack6 = [&](long idx) -> uint8_t {
        uint8_t v = 0;
        const uint8_t* p = bdata + idx * b;
        for (int j = 0; j < 6; ++j) v = static_cast<uint8_t>((v << 1) | (p[j] & 1u));
        return v;
    };
    long K = num_blocks - 1;
    long coll_cnt = 0;
    uint8_t prev = pack6(0);
    for (long n = 1; n < num_blocks; ++n) {
        uint8_t cur = pack6(n);
        if (cur == prev) ++coll_cnt;
        prev = cur;
    }
    double X = static_cast<double>(coll_cnt) / static_cast<double>(K);
    double var_s = (K > 1) ? (static_cast<double>(K) / static_cast<double>(K - 1)) * X * (1.0 - X) : 0.0;
    double Xp = std::min(1.0, X + Z_ALPHA_995 * std::sqrt(std::max(0.0, var_s)) / std::sqrt(static_cast<double>(K)));
    if (Xp <= 1.0 / B) return 1.0;
    double theta2 = (1.0 + std::sqrt(std::max(0.0, (B - 1.0) * (B * Xp - 1.0)))) / B;
    if (theta2 <= 1.0 / B) return 1.0;
    return (theta2 >= 1.0) ? 0.0 : (-std::log2(theta2) / 6.0);
}

static inline long double binom_ld(long n, int alpha) {
    if (n < alpha) return 0.0L;
    long double r = 1.0L;
    for (int j = 1; j <= alpha; ++j) r = r * static_cast<long double>(n - alpha + j) / static_cast<long double>(j);
    return r;
}

static inline int64_t binom_i64_small(int n, int alpha) {
    if (n < alpha) return 0;
    int64_t r = 1;
    for (int j = 1; j <= alpha; ++j) r = r * static_cast<int64_t>(n - alpha + j) / static_cast<int64_t>(j);
    return r;
}

static double run_woo_genlrs_a6(const uint8_t* seq, int n, int k_alph) {
    std::vector<saidx_t> sa(n);
    divsufsort(seq, sa.data(), n);
    std::vector<int> rank_arr(n), lcp(n + 1, 0), c_max(n + 2, 1);
    c_max[0] = 0;
    for (int i = 0; i < n; ++i) rank_arr[sa[i]] = i;
    int h = 0;
    for (int i = 0; i < n; ++i) {
        int r = rank_arr[i];
        if (r > 0) {
            int j = sa[r - 1];
            while (i + h < n && j + h < n && seq[i + h] == seq[j + h]) ++h;
            lcp[r] = h;
            if (h > 0) --h;
        }
    }
    struct Frame { int lb; int height; };
    std::vector<Frame> stk = {{0, 0}};
    for (int i = 1; i <= n; ++i) {
        int cur = lcp[i], last_lb = i - 1;
        while (stk.back().height > cur) {
            Frame top = stk.back(); stk.pop_back();
            last_lb = top.lb;
            int C = i - top.lb;
            int p_h = std::max(stk.back().height, cur);
            for (int w = p_h + 1; w <= top.height; ++w) if (C > c_max[w]) c_max[w] = C;
        }
        if (stk.back().height < cur) stk.push_back({last_lb, cur});
    }
    int u = 1;
    while (u <= n && c_max[u] >= 35) ++u;
    std::vector<int64_t> d6(n + 2, 0);
    long double d6_um1 = 0.0L;
    stk = {{0, 0}};
    for (int i = 1; i <= n; ++i) {
        int cur = lcp[i], last_lb = i - 1;
        while (stk.back().height > cur) {
            Frame top = stk.back(); stk.pop_back();
            last_lb = top.lb;
            int p_h = std::max(stk.back().height, cur);
            int C = i - top.lb;
            if (top.height > p_h && C >= 6) {
                if (u > 1 && p_h + 1 <= u - 1 && u - 1 <= top.height) d6_um1 += binom_ld(C, 6);
                if (top.height >= u) {
                    int w_lo = std::max(u, p_h + 1);
                    int64_t b6 = binom_i64_small(C, 6);
                    d6[w_lo] += b6;
                    d6[top.height + 1] -= b6;
                }
            }
        }
        if (stk.back().height < cur) stk.push_back({last_lb, cur});
    }
    int64_t run6 = 0;
    int v = 0;
    for (int w = u; w <= n; ++w) { run6 += d6[w]; d6[w] = run6; }
    for (int w = n; w >= 1; --w) if (c_max[w] >= 6) { v = w; break; }
    long double m_max = 0.0L;
    if (v >= u) {
        for (int w = u; w <= v; ++w) {
            long ell = n - w + 1;
            if (ell < 6) break;
            long double m_hat = static_cast<long double>(d6[w]) / binom_ld(ell, 6);
            if (m_hat > 0.0L) m_max = std::max(m_max, std::pow(m_hat, 1.0L / static_cast<long double>(w)));
        }
    } else if (u > 1 && d6_um1 > 0.0L && (n - u + 2) >= 6) {
        m_max = std::pow(d6_um1 / binom_ld(n - u + 2, 6), 1.0L / static_cast<long double>(u - 1));
    }
    double k_d = static_cast<double>(k_alph);
    long double floor_u = std::pow(static_cast<long double>(k_d), -5.0L);
    double theta = 1.0 / k_d;
    if (m_max > floor_u) {
        long double lo = 1.0L / static_cast<long double>(k_d), hi = 1.0L;
        long double km1 = std::pow(static_cast<long double>(k_d - 1.0), 5.0L);
        for (int it = 0; it < 70; ++it) {
            long double mid = 0.5L * (lo + hi);
            long double val = std::pow(mid, 6.0L) + std::pow(1.0L - mid, 6.0L) / km1;
            if (val < m_max) lo = mid; else hi = mid;
        }
        theta = static_cast<double>(0.5L * (lo + hi));
    }
    double theta_u = std::min(1.0, theta + Z_ALPHA_995 * std::sqrt(theta * (1.0 - theta) / static_cast<double>(n - 1)));
    return (theta_u >= 1.0) ? 0.0 : (-std::log2(theta_u));
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string mode = argv[1];
    if (mode == "selftest") {
        std::mt19937_64 rng(20260501ULL);
        std::vector<uint8_t> s(2025216);
        for (size_t i = 0; i < s.size(); ++i) {
            int ph = i % 5;
            double p = (ph == 0 || ph == 2) ? 0.60 : ((ph == 1 || ph == 3) ? 0.40 : 0.50);
            s[i] = (std::generate_canonical<double, 53>(rng) < p) ? 1 : 0;
        }
        auto pb = run_pb_chernoff(s.data(), static_cast<long>(s.size()), 2, 5);
        std::printf("SELFTEST_OK PB_Chernoff=%.4f order_hit=%d count_P5=%ld\n", pb.h_est, pb.max_passed_order, pb.order_p_max_count);
        return 0;
    }
    if (mode == "eval_file" && argc >= 4) {
        std::ifstream ifs(argv[2], std::ios::binary);
        std::vector<uint8_t> buf((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        int k_alph = std::atoi(argv[3]);
        auto pb = run_pb_chernoff(buf.data(), static_cast<long>(buf.size()), k_alph);
        double kim = (k_alph == 2) ? run_kim_renyi2_bits(buf.data(), static_cast<long>(buf.size())) : -1.0;
        double woo = run_woo_genlrs_a6(buf.data(), static_cast<int>(buf.size()), k_alph);
        std::printf("n=%zu,PB_Chernoff=%.6f,Kim_Renyi2=%.6f,Woo_GenLRS_a6=%.6f\n", buf.size(), pb.h_est, kim, woo);
        return 0;
    }
    if (mode == "periodic_sweep" && argc >= 6) {
        int P = std::atoi(argv[2]);
        double delta = std::atof(argv[3]);
        int n_streams = std::atoi(argv[4]);
        long L = std::atol(argv[5]);
        for (int s_idx = 0; s_idx < n_streams; ++s_idx) {
            std::mt19937_64 rng(100000ULL + static_cast<uint64_t>(P * 1000 + s_idx));
            int u0 = static_cast<int>(rng() % static_cast<uint64_t>(P));
            std::vector<uint8_t> seq(L);
            for (long t = 0; t < L; ++t) {
                int r = (t + u0) % P;
                double p = 0.50;
                if (P == 8) {
                    if (r < 2) p = 0.50 + delta;
                    else if (r < 4) p = 0.50 - delta;
                } else if (r < P - 1) {
                    p = (r % 2 == 0) ? (0.50 + delta) : (0.50 - delta);
                }
                seq[t] = (std::generate_canonical<double, 53>(rng) < p) ? 1 : 0;
            }
            auto pb = run_pb_chernoff(seq.data(), L, 2, P);
            double kim = run_kim_renyi2_bits(seq.data(), L);
            double woo = run_woo_genlrs_a6(seq.data(), static_cast<int>(L), 2);
            std::printf("%d,%.3f,%d,%.6f,%.6f,%.6f,%ld\n", P, delta, s_idx, kim, woo, pb.h_est, pb.order_p_max_count);
        }
        return 0;
    }
    return 1;
}
