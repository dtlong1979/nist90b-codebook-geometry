#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

cat << 'EOF' > /tmp/bench_full.cpp
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <unordered_map>
#include <cassert>
#include <openssl/sha.h>

// Include NIST's own lrs_test.h to time NIST t-Tuple directly if available, and time ea_non_iid via std::system!
#define main v5_orig_main
#include "/work/v5_suite.cpp"
#undef main

static double run_camc_only(const uint8_t* bdata, long blen, int k_decl, double meff, bool std_mode) {
    const int d = 1000, b = 6;
    long num_blocks = blen / b;
    unsigned int dict[64] = {0};
    for (int i = 0; i < d; ++i) {
        unsigned int block = 0;
        for (int j = 0; j < b; ++j) block |= (bdata[i * b + j] & 0x1u) << (b - j - 1);
        dict[block] = i + 1;
    }
    long v = num_blocks - d;
    double X = 0.0, X_comp = 0.0, sigma = 0.0, sigma_comp = 0.0;
    for (long i = d; i < num_blocks; ++i) {
        unsigned int block = 0;
        for (int j = 0; j < b; ++j) block |= (bdata[i * b + j] & 0x1u) << (b - j - 1);
        double lg = std::log2((double)(i + 1 - dict[block]));
        kahan_add(X, X_comp, lg);
        kahan_add(sigma, sigma_comp, lg * lg);
        dict[block] = i + 1;
    }
    X /= (double)v;
    sigma = 0.5907 * std::sqrt(sigma / ((double)v - 1.0) - X * X);
    double Xp = X - ZALPHA * sigma / std::sqrt((double)v);
    double m = std_mode ? 64.0 : meff;
    double p_min = 1.0 / m;
    if (com_exp_meff(p_min, m, d, num_blocks) <= Xp) return std_mode ? 1.0 : std::log2((double)k_decl);
    double lo = p_min, hi = 1.0;
    for (int it = 0; it < 65; ++it) {
        double mid = 0.5 * (lo + hi);
        if (com_exp_meff(mid, m, d, num_blocks) > Xp) lo = mid;
        else hi = mid;
    }
    double p_star = 0.5 * (lo + hi);
    return std_mode ? (-std::log2(p_star) / 6.0) : (std::log2((double)k_decl) / std::log2(m) * (-std::log2(p_star)));
}

int main() {
    std::vector<uint8_t> sym1m;
    gen_mod_stream(10, 42, 1000000, sym1m);
    std::vector<uint8_t> bsym4m(4000000);
    for (size_t i = 0; i < 1000000; ++i)
        for (int j = 0; j < 4; ++j)
            bsym4m[i * 4 + j] = (sym1m[i] >> (3 - j)) & 1u;

    run_camc_only(bsym4m.data(), 4000000, 10, 64.0, true);
    double t_std_comp = 0.0, t_camc_only = 0.0;
    double v1 = 0.0, v2 = 0.0;
    for (int r = 0; r < 5; ++r) {
        auto t0 = std::chrono::high_resolution_clock::now();
        v1 = run_camc_only(bsym4m.data(), 4000000, 10, 64.0, true);
        auto t1 = std::chrono::high_resolution_clock::now();
        v2 = run_camc_only(bsym4m.data(), 4000000, 10, 42.947260, false);
        auto t2 = std::chrono::high_resolution_clock::now();
        t_std_comp += std::chrono::duration<double, std::milli>(t1 - t0).count();
        t_camc_only += std::chrono::duration<double, std::milli>(t2 - t1).count();
    }
    std::printf("Std Compression only (4e6 bits): %.2f ms (val=%.4f) | CAMC only (4e6 bits): %.2f ms (val=%.4f)\n",
                t_std_comp / 5.0, 4.0 * v1, t_camc_only / 5.0, v2);

    // Time full ea_non_iid v1.1.8 (3 runs each)
    const char* cmds[4][2] = {
        {"ea_non_iid full (k=10, w=4, L=1e6)", "/SP800-90B_EntropyAssessment/cpp/ea_non_iid -i -a /tmp/b_k10_1m.bin 4 > /dev/null 2>&1"},
        {"ea_non_iid full (binary L=1e6)",     "/SP800-90B_EntropyAssessment/cpp/ea_non_iid -i -a /tmp/b_b1m.bin 1 > /dev/null 2>&1"},
        {"ea_non_iid full (binary L=2.025e6)", "/SP800-90B_EntropyAssessment/cpp/ea_non_iid -i -a /tmp/b_b2m.bin 1 > /dev/null 2>&1"},
        {"ea_non_iid full (binary L=4e6)",     "/SP800-90B_EntropyAssessment/cpp/ea_non_iid -i -a /tmp/b_b4m.bin 1 > /dev/null 2>&1"}
    };
    for (int c = 0; c < 4; ++c) {
        double tot = 0.0;
        for (int r = 0; r < 3; ++r) {
            auto t0 = std::chrono::high_resolution_clock::now();
            int rc = std::system(cmds[c][1]);
            (void)rc;
            auto t1 = std::chrono::high_resolution_clock::now();
            tot += std::chrono::duration<double, std::milli>(t1 - t0).count();
        }
        std::printf("%s: %.1f ms (avg of 3)\n", cmds[c][0], tot / 3.0);
    }
    return 0;
}
EOF

g++ -O3 -std=c++17 /work/v5_suite.cpp -o /tmp/v5_s -lcrypto
/tmp/v5_s gen mod 10 42 1000000 /tmp/b_k10_1m.bin
/tmp/v5_s gen bits 42 1000000 /tmp/b_b1m.bin
/tmp/v5_s gen bits 42 2025216 /tmp/b_b2m.bin
/tmp/v5_s gen bits 42 4000000 /tmp/b_b4m.bin

g++ -O3 -std=c++17 /tmp/bench_full.cpp -o /tmp/bench_full -lcrypto
/tmp/bench_full
