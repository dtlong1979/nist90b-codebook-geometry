#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

echo "=== CPU & RAM ==="
grep -m1 "model name" /proc/cpuinfo || true
nproc || true
free -h | head -n 2 || true

cat << 'EOF' > /tmp/bench_jcen.cpp
#include <chrono>
#include <cstdio>
#include <vector>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <unordered_map>
#include <cassert>
#include <openssl/sha.h>

// Include core functions from v5_suite.cpp by renaming main
#define main v5_orig_main
#include "/work/v5_suite.cpp"
#undef main

int main() {
    // 1. Benchmark (k=10, w=4, L=1,000,000): CAMC vs Standard 64-state Compression
    std::vector<uint8_t> sym1m;
    gen_mod_stream(10, 42, 1000000, sym1m);
    std::vector<uint8_t> bsym4m(4000000);
    for (size_t i = 0; i < 1000000; ++i)
        for (int j = 0; j < 4; ++j)
            bsym4m[i * 4 + j] = (sym1m[i] >> (3 - j)) & 1u;

    // Warmup
    run_camc(bsym4m.data(), 4000000, 4, 10, 42.947260);
    double t_camc = 0.0;
    CamcResult cr;
    for (int r = 0; r < 5; ++r) {
        auto t0 = std::chrono::high_resolution_clock::now();
        cr = run_camc(bsym4m.data(), 4000000, 4, 10, 42.947260);
        auto t1 = std::chrono::high_resolution_clock::now();
        t_camc += std::chrono::duration<double, std::milli>(t1 - t0).count();
    }
    std::printf("CAMC (k=10, w=4, L=1e6, 4e6 bits): %.2f ms (avg of 5), H_CAMC=%.4f\n", t_camc / 5.0, cr.h_camc_sym);

    // 2. Benchmark PB-tTuple on binary L = 1,000,000, L = 2,025,216, L = 4,000,000
    for (size_t Lb : {1000000UL, 2025216UL, 4000000UL}) {
        std::vector<uint8_t> bits;
        gen_bits_stream(42, Lb, bits);
        run_pb_ttuple(bits.data(), (long)Lb, 2); // warmup
        double t_pb = 0.0;
        PbTupleRes pr;
        for (int r = 0; r < 5; ++r) {
            auto t0 = std::chrono::high_resolution_clock::now();
            pr = run_pb_ttuple(bits.data(), (long)Lb, 2);
            auto t1 = std::chrono::high_resolution_clock::now();
            t_pb += std::chrono::duration<double, std::milli>(t1 - t0).count();
        }
        std::printf("PB-tTuple (binary L=%zu): %.2f ms (avg of 5), t_stop=%d, H_PB=%.5f\n", Lb, t_pb / 5.0, pr.t_stop, pr.h_est);
    }
    return 0;
}
EOF

g++ -O3 -std=c++17 /tmp/bench_jcen.cpp -o /tmp/bench_jcen -lcrypto
/tmp/bench_jcen

# Also time official NIST ea_non_iid v1.1.8 on L=1,000,000 (4-bit k=10) and binary L=1,000,000 & L=4,000,000!
g++ -O3 -std=c++17 /work/v5_suite.cpp -o /tmp/v5_s -lcrypto
/tmp/v5_s gen mod 10 42 1000000 /tmp/b_k10_1m.bin
/tmp/v5_s gen bits 42 1000000 /tmp/b_b1m.bin
/tmp/v5_s gen bits 42 2025216 /tmp/b_b2m.bin
/tmp/v5_s gen bits 42 4000000 /tmp/b_b4m.bin

python3 - << 'PY'
import subprocess, time
EA = "/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
for lbl, cmd in [
    ("ea_non_iid full (k=10, w=4, L=1e6)", [EA, "-i", "-a", "/tmp/b_k10_1m.bin", "4"]),
    ("ea_non_iid full (binary L=1e6)",     [EA, "-i", "-a", "/tmp/b_b1m.bin", "1"]),
    ("ea_non_iid full (binary L=2.025e6)", [EA, "-i", "-a", "/tmp/b_b2m.bin", "1"]),
    ("ea_non_iid full (binary L=4e6)",     [EA, "-i", "-a", "/tmp/b_b4m.bin", "1"]),
]:
    ts = []
    for _ in range(3):
        t0 = time.perf_counter()
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        ts.append((time.perf_counter() - t0) * 1000.0)
    print(f"{lbl}: {sum(ts)/len(ts):.1f} ms (avg of 3)")
PY
