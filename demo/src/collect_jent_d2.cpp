#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <thread>
#include <vector>
#if defined(_MSC_VER)
#include <intrin.h>
#else
#include <x86intrin.h>
#endif

// User-space CPU execution-timing jitter collector:
// Second-order RDTSCP cycle differences centered at c0 = 128 over a 256 KB buffer
// with 1st-, 2nd-, and 3rd-order stuck filtering (SP 800-90B / libjitterentropy style).
int main(int argc, char** argv) {
    const size_t MEM_SZ = 256 * 1024;
    const size_t WARM = 20000;
    const size_t N = (argc > 5) ? static_cast<size_t>(std::strtoull(argv[5], nullptr, 10)) : 1000000ULL;
    const int loops = (argc > 1) ? std::atoi(argv[1]) : 64;
    const int shift = (argc > 2) ? std::atoi(argv[2]) : 2;
    const char* out_path = (argc > 3) ? argv[3] : "jent_d2_idle.bin";
    const int bg_threads = (argc > 4) ? std::atoi(argv[4]) : 0;

    std::vector<uint8_t> mem(MEM_SZ);
    for (size_t i = 0; i < MEM_SZ; ++i) mem[i] = static_cast<uint8_t>((i * 131 + 17) & 0xFF);

    volatile bool stop_bg = false;
    std::vector<std::thread> workers;
    for (int t = 0; t < bg_threads; ++t) {
        workers.emplace_back([&, t]() {
            uint64_t s = 0x9E3779B97F4A7C15ULL ^ static_cast<uint64_t>(t);
            std::vector<uint8_t> local_buf(256 * 1024, static_cast<uint8_t>(t + 1));
            while (!stop_bg) {
                for (size_t k = 0; k < local_buf.size(); k += 64) {
                    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
                    local_buf[k] ^= static_cast<uint8_t>(s >> 32);
                }
            }
        });
    }

    std::vector<uint8_t> out;
    out.reserve(N);
    uint64_t idx = 0;
    unsigned int aux = 0;
    uint64_t prev_t = __rdtscp(&aux);
    int64_t prev_d1 = 0, prev_d2 = 0;
    size_t warmup_left = WARM;

    while (out.size() < N) {
        for (int j = 0; j < loops; ++j) {
            idx = (idx + mem[idx & (MEM_SZ - 1)] * 65ULL + 64ULL) & (MEM_SZ - 1);
            mem[idx] = static_cast<uint8_t>(((mem[idx] << 1) | (mem[idx] >> 7)) ^ j);
        }
        uint64_t now_t = __rdtscp(&aux);
        int64_t d1 = static_cast<int64_t>((now_t - prev_t) >> shift);
        prev_t = now_t;

        int64_t d2 = d1 - prev_d1;
        int64_t d3 = d2 - prev_d2;
        prev_d1 = d1;
        prev_d2 = d2;
        if (d1 == 0 || d2 == 0 || d3 == 0) continue;

        int64_t centered = 128 + d2;
        if (centered < 0) centered = 0;
        if (centered > 255) centered = 255;

        if (warmup_left > 0) {
            --warmup_left;
        } else {
            out.push_back(static_cast<uint8_t>(centered));
        }
    }

    stop_bg = true;
    for (auto& w : workers) w.join();

    std::ofstream ofs(out_path, std::ios::binary);
    ofs.write(reinterpret_cast<const char*>(out.data()), static_cast<std::streamsize>(out.size()));
    ofs.close();
    return 0;
}
