#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <chrono>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cassert>
#include <openssl/sha.h>

#define main v5_orig_main
#include "/work/v5_suite.cpp"
#undef main

// Generate XSMB 27-prize draw stream with EXACT within-tier no-duplicate re-draw rule!
// Order per draw (107 digits):
//   prize1 (1x5), prize2 (2x5), prize3 (6x5), prize4 (4x4),
//   prize5 (6x4), prize6 (3x3), prize7 (4x2), special (1x5).
static void gen_xsmb_dedup_draws(uint64_t seed, size_t n_draws, const uint8_t* lut10,
                                 std::vector<uint8_t>& full_out,
                                 std::vector<uint8_t> cages_out[5]) {
    Sha256Ctr64 rng(900000ULL + seed);
    auto next_digit = [&]() -> int {
        while (true) {
            uint64_t v = rng.next_u64() & 0xFFULL;
            if (v < 250ULL) return (int)(v % 10ULL);
        }
    };
    const int tier_cnt[8] = {1, 2, 6, 4, 6, 3, 4, 1};
    const int tier_nd[8]  = {5, 5, 5, 4, 4, 3, 2, 5};

    full_out.clear();
    full_out.reserve(n_draws * 107);
    for (int p = 0; p < 5; ++p) {
        cages_out[p].clear();
        cages_out[p].reserve(n_draws * 27);
    }

    for (size_t d = 0; d < n_draws; ++d) {
        for (int t = 0; t < 8; ++t) {
            int cnt = tier_cnt[t];
            int nd  = tier_nd[t];
            int accepted[6];
            int digs[5];
            for (int m = 0; m < cnt; ++m) {
                while (true) {
                    int val = 0;
                    for (int pos = nd - 1; pos >= 0; --pos) {
                        int dg = next_digit();
                        digs[pos] = dg;
                        val = val * 10 + dg;
                    }
                    bool dup = false;
                    for (int prev = 0; prev < m; ++prev) {
                        if (accepted[prev] == val) { dup = true; break; }
                    }
                    if (!dup) {
                        accepted[m] = val;
                        for (int pos = nd - 1; pos >= 0; --pos) {
                            uint8_t mapped = lut10[digs[pos]];
                            full_out.push_back(mapped);
                            cages_out[pos].push_back(mapped);
                        }
                        break;
                    }
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string sub = argv[1];

    if (sub == "gen6") {
        std::string mode = argv[2];
        std::vector<uint8_t> out;
        const char* out_path = nullptr;

        if (mode == "p5_2p10" || mode == "p5_1p15" || mode == "p5_2p15" ||
            mode == "p7_3p10" || mode == "p7_1p18" || mode == "p7_3p15" || mode == "p7_3c10") {
            uint64_t seed = std::strtoull(argv[3], nullptr, 10);
            size_t L = std::strtoull(argv[4], nullptr, 10);
            out_path = argv[5];
            out.resize(L);
            Sha256Ctr64 rng(810000ULL + seed);
            double pvec[7];
            int P = 5;
            if (mode == "p5_2p10")      { P = 5; double t[5]={0.60,0.40,0.60,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "p5_1p15") { P = 5; double t[5]={0.65,0.35,0.50,0.50,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "p5_2p15") { P = 5; double t[5]={0.65,0.35,0.65,0.35,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "p7_3p10") { P = 7; double t[7]={0.60,0.40,0.60,0.40,0.60,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "p7_1p18") { P = 7; double t[7]={0.68,0.32,0.50,0.50,0.50,0.50,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "p7_3p15") { P = 7; double t[7]={0.65,0.35,0.65,0.35,0.65,0.35,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "p7_3c10") { P = 7; double t[7]={0.60,0.60,0.60,0.40,0.40,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            for (size_t i = 0; i < L; ++i) {
                out[i] = (rng.next_double() < pvec[i % P]) ? 1u : 0u;
            }
        } else if (mode == "stat_p5_2p10" || mode == "stat_p5_1p15" || mode == "stat_p5_2p15" ||
                   mode == "stat_p7_3p10" || mode == "stat_p7_1p18" || mode == "stat_p7_3p15" || mode == "stat_p7_3c10") {
            // Strictly stationary random-phase periodic process: U ~ Uniform{0..P-1} drawn once per stream!
            uint64_t seed = std::strtoull(argv[3], nullptr, 10);
            size_t L = std::strtoull(argv[4], nullptr, 10);
            out_path = argv[5];
            out.resize(L);
            Sha256Ctr64 rng(870000ULL + seed);
            double pvec[7];
            int P = 5;
            if (mode == "stat_p5_2p10")      { P = 5; double t[5]={0.60,0.40,0.60,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "stat_p5_1p15") { P = 5; double t[5]={0.65,0.35,0.50,0.50,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "stat_p5_2p15") { P = 5; double t[5]={0.65,0.35,0.65,0.35,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "stat_p7_3p10") { P = 7; double t[7]={0.60,0.40,0.60,0.40,0.60,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "stat_p7_1p18") { P = 7; double t[7]={0.68,0.32,0.50,0.50,0.50,0.50,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "stat_p7_3p15") { P = 7; double t[7]={0.65,0.35,0.65,0.35,0.65,0.35,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else if (mode == "stat_p7_3c10") { P = 7; double t[7]={0.60,0.60,0.60,0.40,0.40,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            int u_phase = 0;
            uint64_t lim = 256ULL - (256ULL % (uint64_t)P);
            while (true) {
                uint64_t rv = rng.next_u64() & 0xFFULL;
                if (rv < lim) { u_phase = (int)(rv % (uint64_t)P); break; }
            }
            for (size_t i = 0; i < L; ++i) {
                out[i] = (rng.next_double() < pvec[(i + (size_t)u_phase) % (size_t)P]) ? 1u : 0u;
            }
        } else if (mode == "stat_p5_2p_d" || mode == "stat_p8_2c10") {
            // Parameterized stationary random-phase P=5 two-pair (0.5+d, 0.5-d, 0.5+d, 0.5-d, 0.5)
            // OR stationary random-phase P=8 coset-balanced (0.6, 0.6, 0.4, 0.4, 0.5^4) where gcd(8,6)=2!
            double dlt = 0.10;
            uint64_t seed = 0;
            size_t L = 0;
            int P = 5;
            double pvec[8];
            if (mode == "stat_p5_2p_d") {
                dlt = std::atof(argv[3]);
                seed = std::strtoull(argv[4], nullptr, 10);
                L = std::strtoull(argv[5], nullptr, 10);
                out_path = argv[6];
                P = 5;
                pvec[0] = 0.5 + dlt; pvec[1] = 0.5 - dlt;
                pvec[2] = 0.5 + dlt; pvec[3] = 0.5 - dlt; pvec[4] = 0.5;
            } else {
                seed = std::strtoull(argv[3], nullptr, 10);
                L = std::strtoull(argv[4], nullptr, 10);
                out_path = argv[5];
                P = 8;
                double t[8] = {0.60, 0.60, 0.40, 0.40, 0.50, 0.50, 0.50, 0.50};
                std::memcpy(pvec, t, sizeof(t));
            }
            out.resize(L);
            uint64_t d_tag = (uint64_t)std::llround(dlt * 1000.0);
            Sha256Ctr64 rng(880000ULL + d_tag * 1000ULL + (L / 1000000ULL) * 100ULL + seed);
            int u_phase = 0;
            uint64_t lim = 256ULL - (256ULL % (uint64_t)P);
            while (true) {
                uint64_t rv = rng.next_u64() & 0xFFULL;
                if (rv < lim) { u_phase = (int)(rv % (uint64_t)P); break; }
            }
            for (size_t i = 0; i < L; ++i) {
                out[i] = (rng.next_double() < pvec[(i + (size_t)u_phase) % (size_t)P]) ? 1u : 0u;
            }
        } else if (mode == "pack_w3_zslot3" || mode == "pack_w3_p5_2p10" || mode == "pack_w5_p5_2p10") {
            // Pack L_sym w-bit symbols from underlying periodic bit source (w * L_sym bits)!
            uint64_t seed = std::strtoull(argv[3], nullptr, 10);
            size_t L_sym = std::strtoull(argv[4], nullptr, 10);
            out_path = argv[5];
            out.resize(L_sym);
            int w_pack = (mode == "pack_w5_p5_2p10") ? 5 : 3;
            uint64_t base_s = (mode == "pack_w3_zslot3") ? 820000ULL : ((mode == "pack_w5_p5_2p10") ? 825000ULL : 830000ULL);
            Sha256Ctr64 rng(base_s + seed);
            double pvec[5];
            int P = 3;
            if (mode == "pack_w3_zslot3") { P = 3; double t[3]={0.56,0.44,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            else { P = 5; double t[5]={0.60,0.40,0.60,0.40,0.50}; std::memcpy(pvec,t,sizeof(t)); }
            size_t bit_idx = 0;
            for (size_t s = 0; s < L_sym; ++s) {
                uint8_t sym = 0;
                for (int b = 0; b < w_pack; ++b) {
                    uint8_t bit = (rng.next_double() < pvec[bit_idx % P]) ? 1u : 0u;
                    sym = (sym << 1) | bit;
                    bit_idx++;
                }
                out[s] = sym;
            }
        } else if (mode == "sym_iid_c37") {
            // Reviewer 2's counterexample: p_3 = p_7 = 0.15, p_s = 0.0875 (s != 3, 7) on C_nat or C_xs3
            std::string cb = argv[3];
            uint64_t seed = std::strtoull(argv[4], nullptr, 10);
            size_t L = std::strtoull(argv[5], nullptr, 10);
            out_path = argv[6];
            out.resize(L);
            uint8_t lut[10] = {0,1,2,3,4,5,6,7,8,9};
            if (cb == "xs3") { for (int j = 0; j < 10; ++j) lut[j] = (uint8_t)(j + 3); }
            double cdf[10];
            double acc = 0.0;
            for (int j = 0; j < 10; ++j) {
                acc += (j == 3 || j == 7) ? 0.15 : 0.0875;
                cdf[j] = acc;
            }
            cdf[9] = 1.0;
            Sha256Ctr64 rng(840000ULL + seed);
            for (size_t i = 0; i < L; ++i) {
                double u = rng.next_double();
                int s = 0;
                while (s < 9 && u >= cdf[s]) ++s;
                out[i] = lut[s];
            }
        } else if (mode == "sym_lag198_blk3" || mode == "sym_lag198_sym") {
            // Long-lag D = 198 symbols (> 128 max Lag order, 4*198 = 792 bits = 132 six-bit blocks < d=1000)!
            std::string cb = argv[3];
            double rho = std::atof(argv[4]);
            uint64_t seed = std::strtoull(argv[5], nullptr, 10);
            size_t L = std::strtoull(argv[6], nullptr, 10);
            out_path = argv[7];
            out.resize(L);
            uint8_t lut[10] = {0,1,2,3,4,5,6,7,8,9};
            if (cb == "xs3") { for (int j = 0; j < 10; ++j) lut[j] = (uint8_t)(j + 3); }
            Sha256Ctr64 rng(850000ULL + seed);
            auto unif10 = [&]() -> uint8_t {
                while (true) {
                    uint64_t v = rng.next_u64() & 0xFFULL;
                    if (v < 250ULL) return (uint8_t)(v % 10ULL);
                }
            };
            std::vector<uint8_t> raw(L);
            if (mode == "sym_lag198_sym") {
                for (size_t i = 0; i < L; ++i) {
                    if (i >= 198 && rng.next_double() < rho) raw[i] = raw[i - 198];
                    else raw[i] = unif10();
                }
            } else {
                // 3-symbol tuple copy at lag 198 symbols (every 3-symbol superblock copies i-198..i-196 with prob rho)
                for (size_t i = 0; i < L; i += 3) {
                    if (i >= 198 && rng.next_double() < rho) {
                        for (size_t j = 0; j < 3 && i + j < L; ++j) raw[i + j] = raw[i + j - 198];
                    } else {
                        for (size_t j = 0; j < 3 && i + j < L; ++j) raw[i + j] = unif10();
                    }
                }
            }
            for (size_t i = 0; i < L; ++i) out[i] = lut[raw[i]];
        } else if (mode == "sym_fifo_j6") {
            // Jittered 6-slot FIFO buffer replay on 3-symbol superblocks:
            // Even triples Y_{2m} = Z_m ~ IID Uniform({0..9}^3);
            // Odd triples Y_{2m+1} = Z_{m - K_m} with K_m ~ Uniform{3,4,5,6,7,8} (symbol lags {21,27,33,39,45,51}).
            // Exact conditional min-entropy rate: h_bar <= (3*log2(10) + log2(6))/6 = 2.0918 bits/symbol!
            std::string cb = argv[3];
            uint64_t seed = std::strtoull(argv[4], nullptr, 10);
            size_t L = std::strtoull(argv[5], nullptr, 10);
            out_path = argv[6];
            out.resize(L);
            uint8_t lut[10] = {0,1,2,3,4,5,6,7,8,9};
            if (cb == "xs3") { for (int j = 0; j < 10; ++j) lut[j] = (uint8_t)(j + 3); }
            Sha256Ctr64 rng(860000ULL + seed);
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
            size_t n_triples = (L + 2) / 3;
            size_t n_fresh = n_triples / 2 + 20;
            std::vector<uint8_t> Z(n_fresh * 3);
            for (size_t i = 0; i < Z.size(); ++i) Z[i] = unif10();
            std::vector<uint8_t> raw(n_triples * 3);
            for (size_t m = 0; m * 2 < n_triples; ++m) {
                size_t zm = m + 12;
                std::memcpy(&raw[(2 * m) * 3], &Z[zm * 3], 3);
                if (2 * m + 1 < n_triples) {
                    int km = 3 + unif6(); // {3,4,5,6,7,8}
                    std::memcpy(&raw[(2 * m + 1) * 3], &Z[(zm - (size_t)km) * 3], 3);
                }
            }
            for (size_t i = 0; i < L; ++i) out[i] = lut[raw[i]];
        } else if (mode == "xsmb_dedup") {
            // argv: gen6 xsmb_dedup <cb:nat|xs3|opt> <seed> <n_draws> <target:full|c0|c1|c2|c3|c4> <out_path>
            std::string cb = argv[3];
            uint64_t seed = std::strtoull(argv[4], nullptr, 10);
            size_t n_draws = std::strtoull(argv[5], nullptr, 10);
            std::string target = argv[6];
            out_path = argv[7];
            uint8_t lut[10] = {0,1,2,3,4,5,6,7,8,9};
            if (cb == "xs3") { uint8_t t[10]={3,4,5,6,7,8,9,10,11,12}; std::memcpy(lut,t,10); }
            else if (cb == "opt") { uint8_t t[10]={0,1,2,3,5,6,7,10,14,15}; std::memcpy(lut,t,10); }
            std::vector<uint8_t> full_s;
            std::vector<uint8_t> cages_s[5];
            gen_xsmb_dedup_draws(seed, n_draws, lut, full_s, cages_s);
            if (target == "full") out.swap(full_s);
            else if (target.size() == 2 && target[0] == 'c') {
                int cidx = target[1] - '0';
                out.swap(cages_s[cidx]);
            } else return 2;
        } else return 2;

        FILE* fp = std::fopen(out_path, "wb");
        if (!fp) return 1;
        std::fwrite(out.data(), 1, out.size(), fp);
        std::fclose(fp);
        return 0;
    }

    if (sub == "pb_batch_bits") {
        // Fast batch evaluation of PB-tTuple on deterministic SHA-256 CTR bitstreams s_start..s_end at length L
        uint64_t s_start = std::strtoull(argv[2], nullptr, 10);
        uint64_t s_end   = std::strtoull(argv[3], nullptr, 10);
        size_t L         = std::strtoull(argv[4], nullptr, 10);
        const char* pfx  = argv[5];
        std::vector<uint8_t> buf;
        for (uint64_t s = s_start; s <= s_end; ++s) {
            gen_bits_stream(s, L, buf);
            PbTupleRes pb = run_pb_ttuple(buf.data(), (long)L, 2);
            std::printf("%s_s%04llu,%zu,%.6f,%d\n", pfx, (unsigned long long)s, L, pb.h_est, pb.t_stop);
        }
        return 0;
    }

    if (sub == "eval") {
        return v5_orig_main(argc, argv);
    }
    if (sub == "gen") {
        return v5_orig_main(argc, argv);
    }

    return 1;
}
