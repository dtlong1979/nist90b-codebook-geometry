// -*- coding: utf-8 -*-
// v11_r2_supp.cpp — OpenMP-accelerated V11.1 Reviewer Verification & Extension Suite
#include <chrono>
#include <omp.h>

#define main v11_orig_main
#include "v11_killshots.cpp"
#undef main

// Non-sequential Phase-Block scan across all i in 1..18 with K^i <= 262,144 and m >= Q_gate:
// Eliminates premature `break` at coprime i < P (capturing P=11, 13 and directly testing i=17)
// while keeping L2/L3-cache speed (~95 ms single-threaded at L=2.03M) and identical uniform bounds!
static PbTupleRes run_pb_nonseq(const uint8_t* seq, long n, int alph_k, bool use_chernoff) {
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
    double ln_n = std::log((double)n);
    long Q_ql = std::max(35L, (long)std::llround(0.32 * std::pow(ln_n, 2.5)));

    double p_u_max = -1.0;
    int t_last_hit = 0;
    std::vector<uint32_t> direct_cnt;

    for (int i = 1; i <= 18; ++i) {
        long Q_gate = Q_ql;
        if (use_chernoff) {
            double ln_space = std::log((double)i) + (double)i * std::log((double)K) - std::log(0.005);
            Q_gate = std::max(35L, (long)std::ceil(8.0 * ln_space));
        }
        if (n / i < Q_gate) break;

        double ki_dbl = std::pow((double)K, i);
        if (ki_dbl > 262144.0) break; // K^i <= 2^18 = 262,144 states (covers binary up to i = 18!)
        size_t tbl_sz = (size_t)std::llround(ki_dbl);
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
            double ratio = (double)q_phi / (double)m;
            if (ratio > best_ratio) {
                best_ratio = ratio;
                best_q = q_phi;
                best_m = m;
            }
        }

        if (best_q >= Q_gate) {
            t_last_hit = i;
            double p_hat = (double)best_q / (double)best_m;
            double pu_blk = std::min(1.0, p_hat + ZALPHA * std::sqrt(p_hat * (1.0 - p_hat) / (double)best_m));
            double cur_pu = std::pow(pu_blk, 1.0 / (double)i);
            if (cur_pu > p_u_max) p_u_max = cur_pu;
        }
    }

    if (p_u_max > 0.0) {
        res.h_est = (p_u_max >= 1.0) ? 0.0 : (-std::log2(p_u_max));
        res.t_stop = t_last_hit;
    }
    return res;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string cmd = argv[1];

    if (cmd == "check_null_nonseq") {
        const long L = 2025216L;
        int diff_ql_hold = 0, diff_ch_hold = 0;
        #pragma omp parallel for reduction(+:diff_ql_hold,diff_ch_hold) schedule(dynamic)
        for (int s = 1000; s < 1500; ++s) {
            std::vector<uint8_t> bits;
            gen_bits_stream((uint64_t)s, L, bits);
            auto q1 = run_pb_ttuple(bits.data(), L, 2);
            auto q2 = run_pb_nonseq(bits.data(), L, 2, false);
            auto c1 = run_pb_ttuple_chernoff(bits.data(), L, 2);
            auto c2 = run_pb_nonseq(bits.data(), L, 2, true);
            if (std::abs(q1.h_est - q2.h_est) > 1e-12) ++diff_ql_hold;
            if (std::abs(c1.h_est - c2.h_est) > 1e-12) ++diff_ch_hold;
        }

        const size_t nbytes = L / 8ULL;
        const char* os_path = (argc > 2) ? argv[2] : "data_and_eval/osrng100_packed.bin";
        FILE* fp = std::fopen(os_path, "rb");
        assert(fp != nullptr);
        std::vector<uint8_t> all_os(100 * nbytes);
        size_t nr = std::fread(all_os.data(), 1, all_os.size(), fp);
        assert(nr == all_os.size());
        std::fclose(fp);

        int diff_ql_os = 0, diff_ch_os = 0;
        #pragma omp parallel for reduction(+:diff_ql_os,diff_ch_os) schedule(dynamic)
        for (int idx = 0; idx < 100; ++idx) {
            std::vector<uint8_t> bits(L);
            const uint8_t* chunk = all_os.data() + (size_t)idx * nbytes;
            for (size_t bi = 0; bi < nbytes; ++bi) {
                uint8_t b = chunk[bi];
                for (int j = 0; j < 8; ++j) bits[bi * 8ULL + j] = (b >> (7 - j)) & 1u;
            }
            auto q1 = run_pb_ttuple(bits.data(), L, 2);
            auto q2 = run_pb_nonseq(bits.data(), L, 2, false);
            auto c1 = run_pb_ttuple_chernoff(bits.data(), L, 2);
            auto c2 = run_pb_nonseq(bits.data(), L, 2, true);
            if (std::abs(q1.h_est - q2.h_est) > 1e-12) ++diff_ql_os;
            if (std::abs(c1.h_est - c2.h_est) > 1e-12) ++diff_ch_os;
        }
        std::printf("NULL_NONSEQ_DIFF: holdout_QL=%d/500 holdout_Ch=%d/500 osrng_QL=%d/100 osrng_Ch=%d/100\n",
                    diff_ql_hold, diff_ch_hold, diff_ql_os, diff_ch_os);
        return 0;
    }

    if (cmd == "repro_and_bench") {
        const char* out_json = argv[2];
        FILE* fo = std::fopen(out_json, "w");
        if (!fo) return 1;
        std::fprintf(fo, "{\n  \"kim2021_table4_repro\": [\n");

        double ps[5] = {0.1, 0.2, 0.3, 0.4, 0.5};
        const long L_kim = 6000000L;
        for (int pi = 0; pi < 5; ++pi) {
            double p = ps[pi];
            double h_true = -std::log2(std::max(p, 1.0 - p));
            double mse_comp = 0.0, mpe_comp = 0.0, mean_comp = 0.0;
            double mse_kim  = 0.0, mpe_kim  = 0.0, mean_kim  = 0.0;
            const int N_seq = 100;
            #pragma omp parallel for reduction(+:mse_comp,mpe_comp,mean_comp,mse_kim,mpe_kim,mean_kim) schedule(dynamic)
            for (int s = 0; s < N_seq; ++s) {
                std::vector<uint8_t> seq(L_kim);
                Sha256Ctr64 rng(910000ULL + (uint64_t)pi * 1000ULL + (uint64_t)s);
                for (long i = 0; i < L_kim; ++i) seq[i] = (rng.next_double() < p) ? 1u : 0u;
                CamcResult cr = run_camc(seq.data(), L_kim, 1, 2, 64.0);
                double hk = run_kim_renyi2_bits(seq.data(), L_kim);
                mean_comp += cr.h_std_bs;
                mean_kim  += hk;
                mse_comp += (h_true - cr.h_std_bs) * (h_true - cr.h_std_bs);
                mpe_comp += 100.0 * (h_true - cr.h_std_bs) / h_true;
                mse_kim  += (h_true - hk) * (h_true - hk);
                mpe_kim  += 100.0 * (h_true - hk) / h_true;
            }
            mse_comp /= N_seq; mpe_comp /= N_seq; mean_comp /= N_seq;
            mse_kim  /= N_seq; mpe_kim  /= N_seq; mean_kim  /= N_seq;
            std::fprintf(fo, "    {\"p\": %.1f, \"h_true\": %.4f, \"mean_comp\": %.4f, \"mse_comp\": %.4f, \"mpe_comp\": %.2f, \"mean_kim\": %.4f, \"mse_kim\": %.4f, \"mpe_kim\": %.2f}%s\n",
                         p, h_true, mean_comp, mse_comp, mpe_comp, mean_kim, mse_kim, mpe_kim, (pi < 4) ? "," : "");
        }
        std::fprintf(fo, "  ],\n  \"woo2023_sec5_repro\": [\n");

        const int L_woo = 100000;
        const int N_woo = 200;
        for (int mode = 0; mode < 2; ++mode) {
            const char* mname = (mode == 0) ? "BMS" : "Markov1";
            for (int pi = 0; pi < 5; ++pi) {
                double p = ps[pi];
                double h_true = -std::log2(std::max(p, 1.0 - p));
                std::vector<double> a2s(N_woo), a6s(N_woo);
                #pragma omp parallel for schedule(dynamic)
                for (int s = 0; s < N_woo; ++s) {
                    std::vector<uint8_t> seq(L_woo);
                    Sha256Ctr64 rng(930000ULL + (uint64_t)mode * 10000ULL + (uint64_t)pi * 1000ULL + (uint64_t)s);
                    if (mode == 0) {
                        for (int i = 0; i < L_woo; ++i) seq[i] = (rng.next_double() < p) ? 1u : 0u;
                    } else {
                        uint8_t cur = (rng.next_double() < 0.5) ? 1u : 0u;
                        seq[0] = cur;
                        for (int i = 1; i < L_woo; ++i) {
                            if (rng.next_double() < p) cur ^= 1u;
                            seq[i] = cur;
                        }
                    }
                    WooLrsSummary ws = run_woo_both(seq.data(), L_woo, 2);
                    a2s[s] = ws.h_woo_a2;
                    a6s[s] = ws.h_woo_a6;
                }
                double m2 = 0.0, m6 = 0.0;
                for (int s = 0; s < N_woo; ++s) { m2 += a2s[s]; m6 += a6s[s]; }
                m2 /= N_woo; m6 /= N_woo;
                double v2 = 0.0, v6 = 0.0;
                for (int s = 0; s < N_woo; ++s) {
                    v2 += (a2s[s] - m2) * (a2s[s] - m2);
                    v6 += (a6s[s] - m6) * (a6s[s] - m6);
                }
                v2 /= (N_woo - 1); v6 /= (N_woo - 1);
                bool is_last = (mode == 1 && pi == 4);
                std::fprintf(fo, "    {\"source\": \"%s\", \"p\": %.1f, \"h_true\": %.4f, \"mean_a2\": %.4f, \"var_a2\": %.6f, \"mean_a6\": %.4f, \"var_a6\": %.6f}%s\n",
                             mname, p, h_true, m2, v2, m6, v6, is_last ? "" : ",");
            }
        }

        // Single-threaded runtime benchmark at L = 2,025,216 bits (averaged over 10 uniform seeds)
        const long Lb = 2025216L;
        std::vector<uint8_t> bseq;
        gen_bits_stream(1000, Lb, bseq);
        (void)run_pb_nonseq(bseq.data(), Lb, 2, true);

        double ms_comp = 0.0, ms_kim = 0.0, ms_woo = 0.0, ms_pb_seq = 0.0, ms_pbc_seq = 0.0, ms_pb_ns = 0.0, ms_pbc_ns = 0.0;
        double sink = 0.0;
        const int N_rep = 10;
        for (int r = 0; r < N_rep; ++r) {
            gen_bits_stream(1000 + r, Lb, bseq);
            auto t0 = std::chrono::steady_clock::now();
            sink += run_camc(bseq.data(), Lb, 1, 2, 64.0).h_std_bs;
            auto t1 = std::chrono::steady_clock::now();
            sink += run_kim_renyi2_bits(bseq.data(), Lb);
            auto t2 = std::chrono::steady_clock::now();
            sink += run_woo_both(bseq.data(), (int)Lb, 2).h_woo_a6;
            auto t3 = std::chrono::steady_clock::now();
            sink += run_pb_ttuple(bseq.data(), Lb, 2).h_est;
            auto t4 = std::chrono::steady_clock::now();
            sink += run_pb_ttuple_chernoff(bseq.data(), Lb, 2).h_est;
            auto t5 = std::chrono::steady_clock::now();
            sink += run_pb_nonseq(bseq.data(), Lb, 2, false).h_est;
            auto t6 = std::chrono::steady_clock::now();
            sink += run_pb_nonseq(bseq.data(), Lb, 2, true).h_est;
            auto t7 = std::chrono::steady_clock::now();

            ms_comp    += std::chrono::duration<double, std::milli>(t1 - t0).count();
            ms_kim     += std::chrono::duration<double, std::milli>(t2 - t1).count();
            ms_woo     += std::chrono::duration<double, std::milli>(t3 - t2).count();
            ms_pb_seq  += std::chrono::duration<double, std::milli>(t4 - t3).count();
            ms_pbc_seq += std::chrono::duration<double, std::milli>(t5 - t4).count();
            ms_pb_ns   += std::chrono::duration<double, std::milli>(t6 - t5).count();
            ms_pbc_ns  += std::chrono::duration<double, std::milli>(t7 - t6).count();
        }
        std::fprintf(fo, "  ],\n  \"runtime_ms_L2025216\": {\n");
        std::fprintf(fo, "    \"Compression\": %.2f,\n    \"Kim_Renyi2\": %.2f,\n    \"Woo_GenLRS\": %.2f,\n",
                     ms_comp / N_rep, ms_kim / N_rep, ms_woo / N_rep);
        std::fprintf(fo, "    \"PB_QL_seq\": %.2f,\n    \"PB_Chernoff_seq\": %.2f,\n    \"PB_QL_nonseq18\": %.2f,\n    \"PB_Chernoff_nonseq18\": %.2f,\n    \"sink\": %.4f\n  }\n}\n",
                     ms_pb_seq / N_rep, ms_pbc_seq / N_rep, ms_pb_ns / N_rep, ms_pbc_ns / N_rep, sink);
        std::fclose(fo);
        return 0;
    }

    if (cmd == "gen_stat_odd") {
        int P = std::atoi(argv[2]);
        double delta = std::atof(argv[3]);
        uint64_t seed = std::strtoull(argv[4], nullptr, 10);
        size_t L = std::strtoull(argv[5], nullptr, 10);
        const char* out_path = argv[6];

        Sha256Ctr64 rng(950000ULL + (uint64_t)P * 10000ULL + (uint64_t)std::llround(delta * 1000.0) * 100ULL + seed);
        int limit = 256 - (256 % P);
        int u_phase = 0;
        while (true) {
            int b = (int)(rng.next_u64() & 0xFFULL);
            if (b < limit) { u_phase = b % P; break; }
        }
        std::vector<double> pv(P, 0.5);
        for (int r = 0; r + 1 < P; r += 2) {
            pv[r] = 0.5 + delta;
            pv[r + 1] = 0.5 - delta;
        }
        std::vector<uint8_t> out(L);
        for (size_t t = 0; t < L; ++t) {
            double p = pv[(t + (size_t)u_phase) % (size_t)P];
            out[t] = (rng.next_double() < p) ? 1u : 0u;
        }
        FILE* fp = std::fopen(out_path, "wb");
        if (!fp) return 1;
        std::fwrite(out.data(), 1, out.size(), fp);
        std::fclose(fp);
        return 0;
    }

    if (cmd == "gen_embed_w4") {
        int k = std::atoi(argv[2]);
        uint64_t seed = std::strtoull(argv[3], nullptr, 10);
        size_t L = std::strtoull(argv[4], nullptr, 10);
        const char* out_path = argv[5];

        std::vector<uint8_t> out;
        gen_mod_stream(k, seed, L, out);
        uint8_t lut3[3] = {1, 6, 11};
        uint8_t lut5[5] = {1, 4, 9, 11, 14};
        uint8_t lut6[6] = {3, 4, 6, 9, 11, 12};
        const uint8_t* lut = (k == 3) ? lut3 : ((k == 5) ? lut5 : lut6);
        for (size_t i = 0; i < L; ++i) out[i] = lut[out[i]];

        FILE* fp = std::fopen(out_path, "wb");
        if (!fp) return 1;
        std::fwrite(out.data(), 1, out.size(), fp);
        std::fclose(fp);
        return 0;
    }

    if (cmd == "eval_r2") {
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
        double h_kim_bs = run_kim_renyi2_bits(bsym.data(), (long)bsym.size());
        WooLrsSummary woo_sym = run_woo_both(sym_compact.data(), (int)L, std::max(2, k_obs));
        WooLrsSummary woo_bit = (w == 1) ? woo_sym : run_woo_both(bsym.data(), (int)bsym.size(), 2);

        PbTupleRes pb_seq_sym  = run_pb_ttuple(sym.data(), L, k_decl);
        PbTupleRes pb_seq_bit  = (w == 1) ? pb_seq_sym : run_pb_ttuple(bsym.data(), (long)bsym.size(), 2);
        PbTupleRes pbc_seq_sym = run_pb_ttuple_chernoff(sym.data(), L, k_decl);
        PbTupleRes pbc_seq_bit = (w == 1) ? pbc_seq_sym : run_pb_ttuple_chernoff(bsym.data(), (long)bsym.size(), 2);

        PbTupleRes pb_ns_sym   = run_pb_nonseq(sym.data(), L, k_decl, false);
        PbTupleRes pb_ns_bit   = (w == 1) ? pb_ns_sym : run_pb_nonseq(bsym.data(), (long)bsym.size(), 2, false);
        PbTupleRes pbc_ns_sym  = run_pb_nonseq(sym.data(), L, k_decl, true);
        PbTupleRes pbc_ns_bit  = (w == 1) ? pbc_ns_sym : run_pb_nonseq(bsym.data(), (long)bsym.size(), 2, true);

        std::printf("%s,%ld,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%d,%.8f,%d,%.8f,%d,%.8f,%d,%.8f,%d,%.8f,%d,%.8f,%d,%.8f,%d\n",
                    tag, L, w, k_decl, k_obs,
                    camc.h_std_bs, camc.h_camc_sym, h_kim_bs,
                    woo_sym.h_woo_a2, woo_sym.h_woo_a6, woo_bit.h_woo_a2, woo_bit.h_woo_a6,
                    pb_seq_sym.h_est, pb_seq_sym.t_stop, pb_seq_bit.h_est, pb_seq_bit.t_stop,
                    pbc_seq_sym.h_est, pbc_seq_sym.t_stop, pbc_seq_bit.h_est, pbc_seq_bit.t_stop,
                    pb_ns_sym.h_est, pb_ns_sym.t_stop, pb_ns_bit.h_est, pb_ns_bit.t_stop,
                    pbc_ns_sym.h_est, pbc_ns_sym.t_stop, pbc_ns_bit.h_est, pbc_ns_bit.t_stop);
        return 0;
    }

    return 1;
}
