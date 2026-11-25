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
#include <openssl/sha.h>

// Verbatim NIST SP 800-90B v1.1.8 ZALPHA, kahan_add, and G() from compression_test.h
#define ZALPHA 2.5758293035489008

inline void kahan_add(double &sum, double &comp, double in) {
    double y = in - comp;
    double t = sum + y;
    comp = (t - sum) - y;
    sum = t;
}

static double G(double z, int d, long num_blocks) {
    double Ai = 0.0, Ai_comp = 0.0;
    double firstSum = 0.0, firstSum_comp = 0.0;
    long v = num_blocks - d;
    double Ad1;
    long double Bi, Bterm, ai, aiScaled;
    bool underflowTruncate;

    assert(d > 0);
    assert(num_blocks > d);

    Bterm = (1.0L - (long double)z);
    Bi = Bterm;
    for (int i = 2; i <= d; i++) {
        kahan_add(Ai, Ai_comp, log2l((long double)i) * Bi);
        Bi *= Bterm;
    }
    Ad1 = Ai;
    underflowTruncate = false;
    for (long i = d + 1; i <= num_blocks - 1; i++) {
        ai = log2l((long double)i) * Bi;
        kahan_add(Ai, Ai_comp, (double)ai);
        aiScaled = (long double)(num_blocks - i) * ai;
        if ((double)aiScaled > 0.0) {
            kahan_add(firstSum, firstSum_comp, (double)aiScaled);
        } else {
            underflowTruncate = true;
            break;
        }
        Bi *= Bterm;
    }
    kahan_add(firstSum, firstSum_comp, ((double)(num_blocks - d)) * Ad1);
    if (!underflowTruncate) {
        ai = log2l((long double)num_blocks) * Bi;
        kahan_add(Ai, Ai_comp, (double)ai);
    }
    return 1.0 / (double)v * z * (z * firstSum + (Ai - Ad1));
}

struct Sha256Ctr64 {
    uint64_t seed;
    uint64_t counter;
    uint8_t buf[32];
    int pos;
    Sha256Ctr64(uint64_t s) : seed(s), counter(0), pos(32) {}
    void refill() {
        uint8_t in[16];
        std::memcpy(in, &seed, 8);
        std::memcpy(in + 8, &counter, 8);
        SHA256(in, 16, buf);
        counter++;
        pos = 0;
    }
    uint64_t next_u64() {
        uint64_t val = 0;
        for (int i = 0; i < 8; ++i) {
            if (pos >= 32) refill();
            val = (val << 8) | buf[pos++];
        }
        return val;
    }
    double next_double() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
};

// Codebook-Aware Maurer-Coron (CAMC) using NIST's exact G(z, d, num_blocks)
static double com_exp_meff(double p, double meff, int d, long num_blocks) {
    double q = (1.0 - p) / (meff - 1.0);
    return G(p, d, num_blocks) + (meff - 1.0) * G(q, d, num_blocks);
}

struct CamcResult {
    double xbar;
    double sigma;
    double h_std_bs;     // Standard NIST 64-state bitstring entropy (bit/bit)
    double h_camc_sym;   // CAMC codebook-aware symbol entropy (bit/symbol)
};

static CamcResult run_camc(const uint8_t* bdata, long blen, int w, int k_decl, double meff) {
    CamcResult res{0.0, 0.0, -1.0, -1.0};
    const int d = 1000;
    const int b = 6;
    long num_blocks = blen / b;
    if (num_blocks <= d) return res;

    unsigned int dict[64] = {0};
    for (int i = 0; i < d; ++i) {
        unsigned int block = 0;
        for (int j = 0; j < b; ++j) block |= (bdata[i * b + j] & 0x1u) << (b - j - 1);
        dict[block] = i + 1;
    }
    long v = num_blocks - d;
    double X = 0.0, X_comp = 0.0;
    double sigma = 0.0, sigma_comp = 0.0;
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
    res.xbar = X;
    res.sigma = sigma;

    double Xp = X - ZALPHA * sigma / std::sqrt((double)v);
    if (Xp <= 0.0) {
        res.h_std_bs = 0.0;
        res.h_camc_sym = 0.0;
        return res;
    }

    // 1. Standard 64-state inversion
    if (com_exp_meff(1.0 / 64.0, 64.0, d, num_blocks) <= Xp) {
        res.h_std_bs = 1.0;
    } else {
        double lo = 1.0 / 64.0, hi = 1.0;
        for (int it = 0; it < 65; ++it) {
            double mid = 0.5 * (lo + hi);
            if (com_exp_meff(mid, 64.0, d, num_blocks) > Xp) lo = mid;
            else hi = mid;
        }
        double p = 0.5 * (lo + hi);
        res.h_std_bs = (p > 1.0 / 64.0) ? (-std::log2(p) / 6.0) : 1.0;
    }

    // 2. CAMC inversion on declared effective block support m_eff
    double cap_sym = std::log2((double)k_decl);
    if (meff <= 1.0001) {
        res.h_camc_sym = 0.0;
        return res;
    }
    double p_min = 1.0 / meff;
    if (com_exp_meff(p_min, meff, d, num_blocks) <= Xp) {
        res.h_camc_sym = cap_sym;
    } else {
        double lo = p_min, hi = 1.0;
        for (int it = 0; it < 65; ++it) {
            double mid = 0.5 * (lo + hi);
            if (com_exp_meff(mid, meff, d, num_blocks) > Xp) lo = mid;
            else hi = mid;
        }
        double p_star = 0.5 * (lo + hi);
        if (p_star <= p_min) {
            res.h_camc_sym = cap_sym;
        } else if (p_star >= 1.0) {
            res.h_camc_sym = 0.0;
        } else {
            double scale = cap_sym / std::log2(meff);
            res.h_camc_sym = std::min(cap_sym, scale * (-std::log2(p_star)));
        }
    }
    return res;
}

// Phase-Block De-clustered t-Tuple (PB-tTuple)
struct PbTupleRes {
    double h_est;
    int t_stop;
};

static PbTupleRes run_pb_ttuple(const uint8_t* seq, long n, int alph_k) {
    PbTupleRes res{-1.0, 0};
    if (n < 50) return res;
    double ln_n = std::log((double)n);
    long Q_th = std::max(35L, (long)std::llround(0.32 * std::pow(ln_n, 2.5)));

    // Map observed symbols to compact 0..alph_k-1 if needed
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
        if (n / i < Q_th) break;
        // Check if K^i fits in direct table (<= 2^20 = 1,048,576)
        double ki_dbl = std::pow((double)K, i);
        bool use_direct = (ki_dbl <= 1048576.0);
        size_t tbl_sz = use_direct ? (size_t)std::llround(ki_dbl) : 0;
        if (use_direct) direct_cnt.resize(tbl_sz);

        long best_q = 0;
        long best_m = n / i;
        double best_ratio = -1.0;

        for (int phi = 0; phi < i; ++phi) {
            long m = (n - phi) / i;
            if (m < Q_th) continue;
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

        if (best_q >= Q_th) {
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

static void gen_mod_stream(int k, uint64_t seed, size_t L, std::vector<uint8_t>& out) {
    out.resize(L);
    int limit = (k == 256) ? 256 : (256 - (256 % k));
    uint64_t ctr = 0;
    unsigned char digest[SHA256_DIGEST_LENGTH];
    char block_in[64];
    size_t written = 0;
    while (written < L) {
        int n = std::snprintf(block_in, sizeof(block_in), "XSKT-90B-V3-MOD-%d|%llu|%llu",
                              k, (unsigned long long)seed, (unsigned long long)ctr++);
        SHA256((const unsigned char*)block_in, n, digest);
        for (int b = 0; b < SHA256_DIGEST_LENGTH && written < L; ++b) {
            int v = digest[b];
            if (v < limit) {
                out[written++] = (uint8_t)(v % k);
            }
        }
    }
}

static void gen_bits_stream(uint64_t seed, size_t L, std::vector<uint8_t>& out) {
    out.resize(L);
    uint64_t ctr = 0;
    unsigned char digest[SHA256_DIGEST_LENGTH];
    char block_in[64];
    size_t written = 0;
    while (written < L) {
        int n = std::snprintf(block_in, sizeof(block_in), "XSKT-90B-V3-BITS|%llu|%llu",
                              (unsigned long long)seed, (unsigned long long)ctr++);
        SHA256((const unsigned char*)block_in, n, digest);
        for (int b = 0; b < SHA256_DIGEST_LENGTH && written < L; ++b) {
            uint8_t v = digest[b];
            for (int j = 7; j >= 0 && written < L; --j) {
                out[written++] = (v >> j) & 1u;
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string sub = argv[1];

    if (sub == "gen") {
        std::string mode = argv[2];
        std::vector<uint8_t> out;
        const char* out_path = nullptr;

        if (mode == "bits") {
            uint64_t seed = std::strtoull(argv[3], nullptr, 10);
            size_t L = std::strtoull(argv[4], nullptr, 10);
            out_path = argv[5];
            gen_bits_stream(seed, L, out);
        } else if (mode == "mod") {
            int k = std::atoi(argv[3]);
            uint64_t seed = std::strtoull(argv[4], nullptr, 10);
            size_t L = std::strtoull(argv[5], nullptr, 10);
            out_path = argv[6];
            gen_mod_stream(k, seed, L, out);
        } else if (mode == "codebook") {
            std::string cb = argv[3];
            uint64_t seed = std::strtoull(argv[4], nullptr, 10);
            size_t L = std::strtoull(argv[5], nullptr, 10);
            out_path = argv[6];
            gen_mod_stream(10, seed, L, out);
            uint8_t lut[10];
            if (cb == "nat")        { uint8_t t[10]={0,1,2,3,4,5,6,7,8,9}; std::memcpy(lut,t,10); }
            else if (cb == "gray")  { uint8_t t[10]={0,1,3,2,6,7,5,4,12,13}; std::memcpy(lut,t,10); }
            else if (cb == "aiken") { uint8_t t[10]={0,1,2,3,4,11,12,13,14,15}; std::memcpy(lut,t,10); }
            else if (cb == "xs3")   { uint8_t t[10]={3,4,5,6,7,8,9,10,11,12}; std::memcpy(lut,t,10); }
            else if (cb == "opt")   { uint8_t t[10]={0,1,2,3,5,6,7,10,14,15}; std::memcpy(lut,t,10); }
            else if (cb == "min")   { uint8_t t[10]={0,1,2,4,5,6,7,8,9,10}; std::memcpy(lut,t,10); }
            else return 2;
            for (size_t i = 0; i < L; ++i) out[i] = lut[out[i]];
        } else if (mode == "sym_defect") {
            std::string dtype = argv[3];
            double param = std::atof(argv[4]);
            uint64_t seed = std::strtoull(argv[5], nullptr, 10);
            size_t L = std::strtoull(argv[6], nullptr, 10);
            out_path = argv[7];
            out.resize(L);
            Sha256Ctr64 rng(700000ULL + seed);
            if (dtype == "sym_spike") {
                for (size_t i = 0; i < L; ++i) {
                    double u = rng.next_double();
                    if (u < param) out[i] = 0;
                    else {
                        int r = 1 + (int)((u - param) / (1.0 - param) * 9.0);
                        if (r > 9) r = 9;
                        out[i] = (uint8_t)r;
                    }
                }
            } else if (dtype == "sym_markov") {
                uint8_t cur = (uint8_t)(rng.next_u64() % 10ULL);
                out[0] = cur;
                for (size_t i = 1; i < L; ++i) {
                    if (rng.next_double() >= param) {
                        uint8_t step = 1 + (uint8_t)(rng.next_u64() % 9ULL);
                        cur = (cur + step) % 10;
                    }
                    out[i] = cur;
                }
            } else if (dtype == "stuck_b0") {
                gen_mod_stream(10, seed, L, out);
                for (size_t i = 0; i < L; ++i) out[i] &= 0xFEu; // LSB stuck at 0 -> {0,2,4,6,8}
            } else return 2;
        } else if (mode == "osrng") {
            size_t L = std::strtoull(argv[3], nullptr, 10);
            out_path = argv[4];
            out.resize(L);
            FILE* ur = std::fopen("/dev/urandom", "rb");
            if (!ur) return 1;
            size_t nb = (L + 7) / 8;
            std::vector<uint8_t> raw(nb);
            if (std::fread(raw.data(), 1, nb, ur) != nb) return 1;
            std::fclose(ur);
            for (size_t i = 0; i < L; ++i) out[i] = (raw[i >> 3] >> (i & 7)) & 1u;
        } else if (mode == "bin_defect") {
            std::string dtype = argv[3];
            double param = std::atof(argv[4]);
            uint64_t seed = std::strtoull(argv[5], nullptr, 10);
            size_t L = std::strtoull(argv[6], nullptr, 10);
            out_path = argv[7];
            out.resize(L);
            Sha256Ctr64 rng(seed);
            if (dtype == "bernoulli") {
                for (size_t i = 0; i < L; ++i) out[i] = (rng.next_double() < param) ? 1u : 0u;
            } else if (dtype == "markov") {
                uint8_t cur = (rng.next_double() < 0.5) ? 1u : 0u;
                out[0] = cur;
                for (size_t i = 1; i < L; ++i) {
                    if (rng.next_double() >= param) cur ^= 1u;
                    out[i] = cur;
                }
            } else if (dtype == "drift") {
                for (size_t i = 0; i < L; ++i) {
                    double frac = (L > 1) ? (double(i) / double(L - 1)) : 0.5;
                    double pt = (0.5 - param) + 2.0 * param * frac;
                    out[i] = (rng.next_double() < pt) ? 1u : 0u;
                }
            } else if (dtype == "slot3") {
                for (size_t i = 0; i < L; ++i) {
                    double pt = ((i % 3) == 0) ? param : 0.5;
                    out[i] = (rng.next_double() < pt) ? 1u : 0u;
                }
            } else if (dtype == "zslot3") {
                // Zero-sum period-3 blind spot: (0.5 + delta, 0.5 - delta, 0.5) -> global mean = 0.5000!
                for (size_t i = 0; i < L; ++i) {
                    int rem = (int)(i % 3);
                    double pt = (rem == 0) ? (0.5 + param) : ((rem == 1) ? (0.5 - param) : 0.5);
                    out[i] = (rng.next_double() < pt) ? 1u : 0u;
                }
            } else return 2;
        } else return 2;

        FILE* fp = std::fopen(out_path, "wb");
        if (!fp) return 1;
        std::fwrite(out.data(), 1, out.size(), fp);
        std::fclose(fp);
        return 0;
    }

    if (sub == "eval") {
        // v5_suite eval <tag> <file_path> <w> <k_decl> <m_eff>
        if (argc < 7) return 1;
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

        int seen[256] = {0};
        int k_obs = 0;
        uint8_t mask = (uint8_t)((1u << w) - 1u);
        for (long i = 0; i < L; ++i) {
            sym[i] &= mask;
            if (!seen[sym[i]]) { seen[sym[i]] = 1; k_obs++; }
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
        PbTupleRes pb_sym = run_pb_ttuple(sym.data(), L, k_decl);
        PbTupleRes pb_bit = (w == 1) ? pb_sym : run_pb_ttuple(bsym.data(), (long)bsym.size(), 2);

        std::printf("%s,%ld,%d,%d,%d,%.6f,%.8f,%.8f,%.8f,%.8f,%.8f,%d,%.8f,%d\n",
                    tag, L, w, k_decl, k_obs, meff,
                    camc.xbar, camc.sigma, camc.h_std_bs, camc.h_camc_sym,
                    pb_sym.h_est, pb_sym.t_stop, pb_bit.h_est, pb_bit.t_stop);
        return 0;
    }

    return 1;
}
