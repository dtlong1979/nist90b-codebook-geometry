# Boolean Codebook Geometry, Tuple Clustering, and Periodic Blind Spots in NIST SP 800-90B Min-Entropy Assessment

**Author:** Tuan Long Dinh (Faculty of Information Technology, Hanoi Open University, Vietnam · ORCID: [0009-0005-0752-8531](https://orcid.org/0009-0005-0752-8531))

Self-contained reproducibility repository accompanying the manuscript *"Boolean Codebook Geometry, Tuple Clustering, and Periodic Blind Spots in NIST SP 800-90B Min-Entropy Assessment"*.

---

## Repository Structure

1. **`certificates/` — Arbitrary-Precision Interval-Arithmetic & Series Certificates**
   - `corollary1_424_certificate.json`: Complete outward-rounded interval-arithmetic certificate (`mpmath.iv`, `dps = 35`) across all `14 + 30 + 126 + 254 = 424` pairs `(w, k)` with `w in {4, 5, 7, 8}` and `2 <= k < 2^w` for **Corollary 1.1**, proving strictly disjoint `[mu_low(C_1), mu_high(C_1)]` and `[mu_low(C_2), mu_high(C_2)]` enclosures (minimum separation gap `1.0837e-4 > 0` at `(w = 8, k = 130)`).
   - `certify_424_corollary.py`: Standalone verification & regeneration script using exact 64-bit integer dynamic programming over superblocks + exact Jensen concavity tail bounds inside `mpmath.iv`.
   - `compute_c4_series.py`: Exact degree-4 polynomial survival recursion in `R[eps]/(eps^5)` (`mpmath`, `dps = 50`, `d_max = 6000`), analytic truncation-error bound `|R_{c4,6000}| < 3.43e-35 < 4e-35`, full-series sign-change roots `eps_0^full`, and two-coset `P = 8` orbit limits (**Proposition 2**, **Appendix B.1**, **Table 7**).
   - `all_8008_codebooks.json`, `v5_theory.json`: Complete catalog of all `C(16, 10) = 8,008` 4-bit decimal codebooks and superblock theoretical limits.

2. **`code/` & `Dockerfile` — C++17 Reference Harness, `CAMC`, `PB-tTuple`, and Docker Execution**
   - `Dockerfile`: Reproducible Ubuntu 22.04 build compiling official NIST `SP800-90B_EntropyAssessment` tag `v1.1.8` (`ea_non_iid`, `ea_iid`) alongside `g++ -O3 -std=c++17` and OpenSSL `libcrypto`.
   - `v5_suite.cpp`, `v6_supp.cpp`: C++17 implementations of 64-bit domain-separated SHA-256 CTR stream generation, `CAMC`, `PB-tTuple` (`i_max = 24`), and stationary/fixed-phase periodic test harnesses.
   - `run_v5_docker.sh` .. `run_v8_docker.sh`, `run_fifo_j6.sh`, `make_v5_jobs.py` .. `make_v8_jobs.py`: Batch execution scripts for all 3,292 `ea_non_iid` v1.1.8 runs.
   - `bench_ea_cpp.sh`, `bench_runtime_jcen.sh`: Single-threaded C++ runtime benchmarks (`Section 4.3`).
   - `test_joint_ttuple_v6.py`, `analyze_and_plot_v5.py`, `analyze_and_plot_v7.py`, `analyze_and_plot_v8.py`, `regen_fig1_only.py`: Statistical calibration (`Beran` balanced common marginal-quantile rules `Sc`, `Q10`, `Q11`), Pólya–Aeppli stopping-domain audit (`35 <= C_t <= 68`), and Figure 1–Figure 4 generation.
   - `prep_xsmb_v5.py`, `prep_xsmb_order_sens.py`: Archival multi-channel sequence preparation and order-sensitivity checks (**Appendix A**).

3. **`data_and_eval/` — Archived OS-RNG Streams, Per-Seed Evaluation Tables, and Audit Logs**
   - `osrng100_packed.bin` & `osrng100_sha256.txt`: Frozen binary archive of 100 `/dev/urandom` streams at `L = 2,025,216` bits (`SHA-256: b6c61ff0a5e123ba9c26241f2173e1ca16b1a1e2c735cbbbce75ef732d026143`).
   - `all_v5_eval.csv` .. `all_v8_eval.csv`, `v6_mc500_pb.csv`: Per-seed evaluation outputs across the 3,292 runs.
   - `v7_ttuple_terminal_audit.csv`: Direct 1,600-stream `SAalgs32` suffix-array stopping-order audit (`Section 4.1`).
   - `v6_ttuple_bench.txt`: Recorded single-threaded benchmark log.
   - `xsmb_2005_2026.csv` & `arbitration_final.json`: Reconciled 7,884-draw archival dataset and arbitration log (**Appendix A**).

4. **`figures/` — Publication Figures**
   - `fig1_encoding_penalty.{pdf,png}` .. `fig4_xsmb_case_study.{pdf,png}`.

---

## Quick Verification Commands

```bash
# 1. Verify SHA-256 digest of the 100 archived /dev/urandom streams:
sha256sum data_and_eval/osrng100_packed.bin
cat data_and_eval/osrng100_sha256.txt

# 2. Re-run the outward-rounded mpmath.iv certificate for all 424 pairs in Corollary 1.1:
NIST90B_WORK=./certificates python3 certificates/certify_424_corollary.py

# 3. Recompute exact Q_P(a), c_4(a), truncation bound |R_{c4,6000}| < 4e-35, and Table 7:
python3 certificates/compute_c4_series.py

# 4. Build the official NIST SP 800-90B v1.1.8 Docker environment:
docker build -t nist90b-repro .
```

## License

Released under the MIT License (`LICENSE`).
