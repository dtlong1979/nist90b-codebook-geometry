# Block and Phase Alignment Mismatch in NIST SP 800-90B Dual Min-Entropy Assessment

**Author:** Tuan Long Dinh (Faculty of Information Technology, Hanoi Open University, Vietnam · ORCID: [0009-0005-0752-8531](https://orcid.org/0009-0005-0752-8531))

Self-contained reproducibility repository accompanying the manuscript *"Block and Phase Alignment Mismatch in NIST SP 800-90B Dual Min-Entropy Assessment: Boolean Codebook Geometry, Periodic Blind Spots, and a Phase-Disjoint Wrapper"* (**Tables 1–6** and **Appendix A.1–A.4**).

---

## Repository Structure

1. **`certificates/` — Arbitrary-Precision Interval-Arithmetic & Series Certificates (Appendix A.1)**
   - `corollary1_424_certificate.json`: Outward-rounded interval-arithmetic certificate (`mpmath.iv`, `dps = 35`) across all `424` pairs `(w, k)` with `w in {4, 5, 7, 8}` and `2 <= k <= 2^w - 1` (**Corollary 1.1**, minimum codebook separation gap `0.000108` at `(w = 8, k = 130)` and `0.000543` at `(w = 8, k = 255)`), plus `k255_uniform_comparison` certifying `mu_inf(C_nat) - F(1/64) in [0.00024953519, 0.00024953522] > 0` (**Proposition 1(b)**).
   - `certify_424_corollary.py`: Standalone regeneration script using 64-bit integer dynamic programming (`msym = 6 // gcd(w, 6)`, `T = w // gcd(w, 6)`) and Jensen concavity tail bounds inside `mpmath.iv`.
   - `compute_c4_series.py`: Truncated polynomial survival recursion in `R[delta]/(delta^5)` (`mpmath`, `dps = 50`, `d_max = 6000`) verifying **Proposition 2(1)** (`c_2 = +0.6563, +0.7135, +0.6295, +0.5900` across `P in {5, 7, 11, 13}`, and numerical sign-change point `delta_0 = 0.1368` on two-pair `P = 5`).
   - `all_8008_codebooks.json`, `v5_theory.json`: Complete catalog of all `C(16, 10) = 8,008` 4-bit decimal subsets and theoretical superblock constants (`Theorem 1`).

2. **`code/` & `Dockerfile` — C++17 Harness, SOTA Baselines (`Kim-Rényi2`, `Woo-GenLRS`), Non-Sequential `PB-tTuple` (`i <= 18`), and Plotting**
   - `Dockerfile`: Reproducible container building all official NIST `SP800-90B_EntropyAssessment` tag `v1.1.8` targets (`ea_iid`, `ea_non_iid`, `ea_conditioning`, `ea_restart`, `ea_transpose`) with `libmpfr-dev`, `libgmp-dev`, `libdivsufsort-dev`, `libbz2-dev`, `libjsoncpp-dev`, and `libssl-dev` alongside `g++ -O3 -fopenmp -std=c++17`.
   - `v11_killshots.cpp` & `v11_r2_supp.cpp`: Reference implementations of `Kim-Rényi2` (Kim, Guyot & Kim, *IEEE TIFS* 2021), `Woo-GenLRS` (`alpha = 2, 6`; Woo et al., *IEEE TIFS* 2023), offline diagnostic `CAMC`, and the **non-sequential phase-disjoint wrapper `run_pb_nonseq` (`i in {1..18}`, `K^i <= 2^18`, without premature `break`)** under both `Q(L)` and parameter-free `PB-Chernoff` gates (**Tables 1–5**, **Appendix A.3–A.4**).
   - `run_v11_docker.sh`, `run_v11_r2_docker.sh`, `run_v11_2_docker.sh`: Automated Docker execution scripts for SOTA reproduction, `Cal-500` grid audit, `w = 4` width-widening embeddings (`k in {3, 5, 6}`), and stationary periodic horizon sweeps (`P in {3, 5, 7, 8, 11, 13, 17}`).
   - `analyze_v11_results.py`, `fix_emb_camc.py`, `plot_v11_figures.py`: Deterministic aggregation producing `data_and_eval/v11_metrics_summary.json` (**Tables 1–5** and **Table A.1**) and `174 mm` (`sn-jnl` print width) **Figures 1–4**.
   - Legacy `v5_suite.cpp` / `v6_supp.cpp` are retained in `code/` for historical archive compatibility.

3. **`data_and_eval/` — Evaluation Outputs, SOTA Reproduction Logs, and Archived Datasets**
   - `all_v11_eval.csv`, `all_v11_r2_eval.csv`, `v11_metrics_summary.json`: Complete per-stream evaluation outputs and aggregated metrics for **Tables 1–5** and **Table A.1**.
   - `sota_repro_and_bench.json` & `cal500_grid_audit.txt`: Kim (2021) Table IV & Woo (2023) Sec. V reproduction logs, single-threaded C++ timing (`12th Gen Intel Core i7-12700`, `g++ 15.2.0 -O3 -std=c++17`), and 12-point `Cal-500` threshold grid audit (**Section 4.3**, **Appendix A.3**).
   - `osrng100_packed.bin` & `osrng100_sha256.txt`: Archived 100 `/dev/urandom` streams (`L = 2,025,216` bits).
   - `v7_ttuple_terminal_audit.csv`: 1,600-stream `SAalgs32` terminal stopping-count audit (**Lemma 1**, **Figure 2b**).
   - `xsmb_2005_2026.csv` & `arbitration_final.json`: Compiled 7,884-draw (`843,588` decimal digits, 2005–2026) auxiliary mechanical 10-ball dataset (**Section 5.4**, **Table 5**). Raw Xilinx Spartan-6 FPGA TRNG traces (`golden_reference.bin`, `data_under_attack.bin`) are publicly archived by Yang et al. at Zenodo (`https://doi.org/10.5281/zenodo.154484`).
   - `v11_5_conditioning_audit.json` & `v11_5_eval.csv` (generated/verified via `code/run_v11_5_conditioning_audit.py` with `ea_non_iid` + `ea_conditioning -v`): End-to-end vetted `SHA-256` conditioner sizing and `FIPS 140-3 IG D.K Resolution 19 Full Entropy` decision-flip audit (**Section 5.5**, **Table 6**) on independent Intel Cyclone IV/V DC-TRNG raw data (`https://doi.org/10.5281/zenodo.1287612`) and Xilinx Spartan-6 TERO multi-bit oscillation counts (`https://doi.org/10.5281/zenodo.154524`).

4. **`figures/` — `174 mm` Publication Figures (Vector PDF + 600-DPI PNG)**
   - `fig1_codebook_geometry.{pdf,png}` .. `fig4_fpga_window_profiles.{pdf,png}`.

---

## Reproducing Tables 1–5 and Appendix A

```bash
# 1. Build the official NIST SP 800-90B v1.1.8 + C++17 OpenMP container:
docker build -t nist90b:built .

# 2. Run SOTA Table IV / Sec. V reproductions, non-sequential (i <= 18) invariance check,
#    w = 4 LUT embeddings (k = 3, 5, 6), and periodic horizon sweeps (P = 11, 13, 17):
docker run --rm -v "$PWD":/repo nist90b:built bash /repo/code/run_v11_r2_docker.sh
docker run --rm -v "$PWD":/repo nist90b:built bash /repo/code/run_v11_2_docker.sh

# 3. Re-verify the 424-pair & k = 255 outward-rounded mpmath.iv certificates:
NIST90B_WORK=./certificates python3 certificates/certify_424_corollary.py

# 4. Recompute series coefficients c_2, c_4 across P in {5, 7, 8, 11, 13} (Proposition 2):
python3 certificates/compute_c4_series.py

# 5. Regenerate v11_metrics_summary.json (Tables 1-5 & Table A.1) and 174 mm Figures 1-4 from clean clone:
python3 code/analyze_v11_results.py
python3 code/plot_v11_figures.py
```

## License

Released under the MIT License (`LICENSE`).
