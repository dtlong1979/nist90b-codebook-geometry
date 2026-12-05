# Binary Encoding and Phase Pooling in NIST SP 800-90B: Effects on SHA-256 Sample Budgets

This repository provides the supplementary data tables, reproduction code, and standalone CPU-jitter demonstration accompanying the manuscript *Binary Encoding and Phase Pooling in NIST SP 800-90B: Effects on SHA-256 Sample Budgets*.

## Repository Layout

- data/Supplementary_S1_Data_Tables.xlsx: Consolidated numerical tables matching Tables I–VI, Corollary 1.1 interval certificates (all 424 pairs), and Section V-E measurements.
- Dockerfile: Container build for the unmodified NIST SP 800-90B v1.1.8 reference binaries (ea_non_iid and ea_conditioning).
- src/pb_chernoff_and_baselines.cpp: C++17 implementation of the PB-Chernoff phase screen and baseline estimators (Kim-Renyi2, Woo-GenLRS) used for Tables I, II, III, and VI.
- src/collect_jent_d2.cpp: User-space RDTSCP second-order cycle-difference collector used in Section V-E.
- scripts/certify_424_corollary.py: 35-digit outward-rounded mpmath.iv interval certificate for Corollary 1.1 and exact Table I / Table II limits.
- scripts/audit_sha256_conditioner.py: SHA-256 sample and 512-bit block budget audit (ea_conditioning, Modes A–D, Table IV).
- scripts/audit_software_provisioning_and_health.py: Section V-E timing, X25519/Ed25519 key-object construction, and offline SP 800-90B RCT/APT replay.
- demo/: Standalone software demonstration (python demo/run_demo.py) that runs on a standard desktop or laptop without FPGA hardware or Docker.

## Environment Setup (Unmodified NIST SP 800-90B v1.1.8)

`ash
docker build -t nist90b:v118 .
`

Inside the container, unmodified NIST v1.1.8 binaries are located at:
- /SP800-90B_EntropyAssessment/cpp/ea_non_iid
- /SP800-90B_EntropyAssessment/cpp/ea_conditioning

## Reproducing the Results

1. **Theorem 1, Table II, and Corollary 1.1 (424 pairs):**
   `ash
   python3 scripts/certify_424_corollary.py
   `
2. **PB-Chernoff screen and periodic sweeps (Tables III and VI):**
   `ash
   g++ -O3 -std=c++17 src/pb_chernoff_and_baselines.cpp -ldivsufsort -o pb_eval
   ./pb_eval selftest
   ./pb_eval periodic_sweep 5 0.10 30 2025216
   `
3. **SHA-256 sample budgets on public FPGA datasets (Table IV):**
   `ash
   python3 scripts/audit_sha256_conditioner.py --ext-dir ./hw_ext --out table4_audit.json
   `
   Public FPGA hardware traces are archived on Zenodo (DOIs 10.5281/zenodo.154484, 10.5281/zenodo.154524, and 10.5281/zenodo.1287612).
4. **Software CPU-jitter benchmark and offline RCT/APT replay (Section V-E):**
   `ash
   g++ -O2 -std=c++17 -pthread src/collect_jent_d2.cpp -o collect_jent_d2
   ./collect_jent_d2 64 2 jent_d2_idle.bin 0
   python3 scripts/audit_software_provisioning_and_health.py --trace jent_d2_idle.bin
   `
5. **Quick standalone demo (< 10 seconds, no external hardware):**
   `ash
   python3 demo/run_demo.py
   `
