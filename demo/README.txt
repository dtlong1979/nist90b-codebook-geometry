STANDALONE SOFTWARE DEMO: CPU TIMING-JITTER COLLECTION & PB-CHERNOFF SCREEN
============================================================================

This standalone demonstration runs on any standard laptop or desktop computer
without external FPGA hardware or Docker containers.

REQUIREMENTS
------------
- Python 3.9+ (standard library + numpy; optional `cryptography` for X25519/Ed25519)
- Optional C++17 compiler (`g++` or `clang++` on x86_64) to harvest live `RDTSCP`
  second-order cycle differences; falls back automatically to high-resolution
  Python execution-timing differences if no C++ compiler is in PATH.

QUICK RUN (< 10 SECONDS)
------------------------
  python run_demo.py

WHAT THE DEMO SHOWS LIVE
------------------------
Part 1 - Input Bijective Lookup (`lut8[x]` vs. `6-bit reg6` and `raw8`):
  Harvests live processor execution-timing jitter, compares raw ones-density and
  Maurer 6-bit block return-time statistics X_bar across `reg6`, `raw8`, and the
  closed-form 256-byte bijective lookup table `lut8[x]`, and constructs SHA-256
  256-bit conditioned outputs (plus X25519 & Ed25519 private-key objects when
  `cryptography` is installed).

Part 2 - Output Phase-Binned Screen (`PB-Chernoff` vs. Offline SP 800-90B `RCT` & `APT`):
  Generates balanced periodic crosstalk streams at P = 11 (delta = 0.10 and
  delta = 0.15), replays SP 800-90B Sec. 4.4 `RCT` and `APT` (W = 1024, alpha = 2^-20)
  health checks offline (showing 0 alarms), and runs the `PB-Chernoff` phase screen
  to move the model-reference input product above the 320-bit SHA-256 target.
