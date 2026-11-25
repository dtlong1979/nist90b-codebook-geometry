# V7 Complete Mathematical, Statistical & Experimental Audit Report

## 0. Corollary 1.1 Rigorous 424-Pair Interval Certificate & Proposition 1 Boundary Check
  Certified pairs: 424/424 | all_disjoint=True | min_gap=1.36418546e-04 at (w=8, k=130)

## 1. t-Tuple Terminal-Order Audit & Polya-Aeppli vs Poisson Clustering Metrics (1,600 IID streams)
  Terminal-order exact match across ALL 1600 IID streams: 1600/1600 (100.00%), max |h_exact - h_term| = 0.00000000e+00
  L= 500000 (N=100): Emp=0.92961+/-0.01052 | Stops emp={14: 0.77, 15: 0.23} vs PA={14: 0.6962, 15: 0.3036, 16: 0.0002} vs Pois={14: 0.712, 15: 0.288} | 90%-cov PA=93.0% Pois=93.0%
  L= 700000 (N=100): Emp=0.92821+/-0.00434 | Stops emp={15: 1.0} vs PA={15: 0.998, 16: 0.002} vs Pois={15: 0.9998, 16: 0.0002} | 90%-cov PA=75.0% Pois=75.0%
  L= 900000 (N=100): Emp=0.93140+/-0.00987 | Stops emp={15: 0.84, 16: 0.16} vs PA={15: 0.9201, 16: 0.0798} vs Pois={15: 0.9295, 16: 0.0705} | 90%-cov PA=81.0% Pois=81.0%
  L=1000000 (N=100): Emp=0.92836+/-0.01055 | Stops emp={15: 0.5, 16: 0.5} vs PA={15: 0.4956, 16: 0.5042, 17: 0.0002} vs Pois={15: 0.5068, 16: 0.4932} | 90%-cov PA=83.0% Pois=68.0%
  L=1200000 (N=100): Emp=0.92797+/-0.00406 | Stops emp={16: 1.0} vs PA={16: 0.9994, 17: 0.0006} vs Pois={16: 1.0} | 90%-cov PA=81.0% Pois=81.0%
  L=1500000 (N=100): Emp=0.93390+/-0.00350 | Stops emp={16: 1.0} vs PA={16: 0.995, 17: 0.005} vs Pois={16: 0.9978, 17: 0.0022} | 90%-cov PA=91.0% Pois=86.0% | P(0^17>=35): emp=0/100 (0.0%), PA=0.14%, Pois=0.000% | P(0^16 1>=35): emp=0/100
  L=1800000 (N=100): Emp=0.93577+/-0.00871 | Stops emp={16: 0.86, 17: 0.14} vs PA={16: 0.8552, 17: 0.1447} vs Pois={16: 0.8639, 17: 0.1361} | 90%-cov PA=94.0% Pois=94.0% | P(0^17>=35): emp=0/100 (0.0%), PA=0.45%, Pois=0.000% | P(0^16 1>=35): emp=0/100
  L=2025216 (N=500): Emp=0.92862+/-0.00735 | Stops emp={16: 0.186, 17: 0.814} vs PA={16: 0.1689, 17: 0.8309, 18: 0.0002} vs Pois={16: 0.1731, 17: 0.8269} | 90%-cov PA=89.6% Pois=79.8% | P(0^17>=35): emp=3/500 (0.6%), PA=0.95%, Pois=0.001% | P(0^16 1>=35): emp=0/500
  L=2500000 (N=100): Emp=0.93255+/-0.00350 | Stops emp={17: 1.0} vs PA={17: 0.9991, 18: 0.0009} vs Pois={17: 1.0} | 90%-cov PA=94.0% Pois=94.0% | P(0^17>=35): emp=2/100 (2.0%), PA=3.35%, Pois=0.068% | P(0^16 1>=35): emp=0/100
  L=3000000 (N=100): Emp=0.93690+/-0.00411 | Stops emp={17: 0.99, 18: 0.01} vs PA={17: 0.9927, 18: 0.0072} vs Pois={17: 0.9956, 18: 0.0044} | 90%-cov PA=83.0% Pois=83.0% | P(0^17>=35): emp=9/100 (9.0%), PA=8.98%, Pois=1.105% | P(0^16 1>=35): emp=0/100
  L=3600000 (N=100): Emp=0.93759+/-0.00820 | Stops emp={17: 0.8, 18: 0.2} vs PA={17: 0.7388, 18: 0.2611} vs Pois={17: 0.7463, 18: 0.2537} | 90%-cov PA=96.0% Pois=96.0% | P(0^17>=35): emp=25/100 (25.0%), PA=20.95%, Pois=9.325% | P(0^16 1>=35): emp=6/100
  L=4000000 (N=100): Emp=0.92971+/-0.00468 | Stops emp={17: 0.06, 18: 0.94} vs PA={17: 0.0645, 18: 0.9353, 19: 0.0002} vs Pois={17: 0.0659, 18: 0.9341} | 90%-cov PA=93.0% Pois=93.0% | P(0^17>=35): emp=31/100 (31.0%), PA=31.64%, Pois=23.096% | P(0^16 1>=35): emp=18/100
  Across 12 lengths (N=100/500): Mean |Emp - JointPA| = 0.000661 vs JointPois = 0.000580
  Stopping-order TVD mean: JointPA = 0.0214 vs JointPois = 0.0199 | Mean 90% coverage: PA = 87.80% vs Pois = 85.32%

## 2. Clean-Split Joint Calibration (M_cal=500 -> M_hold=500 + Archived M_OS=100 osrng100_packed.bin)
  Archived osrng100_packed.bin SHA-256: b6c61ff0a5e123ba9c26241f2173e1ca16b1a1e2c735cbbbce75ef732d026143
  Proposition 1 boundary point-mass check (Compression == 1.0): M_cal=1/500 (0.20%), M_hold=1/500 (0.20%)
  M_cal=500  SHA-256 CTR H_I: 0.873551 +/- 0.021645, 95%=[0.837064, 0.918505]
  M_hold=500 SHA-256 CTR H_I: 0.871343 +/- 0.022272, 95%=[0.836368, 0.916355] (KS D=0.0520, p=0.5089)
  M_OS=100   Archived OS-RNG H_I: 0.871376 +/- 0.021668, min-max=[0.834720, 0.928125], 95%=[0.837959, 0.922540] (KS D=0.0900, p=0.4915; MW p=0.2587)
  PB-tTuple on Archived M_OS=100: 0.952550 +/- 0.007831 [0.935094, 0.960655]
  Rule 1: Scalar H_I: In-sample=24/500 (4.80%) | Holdout=22/500 (4.40%, CP [2.78%, 6.59%]) | Archived OS-RNG=3/100 (3.0%, CP [0.62%, 8.52%])
  Rule 2: 10-Est Common-Quantile (q10*=0.601%): In-sample=23/500 (4.60%) | Holdout=22/500 (4.40%, CP [2.78%, 6.59%]) | Archived OS-RNG=3/100 (3.0%, CP [0.62%, 8.52%])
  Rule 3: Joint 11-Est Common-Quantile (q11*=0.601%): In-sample=25/500 (5.00%) | Holdout=28/500 (5.60%, CP [3.75%, 7.99%]) | Archived OS-RNG=4/100 (4.0%, CP [1.10%, 9.93%])

## 3. Binary Defect Suite + Negative-Delta_mu & Strictly Stationary Random-Phase Periodic Models (N=30, L=2,025,216)
  bern_505       | h_rate=0.9856 (h_min=0.9856) | H_I=0.8724+/-0.0247 (over=0/30, max+=0.0000) | EstMeans>h=3/10 (Comp=0.8738, tT=0.9255, Lag=0.9958) | PB=0.9427+/-0.0087 (over=0/30) | Sc=2/30, Q11=30/30
  bern_510       | h_rate=0.9714 (h_min=0.9714) | H_I=0.8586+/-0.0214 (over=0/30, max+=0.0000) | EstMeans>h=3/10 (Comp=0.8586, tT=0.9221, Lag=0.9951) | PB=0.9327+/-0.0032 (over=0/30) | Sc=7/30, Q11=30/30
  bern_520       | h_rate=0.9434 (h_min=0.9434) | H_I=0.8160+/-0.0127 (over=0/30, max+=0.0000) | EstMeans>h=3/10 (Comp=0.8160, tT=0.9108, Lag=0.9951) | PB=0.9123+/-0.0033 (over=0/30) | Sc=29/30, Q11=30/30
  bern_550       | h_rate=0.8625 (h_min=0.8625) | H_I=0.6875+/-0.0047 (over=0/30, max+=0.0000) | EstMeans>h=2/10 (Comp=0.6875, tT=0.8472, Lag=0.9831) | PB=0.8335+/-0.0035 (over=0/30) | Sc=30/30, Q11=30/30
  markov_510     | h_rate=0.9714 (h_min=0.9714) | H_I=0.7962+/-0.0048 (over=0/30, max+=0.0000) | EstMeans>h=3/10 (Comp=0.8620, tT=0.9227, Lag=0.9690) | PB=0.9331+/-0.0029 (over=0/30) | Sc=30/30, Q11=30/30
  markov_520     | h_rate=0.9434 (h_min=0.9434) | H_I=0.7280+/-0.0033 (over=0/30, max+=0.0000) | EstMeans>h=3/10 (Comp=0.8242, tT=0.9119, Lag=0.9409) | PB=0.9150+/-0.0035 (over=0/30) | Sc=30/30, Q11=30/30
  markov_550     | h_rate=0.8625 (h_min=0.8625) | H_I=0.5987+/-0.0019 (over=0/30, max+=0.0000) | EstMeans>h=4/10 (Comp=0.7045, tT=0.8489, Lag=0.8601) | PB=0.8452+/-0.0059 (over=0/30) | Sc=30/30, Q11=30/30
  drift_020      | h_rate=0.9715 (h_min=0.9434) | H_I=0.8544+/-0.0207 (over=0/30, max+=0.0000) | EstMeans>h=7/10 (Comp=0.8544, tT=0.9282, Lag=0.9950) | PB=0.9516+/-0.0090 (over=0/30) | Sc=9/30, Q11=5/30
  drift_050      | h_rate=0.9302 (h_min=0.8625) | H_I=0.7780+/-0.0095 (over=0/30, max+=0.0000) | EstMeans>h=6/10 (Comp=0.7780, tT=0.9254, Lag=0.9928) | PB=0.9397+/-0.0068 (over=30/30) | Sc=30/30, Q11=30/30
  slot3_530      | h_rate=0.9720 (h_min=0.9159, mu-F0=-0.004948) | H_I=0.8302+/-0.0178 (over=0/30, max+=0.0000) | EstMeans>h=3/10 (Comp=0.8302, tT=0.9219, Lag=0.9954) | PB=0.9319+/-0.0029 (over=0/30) | Sc=24/30, Q11=30/30
  slot3_560      | h_rate=0.9455 (h_min=0.8365, mu-F0=-0.019828) | H_I=0.7514+/-0.0089 (over=0/30, max+=0.0000) | EstMeans>h=2/10 (Comp=0.7514, tT=0.9129, Lag=0.9908) | PB=0.9113+/-0.0024 (over=0/30) | Sc=30/30, Q11=30/30
  zslot3_030     | h_rate=0.9440 (h_min=0.9159, mu-F0=-0.009896) | H_I=0.7962+/-0.0132 (over=0/30, max+=0.0000) | EstMeans>h=8/10 (Comp=0.7962, tT=0.9281, Lag=0.9941) | PB=0.9145+/-0.0025 (over=0/30) | Sc=30/30, Q11=30/30
  zslot3_060     | h_rate=0.8910 (h_min=0.8365, mu-F0=-0.039639) | H_I=0.6912+/-0.0055 (over=0/30, max+=0.0000) | EstMeans>h=9/10 (Comp=0.6912, tT=0.9194, Lag=0.9839) | PB=0.8659+/-0.0033 (over=0/30) | Sc=30/30, Q11=30/30
  p5_1p15        | h_rate=0.8486 (h_min=0.6215, mu-F0=+0.004617) | H_I=0.8790+/-0.0228 (over=29/30, max+=0.0476) | EstMeans>h=10/10 (Comp=0.9590, tT=0.8853, Lag=0.9457) | PB=0.8179+/-0.0017 (over=0/30) | Sc=1/30, Q11=30/30
  p5_2p10        | h_rate=0.7896 (h_min=0.7370, mu-F0=+0.002990) | H_I=0.8666+/-0.0045 (over=30/30, max+=0.0847) | EstMeans>h=10/10 (Comp=0.9287, tT=0.8666, Lag=0.9521) | PB=0.7689+/-0.0030 (over=0/30) | Sc=0/30, Q11=30/30
  p5_2p15        | h_rate=0.6972 (h_min=0.6215, mu-F0=-0.002852) | H_I=0.7790+/-0.0064 (over=30/30, max+=0.0962) | EstMeans>h=10/10 (Comp=0.8428, tT=0.7791, Lag=0.8975) | PB=0.6826+/-0.0017 (over=0/30) | Sc=30/30, Q11=30/30
  p7_1p18        | h_rate=0.8733 (h_min=0.5564, mu-F0=+0.006013) | H_I=0.9029+/-0.0062 (over=30/30, max+=0.0374) | EstMeans>h=10/10 (Comp=0.9856, tT=0.9031, Lag=0.9447) | PB=0.8570+/-0.0012 (over=0/30) | Sc=0/30, Q11=30/30
  p7_3p10        | h_rate=0.7745 (h_min=0.7370, mu-F0=+0.003385) | H_I=0.8604+/-0.0174 (over=29/30, max+=0.0997) | EstMeans>h=10/10 (Comp=0.9273, tT=0.8635, Lag=0.9492) | PB=0.7646+/-0.0015 (over=0/30) | Sc=1/30, Q11=30/30
  p7_3p15        | h_rate=0.6756 (h_min=0.6215, mu-F0=-0.002375) | H_I=0.7739+/-0.0083 (over=30/30, max+=0.1127) | EstMeans>h=10/10 (Comp=0.8457, tT=0.7748, Lag=0.8904) | PB=0.6681+/-0.0015 (over=0/30) | Sc=30/30, Q11=30/30
  p7_3c10        | h_rate=0.7745 (h_min=0.7370, mu-F0=-0.000540) | H_I=0.8105+/-0.0043 (over=30/30, max+=0.0447) | EstMeans>h=10/10 (Comp=0.8617, tT=0.8683, Lag=0.9477) | PB=0.7645+/-0.0018 (over=0/30) | Sc=30/30, Q11=30/30
  stat_p5_1p15   | h_rate=0.8486 (h_min=0.6215, mu-F0=+0.004617) | H_I=0.8845+/-0.0087 (over=30/30, max+=0.0493) | EstMeans>h=10/10 (Comp=0.9593, tT=0.8854, Lag=0.9467) | PB=0.8167+/-0.0022 (over=0/30) | Sc=0/30, Q11=30/30
  stat_p5_2p10   | h_rate=0.7896 (h_min=0.7370, mu-F0=+0.002990) | H_I=0.8640+/-0.0061 (over=30/30, max+=0.0825) | EstMeans>h=10/10 (Comp=0.9263, tT=0.8640, Lag=0.9522) | PB=0.7686+/-0.0031 (over=0/30) | Sc=0/30, Q11=30/30
  stat_p5_2p15   | h_rate=0.6972 (h_min=0.6215, mu-F0=-0.002852) | H_I=0.7791+/-0.0077 (over=30/30, max+=0.0989) | EstMeans>h=10/10 (Comp=0.8483, tT=0.7791, Lag=0.8973) | PB=0.6822+/-0.0025 (over=0/30) | Sc=30/30, Q11=30/30
  stat_p7_1p18   | h_rate=0.8733 (h_min=0.5564, mu-F0=+0.006013) | H_I=0.9014+/-0.0106 (over=29/30, max+=0.0374) | EstMeans>h=10/10 (Comp=0.9827, tT=0.9038, Lag=0.9429) | PB=0.8566+/-0.0015 (over=0/30) | Sc=0/30, Q11=30/30
  stat_p7_3p10   | h_rate=0.7745 (h_min=0.7370, mu-F0=+0.003385) | H_I=0.8623+/-0.0078 (over=30/30, max+=0.1123) | EstMeans>h=10/10 (Comp=0.9343, tT=0.8631, Lag=0.9491) | PB=0.7647+/-0.0023 (over=0/30) | Sc=0/30, Q11=30/30
  stat_p7_3p15   | h_rate=0.6756 (h_min=0.6215, mu-F0=-0.002375) | H_I=0.7731+/-0.0066 (over=30/30, max+=0.1092) | EstMeans>h=10/10 (Comp=0.8452, tT=0.7732, Lag=0.8907) | PB=0.6678+/-0.0016 (over=0/30) | Sc=30/30, Q11=30/30
  stat_p7_3c10   | h_rate=0.7745 (h_min=0.7370, mu-F0=-0.000540) | H_I=0.8113+/-0.0057 (over=30/30, max+=0.0509) | EstMeans>h=10/10 (Comp=0.8562, tT=0.8679, Lag=0.9491) | PB=0.7650+/-0.0019 (over=0/30) | Sc=30/30, Q11=30/30

### 3b. Multi-Bit Symbol Packing Controls (Aligned w=P vs Misaligned w!=P, N=10 seeds)
  pack_w3_zslot3     (w=3, True w*h_rate=2.6730): H_I=2.0753+/-0.0125 (over=0/10) | MCV_sym=2.6600 | tTuple_sym=2.5983 | H_orig=2.5940 | 3*H_bs=2.0753 | PB_sym=2.6028 | 3*PB_bit=2.5999
  pack_w5_p5_2p10    (w=5, True w*h_rate=3.9479): H_I=3.8618+/-0.0304 (over=0/10) | MCV_sym=3.9215 | tTuple_sym=3.8618 | H_orig=3.8618 | 5*H_bs=4.3260 | PB_sym=3.8579 | 5*PB_bit=3.8531
  pack_w3_p5_2p10    (w=3, True w*h_rate=2.3687): H_I=2.5991+/-0.0229 (over=10/10) | MCV_sym=2.9081 | tTuple_sym=2.6542 | H_orig=2.6542 | 3*H_bs=2.5991 | PB_sym=2.7404 | 3*PB_bit=2.3098

## 4. XSMB Case Study: Order Sensitivity & Two-Era Difference Test
  Order sensitivity xsmb_alt11_mn_nat   : Std_HI=1.4110 (d=+0.0000) | H_orig=3.1833 (MCV=3.3034, tT=3.1833) | CAMC_sym=3.0204 | CAMC_HI=3.0204 (d=+0.0002) | PB_sym=3.1625
  Order sensitivity xsmb_allsorted_nat  : Std_HI=1.4154 (d=+0.0044) | H_orig=3.0243 (MCV=3.3034, tT=3.1658) | CAMC_sym=3.3219 | CAMC_HI=3.0243 (d=+0.0041) | PB_sym=3.1495
  Two-era difference D = H_pre - H_post = +0.2363 vs 900-pair ref: mean=+0.0375+/-0.1275, 95% Type-7=[-0.2140, +0.2765], two-sided p=0.1256
