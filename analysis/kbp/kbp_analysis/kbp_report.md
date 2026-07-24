
# KBP Analysis Report
Generated: 2025-08-13 19:19:32

## Versions & Metadata
| Key | Value |
|---|---|
| KBP Builder Version | kbp_v1.4 |
| Structures Used | 9528 |

## KL Divergence Sign Checks
| Family | Dimension | ⟨U⟩_obs (Expected ≤ 0) | ⟨U⟩_ref (Expected ≥ 0) |
|---|---|---:|---:|
| cation_pi | distance | **-0.6380** | **5.3073** |
| disulfide | chi1_cys1 | **-1.1952** | **2.1411** |
| disulfide | chi1_cys2 | **-1.2270** | **2.1454** |
| disulfide | chi_ss | **-1.3642** | **2.8957** |
| hbond | angle | **-1.0544** | **1.4386** |
| hbond | distance | **-0.9571** | **3.5726** |
| pi_pi | angle | **-0.4943** | **3.6410** |
| pi_pi | distance | **-0.5034** | **4.0854** |
| salt_bridge | distance | **-1.6831** | **11.1936** |
| vdw | rred | **-0.6218** | **2.2795** |

## Energy Profile Summary
| family      | dim       |   n_bins |   pct_attractive |      U_min |    U_max |    N_obs |
|:------------|:----------|---------:|-----------------:|-----------:|---------:|---------:|
| cation_pi   | distance  |       20 |          40      |  -0.824892 | 12.3096  |  8989630 |
| disulfide   | chi1_cys1 |       36 |          27.7778 |  -2.17752  |  4.84178 |     4525 |
| disulfide   | chi1_cys2 |       36 |          25      |  -2.26483  |  4.84178 |     4525 |
| disulfide   | chi_ss    |       36 |          22.2222 |  -2.1052   |  4.84178 |     4525 |
| hbond       | angle     |       18 |          44.4444 |  -2.2456   |  4.12922 |  3993385 |
| hbond       | distance  |       20 |          45      |  -1.27116  | 11.7619  |  3993179 |
| pi_pi       | angle     |       18 |          66.6667 |  -1.51533  | 10.8302  |  3538421 |
| pi_pi       | distance  |       16 |          68.75   |  -0.771335 | 11.2683  |  3537021 |
| salt_bridge | distance  |       45 |          55.5556 |  -6.04724  | 15.0964  | 64485428 |
| vdw         | rred      |       28 |          78.5714 | -10.2901   |  9.2681  | 93267001 |
## Shuffle Control Summary
- **Overall Win Rate (Native < Shuffled): 100.00%** (37353 data points)
| Family | Win Rate |
|---|---:|
| cation_pi | 100.00% |
| pi_pi | 100.00% |
| salt_bridge | 100.00% |
| vdw | 100.00% |

## Cross-Validation Summary
- Median held-out scores (`⟨U⟩_obs`) across all folds. All should be negative.
| Family | Dimension | Median ⟨U⟩_obs |
|---|---|---:|
| salt_bridge | distance | **-1.6815** |
| disulfide | chi_ss | **-1.5045** |
| disulfide | chi1_cys1 | **-1.3253** |
| disulfide | chi1_cys2 | **-1.3067** |
| hbond | angle | **-1.0695** |
| hbond | distance | **-0.9628** |
| cation_pi | distance | **-0.6399** |
| vdw | rred | **-0.6205** |
| pi_pi | distance | **-0.5030** |
| pi_pi | angle | **-0.4636** |

## Pseudocount Sensitivity Summary
- Minimum Spearman correlation across all tests: **0.9895** (robustness of bin ranking)
- Maximum sign flips across all tests: **0** (robustness of attractive/repulsive character)

## Consistency Checks
- **Rigid-Body Invariance:** Sum of absolute differences in counts = **2**
- **Symmetry Mismatches:** 237,373 / 44,853,958 = **nan%**
