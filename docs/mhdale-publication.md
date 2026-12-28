# MHD-ALE publication checks

The comparison has two questions. How does the fixed preset perform across the suite? Which settings improve a particular observable when we hold the problem and resolution fixed? We keep the first preset unchanged across its original campaign and report targeted trials separately. Selecting a different winner on every measured test would give MHD-ALE an advantage over codes that did not receive the same search.

## Eligibility

The [run audit](mhdale-paper-audit.csv) identifies the exact campaign, variant and grid. The original suite uses cell-average initialization. The two compressive waves and Tóth's tube use the limited projection. These 77 planned runs are distinct from the 46 projection comparisons and the subsequent tuning campaigns. Of 76 completions, 23 original runs and all five Tóth runs had nonpositive native specific internal energy. Seven of the 23 had no corresponding flag in saved fields. The original 512² current sheet did not finish. Only 48 runs pass the checks available at remap boundaries and output times. These checks cannot certify all intermediate stages.

We count a completion once, even if the physical checks exclude it from accuracy and cost. A run needs positive density and specific energy before and after each recorded remap, finite outputs and positive sampled pressure and density. Comparisons against a setup's own finest grid require an eligible pair. The suite preset supplies ten cost curves and reaches seven targets. It misses the three-quarter coverage requirement and has no aggregate rank. The 512² rotor is a single accepted point, so it cannot determine a convergence order.

## Settings by problem

Stock means a runtime option in the suite build with its documented fixes. Instrumented builds that only add diagnostics are identified separately. We exclude new limiting, fitting, viscosity-sensor and global transfer algorithms from suite rankings.

| Problem | Choice and limit of the evidence |
|---|---|
| Entropy | Limited projection, degree 4/3, distortion trigger at ratio 1.25. The 64² and 128² timing repeats support this choice. |
| Uniform KH | Limited projection, degree 2/1, viscosity off, physical CFL 0.5 and remap every ten steps for the matched comparison through 256². |
| Boosted and localized KH | Same smooth-flow preset through 128². The boost check is a frame comparison. The localized final error is still large. |
| Orszag–Tang | Retain viscosity. Twenty steps minimizes fixed-grid errors at 256². Distortion gives lower energy drift and lower estimated matched-error cost. |
| Aligned and rotated Brio–Wu | Degree 2/1 for aligned density per cost. Projection improves mean errors for the rotated tube but increases the peak normal-field discrepancy at 256². |
| Planar loop | Potential degree 4 for cost. Degree 10 minimizes the measured 64² translation error at substantially higher cost. |
| GEM | Potential degree 4 for the 128² mean field error. Degree 6 best preserves the flux difference through transfers but takes almost four times the degree-3 runtime. |
| Rotor | Quadratic specific energy with type-1 density bound passed the 64² and 128² checks. Do not substitute this for the failed suite points. |
| Blasts, current sheet and Tóth | No accepted stock sequence for ranking. The experimental Tóth correction controls global integrals only. |
| Fadeev | Report approach and rebound. Neither numerical reference supplies an exact merger rate. No additional parameter trial is required. |
| Compressive waves | Retain the archive for the fixed comparison. Use fluctuation errors for the separate CFL comparison. |

## Timing check

On uniform KH with viscosity off, use remap CFL 0.4 for the tested 64² and 128² cases. Keep physical CFL at 0.5. The [64²](mhdale-kh-remap-cost.csv) and [128²](mhdale-kh-remap-cost-128.csv) reverse-order repeats give speedups of 1.97 and 1.99 over 0.1. The 256² figure uses the measured remap CFL 0.1 control. The two speedups cannot be combined across resolutions.

## Reproduction

[KH measurements and ranks](mhdale-kh-publication.csv) · [128² pair checks](mhdale-kh-pairs.csv) · [Detailed tuning record](mhdale-tuning.md)

![Magnetic error in uniform KH at 256²](mhdale-kh-publication.png)

Run from the project root with Python 3.12 or newer, NumPy, SciPy and Matplotlib. The original archives are required to regenerate individual field errors. The publication plot can be rebuilt from the committed CSVs alone. The program checks agreement between the 30-output and five-output samples where they overlap. The five times are 0.6, 1.2, 1.8, 2.4 and 3.0. At each time sum the magnitudes of the magnetic vector differences and divide by the sum of the magnitudes of the restricted reference field, then average the five ratios. Both 4096² references are restricted as conserved variables. Times in the KH table are wall seconds on eight MPI ranks. The plotted fixed-grid ordering is independent of the suite model of cost on 128 CPU cores.

```sh
python scripts/ale_paper_audit.py
python scripts/ale_kh_pairs.py
python scripts/ale_kh_remap_cost.py 64
python scripts/ale_kh_remap_cost.py 128
python scripts/ale_kh_sparse.py
python scripts/ale_kh_grid_pressure.py
python scripts/ale_paper_kh.py
python scripts/test_diagnostics.py --data-only blast_2d_b0 blast_2d_b50 blast_2d_b100 current_sheet rotor
python scripts/work_precision.py
python scripts/figure1_reference.py
python scripts/figure2_tests.py
python scripts/reference_cost.py
python scripts/flow_reference_ranks.py
python scripts/reference_check_table.py
python scripts/manuscript_figures.py rate_accuracy accuracy_time work_precision work_precision_own mhdale
python scripts/check_ale_publication.py
```

The manuscript source is maintained separately. Its build uses `scripts/manuscript_numbers.py`, then `make check` in the manuscript directory and `scripts/build_main_figures.py` from the repository root. The benchmark page uses `scripts/build_benchmark.py`.
