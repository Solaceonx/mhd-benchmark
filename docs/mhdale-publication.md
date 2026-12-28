# MHD-ALE publication checks

The comparison has two questions. How does the fixed preset perform across the suite? Which settings improve a particular observable when we hold the problem and resolution fixed? We keep the first preset unchanged across its original campaign and report targeted trials separately. Selecting a different winner on every measured test would give MHD-ALE an advantage over codes that did not receive the same search.

## Eligibility

The [run audit](mhdale-paper-audit.csv) identifies the exact campaign, variant and grid. The original suite uses cell-average initialization. The two compressive waves and Tóth's tube use the limited projection. These 77 planned runs are distinct from the 46 projection comparisons and the subsequent tuning campaigns. Of 76 completions, 23 original runs and all five Tóth runs had nonpositive native specific internal energy. Seven of the 23 had no corresponding flag in saved fields. The original 512² current sheet did not finish. Only 48 runs pass the checks available at remap boundaries and output times. These checks cannot certify all intermediate stages.

We count a completion once, even if the physical checks exclude it from accuracy and cost. A run needs positive density and specific energy before and after each recorded remap, finite outputs and positive sampled pressure and density. Comparisons against a setup's own finest grid require an eligible pair. The suite preset supplies ten cost curves and reaches seven targets. It misses the three-quarter coverage requirement and has no aggregate rank. The 512² rotor is a single accepted point, so it cannot determine a convergence order.

## Independent validation of the remap schedules

The [validation set](mhdale-validation-progress.csv) covers six problems, three grids and three schedules with viscosity enabled. All 54 cases completed including one reused control. All 18 rotor and magnetized blast cases failed positivity checks. The other 36 passed. In the [paired shear measurements](mhdale-boost-validation.csv) at 256² and t = 3, the twenty-step schedule gave a boosted to unboosted magnetic energy ratio of 1.015 and a relative magnetic field difference of 0.639. This eight-rank comparison is separate from the repeat in Figure S7. Reproduce the checks with `scripts/ale_validation_progress.py` and `scripts/ale_boost_validation.py` using the retained validation archive with the reused control in the local control tree.

## Settings by problem

Stock means a runtime option in the suite build with its documented fixes. Instrumented builds that only add diagnostics are identified separately. We exclude new limiting, fitting, viscosity-sensor and global transfer algorithms from suite rankings.

| Problem | Choice and limit of the evidence |
|---|---|
| Entropy | Limited projection, degree 4/3, distortion trigger at ratio 1.25. The 64² and 128² timing repeats support this choice. |
| Uniform KH | Limited projection, degree 2/1, potential degree 3, viscosity off, physical CFL 0.5 and remap every ten steps for the matched comparison through 256². At 128², [halving CFL](mhdale-kh-step.csv) with that interval improved field accuracy but cost 33% more time and increased absolute energy drift. |
| Boosted and localized KH | Same smooth-flow preset through 128². The boost check is a frame comparison. The localized final error is still large. |
| Orszag–Tang | Retain viscosity. Twenty steps minimizes fixed-grid errors at 256². Distortion gives lower energy drift and lower estimated matched-error cost. |
| Aligned and rotated Brio–Wu | Degree 2/1 for aligned density per cost. Projection improves mean errors for the rotated tube but increases the peak normal-field discrepancy at 256². |
| Planar loop | Potential degree 4 without viscosity for the tested smooth translation through 128². Degree 10 minimizes the measured 64² translation error at substantially higher cost. |
| GEM | Potential degree 4 for the 128² mean field error. Degree 6 best preserves the flux difference through transfers but takes almost four times the degree-3 runtime. |
| Rotor | Use quadratic specific energy and the [type-3 density bound](mhdale-tuning.md#quadratic-rotor-density-bounds-through-256²). It kept the minimum checked density above 0.50 through 256² with a small density error penalty. The [experimental thermal limiter](mhdale-rotor-edges-resume.csv) passed at all three grids only when applied after both steps and transfers. Keep these results separate from the fixed suite. |
| Blasts, current sheet and Tóth | No accepted stock sequence for ranking. The [blast](mhdale-tuning.md#blast-with-global-transfer-constraints) and [Tóth](mhdale-toth-fine.csv) corrections control global integrals only. At 256² the experimental Tóth comparison favors linear specific energy and ten-step remaps for accuracy. |
| Fadeev | Report approach and rebound. Neither numerical reference supplies an exact merger rate. No additional parameter trial is required. |
| Compressive waves | For accuracy through 128² use degree 4/3, CFL 0.25, distortion trigger and viscosity off. Degree 2/1 at CFL 0.4 is faster at 128². The [CFL comparison](mhdale-wave-cfl.csv) uses errors relative to wave fluctuations. |

## Magnetic potential degree

The [24 cases](mhdale-factor-checks.csv) vary the magnetic potential degree separately from the degree 2/1 fluid elements. All passed the recorded checks. The timings below are single observations on eight ranks. With viscosity off and ten-step remaps at 128², changing potential degree 3 to 4 gave the following results.

| Test and magnetic error measure | Degree 3 | Degree 4 | Elapsed time ratio, 4 over 3 |
|---|---:|---:|---:|
| Planar loop, 20 post-start outputs against the translated continuous field | 0.474% | 0.273% | 1.21 |
| Uniform KH, five post-start outputs against AthenaK | 9.35% | 8.80% | 2.60 |

The loop improvement includes a smaller initial projection error. See the [translation histories](mhdale-loop-translation.csv). On KH the gain at 64² with the same settings was only 0.5% relative for 2.20 times the elapsed time. Degree 4 is an accuracy option on the tested grids. We retain degree 3 for the 256² KH comparison, where this sweep did not test degree 4.

Run [the verification script](../scripts/ale_factor_checks.py) with the original factor and validation archives and the KH references. It matches all scheduler measurements and checks native positivity and mean magnetic flux. The CSV's `pareto` column uses final errors and wall time. For the loop its endpoint comparison uses the discrete CT field. The table above uses time averages, excluding initialization.

## Timing check

On uniform KH with viscosity off, use remap CFL 0.4 for the tested 64² and 128² cases. Keep physical CFL at 0.5. The [64²](mhdale-kh-remap-cost.csv) and [128²](mhdale-kh-remap-cost-128.csv) reverse-order repeats give speedups of 1.97 and 1.99 over 0.1. The 256² figure uses the measured remap CFL 0.1 control. The two speedups cannot be combined across resolutions.

## Reproduction

[KH measurements and ranks](mhdale-kh-publication.csv) · [128² pair checks](mhdale-kh-pairs.csv) · [Detailed tuning record](mhdale-tuning.md)

![Magnetic error in uniform KH at 256²](mhdale-kh-publication.png)

### Rebuild Figure 10 from published measurements

From the repository root with Python 3.12, NumPy and Matplotlib, run

```sh
mkdir -p paper_figures
python scripts/ale_paper_kh.py
```

The [plot script](../scripts/ale_paper_kh.py) reads the [matched fields](mhdale-kh-sparse.csv) and [full MHD-ALE histories](mhdale-kh-grid-pressure.csv). It writes `paper_figures/ale_kh.pdf`, the PNG above and the CSV of measurements and ranks. These inputs let readers check the averages and rankings without downloading the simulations. Across the three grids and two references there are 48 setup comparisons. Each has five-time means for density, velocity and magnetic field. The two MHD-ALE settings also have 30-time means. The program checks agreement between the 30-output and five-output samples where they overlap. The five times are 0.6, 1.2, 1.8, 2.4 and 3.0. At each time sum the magnitudes of the magnetic vector differences and divide by the sum of the magnitudes of the restricted reference field, then average the five ratios. Both 4096² references are restricted as conserved variables. Times in the KH table are wall seconds on eight MPI ranks. The plotted fixed-grid ordering is independent of the suite model of cost on 128 CPU cores.

### Recompute from simulation archives

The following steps require the original archives and SciPy in addition to the figure dependencies. For the boost comparison in Supplementary Figure S7, see the [eight- and sixteen-rank measurements](mhdale-boost-repeat.csv) and [analysis script](../scripts/ale_boost_repeat.py).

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

## Referee checks on the MHD-ALE comparison

- **Does an exit code establish a usable solution?** No. The run audit separates completion from admissibility. Seven original runs would have escaped a screen based only on saved states. Table 2 and the robustness discussion distinguish these counts. Different native diagnostics across codes prevent interpreting them as comparative failure probabilities.
- **Could the shear result reflect the reference or the output cadence?** Figure 10 uses the same five times for all eight setups. Replacing AthenaK with RAMSES keeps the magnetic and velocity leader at 256² and gives Athena++ the smallest density error. The 30-output average describes only the matched MHD-ALE pair. The 11.65% final magnetic error against AthenaK is larger than the 2.71% time average.
- **Is the speed difference reproducible?** The 256² wall times are single observations on separate allocations. The repeated remap CFL measurements apply only to 64² and 128². A fixed step interval also changes the number of remaps when the viscosity switch changes the time step. The comparison measures the effect of that switch with the rest of the configuration fixed.
- **Would a different accuracy threshold rescue the ranking?** The main rank requires at least ten eligible curves and hits on three quarters of them. MHD-ALE reaches seven of ten targets set by AthenaK, six set by Athena++ and five set by RAMSES. All three counts fall short. Across all 17 tests, the same three choices give 31, 31 and 30 ranked setups. The leading three are unchanged. Supplementary Table S2 asks a separate question about full coverage on fixed panels when the target changes by a factor of four.
- **Can the smooth-flow preset be exported to shocks?** The evidence does not support this. The shock experiments keep viscosity enabled. The experimental corrections can restore integrated energy while changing local profiles. Their results remain outside the fixed comparison.

The [Courant number check](../scripts/check_courant_ranking.py) finds 572 of 628 matched grid-code endpoint errors within 10% of baseline. The leading three cost ranks hold with measured reruns, whether the 25 missing costs are kept at baseline or scaled inversely with the Courant number. This does not constrain the effect on individual solutions. The separate MHD-ALE wave comparison uses a time average normalized by the fluctuation in the analytic field. The slow-wave remap count also changes with the time step.

The [threshold check](../scripts/check_cost_thresholds.py) recomputes the three threshold choices from the stored curves. The [publication check](../scripts/check_ale_publication.py) joins individual exclusions to both reference choices and verifies the matched shear ranking.
