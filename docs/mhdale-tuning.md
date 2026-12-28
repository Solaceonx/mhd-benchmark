# MHD-ALE tuning beyond the current sheet

[Publication decisions](mhdale-publication.md) · [Measured runs](mhdale-tuning.csv) · [Native energy budgets](mhdale-remap-budget.md)

## December 28, 2026 snapshot

Sherlock completed all 53 validation runs. With one reused 128² boosted KH control, 36 of 54 cases passed. The nine rotor and nine magnetized blast cases failed positivity checks. We verified 51 numerical rows against the batch summary and recovered three 128² boosted KH scores after correcting the control path. See the [validation table](mhdale-validation-progress.csv). The [publication decisions](mhdale-publication.md) supersede provisional choices in the research notes below.

**Uniform KH at 256².** Against AthenaK, switching off artificial viscosity reduced mean magnetic relative L1 from 32.25% to 2.71%. RAMSES gave 32.25% and 2.49%. Density, velocity and magnetic errors were lower at every one of the 30 post-start times with either reference. Both stock runs used the same eight-rank configuration and a ten-step remap interval. Elapsed times were 33,300 s with viscosity and 24,922 s without, a 25.2% reduction in separate allocations. The absolute total energy drift fell from 0.0114% to 0.0027%. See the [full checks](#completed-256²-uniform-kh-with-stock-viscosity-off) for late-time errors, sampling and the corrected comparison. This recommendation applies to smooth uniform KH.

![Uniform KH refinement with and without artificial viscosity](mhdale-kh-fine.png)

**Localized KH at 256².** With viscosity on, [mean magnetic relative L1](mhdale-localized-summary.csv) was 0.5853 for ten steps, 0.5615 for twenty steps and 0.5174 for distortion. The distortion trigger beat ten steps for all three fields at every post-start time. The [timings](mhdale-validation-progress.csv) were 33,932, 34,238 and 30,731 seconds respectively. Twenty steps had the lowest endpoint density error, but all three magnetic endpoint errors exceeded unity. The lower mean errors do not establish late-time agreement.

**Boosted KH at 256².** With viscosity on, the distortion trigger reduced the remap count from 1,849 to 232 relative to the ten-step control. At t = 3 the magnetic error against AthenaK dropped from 94.85% to 86.94%, while the magnetic difference from each schedule’s own unboosted pair rose from 46.56% to 56.97%. Total magnetic energy relative to the unboosted case was 98.89% and 100.63%, respectively. The twenty-step run gave 87.19% error against AthenaK, 63.87% frame difference and a magnetic energy ratio of 1.0148. See the [paired measurements](mhdale-boost-validation.csv). Close agreement in integrated energy does not guarantee a close match in the field pattern.

**Final potential degree check.** All [24 cases](mhdale-factor-checks.csv) passed. At 128² with ten-step remaps and viscosity off, moving from degree 3 to 4 reduced the mean magnetic error by 42.4% for the planar loop and 5.9% for uniform KH. The corresponding time ratios were 1.21 and 2.60. See the [definitions and decisions](mhdale-publication.md#magnetic-potential-degree). This completes the tuning campaign.

## Settings evaluated during tuning

| Problem | Current choice | What would change it |
|---|---|---|
| [Entropy advection](#entropy-decision-after-both-repeat-blocks) | Degree 4/3, distortion trigger | Positive fit helps on smooth entropy. Use Gauss output with inversion retries in the experimental fit. Check scaling beyond 128². |
| [Uniform KH](#ten-step-viscosity-off-result-at-128²) | Stock viscosity off for smooth KH. Distortion at 64² for full-history errors. Ten steps verified through 256². | The [128² boost check](mhdale-kh-pairs.csv) passed. Keep shock protection separate. |
| [Localized KH](#localized-kh-at-256²-with-full-viscosity) | Distortion for mean errors at 128² and 256² with viscosity on | With viscosity off, ten steps reduced the 128² mean error from 69.2% to 13.6%. |
| [Orszag–Tang](#orszagtang-at-256²) | Twenty steps for field errors, distortion for energy | At 128² use CFL 0.7 for twenty steps and 0.5 for distortion. Verify at 256² before extending. |
| [Fadeev](#fadeev-island-motion) | Keep the stock control. No preferred setting yet. | The early rebound is resolved. No additional trial is scheduled. |
| [Fast and slow waves](#matched-wave-comparison-at-128²) | Accuracy through 128² favors degree 4/3 at CFL 0.25, distortion trigger and viscosity off. | The 256² fast wave used CFL 0.5 only. Avoid extrapolating the CFL 0.25 result. |
| [Rotor](#rotor-thermal-limiting-at-64²-and-128²) | Quadratic energy in the stock solver. Transfer-only limiting failed at all three grid sizes. Full limiting passed. | Use [type 3 with quadratic energy](#quadratic-rotor-density-bounds-through-256²) for the larger density margin. |
| [Blasts and current sheet](#physical-checks-before-ranking) | Withhold settings that fail positivity | The [experimental global correction](#blast-with-global-transfer-constraints) improves energy conservation on the B=50 blast. The current sheet remains separate. |
| [Tóth](#tóth-initialization-positivity-and-energy) | Withhold archived results that fail positivity. The balanced bilinear start with thermal limiting and global conservation passed at 64² and 128². | At 256² prefer linear specific energy and ten-step remaps within the modified solver. |
| [Brio–Wu](#rotated-shock-initialization) | Degree 2/1 for aligned density accuracy per cost | For the diagonal jump, projection improved mean errors through 256² but increased the final peak normal-field error at 256². |
| [Field loop](#planar-field-loop-and-magnetic-degree) and [GEM](#gem-flux-and-field-reversals) | Loop degree 4 for cost. Degree 10 minimized 64² translation error. GEM degree 6 reduced jumps at transfers. | Reassess cost after the remap CFL experiment. |

The sections below include earlier snapshots of work in progress. Follow the links above for the relevant decisions. Changes to solver source remain experimental and separate from stock configuration choices.

## Physical checks before ranking

The [solver log audit](mhdale-admissibility.csv) covers 30,991 transfers from 61 archived degree 2/1 runs. Saved samples flagged 15 runs. Specific internal energy at the solver's quadrature points was nonpositive in 23 runs, including all 15 blasts, four current sheets and four rotors. Density stayed positive at the checks. The eight additional cases were the unmagnetized blast at 256² and 512², current sheet at 32² and 64², and rotor at 32² through 256². The [audit](../scripts/ale_admissibility.py) checks each side of each remap. It cannot certify intermediate stages or compare failure rates to codes without equivalent checks.

Exclude these runs from parameter selection. In all 15 blasts the first recorded negative value was present before transfer. In all six validation rotors at 64² and 128² the first recorded loss of positivity was across a transfer. At 128² with the ten-step setting, the minimum fell from +0.02624 to −0.07245 at t = 0.04509. The lowest sampled pressure in the whole run was +0.04079.

Sherlock [job 57119091](../sherlock_mhdale/thermal/rotor.sbatch) follows 57115441 in the serial queue. At both grid sizes it compares stock, an instrumented control, limiting only at transfer, limiting after each accepted step and transfer, and constant energy within each element. The [checks](../sherlock_mhdale/thermal/rotor.py) require the instrumented control to reproduce stock frames. The [limiter](../sherlock_mhdale/thermal/patch.py) reduces slopes around the mass-weighted mean. It records any heat borrowed across elements when a local mean is too low. Check positivity, borrowing, total energy drift and both field errors before recommending any change.

At 128² the B=50 blast again failed all three schedules. The ten-step, distortion and twenty-step runs had minimum sampled pressures of −23.80, −21.75 and −29.90, respectively. The twenty-step schedule reduced total energy drift from +4.28% to +2.01% relative to ten steps, yet gave the most negative sampled pressure. All three already had negative specific internal energy on the incoming side of the first flagged transfer.

## Provisional choices after the 64² validation

All 18 cases at 64² completed. The [field scores](mhdale-validation-progress.csv) use the same executable and eight ranks within this grid. Compare the original maximum interval of ten accepted steps, twenty steps and the distortion trigger. All retain mesh quality checks. The table lists the lowest measured errors separately. A single minimum on a coarse grid does not establish a production setting.

| Test | Density L1 | Magnetic vector L1 | Smallest absolute total-energy drift |
|---|---|---|---|
| Rotor | All three have nonpositive internal energy | — | — |
| Orszag–Tang | Twenty | Twenty | Distortion |
| Localized KH | Distortion | Ten | Ten |
| Uniform KH | Distortion | Ten | Ten |
| Boosted KH | Distortion | Ten | Distortion |
| B=50 blast | All three have nonpositive pressure | — | — |

Across the three KH cases, distortion gives the smallest density error and ten steps gives the smallest magnetic error and cumulative absolute magnetic transfer loss. The uniform and boosted variants are related checks. Under the boost, the magnetic vector changes by 4.02% with ten steps, 6.33% with twenty and 7.83% with distortion. Magnetic energy changes by less than 0.6% for every setting. Keep the original control for KH until the viscosity and finer-grid comparisons are complete. On smooth entropy advection, distortion triggering saves time without materially changing the error at fixed degree. See the repeated timing results below.

The comparison uses 23 matched problem/grid pairs and three configurations per pair. All start from the same benchmark cell averages. The baseline projects them with the original quadrature. The second uses a limited fit of subcell averages. The third uses the same fitting approach with degree 4/3 on elements four cells wide, compared with degree 2/1 on elements two cells wide. The degree comparison also changes element width. Times are single-run elapsed costs including I/O and startup. Use these for screening, with repeat timing before claiming a speed difference.

| Test | Grid | Change in error with higher degree | Change in wall time |
|---|---:|---:|---:|
| Entropy | 256² | −48% | −13% |
| Field loop | 256² | +41% | +46% |
| Uniform KH | 128² | −0.4% | −12% |
| GEM | 256² | −4.6% | +62% |
| Orszag–Tang | 256² | +0.9% | +149% |
| Brio–Wu | 256² | +9.2% | +43% |
| Rotor | 256² | Lower degree fails internal energy check | — |
| Magnetized blast | 256² | −5.2% | +50% |

Both columns compare the two fitted starts. Error is the final relative L1 discrepancy in magnetic field on the loop and density elsewhere. The supplied wave and advected-loop targets are used where available and the restricted high-resolution AthenaK solution elsewhere. The additional magnetic error and energy columns in the CSV use sampled fields. In particular, amplification is a property of a run and cannot by itself rank its accuracy. All three configurations have negative sampled minimum pressure on the magnetized blast. Check native positivity before using that test to select a configuration.

Use the projected degree 2/1 setup as the general baseline and keep the degree 4/3 result as a smooth-advection option. Changing the initialization alone reduces the 256² entropy error by a factor of 147. Initializing a uniform density differently has much less effect. Keep the sheet as an out-of-sample stress test.

## One controlled follow-up

Sherlock job 57106812 in `$SCRATCH/mhd-ale-tune-kh20` tests the 128² uniform-field KH problem using eight ranks, seed 42, the projected degree 2/1 setup, and the binary from the full projected sweep. The maximum remap interval changes from 10 to 20 steps. Mesh-quality conditions can still trigger an earlier remap. Compare the actual remap count against the 924 transfers in the 10-step control. Use the control in `newcodes_results/mhd-results-mhdale-l2full` for time and native budgets, keeping the timing comparison separate from the November degree pilot.

Check the initial specification and executable hashes, endpoint, sampled pressure and divergence first. Compare cumulative native magnetic jumps, total energy change, field and density discrepancies and runtime. A smaller jump sum is only useful if the fields and conservation checks hold up. Confirm improvements on a separate flow before adopting any change in the comparison.

## Remap comparisons on the same KH flow

Sherlock array `57108051` was submitted in `$SCRATCH/mhd-ale-remap-screen` with eight cores per task and a two-task concurrency limit. Tasks 1–3 follow table order. Job `57106812` runs separately. At t = 0.8 the 20-step run had 117 transfers versus 234 for the control, with total energy changes of −0.000123% and −0.000618% respectively. These are interim diagnostics.

The [Sherlock array](../sherlock_mhdale/remap_screen.sbatch) uses the same projected 128² KH setup. Each variant starts from the 10-step control, independently of the 20-step experiment. All retain the mean-field correction, comoving mesh, viscosity, eight MPI ranks, seed 42 and physical CFL of 0.5.

| Variant | Single change | Question |
|---|---|---|
| local_density | Bound the projected density by the local sampled extrema in place of the positivity bound | Does limiting overshoots reduce energy drift without smearing the flow? |
| distortion | Replace the fixed interval with a mesh singular-value ratio trigger of 1.25, retaining the volume limits | Can mesh quality guide the timing of transfers more effectively than a step count? |
| transfer_cfl | Raise the transfer solver's pseudo-time CFL from 0.1 to 0.2 | Can fewer internal advection substeps reduce cost at comparable accuracy? |

The density projection retains the source code's periodic image search. The simple interpolation alternative uses a single point finder and lacks the equivalent periodic-image checks. A separate periodic verification test would be needed to use it here. The three variants retain separate velocity, specific energy and magnetic potential transfers. None implements a fully conservative joint remap.

Run `python3 scripts/kh_remap_compare.py` to update [native time histories](kh-remap-times.csv) from retrieved files. Place the interval-20 data directory contents in `newcodes_results/ale-remap-screen/` and the other three under their variant names there. Compare at common saved times only. The magnetic jump sum is the signed sum of the instantaneous changes across all remaps. Its percentage uses the contemporaneous native magnetic energy as denominator. A smaller loss does not by itself imply a closer field. Compare sampled magnetic and density errors, energy conservation, actual remap counts, wall time and pressure admissibility together at t = 3.

In the control, the signed magnetic jump sum is −2.51% of the instantaneous magnetic energy at t = 2 and −17.69% at t = 3. About 81% of the final net loss in absolute energy units accumulates after t = 2.5. Early output alone is insufficient to rank the alternatives.

## Six-flow validation on Sherlock

The experiment lives in `$SCRATCH/mhd-ale-validation`. Job 57108398 waits for jobs 57106812 and 57108051 to end. It checks the uniform KH control and four alternatives at 128², seed 42 and t = 3. It writes `selection.json` only if the control and at least two alternatives pass. Array 57108399 waits for successful selection, runs 53 simulations with eight MPI ranks each and at most two concurrent tasks, then job 57108401 produces `summary.csv` including failures. The reused eight-rank control is the completed boosted KH 128² run under `$SCRATCH/mhd-results-instability`.

Selection requires complete postprocessing, valid timing, finite diagnostics, positive sampled density and pressure, no empty cells, peak native divergence error at most 1e−8 and mean field error at most 1e−10. Sum the ranks of the eligible alternatives on four equally weighted measures, all smaller is better.

- Final density and magnetic vector relative L1 errors against AthenaK 4096² restricted to 128², each ranked separately.
- Absolute fractional drift in native total energy.
- Sum of absolute magnetic energy jumps at remaps divided by final native magnetic energy. This prevents cancellation across remaps.

Break ties on magnetic error, wall time and label. The two finalists can both lose to the control. This is a comparison of existing remap settings, with no new conservative transfer algorithm.

At 64², 128² and 256², compare the fixed ten-step control and both frozen alternatives on uniform KH, boosted KH, confined-field KH, rotor, Orszag–Tang and the B=50 blast. The validation binary supports the boost and differs from the screening build. Compare within the validation matrix. Uniform KH is a tuning check and boosted KH is a related invariance check. The other four flows test generalization. All use the same seed, projected initialization, eight ranks and physical CFL 0.5. Timing is a single measurement per case across potentially different nodes.

At t = 3 the x boost of 10 has translated KH through 30 periodic boxes. Compare boosted density and magnetic field directly to each setup's unboosted fields and separately to the same restricted unboosted AthenaK solution. Agreement under a boost can coexist with large errors against the shared reference. Check the signed and absolute transfer sums, energy drift, field errors, run time, divergence and sampled pressure together. Flag nonpositive sampled states for native investigation before drawing conclusions.

The [packager](../sherlock_mhdale/validation_pack.py) stages 15 restricted fields and the scripts with SHA-256 checksums. The [analysis](../sherlock_mhdale/validation.py) defines task order, selection and reporting. Job IDs in the submission script are specific to this screen.

## Accuracy and cost on flows without strong shocks

Sherlock array 57110193 in `$SCRATCH/mhd-ale-factors` waits for successful selection (57108398) and completion of the six-flow array (57108399, including failures). Each task uses eight ranks with at most two tasks running. Job 57110194 writes `factorial.csv` after the array ends. The [analysis script](../sherlock_mhdale/ale_factorial.py) verifies the solver's viscosity log, options, binary and initial conditions. The scripts import validation.py from the sibling mhd-ale-validation directory.

At 64² and 128² cross artificial viscosity on/off with degree 3/4 magnetic potential, keeping the velocity and thermodynamic degrees fixed. Raising potential degree also changes magnetic degrees of freedom and the automatic quadrature rule. For uniform KH cross these choices with both the ten-step control and the first selected alternative (16 cases, four reused). For the in-plane field loop keep the control remap and evaluate against the approximate periodic-return target (eight new cases). This gives 20 new simulations. Disabling viscosity is exploratory and restricted to these two tests.

Identify candidates for which no other admissible run at the same resolution simultaneously matches or improves every selected metric and strictly improves one. Use elapsed seconds and relative magnetic L1 for both problems plus density L1 for KH. Inspect conservation, missing samples and failed cases separately. The results are exploratory. Repeat timings and verify promising choices on independent flows before recommending them. Keep the six-flow study separate from this follow-up. No per-panel tuning of the primary comparison.

## Isolated conservative KH prototype

The [pilot](../sherlock_mhdale/conservative/README.md) is separate from the settings sweep. The first build job is 57114244 and the dependent three-mode array is 57114307 under `$SCRATCH/mhd-ale-cons-kh`. The historical four-rank 64² projected KH run lost 29.53% of its final native magnetic energy in cumulative signed remap jumps. Its density and magnetic relative L1 discrepancies were 0.006942 and 0.97582. Use the new eight-rank control for matched comparisons.

On the 128² screen, the local density limiter finished with magnetic L1 1.0638 and density L1 0.005680, compared with 1.1220 and 0.005481 for the control. Its net magnetic transfer loss was 16.89% versus 17.69% and total-energy drift was −0.08125% versus −0.02432%. Improved magnetic agreement came with larger energy drift and density error.

## Native blast admissibility

The [128² audit](mhdale-blast-audit.csv) joins first-transfer extrema from the archived solver logs to sampled pressure minima. All three blasts have positive initial sampled pressure. At the first remap, the native minimum specific energy is already negative before transfer, with a positive minimum density. In the B=50 case the two specific-energy minima are −19.24 before and −448.67 after. These extrema need not occur at the same point. The defect exists inside the solver and cannot be explained solely by the sample grid or Float32 output. The material model uses a nonnegative energy argument for its pressure evaluation while the evolved coefficients can remain negative. These logs alone do not establish when the first negative value appears.

Sherlock job 57115068 under `$SCRATCH/mhd-ale-thermal` now follows the entropy fit job 57118516 in the serial queue. Its only validation input is the already staged 64² reference. The diagnostic timing study still follows this job. It compares six B=50 configurations at 64² on eight ranks using an isolated instrumented binary. The stock algorithm is tested with default settings, half physical CFL and degree-zero specific energy. The [experimental limiter](../sherlock_mhdale/thermal/patch.py) is tested with default settings, half CFL and the mesh-distortion trigger. Its Bernstein slope reduction preserves each element's density-weighted thermal integral when the element mean permits. If the mean itself is too low it redistributes heat globally above a specific-energy threshold of 1e−10. Record the redistribution and distinguish this solver change from stock settings. Check accepted steps and remaps separately. These checks do not guarantee positivity at intermediate Runge–Kutta stages. Compare endpoint errors, divergence and energy drift with the baseline even if the limiter eliminates negative pressures.

The conservative KH build 57114244 completed and passed the eight-rank t = 0.1 smoke checks including exact agreement of the uncorrected binary and the stock sampled state.

## Completed KH screen at 128²

[Growth histories and final magnetic maps](mhdale-screen.png). The right panel divides the cumulative sum of absolute magnetic energy changes at transfers by native magnetic energy at the displayed time. The bottom row uses the same field scale on every panel.

The [endpoint comparisons](mhdale-screen-accuracy.csv) and [time histories](mhdale-screen-history.csv) come from the [screen analysis](../scripts/ale_screen_accuracy.py). Using the four prespecified criteria, distortion and the 20-step interval tie with a rank sum of 5. Distortion wins the magnetic L1 tiebreak. The same pair wins with RAMSES 4096² or the restricted original MHD-ALE 256² or 512² run in place of AthenaK 4096². The two finer MHD-ALE runs share the original control settings. They are sensitivity checks, not independent evidence of convergence.

| Setting | Density L1 | Magnetic L1 | Signed magnetic jumps (%) | Total energy drift (%) | Minutes |
|---|---:|---:|---:|---:|---:|
| Original | 0.005481 | 1.1220 | −17.69 | −0.02432 | 49.7 |
| Distortion | 0.005234 | 1.0984 | −22.75 | −0.01284 | 64.2 |
| 20 steps | 0.005389 | 1.1125 | −19.89 | −0.01222 | 83.6 |
| Local density | 0.005680 | 1.0638 | −16.89 | −0.08125 | 70.2 |
| Transfer CFL 0.2 | 0.005472 | 1.1185 | −16.72 | −0.02116 | 55.7 |

Errors use AthenaK 4096² restricted to 128² at t = 3. Timings are single runs on different nodes. The magnetic column of jumps divides the net transfer change by final native magnetic energy. Ranking instead sums absolute jumps before normalizing.

The initial standard deviation of transverse velocity agrees with the reference within 0.01%. By t = 1 the five settings reach just 70.3–71.7% of the AthenaK value. At that time the accumulated absolute magnetic jumps are below 0.001% of instantaneous magnetic energy in all five. At t = 3, 92–94% of the squared L2 discrepancy in the mean-subtracted magnetic field comes from the difference in normalized spatial patterns. For fields x and y this term equals 2‖x‖‖y‖(1 − cos θ), with θ the angle between the two flattened vector fields. The remainder is (‖x‖ − ‖y‖)². This decomposition cannot distinguish displacements from changes in morphology. Check transverse growth in the viscosity runs before attributing the discrepancy to the magnetic transfer alone.

Sherlock selector 57108398 completed and recorded distortion first and interval20 second. The first conservative control at 64² finished with 445 remaps and 29.43% net loss to magnetic transfers. Of that, 27.19 percentage points accumulated after t = 2.5. The eight-rank control's relative L1 errors are 0.006890 in density and 0.97640 in the magnetic field.

## Cost of the audit

The [timing study](../sherlock_mhdale/timing/overhead.py) on Sherlock (57115441, `$SCRATCH/mhd-ale-overhead`) uses the unmodified solver, eight MPI ranks and rotor at 64² and 128². It compares the default per-step diagnostics and magnetic audit against reducing diagnostic frequency to every ten steps, disabling the extra native audit, and doing both. The ordinary 16-frame output schedule stays fixed. Each resolution runs on a single node in four blocks with balanced order. Elapsed time includes process launch and native output. The summary rejects speedups if any native frame, timestep history or remap schedule differs bytewise from the first run. Keep full audit records for conservation measurements. Use the reduced diagnostic cost only for separate timing estimates if validated.

## Conservative KH pilot results

The [independently checked 64² results](mhdale-conservation.csv) use the archived AthenaK reference and the native logs from the private binary. In mode 1, all 445 remaps had a peak absolute total-energy jump of 1.78 × 10⁻¹⁴ or less. Cumulative total-energy drift decreased from −0.007770% to −0.00000307%. Magnetic remap loss grew from 29.43% to 29.68% of final native magnetic energy. Magnetic L1 changed from 0.97640 to 0.97613, and density L1 increased from 0.006890 to 0.006931. At t = 1 both reached 44.1% of reference transverse velocity standard deviation. Mode 1 had one missing quadrature sample in the worst output and no empty cells. Box-wide thermal correction alone does not restore the KH growth rate.

## Validation and unperturbed shear

[Partial results](mhdale-validation-progress.csv) are recomputed from downloaded outputs by [ale_validation_progress.py](../scripts/ale_validation_progress.py). They include the reused 128² boosted KH control. A completed job with nonpositive sampled pressure stays flagged. At 64² the distortion trigger raises rotor magnetic L1 by 10.2% while reducing total energy drift from +0.739% to +0.523%. The 20-step variant reduces magnetic L1 by 1.0% but increases density L1 by 0.4%. All three B=50 blasts still have negative sampled pressure. Avoid selecting a single global cadence from KH alone.

Steady shear job 57116136 in `$SCRATCH/mhd-ale-steady` follows the conservative KH pilot. The [private test](../sherlock_mhdale/shear/steady.sbatch) zeros only the initial transverse velocity. With uniform density and pressure and a uniform field parallel to the flow, the shear profile should remain stationary. At each of 64² and 128², cross artificial viscosity on/off with a verified transfer-free evolution through t = 0.05 and the default ten-step remap through t = 0.5. Compare all four at t = 0.01 and 0.05. The longer runs test cumulative effects. The [analysis](../sherlock_mhdale/shear/steady.py) measures profile error against analytic cell averages and drift from each sampled start, and rejects unexpected remaps, unmatched starts and nonpositive outputs. These tests diagnose shear smoothing independently from the growth of a perturbed KH vortex.

## Degree choice at matched accuracy

The [cost analysis](../scripts/ale_degree_cost.py) compares the earlier projected degree 2/1 and 4/3 runs over their shared error ranges. The [core-second estimates](mhdale-degree-cost.csv) multiply each measured wall time by the MPI rank count from its command. The paper's log-log interpolation is used between adjacent measured grids. This is a within-pilot comparison using actual CPU allocations. It does not use the paper's extrapolated production rates. Each ratio range covers the union of all breakpoints in the overlapping interval, so it includes all extrema of the fitted ratio. It is not a confidence interval. The coarsest measured grid cost is used at its exact endpoint. The blast fails the pressure screen. Both lower-degree rotor starts fail the internal energy screen, so there is no valid paired rotor cost ratio.

| Test | Degree 4/3 cost divided by degree 2/1 cost |
|---|---:|
| Entropy | 0.39–0.44 |
| Field loop | 4.67–6.35 |
| Uniform KH | 0.77–0.85 |
| GEM | 0.93–7.49 |
| Orszag–Tang | 2.59–2.65 |
| Brio–Wu | 2.17–6.07 |
| Rotor | Excluded after checking solver logs |

The KH interval covers only 64² and 128² density errors. Magnetic agreement requires a separate check. GEM's preference changes with the target. The field loop is scored on magnetic L1, all others on density L1. These single timings are sensitive to the node and software build. The higher-degree option also uses wider elements.

For entropy at 128² the degree 2/1 density error was 1.128 × 10⁻⁵ initially and 1.146 × 10⁻⁵ at the end. Degree 4/3 started at 5.380 × 10⁻⁶ and finished at 5.361 × 10⁻⁶. The accuracy difference is visible before advection. Sherlock array 57116427 in `$SCRATCH/mhd-ale-entropy` repeats each [degree and cadence combination](../sherlock_mhdale/timing/entropy.sbatch) twice in opposite order, with a single node and eight ranks per grid. [Score all 21 frames](../sherlock_mhdale/timing/entropy.py) against double-precision analytic cell averages and report the final difference from the sampled initial state separately. During uniform translation the comoving mesh should need little rezoning.

## Shear viscosity mechanism

In the deployed solver source (`MHD_solver.cpp`, line 630), the divergence sensor multiplies only the term linear in the element scale. The quadratic term uses the most compressive eigenvalue of the symmetric strain D. In a smooth velocity field (U(y), 0), div v = 0, but the minimum eigenvalue is −|U′|/2. On the initial square mesh with h = 1/N, unit density and D:D = U′²/2, the quadratic viscosity gives instantaneous heating h²|U′|³/2. Integrating that expression for the unperturbed profile yields 0.02604 at 128². The perturbed control's sampled thermal energy grows at 0.02483 per unit time over the first 0.1. The [four-grid comparison](mhdale-early-shear.csv) shows poorer agreement at 512² (0.00163 predicted and 0.00424 measured). The actual run has a perturbation, nonzero compression, a moving mesh and sampling error. The estimate alone cannot isolate viscosity.

Job 57116519 in `$SCRATCH/mhd-ale-sensor` follows the steady and entropy jobs. It runs only if both resolutions have at least twice the drift in the viscous steady shear through t = 0.05 without any transfers and that relative drift exceeds 10⁻⁶. In a [private code variant](../sherlock_mhdale/shear/quadratic.py) multiply the quadratic viscosity by max(floor, min(1, |div v| / ‖∇v‖)). The stock linear term stays active. Compare floors 1 (control), 0.1 and 0 on 64² perturbed KH. A control mismatch against any of the 31 stock-equivalent frames stops the experiment. Lower floors require checks on compressive flows before any broader recommendation. This test changes the solver and must stay separate from estimates for unmodified MHD-ALE.

At 64² Orszag–Tang, all three cadence runs passed the sampled pressure and divergence checks. Twenty steps reduced density and magnetic errors by 2.7% each relative to the default, with 14.9% more wall time in these single runs. Distortion reduced absolute total-energy drift from 0.164% to 0.066% but increased both field errors. Check higher resolutions before preferring a cadence.

## Magnetic correction at 64²

Mode 2 passed all 447 native transfer checks. Its peak absolute total-energy jump was 1.42 × 10⁻¹⁴. Compared with the original control, signed magnetic loss fell from 29.43% to 10.90% of each run's final magnetic energy. Absolute jumps fell from 29.58% to 13.38%. The final native energy rose by 20.9%, yet magnetic energy computed from the 64² cell averages rose by just 5.2%. The difference between native and sampled energies includes unresolved within-cell variations and sampling error. Extra native power alone cannot establish improved field accuracy.

Magnetic L1 increased from 0.97640 to 0.98103 against AthenaK and from 0.97635 to 0.98098 against RAMSES. At t = 1 all three modes reached only 44.1% of reference transverse velocity standard deviation. One run took 770 seconds versus 462 for the control on different nodes. The prototype is useful for investigating energy transfer. The results do not justify replacing the baseline with this correction. Revisit magnetic transfer after testing the growth-rate discrepancy.

## Isolating shear damping

Sherlock job 57116136 removes the transverse perturbation and retains the periodic shear, uniform density, pressure and parallel field. Each pair has identical sampled initial states. The [steady shear measurements](mhdale-steady.csv) give the relative L1 change of horizontal velocity from the sampled initial profile. Analytic cell-average error is recorded separately to distinguish the initial projection error. The [analysis](../scripts/ale_steady_results.py) checks matching pre/post transfer times and the native total energy at each output.

At t = 0.05 with zero remaps, viscosity changes the profile by 0.709% at 64² and 0.188% at 128². Both runs without viscosity stay within 10⁻¹³ of their initial profiles. Sampled kinetic energy drops by 0.003438 and 0.000900 with viscosity on and thermal energy rises by nearly the same amounts. With the usual ten-step cadence through t = 0.5 at 64², viscosity on gives 5.98% drift over 71 transfers. Viscosity off gives 1.02 × 10⁻¹³ over 32 transfers. The time steps differ between those two runs. The short zero-transfer pair isolates the effect most cleanly.

For perturbed KH the [growth history](mhdale-kh-growth.csv) tracks the rms transverse velocity in the seeded streamwise Fourier mode k = 1. Divide its growth from t = 0 by the corresponding growth in the restricted AthenaK 4096² reference. [Compute it](../scripts/ale_kh_growth.py) from conserved variables restricted before forming velocity. At t = 1 the three 64² transfer prototypes all give 0.443 to three decimals. The original 128² control gives 0.706. This discrepancy is already present before the largest late magnetic transfer losses. Whether reduced viscosity improves the nonlinear solution remains open.

Four existing viscosity-off tasks in 57110193 were advanced after sensor job 57116519. Tasks 4, 7, 14, 17 run serially in that order with degree 3 for the vector potential. Compare ten-step and distortion settings at 64² and then 128² with validation tasks 12, 13, 30, 31 respectively. The selection file was frozen by 57108398. No validation outputs are needed until comparison.

At 128², changing the maximum interval to 20 raises the seeded growth ratio at t = 1 from 0.7055 to 0.7122. Distortion gives 0.7204, the local density limiter 0.7131 and increased transfer CFL 0.7061. All retain at least 99.8% of their own transverse velocity variance in the seeded mode at that time. The spread across settings accounts for only a small part of the growth deficit.

The first localized-field KH pair at 64² shows a tradeoff. Distortion reduces remaps from 443 to 151 and density L1 by 3.9%, but magnetic L1 increases by 2.8%. Cumulative net magnetic transfer loss rises from 48.7% to 69.5% of each run's final native magnetic energy. Both pass sampled pressure, divergence and mean-flux checks. Fewer transfers can still cause more cumulative loss.

## Matching the perturbed KH time steps

Sherlock [job 57117126](../sherlock_mhdale/shear/replay.sbatch) follows 57110193_17 in the serial queue. The original 64² mode-0 trajectory has 1,488 accepted steps and 148 transfers through t = 1. To isolate viscosity from changes in adaptive step size, [split each accepted step in half](../sherlock_mhdale/shear/replay.py) and rezone every 20 substeps. This keeps the original physical transfer times. Reject a prescribed step if the solver estimates a smaller stability limit. Stop the analysis on any extra mesh transfer, missing step, empty cell, nonpositive sampled pressure or density, or divergence above tolerance. Four settings use this same schedule on eight ranks each in sequence. They are full viscosity, viscosity off, and quadratic sensor floors 0.1 and 0 with linear viscosity retained.

[Compare](../scripts/ale_replay_results.py) the seeded transverse mode's growth and density and magnetic errors against the restricted AthenaK fields. Compare full viscosity at half step size with the original adaptive result before interpreting differences across viscosity settings. This private time integration experiment isolates the mechanism and cannot supply production timing estimates.

## When magnetic loss occurs

The third 64² localized KH run (20 steps) passes the sampled checks. Relative to ten steps, its density error falls 1.3% but magnetic error increases 2.1%. Net magnetic transfer loss is 63.8% of final magnetic energy, between ten steps (48.7%) and distortion (69.5%). The ten-step setting still gives the smallest magnetic error of the three on this grid.

[Time-resolved transfer measurements](mhdale-magnetic-scale.csv) associate losses with the emergence of fine field structure. At the start of each interval of width 0.1, take the square root of the sum of squared nearest-neighbour magnetic differences along both axes divided by the sum of squared field magnitudes. [Compare](../scripts/ale_magnetic_scale.py) this dimensionless measure with the mean fractional magnetic energy loss per transfer during the following interval, using the pre-transfer native energy for each denominator. Pearson correlations across the 30 intervals are 0.81–0.88 for the three 64² localized KH runs and 0.94–0.95 across the five 128² uniform KH runs. Over just the last ten intervals the ranges are 0.91–0.97 and 0.74–0.88. These are serially correlated observations and both quantities evolve with time. They cannot establish causation. Across the same runs 86–89% and 81–85% respectively of the cumulative signed transfer loss occurs after t = 2.5. Evaluate shorter intervals or field-sensitive triggers when the better shear treatment has been identified. Vortex growth can change when fine structure first appears.

As a check on the shared trend, correlate changes from one interval to the next. This drops the association to 0.06–0.32 in localized KH and 0.52–0.68 in uniform KH. A universal trigger based solely on the sampled magnetic gradient has weak support.

## Stock integrator and mass solve

[Job 57117461](../sherlock_mhdale/timing/integrators.sbatch) follows 57117126 in the serial eight-rank queue. It uses 64² rotor and Orszag–Tang on the same node. The time integrator advances mesh position, velocity and specific internal energy. The conjugate gradient tolerance controls the velocity mass solve. The [six settings](../sherlock_mhdale/timing/integrators.py) are the SSP RK3 control with CFL 0.5 and tolerance 10⁻¹², RK2 alone, RK4 alone, tolerance 10⁻⁸ alone, CFL 0.7 alone and RK2 with tolerance 10⁻⁸. All have the same initial projection, ten-step maximum remap interval and full diagnostics. Changing the CFL can change the number of remaps, which is part of that configuration's performance.

Run two blocks in opposite order. Check the control's saved frames bytewise against the archived validation control. Check repeat frames against the first block. Exclude failed physics checks from speed claims and retain failure records. Report both paired time ratios, changes in density and magnetic errors versus restricted AthenaK, energy drift, rejected steps and transfer count. A candidate for higher-resolution validation should improve both timings on at least one test with both field errors and absolute energy drift no larger, or show a clear tradeoff worth checking at matched accuracy. Separate comparisons on smooth flows will be necessary before transferring choices there.

## Equivalence of the two 64² uniform KH controls

The private mode-0 control (57114307_0) and validation control (57108399_12) use different executables. The underlying time integrator and MHD solver sources match between the original and instability builds. The latter adds tests in abel_problems.hpp and changes one comment in tools.cpp. The [cross-build check](../scripts/ale_control_equivalence.py) verifies each saved ic.spec against its recorded hash. Four new defaults (toth_ramp, fadeev_eps, fadeev_kick, fadeev_nbg) explain the input hash change. All shared lines are identical. Both jobs use eight ranks, 4,460 accepted steps, 19 retries and 445 remaps.

All 31 sampled state files match bytewise (concatenated SHA-256 71df3d89b2413b23c52809a0b6e422098f4a5e5592211dc52e28bcb476287e8e), as do all 5,351 native energy records and the 31 output diagnostics. This confirms a common control for the 64² uniform KH pilot. The two wall times differ by 10.0% on different nodes even with identical results. Use within-node comparisons when estimating speed gains.

## Completed steady shear and second uniform KH result

All 36 outputs across eight steady shear runs match the independently recalculated measurements. The 128² ten-step viscous run missed one sample at t = 0.01. There were no empty cells and all other frames had complete sampling. At 128² with the ten-step interval through t = 0.5, the relative horizontal velocity change is 2.138% with viscosity (144 transfers) and 2.03 × 10⁻¹³ without (61 transfers). Sampled kinetic loss with viscosity is 0.01064 and thermal gain is 0.01062. Both grids show diffusion of the stationary shear. Quantifying the effect on perturbed KH still requires the paired experiments.

In the 64² uniform-field validation, distortion reduces the number of transfers from 445 to 153. The seeded growth ratio at t = 1 increases from 0.443 to 0.455. Density L1 at t = 3 improves by 2.6% but magnetic L1 increases by 1.7%, and cumulative magnetic transfer loss grows from 29.4% to 41.5% of final native magnetic energy. At 128² the change in magnetic L1 had the opposite sign. There is no consistent magnetic accuracy advantage for the distortion setting across the two grids.

## Sensitivity to the boost and rank count

The [original uniform KH pairs](mhdale-boost-check.csv) use 4, 8 and 16 MPI ranks respectively, unlike the fixed eight-rank validation. [Recompute](../scripts/ale_boost_check.py) in the original rest frame by subtracting 10ρ from x momentum and subtracting 10 times the lab-frame x momentum minus 50ρ from total energy. The displacement at each saved time is an integer number of periods. All pairs have identical initial sampled density and magnetic fields. The common inputs differ only in the problem name and boost. The boosted 256² case used a checkpoint-enabled build. The archived launcher and input hash are available for this run, but it lacks the standard environment record. The 256² pair has 31 diagnostic times and six common saved field times. The smaller grids each have 31 common field times.

| Grid | Final magnetic energy ratio, boosted / original | Magnetic vector L1 relative to original | Same L1 after averaging to 32² | Rest-frame velocity L1 |
|---|---:|---:|---:|---:|
| 64² | 1.0122 | 5.00% | 2.95% | 0.50% |
| 128² | 1.0032 | 6.74% | 2.49% | 0.64% |
| 256² | 0.9793 | 40.39% | 14.73% | 2.41% |

At 256² the magnetic L1 difference grows from 2.07% at t = 1.2 to 9.31% at 1.8, 17.80% at 2.4 and 40.39% at 3. The boost only slightly changes the final discrepancy versus AthenaK (0.921 to 0.956). Integral and spectral agreement can coexist with substantial changes in the field pattern.

At 64² the original four-rank and validation eight-rank unboosted runs have the same executable, options and input hash. Their final magnetic L1 difference is 4.69%, comparable to the 5.00% change under the boost at four ranks. This single difference is a reproducibility check. It does not estimate statistical uncertainty or isolate the effect of MPI layout from node differences. The new eight-rank comparison provides a second check at 256².

[Job 57108399_50 and the matching unboosted control](mhdale-boost-repeat.csv) both passed the native and sampled checks. At t = 3 the magnetic energy ratio was 0.98894, but the fractional magnetic vector difference was 46.56% (18.22% after averaging the fields to 32²). The eight-rank runs took 18,495 steps with the boost and 18,633 without. The corresponding remap counts were 1,849 and 1,863. The discrepancy against AthenaK was 94.85% with the boost and 92.47% without. These are the viscosity-on controls.

[Comparing the same flow across allocations](../scripts/ale_boost_repeat.py), the eight-rank field differs from the 16-rank field by 8.60% without the boost and 21.95% with it. The latter comparison also changes the checkpoint build. The within-pair differences (46.56% and 40.39%) are larger than either cross-allocation difference. Avoid interpreting their exact sizes as a deterministic boost penalty.

The 256² difference is present before the original timeout. On Sherlock, bytewise comparison of the uninterrupted attempt in mhd-results-instability with the completed retry in mhd-ale-kh256-22dec found exact agreement for all 28 common native frames (0 through 27), all 17,380 recorded steps up to t = 2.7914419165972886 and the full common magnetic audit prefix. The retry restored at steps 10, 5010, 10010 and 15010, all within that interval. The native and converted fields also match after rounding to single precision at the six stored times. These checks rule out a restart discontinuity as the source of the early divergence. An uninterrupted final frame is unavailable.

The 64² uniform KH twenty-step run also passes the sampled checks. Its t = 1 seeded growth ratio is 0.454, nearly identical to distortion (0.455). The final magnetic L1 against AthenaK is 0.9864, compared with 0.9764 for the ten-step control and 0.9934 with distortion. Net magnetic transfer loss is 39.3% of final native magnetic energy versus 29.4% and 41.5% respectively. Directly comparing the alternative fields with the control at t = 3 gives relative vector L1 differences of 54.8% (twenty steps) and 66.8% (distortion), even though their reference errors differ by under two percentage points. The solutions are sensitive to remapping and have similarly poor agreement with the same reference.

## Does delayed vortex growth explain the field error?

The [stage comparison](../scripts/ale_kh_stage.py) uses the first rising crossings of rms transverse velocity in the seeded mode at 0.05, 0.20 and 0.40. These thresholds cover early growth through roll-up and precede the first peak in the control runs. The matching criterion uses velocity only. Hold the AthenaK 4096² field fixed at each crossing, then compare MHD-ALE at that same time and when it reaches that amplitude. Interpolate linearly in time between outputs spaced 0.1 apart, with a second comparison using the nearest saved frames. Keep comparisons at common physical time for rankings.

| Grid and degree | Growth relative to reference at t = 1 | Time to amplitude 0.20 | Time to amplitude 0.40 |
|---|---:|---:|---:|
| AthenaK restricted to 64² or 128² | 1.000 | 1.28 | 1.55 |
| 64² degree 2/1 | 0.443 | 2.02 | 2.70 |
| 64² degree 4/3 | 0.448 | 1.99 | 2.66 |
| 128² degree 2/1 | 0.705 | 1.48 | 1.82 |
| 128² degree 4/3 | 0.720 | 1.47 | 1.80 |

These [measurements](mhdale-kh-stage.csv) use the archived degree pairs with four ranks at 64² and eight at 128². Higher degree uses wider elements and degree five for the potential. At the 0.20 crossing, matching the velocity amplitude raises magnetic L1 from 0.204 to 0.432 on the 64² degree 2/1 run. At 128² it lowers that error from 0.134 to 0.120. Both signs persist using the nearest outputs. At 0.40, the apparent improvement at 128² reverses under nearest-output sampling. Temporal interpolation can smooth narrow field structures. Growth delay alone cannot account for the discrepancy, and this test does not establish its cause.

## KH refinement through 512²

[Plot](mhdale-kh-refinement.png) · [Measurements](mhdale-kh-refinement.csv) · [Analysis](../scripts/ale_kh_refinement.py)

All unboosted baseline runs use the original ten-step maximum interval and full viscosity. To isolate changes on a common set of scales, first average conserved variables to 64² before computing velocities and magnetic energies. The saved 512² trajectory has four frames. Its growth relative to AthenaK is 1.040 at t = 1, 0.981 at 2 and 1.009 at 3. This is evidence for improved growth at higher resolution at the available times. It does not exclude a lag between outputs. The unboosted 256² archive has no t = 1 snapshot. Its ratio at t = 1.2 is 0.806. The separate boosted 256² run reaches 0.830 at t = 1 and 0.793 at 1.2. It is excluded from the plot.

At t = 3 the 512² run recovers 93.9% of AthenaK magnetic energy on the common grid. Its magnetic vector L1 remains 0.396 versus AthenaK and 0.400 versus RAMSES. On the 512² sampling grid the corresponding discrepancies are 0.643 and 0.643. The two 4096² references differ by 0.042 on that grid. Improving the amplification alone leaves a substantial field-pattern discrepancy. Refinement changes the MPI rank count as well as resolution. Compare the new eight-rank controls before interpreting small differences as convergence.

## Repeated entropy timings at 64²

The [independent check](../scripts/ale_entropy_check.py) reproduced all eight sets of analytic density errors from 168 frames. Each repeat matched all 21 sampled states byte for byte. The [paired measurements](mhdale-entropy.csv) show that the distortion trigger avoids all 53 transfers at degree 2/1 and all 50 at degree 4/3. The corresponding wall time savings are 17.2% and 17.0% for degree 2/1, and 17.8% and 25.7% for degree 4/3. Changing the trigger shifts the mean of the 21 errors by less than 0.1% at either degree.

With distortion triggering, degree 4/3 reduces the mean error from 1.622 × 10⁻⁴ to 3.746 × 10⁻⁵ at a 45% increase in runtime. Relative to fixed ten-step degree 2/1, the higher-degree adaptive setting costs about 20% more for 4.3 times smaller mean error. This is an attractive smooth-advection option. The initial projection already reduces error by a factor of 2.24 and the test translates without distorting the mesh. Check the 128² repeats before adopting this combination.

The first eight-rank boosted comparison (57108399_15) gives a 1.0052 magnetic energy ratio relative to the eight-rank unboosted control, with 4.02% relative magnetic vector L1 and 0.45% rest-frame velocity L1 at t = 3. The corresponding four-rank pair gave 1.0122, 5.00% and 0.50%.

## Entropy projection and output sampling

The [projection analysis](../scripts/ale_entropy_projection.py) reconstructs the tensor-product fit in the comparison driver from the analytical entropy cell means. The entropy IC supplies one mean per cell. The fit is square, so before slope limiting it reproduces those means exactly under exact integration. The local bound uses cell means in the element and its surrounding ring. At smooth extrema this can exclude correct values of the pointwise field. On the 64² mesh it clips 18.75% of the degree 2/1 elements and 37.5% of degree 4/3 elements. [Initial errors](mhdale-entropy-projection.csv) predicted with eight midpoint samples per axis are 8.985 × 10⁻⁵ and 4.002 × 10⁻⁵, compared with measured 8.987 × 10⁻⁵ and 4.014 × 10⁻⁵.

[Translate the fitted initial polynomial analytically](../scripts/ale_entropy_sampling.py) through the 21 output positions to separate initial representation from sampling. Exact translated integrals split cells at element boundaries. The [mean density errors](mhdale-entropy-sampling.csv) for 64² degree 4/3 are 3.691 × 10⁻⁵ with exact cell integrals and 3.733 × 10⁻⁵ with 8×8 samples. The actual no-remap run gives 3.746 × 10⁻⁵. The translated model is a diagnostic and does not contain any numerical evolution. With only a positivity requirement its degree 4/3 errors would be 3.41 × 10⁻⁷ and 1.60 × 10⁻⁶ respectively. Sampling could then dominate. These are predictions, pending actual runs.

Sherlock [job 57118516](../sherlock_mhdale/fit/fit.sbatch) follows the stock integrator trial. Its [private initialization change](../sherlock_mhdale/fit/positive.py) leaves all supplied density averages in the fit on smooth entropy advection. It accepts a polynomial only if its constant Legendre coefficient exceeds the sum of absolute nonconstant coefficients. Since each basis function has absolute value at most one, this guarantees positive density on the full element at initialization. It does not enforce a local maximum principle. The specific energy procedure, velocity, magnetic initialization and solver are unchanged. Do not transfer this choice to shocks without independent limiting tests.

At 64² and 128² use the same eight ranks, distortion trigger, full viscosity and native audit. The [verification](../sherlock_mhdale/fit/verify.py) requires a byte-identical degree 4/3 control against the earlier 21 saved frames. Test both degrees using the certified fit with 8×8 samples. Repeat degree 4/3 with 16×16 samples and require identical native energy audits and time steps. Keep native double and saved single precision separate when comparing density errors.

The 64² boosted distortion case also passes pressure and flux checks. Its boosted-to-unboosted magnetic energy ratio is 0.9943. Relative magnetic vector L1 across the pair increases from 4.02% with ten steps to 7.83% with distortion. Against AthenaK, distortion improves density error by 2.0% while raising magnetic error by 1.5%. One quadrature sample was missed and no output cells were empty.

## Blast pressure and storage precision

The [input reconstruction](../scripts/ale_blast_start.py) uses all 15 archived blast specifications for 32² through 512² and field parameters 0, 50 and 100. It reconstructs the projected degree 2/1 initialization from the 8×8 subcell samples per comparison cell. Density is initially one, so pressure is proportional to specific thermal energy. The bilinear pressure minimum lies at a corner. All reconstructed corner pressures are at least 0.1 to rounding, and the predicted cell means agree with the initial snapshots within storage precision. At 128² the logged negative thermal energy before the first transfer therefore originates during the Lagrangian evolution. The first transfer increases its magnitude. This locates two weaknesses in the tested configuration without identifying the exact Runge–Kutta stage.

[Checks of 129 saved fields](mhdale-blast-start.csv) count 8,048 negative pressure observations across cells and outputs. Allowing a full float32 spacing in the direction most favorable to pressure for every stored conserved variable still leaves all 8,048 negative. All ten magnetized runs have negative final pressure somewhere. At 512² this affects 708 cells (0.270%) for B=50 and 588 (0.224%) for B=100. Summing only the negative sampled thermal energy gives deficits of 0.045% and 0.074% of initial thermal energy respectively. These deficits are instantaneous quantities, not accumulated losses. The unmagnetized runs all have positive final pressure but show transient failures at 32², 64² and 128².

The material update (`MHD_solver.cpp`, line 598) takes the maximum of zero and the quadrature value of specific internal energy in a temporary array used to calculate pressure and signal speed. This allows evolution to proceed without enforcing positivity of the stored energy polynomial. Completion alone cannot establish physical validity.

## Shear layer thickness before roll-up

The [measurement](../scripts/ale_kh_width.py) restricts conserved quantities to a common 64² grid. Use the ratio of x-averaged x momentum and density as U(y). For the two layers with streams ±1, the mean momentum thickness per layer is the integral of (1 − U²)/8 over the unit box. Subtract the initial thickness for each run and the corresponding change in AthenaK 4096². Express the difference as a fraction of the initial reference thickness (0.02513).

| Original uniform KH at t = 0.6 | Excess thickening | Seeded velocity growth relative to reference |
|---|---:|---:|
| 64² | 36.4% | 68.8% |
| 128² | 13.0% | 86.5% |
| 256² | 5.3% | 91.7% |

The [saved fields](mhdale-kh-width.csv) lack a 512² sample at t = 0.6 and a 256² sample at t = 1. At t = 1 all three 64² conservation variants agree within 0.01 percentage point on excess thickening and reach 44.3% of reference growth. At 512² the original run reaches 104% of reference growth while retaining 6.2% excess thickening. The averaged profile includes the physical displacement of a growing wave. The association across resolutions motivates the controlled viscosity comparison and cannot isolate damping by itself.

## Planar field loop and magnetic degree

![Measured return error and predicted initial representation error](mhdale-loop.png)

The [suite target](../sherlock_sweep/src/problems.jl) is the average of two CT faces for each magnetic component. A second target integrates the continuous loop over each cell. Both describe passive translation. Weak Lorentz forces can produce real departures. Measure the return to the run's own initial field separately.

The [saved solver outputs](mhdale-loop-translation.csv) span 73 frames on five grids. At 128² the degree-3 field starts 0.6316% from the suite target, ends 0.6316% away and differs from its own start by 0.000309% after two periods. Its relative L1 discrepancy from the analytic cell averages ranges up to 0.4932% across 21 frames. At 512² only four outputs are available. Across all grids the final differences from the run's own start stay below 0.00055%. These comparisons test the planar loop with zero vertical velocity.

The [projection calculation](../scripts/ale_loop_projection.py) takes the curl of the tensor Gauss–Lobatto interpolant of the supplied potential on each element and averages the result on the same 8 × 8 samples per cell as the driver. It reproduces all five stored degree-3 initial fields within 2.4 × 10⁻⁸ in relative L1. [The moving reference](../scripts/ale_loop_translation.py) uses line integrals of the potential on cell edges, clipped at the loop radius. Independent numerical integration with 512 midpoints per edge agrees within 6.1 × 10⁻⁸ relative L1 on four checks including off-grid shifts.

| Potential degree at 128² | Predicted initial error against suite | Predicted initial error against analytic cell average |
|---|---:|---:|
| 2 | 0.333% | 0.490% |
| 3 | 0.632% | 0.392% |
| 4 | 0.445% | 0.135% |
| 6 | 0.453% | 0.058% |
| 8 | 0.464% | 0.047% |

[Projection results](mhdale-loop-projection.csv) favor degree 4 over the baseline on both measures. Degree 2 improves the suite score while worsening the continuum score. Degree 6 tests further accuracy at increased quadrature and magnetic degrees of freedom. Degree 8 gives diminishing gains at 128² and needs a sampling check before any solver trial.

Sherlock [job 57119485](../sherlock_mhdale/loop/loop.sbatch) follows 57119091. Two serial eight-rank tasks test degrees 3, 2, 4 and 6 at 64² and 128² with the stock solver, distortion trigger, viscosity enabled and velocity degree 2. Compare degrees 3 and 4 with the scheduled fixed-cadence controls in 57110193. [Check](../sherlock_mhdale/loop/loop.py) initial projections, divergence, mean flux, positivity, return error and elapsed time. A zero-remap run has no native transfer extrema to inspect. Recheck all saved frames against the analytic translation before selecting a degree. Keep the original suite target for comparability.

## First 128² entropy block

The first three 128² trials of 57116427 passed the sampled state and divergence checks. The two distortion-triggered runs never remapped. Across 21 outputs each, [density errors](mhdale-entropy-sampling.csv) averaged 3.217 × 10⁻⁵ for degree 2/1 and 5.028 × 10⁻⁶ for degree 4/3. Translating the starting polynomials and applying the same sampling rule predicts 3.214 × 10⁻⁵ and 4.963 × 10⁻⁶. The higher degree reduces measured error by a factor of 6.4 at 1.52 times the runtime (388 versus 255 seconds). The fixed ten-step degree 2/1 run took 332 seconds with 109 remaps. These timings are single observations pending reverse-order repeats. These two setups also change element width. The positive-only fit remains a prediction pending 57118516.

## Rotated shock initialization

The [ten baseline runs](mhdale-shock.csv) have positive sampled pressures and positive recorded transfer extrema. The shock-normal component should be 0.75 in either orientation. On the rotated tube the initial peak absolute error is 0.075043 on **every** grid from 32² through 512². Its spatial mean absolute error halves under refinement as the affected fraction shrinks. The aligned initial field has zero measured normal error. At 128² the rotated peak falls to 0.01718 at the final time. Native divergence stays below 4 × 10⁻¹² there. A divergence-free polynomial can still break the symmetry of the continuum shock.

In coordinates u and v from −1 to 1 on a diagonally cut element, the potential is a constant plus a signed multiple of |u+v|. The default tensor cubic interpolates the corner kink across the diagonal. The [private projection](../sherlock_mhdale/shock/patch.py) replaces that shape inside cut elements with

    1 + uv + (1 − u²)(1 − v²)(−3/4 + 5uv/4).

The boundary values coincide with the exact potential. The [quadrature check](../sherlock_mhdale/shock/projection.py) verifies orthogonality of the gradient residual to the gradients of all four independent cubic interior basis functions. This minimizes squared magnetic error for fixed traces. It also verifies exact mean fields in each of the four subcells. The predicted peak error in the sampled normal field falls to 0.000254 at 8 × 8 samples per cell and 0.0000616 at 16 × 16. The RMS vector field error inside a cut element drops much less, from 0.457 to 0.414. A large change in one diagnostic need not imply a large change in solution accuracy.

Sherlock [job 57120065](../sherlock_mhdale/shock/shock.sbatch) follows 57119485. The eight-rank trial at 64² and 128² compares default and distortion-triggered transfers on both orientations. For the rotated case it adds a byte-for-byte control against stock, both transfer schedules with the projection, and a degree-4 potential with the original interpolation. The [checks](../sherlock_mhdale/shock/compare.py) track seeded input specifications, normal field, transverse scatter within each plane, energy drift, density and vector magnetic errors against restricted AthenaK 4096². Treat the projected variant as a problem-specific initialization experiment.

## Degree screening update

The [transfer checks](mhdale-degree-screen.csv) cover 69 archived configurations. The [updated cost calculation](../scripts/ale_degree_cost.py) excludes the rotor and B=50 blast from paired curves. At 64², 128² and 256² the degree 4/3 rotor has positive internal energy at every recorded transfer with minima 0.04965, 0.10929 and 0.09882. Both degree 2/1 starts have negative minima on all three grids. Favor 4/3 for the next rotor comparison pending checks between remaps. Degree 4/3 still fails in all three magnetized blasts. For the aligned Brio–Wu tube all nine settings pass these checks and degree 2/1 remains less costly at matched density error.

## Orszag–Tang refinement

The 128² validation control reached t = 0.5 with 71 transfers and passed sampled and native transfer checks. Relative to 64² on eight ranks, density L1 fell from 0.08312 to 0.05494, magnetic L1 from 0.15794 to 0.09940 and absolute total-energy drift from 0.164% to 0.0954%. The signed total-energy change at remaps alone was −0.0958% of initial energy. One sample at most was missing from an output, with no empty cells. This comparison isolates grid refinement within the original ten-step schedule.

## Higher-order rotor follow-up

Sherlock [job 57120327](../sherlock_mhdale/thermal/degree.sbatch) follows 57120065. Each of the 64² and 128² blocks compares stock degree 4/3 to an instrumented build with the same inputs and requires all 16 sampled states to match byte for byte. Test the distortion trigger at degree 4/3 and a separate degree-2 energy polynomial on the degree-2 velocity, degree-1 density mesh. The latter keeps the original input fit. If the instrumented 4/3 control shows a nonpositive value, add a trial of the thermal limiter at this degree.

The [additional diagnostics](../sherlock_mhdale/thermal/edges.py) inspect a 9 × 9 grid including edges and corners inside each element, along with the usual integration points, initially, after each accepted step before transfer and after each transfer. [Record](../sherlock_mhdale/thermal/degree.py) the minimum Bernstein coefficients too. Positive coefficients certify positivity on the whole element for a positive mapping Jacobian. A negative coefficient alone is inconclusive. These checks do not cover intermediate Runge–Kutta stages. The extra scans affect elapsed time, so use the uninstrumented build for production timing.

## Time-resolved Orszag–Tang check

[Time histories](mhdale-ot-history.csv) and [summaries](mhdale-ot-summary.csv) use AthenaK and RAMSES 4096². [Restrict](../scripts/ale_ot_history.py) conserved quantities from their saved 256² averages before computing velocities. Verify agreement with directly restricted fields where available. Integrate relative L1 over time by the trapezoidal rule and divide by the duration. Count wins against the ten-step control after the initial frame. These frames are correlated and do not represent independent trials.

At 64², the twenty-step schedule lowers time-averaged density, magnetic and velocity errors by 4.62%, 4.00% and 4.21%, respectively. Each error is smaller at 19 of 20 post-start outputs using either reference. With distortion triggering, the corresponding errors rise by 1.85%, 1.48% and 1.64%. The density and velocity errors never beat the control after the start, and magnetic error does so once. The energy drift comparison favors distortion at this grid size.

At 128² distortion increases the mean density, magnetic and velocity errors by 0.81%, 0.50% and 0.95–0.96% against both references. It improves these errors at 7, 8 and 7 of 20 post-start outputs. The two runs pass the sampled and transfer checks. Elapsed times were 641 and 701 seconds for distortion and ten steps on separate allocations.

The [native energy history](mhdale-ot-energy.csv) shows why the final drift alone overstates the improvement. Distortion gives 92 transfers with 51 positive and 41 negative changes. The control has 71 with 19 positive and 52 negative. Absolute final drift drops from 0.09545% to 0.00409%, a factor of 23.3. The sum of absolute energy changes during transfers drops from 0.1181% to 0.0608%, a factor of 1.94. The largest individual jump falls from 0.00661% to 0.00153%, while peak drift across all records falls from 0.09545% to 0.01275%. The distortion trigger reduces the size of the jumps, and opposite signs also cancel. All percentages in this paragraph use the initial total energy.

## GEM flux and field reversals

![Field along a current sheet and two GEM flux diagnostics](mhdale-gem.png)

[Histories](mhdale-gem-history.csv) · [Flux summary](mhdale-gem-summary.csv) · [Analysis](../scripts/ale_gem.py) · [Plot](../scripts/plot_ale_gem.py)

The periodic ideal-MHD adaptation has no explicit resistivity or Hall term. Its initial nominal X-to-O potential difference is 0.20 in units of B₀ dᵢ. Regard late-time numerical reconnection as a method sensitivity. Neither a larger unsigned flux nor agreement with one code alone establishes a more accurate ideal solution.

The [measurements](../sherlock_mhdale/gem/flux.py) use the average of Bᵧ in the two rows straddling each sheet. Average both sheets after aligning polarities. The suite's unsigned measure integrates |Bᵧ| over the full sheet and multiplies by half the physical box length. The signed measure takes half the difference between the two half-box integrals of Bᵧ and scales by the physical length. It estimates the potential difference between x = 0 and 1/2. The third measure subtracts the small mean field on each cut and takes the range of its cumulative integral, allowing extrema to shift. The last two measures are diagnostics for this geometry. They do not locate moving magnetic nulls.

| At Ωᵢ t = 40, sampled at 512² | Unsigned | Signed | Potential range | Sign changes | Above 10% |
|---|---:|---:|---:|---:|---:|
| MHD-ALE 2/1 fit | 0.203 | 0.203 | 0.203 | 2 | 2 |
| RAMSES best | 0.213 | 0.213 | 0.213 | 2 | 2 |
| AthenaK best | 0.340 | 0.215 | 0.260 | 23 | 14 |
| Athena++ best | 0.518 | 0.356 | 0.367 | 21 | 15 |
| AthenaK 4096² restricted | 0.463 | 0.235 | 0.237 | 61 | 41 |

Count sign changes around the periodic line, then repeat after removing samples below 10% of each sheet's peak absolute Bᵧ. Counts are means over the two sheets. They cannot by themselves identify magnetic islands. At the same sampling resolution the signed gap between MHD-ALE and restricted AthenaK is 87.7% smaller than the unsigned gap. The remaining signed gap is 0.032. Using a four-row extrapolation of Bᵧ changes the two unsigned values to 0.201 and 0.475, respectively. The fine AthenaK run before restriction measures 0.501, demonstrating additional sensitivity to averaging.

Within the MHD-ALE degree 2/1 fit, final unsigned flux decreases from 0.2453 to 0.2183, 0.2069 and 0.2029 as the grid doubles from 64² to 512². Degree 4/3 gives 0.2626, 0.2208 and 0.2073 through 256². The difference in the two degrees at 256² is only 0.00042. There is little support for choosing the more expensive degree on this diagnostic alone.

Sherlock [job 57120521](../sherlock_mhdale/gem/gem.sbatch) follows 57120327. Run the 128² control, distortion and twenty-step schedules on eight ranks. The [instrumentation](../sherlock_mhdale/gem/patch.py) evaluates A_z at the four nominal points by inverse element mapping with periodic images. The [audit](../sherlock_mhdale/gem/check.py) requires coverage, consistent copies, the analytic initial value, all 41 control snapshots equal to the archived eight-rank outputs, and a complete history of transfers and accepted steps. Separate equal-time jumps in the potential differences from changes during evolution. The latter can include motion relative to these fixed points.

## Localized KH and the upper-layer field

The initial periodic field has a nonzero tail. The [saved-frame check](../scripts/ale_localized_flux.py) first reproduces the reported RMS and peak field in the fixed upper strip |y − 0.75| < 0.1. For the **signed** integral of Bₓ in that strip, the ideal induction equation gives a boundary rate equal to the x-integral of vₓBᵧ − vᵧBₓ at the upper boundary minus that at the lower one. The [measurements](mhdale-localized-flux.csv) reconstruct this rate from averaged conserved fields at intervals of 0.1 and test coarser sampling and an alternative spatial interpolation.

| Grid and schedule | Signed change through t = 3 | Boundary integral | Using alternate frames | Final sampled whole-box error |
|---|---:|---:|---:|---:|
| 64² ten steps | 0.141% | 0.140% | 0.144% | 0.124% |
| 64² distortion | 0.277% | 0.222% | 0.266% | 0.368% |
| 64² twenty steps | 0.160% | 0.229% | 0.255% | 0.244% |
| 128² archived ten steps | 35.83% | 51.14% | 69.88% | 0.010% |
| AthenaK 4096² averaged to 128² | 27.53% | 14.51% | 34.20% | <0.001% |

All columns are fractions of the prescribed total horizontal flux, 0.00189. At 64² the sampled global discrepancy is comparable to the strip signal even though the three native mean fields stay within 2 × 10⁻¹⁷ of their starts. The close match for ten steps is consistent with transport, but it cannot rule out cancellation. At 128² the recovered boundary integral is sensitive to output cadence for both solvers. Neither a large upper-layer field nor the residual of the sampled budget establishes spurious leakage.

Sherlock [job 57120596](../sherlock_mhdale/localized/strip.sbatch) follows 57120521. Replay the three 64² schedules with [native quadrature](../sherlock_mhdale/localized/patch.py) and require all 31 saved states per run to match their validation counterparts byte for byte. Use a smooth window with unit weight within 0.07 of y = 0.75, zero beyond 0.13 and integral 0.20. This changes the spatial weighting from the hard cut above. [Separate](../sherlock_mhdale/localized/check.py) equal-time jumps from changes over accepted steps. For magnetic energy also integrate advection, stretching and compression. Report any residual separately. The additional diagnostics preclude timing comparisons.

The first two completed reverse-order pairs at 128² reproduce all 21 density-wave state files per pair byte for byte. Degree 4/3 at fixed cadence took 503 and 497 seconds. Degree 2/1 with distortion triggering took 255 and 251 seconds. Mean density L1 was 5.022 × 10⁻⁶ and 3.217 × 10⁻⁵, respectively. This pair changes both degree and cadence. Within degree 4/3 the first distortion run took 388 seconds and gave 5.028 × 10⁻⁶, about 0.14% higher mean error than the ten-step cadence.

## Orszag–Tang decision at 128²

All three schedules pass the transfer, sampled pressure, divergence and mean-flux checks. The twenty-step run finishes with 40 transfers. Against both independent references it improves all three field errors relative to the ten-step control at every one of 20 post-start outputs. Its time-averaged density, magnetic and velocity errors fall by 3.40%, 2.80–2.81% and 2.97%. This corroborates the direction of change at 64². Its single measured runtime increases from 701 to 809 seconds (+15.5%). Absolute energy drift falls from 0.0954% to 0.0730%, compared with 0.00409% under distortion triggering.

[Matched-error timing estimates](mhdale-ot-cost.csv) use [logarithmic interpolation](../scripts/ale_ot_cost.py) across the shared time-averaged error interval between 64² and 128². The twenty-step cost relative to ten steps spans 0.956–1.005 for density, 0.987–1.035 for magnetic field and 0.979–1.027 for velocity across both references. With distortion triggering the ranges are 0.944–1.007, 0.933–0.993 and 0.948–0.999. These are single-run timings on separate allocations at just two grid sizes. Prefer twenty steps for fixed-grid field accuracy and distortion for energy conservation. Withhold a cost ranking until repeat timings or finer grids support one.

## Fast and slow wave damping

The [archive audit](mhdale-moretests-physical.csv) found no nonpositive values at the sampled or transfer checks for either wave at 32² through 512². The [analysis](../scripts/ale_waves.py) measures the complex density coefficient at (1,2) relative to the exact simple wave at the same time. Divide that ratio by its initial value to remove the starting amplitude and phase offsets. The last column instead divides the final absolute density error summed over cells by the sum of |ρ_exact − 1|. This exposes errors hidden by the unit background.

| 128² wave | Amplitude loss | Relative phase change | Share of squared residual in fundamental | Relative fluctuation L1 |
|---|---:|---:|---:|---:|
| Fast | 11.28% | −0.192° | 92.4% | 11.48% |
| Slow | 17.35% | +0.117° | 95.5% | 17.53% |

At 512² the losses fall to 2.96% and 4.63%. [Final measurements](mhdale-wave-summary.csv) and [available frames](mhdale-wave-history.csv) support damping as the dominant error. They cannot separate artificial viscosity from projection or time integration. Sherlock [57121038](../sherlock_mhdale/waves/wave.sbatch) follows 57120596. For each wave at 64² and 128² compare viscosity on and off with ten-step and distortion-triggered remapping at degree 2/1 and with distortion triggering at degree 4/3. The [checks](../sherlock_mhdale/waves/pilot.py) require matching reference files, identical starts within degree and reproduction of all archived 128² control states. The 64² archive used four ranks and the pilots use eight.

## Tóth shock and the initial velocity

The [thermal audit](mhdale-moretests-physical.csv) found negative specific internal energy before and after every recorded transfer in all five Tóth runs. Only the 512² run had negative sampled pressure. At 128² the minimum specific internal energy was already −36.59 before the first transfer at t = 0.00022952 and fell to −45.97 immediately afterward. A remap change alone cannot prevent that first occurrence.

The [independent reconstruction](../scripts/ale_toth_initial.py) reproduces every initial normal momentum cell average within 5.3 × 10⁻⁷ on all five grids. Density is one. Nodes exactly on the diagonal jump take the +10 state. The quadratic interpolant gives sampled velocities from −12.80 to +11.82 and a spurious box mean of 6.640625/N. Exact integration of the initial polynomial gives 20/(3N) instead of the prescribed zero. The bias halves with refinement while the overshoot persists.

[Initialization predictions](mhdale-toth-initial.csv) show that assigning zero at the jump removes the net momentum but leaves extrema of ±11.89. Using bilinear interpolation on the cut elements also bounds the jump region by ±10. The separate smooth periodic return retains a small interpolation overshoot. Both changes alter the initial kinetic energy, so measure errors and energy drift separately. Neither prediction establishes the cause of the thermal failure.

Sherlock [57121115](../sherlock_mhdale/toth/toth.sbatch) follows 57121038. At 64² and 128² compare stock, a diagnostic replay, midpoint and bilinear starts. Cross original and bilinear velocities with half CFL, piecewise constant energy and an experimental heat limiter separately. [Verify](../sherlock_mhdale/toth/check.py) the initial velocity, reproduce stock output, check the thermal polynomial on accepted steps and after remaps, record any energy borrowed from other elements, and compare final fields with the restricted AthenaK 4096² reference. The [velocity change](../sherlock_mhdale/toth/velocity.py) is confined to this private build. Timings include diagnostic work.

## Entropy decision after both repeat blocks

All 16 runs of 57116427 passed the [independent checks](../scripts/ale_entropy_check.py). Each reverse-order repeat reproduced all 21 saved states byte for byte. The [measurements](mhdale-entropy.csv) include 336 frames in all. No sampled pressure or density or recorded transfer minimum was nonpositive. Maximum absolute native total-energy drift was below 10⁻⁷ percent.

At 128² the distortion trigger avoids all 109 remaps at either degree. Degree 4/3 takes 388 and 385 seconds compared with 503 and 497 seconds on the ten-step schedule. Its mean density error rises only 0.14%. With distortion triggering, degree 4/3 gives 6.40 times smaller mean error than degree 2/1 at 1.53 times the mean cost. Prefer **degree 4/3 with distortion triggering** for accurate entropy advection. Uniform translation keeps the mesh regular and this result has limited bearing on sheared flows.

[Matched-error estimates](mhdale-entropy-cost.csv) interpolate log time against log density error between 64² and 128² on eight ranks. The [calculation](../scripts/ale_entropy_cost.py) bounds repeat sensitivity by pairing fastest and slowest times at each grid. Comparing the two distortion settings, degree 4/3 takes 23–25% of degree 2/1 time over the narrow overlapping mean-error range of 3.22–3.75 × 10⁻⁵. Using final error instead gives 64–72% over its own overlap. Worst-frame errors have no overlap between degrees. These ranges describe two repeat timings and interpolated resolutions, without statistical confidence bounds.

## Uniform KH against two time-resolved references

The [comparison](../scripts/ale_kh_references.py) now uses all 31 times from both 4096² solutions restricted to 128². Rank the five 128² remap settings separately for density and magnetic vector L1. The entire order agrees between AthenaK and RAMSES for each field at all 30 post-start outputs. The ranking changes with the chosen time. Distortion gives the lowest magnetic error at t = 1 and the local density limiter at t = 3.

The [seeded velocity growth ratios](mhdale-kh-references.csv) at t = 1 are 0.705464 against AthenaK and 0.705458 against RAMSES for the ten-step control. With distortion the ratios are 0.720412 and 0.720406. The two reference growth factors differ by at most 0.033% through t = 3. This supports the early growth deficit independently of which reference we use. It does not establish that either reference is exact.

[Time averages](mhdale-kh-reference-summary.csv) weight all 30 post-start outputs equally. At 128² distortion triggering gives the lowest density error at all 30 times and the lowest magnetic error at 21. Relative to the ten-step control its mean errors drop by 4.91% and 2.72–2.73%, respectively. The twenty-step schedule lowers magnetic error at all 30 times but only by 1.05% on average against AthenaK. When we omit each contiguous third in turn, distortion retains the density lead in all three comparisons and the magnetic lead in two. At 64² its mean magnetic improvement is only 0.15% and reverses in the last third. These time samples are correlated and the counts describe consistency within a trajectory.

## Which magnetic scales recover under KH refinement?

[Figure](mhdale-kh-bands.png) · [Measurements](mhdale-kh-bands.csv) · [Analysis](../scripts/ale_kh_bands.py)

At t = 3, average the conserved fields to 64², remove the mean magnetic vector and transform both components. Separate radial wavenumber k in cycles per box into 0 < k ≤ 8, 8 < k ≤ 16 and k > 16. These correspond to wavelengths of at least eight, four to eight, and under four common-grid cells. Compare the power ratio and normalized real inner product of the two fields per band. Parseval checks ensure that band errors sum to the squared spatial fluctuation error. These diagnostics describe scales represented on the common grid only.

At 512² the ten-step run recovers 97.3% of the large-scale reference energy with correlation 0.982 against AthenaK. The short wavelengths recover 92.2% of the power with correlation 0.711 and contribute 58.9% of the squared error. RAMSES gives 91.6%, 0.707 and 58.9% for that band. A similar amount of energy can occupy different locations or field orientations. At 64² the experimental magnetic correction increases short-wave power from about 17% to 20% of reference while the large scales stay near 7%. That explains why the correction alone has little effect on the resolved field.

## Shear-sensitive viscosity at 64²

[Figure](mhdale-sensor.png) · [Results](mhdale-sensor.csv) · [Independent checks](../scripts/ale_sensor_results.py)

Sherlock 57116519 completed all three uniform KH trials. All used eight ranks, the same initial state, ten-step remap interval and linear artificial viscosity. In this private solver variant, multiply the quadratic term by the capped divergence sensor, with a minimum multiplier of 1, 0.1 or 0. A zero floor still allows quadratic viscosity in compressive flows. The control reproduced the earlier uncorrected prototype's 31 states and its entire native energy and mean-field history byte for byte, including 4,460 accepted steps and 445 transfers.

| Minimum multiplier | Growth / reference at t = 1 | Mean density L1 | Mean magnetic L1 | Final magnetic L1 | Total energy drift | Seconds |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.443 | 0.006992 | 0.5113 | 0.9764 | −0.00777% | 489 |
| 0.1 | 0.796 | 0.003069 | 0.3539 | 1.0710 | −0.02355% | 497 |
| 0 | 0.900 | 0.002296 | 0.2493 | 0.9556 | −0.05216% | 500 |

Mean errors use 30 equally spaced post-start outputs and AthenaK 4096² restricted to the comparison grid. The zero floor lowers mean density and magnetic error by 67% and 51% against either AthenaK or RAMSES. It improves density at every time and magnetic error at 29 of 30, with t = 0.4 the exception. The 0.1 case improves magnetic error until the final frame. Its worst output missed one quadrature sample and had no empty cells. All three pass the sampled pressure and density, recorded transfer minima and divergence checks. Timings are single measurements.

From t = 0 to 0.1 the sampled thermal gain drops from 0.00850 to 0.000206 at zero floor. The first crossing of seeded rms velocity 0.20 moves from t = 2.015 to 1.325, compared with 1.283 for AthenaK. The step counts change with the sensor, so use the pending matched-step experiment to isolate that effect. At t = 3 the large-scale magnetic fluctuation power rises from 7% to 88% of reference, and its spatial correlation from 0.57 to 0.80. Short-wave power reaches 71% with correlation −0.014. The late field remains poorly located on those scales.

Carry the zero floor forward as an experimental candidate. The original time-step estimator responds to the new viscosity. It also matters that the flow develops stronger fields and sharper gradients. Net energy jumps at remaps account for −0.052158 percentage points of the −0.052163% drift. [Job 57122054](../sherlock_mhdale/shear/refine.sbatch) tests all three settings at 128² on KH and Orszag–Tang. Each control must match all [archived frame hashes](../sherlock_mhdale/shear/archive.json) before its variants proceed. [Job 57122423](../sherlock_mhdale/shear/combined.sbatch) follows it, testing the two global conservation corrections at zero floor on 64² KH. [Require identical control states and audit history](../sherlock_mhdale/shear/combined.py) and check energy, momentum, positivity and field accuracy. Separately, stock viscosity-off task 57110193_4 started after the sensor test.

## Stock viscosity choice for smooth KH

[Ten-step comparison](mhdale-kh-viscosity-control-64.png) · [Checks and analysis](../scripts/ale_kh_viscosity.py) · [Summary](mhdale-kh-viscosity.csv) · [History](mhdale-kh-viscosity-history.csv)

Task 57110193_4 tests the existing ABEL_VISC=0 option at 64² with degree 2/1, degree 3 potential and a ten-step interval. Its executable, initial specification, all sampled initial values and eight ranks match validation control 57108399_12. The solver log confirms viscosity off. All sampled pressures, densities and transfer minima are positive. The peak native divergence error is below 5 × 10⁻¹³. This choice concerns the smooth shear problem only. No result here justifies disabling shock protection in general.

At t = 1 the seeded growth reaches 99.83% of AthenaK's, up from 44.31%. The crossing of rms seeded velocity 0.20 occurs at t ≈ 1.283 in both the viscosity-off run and the reference, compared with 2.015 in the original. Crossing times use linear interpolation of outputs separated by 0.1. Over 30 post-start frames the mean density, velocity and magnetic vector L1 errors fall by 92.4%, 90.2% and 55.2%. These changes agree to within 0.03 percentage points between AthenaK and RAMSES. The viscosity-off run took 321 seconds against 509 in the original on separate allocations. It needed 1,980 rather than 4,460 accepted steps and 197 rather than 445 transfers. Total energy drift decreased in magnitude from 0.00777% to 0.00207%. Changing viscosity affects the timestep estimate and thus the physical interval between transfers.

Both references show a smaller magnetic error at 29 of 30 times. At t = 3 it rises from 0.976 to 1.096 against AthenaK. Fluctuations above 16 cycles per box have 95% of the reference magnetic power but spatial correlation of just 0.072. The [filter test](../scripts/ale_kh_filter.py) averages the two magnetic vectors before taking errors and shifts the averaging blocks through every integer-cell origin in the periodic box. At 32² the viscosity-off endpoint wins at two of four origins. At 16² it wins at all 16, and at 8² at all 64 against both references. [These results](mhdale-kh-filter.csv) support better large-scale agreement. Keep the unfiltered errors for rankings.

The independent [stock follow-up](../sherlock_mhdale/shear/stock.sbatch) 57122921 follows 57122423. With both ten-step and distortion-triggered schedules, test viscosity off in 64² boosted and localized KH against existing viscosity-on controls. Also cross both schedules with viscosity on and off for uniform KH with degree 4/3 and degree 5 potential. [Verify](../sherlock_mhdale/shear/stock.py) the specification, initial state within degree, solver settings, transfer positivity, mean field, divergence and endpoint errors. Keep boost invariance distinct from accuracy.

### Distortion trigger with viscosity off

[Matched 64² figure](mhdale-kh-viscosity-distortion-64.png) · [Plot script](../scripts/ale_kh_viscosity_plot.py)

Task 57110193_7 also passed. It missed one quadrature sample in the worst output, with no empty cells. At fixed distortion threshold 1.25, switching viscosity off raises growth at t = 1 from 45.47% to 99.83% of reference. Mean errors against AthenaK fall 92.7% for density, 90.6% for velocity and 57.8% for the magnetic vector. RAMSES yields the same conclusions. Wall time decreases from 458 to 316 seconds on separate allocations. The magnitude of total-energy drift decreases from 0.01004% to 0.00490%. The viscosity-off run takes 1,860 steps and **more** remaps (228 vs 153) as the shear grows faster. Magnetic error is smaller at 29 of 30 times. Its final value rises from 0.993 to 1.029, but after averaging to 32² the viscosity-off result wins for all four block origins.

With viscosity off, switching from ten steps to distortion reduces mean magnetic error from 0.229 to 0.215, mean velocity error from 0.0307 to 0.0284, and mean density error from 0.000534 to 0.000487. The ten-step schedule gives smaller absolute energy drift (0.00207% vs 0.00490%). Short-wave pressure differences warrant further study. For radial wavenumbers above 16, the RMS pressure residual over the 30 frames divided by the reference RMS in that band increases from 1.15 to 1.49 when viscosity is disabled under distortion triggering. Pressure here is reconstructed from averaged conserved variables. Use viscosity off with distortion as the lead **smooth KH** option for full-history field accuracy, subject to 128² confirmation. Do not treat this as an endpoint or shock recommendation.

## Pressure error on smooth KH

[Pressure analysis](../scripts/ale_kh_pressure.py) · [Measurements](mhdale-kh-pressure.csv)

For each of 30 post-start outputs recover pressure from the cell-averaged conserved quantities. Compute the RMS difference across all cells and times, then repeat using only radial wavenumbers above 16 cycles per box on the 64² grid. Under distortion triggering, switching viscosity off reduces full-field pressure RMS error from 0.20667 to 0.01111. The short-wave contribution increases from 0.00504 to 0.00653 and accounts for 34.6% of squared error with viscosity off. Its RMS exceeds the pressure signal in that band by a factor of 1.49. The ten-step pair behaves similarly.

Two checks put these numbers in context. The 4096² AthenaK and RAMSES solutions disagree by 0.000216 in the short-wave band. Computing AthenaK pressure from restricted 128² states before averaging to 64² instead of recovering it after averaging changes the band by 0.000448 RMS. Neither comparison bounds the effect of sampling the evolving finite-element state. Full-field pressure improves while short-wave structure remains uncertain.

## Localized KH refinement at 128²

[Field history](mhdale-localized-history.csv) · [Summary](mhdale-localized-summary.csv) · [Calculation](../scripts/ale_localized_history.py)

Tasks 57108399_27 and _28 passed. The control reproduces all 31 archive frames, diagnostics and native audit byte for byte. Distortion triggering reduces density, velocity and magnetic vector L1 at all 30 post-start times against the restricted AthenaK reference. The respective mean reductions are 5.2%, 6.4% and 2.0%. The magnetic advantage does not persist at 64², where the mean error instead rises 0.3%. In the 128² pair the transfer count drops from 910 to 187. Absolute total energy drift falls from 0.01384% to 0.00574% even as cumulative magnetic loss at transfers rises from 54.3% to 61.8% of final magnetic energy. The measured runtimes differ by less than 1%.

The signed horizontal flux change in the upper strip first reaches 10% of the initial box flux at about t = 2.13 in AthenaK, 2.36 in the control and 2.34 with distortion. Times are interpolated from outputs spaced by 0.1. Neither schedule reaches that threshold at 64². By t = 3 both 128² runs overshoot the reference change of 27.53%, reaching 35.83% and 35.52%. The [strip budget](mhdale-localized-flux.csv) still depends strongly on temporal sampling. These crossings measure the arrival of field in the strip and do not isolate numerical leakage.

Task 57108399_29 completed the 128² comparison. Twenty steps made 465 transfers and gave the lowest final magnetic L1 (1.4490 versus 1.4531 for distortion and 1.4563 for ten steps). Distortion beat twenty steps on magnetic error at 24 of 30 post-start outputs and on density and velocity at all 30. The mean magnetic errors were 0.67795, 0.68502 and 0.69188 for distortion, twenty and ten steps respectively. Twenty steps reached the strip threshold at t ≈ 2.35. Across the three schedules [80–81% of the net magnetic energy lost during transfers](mhdale-magnetic-scale.csv) accumulated after t = 2.5. All three still substantially underpredict growth at t = 1 (70–72% of reference). Check viscosity before fine tuning the trigger.

## Ten-step viscosity-off result at 128²

[Field comparison](mhdale-kh-viscosity-control-128.png) · [Time histories](mhdale-kh-viscosity-history.csv) · [Peer comparison](mhdale-kh-peers.csv) · [Pairwise checks](mhdale-kh-peer-pairs.csv)

Task 57110193_14 passed sampled and transfer positivity, mean-field and divergence checks. The worst output missed one quadrature sample with no empty cells. The [same-build validation](../scripts/ale_kh_build_check.py) 57108399_30 reproduced all 31 earlier control frames, the magnetic audit and diagnostics byte for byte. The initial states are byte identical and the specifications differ only by unused parameters for Tóth and Fadeev. Avoid timing claims until matched repeats. Accepted steps decreased from 9,249 to 3,703 and transfers from 924 to 370. Native total-energy drift improved from −0.02432% to −0.00538%. Seeded growth at t = 1 rose from 70.55% to 99.99% of the AthenaK reference.

| 128² setup | Mean density L1 | Mean velocity L1 | Mean magnetic L1 | Final magnetic L1 |
|---|---:|---:|---:|---:|
| MHD-ALE with viscosity | 0.003695 | 0.14153 | 0.43473 | 1.1220 |
| MHD-ALE without viscosity | 0.000188 | 0.00555 | 0.06594 | 0.2730 |
| Athena++ PPM/HLLD | 0.000121 | 0.00414 | 0.10498 | 0.3076 |
| AthenaK PPM4/HLLD | 0.000147 | 0.00699 | 0.11981 | 0.3626 |
| RAMSES MonCen/HLLD | 0.000141 | 0.00858 | 0.13473 | 0.3952 |

The [calculation](../scripts/ale_kh_peers.py) uses the 30 post-start outputs at equal times, first repeat, unit box and seed 42. Divide each sum of vector differences in Euclidean norm by the corresponding sum of reference norms. Form velocity after restricting conserved variables. The table uses AthenaK 4096² and each peer's suite best preset. Both this preset and the matched preset in each CT code have higher magnetic error than the viscosity-off run at all 30 times against either 4096² reference. This is one correlated trajectory at fixed nominal resolution. Athena++ gives smaller velocity and density errors. The magnetic lead reverses at 64², where all three best presets give lower mean magnetic error than either tested stock viscosity-off schedule. No cost or general code ranking follows from this comparison.

At 128² the [pressure check](mhdale-kh-pressure.csv) gives full-field RMS error of 0.00410 without viscosity versus 0.11353 with it. For k > 32 the RMS residual relative to the reference signal drops from 1.303 to 0.652. This differs from the short-wave penalty on the coarser grid. The cutoff here is tied to numerical resolution and changes in physical units between grids.

Sherlock [57125464](../sherlock_mhdale/shear/fine.sbatch) follows 57122921. Test the same ten-step viscosity-off choice once at 256² on eight ranks, keeping all native frames. [Verify](../sherlock_mhdale/shear/fine.py) the initialization, grid, settings, transfer checks and double-to-single conversion. The [matched-time analysis](../scripts/ale_kh_sparse.py) uses only t = 0.6, 1.2, 1.8, 2.4 and 3 for comparison across resolutions. These are the five post-start times retained by all six peer runs at 256². [Baseline measurements](mhdale-kh-sparse.csv) give 128² means of 0.09351 for viscosity-off MHD-ALE and 0.12809 for Athena++ PPM/HLLD on this sparse schedule.

## Fixed-grid accuracy and CPU cost on KH

[Measured comparisons](mhdale-kh-budget.csv) · [Analysis](../scripts/ale_kh_budget.py)

Use first-repeat wall time including startup and output multiplied by the CPU rank count. MHD-ALE includes its per-step audit and 8 × 8 samples per output cell. Restrict all conserved fields to 128² before forming velocities or errors. The rows below compare each peer with the viscosity-off, ten-step MHD-ALE run. At 256² use t = 0.6, 1.2, 1.8, 2.4 and 3. At 512² use t = 1, 2 and 3. The time sets differ because the peer archives retained different frames.

| Pair and grid | CPU rank-seconds | Mean density L1 | Mean velocity L1 | Mean magnetic L1 |
|---|---:|---:|---:|---:|
| Five times, MHD-ALE 128² | 20,124 | 0.000255 | 0.00801 | 0.09351 |
| Five times, Athena++ PPM/HLLD 256² | 2,437 | 0.000120 | 0.00314 | 0.07191 |
| Three times, MHD-ALE 128² | 20,124 | 0.000327 | 0.01035 | 0.11849 |
| Three times, RAMSES MonCen/HLLD 512² | 8,656 | 0.000147 | 0.00423 | 0.07367 |

With either 4096² reference, both higher-resolution CPU runs have lower errors in all three fields at lower observed cost. The table uses AthenaK. The 128² magnetic advantage therefore does not establish a cost advantage. Nodes differ and the runs include different diagnostics. These are individual allocations. GPU time is separate. Timings flagged invalid in the run metadata are omitted from cost comparisons, including Athena++ best at 512².

The 128² viscosity-off run used 3,703 physical steps but its 370 transfers requested 12,444 velocity, 7,544 specific-energy and 17,316 vector-potential substeps. These counts do not directly measure time. [Job 57125540](../sherlock_mhdale/shear/remap_cost.sbatch) follows 57125464 and varies only the remap pseudo-CFL at 64² with viscosity off. Repeat 0.1, 0.2 and 0.4 in reverse order within one allocation. Physical CFL stays at 0.5. The [checks](../sherlock_mhdale/shear/remap_cost.py) require the 0.1 control to reproduce the archived fields and all repeats to reproduce the first block. Compare actual wall times, transfer work, energy drift and mean and final field errors before promoting a faster setting.

## Which scales carry the 128² KH magnetic advantage?

[Block averaging](../scripts/ale_kh_peer_scales.py) compares the same 128² runs on successively coarser grids, using all periodic grid origins at each scale. Average vector B within each block before computing relative L1. The [results](mhdale-kh-peer-scales.csv) average the 30 post-start times equally and report the final time separately.

| Comparison grid | Ten steps, viscosity off | Athena++ PPM/HLLD |
|---|---:|---:|
| 128² | 0.06594 | 0.10498 |
| 64² | 0.04333 | 0.06717 |
| 32² | 0.02911 | 0.02876 |
| 16² | 0.01989 | 0.01255 |

With AthenaK as reference, the mean magnetic advantage persists through two-cell averaging. The origin ranges overlap for four-cell blocks. Athena++ has lower error for every origin with eight-cell blocks. RAMSES as reference gives the same pattern. At t = 3 the 32² comparison already favors Athena++ for every origin. The choice therefore depends on spatial scale and time. Block averages do not identify whether the difference comes from the solver, field representation or output sampling.

## Ten steps or distortion with viscosity off at 128²?

[Distortion fields](mhdale-kh-viscosity-distortion-128.png) · [Measurements](mhdale-kh-viscosity.csv) · [Pressure](mhdale-kh-pressure.csv)

Task 57110193_17 passed with no missing samples. Both stock viscosity-off schedules match seeded growth to within 0.02% at t = 1. Comparing the same solver build against AthenaK over 30 post-start outputs gives the following.

| Viscosity off | Mean density L1 | Mean velocity L1 | Mean magnetic L1 | Remaps | Internal substeps | Wall seconds |
|---|---:|---:|---:|---:|---:|---:|
| Every ten steps | 0.000188 | 0.005546 | 0.06594 | 370 | 37,304 | 2,516 |
| Distortion 1.25 | 0.000182 | 0.005962 | 0.06906 | 264 | 38,101 | 2,496 |

Distortion lowers mean density error 3.3% but raises velocity and magnetic errors 7.5% and 4.7%. Ten steps has lower final errors in all three fields. RAMSES as reference agrees on each direction. The pressure RMS error is 0.00410 with ten steps and 0.00448 with distortion. The cumulative net magnetic loss across transfers is 13.18% and 14.54% of final magnetic energy respectively. Total energy drift is −0.00538% and −0.00790%. Distortion uses 12,691 velocity, 7,674 energy and 17,736 magnetic substeps. The wall time difference is under 1% in separate allocations.

Prefer ten steps for the 128² uniform KH follow-up. The 64² preference for distortion did not carry through refinement. Both settings still beat the six same-grid CT presets on mean magnetic error. This recommendation applies only to smooth uniform-field KH.

## Matched physical steps isolate the early KH growth deficit

Sherlock 57117126 ran the [replay](../sherlock_mhdale/shear/replay.py) at 64² through t = 1. The [independent check](../scripts/ale_replay_results.py) matched every one of the 2,976 accepted step times and 148 remap times across four variants. We checked sampled density and pressure, raw fields, mean flux, native divergence and the initial state. No sampled cell was empty. One of 64 quadrature samples was missing in one cell at the last viscosity-off output.

| Viscosity setting | Seeded growth / AthenaK | Magnetic L1 | Total energy drift |
|---|---:|---:|---:|
| Stock terms | 44.27% | 0.05084 | −0.00090% |
| Quadratic sensor, floor 0.1 | 79.47% | 0.01854 | −0.00102% |
| Quadratic sensor, floor 0 | 91.05% | 0.01369 | −0.00140% |
| Off | 99.83% | 0.00284 | −0.00028% |

The [original adaptive run](mhdale-replay.csv) gave 44.31%. Halving its steps barely affects growth. Applying the solver's existing divergence sensor to the quadratic term alone recovers about 84% of the gap between stock and off at identical physical times. A floor of zero still permits both terms in compression. The remaining deficit cannot be assigned to the linear term alone. This isolates the effect of the viscosity prescription on early growth, with mesh motion and transfer geometry still free to respond. It gives no evidence for disabling viscosity in shocks.

## Stock time integration results at 64²

[Both timing blocks](mhdale-integrators.csv) · [Independent checks](../scripts/ale_integrator_results.py)

Sherlock 57117461 completed 24 runs. All repeats reproduced the sampled states exactly. All twelve rotor runs passed the saved-field checks but failed the internal energy check at remaps. Exclude all six rotor configurations from time comparisons.

For Orszag–Tang, CFL 0.7 reduced absolute total-energy drift from 0.16389% to 0.12211%. Density, magnetic and velocity errors fell 0.045%, 0.157% and 0.549%. Wall time fell 1.1% and 1.3% in the two blocks. Accepted steps fell from 366 to 327, rejected trials rose from 13 to 31, and transfers fell from 36 to 32. The net magnetic loss at transfers grew from 0.0420% to 0.0545% of final magnetic energy. Keep this setting as a candidate for a higher-resolution test with both fixed and distortion-triggered transfers. The small speed difference needs confirmation.

RK2 with the looser mass solve ran 3.8–3.9% faster, with 0.37% higher magnetic error and 1.19% more absolute energy drift. RK4 took over 4% longer with 7.46% more drift. Changing the tolerance alone saved under 1% in both blocks.

Across 20 post-start Orszag–Tang outputs CFL 0.7 lowered [mean density, magnetic and velocity errors](mhdale-ot-cfl.csv) by 0.42%, 0.40% and 0.57% with AthenaK, with the same ordering against RAMSES. It won on 19, 19 and 18 outputs respectively. Sherlock [57130379](../sherlock_mhdale/timing/ot_cfl.sbatch) follows 57125540. Run only the missing CFL 0.7 cases at 128² and match the three archived 0.5 controls by schedule. [Check](../scripts/ale_ot_cfl.py) both references, positivity and flux. Separate allocations cannot establish a 1% timing difference.

The 128² distortion-triggered uniform KH control 57108399_31 also reproduced all archived frames and both diagnostic histories byte for byte. The mesh description changed wording. Solver options agreed exactly.

## Positive density fit on smooth entropy advection

Job 57118516 passed all eight [reconstruction checks](../scripts/ale_fit_results.py). Both stock controls reproduced 21 earlier sampled states exactly. No configuration remapped. The table averages absolute density error over all 21 times using native double precision samples and exact analytic cell means. Degree 4/3 uses four cells per element edge.

| Grid | Stock 8×8 | Positive fit 8×8 | Positive fit 16×16 | Stock / positive at 8×8 |
|---|---:|---:|---:|---:|
| 64² | 3.745e−5 | 1.720e−6 | 6.557e−7 | 21.8 |
| 128² | 5.026e−6 | 4.619e−7 | 1.618e−7 | 10.9 |

Changing the density fit at 128² took 395 versus 385 seconds. Increasing output sampling took 434 seconds, with identical native step and energy histories. Degree 2/1 with positive fit had mean errors of 9.52e−5 and 2.38e−5. Keep the positive fit separate from stock and restrict it to smooth inputs. Its positivity certificate applies only to the initial density polynomial.

[Translation and sampling analysis](mhdale-fit-history.csv) predicts 2.15e−8 at 128² if the initial degree 4/3 polynomial translated rigidly and could be integrated exactly. Applying the 8×8 midpoint rule to that translation gives 4.00e−7. At t = 0 the 25 cells differing from the predicted sampled field by over 1e−10 match 25 missing samples. In each cell, the density inferred for the missing point agrees with an actual candidate midpoint within 1e−9. There were no empty cells. These diagnostics concern the comparison grid and do not measure native mass loss.

[Output study 57131836](../sherlock_mhdale/fit/sample.sbatch) follows 57130379. Retry inconclusive map inversions with a relaxed physical tolerance and verify the mapped position. Count each periodic point separately. Compare regular midpoint sampling with equal-weight two-point Gauss quadrature in each pair of subintervals, with eight points per dimension in either case. Require identical native time steps and energy histories against 57118516. This is an isolated output change.

Uniform KH validation 57108399_32 reproduced all 31 twenty-step states, diagnostics and magnetic audit. All three archived 128² uniform KH schedules now have matching validation builds.

## Strong blast with positivity protection at 64²

The six B=50 blast configurations in 57115068 completed. The [independent audit](../scripts/ale_thermal_results.py) checks the [measurements](mhdale-thermal.csv) against the accepted-step histories and the restricted 4096² AthenaK endpoint. All eleven stock frames matched the original. Count positivity after each accepted step and remap at native quadrature points and in each sampled field. Internal RK stages and element corners are outside this pilot.

| Setting | Minimum sampled pressure | Total energy drift | Remap contribution | Density L1 | Magnetic L1 |
|---|---:|---:|---:|---:|---:|
| Stock | −24.64 | +5.111% | +5.103% | 0.07585 | 0.03210 |
| Half CFL | −41.89 | +7.377% | +7.376% | 0.07743 | 0.03404 |
| Constant energy per element | 0.09999 | +22.664% | +22.628% | 0.14020 | 0.07549 |
| Thermal limiter | 0.09814 | +4.365% | +4.356% | 0.07328 | 0.03103 |
| Limiter at half CFL | 0.09966 | +6.359% | +6.358% | 0.07434 | 0.03190 |
| Limiter with distortion trigger | 0.09482 | +4.384% | +4.377% | 0.07491 | 0.03271 |

Halving the time step parameter did not cure the negative pressure. The private limiter held the minimum checked specific energy near 10⁻¹⁰ after intervention. Its ten-step run used 7,448 element corrections and borrowed a cumulative 0.05375 energy units from the whole box in three events. The largest total heat change across a correction was 1.14e−13. Almost all net total energy drift occurred at transfers. Correcting slopes alone leaves a substantial conservation problem.

Sherlock [57132104](../sherlock_mhdale/thermal/balanced.sbatch) follows 57131836. At 64² and 128² compare the limiter alone, global mass/momentum/energy correction plus limiter, and both with backward-forward compensation of the vector potential. Stage [conservative/patch.py](../sherlock_mhdale/conservative/patch.py) as conserve.py alongside the thermal scripts. The [paired check](../sherlock_mhdale/thermal/balanced.py) requires positive integrated thermal energy before limiting, verifies the corrected transfer budget and records the post-limiter density and energy on a closed 9×9 grid per element. This is a global correction. Track redistribution and the magnitude of thermal rescaling alongside the endpoint errors.

## Boost consistency across remap schedules

Tasks 57108399_33 and _34 finished the 128² boosted KH comparison. All three settings passed the checks. The [calculation](../scripts/ale_boost_schedule.py) subtracts the +10 boost from velocity and corrects total energy. Each output time corresponds to an integer number of box translations. All runs here use full artificial viscosity. The first three columns average magnetic vector L1 over 30 post-start times. The first two compare to AthenaK, the third compares the boosted field directly to its unboosted counterpart.

| 128² schedule | Unboosted | Boosted | Between frames | Between frames at t = 3 | Final boosted / unboosted magnetic energy |
|---|---:|---:|---:|---:|---:|
| Ten steps | 0.43473 | 0.43460 | 0.02297 | 0.06739 | 1.00317 |
| Distortion | 0.42288 | 0.42477 | 0.03276 | 0.10355 | 0.98987 |
| Twenty steps | 0.43018 | 0.43019 | 0.02173 | 0.06905 | 1.00068 |

Distortion minimizes the average error against the reference but has the largest sensitivity to the boost. The [paired histories](mhdale-boost-schedule.csv) show that even a 1% change in box-integrated magnetic energy can accompany a 10% change in the final vector field. The stronger improvement on uniform KH came from changing viscosity. Check whether that carries to boosted KH separately.

## Diagnostic overhead on the rotor workload

Sherlock 57115441 completed four counterbalanced blocks on each grid. The [verification](../scripts/ale_overhead_results.py) checked the flags and all 18 recorded hashes per timing trial. At a given grid size all runs had identical double precision frames, time steps and ALE records. The stock rotor still fails positivity. These are diagnostic costs only.

At 128² turning off the native magnetic audit saved a median 7.21% of runtime. Keeping the audit and spacing other diagnostics every ten steps saved 2.10%. Combining both saved 9.40% (9.33–9.67% in the [four paired blocks](mhdale-overhead.csv)). At 64² the corresponding medians were 7.22%, 2.29% and 9.53%. Two unusually slow trials in the last block took 34.8 and 137.7 seconds versus about 24–27 seconds in the other trials. Retain them in the ranges. Keep the full audit during development. The evidence does not support attributing the large cost gap on KH to diagnostic output.

## Rotor thermal limiting at 64² and 128²

All three original 256² schedules in 57108399_35–37 developed nonpositive internal energy at transfers. First recorded failures were immediately after transfer at t = 0.04962, 0.06239 and 0.04344 for ten steps, distortion and twenty steps respectively. The minimum saved pressures remained above 0.036. All nine runs across the three resolutions fail the native check.

Sherlock 57119091 finished with controls matching all sampled stock states. The [thermal checks](../scripts/ale_rotor_heat.py) covered each accepted step and transfer. With the limiter active only at transfers, the 64² and 128² runs required 28 and 26 element corrections respectively. Neither borrowed heat from the box. At 128² the minimum checked specific energy rose from −0.14190 to +0.03580. Of 120 step and 12 transfer violations in the control, none remained in the corrected run. Density L1 moved from 0.089434 to 0.089376 and magnetic L1 from 0.025436 to 0.025430. Total energy drift remained substantial at +0.432% versus +0.430% originally.

The [original comparison](mhdale-rotor-heat.csv) measured positivity at integration points. A [stricter check](mhdale-rotor-edges-resume.csv) samples a 9 × 9 grid including the edges and corners of every element after each accepted step and each transfer. The four runs reproduce every saved field from the earlier comparison. At 64² and 128², limiting only at transfers (mode 2) left 18 and 12 checks with nonpositive values. Minimum specific internal energies were −0.002057 and −0.000582, despite minimum saved pressures of 0.0554 and 0.0408.

Limiting after both steps and transfers (mode 1) removed the detected violations at both sizes. The minimum specific energy reached the limiter floor of about 10⁻¹⁰. At 128² the final magnetic error rounded to 2.543% for either mode and the drift to +0.432%. The agreement in these summary statistics hid the positivity failure. Both limiter variants are experimental. Keep the stock quadratic specific energy comparison separate.

At 256² the same test (Sherlock 57214365) found three violations with transfer-only limiting, with minimum specific energy −0.001986. The full limiter passed with minimum specific energy 10⁻¹⁰. The final magnetic error rounded to 1.396% for both. Total energy drift changed from +0.17191% to +0.17171%. Each run reported at most one missing sample and no empty cells. All 16 diagnostic times were checked per run. At 256² the postprocessor retains six fields per run, which were independently checked. The [verification script](../scripts/ale_final_checks.py) takes the argument `rotor-edges-resume`.

## Planar loop magnetic degree after two periods

[Target and runtime plot](mhdale-loop-degree.png) · [Time series](mhdale-loop-degree.csv) · [Independent projection](../scripts/ale_loop_degree.py)

Sherlock 57119485 completed all eight runs with the stock solver, distortion threshold 1.25, full viscosity and velocity degree 2. No mesh triggered a transfer. The parameter varied is the degree of the magnetic vector potential. The default solver quadrature also increases with degree. The continuous target is the cell average of the passively translated initial loop. This approximation omits possible weak Lorentz forces. The CT target averages the adjacent face samples used by the suite.

| Degree | Mean continuous error 64² | Mean continuous error 128² | Final CT error 128² | Final continuous error 128² | Seconds at 128² |
|---|---:|---:|---:|---:|---:|
| 2 | 2.0820% | 0.9843% | 0.3332% | 0.490% | 313 |
| 3 | 1.0726% | 0.4729% | 0.6316% | 0.392% | 462 |
| 4 | 0.6535% | 0.2726% | 0.4455% | 0.135% | 510 |
| 6 | 0.2896% | 0.1127% | 0.4529% | 0.0575% | 801 |

Degree 6 minimizes mean error against the continuous target at both sizes. It also beats degree 3 at 128² using only 64² and 102 seconds. Degree 4 at 128² cuts the mean discrepancy by 42% for 10% extra time over degree 3. Degree 2 wins against the CT target at both endpoints and has the largest continuous discrepancy. These are individual timings on eight ranks. The mean weights all 20 post-start outputs equally.

At 128² degree 6, exact integration of the translated initial polynomial predicts a mean discrepancy of 0.0942%. Repeating the 8×8 output sampling predicts 0.1127%. The actual field differs from this sampled prediction by 0.000040% on average. Initialization and output sampling dominate this observable. No samples were missed except at degree 2 on 128², with at most one per output. [Sampling predictions](mhdale-loop-sampling.csv) for degrees 2–10 use the five distinct fractional translations, ignoring deformation. [Job 57137210](../sherlock_mhdale/loop/higher.sbatch) follows 57136741. It tests 5, 7, 8 and 10 at 64² with a repeated degree 6 control. Degree 8 also runs with increased quadrature. Require the repeated control to reproduce all 21 fields.

## 256² blast validation

Tasks 57108399_38–40 completed and all three failed positivity. The minimum sampled pressures for ten steps, distortion and twenty steps were −23.03, −20.46 and −31.71. All three had negative internal energy by the first pre-transfer check. Net drifts were +2.33%, +2.43% and +1.43%, each within 0.003 percentage points of the cumulative remap jumps. Neither finer resolution nor a new cadence cures the problem. Exclude these cases from the accuracy and cost recommendations.

## Rotated shock initialization results

All 16 runs of 57120065 passed the recorded checks. At each grid the rotated control exactly reproduced all eleven stock frames. The [field histories](mhdale-shock-history.csv) use the corresponding AthenaK 4096² output at each time. Average over ten post-start frames. Relative velocity error is undefined for the motionless initial state.

| Rotated shock, 128² | Mean density L1 | Mean magnetic L1 | Mean velocity L1 | Peak normal field error at end | Total energy drift |
|---|---:|---:|---:|---:|---:|
| Stock, ten steps | 0.02441 | 0.02157 | 0.3098 | 0.01718 | −0.1030% |
| Projected, ten steps | 0.02360 | 0.02020 | 0.2902 | 0.01576 | −0.0335% |
| Stock, distortion | 0.02489 | 0.02257 | 0.3218 | 0.01713 | +0.0557% |
| Projected, distortion | 0.02395 | 0.02087 | 0.3005 | 0.01484 | +0.0604% |
| Degree 4 potential, ten steps | 0.02409 | 0.02136 | 0.3146 | 0.01619 | −0.0947% |

The private projection reduced the peak initial normal-field discrepancy from 0.075043 to 0.000254 at both resolutions. With ten-step transfers its mean magnetic error fell 11.8% at 64² and 6.3% at 128². The final 128² magnetic error fell 3.4%. Density and velocity also improved on average. The adaptive projection gave a smaller final peak normal error at 128², but higher mean errors in all three fields. On the aligned shock, switching to distortion lowered mean density error at both sizes while increasing mean velocity and magnetic errors.

[Job 57140472](../sherlock_mhdale/shock/refine.sbatch) follows 57137210. Repeat stock and projected ten-step rotated cases at 256². [Analysis](../scripts/ale_shock_history.py) has all eleven reference frames, cross-checked after averaging to 128². The projection is specific to a diagonal discontinuity with known cut elements. Keep the stock result visible.

## Rotor with quadratic specific energy

Sherlock 57120327 checked accepted steps and transfers, sampling a closed 9×9 grid in each element as well as native quadrature points. The [independent measurements](mhdale-rotor-degree.csv) confirm that degree 4/3 failed this stricter test at 64². With the ten-step schedule the minimum energy at native points was 0.04965, but the closed grid reached −0.00489. Distortion reached −0.01126. Thermal limiting restored positivity at those points but raised total energy drift from +0.553% to +0.797%. Both unmodified 4/3 settings passed at 128².

Changing only the specific energy from degree 1 to degree 2 with velocity degree 2 and density degree 1 passed at both sizes. At 128² the density, velocity and magnetic L1 errors were 0.08792, 0.19410 and 0.02535, all lower than degree 4/3 (0.12230, 0.21734 and 0.03195). Total energy drift fell to +0.211%, compared with +0.303% at degree 4/3 and +0.432% with the private transfer-only limiter at degree 2/1. The higher specific energy degree uses more degrees of freedom than the original 2/1 setup.

The minimum closed-grid density with quadratic energy reached 8.88e−14 at 64² and 3.63e−13 at 128². Native quadrature minima were 0.118 and 0.183. [Job 57142536](../sherlock_mhdale/thermal/bounds.sbatch) follows 57140472. Check that the stock binary reproduces the instrumented run with no thermal limiting. Compare local and global density bounds against the positivity-only setting on both grids. Record errors, transfer budget and the minimum over each closed grid before extrapolating to 256².

## GEM flux across transfers at 128²

[Direct and sampled flux](mhdale-gem-transfer.png) · [41 outputs per schedule](mhdale-gem-transfer.csv) · [Independent check](../scripts/ale_gem_transfer.py)

All three 57120521 runs passed. The control reproduced all 41 archived sampled states exactly. The initial potential difference is 0.200 in B₀ dᵢ units. The two-row measurement and the difference in potential at the fixed nominal X and O coordinates move in opposite directions.

| Schedule | Transfers | Final two-row flux | Final face extrapolation | Final fixed-point flux | Change during transfers | Change between transfers |
|---|---:|---:|---:|---:|---:|---:|
| Ten steps | 307 | 0.21832 | 0.20778 | 0.19777 | −0.002362 | +0.000129 |
| Distortion | 74 | 0.21783 | 0.20749 | 0.19767 | −0.002330 | +0.000004 |
| Twenty steps | 155 | 0.21844 | 0.20791 | 0.19764 | −0.002367 | +0.000005 |

The cumulative transfer loss ranges from 1.17% to 1.18% of initial flux despite a fourfold spread in transfer counts. The fixed points need not follow magnetic nulls. Avoid interpreting an increase in unsigned row flux alone as a reconnection rate. The distortion schedule reduced absolute total-energy drift from 0.125% to 0.047%. It lowered mean density L1 against AthenaK by 5.9% but raised mean magnetic L1 by 4.4%. Twenty steps gave the lowest mean magnetic error (0.00893 versus 0.00895 for ten steps) within these individual runs.

Sherlock [57144940](../sherlock_mhdale/gem/degree.sbatch) follows 57142536. Test potential degrees 4 and 6 using the ten-step schedule and the same instrumented binary. Compare transfer loss, signed and unsigned estimates, field errors and wall time. The solver automatically adjusts its internal quadrature with degree.

## Localized KH flux budget at 64²

The [native budget](mhdale-native-strip.csv) from 57120596 uses a smooth taper. The signs below refer to horizontal flux entering the strip in percent of the initial box flux. They are cumulative through t = 3.

| Schedule | Change | Boundary transport | Net transfer jump | Residual |
|---|---:|---:|---:|---:|
| Ten steps | 0.160789 | 0.160736 | +0.000372 | −0.000319 |
| Distortion | 0.272390 | 0.271797 | +0.000731 | −0.000139 |
| Twenty steps | 0.240113 | 0.239825 | +0.000469 | −0.000180 |

Transport accounts for over 99.7% of the net signed change in each simulation. The transfers themselves changed strip magnetic energy by −0.95%, −1.89% and +0.80% of final strip energy, respectively. Changing the schedule can alter the evolving flow, so these budgets isolate only instantaneous transfer effects. They cannot certify the physical accuracy of the boundary flow.

The original instrumented binary incorrectly skipped the whole-box mean-field accumulation outside the tapered strip. Discard its three auxiliary mean-field columns. [Independent checks](../scripts/ale_native_strip.py) matched every timestamp, phase, magnetic energy, total energy and all 31 saved states per run exactly to the original validation histories. Those histories supply the box mean. The strip integral itself has the intended compact support. The [source](../sherlock_mhdale/localized/patch.py) now limits only the added diagnostics to that support.

## Wave input reproducibility

Task 57121038_0 stopped after the first 64² fast-wave solve. Three wave coefficients in the regenerated input differed from the archived input by at most 2.23e−16, triggering the specification hash check. All eleven saved references matched byte for byte. Job 57147089 follows 57144940 and repeats only array index 0. Its [input check](../sherlock_mhdale/waves/freeze.py) verifies the archived configuration, grid, seed and hash, and permits regeneration differences only in wave coefficient values within 1e−14. The solver uses the exact archived specification. Preserve a differing generated file separately. The 128² slow wave runs independently.

## Slow wave at 128² with degree 2/1

The [wave analysis](../scripts/ale_waves.py) reproduced all eleven archived control states byte for byte. Comparing job 57121038_1 to the exact wave over one period, switching off artificial viscosity increased the eleven-frame mean magnetic L1 about fivefold for both schedules. A good final amplitude alone can miss large errors.

| Schedule | Viscosity | Mean density L1 | Mean magnetic L1 | Final sampled mass drift | Native total energy drift |
|---|---|---:|---:|---:|---:|
| Ten steps | On | 0.001184 | 0.000321 | +0.000033% | −0.000010% |
| Ten steps | Off | 0.005311 | 0.001647 | +0.9543% | +0.4719% |
| Distortion | On | 0.001180 | 0.000320 | +0.000005% | below 0.000001% |
| Distortion | Off | 0.000832 | 0.001611 | +0.00403% | +0.00837% |

The distortion trigger never fired in either run. Without viscosity, the dominant density harmonic finished within 0.7% of its initial relative amplitude, yet 76% of the final magnetic error power lay outside the exact wave's direction. The corresponding fraction was 87% with fixed transfers. [Fourier analysis](../scripts/ale_wave_modes.py) measures [power](mhdale-wave-modes.csv) outside the modes invariant under a periodic (2,−1) cell translation. It includes sampling effects. Fixed transfers with viscosity off also produced a substantial mean density offset. The mass figures are from the sampled grid and require a native mass check for attribution. Keep viscosity on for the degree 2/1 slow wave.

## Orszag–Tang at 256²

Tasks 57108399_41 through _43 passed the sampled and transfer checks. At all five retained post-start times, twenty steps improved on ten for all three fields against both 4096² references. The [time averages](mhdale-ot-summary.csv) over six shared outputs including the start improved by 2.33–2.34% in density, 1.63% in magnetic field and 2.38% in velocity. Wall time rose from 5,341 to 6,135 seconds. Distortion triggering took 5,238 seconds with mean errors 0.28–0.59% higher than ten steps. [Absolute final energy drift](mhdale-ot-energy.csv) was 0.0211% for distortion, 0.0526% for twenty steps and 0.0757% for ten.

The [matched-cost comparison](mhdale-ot-cost.csv) subsamples 128² to the same six times for interpolation to 256², retaining all 21 times for the earlier 64² to 128² comparison. At the three shared magnetic-error targets, the twenty-step cost is 1.049–1.085 times control, while distortion costs 0.933–0.990 times control. These estimates use single timings. Prefer distortion for energy conservation and twenty steps for fixed-resolution accuracy.

## Native mass and selective viscosity on the slow wave

Sherlock 57149328 follows 57147089 in the serial chain. The [private build](../sherlock_mhdale/waves/native.py) integrates density on the moving mesh at every energy audit, including the two sides of each transfer. Require the 128² viscosity-off ten-step and distortion replays and the viscosity-on distortion replay to reproduce the original eleven states exactly. Compare whole-period mass drift to the sum of equal-time transfer jumps and sampled mass drift. Two further distortion-triggered runs halve the viscosity-off CFL and apply the quadratic viscosity sensor with floor zero at the original CFL, respectively. Check whether the magnetic error through the period falls while the density wave retains its amplitude. The exact wave has no transverse structure.

## Localized KH and output cadence

To match the finer grid, the [sparse comparison](mhdale-localized-sparse.csv) samples t = 0.6, 1.2, 1.8, 2.4 and 3.0 and compares to AthenaK 4096² restricted to each grid. All 31 restricted 256² references were retrieved. For each sampled output at 64² and 128², the double restriction agrees with the existing reference within 2e−7 absolute plus 2e−7 relative tolerance. Strip errors measure the absolute difference in signed flux change normalized by the initial box flux and the absolute difference in rms field.

Using five frames can change the apparent resolution trend. From 64² to 128², the ten-step magnetic L1 rises from 0.792 to 0.808 on this schedule, while the 30-output mean falls from 0.706 to 0.692. Restricting both solutions to 32² before scoring the five frames gives 0.757 and 0.699. Avoid inferring convergence from a sparse time average alone.

The [six offsets](mhdale-localized-cadence.csv) each select five frames separated by 0.6 and collectively cover all 30 post-start samples. At 128², distortion improves magnetic L1 over ten steps for every offset (1.23–2.69%). At 64² only one offset favors distortion. These offsets test sensitivity to output timing within a trajectory.

## Higher order and slow-wave damping

With distortion triggering and full artificial viscosity, degree 4/3 on the 128² output grid reduces initial density L1 from 3.92e−6 to 1.27e−7. The higher-order setup uses four output cells per element per direction instead of two. Neither mesh remapped. After a period the two density amplitude losses were 17.3866% and 17.3858%, respectively. The eleven-frame mean magnetic errors differ by less than 0.005%. Single runtimes were 572 and 355 seconds. The higher-order output missed up to 42 of 1,048,576 samples per frame with no empty cells. Retain degree 2/1 as the full-viscosity control. Higher order by itself did little for damping.

## Bracketing the linear viscosity coefficient

Sherlock 57150139 follows 57149328. The [private coefficient test](../sherlock_mhdale/waves/linear.py) keeps the quadratic term unchanged. Multiply only the existing linear artificial viscosity by 1, 1/4, 1/16 or 0. Require the unit multiplier to reproduce all eleven saved degree 2/1 distortion-triggered 128² slow-wave outputs exactly. The physical timestep estimator receives the modified coefficient. Compare magnetic and density errors through the period, amplitude and phase, energy and mass drift and transfer counts. Zero linear viscosity still leaves quadratic viscosity active. This experiment cannot establish shock safety.

## Slow wave decision after all six 128² trials

[Wave diagnostics](mhdale-slow-wave.png) · [Reproduce the figure](../scripts/plot_ale_wave.py) · [Results](mhdale-wave-summary.csv)

All six 128² slow waves in 57121038_1 completed and passed the saved-state and transfer positivity checks. Prefer degree 2/1 with viscosity and distortion triggering for this test. It avoided 130 transfers and matched ten-step magnetic accuracy within 0.5% while retaining the same 17% density amplitude loss. Blue and green curves overlap in the amplitude and magnetic panels. Timing evidence remains limited to one run per setting.

For degree 4/3, disabling viscosity reduced final amplitude loss to 6.56% but increased mean magnetic L1 by 5.94× and mean density L1 by 7.54×. At 0.1 period, off-axis density rms error had already increased from 3.29e−7 to 9.62e−4. The first remap came later at 0.167 period. The early error therefore arose before any transfer. Sampling on the moving mesh may contribute. There were 217 transfers. Their immediate jumps accounted for +0.234 percentage points of the +0.358% total energy drift. The sampled mass rose by 0.815%. These results rule out choosing viscosity by the amplitude of the seeded mode alone.

## Tóth initialization, positivity and energy

The [local checks](../scripts/ale_toth_trials.py) compare each setup against AthenaK 4096² and Athena++ 2048² at the ten post-start times. The two references agree on initial mean total energy to within 1e−6. They supply numerical comparisons for the evolving shock. The [64² measurements](mhdale-toth-trials.csv) separate the initial offset from subsequent drift, with native energy used for both. Momentum and mass measurements are from the output grid.

The diagnostic control reproduced every saved stock field. Bilinear interpolation removed the initial mean normal momentum of +0.10376 and reduced mean density and magnetic errors by roughly 25% against both references. It also reduced initial total energy to 5.57% below the common reference. The minimum specific internal energy on the closed element grid improved from −56.82 to −11.05. Halving the CFL still gave −53.18 and −10.69. All four variants therefore fail positivity.

Piecewise constant internal energy passed the accepted-step and transfer checks at 64² for both starts. With bilinear velocity its energy changed by −3.474% during the run. Equal-time transfer jumps contributed −3.543% and the remaining evolution +0.069%. Together with the initial deficit this leaves the final energy 8.85% low. A small final offset alone can also mislead. The control finishes just 0.13% low because drift offsets its starting bias.

[Job 57150659](../sherlock_mhdale/toth/energy.sbatch) follows 57150139. For symmetric midpoint and bilinear starts, [integrate the squared velocity polynomial](../sherlock_mhdale/toth/energy.py) analytically on elements touching the jump and return the missing kinetic energy as a constant internal energy increment on each such element. Check the initial fields and the native energy increment. The smooth return remains unchanged. This changes the pressure profile near the shock and requires independent checks of the evolving solution. Compare with and without the thermal limiter at 64² and 128².

[Job 57150870](../sherlock_mhdale/toth/conserve.sbatch) follows 57150659. Pair the corrected starting energy and thermal limiter with the [global transfer correction](../sherlock_mhdale/conservative/patch.py), staged as conserve.py. Compare piecewise constant internal energy with and without this correction for bilinear velocity, then degree-one internal energy with correction for both symmetric starts. Verify mass, both momenta and total energy at each transfer, the initial energy increment, and positivity after limiting. The integral constraints cannot guarantee local accuracy. The degree-one comparisons use the corresponding uncorrected trials from 57150659. Keep these source changes separate from the stock benchmark.

[All nine 64² configurations](mhdale-toth-64.png) · [Plot source](../scripts/plot_ale_toth.py)

The two thermally limited 64² starts passed positivity at the sampled checks, with element corners approaching the 1e−10 specific internal energy floor. Neither needed heat from other elements. For original velocity, limiting changed final energy relative to the reference to +0.008%, a near cancellation of the starting bias (−0.951%) and subsequent drift (+0.968% of starting energy). For bilinear velocity the final offset remained −5.45% despite only +0.122% drift. The bilinear limited setup reduced mean magnetic L1 from 0.09578 to 0.07230 relative to the original limited setup using AthenaK, and from 0.09574 to 0.07227 using Athena++. Neither result supports ranking that start before correcting the initial energy. The tenth solve was the independent stock replay.

## Initial energy correction and pressure tradeoff

The [independent calculation](../scripts/ale_toth_energy.py) integrates squared velocity with three-point Gauss quadrature in each direction. It recovers the 64² native initial energy within 1e−9 for both symmetric starts using the archived stock energy as a baseline. The [predictions](mhdale-toth-energy.csv) compare to the common box mean from AthenaK 4096² restricted to 128², checked against Athena++ 2048². The bilinear starting deficit roughly halves with each doubling of resolution, from 5.566% at 64² to 0.693% at 512². Returning the lost kinetic energy in the jump elements predicts a 0.0189% deficit at 64² and 0.00185% at 128² for both symmetric starts. These are predictions for initialization only.

There is a tradeoff in the [cell averages](mhdale-toth-cell-check.csv). Adding the predicted heat to the saved 64² bilinear initial fields reduces total energy L1 from 0.0574 to 0.0210 while increasing inferred pressure L1 from 0.0778 to 0.1576. The corrected midpoint prediction gives 0.0276 and 0.0605, respectively. Here pressure is derived from cell-averaged conserved quantities for both the simulation and the restricted reference. It includes unresolved motion and differs from native thermal pressure. Check both variants on the evolving shock before promoting either.

## Where the Tóth magnetic error changes

[Profile comparison](mhdale-toth-profile-64.png) · [Measurements](mhdale-toth-profiles.csv) · [Analysis](../scripts/ale_toth_profile.py)

Average the field along lines of equal phase (x + 2y) mod 1. For 64² with thermal limiting, bilinear velocity lowers the right half's contribution to mean magnetic profile L1 from 0.0610 to 0.0408 and the left half's from 0.0329 to 0.0295 against AthenaK. The right half accounts for 86% of this profile improvement. These errors average the field along the front before taking its norm. They differ slightly from the full two-dimensional errors. Athena++ gives the same direction and magnitude of improvement.

At the final time the peak tangential field rises from 4.66 to 4.82, below both references at 5.43. On the descending right edge, interpolate the last crossing of 50% of the reference rise above the initial tangential field. The offset falls from +1.16 to +0.25 phase bins (one bin is 1/64 in phase). The 30% and 70% offsets move from (+1.96, +0.35) to (+1.03, −0.51). The transition remains broad and the higher threshold actually worsens in absolute error. Avoid a claim about shock speed from any one crossing. Initial energy differs between these two starts.

## Shock width in the archived resolution series

The [archived profiles](mhdale-toth-width.csv) show that the apparent broadening shrinks in physical units. Measure the distance in phase between the last descending 70% and 30% crossings of the rise from the initial tangential field to each profile's own peak. At 128², 256² and 512² this width is 0.01676, 0.00850 and 0.00426 for stock MHD-ALE, or 2.14, 2.18 and 2.18 phase bins. Both high-resolution references averaged to those grids span 0.82–0.92 bins. Using common AthenaK thresholds gives the same trend. At 32² the MHD-ALE peak never reaches the shared 70% level, so that width is undefined.

The stock 512² peak is about 1.1% above both references. Thus the broad right edge persists in grid units even after the peak deficit disappears. These are diagnostics of runs that failed the thermal checks. The reference widths measure restricted fine solutions, with no implication about equal-cost performance.

## Tóth at 128²

[Physical and field checks](mhdale-toth-128.png) · [Magnetic profiles](mhdale-toth-profile-128.png) · [Trial data](mhdale-toth-trials.csv)

Sherlock 57121115 completed all twenty solves. At both resolutions the independent diagnostic build reproduced the stock fields at all eleven times. Only piecewise constant internal energy and thermal limiting passed all sampled positivity and divergence checks for both original and bilinear velocity. Halving the CFL still left minimum specific internal energy at −53.13 with original velocity and −10.71 with bilinear velocity at 128².

At 128², bilinear velocity with thermal limiting improves mean magnetic L1 from 0.05919 to 0.04122 against AthenaK and from 0.05912 to 0.04117 against Athena++. The half-height crossing offset falls from +1.23 to +0.31 phase bins. Neither limited run borrowed energy from other elements. The bilinear case starts 2.775% low in energy and finishes 2.426% low despite gaining 0.360% of its starting energy. Piecewise constant energy with bilinear velocity finishes 6.888% low. Keep the limited bilinear start as a candidate pending the energy correction trials.

## Shear sensor in compressible flow at 128²

[Recomputed comparisons](mhdale-sensor-refinement.csv) · [Analysis](../scripts/ale_sensor_refinement.py)

Job 57122054_0 reproduced all 21 original Orszag–Tang fields with the sensor floor at one. At zero floor the code still uses viscosity in compression. Against AthenaK 4096², time-averaged density, magnetic and velocity L1 fell by 10.05%, 15.07% and 12.30%. RAMSES 4096² gives the same improvements within 0.02 percentage points. All three floors passed sampled and transfer checks. The magnetic L1 difference between floors 0.1 and zero was only 0.27%. All three runs remapped 71 times and took 840–842 seconds in one allocation. Absolute energy drift rose from 0.0954% to 0.1019% at zero floor. The transfer jumps alone contributed −0.1022 percentage points.

[Job 57166005](../sherlock_mhdale/shear/ot.sbatch) follows 57150870. Test the zero-floor sensor with distortion and twenty-step remapping at 128², then ten steps and distortion at 256². Check initial states against the corresponding original validation runs and score both references. Use the same six saved times for resolution comparisons. The KH arm of 57122054 remains separate.

### Compression and the shear sensor

For each restricted reference and each of the 20 post-start outputs, select the 10% of compressing cells with the most negative centered velocity divergence. The [regional analysis](../scripts/ale_sensor_compression.py) splits the numerator of magnetic vector L1 on that same mask for every solver setting, normalizing by the full reference norm. Average each contribution equally over the 20 times. The zero floor reduces the contribution from strongly compressing regions by 6.58% and from the rest of the box by 15.71% against both references (within 0.02 percentage points). The former improves at all 20 times, the latter at 18. [Changing the selected fraction](mhdale-ot-compression.csv) to 5% or 20% preserves both signs. These masks trace compression in the reference. They do not certify shock stability in other flows.

## Interim KH comparisons from native frames

[Matched partial histories](mhdale-kh-partial.csv) · [Analysis](../scripts/ale_kh_partial.py)

The 128² uniform shear run with a 0.1 quadratic viscosity floor reached 89.33% of AthenaK's relative seeded-mode amplification at t = 1, compared to 70.55% with full viscosity and 99.99% with viscosity off. Over the first 16 post-start samples through t = 1.6, magnetic L1 averaged 0.04311, 0.08705 and 0.00268 respectively. All three use ten-step transfers. The sensor's control replay matched every archived control frame.

At 256² with localized field and full viscosity, the distortion trigger reduced mean magnetic L1 through t = 1.4 from 0.06078 to 0.04565 (24.9%). At t = 1 the relative seeded-mode amplification rose from 84.10% to 89.49%. The analogous early magnetic improvement at 128² was 4.54% and fell to 2.01% through t = 3. At 64² the early gain of 1.33% became a 0.30% loss over the full trajectory. Defer full-run conclusions until nonlinear growth and transfer checks finish.

The interim analysis converts retained native samples to the same single precision used by the archived fields and checks times, settings, sampled positivity and identical starts. Compare the native snapshots against completed outputs once available. Do not combine these short-window averages with full-run results.

## Full KH history for the 0.1 viscosity floor

All 17 retrieved early outputs from the 128² 0.1-floor run matched the final single-precision states exactly after conversion. All 31 saved frames passed the sampled checks and the transfer audit found no nonpositive states. Over the 30 post-start outputs, the 0.1 floor reduced magnetic L1 from 0.43473 to 0.28413 against AthenaK and from 0.43468 to 0.28414 against RAMSES. Absolute energy drift fell from 0.02432% to 0.00803%. Matched times within the allocation were 5,183 and 5,346 seconds.

The [short-wavelength comparison](mhdale-kh-viscosity.csv) is less favorable. For k > 32 the pressure residual normalized by the AthenaK signal in that band rose from 1.30 to 1.49, while viscosity off gave 0.65. The 0.1 floor improves large-scale growth but leaves substantial short-wavelength errors. Compare with the zero floor on the same grid before choosing a sensor setting.

## Zero-floor sensor at 128²

All three uniform KH settings in 57122054_1 passed sampled positivity, transfer, divergence and mean-flux checks. Both 4096² references give a 39.7% reduction in mean magnetic error for the zero floor relative to the full-viscosity control, compared with 15.1% for Orszag–Tang. The quadratic floor controls the minimum retained fraction of that term. A zero floor still allows viscosity in compressing flow.

| Uniform KH, ten steps | Relative seeded amplitude at t = 1 | Mean magnetic L1 | Final magnetic L1 | Short-wave pressure residual | Total energy drift |
|---|---:|---:|---:|---:|---:|
| Full viscosity | 0.7055 | 0.43473 | 1.1220 | 1.30 | −0.02432% |
| Floor 0.1 | 0.8933 | 0.28413 | 0.9796 | 1.49 | −0.00803% |
| Floor zero | 0.9107 | 0.26224 | 0.9748 | 1.50 | −0.00385% |
| Viscosity off | 0.9999 | 0.06594 | 0.2730 | 0.65 | −0.00538% |

Use AthenaK 4096² for the field comparisons above. The pressure column is the rms residual for k > 32 divided by reference rms in the same band. Viscosity off remains the smooth-flow choice. The zero floor has smaller total energy drift but poorer pressure and magnetic accuracy. The three sensor settings took 5,183, 5,346 and 5,364 seconds in one allocation. The off comparison came from another allocation.

[Job 57176376](../sherlock_mhdale/shear/power.sbatch) follows 57166005. The [experimental build](../sherlock_mhdale/shear/power.py) multiplies the zero-floor viscosity by an additional s^(p−1), where s is the absolute velocity divergence divided by the Frobenius norm of the velocity gradient, capped at one. Compare p = 1, 2 and 4 on 64² uniform KH and 128² Orszag–Tang. Require the p = 1 control to reproduce all earlier zero-floor fields. Before increasing resolution, check short-wave pressure residuals as well as the field errors, energy, divergence and positivity. The timestep estimate uses the adjusted viscosity.

## Localized KH at matched growth stages

Through t = 2.2, 22 post-start [native outputs](mhdale-localized-256-partial.csv) at 256² give mean magnetic L1 of 0.34554 with ten-step remapping and 0.29427 with distortion triggering, a 14.8% reduction. For a timing diagnostic, [interpolate](../scripts/ale_localized_stage.py) the first crossing of a fixed transverse velocity fundamental amplitude. This uses velocity alone to choose times. Keep equal-time error as the primary metric.

At amplitude 0.4 the 4096² reference crosses at t = 1.549, ten steps at 1.650 and distortion at 1.623. At the reference time the respective ALE magnetic errors are 0.445 and 0.393. At each run's own crossing they are 0.296 and 0.339. Nearest stored outputs give the same ordering for this stage, though the sampled amplitudes differ. At amplitude 0.2 distortion wins on both clocks. The [stage comparison](mhdale-localized-256-stage.csv) shows that a smaller lag can explain part of the equal-time advantage. The ordering at one crossing does not select the best scheme over the trajectory.

## Conservative transfers with the shear sensor

[Recomputed results](mhdale-combined.csv) · [Full-history analysis](../scripts/ale_combined_results.py)

Job 57122423 finished three uniform KH runs at 64² with the zero-floor quadratic viscosity sensor. The uncorrected control reproduced all 31 previous fields and the entire magnetic audit exactly. All three passed the sampled physical and transfer checks. Each used 447 remaps. Both corrected variants held mass, both momenta and total energy to within 1e−10 at each transfer. These constraints apply to box integrals only.

| Transfer | Total energy drift | Magnetic transfer jumps / final magnetic energy | Mean magnetic L1 | Final magnetic L1 | Seconds |
|---|---:|---:|---:|---:|---:|
| Original | −0.05216% | −12.36% | 0.24935 | 0.95565 | 644 |
| Global correction | −0.0000043% | −12.32% | 0.25151 | 0.96983 | 666 |
| Global plus potential compensation | −0.0000123% | −8.16% | 0.26150 | 0.91541 | 1,024 |

Both references agree on the ordering for the mean and endpoint. Potential compensation reduces the net magnetic transfer loss and improves endpoint error. Relative to the global correction alone, mean magnetic error rises by 3.97% and runtime by 53.8%. At t = 3 the magnetic fluctuation power above k = 16 rises from 72% to 81% of AthenaK, while the corresponding normalized field correlation remains below 0.04. Recovering power alone gives little evidence that the small structures match. Prefer the global correction for total-energy control. Withhold a general recommendation for potential compensation.

[Job 57178387](../sherlock_mhdale/shear/off_budget.sbatch) follows 57176376. Test the three transfers with viscosity off on uniform 64² KH for both ten steps and distortion. Require exact control replays of the existing off runs. [Check](../sherlock_mhdale/shear/off_budget.py) settings, nonpositive states, global correction residuals and mean field before comparing matched errors.

## Boosted and localized KH without viscosity at 64²

The [stock pilot checks](../scripts/ale_stock_pilots.py) verify the executable, starting state, settings, mean flux, divergence, native transfer checks, sampled positivity and all 31 output times. For the boost U = 10 the flow crosses the periodic domain exactly once between outputs. Transform momentum and energy back to the original frame at each time. The [pair measurements](mhdale-stock-pilots.csv) compare velocity in this frame and magnetic fields directly.

Without viscosity both boosted runs reproduced the exact sequence of accepted times and transfer phases of the corresponding unboosted run. The mean magnetic vector L1 between frames of reference was 1.27e−10 for ten steps and 1.10e−9 for distortion, versus 0.00974 and 0.01392 with viscosity. Rest-frame sampled energy drift was −0.00277% and +0.00430% without viscosity. This is a consistency test. Both runs can share the same error against the reference.

For localized KH, switching viscosity off reduced mean magnetic L1 from 0.7063 to 0.3979 with ten steps and from 0.7084 to 0.3763 with distortion. At the final time the same changes increased errors from 1.127 to 1.466 and 1.158 to 1.418. Prefer viscosity off for the 64² mean only. [Job 57181052](../sherlock_mhdale/shear/pairs.sbatch) follows 57178387 and repeats both boosted and localized pairs without viscosity at 128².

## Localized KH at 256² with full viscosity

[Resolution comparison](mhdale-localized-resolution.png) · [Full histories](mhdale-localized-history.csv) · [Summary](mhdale-localized-summary.csv) · [Sparse comparison](mhdale-localized-sparse.csv)

Tasks 57108399_44 and _45 passed the physical checks. For each run, the first 30 outputs were retained before cleanup and the final field came from postprocessing. The [recovery check](../scripts/ale_localized_history.py) matches overlapping fields exactly after conversion and checks all times, native step counts for retained dumps, sampled mass and total energy, strip field maxima and rms against the archived diagnostics.

Distortion triggering reduced all three field errors at every post-start time compared to ten steps. Mean magnetic L1 fell from 0.58532 to 0.51737 (11.6%), velocity from 0.06325 to 0.05110 (19.2%) and density from 0.001819 to 0.001591 (12.5%). Energy drift was −0.00486% for ten steps and −0.00575% for distortion. Single wall times were 33,932 and 30,731 seconds. Final magnetic L1 still exceeded unity for both. Prefer distortion for time-averaged field accuracy among this pair.

Selecting only the standard five post-start frames raises magnetic L1 to 0.72976 and 0.66265 respectively. All six possible offsets favor distortion, by 9.2–14.6%. The [plot](../scripts/plot_ale_localized_history.py) marks those five frames with open circles and shows the change relative to ten steps in the lower row. The 256² twenty-step comparison remains outstanding.

## Higher degree on smooth uniform KH at 64²

All eight stock pilots in 57122921 finished. The degree 4/3 pair with viscosity off gave mean magnetic L1 of 0.5834 at ten steps and 0.6860 under distortion triggering. The corresponding degree 2/1 errors were 0.2292 and 0.2153. At degree 4/3, switching off viscosity improves the seeded mode at t = 1 but raises full-history magnetic error relative to leaving viscosity on (0.5114 and 0.5107). Total energy drift with viscosity off reached +0.376% and +0.923% respectively, with +0.305 and +0.864 percentage points from remap jumps. This compares the suite's two degree and element-size choices on a common output grid. Prefer degree 2/1 for this smooth KH pilot.

## Smooth KH pressure under refinement

The [pressure comparison](../scripts/ale_kh_grid_pressure.py) uses the ten-step schedule and computes gas pressure after averaging each 4096² reference's conserved variables to the test grid. The [per-frame results](mhdale-kh-grid-pressure.csv) give mean squared residuals. Take their time mean before the square root. The fixed band uses radial Fourier mode numbers 16 < k ≤ 32 in the unit box. The grid-relative band uses k > N/4.

Over 30 post-start times against AthenaK, turning off artificial viscosity reduced full-field pressure RMS error from 0.21465 to 0.01171 at 64² and from 0.11353 to 0.00410 at 128². The fixed band reveals a tradeoff. Error rose from 0.00499 to 0.00603 at 64² but fell from 0.00762 to 0.00157 at 128². Both the grid-relative band and the RAMSES reference give the same direction at each resolution. This applies only to smooth uniform KH.

For comparison with the archived 256² control use t = 0.6, 1.2, 1.8, 2.4 and 3.0 on every grid. With viscosity on, the AthenaK fixed-band RMS errors at 64², 128² and 256² are 0.00745, 0.01064 and 0.01006. The full-field error falls across these grids even though this band does not show a steady decrease. The five-time sample gives the same on/off preference at each of the two coarser resolutions.

## Completed 256² uniform KH with stock viscosity off

Job 57125464 reached t = 3 and postprocessed all 31 outputs. Its Slurm status is FAILED because the original verification used the archived 16-rank control. That starting state differed in 12 values of By by at most 1.285 × 10⁻¹⁶. The [corrected checker](../sherlock_mhdale/shear/fine.py) used the concurrent eight-rank control with the same binary, options, seed and input file. Their native double-precision initial dumps are byte-identical. Recheck from the project root with `PYTHONPATH=scripts:sherlock_mhdale python3 sherlock_mhdale/shear/fine.py local` using the local archives.

The run took 24,922 s on eight ranks, 7,440 steps and 743 remaps. Native total energy drift was +0.00270%, maximum mean-field error 3.91 × 10⁻¹⁵ and maximum native divergence error 1.69 × 10⁻¹². Neither the native transfer checks nor the sampled fields flagged nonpositive values. Five outputs each missed one of 4,194,304 quadrature samples. No cell was empty. None of the five post-start times in the peer comparison had missing samples.

With viscosity off, the [30-time mean magnetic relative L1](mhdale-kh-grid-pressure.csv) against AthenaK fell from 0.2292 to 0.06594 to 0.02715 at 64², 128² and 256². The 256² endpoint error was higher at 0.11648. Against RAMSES the corresponding 256² mean and endpoint were 0.02489 and 0.10443. The fixed-band pressure residual RMS against AthenaK fell from 0.00157 to 0.000625 between 128² and 256², while the grid-relative high-frequency residual rose slightly from 0.00343 to 0.00365. The latter band moves with resolution.

At [five common post-start times](mhdale-kh-sparse.csv) on 256², the viscosity-off mean magnetic error was 0.03815 against AthenaK and 0.03465 against RAMSES. The next lowest among the two presets each of AthenaK, Athena++ and RAMSES was Athena++ best at 0.10407 and 0.10324. MHD-ALE also had the smallest velocity error, while Athena++ best had slightly smaller density error. This comparison holds resolution fixed. It does not establish cost efficiency or apply to shocks.

## Remap CFL and physical CFL

For smooth uniform KH, the [64² paired timings](mhdale-kh-remap-cost.csv) varied the CFL of the internal remap integration only. The physical CFL stayed at 0.5 with stock viscosity off. In one eight-rank allocation the order was 0.1, 0.2, 0.4, 0.4, 0.2, 0.1. Every reverse repeat matched all 31 saved states byte for byte. The 0.1 control reproduced the earlier run. All six passed the physical checks.

| Remap CFL | Mean seconds | Total remap substeps | Mean magnetic L1 vs AthenaK | Total energy drift |
|---|---:|---:|---:|---:|
| 0.1 | 440.36 | 19,428 | 0.2292002 | −0.002065% |
| 0.2 | 296.62 | 9,870 | 0.2292003 | −0.002067% |
| 0.4 | 223.13 | 5,108 | 0.2292025 | −0.002114% |

The 0.4 setting delivered 1.97× speedup at a relative increase of 0.00097% in mean magnetic error. The coarse-grid endpoint error remained above unity. This experiment identifies a cost saving on this grid and does not resolve the late-time flow. The [analysis](../scripts/ale_kh_remap_cost.py) checks both reference codes.

For Orszag–Tang, [job 57130379](mhdale-ot-cfl.csv) changed the physical CFL from 0.5 to 0.7 at 128² with viscosity on. With twenty-step remapping, mean density and magnetic errors fell by 0.98% and 0.83% with either reference. Both improved at all 20 outputs. Velocity error fell by 0.87% on average. Repeated steps rose from 35 to 53, while remaps fell from 40 to 34. At the distortion trigger, mean magnetic error instead rose by 0.11% and total energy drift went from −0.00409% to +0.03194%. Prefer twenty steps at 0.7 for field accuracy at this resolution and the distortion trigger at 0.5 for total energy. These were separate allocations, so timing comparisons require repeats.


Job 57214237 follows the paired KH trials in the serial queue. It repeats the [remap timing experiment](../sherlock_mhdale/shear/remap_cost.sbatch) on 128² in order 0.1, 0.4, 0.4, 0.1 using the same eight ranks. The 64² test used all six trials and the reference remains the archived viscosity-off state at the corresponding resolution.

## Entropy output rules after inversion retries

[Job 57131836](mhdale-entropy-output.csv) compared midpoint and composite two-point Gauss samples using the positive degree 4/3 fit. The [independent checks](../scripts/ale_entropy_output.py) found zero missing or duplicated points across all 84 frames. Both rules used 64 sample points per output cell, with identical native time steps and magnetic audit histories. Over 20 post-start times the mean absolute error in double-precision cell-average density fell from 1.600 × 10⁻⁶ to 3.608 × 10⁻⁷ at 64² and from 3.994 × 10⁻⁷ to 2.265 × 10⁻⁸ at 128². After rounding the 128² Gauss result to single precision, the mean error was 3.446 × 10⁻⁸. The measured improvement comes from output integration. No remaps occurred on this smooth translation test.

## Rotor corners and strong blast checks

Jobs 57132104 and 57136741 stopped after the first 64² solves. The study driver omits four fixed Tóth and Fadeev lines present in the validation driver. The [schema check](../sherlock_mhdale/thermal/thermal_spec.py) verifies both original hashes and allows exactly this difference for the rotor and blast. Both controls matched the paired initial fields and reproduced every earlier saved frame.

* The blast with the full thermal limiter passed the positive density and energy checks, but total energy drift was +4.365%, including +4.356% accumulated over remaps.
* The rotor with transfer-only limiting had positive sampled pressure (minimum 0.0554), yet 18 closed-element checks flagged nonpositive values. Minimum specific internal energy was −0.002057. Withdraw the earlier transfer-only recommendation.

Jobs 57214360 and 57214365 follow 57214237. Both use the resume option in fresh directories, verify the original build and inputs, and check the completed 64² runs before continuing with the remaining trials. The rotor check triggers full limiting whenever transfer-only limiting fails.

## Quadratic rotor density bounds through 256²

[Job 57142536](mhdale-rotor-bounds.csv) reproduced every saved state and native magnetic audit from the instrumented type-1 control with the stock executable. All six configurations passed the sampled checks. At both grids the positivity-only bound (type 1) minimized mean density, velocity and magnetic errors over 15 times. Its minimum closed-grid density fell below 4 × 10⁻¹³. Type 3 raised this minimum to 0.600 at 64² and 0.578 at 128². At 128², changing type 1 to 3 increased mean magnetic error from 0.01530 to 0.01562 and total energy drift from +0.211% to +0.249%. Type 2 yielded a larger minimum density (0.681) but a mean magnetic error of 0.01768 and drift of +0.887%.

[Job 57218917](mhdale-rotor-fine.csv) tested the same two density bounds at 256² on eight ranks. Both runs used the same executable with diagnostics enabled and thermal limiting disabled. Both passed the closed-grid checks. The original transferred fields at 16 times matched all six retained single-precision snapshots per run after rounding. The [analysis](../scripts/ale_final_checks.py) recomputes the mean of 15 post-start relative L1 errors against AthenaK at 4096², from t = 0.01 to 0.15. Run `python scripts/ale_final_checks.py rotor-fine` with the native outputs and restricted references available.

| Density bound | Minimum density inside elements | Mean density error | Mean magnetic error | Mean velocity error | Energy drift | Steps | Wall seconds |
|---|---|---|---|---|---|---|---|
| 1 | 1.59 × 10⁻¹² | 3.432% | 0.8515% | 9.064% | +0.0862% | 688 | 2096 |
| 3 | 0.507 | 3.452% | 0.8499% | 9.038% | +0.0826% | 578 | 1956 |

Use quadratic specific energy and type 3 (`-ok 2 -ot 2 -or 1 -oa 3 -bpt 3`) for the targeted rotor comparison. Keep the ten-step remap schedule, viscosity and physical CFL 0.5. Type 1 has lower mean density error at every grid and lower mean magnetic error at the two coarser grids. Type 3 maintains a minimum checked density above 0.50 at all three resolutions while changing mean magnetic error by less than 3% relative to type 1. Density minima are sampled on the closed grid inside elements. A single timing per setting cannot establish a repeatable speed difference. Both cases reported at most one missing sample with no empty cells.


## Rotated Brio–Wu at 256²

[Job 57140472](mhdale-shock-history.csv) saved every other field at 256². Use outputs 2, 4, 6, 8 and 10 on all three grids. Projecting the diagonal initial discontinuity reduced mean magnetic error by 11.2%, 5.8% and 4.1% at 64², 128² and 256². At 256² the mean normal-field discrepancy fell from 0.000672 to 0.000600, but the peak at the last time rose from 0.00842 to 0.00876. Energy drift rose from +0.0249% to +0.0435%. The projected start improved all three mean field errors at nearly equal cost (559 versus 554 seconds). The stock run retained smaller final peak normal-field error and energy drift at this resolution.

## Higher potential degrees on the planar field loop

At 64² the [higher-degree trials](mhdale-higher.csv) used the distortion trigger and never remapped. Over 20 post-start times against the translated continuous field, the mean magnetic error fell from 0.002896 at degree 6 to 0.001570 at degree 8 and 0.001134 at degree 10. Times rose from 183 to 353 to 571 seconds. At degree 8, increasing quadrature order from 19 to 23 changed mean error by less than 4 × 10⁻¹¹ and cost 18% more. Degree 7 beat 6 for mean error but lost at the endpoint. Compare [the full time series and controls](../scripts/ale_refined_controls.py) before choosing a degree. These runs measure translating a represented field and sampling it, without testing transfer accuracy.

## GEM potential degree at 128²

[The five fixed-point histories](mhdale-gem-transfer.csv) now include job 57144940. With ten-step remapping, the net change introduced at transfers was −1.181% of the initial potential difference for degree 3, −0.309% for degree 4 and +0.0132% for degree 6. Summing absolute jumps gives 1.674%, 0.548% and 0.0552%. Thus the smaller net change at degree 6 also reflects smaller individual changes. Internal quadrature order varies with degree. Fixed coordinates need not track magnetic nulls.

Mean magnetic relative L1 against AthenaK was 0.008954, 0.008852 and 0.008897, respectively. Timings were 1,038, 1,486 and 4,037 seconds, with the degree-3 timing from a separate allocation. Degree 6 is useful for the transfer diagnostic. Degree 4 gave the smallest mean magnetic error in this group, with only a 1.1% improvement over degree 3. The final two-row flux estimates for degrees 4 and 6 were both about 0.219 even though the native potential differences were 0.19940 and 0.20002.

![GEM fixed-point flux and changes during remapping](mhdale-gem-transfer.png)

## Fast and slow waves at matched settings

The retry (57147089_0) completed all 18 trials. Together with the earlier slow-wave block there are [24 verified runs](mhdale-wave-summary.csv). At 128² the ten-step viscosity-on controls reproduced all 11 archived fields byte for byte. The [field analysis](../scripts/ale_wave_fields.py) divides the sum of absolute differences by the sum of absolute departures of the reference from its spatial mean. For vectors take the Euclidean norm at each cell. Include any simulated mean bias in the numerator. Recover pressure and velocity from the saved conserved fields before comparing.

[Mean relative errors](mhdale-wave-fields.csv) over ten post-start times, using the same distortion trigger for all rows below.

| Wave at 128² | Degree | Viscosity | Density | Velocity | Magnetic | Pressure | Seconds |
|---|---|---|---:|---:|---:|---:|---:|
| Fast | 2/1 | On | 7.79% | 7.94% | 7.70% | 7.76% | 97 |
| Fast | 2/1 | Off | 7.52% | 4.41% | 7.14% | 5.28% | 53 |
| Fast | 4/3 | On | 7.73% | 7.88% | 7.65% | 7.70% | 174 |
| Fast | 4/3 | Off | 3.47% | 2.24% | 3.79% | 2.29% | 101 |
| Slow | 2/1 | On | 10.20% | 10.05% | 9.96% | 10.19% | 355 |
| Slow | 2/1 | Off | 7.19% | 44.19% | 50.23% | 5.23% | 148 |
| Slow | 4/3 | On | 10.19% | 10.05% | 9.96% | 10.18% | 572 |
| Slow | 4/3 | Off | 76.86% | 19.98% | 59.24% | 40.55% | 628 |

Degree 4/3 without artificial viscosity had the lowest mean density, magnetic and pressure errors among the six fast-wave settings at both resolutions. Its mean magnetic error was 3.75% at 64² and 3.79% at 128². About two thirds of final magnetic residual power lay outside the wave direction on both grids. This weak refinement trend motivates [job 57226164](../sherlock_mhdale/waves/fine.sbatch), four 256² runs after 57218917. Use the five common post-start times for refinement. On the slow wave retain degree 2/1 with viscosity among stock choices. The distortion trigger never fired with that configuration, but fired 217 times at degree 4/3 without viscosity.

## Slow wave physical CFL at 128²

![Slow wave time-step sensitivity](mhdale-wave-cfl.png)

In job 57149328 the instrumented executable reproduced all eleven stock fields in the ten-step viscosity-off control and both distortion-triggered degree 2/1 controls. With viscosity off and ten-step remapping, the solver gained 0.955835% native mass, entirely at transfers. Uniform-grid sampling indicated +0.954305%. The distortion-triggered run without viscosity had no remaps and conserved native mass within roundoff, but the sampled estimate shifted by +0.00403%. Its mean velocity and magnetic errors were 44.2% and 50.2% of the respective wave signals.

With the same distortion trigger and viscosity off, reducing the physical CFL from 0.5 to 0.25 improved [mean errors](mhdale-wave-viscosity.csv) to 0.139% for density, 0.043% for velocity, 0.115% for magnetic field and 0.117% for pressure. Both runs had zero transfers. Mean magnetic error outside the propagation direction, expressed as RMS relative to the signal, fell from 58.16% to 0.097%. The smaller step increased runtime from 162 to 247 s. The full-viscosity control took 376 s and lost 17.39% of its initial density amplitude, while the half-CFL solution gained 0.00043%.

Job 57150139 held the quadratic viscosity term fixed and scaled only the linear term. At multipliers 1, 1/4, 1/16 and 0, mean magnetic errors were 9.96%, 2.65%, 0.737% and 2.83%. The zero multiplier reduced damping but increased off-axis noise. Reducing CFL with viscosity disabled gave lower error without changing the viscosity formulation. These measurements are for smooth waves over one period.

The [local checks](../scripts/ale_wave_viscosity.py) recompute native mass, saved-reference agreement and the four field errors. [Stock verification job 57227919](../sherlock_mhdale/waves/cfl.sbatch) follows 57226164. It requires the 128² slow-wave half-CFL run to match all instrumented fields byte for byte. Test both waves at 64² and 128², both degree pairs and CFL 0.25, plus degree 2/1 at 0.20, 0.30, 0.35 and 0.40 on 128².


## Physical time step and remap frequency on KH

[Job 57227971](../sherlock_mhdale/shear/kh_step.sbatch) and the original eight-rank control give four combinations at 128² with viscosity off and remap CFL 0.1. All four passed the physical checks. The [measurements](mhdale-kh-step.csv) use the mean relative magnetic vector error across 30 outputs. The [analysis](../scripts/ale_shear_trials.py) verifies the accepted steps between remaps, the input and executable hashes, and agreement with the batch report.

| Physical CFL | Interval in steps | Remaps | Error vs AthenaK | Error vs RAMSES | Total energy drift | Wall seconds |
|---|---|---|---|---|---|---|
| 0.50 | 10 | 370 | 6.594% | 6.539% | −0.00538% | 2516 |
| 0.25 | 20 | 370 | 6.600% | 6.545% | −0.01146% | 3106 |
| 0.25 | 10 | 738 | 6.165% | 6.092% | −0.03001% | 3347 |
| 0.50 | 20 | 197 | 7.373% | 7.332% | −0.01436% | 2560 |

Keep CFL 0.5 and a ten-step interval for the cost and energy balance. CFL 0.25 with ten steps minimizes magnetic and velocity errors, but takes 33% longer in these single timings and increases the magnitude of the energy drift by a factor of 5.6. At 370 remaps the magnetic errors agree to 0.007 percentage points with either reference. Equal counts need not imply identical transfer times. The smaller CFL did not reproduce the large accuracy gains seen on the compressive waves.

## Tóth with balanced starts and global transfer constraints

The [heat trials](mhdale-toth-heat.csv) restored the kinetic energy lost by interpolating the initial discontinuity as internal energy. They started within 0.002% of the reference total energy at 128². Neither symmetric velocity choice alone prevented negative specific internal energy. Both passed the sampled checks with thermal limiting. The bilinear start with linear specific energy then drifted by +0.900% at 128².

With the same start and limiter, [global mass, momentum and total energy correction at transfers](mhdale-toth-conserve.csv) reduced that drift to +0.0271%. Absolute sampled final momentum along the shock normal fell from 0.00397 to 0.000056. Mean density and magnetic errors against AthenaK fell from 0.08610 and 0.05980 to 0.08568 and 0.05927. With constant specific energy the corrected run had mean density error 0.08163, magnetic error 0.05965 and +0.0492% energy drift. Minimum specific energy on the closed grid was 1.50 for constant energy and about 10⁻¹⁰ for linear energy. Athena++ agreed on the ordering. Without the global correction constant energy had smaller errors but lost 3.52% total energy.

[Job 57230776](../sherlock_mhdale/toth/fine.sbatch) finished all four 256² simulations and postprocessed the fields. Its scoring step imported an older copy of the initial-condition helper without the nodal velocity function. No batch scores were available. We used the [current checker](../scripts/ale_final_checks.py) with `python scripts/ale_final_checks.py toth-fine` to recover [all four results](mhdale-toth-fine.csv). For future deployments stage `scripts/ale_toth_initial.py` beside `fine.py` and include it in the input manifest. The batch script now checks that import before any evolution.

The runs used the same experimental binary, a balanced bilinear start, thermal limiting and global correction. All passed the logged positivity and remap budget checks. The initial total energy agreed with the independent quadrature prediction within 10⁻⁹. Field errors below average outputs 2, 4, 6, 8 and 10. Comparisons within this table share the same times. The 128² means above use all ten post-start outputs.

| Specific energy | Schedule | Remaps | Magnetic error vs AthenaK | Magnetic error vs Athena++ | Energy drift | Seconds |
|---|---|---|---|---|---|---|
| Linear | Ten steps | 24 | 3.429% | 3.421% | +0.0230% | 876 |
| Linear | Distortion | 42 | 3.617% | 3.610% | +0.0445% | 824 |
| Constant | Ten steps | 24 | 3.760% | 3.753% | +0.0512% | 748 |
| Constant | Distortion | 44 | 3.913% | 3.906% | +0.0894% | 728 |

Use linear energy and ten-step remaps for accuracy in this experimental comparison. This was the slowest run and reached the thermal floor of about 10⁻¹⁰. Both constant-energy runs kept minimum specific energy near 1.5. Neither global conservation nor positivity at the sampled points certifies local accuracy. No experimental run replaces an excluded baseline.



## Matched wave comparison at 128²

[All four field errors](mhdale-wave-peers.csv) use identical analytic reference files verified byte for byte at each output. The [comparison](../scripts/ale_wave_peers.py) averages the ten post-start errors relative to the fluctuation in each field. It covers the two suite presets of AthenaK, Athena++ and RAMSES. None was retuned here. These comparisons concern accuracy at fixed grid size and do not establish a speed ranking.

[The stock CFL comparison](mhdale-wave-cfl.csv) covers 16 new cases and eight matched controls. Job 57227919 exited with a validation error. The degree 4/3 driver duplicated the time-step flag in its order metadata. The original checker expected this field to remain at CFL 0.5. The [corrected check](../sherlock_mhdale/waves/cfl.py) verifies both copies against the requested CFL, the solver log, actual command, binary, initial fields and analytic references. All 16 runs passed locally. The stock slow-wave run at degree 2/1 and CFL 0.25 reproduced all 11 fields from the instrumented trial byte for byte.

For accuracy on both smooth compressive waves through 128² choose degree 4/3 at CFL 0.25 with the distortion trigger, limited projection and viscosity off. At 64² the mean magnetic fluctuation errors were 0.165% and 0.167% on fast and slow waves. At 128² these fell to 0.0413% and 0.0416%. At CFL 0.5 the same setup gave 3.79% and 59.24% at 128². The slow wave had 217 remaps at 0.5 and none at 0.25. Neither fast-wave run remapped. The setting affects more than the number of steps.

At 128² the fast-wave magnetic error remained higher than Athena++ PPM/HLLD (0.0262%). On the slow wave the smallest of the six peer magnetic errors was RAMSES matched (0.347%). The peers did not receive this parameter search. For lower cost, degree 2/1 at CFL 0.4 gave 0.0696% and 0.114% magnetic errors in 40 and 122 seconds versus 85 and 314 seconds for degree 4/3 at CFL 0.25. These are single eight-rank timings. The 256² fast-wave experiment tested CFL 0.5 only.

Recompute with `python scripts/ale_wave_cfl.py` and `python scripts/ale_wave_peers.py`.

## Shear-sensitive Orszag–Tang at 128²

With the distortion trigger, switching the quadratic viscosity to the zero-floor shear sensor reduced the magnetic error on average. For the [time-integrated comparison](mhdale-ot-sensor.csv) using the trapezoid rule over all 21 outputs, the decrease was 14.35% against both AthenaK and RAMSES. The sensor won at 18 of 20 post-start times, but total energy drift went from −0.0041% to −0.1859%. The ten-step case improved mean magnetic error by 15.07% with a much smaller change in drift, from −0.0954% to −0.1019%. Assess the same six output times when comparing to 256².

## Fadeev island motion

[Six common times](mhdale-fadeev.csv) from the archived 64², 128² and 256² runs were compared with restricted AthenaK 4096² and Athena++ 2048² fields using `scripts/ale_fadeev.py`. All three solvers started at rest. Both signed magnetic perturbation amplitudes matched the cell-averaged prediction to within 0.01% on all grids. This rules out an omitted or reversed initial kick in the saved fields.

At 256² the mean midline flux difference between the maximum and the center of each chain was 0.05910 initially. At t = 6 it was 0.05916 for ALE, 0.00068 for AthenaK and 0.00024 for Athena++. ALE also retained nearly the initial difference at 64² and 128². At 256² the magnetic relative L1 differences at t = 6 were 13.30% and 13.01% against the two references, which differed by 3.67%. By t = 10 the references differed by 42.33% relative to AthenaK. Compare the early motion through t = 6 first. A midline flux difference alone cannot establish magnetic topology or a physical reconnection rate.

Total energy drift was +0.183%, −0.092% and −0.352% in ascending grid order. The cumulative remap contributions agree with these totals to within 0.0001 percentage points. Saved fields passed the positivity checks. Only the 64² native log was available for the intermediate-stage audit.

### First approach and rebound

![Fadeev magnetic peak separation and flux difference](mhdale-fadeev-history.png)

The [quarter-time histories](mhdale-fadeev-history.csv) resolve a rebound that is easy to miss in the six snapshots above. For each signed chain profile, measure the distance between the highest flux locations in the left and right halves, then average the two chains. All curves use 128² fields, including the two restricted references. Peak coordinates are quantized at the grid spacing and can switch between local maxima.

| Peak separation / box length | t = 1 | t = 1.5 | t = 2.5 |
|---|---:|---:|---:|
| MHD-ALE | 0.297 | 0.219 | 0.391 |
| RAMSES HLLD | 0.297 | 0.203 | 0.406 |
| AthenaK 4096² | 0.297 | 0.203 | 0.188 |
| Athena++ 2048² | 0.297 | 0.203 | 0.172 |

MHD-ALE reproduces the initial approach. Its peaks then separate again while the central flux difference remains nearly constant. RAMSES HLLD at the same grid size also rebounds. With no explicit resistivity, fitting the merger rate of one numerical reference could reward extra diffusion. Track the first minimum, rebound, flux change, energy drift and positivity separately.

The prepared 64² pilot in `sherlock_mhdale/shear/islands.sbatch` crosses artificial viscosity on/off with a ten-step interval or a distortion threshold of 1.25. It ends at t = 3 with 13 outputs and a fresh eight-rank control. Verify the deployed binary hash and identical starting fields across all four before comparing. These trials were never submitted and are outside the publication scope.

## Blast with global transfer constraints

Sherlock job 57214360 finished the [six cases](mhdale-balanced-resume.csv) at 64² and 128². All three modes use the full thermal limiter and viscosity. Mode 0 is the limiter alone. Mode 1 rescales density, shifts velocity and rescales thermal energy to recover the preceding global mass, momentum and total energy at each transfer. Mode 2 adds backward and forward error compensation on the scalar magnetic potential. None is a stock solver setting.

| Grid | Mode | Total energy drift | Final density error | Final magnetic error | Wall seconds on 8 ranks |
|---|---|---|---|---|---|
| 64² | 0 | +4.365% | 7.33% | 3.10% | 39 |
| 64² | 1 | +0.00856% | 7.01% | 3.16% | 28 |
| 64² | 2 | +0.00859% | 7.16% | 3.18% | 41 |
| 128² | 0 | +3.879% | 5.55% | 2.12% | 220 |
| 128² | 1 | +0.00300% | 5.35% | 2.09% | 220 |
| 128² | 2 | +0.00306% | 5.38% | 2.09% | 347 |

Use mode 1 for the experimental comparison. Mode 2 added cost and gave slightly higher unrounded field errors at both resolutions. Times are individual measurements. The 64² mode 0 control came from the original allocation with the same executable hash. At 128² the limiter alone accumulated 3.876 percentage points of drift during 31 transfers. Mode 1 reduced the net contribution from transfers to less than 10⁻¹² percentage points. The remaining drift arose between transfers. The reversal in the magnetic error change with resolution precludes claiming a systematic gain in accuracy.

Run `python scripts/ale_final_checks.py balanced-resume` with the original and resumed archives. The checks match the initial states, executable and input specifications, compare the local scores to the batch report, and recompute density, pressure, mass, total energy and magnetic energy from all 66 saved fields. The thermal checks cover accepted steps and transfers on a 9 × 9 grid including element corners. Specific energy reached about 10⁻¹⁰ after limiting. This demonstrates positivity at the checked points with the limiter active. It does not certify every intermediate value. Errors use the restricted AthenaK 4096² final state at t = 0.01.

## Fast wave through 256² at CFL 0.5

All four [256² trials](mhdale-wave-summary.csv) in 57226164 finished with positive sampled density and pressure and passed the native checks. The [matched comparison](mhdale-fast-wave-matched.csv) uses the same five times on every grid, at 20%, 40%, 60%, 80% and 100% of one period. Errors below are means of relative L1 errors normalized by the analytic fluctuation in each field after subtracting its spatial mean. The numerator includes any error in the mean.

| Degree | Viscosity | Density | Velocity | Magnetic field | Pressure | Wall seconds on 8 ranks |
|---|---|---|---|---|---|---|
| 2/1 | on | 4.29% | 4.43% | 4.32% | 4.27% | 578 |
| 2/1 | off | 7.20% | 8.21% | 6.45% | 4.34% | 245 |
| 4/3 | on | 4.24% | 4.38% | 4.27% | 4.22% | 1013 |
| 4/3 | off | 6.57% | 3.86% | 4.38% | 5.14% | 678 |

At 256² and CFL 0.5 choose degree 2/1 with viscosity for the balance of error and cost. Degree 4/3 with viscosity gave the lowest density, magnetic and pressure errors but took 75% longer. Without viscosity, degree 4/3 gave the smallest velocity error. Its mean magnetic error was 3.85%, 4.33% and 4.38% on 64², 128² and 256². Its advantage on the coarser grids did not persist. These measurements do not predict performance at other time steps.

Each output sampled 4,194,304 points. Across 44 outputs no cell was empty, no point was counted twice and at least 62 of 64 points per cell were present. The largest number missing was 183. The [sampling check](../scripts/ale_wave_fields.py) sums the largest magnetic residuals in as many cells as there are missing samples at each matched time. Even attributing all of those residuals to missed samples would remove at most 0.062 percentage points from any five-time mean at 256². This bounds the measured contribution in potentially affected cells. It cannot reconstruct the missing values or measure other projection errors.

Recompute with `python scripts/ale_waves.py` and `python scripts/ale_wave_fields.py`. Keep the native frame metadata alongside the saved fields.
