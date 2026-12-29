# Handoff

## Configuration review and figure styles, 2026-12-29

[Review](docs/configuration-review.md) covers all 38 non-ALE setups, 2,992 accuracy points and [29 matched pilot pairs](docs/configuration-pilots.csv). All five batches with results are accounted for. Job 57382112 stopped in the checker on the static AREPO loop at 64² and CFL 0.45. Its saved diagnostics confirm a pressure flag and magnetic energy growth by 418,000×. The remaining cases ran in 57384483 and 57384484, with Phantom in 57382075 and the final 256² vortex pairs in 57388823. See [reproduction notes](sherlock_config_review/README.md). No follow-up submission is needed. Sherlock work is subject to /etc/agents/AGENTS.md.

GIZMO’s planar startup loses the vertical velocity required on four tests. Count those 20 completions only. The experimental build reduces the mean magnetic error on aligned and oblique Alfvén waves by 95× and 83× at 256². Keep this separate from the ranked stock build. Retain 20 neighbors, Phantom’s original tolerance and AREPO’s standard Courant factor for aggregate comparisons. Report the 26% time saving at 0.45 on moving-mesh Orszag–Tang with its error penalty. GIZMO reaches 9 of 14 eligible targets. Removing the B = 50 blast or screening for positive saved states swaps the leading two RAMSES II setups. The common and self-reference rankings use corrected coverage.

The paper and supplement retain 14 and 9 figures. The ALE and three scale diagnostics share manuscript_figures.style and fit_text. The unnumbered GIZMO histories are linked beside the setup audit. Keep the private manuscript and source archive local. Use scripts/check_figure_fonts.py after rebuilding the site.

## MHD-ALE publication update, 2026-12-28

All 53 Sherlock validation tasks finished. With the reused 128² boosted KH control, [36 of 54 cases passed](docs/mhdale-validation-progress.csv). All nine rotor and nine magnetized blast cases failed physical checks. Job 57108401 matched the local measurements on 51 rows. Its three missing scores came from a wrong path for the reused control. We corrected the lookup and recovered all three from saved data. The [45 paired outputs](docs/mhdale-boost-validation.csv) show why integrated magnetic energy alone is insufficient. The 256² twenty-step pair agreed within 1.5% in energy but differed by 63.9% in the field at t = 3. Keep these trials separate from the main scorecard.

**Wave checks are complete.** Sherlock job 57227919 returned an error because the degree 4/3 driver repeats the Courant number in its order metadata. The corrected validator checked all 16 new simulations and eight controls. The [matched measurements](docs/mhdale-wave-cfl.csv) support degree 4/3 at CFL 0.25 without viscosity through 128² on smooth compressive waves. At 128² the slow-wave remap count dropped from 217 to zero when CFL fell from 0.5 to 0.25. The 256² fast-wave runs tested only CFL 0.5. Keep the targeted results outside the fixed rankings.

**KH time-step checks are complete.** [Job 57227971](docs/mhdale-kh-step.csv) passed all three trials. Keep physical CFL 0.5 and ten steps for the matched comparison. At 128² two settings gave 370 remaps and mean magnetic errors within 0.007 percentage points using either reference.

**Tóth is closed.** The scoring import failed after postprocessing on 57230776. Recomputing from saved data with the current helper verified [all four runs](docs/mhdale-toth-fine.csv). Keep the linear-energy ten-step variant in the experimental discussion only.

**All MHD-ALE validation is closed.** The 20 runs in 57110193 and four reused controls passed, with [all 24 scores](docs/mhdale-factor-checks.csv) verified against 57110194. Keep potential degree 3 for uniform KH at the measured cost and degree 4 for the planar loop. The supplement reports the matched 128² tradeoff. No further runs are planned.

See [publication decisions](docs/mhdale-publication.md) and [run audit](docs/mhdale-paper-audit.csv). Preserve the original completion count of 76/77. Of those completions 28 fail the native energy check. The remaining runs give 7 hits on 10 eligible curves. The tuned viscosity-off result is a separate smooth KH comparison (main Figure 10). The original boost spectra use viscosity on. Avoid merging the baseline, projected, and tuning archives. The publication pass uses existing runs. Only a specific publication blocker would justify a new trial.

Sherlock 57214360 passed all six [experimental blast checks](docs/mhdale-tuning.md#blast-with-global-transfer-constraints). At 128² total energy drift fell from +3.88% to +0.0030% with the global correction. Magnetic error moved in opposite directions at 64² and 128². This is in the supplement only. The published page includes both supplementary tables and all 23 figure captions. The clean archive rebuild reproduced both PDFs in text and layout. The [referee checks](docs/mhdale-publication.md#referee-checks-on-the-mhd-ale-comparison) give MHD-ALE 7, 6 and 5 of 10 targets for the three threshold setters.

The [rotor comparison](docs/mhdale-rotor-fine.csv) is closed. Use quadratic specific energy and type-3 density bounds for targeted work. Type 3 kept the minimum checked density above 0.50 across 64²–256². The [separate experimental limiter](docs/mhdale-rotor-edges-resume.csv) failed at every resolution when applied only during transfers. Both findings are in the supplement. No main-suite substitution.

Written 2026-10-11 (late evening, Pacific) so the work can go on from another computer or with another assistant.
Read this first, then `README.md` and `docs/` (codes, tests, results, issues found, Sherlock, notebook, data, status).

## 1. Who and how

- **lyxia** (Luke Xia) runs the project with Tom Abel (KIPAC); Eric Moseley is a collaborator.
- **lyxia authenticates to Sherlock** (password + Duo). The assistant may use lyxia's existing SSH login while it is
  open and attended. When it is closed, hand over exact commands, one per code block:
  - *sending or fetching files:* one Mac command, `tar … | ssh … 'cd /scratch/users/lyxia/mhd-study && …'`
    (patterns in `docs/sherlock.md` and in each bundle's README);
  - *checks:* plain "on Sherlock" commands, usually `bash -l …/status.sh`.
- lyxia pastes the output back. Diagnose from that; do not ask them to investigate.
- lyxia is short on assistant usage: short replies, exact commands, no long explanations unless asked.

## 2. Rules that must hold

- **Tom Abel's solver source is not in this repository** (public, no licence). `bash scripts/fetch_solver.sh`
  restores it. It is edited only on the branch `sweep-fixes` of the clone `GLMMHDTurb/`, which Tom asked for on
  2026-10-15 (item "Fix branch" in section 4); `main` there and every `vendor/` copy of the original stay untouched,
  and the branch reaches Sherlock only through `sherlock_fixes/prepare.sh` (into a git-ignored `vendor/`).
- **The website pages are unlisted.** They live in the `mhd/` folder of the website repository
  (`Solaceonx/solaceonx.github.io`). Nothing on the home page or research page may link to them; every page carries
  `noindex`. Do not write their address into this repository's documents.
- **Website commits:** author `Luke Xia <lyxia@mac.lan>` (`git -c user.name=… -c user.email=…`); a bot commits there
  every two hours, so `git pull --rebase` before pushing.
- **The notes page** (`progress/notes.html` → `mhd/notes.html`) is lyxia's private notebook: encrypted in the
  browser, synced to the `notes` branch of the website repository with a token only lyxia holds. Never read the
  notes, never record the password or a token. Test the page with requests to `api.github.com` stubbed, then clear
  the test browser's storage.
- **On Sherlock:** read `/etc/agents/AGENTS.md` at the start of each session and after any context summary, then read the
  relevant topic files. Compile on a compute allocation. Stage new scripts in side directories and check Slurm status
  at least 60 seconds apart. Use job dependencies to start later work after successful checks.
  Never overwrite a script that may be running (extract to a side directory, then `mv`), and never resubmit a job that
  is still in `squeue`.
- **Other papers' figures:** only CC BY ones may be copied (Tomida et al. 2026). `paper_figures/` holds figure PDFs
  and nothing else.
- **lyxia's Mac:** keep compute light (rendering all test movies takes about 35 minutes: run it in the background and
  say so); the project may use about 100 GB; raw movie frames are deleted after rendering.
- **Wording:** Tom's kernels are labelled "Abel et al." on pages and movies, not "advisor".
- **Look:** STIX text, one colour per code family, cmasher or `mako` colour maps (`scripts/plot_style.py`). Fields
  to type in must look like boxes; lists should be compact. Shared analysis plots have no gridlines.

## 3. What is where

| | In this repository | Only on lyxia's Mac | Only on Sherlock |
|---|---|---|---|
| Code | every bundle, script and page | Tom's source (`GLMMHDTurb/`, `*/vendor/*.jl`), `external/` | built codes in `$MHD_CODES` |
| Data | `turb_results/`, `progress/sweep_status/`, `progress/setups.json` | `sweep_results/` (3.3 GB), `*/returns/` (50 GB of archives), `scripts/out/` (4 GB) | `$SCRATCH/mhd-results-*` (2.5 TB; purged 90 days after last change, from 2026-12-29) |
| Media | `progress/media/` except the three folders at right | `progress/media/tests/` (test movies; also on the website), `media/movies/`, `media/gpu/` | |

**Publishing the site works only on the Mac.** `scripts/publish_site.py CLONE` deletes `CLONE/mhd` and rebuilds it
from the local `progress/` and `scripts/out/`. On a machine without those media it would drop the movies. Elsewhere,
either edit files inside the website clone's `mhd/` directly, or first copy `CLONE/mhd/media/*` into
`progress/media/` and `CLONE/mhd/files/scripts/out` into `scripts/out`.

To publish (on the Mac), never piping the publisher's output, and stopping if it exits non-zero:

```bash
python3 scripts/publish_site.py /path/to/site_clone
```

then, in the clone: `git add mhd`, commit as above, `git pull --rebase`, `git push origin HEAD:main`.

Tools: figure and page scripts run with the conda `python3` (numpy, matplotlib, seaborn, cmasher); movies with
`.venv-movie/bin/python` (`scripts/requirements-movie.txt`); Julia 1.12 with `--project=sherlock_sweep/env`.

## 4. In flight (as of this note)

**2026-11-29 (status; corrects the Enzo entries below).** The Sherlock queue is empty. Commits here are by Solaceonx,
without trailers. Fetched to `newcodes_results/` (text records, plus `state_020.bin` of the Alfven runs): 53999221 seed 43,
53999222, 53999227, 53998983, `mhd-results-timestep` (22 runs, all complete), `mhd-results-enzo-ct3` (107 records).
- *Why two Enzo tasks died:* 53449945_3 and _4 both ran on node sh03-17n18. Enzo in _3 got errno 5 (Input/output error)
  from an HDF5 write to $SCRATCH at 12:47-12:49 on 2026-11-23; in _4 it crashed in fprintf inside EvolveHierarchy at
  12:17, as it would on a stream that failed to open (inferred). Runs of the same array on other nodes wrote to $SCRATCH
  without errors in the same hour, so the fault was local to that node. The runner read both as killed and
  `production.sbatch` exits 1, which Slurm does not requeue (its message "it will be requeued" holds only for preemption).
- *Settings audit (manuscript/settings_audit.md, not in git):* Enzo's source default for `MHD_CT_Method` is 2; only its
  documentation says 3, so the entries below that call 3 the default are wrong. The 13 missing method-3 runs are on hold:
  pilot the CT options first. The paper no longer calls the high-order set-ups the authors' recommendation. Not verified:
  gPLUTO (GitLab refused).
- *Enzo CT method 3 is incomplete:* 107 of 120 runs planned below 512³ (96 complete, 11 failed). Never run: decay seed 43
  at 64-256³, decay seed 44 at 32-256³, decay_supersonic seeds 42 and 43 at 64-256³. Nothing resubmitted.
- *The 11 failures:* five are NaNs (blast_2d_b100 128/512, blast_3d_b100 128/256, blast_3d_b50 256). Six reached the suite's
  step limit after the time step collapsed (decay 256, field_loop 256/512, field_loop_3d 128/256, orszag_tang_3d 256; e.g.
  field_loop 256: 9,560 steps to t = 2 with method 2, 77,312 steps to t = 0.98 with method 3). Like for like (the 107
  runs in both sets) method 2 failed 2. "9 against 4", reported earlier, compared different sets of runs.
- *Time-step check, recomputed from the fetched states:* Enzo +0.525/+0.262/+0.130 %, Castro -0.968/-0.487/-0.244 % at 256²
  (CFL 0.30/0.15/0.075); the same halving at 64-512².
- *Shared-state pilot 53999222:* `--verify-pilot` passes (plateau; energy drift 4.5e-11 at 128³, 1.2e-8 at 256³). Against
  256³, the 128³ decay ends with 1.014 of the kinetic and 0.735 of the magnetic energy; first 25 % departure at k = 15
  (solenoidal), 41 (compressive), 9 (magnetic). The check does not bound the restricted faces' divergence (1.8e-4, 4.9e-4).
- *Explicit diffusion 53999227 (one realization, shared 256³ family):* HLLD over HLLE end magnetic energy +13.6 % ideal and
  +1.75 % with nu = eta = 0.005 at 128³; +11.9 % and +0.56 % at 256³.
- *MPI-AMRVAC:* the Orszag-Tang HLL/minmod retry (53998983) finished, 2048² to t = 0.5, finite; not yet compared with the
  Athena references. Kelvin-Helmholtz (53914061_2) hit its 24 h limit and left no output.
- On 2026-11-23 I extracted `newcodes_run.py` and `production.sh` over the live copies while 53449945_5 was running,
  against the rule above. The change only added variants; that task completed.

**2026-11-28 (Sherlock status check):** In the 128³ instrumented comparison (53999221), the first pressure floor in the
uncorrected smooth-start seed 42 appeared in the step starting at t = 0.01566. The first density floor followed at
t = 0.02521. The timestep fell to 1.32e-15 and the solver hit its cycle limit at t = 0.02533. With FOFC, the first
prediction flagged the same cell and step, and the run reached t = 0.20 with peak relative total-energy drift 5.01e-8.
Both instrumented saturated-start cases reached t = 0.20 with all 11 finite outputs. Peak drift was 2.30e-6 without
FOFC and 5.05e-11 with FOFC. The paper records the trace. The case summary was reproduced from the local logs under
`newcodes_results/mhd-results-decay-followup/53999221/seed-42/`, including matching cell and face input hashes.
At 10:48 Pacific, seed 43 was waiting for an array slot. The 256³ shared-state pilot (53999222) was still driving on
two H100s, with its last inspected output at t = 0.36. The 1024³ reference awaits the 256³ saturation, checkpoint
restriction and paired decay checks. `sherlock_sweep/tools/decay_reference_metrics.py --verify-pilot` validates the
saved metrics once the 128³ and 256³ pilot outputs are available.

The first explicit-diffusion job (53999225) completed the wave calibration and all four 128³ shared-start decays. Both
flux solvers matched the predicted 128² Alfvén-wave damping to within 0.015%. The endpoint magnetic-energy gap between
PLM/HLLD and PLM/HLLE fell from 19.5% of HLLE in the ideal runs to 2.62% with viscosity and magnetic diffusivity 0.005.
The paper labels this as one resolution and one realization. The convergence job 53999227 depends on the shared-state
pilot. The summaries are in `newcodes_results/mhd-results-dissipation-followup/53999225/`.

**2026-11-28 (deeper tests):** The verified 512³ AthenaK MPI runs reached t = 0.20 for both seeds with all 11 outputs
finite. Peak relative energy drift was 2.50e-9 for seed 42 (53914418) and 5.39e-10 for seed 43 (53911987). The paper
now includes these runs in the decay table, the figures and all three reference comparisons. Against RAMSES II UCT-HLLD,
the relative kinetic and magnetic measures are 1.20 and 1.22 for corrected AthenaK and 1.22 and 1.13 for corrected
AthenaPK. AthenaK leads the magnetic measure and AthenaPK leads the kinetic one under all three references.

The shared 128³ pilot (53913807) selected t = 1.8, rms Mach 8.99 and gamma = 1.01. AthenaK with and without FOFC
finished with energy drifts 5.05e-11 and 2.30e-6, respectively. RAMSES II UCT-HLLD finished with drift 1.28e-10.
See `docs/tests.md` under “Deeper follow-up experiments” for the paired runs and where each result is recorded.

**2026-11-27 (AthenaK extension and independent references):** The manuscript now reports the 64³, 128³ and 256³ FOFC
results, generated from six archived energy histories by `scripts/manuscript_numbers.py`. At 256³, job 53912675 ran
both original seeds on one H100. It replaced 53911692, which stopped in the Bash wrapper before launching AthenaK.
Both seeds reached t = 0.20 with 11 finite states. Maximum relative total-energy drift was 2.72e-8 and 1.27e-8
(seed 42 then 43). Seed 42 reached 12.15 GB peak device memory. The fetched diagnostics, spectra and provenance are in
`newcodes_results/mhd-results-athenak-fofc/53912675/`. At 512³, two H100s are needed for memory.
Slurm array 53911987 tests each seed separately using CUDA-aware MPI build 53911980, which completed successfully.
Each run requests up to three hours and at least 75 minutes if backfilled.
Each array element first exercises the MPI output path at 32³. Use the same endpoint and energy criteria as at 64³ and
128³: all 11 finite diagnostics through t = 0.20 and peak |E/E(0) − 1| below 0.01.

Saturated-start job 53913807 depends on the dedicated AthenaK MPI build 53913175. A 16³ rehearsal found that AthenaK's
Newtonian driving updated the momentum without accounting for the work in total energy. The dedicated build includes
that work in the driving step and in its mean-momentum removal. The updated pilot chooses the latest checkpoint that
passes the plateau check after one box-time. The corrected 16³ rehearsal selected t = 1.0, with rms Mach 9.06 and
12.2% and 16.1% changes in the two windowed energies. The AthenaK importer reproduced the exported conserved fields
at Float32 precision. In that 16³ rehearsal, the smooth start without FOFC stopped near t = 0.036. Both methods
finished from the driven state, with maximum energy drift 5.68e-6 without FOFC and 1.27e-9 with FOFC. The archived
rehearsal is in `newcodes_results/mhd-results-saturated-local/2026-11-27/`. The first comparison at benchmark resolution
drives one 128³ realization. It requires rms Mach 8–10 and changes of at most 20% in mean kinetic and fluctuating
magnetic energies across two successive windows. AthenaK with and without FOFC and RAMSES II UCT-HLLD then start the
unforced decay from that shared state, with gamma = 1.01 during preparation and decay. A 1024³ reference remains
contingent on validating this setup. For that comparison, drive one resolved realization, conservatively restrict its
cell state and area-average its CT faces for the coarser runs, and verify the distributed restart and analysis I/O.
The driving diagnostics and initial-condition provenance are retained with the
runs. The independent MPI-AMRVAC v3.2 setup uses the same initial
conditions at each grid and a 2.5D HLLD/Cada3/SSPRK3/GLM scheme for rotated Brio–Wu, Orszag–Tang and uniform-field KH.
Local 32² and four-rank 128² runs verified all three initial imports and final times. Verification job 53914060
completed. Array 53914061 runs the 2048² references, which retain snapshots restricted onto 256² and 512² grids.
Kelvin–Helmholtz is running with a 24-hour limit scaled from the pilot's runtime. The other two cases have six hours
each. The first build (53913293) exposed a race in the upstream makefile. The retry stages the required header
before starting the parallel compile. Compare each endpoint with the existing AthenaK 4096² and Athena++ 2048²
references. MPI-AMRVAC provides a different divergence-control scheme alongside the two Athena references.
At 14:16 Pacific, both 512³ AthenaK seeds and the 128³ saturated-start pilot were waiting for GPU allocations.
MPI-AMRVAC rotated Brio–Wu and Kelvin–Helmholtz were running. Orszag–Tang was waiting for an array slot.

**2026-11-27 (AthenaK Mach 9 flux-correction pilot complete):** AthenaK PPM4/HLLD/RK3 at 64³ and 128³, seeds 42 and 43.
The original four runs hit their cycle limits at actual times 0.01881–0.02568. Use variant `best_fofc` in
`sherlock_sweep/codes/external.py`: the deck adds `<mhd>/fofc = true` and raises `<mesh>/nghost` from 3 to
the required 4. Sherlock job 53862485 stages all four cases in one H100 allocation via
`sherlock_sweep/jobs/athenak_fofc.sbatch` (COMPLETED in 3 min 38 s). All four reruns used the original H100
executable, configuration and byte-identical initial-condition specs. They reached t = 0.20 with 11 finite outputs each.
Maximum |E/E(0) − 1| was 5.69e-8 and 1.62e-10 at 64³, and 5.01e-8 and 2.41e-8 at 128³ (seed 42 then 43).
All are below the paper's 0.01 limit. Full results are in `$SCRATCH/mhd-results-athenak-fofc/53862485` and the
fetched diagnostics, spectra and provenance are in `newcodes_results/mhd-results-athenak-fofc/53862485/`.

**2026-11-27 (time-step check complete, paper updated):** `production.sh none timestep-check` wrote 22 completed runs
to `$SCRATCH/mhd-results-timestep` (Enzo CT method 3, array 53515764, and Castro PPM, array 53515773).
Both codes ran the aligned and oblique Alfven waves at CFL 0.15 on 64–512², and the aligned wave at CFL 0.075 on
64–256². The CFL 0.30 baselines are Enzo method 3 in `$SCRATCH/mhd-results-enzo-ct3` and the original Castro PPM
runs in `newcodes_results/mhd-results-newcodes`. At 256² on the aligned wave, the signed amplitude errors at CFL
0.30, 0.15 and 0.075 were +0.53%, +0.26%, +0.13% for Enzo and −0.97%, −0.49%, −0.24% for Castro. Compute these from
the magnitude of the fundamental Fourier coefficient of B_y + i B_z in `state_020.bin`, divided by the projected
exact amplitude 0.1 sinc(1/N), with sinc(x) = sin(πx)/(πx), then subtract one. The near-linear scaling at fixed
grid spacing supports a leading first-order time-step error. The source in each code remains unresolved.
The paper keeps the original Enzo CT method 2 runs in its tables, figures and rankings. The method 3 runs are
diagnostics and the separate 512³ production rerun remains on hold.

**2026-11-24 (Enzo CT rerun result):** method 3 gives similar first-order Alfven errors to method 2. The initial states
agree with the projected reference to 2e-8 and the phase errors are small. Method 3 has 9 failed runs (2D blast b100
128/512, 3D blast b100 128/256 and b50 256, decay 256, field_loop 256/512, field_loop_3d 128), compared with 4 for
method 2 (3D blasts b50/b100 at 256/512).

**2026-11-23 (Enzo CT rerun):** the first Enzo production ran CT with `MHD_CT_Method = 2` (Lax-Friedrichs electric
field, fixed dissipation speed: first order on the Alfven waves); Enzo's default is 3 (upwind, Gardiner & Stone 2005).
`newcodes_run.py` now sets 3. Submitted with `bash -l production.sh none enzo-ct3` into `$SCRATCH/mhd-results-enzo-ct3`:
arrays 53449941 (planar, 3 tasks of 6 lines) and 53449945 (3D to 256^3, 5 tasks of 2 lines). The 512^3 array is on hold
(`production.sh none enzo-ct3-512`, optionally `ENZO_CT3_TESTS="decay_supersonic|decay"`, about 17,000 core-h, runs
0.2-31 h on 128 ranks). Also 2026-11-23: README rewritten for all 15 codes; RAMSES forcing bug is open
upstream as ramses-organisation/ramses#361 (Teyssier); PRs to Tom drafted in manuscript/outreach_drafts.md.

**2026-11-16, overnight (lyxia: get the paper ready, "like Kritsuk et al. 2011 but way more in-depth"; time-averaged
windows for the nested spectra; RAMSES II driven turbulence with UCT-HLLD).** Sherlock was not touched (lyxia asleep: the
shared login is used only while they are present). Done on the Mac:
- *Nested spectra over a window:* `nested_figures.fig_window` -> `nested-window.png`, `nested.json["window"]`: each snapshot's
  central-cube spectrum divided by its variance, averaged over every snapshot from t = 0.3, bootstrap intervals; one snapshot
  pair alone gives a velocity ratio 0.1-2.4. Velocity 0.72 (0.52-0.97) at 256³, 0.75 (0.46-1.28) at 512³. Page text updated.
  Longer windows ready, NOT submitted: `compare.jl` cases `*_long` (commands in `sherlock_nested/README.md`, last section).
- *RAMSES II driven turbulence, UCT-HLLD:* `sherlock_turb/ramses2_turb.py` + `ramses2.sbatch` (one H100: TURB build via
  `sherlock_miniramses/build.sh` with `MINIRAMSES_TURB=1`, 32³ trial, then Mach 3/10/30/50 x 128/256 x seeds 1, 2). Tested on
  a Mac CPU build (HLLD) end to end and rehearsed with stand-ins for Slurm. NOT submitted: send command in
  `sherlock_turb/README.md` (last section).
- *Paper:* `scripts/manuscript_decay.py` (K11's Table 1 and Figs. 1, 2, 4 for every code on decay_supersonic ->
  `progress/media/analysis/decay_k11.json`), new figures in `manuscript_figures.py`: decay_rates, decay_dissipation,
  decay_bandwidth, factorial (order x solver), robustness_more (codes after the sweep); all paper figures redrawn; five added
  to Our figures (published, website f602ff4). Findings: E_K at t = 0.2 within 0.91-1.04 of the reference (RAMSES II
  UCT-HLLD), E_M 0.67-1.01; ESB at 256³ 0.05-0.20 (u), 0.05-0.14 (B); every PPM/HLLD/RK3 "best" set-up (6 codes) stops by
  t = 0.02 at every grid; HLL-family codes' high chi = P_d/P_s at k > 100 is lost solenoidal power (they keep 0.30-0.71 of it,
  0.75-0.95 of the dilatational); classic RAMSES and RAMSES II agree to 0.04 % in E_K.
- *Later the same night:* the decay analysis averages both seeds, each against the reference's same seed, and drops runs whose
  total energy moves by more than 1 %: only AthenaPK PLM/HLLE 512³ seed 42 (+180 % between t = 0.04 and 0.06, time step 4x
  smaller there; every other run holds 0.07 % or better). That run had made AthenaPK look least diffusive (1.11); with seed 43
  alone it is 0.85, with the HLLE codes. Worth telling the AthenaPK developers (energy floor or first-order fallback?).
  RAMSES II GEM fp32 "order drop" explained: at 512² the sheet goes plasmoid-unstable and fp32/fp64 reconnected flux, equal to
  1e-5 until t ~ 0.7, diverge exponentially to 39 % (256²: within 0.8 %); not a precision floor.
- *Next for the paper (my order):* (1) a K11-faithful start: drive MHD at Mach 9 with B0 = 0.3 to saturation in one code and
  start every code from that state (needs a state-file reader in AthenaK/Athena++/AthenaPK/Cholla/gPLUTO/Enzo; RAMSES, RAMSES II,
  AREPO and Abel et al.'s kernels read states already); (2) submit the RAMSES II turbulence job and the nested long windows;
  (3) the [TODO]s in main.tex (code references, the limiter options each "best" set-up left at defaults, accuracy text for the
  new codes, a driven-turbulence figure).
- *Manuscript draft:* `manuscript/` (main.tex, AASTeX 7; `numbers.tex` from `scripts/manuscript_numbers.py`, every number a
  macro; `tables/decay.tex`; refs.bib). Kept OUT of git (`.git/info/exclude`): the repository is public and the draft names
  Tom and Eric as authors; lyxia decides where it lives. Build: `cd manuscript && latexmk -pdf main.tex`.

**2026-11-18 (lyxia: write the ApJ paper; authors Xia, Abel, Moseley):** `manuscript/main.tex` rewritten in full (23 pages,
AASTeX 7 twocolumn, appendices A-G; still out of git). Every number is a macro from `scripts/manuscript_numbers.py`
(new: precision, mhdale, benchmark, scorecard -> `manuscript/tables/scorecard.tex`, equal_steps, fofc, selfconv, refcheck,
nodes_per_gpu, turbulence_ramses2). New figures in `scripts/manuscript_figures.py`: accuracy_all, driven, precision_floor,
mhdale; `nested_figures.py` writes `paper_figures/nested_window.pdf` from the long windows (512^3 spectra computed on
Sherlock by `sherlock_nested/cube_spectra.py`, only `cube_spectra.npz` fetched). Two internal referee rounds in
`manuscript/review/` (round 3 recommends acceptance after author details and funding; new figure rate_accuracy replaces speed). Findings from them: RAMSES II takes as many steps as AthenaK (its Courant 0.8 is a sum rule), the
GLM kernels 3.1x; the two references (AthenaK 4096^2, Athena++ 2048^2) agree to 5-16 % of the median error except the
current sheet (1.2x: not interpretable); decay ratios agree between seeds to 4 % (Re) and 9.5 % (E_M); fp32 floor of
AthenaPK PPM = 0.55 x 2^-24 x steps; Athena++ PPM/HLLD robustness now 121/130 (non-finite decay runs no longer counted).
**2026-11-19 (paper, round 5):** Castro and Nyx are in the paper (Table 1, 2, Figs 1-4, decay table, appendices B and E).
Castro: first order on the Alfven waves (PLM = PPM; flattening off gives bit-identical states; cause untraced), second order
on entropy; both setups fail every magnetized blast (Castro's "invalid density" retries run out); PLM fails the Mach 9 decay
before the first output, PPM finishes (Re_eff 0.73). ~0.06-0.08e9 updates/s per H100. Nyx (hydro, 4 tests) finishes all.
Castro's start-up div B check (|div B| <= 1e-10 |B| per cell, no absolute floor) stopped kh_localized: our face fields now
go through a non-inlined potential function (castro/abel_suite), built as `castro-next` and used for the 4 reruns
(52896487, tasks/castro_rerun.txt). The full FOFC decay (52854104, sweep_data.FOFC, own decay rows) makes AthenaPK
PPM/HLLD/RK3 finish and the LEAST diffusive setup (Re 1.22, Rm 1.13 of RAMSES II UCT, chi 0.67 inside K11's range); the
reference stays RAMSES II UCT ("least diffusive run as recommended"). Fixed: Table 2's Finished column double-counted the
fixed kernels, new codes and RAMSES II; test_diagnostics treated Castro/Nyx as CPU codes; build_benchmark.CODES lacked them.
Open: funding/allocation acknowledgments, Eric's affiliation check, co-author approval.

**2026-11-17 (Tom via lyxia: add Castro and Nyx; can MHD-ALE be made competitive, "supposed to have low error at least
for a fixed number of zones"):**
- *AthenaPK fix confirmed* (job 52536645, `check_fofc.py`): with `first_order_flux_correct` the 512³ seed-42 decay holds
  energy to 3e-6 (was +180 %) and PPM/HLLD/RK3 at 256³ finishes (was NaN by t = 0.02). Next: rerun AthenaPK decay with
  the `*_fofc` variants for the paper; tell the AthenaPK developers about the density floor.
- *MHD-ALE:* at fixed N it ranks near the bottom on most tests, but on the entropy wave its whole error is the initial
  state (4.3e-4 at 128² at t = 0 and t = 1 alike): we passed cell values, which its 2x2-Gauss projection turns into 0.87
  of the true slope. `testcase_Abel.cpp` ABEL_IC=l2: limited least-squares fit to the sub-cell values per element (exact
  mass and energy, third order; local check reproduces the published error exactly with the Gauss emulation). Set-ups
  `ale_l2` and `ale_l2_q4` (degree 4/3, N/4 elements) in `mhdale_run.py`; build `build-abel-l2` (published `build-abel`
  untouched). Smoke at 32²: entropy 1.8e-3 -> 7.1e-4 (l2) -> 2.9e-4 (q4). Pilot arrays 52702616/21 (ale_l2), 52702625/32
  (q4): 8 tests at 64-256² (KH to 128²), results `$SCRATCH/mhd-results-mhdale-l2`.
  *Pilot done* (fetched: `mhdale_l2_results/`, records + last state only). Endpoint rank among ~45 runs at fixed N:
  entropy 128²/256² #32/#41 -> #5 (l2 and q4); smooth-density blast_2d_b50 256² #34 -> #31 (l2), #20 (q4); gem ~#9;
  field loop #2 unchanged. Brio-Wu, Orszag-Tang, KH, rotor stay #43-46: their density is uniform or piecewise constant,
  so the projection changes nothing; the shock/vortex error is the scheme's, not the initial state's. q4 is worse on
  rotor and gem at 64².
- *Castro build 1 failed* (52704067): its make scripts run `#!/usr/bin/env python` = Python 2 on the nodes. `build.sh`
  now loads python/3.12.1 and puts a `python` -> python3 shim first on PATH for Castro. Nyx built fine. Rebuild
  52743607 then failed on `#include <format>` (needs GCC 13+): Castro now builds and runs with gcc/14.2.0 + cuda/12.8.0
  (12.4 stops at GCC 13), gcc loaded LAST because cuda/12.8.0 pulls in gcc/12.4.0 (`castro_mods` in build.sh, the castro
  line of production.sbatch). Rebuild 52827629, trial 52827678 (afterok), 2026-11-18.
  Built. Trial: Castro 2-D runs fine (Alfven 64² B error 3.8e-3, AthenaPK 1.2e-3, Cholla 3.1e-4); 3-D blast_3d_b50
  went to negative density in step 1 at every retry -> amrex::Abort (too many subcycles), which srun reported as a kill,
  so the trial stopped before Nyx. Now: castro.small_dens/small_pres 1e-6 (AthenaPK's floors; Castro's default 1e-100
  leaves its interface/HLLD floors idle) and run_amrex records amrex::Abort as the code's stop. Trial rerun 52853782.
- *Castro + Nyx:* `sherlock_newcodes/castro/abel_suite` (problem dir; MHD is 3-D only, planar tests on an 8-cell slab;
  CTU + HLLD + CT; set-ups plm, ppm), `nyx/abel_suite` + `nyx/patch_nyx.py` (hydro only: entropy, blast_2d_b0,
  blast_3d_b0, kh_uniform; exact output times patched), runner + AMReX plotfile reader in `newcodes_run.py`, tasks,
  build, fetch (Castro 26.11 2f06db3, Nyx 26.09 e06eabc). Build 52704067 -> trial 52704074 (`amrex_trial.sbatch`,
  `check_amrex.py`, report in `logs/amrex_trial_report.txt`). Production after the trial: `bash -l production.sh none castro nyx`.
- *Nested 256³ long window done* (55 snapshots, t = 0.3-3): velocity 0.79 (0.68-0.92), the same in both halves; B 0.92
  (0.77-1.08) and density 0.91 (0.77-1.07) consistent with 1. Page not yet updated (waits for the 512³ pair, job 52527109).
  RAMSES II turbulence job 52527031 COMPLETED (not yet fetched).

**2026-11-16, morning (lyxia present, shared login used):** submitted RAMSES II turbulence 52527031 (`sherlock_turb/logs/
turb-ramses2-*.out`; 32³ trial first), nested long windows 52527032 (nest64_long, uni256_long, gpu,owners) and 52527109
(nest128_long, uni512_long, public gpu, 24 h). The fp32 chain of 11-12 had stopped: pilot 52355180 ran all 8 runs, then its
check died on libpython3.12 (no python module in the parent shell), and the check would have failed anyway on round-off
(field-loop density error 1e-7 in fp64, 3-8x in fp32; magnetic identical). Fixed `pilot_f32.sbatch` (module) and `check_f32.py`
(differences under 1e-5 are round-off); check passes; production arrays 52527090 (athenakf32) and 52527100 (athenapkf32)
submitted with no dependency. Note: AthenaK fp32 takes 11 % more steps than the sweep's fp64 AthenaK (289 vs 260 on the
Alfvén wave at 64; AthenaPK identical): check the time-step settings when the results come in.

**AthenaPK energy jump, diagnosed (2026-11-16):** matched 512³ seed 42: dt fell 240x at t = 0.0539-0.0541 (~4,000 steps;
local signal speed ~16,000 vs ~70), thermal energy 114 -> 370 by t = 0.06. Cause: `src/eos/adiabatic_glmmhd.hpp` applies
dfloor (1e-6 in our deck) "without changing momentum or energy", so an emptied cell gets v = m/1e-6; the pressure floor then
resets E = pfloor/(gamma-1) + e_k + e_B with that e_k. gamma = 1.01 makes voids deep. Also: AthenaPK best (PPM/HLLD/RK3) is
"complete" in run.toml but NaN everywhere by t = 0.02 (density floor in every cell). Fix under test: AthenaPK's own
`first_order_flux_correct = true` (variants matched_fofc, best_fofc in newcodes_run.py), job 52536645 (fofc_test.sbatch:
best 256³, matched 512³ s42; results $SCRATCH/mhd-results-newcodes-fofc; compare with check_fofc.py).

**2026-11-14, later (site reorganised, nested results in):** the site has a home page (`scripts/build_home.py` ->
`progress/home.html`, published as index.html; it counts every run from the records: 5,547) and grouped navigation
(`publish_site.GROUPS`, `nav_html`); the Papers page moved from index.html to papers.html. Nested page now leads with the
capped comparison (both grids capped at v_A = 30 c_s; all four runs finished: nest64 214 s vs uni256 3,655 s to t = 1, nest128
1,249 s vs uni512 15,617 s to t = 0.5): density statistics agree from t = 0.3 on (the earlier 18 % vs 32 % small-scale gap
was the t <= 0.35 window), velocity ~20 % short at k = 8–96 in the nests, the field too intermittent to call; the 8-seed
ergodicity test (time mean at a point = volume mean within errors; tau_int 0.009); the big nest; three movies. Figures
`nested-capped.png`, `nested-ergodic.png` (nested_figures.fig_capped, fig_ergodic). RAMSES II: 788 of 804 complete (16 stopped:
all decay_supersonic HLL, at the step cap after the time step collapses), records in `ramses2_results/`; since 2026-11-14
every page shows them (sweep_data.RAMSES2, labels ramses2[f32]_{matched,best,uct}; the fp32 ones in tables and the benchmark,
not in the test figures' panels: test_diagnostics.groups); miniramses_results/ is no longer read. work_precision prints
the RAMSES II pairs: fp32 the same accuracy at 1.87x the speed; UCT-HLLD ~2x faster than HLLD-CT, a little less accurate
on field loops; HLL -> HLLD 40-56x on KH and GEM. 512³ speed (G updates/s): HLL 0.35/1.07, HLLD 0.36/0.86,
UCT-HLLD 0.61/1.21 (fp64/fp32). fp32 GPU codes: Cholla refuses PRECISION=1, dropped (tasks.py, status page); AthenaK failed
again on `binary_gravity.cpp` (1.0e-300 underflows a float; added to `SINGLE`; the build now runs `make -k`); resubmitted
2026-11-14: build 52355179 -> pilot 52355180 -> arrays 52355195 (athenakf32), 52355201 (athenapkf32).

**GPU codes in single precision, 2026-11-12 (lyxia: "compare all the GPU codes apples to apples"):** AthenaK, AthenaPK,
Cholla again in fp32 (codes athenakf32, athenapkf32, chollaf32 in `sherlock_newcodes/newcodes_run.py`; same set-ups,
`_single` wrapper records fp32), every test line of tasks.py (54 each; AthenaK in 3D as in the sweep). Builds
(`build.sh athenak-f32 athenapk-f32 cholla-f32`): AthenaK fp32 needed type fixes in 7 unused files (`SINGLE` in
`codes/athenak/patch_athenak.py`; Mac CPU build checked: alfven 32 = fp64 errors to 3 digits, 171 steps vs 140 from
float landing on output times); our gamma checks got an fp32 tolerance; `external.py` matches fp32 output times at 100x
the tolerance. Jobs: build 52114552 -> pilot 52114554 (`pilot_f32.sbatch`, `check_f32.py`: complete + errors within 25 %
of fp64) -> arrays 52114556/57/63. gPLUTO has no fp32 build; CPU codes and references stay fp64.

**RAMSES II rerun, official code, 2026-11-12 (lyxia):** UCT-HLLD is merged in github.com/ramses-organisation/ramses2
`develop` (04abdd9; also #57 fixes its forcing projection, #64 the LLF switch). `sherlock_miniramses/ramses2.sbatch`
(`submit_ramses2.sh`, `fetch_ramses2.sh`, `make_tasks_ramses2.py` -> `runs_ramses2.json`): 804 runs = the mini-ramses
campaign's 134 runs x {matched HLL, best HLLD, uct UCT-HLLD} x {code ramses2 = fp64, ramses2f32 = fp32}, ~130 GPU-h
estimated from the old records, 32 tasks; pilot job 52103157 (task 0: builds + 9 runs incl. 512^3 UCT fp64 memory),
tasks 52103162_[1-32] afterok. Results `$MHD_RESULTS/<test>-ramses2[f32]-<variant>-run-N<n>-s<seed>/`. Mac CPU check of
04abdd9 (HLL, fp64): alfven 32 = the old campaign's 220 steps and errors to 4 digits; UCT-HLLD is GPU only. lyxia's
choices: replace the old RAMSES II on the site with these; then add RAMSES II driven turbulence (Mach 3-50) too.

**Nested turbulence page, 2026-11-12:** `nested.html` ("Nested turbulence", after Turbulence) from
`scripts/nested_figures.py` (figures, `progress/media/nested/nested.json`) and `scripts/build_nested.py`, on data in
`nested_results/` (compare/, movie/, logs/, gpu_check/). Movies: `sherlock_nested/movie.jl` (job 52098533: nest64, then
nest128 to t = 1, ~2.2 h), fetched with `ssh sherlock 'tar -C $SCRATCH/mhd-results-nested -c movie' | tar -x -C nested_results`,
then `python3 scripts/build_nested.py` and publish. The nest128 movie was still running when the page was first published (2026-11-12, with the nest64 movie).
Job 51806669 (rerun of nest128 + uniform 512³) is held: cancel it unless lyxia wants the 512³ attempt. The website was
839 MB of GitHub Pages' 1 GB limit on 2026-11-12: keep new media small.
Big run (lyxia, 2026-11-12): `sherlock_nested/bigrun.jl` case deep192, job 52101427 (gpu,owners, requeue, resumes from
its checkpoint; resubmit `sbatch bigrun.sbatch deep192` if 2 days are not enough). Spectra on the page are now k E(k)/σ².
Same day, lyxia: the five first pages (Orszag–Tang, Hydro decay, Prepared decay, Acoustic check, Entropy wave) are no
longer published (`PAGES` in `scripts/publish_site.py`; they stay in `progress/` locally); site 826 MB after.

**Notes storage, 2026-10-20:** the private notes page saves its encrypted file to the `notes` branch of the website repository (lyxia chose this over a private repository), with a coloured status line, retries, conflict copies and a warning before closing with unsaved changes. A token saved before 2026-10-18 is accepted. Live.

**Fix branch, 2026-10-15:** Tom asked lyxia and me to fix the seven problems on a branch and test it. Branch
`sweep-fixes` in `GLMMHDTurb/` (4 commits on `15ce37d`: HLLD guard relative to the star pressure; `dt_cfl` so c_h
comes from the CFL step; CT prototype full slope + predictor in all directions; `integrator_plm!`/`_ppm!` options
`anchored` Float16 storage and `fct` cell-centred CT). Not pushed anywhere yet: ask lyxia where (Tom's repository or a
fork). The clone's `Manifest.toml`/`Project.toml` changes are not ours: never commit them. CPU checks pass
(`scripts/solver_checks/fix_branch.jl`, which runs the real kernels through `kernel_cpu.jl`); every new kernel
compiles for the GPU (`sherlock_fixes/test_gpu_compile.jl`). The Sherlock job is `sherlock_fixes/` (README there:
38 run directories, ~5 GPU h, methods `glm_fix*`, `glm_fct16/32`, `ct_fix` added to `run_suite.jl`); the send command
ran as job 48083052 (2026-10-16). Confirmed on the GPU: anchored f16 = Float32 accuracy (entropy 2.37e-4 at 128²),
blasts finish, CT prototype second order (97x), HLLD finishes current sheet 64/128 and GEM 128. Not fixed: Mach 9
with any f16 kernel; current sheet 256 with HLLD (t = 1.125). Anchored f16 costs ~28% at 128³ (4-cell tile).
A follow-up job (after 48083052 ends) runs glm_fct32 on the 4-cell tile and `throughput_f32` (Float32 tile beside
the f16 kernels on one node). `sherlock_checks` finished: the Float32 4-cell tile is as accurate as anchored f16
and faster than any f16 4-cell tile; Float32 6-cell tiles cannot launch; Courant 0.4 stops 3D runs at 256-512.
Results land in `$SCRATCH/mhd-results-fixes/summary.txt`.
Checks of the fixes (2026-10-19): job `mhd-verify` (`fixes.py --plan verify`, configs_verify/, README section "Checking
the fixes"): control of the originals digit by digit, 6-cell tile, oblique Alfvén/field loop, shocks, 3D robustness.
Fetch both result sets with `tools/pack_for_mac.sh` into `fix_results/` (git-ignored), score shocks with
`scripts/fix_accuracy.py`. Results fetched 2026-10-20; the notebook page "Kernel fixes" (`progress/sweep-fixes.html`,
site nav 06, static numbers from those records) is published. Open: CT field loop (upwinded EMF), HLLD current sheet
256, Float16 at Mach 9, PPM 3D blast B=100, exact match with the fixes off.
**Full rerun, 2026-10-21:** lyxia and Tom keep Float16, so the fixed kernels are rerun on every test at every grid
(`sherlock_fixes/README.md`, "The full rerun"): `mhd-emfcheck` (CT prototype with the upwinded edge EMF, branch
`7256715`), `mhd-rerun-glm` (4 kernels, 9 array tasks), then `mhd-rerun-ct`. ~140 GPU h. Results in
`$SCRATCH/mhd-results-rerun`, fetched to `fix_results/mhd-results-rerun` (700 of 700 records, 2026-10-22).
On the site since 2026-10-22: `sweep_data.Sweep` reads the rerun like AREPO (`FIXES`, `FIXED`, `labels(fixed=True)`,
`sw.fixed`); test pages and Our figures draw each fixed kernel in its original's colour and line, the original in a
pale tint; the sweep page has a card per fixed kernel against its original. Rules added there: speed = fastest repeat
(some rerun repeats were slowed 3-12x on the node), a cost point slower than the same test on twice the grid is left
out (compile leaked into three `ct_fix` 32^2 runs), and `blew_up`: energy above 10x AthenaK PLM/HLLE's = failed (only
`glm_fix_ppm` 512^2 on `field_loop_novz` and `kh_localized`; the original stopped on both).
Open: 14 runs the original finished and the fix does not (CT prototype: all Mach 9 and decay 512 seed 1; cell-CT
option: decay 256/512 at t = 0.375; PPM: blast_2d_b0 32, kh_uniform 512). Mach 9 for the CT prototype: lyxia says
not to worry (2026-10-22; on the CPU it loses pressure positivity once second order; GLM with the same slope survives).
The fixed PPM's 512^2 instability (psi grows from t ~ 1) is not fixed, only no longer a crash. The cell-CT option lets
B_z grow to 4e-2 B0 on `field_loop` 128^2. The Kernel fixes page shows the rerun (issues 8-10 open; published 2026-10-22). Branch pushed 2026-10-22 to the fork github.com/Solaceonx/GLMMHDTurb (remote `fork` in the clone); no pull request to Tom yet.

**Sherlock access and its rules, 2026-10-27:** lyxia added `Host sherlock` (shared connection) to `~/.ssh/config`;
an assistant may use it only while lyxia's own login is open. Sherlock's `/etc/agents/AGENTS.md` (rules for automated
tools) must be read at the start of every session and after every context summary (its rule 12; keep this line in any
handoff). Read on 2026-10-27; changes made for it: the h5py/scipy environment of the AREPO and GIZMO jobs moved from
`$SCRATCH/mhd-venv-arepo` to `$HOME/.venvs/mhd-h5py` (rule 8). lyxia kept `ControlPersist 7d`; an assistant uses the
connection only while lyxia is present in the conversation, never for scheduled or unattended checks (rule 5: no
unattended tunnels), and reminds lyxia to close it with `ssh -O exit sherlock`.

**GIZMO on the pages, 2026-10-27:** the first 82 runs were fetched (81 complete; blast B = 100 at 512² stops at the
step limit). Their conversion to the grid was cloud-in-cell, which left up to 7 % of the cells of the 2D blasts empty
(Orszag–Tang, rotor, current sheet 512² too) and striped the density where particles were disordered. New deposit in
`sherlock_gizmo/gizmo_run.py` (`deposit`: GIZMO's own partition of space at the cell centres, exactly conservative);
lyxia chose to rerun all 17 tests: job 49916432 into `$SCRATCH/mhd-results-gizmo2`, keeping GIZMO's snapshots
(fetch command in `sherlock_gizmo/README.md`); its conversions failed on a field name (`KernelMaxRadius`), so job
49919167 (`gizmo-convert`, after it) converts the kept snapshots. The page code is ready and unpublished: `sweep_data` (`GIZMO`, `AFTER`,
`Sweep.after`, `sw.gizmo`), colour `plot_style.FAMILY["gizmo"]`, `test_diagnostics`, the sweep page (column and card),
Our figures (robustness column, context points), and a second movie on the test pages, "The codes side by side"
(`render_sweep_movie.py TESTS --tag codes --rows 2 --labels glm ct athenak_best ramses_best arepo_moving gizmo_mfm`,
128², the 17 planar tests; `progress/test_movies_codes.json`; it replaces GEM's AREPO-only movie). After the fetch
(old `sweep_results/*-gizmo-*` moved away first): `test_diagnostics.py` for the 17 tests, the codes movies, the page
builders, publish.

**Published 2026-10-31 (website commit 33d2ca6):** GIZMO's rerun (81 of 82; blast B = 100 at 512² stops at the step limit) with the
codes movies, and MHD-ALE as "MHD-ALE + our fixes" (61 of 62, adde93b + two fixes; `$SCRATCH/mhd-results-mhdale-fix`). The older
runs are in `sweep_results_superseded/`. Current sheet 512² was cancelled at t = 0.61 (job 50014956_3, recorded by
`MHDALE_STOPPED_BY_HAND`): rho_min fell from 1 to 6e-8 and dt from 7.7e-4 to 1e-7, on a nearly uniform mesh. That near-empty cell
with the corrected fast speed probably also explains the 3x more steps at 128² and 256²; not tested against the old formula.
Also new on the site: Our figures' `order_tradeoff` and `work_precision` (from the existing sweep runs).

**Five new codes, 2026-10-29/30 (`sherlock_newcodes/`, README there):** lyxia: "do all of it and send it on sherlock".
AthenaPK (GLM), Cholla (CT), gPLUTO (CT and GLM), Enzo (Dedner and CT), Phantom (SPH), each from the suite's state
through abel_problems.hpp (Phantom: pasted equal-mass lattices, deposit as GIZMO's), steps landing on outputs.
All five built (2026-11-01; Phantom needs binutils/2.38 for `ar`, gPLUTO GCC 12's libstdc++ and -DACC_INIT=0 in its defs, as setup.py
rewrites definitions.hpp; Enzo's dumps fall on output times since InitializeNew's factor 1.00001 was removed). Keep one code per
build job: a failure cancels the chain of everything behind it. Trials: athenapk+cholla 50466278, pluto 50676215 (H100), enzo
50676241 (CPU, `trial_cpu.sh`). Production afterok on its trial: athenapk 50466460, cholla 50466461, pluto ct 50676218 / glm 50676222,
enzo 2D 50676333, 3D to 256 50676334, 3D 512 50676336. Phantom: its default `use_divb_proj` (new in the pinned commit) took 26 % of the magnetic energy at the first dump, at every grid,
so Orszag-Tang did not converge (L1 0.19, 0.20, 0.21 at 64², 128², 256²). Switched off in `run_phantom`: 0.091, 0.061, 0.039 against
AthenaK best 512², energy within 0.1 %. Without it the field loops stop at t = 0 on Phantom's stability check (`h|divb|/b`, B = 0 outside
the loop); recorded as stopped. Its only way past is I_WILL_NOT_PUBLISH_CRAP=yes: lyxia's decision, not set. Production without a clean
trial, by decision (`production.sh none phantom`): the trial's only failure is that check. Cancelling a trial cancels its production. Results: $SCRATCH/mhd-results-newcodes. If a trial
fails, its production is cancelled by Slurm: read logs/trial_report_*.txt, fix, resubmit (production.sh TRIAL CODE).
Site: nothing yet; add their labels to sweep_data / paper_common / test_diagnostics when fetched.
State 2026-11-02 (jobs replacing the ids above): AthenaPK passed (Orszag-Tang 64² L1 0.056 matched, 0.017 best), production 50714488. Cholla
ran to the end but skipped its last output (outtime is a running sum, 0.5000000000000002 against tout = 0.5); `patch_cholla.py` fixes
main.cpp; rebuilt 50714541, trial 50714547, production 50714599. Its and gPLUTO's builds target cc90 (H100) only, so their trials need an
H100. gPLUTO's trial 50676215 hung for its whole 2 h on the first run with an empty log, and its production was cancelled: an MPI build
(its defs: PARALLEL = TRUE) started without a launcher hangs in MPI_Init, on H100 and CPU nodes alike, so it now runs under `srun -n 1`.
That also showed an illegal instruction on older CPUs (NVHPC tunes for the build node), so the defs say -tp=haswell. Rebuilt 50720759, trial
50720762, production ct 50720783, glm 50720786. Phantom 50678662: field loops
stopped as expected; rotor 32² stops itself on momentum conservation at t = 0.14 of 0.15 (kept); brio_wu_rotated 32² was marked failed for
an extra dump past the end (tmax rounded in abel.in), fixed in `run_phantom`. Enzo: rank 0 holds the whole 3D grid at start and was killed
for memory on nodes where it had few CPUs, so 3D now runs on full nodes (`--ntasks-per-node=32`); the stopped tasks and the 512³ tasks not
yet run are 50938989 and 50938990 (`production.sh none enzo-redo`, normal or owners since 2026-11-03: they waited two days in
normal behind our fair share, 0.07); 50676336_5 and _8 keep running. gPLUTO on two ranks writes its stop to the stopping rank's log
(pluto.1.log), now read; the line it lost is 50938871. Enzo decay_supersonic dedner 512³ s43 finished in 50676336_8, whose driver
was then killed for memory (25 GB on a node with few ranks) before writing the record: again on full nodes, 51009445. Enzo CT's blast_3d_b50 64² and b100 256²
stop themselves on NaN pressure (mhd_dt.F, dual energy off), which the driver took for a kill; `run_enzo` now records them as stops.
AthenaPK's planar 256² and 512² aborted at t = 0 (Kokkos team scratch does not fit blocks of 256: "could not find a valid execution
configuration"); blocks are now 128 in 2D as in 3D, and the 50 runs are array 50745637 (`production.sh none athenapk-redo`). Cholla's trial
passed (L1 0.031 PLMC, 0.024 PPMC). Records moved aside: $SCRATCH/mhd-results-newcodes-superseded. Sherlock refuses job scripts that contain `sleep`.
Later on 2026-11-02: gPLUTO's trial passed (Orszag-Tang 64² L1 0.048/0.013 CT, 0.055/0.015 GLM). Cholla production lost 9 of 11 tasks
to two causes. (1) Cholla's own stops (div B above its fixed 1e-9 in `magnetic_divergence.cu`: blast_2d_b50 PPMC 32², decay PPMC 128² s44,
decay PPMC 256² at 1e37) end in an MPI abort that the driver read as a kill, so the task stopped; `run_cholla` now records them as stops.
(2) 3D 512³ needs about 100 GB (13 GB at 256³) and Cholla does not check its allocations ("illegal memory access"); `run_cholla` now
refuses it on one GPU ("does not fit"), and the 20 runs go to two H100s, a rank each (`production.sh ... cholla-512`, reader stitches
the ranks' files by "offset"; check job 50757078, array 50757080; the first check, 50755673, used a Python without h5py). The other lines, 3D to 256³: array 50755684 (`cholla-redo`). gPLUTO:
dbl.out prints times to 7 digits, coarser than the frame tolerance, so runs with all outputs were marked "missing output times";
`run_pluto` snaps them; `production.sh afterany:50720783:50720786 pluto-redo` (50755782, 50755786) moves those records aside and reruns
them (NEWCODES_RETRY pattern in production.sbatch). Phantom's 14 failures are all its own stops (13 field loops, rotor 32²).
Evening 2026-11-02: two Cholla ranks gave the one-GPU answer exactly (orszag_tang_3d 64³). Cholla: 31 PPMC runs stop on its div B
check (blasts with field, decay, decay_supersonic, orszag_tang_3d 512³); PLMC runs them all. On two ranks srun returns 137, which the
driver counts as a kill whatever the log says, so 5 PPMC 512³ stops left no record: the code is now set to 1 at a stop, array 50793471.
gPLUTO stops at 3D 512³ ("Memory Sturated!": it quits below 8 % free GPU memory; 13–16 GB at 256³), and each task stopped there,
so 123 runs per set-up never ran: 3D to 256 on one GPU (50793464, 50793467), 512 on two (check 50793435, array 50793444); its
QuitPLUTO stops are now recorded. AthenaPK: Parthenon wrote the last output twice (cadence and final), the driver raised on the
duplicate, and 10 lines (46 runs) never ran: `run_athenapk` drops it, array 50793469. Two-GPU jobs ask 192 GB (a 512³ job reached 128).
Slurm then allotted 6 of the 8 CPUs, set SLURM_CPUS_PER_TASK=3 beside SLURM_TRES_PER_TASK=cpu=4, and srun refused to start (3 Cholla
records, moved to `-superseded/srun-cpus`): production.sbatch unsets SLURM_TRES_PER_TASK; resubmitted pluto-512 50799204 and
cholla-512-redo 50799213. gPLUTO two-rank check 50793435: identical to one GPU. Order study finished (9 x 63; GLM PPM 512 stops
4, AthenaK gem 256² PPM/HLLE misses frame 1.40625 again on a rerun: an AthenaK result).
**Published 2026-11-02 (website commit 65cc0bd):** the order study and the five codes as fetched (77 % of 1,420 runs). Data on the Mac:
`order_results/`, `newcodes_results/` (git-ignored; `sherlock_newcodes/pack_for_mac.sh` in a job, then cat the tgz into tar).
Site code: `sweep_data.NEWCODES` (rows from the records; `STOP_TEXT` picks a code's own stop message), `plot_style.FAMILY` (five
validated hues), `paper_common.STYLE`, `test_diagnostics.groups` (a second panel per figure: the five codes, AthenaK PPM/HLLD in
grey), the sweep page's columns and `newcodes_card`. When the rest is in: pack, fetch, `test_diagnostics.py`, `work_precision.py`,
`self_convergence.py`, the page builders, publish. `scripts/self_convergence.py` (lyxia's to-do, 2026-11-04): each set-up against
its own finest grid, the differences between grids, Richardson extrapolation, beside the truth error; planar tests only (the
3D states are not fetched: a job on Sherlock would do 3D); figures `09-self-*` per test, not yet on a page. It found
GIZMO's field 0.05 % strong on the grid (our conversion): reconverted in job 51022717 (`sherlock_gizmo/README.md`), 81
complete + the known blast_2d_b100 512² stop, fetched 2026-11-04 (old records in
`sweep_results_superseded/gizmo-deposit-by-cell-volume`; `gizmo_cpu_totals.tsv` still holds the clocks); its Alfvén floor
fell 12 % (1.16e-3 → 1.02e-3 at 512²), the rest of it is GIZMO's own. Status only (website commit 7293c6f shows every planned run, from `tasks.py runs()`, done, stopped
or still to run): `ssh sherlock 'bash $SCRATCH/mhd-study/sherlock_newcodes/pack_for_mac.sh records' | tar -xzf - -C newcodes_results`,
`date -u "+%Y-%m-%d %H:%M UTC" > newcodes_results/FETCHED`, then `build_sweep_plan.py` and publish.
**Scratch audit 2026-11-09 (lyxia: access to scratch may end).** Every file on `$SCRATCH` listed (job 51641276; `scratch_text_backup/scratch_inventory_2026-11-09.tsv.gz`: size, time, path; 345,054 files, ~7 TB) and matched against the Mac by path and size. Found unfetched: E. Moseley's mini-RAMSES campaign had run in full (268 runs, 260 complete, 8 failed, 2026-10-26 to 11-02; 744 GB): its pack (`sherlock_miniramses/tools/pack_for_mac.sh`) is now in `miniramses_results/` (644 MB, git-ignored). On the site since 2026-11-09: `sweep_data.MINIRAMSES` reads it where it is (`self.miniramses`, as the new codes; a GPU code in the cost model, planar tests on N³ cells), in the new codes' panels as "RAMSES II" (light violet `#a07dfb`), a column pair and card on the sweep page. The 8 stops are all the HLL set-up on the supersonic decay: the sweep's step limit, its time step fallen to 3e-8–5e-6 (`Sweep.miniramses_stop` reads the log; the code prints no message). **RAMSES II speed, 2026-11-09:** public develop `ec616477` (E. Moseley's fused HLLD) gives 402 Mcell/s HLLD fp64 and 1,200 fp32 at 512³ (`fix_results/mhd-results-ramses2-ec61647/`, median step; September `aafd2ab`: 228 and 697). A rerun of the timing through the campaign's own driver is ready (`sherlock_miniramses/timing.sbatch`: public source via `MINIRAMSES_SRC`, NSUBGRID 2, fp32 and fp64, speed test plus accuracy checks; Mac CPU check of the public code reproduces the campaign's Alfvén error) but **on hold (lyxia, 2026-11-09) until Eric's UCT-HLLD PR is in the public version**; job 51746298 was cancelled before it started. Then: fetch the new commit (`sherlock_ramses2/fetch.sh` pins one), add a UCT-HLLD set-up to `miniramses_run.py` VARIANTS, rerun, and rescale RAMSES II's time to accuracy by the speed-test ratio. Every small text file the Mac lacked (77,834 files ≤ 2 MB: records, configs, logs, job logs; 1.3 GB, 199 MB packed) is in `scratch_text_backup/` under its scratch path. Left on Sherlock: full states, references and raw code outputs (~7 TB); the errors are in the records, but the 3D self-convergence check needs them, so it must run on Sherlock while it lasts.
**Final state, fetched 2026-11-08 09:57 UTC:** every one of the 1,420 runs has ended, 1,313 done and 107 stopped. The
last Enzo 512³ runs (array 50938990 tasks 11–16, 51009445) completed 2026-11-05 to 11-07; `logs/failed_runs.py` finds no Enzo
failure; `code_clocks.tsv` rerun (1,382 lines) and copied; full pack (job 51537450, 4.5 GB) fetched; `test_diagnostics.py`,
`work_precision.py`, `self_convergence.py` and the page builders rerun; published (website commit b859430). gPLUTO has ended: its `ct_best` and `glm_best` (PARABOLIC/RK3/HLLD)
stop on decay_supersonic at every grid and seed (`QuitPLUTO(): from ConsToPrim3D()`, t = 0.014–0.017 of 0.2, before the
first output, so time_reached = 0); the matched set-ups finish. 50929983_1 (FAILED in sacct) was a requeued resume of the
line 50938871 recorded. Still open, lyxia's calls: shock flattening for gPLUTO's best set-ups; whether AREPO's static
field loop (error 247 % → 37,333 % with grid) is marked invalid; the section 4 convergence checks in 3D (a Sherlock job).
**Data audit 2026-11-03 (lyxia: "focus on getting all the data right").** (1) GIZMO's records hold the 1 µs clock of the job
that converted its snapshots: its own time is in each run's output/cpu.txt; `sweep_results/gizmo_cpu_totals.tsv` (steps, last
"total", CPUs) is applied by `sweep_data.meta`. (2) The new codes' records held srun's wall time, start-up included (gPLUTO
brio_wu 32²: 456 s against 18 s of computing; AthenaPK 32²: 20 s against 6.5 s), under a label saying code-reported:
`newcodes_run.py` now reads each code's own clock (CODE_TIMERS); older records via `code_clocks.py` →
`newcodes_results/code_clocks.tsv` (rerun it after the last runs, then fetch). (3) Time to accuracy now takes each set-up's
speed from its largest 3D run, per H100 or per core (`work_precision.full_rate`): planar rates had favoured Abel et al.'s
kernels, which compute planar tests on N³ cells. (4) Checked as real, not ours: AthenaPK PPM/HLLD on decay goes NaN at
t 0.125–0.25 on every grid and seed (whole domain; its matched set-up and AthenaK's PPM/HLLD run the same start fine); Enzo
Dedner's field-loop energy grows ×850,000 by t = 2 (start energies agree across codes, so not units). Still to fetch:
final states of runs finished after 2026-11-02 (missing_snapshots.txt).
Order study: gem 256² athenak_ppm_hlle reached t_end with frame 1.40625 of 41 missing, so it is marked failed; look at it when fetching.

**Order x solver study, 2026-10-28 (submitted 2026-10-28):** the work-precision figures (`scripts/work_precision.py`, Our
figures, unpublished) suggest much of AthenaK's and Athena++'s "best" gain on nonlinear tests is HLLD's, not PPM's;
lyxia wants it tested in several codes. `sherlock_order/` gives AthenaK, Athena++ and Abel et al.'s kernels (Float32,
4-cell tile, unedited kernels through the driver) all four PLM/PPM x HLL-family/HLLD pairs at one integrator, 13 tests,
32-512, seed 42: 567 runs, about 66 GPU hours and 620 core-hours; pilots gate the arrays. Built and checked on the Mac
(PTX of the four GLM pairs compiles, configs agree with the driver, the AthenaK/Athena++ inputs are right). Sent and
submitted 2026-10-28 (lyxia: "send it, full"): pilots order-glm 49982560, order-athenak 49982565, order-athenapp
49982569; arrays 49982561 (glm, 5 tasks), 49982566 (athenak, 7), 49982571/74/75, 49982601/03/05/07/09 (athenapp, 1 to
128 ranks), each waiting on its pilot. Follow with `status.sh` (README); if a pilot fails, cancel its array and find the
cause before anything is resubmitted. Then fetch into `order_results/`; `work_precision.py` prints each code's split
(`factorial`). The figure of the split is not written yet.

**New codes, 2026-10-22:** lyxia asked for Eric Moseley's mini-ramses-ism (his RAMSES II, bitbucket ermoseley,
`develop`) and GIZMO; FLASH dropped (its licence bars cloud AI tools from the code). Both bundles are ready, not yet
sent (lyxia: "not gonna run those yet"): `sherlock_miniramses/` (GPU, 268 runs, CPU-tested on the Mac against classic
RAMSES) and `sherlock_gizmo/` (MFM only, 17 planar tests, 82 CPU runs; built and run for real on the Mac 2026-10-23 with
Homebrew open-mpi/gsl/hdf5: Orszag-Tang 64^2 matches AthenaK/RAMSES; MFV and the regular grid fail from the start at
this commit and pressure-SPH gains 60 % energy, so they are out; findings in its build.sh, worth reporting to Hopkins). Each README has the one send command (`submit.sh`), status and fetch. After the fetch: add their labels to
`sweep_data` (as AREPO) and the pages. The sweep page has their columns (italic until run) and the GLM kernels in one
column that opens (`build_sweep_plan.py`: ADDED, PLANNED, GLM_GROUP, added_rows). Eric's `switch_llf` in
hydro/godunov_utils.f90 (~line 2118): with both thresholds set the pressure test overwrites the density test; tell him.

**Sweep-page popups, 2026-10-15:** hovering or tapping a run that did not finish shows its reach, steps, outputs, a
plain reading of its error line, and the traced cause where there is one (`build_sweep_plan.py`: `WHY`, `CAUSES`,
`why_of`; data from `sweep_status.py` `row["detail"]`). Published. The publisher now skips `progress/media/showcase/`
(another session's untracked work): take it off `NOT_PUBLISHED` in `publish_site.py` when it should go up.

**"Our figures" tab, 2026-10-15:** `scripts/build_our_figures.py` redraws every figure of `scripts/manuscript_figures.py`
(PDFs into `paper_figures/`, PNG + PDF copies into `progress/media/ours/`) and writes `progress/our-figures.html`
(nav 11 locally, "Our figures" after "Tests" on the site): one card per figure saying which tests it rests on, and a
table of claims → figure → tests with numbers computed from the records. New figure `accuracy`: relative L1 error at
the end of 14 planar tests over the median of the same-order CT set-ups (AthenaK PLM/HLLE, RAMSES HLL, Athena++
PLM/HLLE), at 256² and 512², read from `progress/media/analysis/<test>/data.json` (`test_diagnostics.py`). At 512² the
LLF kernel is 0.95–1.3 of the CT codes on the shock/nonlinear tests; the half-precision kernel is up to 110 times on
the smooth waves. Leakage panel (c) now ends where its dense outputs end. Published (site 8286caf).
**Stale until lyxia fetches:** the eight RAMSES 512³ reruns finished on Sherlock (export 2026-10-15) but the Mac holds
their old "failed" records, so speed panel (b) shows "no result" for RAMSES and the robustness figure may hatch them.
Fetch command (Mac): `find` the eight run directories (decay ramses best s42–44, matched s42–43, orszag_tang_3d best and
matched, field_loop_3d matched, all N512) for `*.toml *.csv *.json` under `/scratch/users/lyxia/mhd-results-sweep`,
`tar` over ssh into `sweep_results/`; then `python3 scripts/build_our_figures.py` and publish.
`progress/media/showcase/` (another session's untracked work) was deliberately left off the website.


**Sweep page campaign coverage added 2026-10-14:** `build_sweep_plan.py` now derives a separate driven-hydro
summary from `turb_results/*/run.toml`: 48 primary records (12 each at Mach 3, 10, 30, 50), plus 12 forcing checks.
It links high-Mach results, spectra and existing dense Euler movies. The "Which runs exist" matrix now includes
all four Mach targets in the Turbulence group, immediately after decay and decay_supersonic: an Euler/HLL column,
GLM/LLF with B=0, and corrected RAMSES HLL/HLLC
in the RAMSES matched/best columns (hover labels distinguish HLLC from the MHD HLLD setup). Each row is 12/12.
Summary tiles and method totals remain explicitly scoped to the standard MHD sweep; the 48 driven runs are
additional fetched records. The planned magnetized-driving stage is separate. Counts describe completion, not physical validity.
The first accounting fetch ended after printing a fresh remote export, without transferring it to the Mac.
The fetch script now reports query stages and returns a successful sweep export even if a later query fails;
incomplete accounting never replaces an older report. Local fixture checks cover complete and partial transfers.
The retry failed at `sacct` and the EXIT fallback wrote into the redirected accounting file instead of SSH.
The archive now uses a dedicated stdout descriptor; query wrappers run in an isolated subshell, with both stdout
and stderr diagnostics printed on failure. The next download saved the fresh sweep export (2026-10-15 04:37 UTC),
but its accounting file contains a header and `sacct: error: Too wide of a date range in query`. The site wrapper
returned success. Never publish this as zero usage. The fetch now queries seven-day windows, bisecting refused
windows; both it and the parser reject malformed records even with exit zero. Eleven local checks pass, including
actual execution of the remote shell body against wrapper exits, range refusals and false-success diagnostics.
The final retry succeeded on October 14 Pacific (query timestamp 2026-10-15 05:00 UTC): 1,407 positive-duration
allocation attempts, 99,597.86 allocated CPU core-hours and 272.12 GPU-hours. CPU-only jobs: 98,505.43 core-hours;
GPU host CPUs: 1,092.43. Standard sweep CPU lane: 93,857.50; GPU lane: 210.94 GPU-hours plus 843.75 host core-hours.
The query covers jobs overlapping September 1 onward, with whole allocation durations, not lifetime or busy-CPU time.
Three pilot ledger job IDs are absent from the query. Date-window duplicates are removed before totaling.
`sweep_accounting.write` publishes aggregate scopes and CPU/GPU allocation-size bins only (summary.json and
allocation_sizes.csv). Raw exports, job names/IDs and user metadata remain local: automatic review rejected a
raw-export commit. Do not stage `progress/sweep_status/export_latest.json` or the raw accounting directory.

**2026-10-14 accounting / movie-comparison follow-up:** `scripts/fetch_sweep_accounting.sh` is ready for lyxia to
run on the Mac (read-only Slurm queries, no submission). It fetches fresh sweep status, allocation accounting since
September 1, the sweep ledger, and fairshare configuration into `progress/sweep_status/`.
The accounting download is now valid; aggregate numbers and scope are above. Never convert `sshare RawUsage`
directly into lifetime core-hours. After future fetches, run `.venv-movie/bin/python scripts/sweep_accounting.py`, then
`.venv-movie/bin/python scripts/build_sweep_plan.py` and publish from the Mac. The new page distinguishes actual
allocation accounting, GPU host CPUs, and plan estimates; aggregate CSV/JSON downloads appear when accounting exists.

`scripts/submit_turb_compare_movies.sh` is ready for the user to run on the Mac: it uploads an isolated bundle and
submits two GLM/LLF GPU runs plus four corrected RAMSES hydro runs (HLL/HLLC, Mach 30/50, 256³, seed 1, 201 frames).
The CPU array uses 64 cores, concurrency one; no such jobs have been submitted by the assistant.
Results: `$SCRATCH/mhd-results-turb-compare-movie`. RAMSES needs ~250 GB temporary scratch for the active run;
the old four RAMSES evolutions used ~320 core-hours total, before denser output/conversion overhead.
Fetch with `scripts/fetch_turb_compare_movies.sh`; render with
`.venv-movie/bin/python scripts/make_turb_movie.py --compare --mach 30 50`; rebuild the high-Mach pages.
The renderer reuses existing Euler movie inputs and creates a synchronized 2 × 2 comparison with one common colour
scale. Nonpositive RAMSES densities are kept raw, floored only for display and counted in provenance.
See `sherlock_turb/README.md`, "More movies: matched comparisons". Local accounting and native-format reader checks
pass; the new RAMSES density-only movie runner has not yet run on Sherlock.

1. **Courant-number and single-precision checks** (`sherlock_checks/`): job `mhd-checks` 47440155 was still waiting
   for an H100. On Sherlock: `bash -l /scratch/users/lyxia/mhd-study/sherlock_checks/status.sh` prints the trial's
   verdict ("control passes" must appear for both grids) and a table beside the sweep's Courant 0.25 runs.
   Then: read the table, write the result into `docs/results-sweep.md` and `docs/issues-found.md` (does
   `glm_hll32` converge and survive the blasts and Mach 9? how do errors and stops change at 0.4 and 0.7?).
   The kernels have never run on a GPU in these variants; only compiled.
2. **"advisor" → "Abel et al.": done on the site.** The test movies were re-rendered with the new label and
   published on 2026-10-11. Still saying "advisor": the local-only GPU-suite page's own movies
   (`progress/media/movies/`; redo them with `MOVIE_RENDER_ARGS="--fields density,magnetic,vorticity"` and
   `scripts/render_movies_from_archives.sh`, then `scripts/render_preview_movies.sh`, about 35 minutes), and the old
   bundles' own documents and code comments (`sherlock_mhd/` and its siblings), left as they ran.
3. **Turbulence movies completed 2026-10-14.** The four dense H100 runs (Mach 3, 10, 30, 50; Euler/HLL;
   256³, seed 1) completed on 2026-10-12; lyxia fetched their 804 density slices. `scripts/make_turb_movie.py`
   checks the inputs and renders individual 1440 × 1600 clips plus a 3072 × 896 synchronized compilation,
   all at 20 fps with 201 saved snapshots over 10T and endpoint holds. PNG posters and JSON provenance accompany
   the MP4s in `progress/media/tests/`; these assets are local-only here and tracked in the website repository.
   `build_highmach_results.py --page-only` embeds individual clips; `build_turbulence.py --page-only` embeds the
   compilation. Commands to fetch and regenerate are in `sherlock_turb/README.md`, section "Movie".
4. **GEM movie with four codes.** Fetch (Mac):
   ```bash
   ssh -o ServerAliveInterval=30 lyxia@login.sherlock.stanford.edu 'cd /scratch/users/lyxia/mhd-results-sweep && find gem-gpu-N128-s42-all/data/glm_r1 gem-athenak-best-run-N128-s42/data gem-ramses-best-run-N128-s42/data -name "state_*.bin" | tar -cf - -T -' | tar -xf - -C ~/Projects/research/abel_mhd/sweep_results
   ```
   then `.venv-movie/bin/python scripts/render_sweep_movie.py gem --n 128 --labels glm athenak_best ramses_best arepo_moving`,
   `python3 scripts/build_test_pages.py`, publish. Until then the GEM page shows AREPO only.
5. **Two 3D blasts have no movie** (`blast_3d_b0`, `blast_3d_b100`): only six slices per run exist. A movie needs
   new runs with dense output; offered to lyxia, not built. The sweep driver can do it through a config with more
   `frames` and `slice_frames = "all"`, run like the checks.
6. **MHD-ALE (2026-10-28):** the 16 stopped runs (every test with a mean field at 256² and 512²) all went through
   `DivFreeProject`'s mixed solve, which does not converge on a fully periodic mesh; no finished run did. Cause: the
   projected uniform background's divergence is round-off growing with resolution, tested against a fixed 1e-11 ×
   norm. lyxia: "let's actually just fork and fix it ourselves". Our branch `sweep-fixes` of the fork
   (`external/mhd-ale-abel`, Mac only, on T. Abel's newer `adde93b`, which also fixes the remap between ranks):
   tolerance 1e-11 × norm / h, and the fast speed sqrt(cs² + vA²) (the code had + vA). `sherlock_mhdale/` applies
   both (`prepare_patch.py`); sent 2026-10-28, trial job 50008594 (`status.sh`). lyxia: rerun all tests at every grid with the
   fixed code, as for the CT fixes. Production queued behind the trial (afterok): arrays 50009253 (32-128², 8
   ranks), 50009255 (256², 16), 50009256 (512² KH ×2 + current sheet, 128 ranks, 48 h), 50009259 (512² others, 64
   ranks, 24 h); normal only for 256/512 (no restart). If the trial fails Slurm cancels them (it did after the first trial). First trial 50008594: fix works (Brio-Wu 256²/512² clean), but the Taylor-Green reference moved with the fast-speed fix; trial now also builds the tolerance fix alone. Resubmitted: trial 50014914, arrays 50014917 (32-128²), 50014919 (256²), 50014956 (512² long), 50014957 (512²). Old runs
   took 1,350 core-hours; this rerun is likely 5,000-10,000. Runs go to `mhd-results-mhdale-fix`; label them as with
   our fixes. Check job 49996615 (`divfree_check.cpp`) confirmed it: div/norm of the projected uniform field 1.8e-13, 6.1e-13,
   2.5e-12, 9.8e-12 (1.0e-11 on the translated mesh), 3.7e-11 at N = 32 to 512, on every mesh shape (4x per doubling). Pushed 2026-11-09 to lyxia's fork github.com/Solaceonx/MHD-ALE, branch `sweep-fixes` (0ae7cf0 tolerance, 8dac17a fast speed, on adde93b; remote `fork` in the clone); no PR. Note to T. Abel drafted for lyxia; not known if sent.

## 5. Next, in the order I would take it

1. Read the checks' table (item 1): it can change the headline numbers of the paper.
2. Finish items 2 to 4 (labels, turbulence movie, GEM).
3. Tell the RAMSES and RAMSES II maintainers about the driving fault and the negative densities; give Tom the seven
   proposals for his kernels (`docs/issues-found.md`). A draft message was given to lyxia; whether it was sent is
   not known.
4. Paper figures: nine drafts in `paper_figures/` were paused before polishing (`scripts/manuscript_figures.py`);
   there is no manuscript text.
5. Decide what to copy off Sherlock's scratch before 2026-12-29 (`docs/data.md`).
6. lyxia is going through the codes and tests one at a time for their notes: they ask "tell me about X" and get a
   short structured rundown (what it is, set-up, what it tests, how we ran it, what we found). Done so far:
   RAMSES, Orszag–Tang (with `docs/figures/orszag_tang_setup.png`), the planar blast with Bx = 50/√4π.

## 6. How the pieces are rebuilt

**Test-definition source page:** `scripts/build_problem_definitions.py` builds `progress/problems.html` from the
complete tracked `sherlock_sweep/src/problems.jl`, with line numbers, 25 reading notes, existing setup equations,
a searchable glossary, and all 26 expandable sweep TOMLs. It also shows the timestep-jump driver excerpt and the
separate driven-hydro initialization/forcing excerpts. Source markers and a SHA-256 identify the displayed file;
raw downloads include the Julia definitions, C++ initializer, configs and our drivers, never vendored solver code.
The publisher includes it as "Test definitions" and copies `problem-definitions.css`; test pages link each setup
to its config anchor, and the high-Mach pages link to the driven setup. Build after setup equations are available,
then rebuild test pages and high-Mach pages (`--page-only`) when source links change. The shared reading UI uses
`solver-walkthrough.js` / `.css`. `build_test_pages.py` now skips the private notes page in its navigation pass.

**GPU launch-tuning pilot added 2026-10-14:** `sherlock_kernel_tuning/` compares thread counts and supported tile
sizes in the unmodified `integrator_tiled!` and `integrator_plm!`. Each solver/precision setup has its own control;
changed outputs are rejected before timing. Local configuration/source checks pass; no GPU run has been submitted
and no speedup is established. The submitter requests an H100 and the job gates larger grids on a 48³ smoke trial.
See its README. This pilot times integrators only; it is not a replacement for the accuracy/robustness suite.
The user deferred this optimization work; do not pursue or submit it unless they return to it.

**Focused Mach 30/50 pages and Mach 9 audit added 2026-10-14:**
`.venv-movie/bin/python scripts/build_highmach_results.py` builds `test-driven-mach-30.html` and
`test-driven-mach-50.html`, with four focused plot pairs, numeric summaries, and their own shared diagnostics and
downloads. Run it after `scripts/driven_test_diagnostics.py`; `--page-only` reuses focused plots. Both are linked
from Tests and Turbulence and published as test pages. `scripts/build_test_pages.py` preserves these extra pages.
The Mach 9 page now includes `scripts/mach9_audit.py`'s saved-output audit: 43 finite complete, 37 stopped,
8 complete-but-nonfinite, 4 skipped (first repeat per method/grid/seed). The result tables flag nonfinite saved
histories even if the code reports completion. See `docs/results-sweep.md`; 3D root causes are not all isolated.

**Shared test analysis added 2026-10-13:** all 25 test pages plus the driven-turbulence page have eight quantitative
diagnostic sections, using real fetched records (257 PNG/SVG figure pairs after the comparison-layout update). Builders:
`scripts/test_diagnostics.py` and `scripts/driven_test_diagnostics.py`, followed by the page builders below.
See `docs/test-analysis.md`. Missing reference snapshots are marked explicitly, not filled with synthetic values;
The missing inputs were fetched on the Mac on 2026-10-13: planar 128² histories, other-grid endpoints,
64³ full-volume histories, restricted AthenaK references, environment records, and 61 MHD-ALE run records
(45 complete and finite, 16 stopped). The current-sheet N512 MHD-ALE record remains absent; missing final
states of stopped runs are not download failures. Larger 3D error histories still require additional files.
`bash scripts/fetch_test_analysis.sh` downloads existing missing inputs without submitting jobs.
The common accuracy figure is L1/L2/Linf **versus physical time**, not snapshot bars. Error convergence and cost
use the same endpoint errors. Do not treat an independently forced turbulence realization as a pointwise truth.
All science curves now share axes across Abel et al. and external codes, with two legend blocks and page
selectors that emphasize an Abel kernel and/or external family. Runtime bars combine and sort all codes;
accuracy/cost keeps GPU/CPU resource units separate with common accuracy scales. Downloads show every curve.
The selector script is `scripts/test_analysis_view.js`, embedded by the page builder; it loads vector plots
only when emphasis is requested, retaining PNG fallback. No gridlines. Rebuild both diagnostic builders after
changing the shared figure layout.

| Thing | Command |
|---|---|
| Turbulence page and figures | `python3 scripts/build_turbulence.py` (`--page-only` skips the figures) |
| Test pages | `python3 scripts/build_test_pages.py` |
| Complete problem definitions, configurations and setup annotations | `.venv-movie/bin/python scripts/build_problem_definitions.py` |
| Annotated solver page, equations and side glossary | `.venv-movie/bin/python scripts/build_solver_walkthrough.py` (pinned source required; checksum checked) |
| Set-up equations (notes page and test pages) | `python3 scripts/build_notes_setups.py` (edit `SETUPS` in it; mathtext only: words stay outside the dollar signs) |
| Sweep and Papers pages | `python3 scripts/build_sweep_plan.py`, `python3 scripts/build_paper_figures.py` |
| Weekly progress pages (lyxia, 2026-11-04: one page per week, to present) | `.venv-movie/bin/python scripts/build_weekly.py [WEEK]`: a function per week in `WEEKS`, numbers from the records when built (a snapshot; build a past week again only to correct it); index `weekly.html` from `weekly.json` |
| Check GPU code without a GPU | `julia --project=sherlock_sweep/env sherlock_checks/test_gpu_compile.jl` (and the one in `sherlock_turb/`) |
| Local preview | `python3 scripts/serve_progress.py` (port 8765) |

Notes page internals: one note per id (`code/…`, `test/…`, `turb/…`, `other/…`, `term/<slug>` for glossary terms);
renaming a glossary term changes its id and orphans its text. The page holds only a salt and a check value for
the password; changing the password means new values in the page and re-encrypting.

## 7. Mistakes worth not repeating

- Piping the publisher through `cut` hid a failed link check and the commit went ahead. Check its exit code.
- A string replacement that ended in a `#` comment swallowed the rest of a one-line statement.
- A first colour map for |B| (`cmr.voltage`) washed out on a log scale: look at a contact sheet of last frames
  before publishing new maps.
- Unlocking the notes page locally with the real password pulls lyxia's real notes: stub the network first.
- On Sherlock, `set -e` plus `diff` (exit 1 on a difference) ended a script silently. Rehearse job scripts against
  stand-ins for Slurm before sending them.
- Numbers quoted from memory were wrong more than once. Compute them from the records, or read the config.
