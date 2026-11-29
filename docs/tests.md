# Tests

One file per test in `sherlock_sweep/configs/`; the initial conditions are in `sherlock_sweep/src/problems.jl`.

## Planar tests (17)

| Test | What it checks |
|---|---|
| `uniform` | A uniform state stays uniform |
| `entropy` | Advection of a density wave: order of accuracy against the exact answer |
| `alfven`, `alfven_oblique` | Circularly polarised Alfvén waves, along the grid and oblique to it |
| `brio_wu`, `brio_wu_rotated` | The Brio–Wu shock tube, along the grid and at 45° |
| `orszag_tang` | The Orszag–Tang vortex |
| `rotor` | The MHD rotor |
| `field_loop`, `field_loop_novz` | Advection of a weak field loop, with and without motion out of the plane |
| `blast_2d_b0`, `blast_2d_b50`, `blast_2d_b100` | A blast wave in fields of increasing strength |
| `kh_uniform`, `kh_localized` | Kelvin–Helmholtz with the field everywhere, and with a field-free layer (Tomida et al. 2026) |
| `current_sheet` | A current sheet with field reversals |
| `gem` | The GEM reconnection challenge (Birn et al. 2001) |

`kh_localized_dtjump` (Tom's kernels only) repeats the localized test and at t = 3 cuts the timestep to 1/40 for 100
steps, as Tomida et al. do, to show what a cleaning speed tied to the timestep does.

## 3D tests

| Test | What it checks |
|---|---|
| `orszag_tang_3d` | Orszag–Tang in three dimensions |
| `field_loop_3d` | The field loop in three dimensions |
| `blast_3d_b0`, `blast_3d_b50`, `blast_3d_b100` | 3D blasts |
| `decay` | Decaying turbulence from Mach 2, three seeds |
| `decay_supersonic` | Decaying turbulence at Mach 9 with a mean field (after Kritsuk et al. 2011, from a smooth random start), two seeds |
| `throughput_ot3d` | Timing only, GPU codes: 3D Orszag–Tang for a short time, 64³ to 512³ including grids divisible by 6 |

`gate_resume` and `gate_resume_3d` are not science: Orszag–Tang at 64 cells a side is stopped after a checkpoint,
resumed, and compared output by output with a run left alone. They must pass before the other runs are released.

## Grids and references

| Tests | Grids | Reference |
|---|---|---|
| Planar | 32² to 512² (Kelvin–Helmholtz from 64²) | exact where there is one, otherwise AthenaK at 4096² |
| 3D | 32³ to 512³ | AthenaK at 512³ for grids up to 256³ |
| Mach 9 decay | 64³ to 512³ | none finer was run |
| Timing | 64³, 96³, 128³, 192³, 256³, 384³, 512³ | |

Timing is repeated 5 times up to 128, 3 times at 256 and once from 512.

## Driven turbulence

A separate pilot ([results](results-turbulence.md)): isothermal hydrodynamic turbulence driven to a steady state at
Mach 3 and 10 on 128³ and 256³, then Mach 30 and 50.

## Deeper follow-up experiments

Sherlock runs put compact diagnostics and input provenance in `$SCRATCH/mhd-results-*`. Local archives under
`newcodes_results/` use the same result names and job IDs. Use each experiment's summary and input files when
reproducing a comparison.

| Experiment | Comparison and required evidence | Runs and data |
|---|---|---|
| Mach 9 startup | At 128³, each of seeds 42 and 43 uses smooth and driven starts, both with FOFC off and on. Use the same PPM4/HLLD/RK3 executable, equation of state, CFL and floors. Record the timestep, actual stopping time, peak energy drift, native floor and FOFC counts, and the first active-cell coordinates. | `decay_followup.sbatch`, array 53999221. Each `seed-*` folder has four case directories, drive diagnostics and `summary.json` when complete. |
| Shared-state reference | On two GPUs, drive one 256³ state, verify its binary snapshot against the native CT checkpoint, then volume-average conserved cells and area-average magnetic faces onto 128³. Decay both grids from this family and verify energy histories and spectra. | `decay_reference_pilot.sbatch`, job 53999222. States are in `states/N*/common.*` and the measured runs in `decay-N*`. |
| Explicit dissipation | First use an aligned Alfvén wave to verify magnetic amplitude damping for equal kinematic viscosity and magnetic diffusivity of 0.005. For the Mach 9 test, pair PLM/HLLE and PLM/HLLD with each other at zero and nonzero diffusion. Compare their energy and spectral spread, and check the high-wavenumber contribution to dissipation as the resolution changes. | `dissipation_followup.sbatch`, jobs 53999225 (wave and 128³) and 53999227 (128³ and 256³ from the reference pilot's state family). See `wave-calibration.json` and `decay-comparison.json`. |
| Refinement crossing | Translate the periodic loop through the stripe from x = 0.75 to 0.875. Refine the stripe one level from t = 0.10 to 0.40 and compare with uniform grids at the base and peak resolutions. Measure leaf-volume-weighted magnetic error and energy, unsigned in-plane field, and face-centered divergence. | `refinement_loop.py`. The 64² and 128² base-grid pilots are archived under `newcodes_results/mhd-results-refinement-loop/local-2026-11-28/`. |
| Independent planar references | Restrict MPI-AMRVAC's 2048² endpoint to the benchmark grids and compare against the existing Athena++ and AthenaK references. The HLLD/Cada3 Orszag–Tang endpoint had invalid fields. Its HLL/minmod retry first verifies 256². | Brio–Wu completed as 53915937. Kelvin–Helmholtz is in array 53914061. The Orszag–Tang retry is 53998983. |

The corrected AthenaK build is job 53999220, staged in `$SCRATCH/mhd-followup-rebuild.NKp2UC`. Its first build
attempt failed because the forcing seed was read outside the constructor. The new build reads it in the constructor.
It completed at 10:36 Pacific on November 28. Seed 42 finished its comparison, with three runs reaching t = 0.20 and
the uncorrected smooth-start run hitting the cycle limit at t = 0.02533. At 10:48, seed 43 awaited an array slot,
the reference pilot was driving at t = 0.36, and diffusion convergence awaited the reference pilot. Seed 42 reused
the accepted 128³ drive from job 53913807. Seed 43 uses its own smooth initial condition and forcing realization.

For the 1024³ reference, the next dependency is the distributed 256³ pilot. A production run needs measured runtime,
memory headroom, shared checkpoint and snapshot I/O across nodes, and full-volume spectral analysis. Each native cell
snapshot alone is about 34 GB at 1024³. Plan the allocation after those measurements. Compare the 1024³ decay with
256³ and 512³ from the same high-resolution checkpoint, using `decay_reference_metrics.py` for
the time-averaged solenoidal, compressive and magnetic spectra and the first wavenumber where each spectrum departs
from the reference. Report the wavenumber and its fraction of the comparison grid's Nyquist limit.
The `--verify-pilot` mode checks the plateau, energy conservation and spectra of the 128³/256³ pilot pair.

The local field-loop pilots preserved face-centered divergence to at most 2.54e-15 in the adaptive runs. At 128² base
resolution, the final relative magnetic L1 error was 0.136 with the stripe and 0.138 on the uniform grid. At 20% error,
log–log interpolation of the two base-grid measurements gives 7.92 s for the adaptive stripe and 6.23 s for the uniform
grid on the same CPU. The timings are single-run pilot measurements of this temporary stripe.

In the local Alfvén calibration at 128², both flux solvers recovered the predicted damping ratio to within 0.015%.
The calibration is archived under `newcodes_results/mhd-results-dissipation-followup/local-2026-11-28/`.
Job 53999225 reproduced the calibration on Sherlock and completed the four 128³ decays. The endpoint magnetic-energy
gap relative to HLLE fell from 19.5% in ideal MHD to 2.62% with viscosity and magnetic diffusivity 0.005.

At 256², rotated Brio–Wu's density L1 difference between MPI-AMRVAC and AthenaK was 0.215%, and its difference from
Athena++ was 0.144%. The suite median error relative to AthenaK was 1.91%. At 512², the MPI-AMRVAC–AthenaK difference
was 0.246% and the suite median was 1.12%. The comparison records are in job 53915937's `reference-differences.json`.

## Other planned tests

Explicit resistivity for GEM, a driven small-scale dynamo (after Pakmor et al. 2026), and 1024³ references on several
GPUs. See [open items](status.md).
