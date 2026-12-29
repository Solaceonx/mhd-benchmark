# Configuration pilots

Use the Sherlock project layout in the batch scripts. Check the site instructions in /etc/agents/AGENTS.md, partition limits and modules first. These are CPU jobs. Each writes a fresh directory under SCRATCH. The solver drivers, binaries and inputs are from the existing sweep installation. No installed solver is edited.

For a fresh experiment stage this directory, then submit phantom.sbatch and pilot.sbatch separately. The latter builds the experimental GIZMO binary from revision 519be7d and writes keepvz.diff. The stock binary comes from the existing installation. The checker records a negative reconstructed pressure as a failed physical check while preserving the other tests. Do not count such a row as a successful physical result.

Use PROMOTE_FROM set to the completed preset job ID with pilot.sbatch for the wave confirmation. The promotion rule requires mean momentum and magnetic errors below half of stock on both grids, correct native vertical velocity, positive sampled pressure in the candidate, and absolute endpoint energy drift below 1%. Use RESUME_FROM set to that job ID with PART=vortex for the separate 256² Orszag–Tang pairs if the pilots justify them. Do not use the other PART branches for a fresh sweep.

## Recorded execution

- 57382075 completed all 16 Phantom controls on eight threads.
- 57382018 stopped before the first case because the installed Git lacked the -C option. The corrected 57382112 finished 12 runs up to the 64² static AREPO loop at Courant 0.45. Its original strict pressure assertion stopped the batch after the solver wrote all frames. The dependent job 57382762 was cancelled. Recover the flagged row by running check.py on that case directory with tag c0.45 after retrieving diagnostics and run.toml.
- RESUME_FROM=57382112 with PART=waves and PART=controls split the remaining cases between 57384483 and 57384484. These branches assume that exact stopping point. They reused the GIZMO binary and omitted both 128² static loop runs. The wave job included the gated 256² pairs. Job 57388823 used PART=vortex for two more 256² pairs. All AREPO and GIZMO comparisons used four MPI ranks.
- For local validation retain each case's check.json, binary.sha256, data subdirectory with run.toml, diagnostics.csv, runtime input, first deposited state and final Orszag–Tang state. The native GIZMO velocity checks require IC.hdf5 and the first native snapshot on Sherlock. Run scripts/configuration_pilots.py with the result directories as arguments, then scripts/plot_planar_wave.py with the same arguments. Without arguments the plot reads the published time series. See [configuration review](../docs/configuration-review.md) for interpretation.
