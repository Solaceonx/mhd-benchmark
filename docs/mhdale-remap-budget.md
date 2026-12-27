# MHD-ALE mesh transfer audit

[Diagnostic plot](mhdale-remap-budget.png) · [Run budgets and input paths](mhdale-remap-budget.csv)

The projected-initial-state runs already demonstrate a remap problem on two challenging tests. Changing the remapper merits a controlled experiment. The current evidence gives no ranking for a hypothetical conservative implementation.

## What is transferred

The [production options](../sherlock_mhdale/options.sh) request a comoving rezone every ten steps, a periodic mean-field correction and a positivity limiter for density. The mesh can move with a bulk boost. The local fork's LagrangianHydroOperator::RemeshAndRemap in MHD_solver.cpp uses an L2 projection of density and separate DG transfers of velocity, specific internal energy and magnetic vector potential. The code reconstructs the field from the curl and periodic background. Interpolator.cpp samples the source at target quadrature points. This differs from integrating all conserved quantities over source and destination cell intersections. Transferring velocity separately from density need not preserve their product. Nor does preserving the mean field preserve its squared norm.

## Findings

For 65 complete seed-42 runs with paired local audits, the diagnostic sums 38,172 same-time post-minus-pre differences. Both native total energy and magnetic energy are evaluated on the finite-element mesh. Between-remap changes are accumulated separately and checked against the endpoint difference. The script checks times, counts and finiteness. It skips a partial Fadeev 512² audit and avoids duplicate uniform KH data. The boosted pilot has paired local audits at 64² only.

| Problem at 256² | Total change / initial total | Remap sum / initial total | Remap sum in magnetic energy / final magnetic |
|---|---:|---:|---:|
| Current sheet | +11.981% | +12.01% | +4.40% |
| Blast, B = 50 | +2.331% | +2.330% | −0.026% |
| Orszag–Tang | −0.0755% | −0.0759% | +0.0042% |
| Uniform KH | −0.0120% | −0.0120% | −5.69% |
| Confined KH | −0.00625% | −0.00625% | −31.23% |

The current sheet is an outlier. Total drift at 32², 64² and 128² is −2.55%, −0.75% and −0.37%. At 256² the growth accelerates after about t = 1.5 over many transfers. The common-grid total drift independently reconstructed from the saved fields is +11.978%. On the blast the analogous value is +2.335%. Both cases have negative minimum pressures in sampled outputs. Check native quadrature minima before assigning their cause or treating density rankings as reliable. Native total-energy records alone cannot distinguish a density error from momentum, thermal or magnetic transfer errors.

For the uniform-field KH pair at 64² the boosted run ends at 99.45% of the unboosted native magnetic energy. The corresponding ratio from common-grid output is 101.22%. Both runs have negative remap sums near 30% of their own final native magnetic energies. Agreement across frames can coexist with substantial common dissipation. The magnetic sum is path dependent. It cannot predict the endpoint if the solver were changed. Physical energy exchange between magnetic and kinetic components is expected during evolution.

## Experiment to isolate the cause

1. Save one distorted mesh just before a remap on the 256² sheet near t = 1.5 and on the blast near t = 0.001. Record native mass, both momentum components, kinetic, internal and magnetic energies, mean flux, divergence and minimum pressure at quadrature points before and after. Compare a zero-displacement transfer on the same state to separate projection error from mesh motion.
2. Replay identical states with an overlap-based conservative transfer of mass, momentum and total energy. Retain the divergence-compatible magnetic update. Reconstruct thermal energy consistently and record any limiting or floor injection. A global energy rescaling would hide local redistribution.
3. Run matched 128² and 256² evolution tests with the same initial projection, viscosity, degree, CFL and remap schedule. Include boosted and stationary KH, the current sheet, blast and translating loop. Vary only remap interval in a separate control. Compare conservation, admissibility, spectra, field-loop error and wall time. On the sheet avoid claiming a density winner given reference sensitivity.
4. For a stronger ranking claim compare against the leading tested setups at equal cost. A small total-energy residual alone can coexist with a smeared field.

Reproduce from the project root with Python 3.11 or later using the locally stored run records. The plot requires NumPy and Matplotlib.

```sh
python3 scripts/mhdale_remap_budget.py
python3 scripts/plot_mhdale_remap.py
```
