"""Compare windowed decay spectra within a shared checkpoint family."""
import argparse
import csv
import json
from pathlib import Path
import tomllib

import numpy as np


FIELDS = ("v_solenoidal", "v_compressive", "b")


def read_diagnostics(folder):
    run = folder/"data/athenak_best_fofc_r1"
    meta = tomllib.loads((run/"run.toml").read_text())
    with (run/"diagnostics.csv").open() as stream:
        diagnostics = list(csv.DictReader(stream))
    if (meta["status"] != "complete" or len(diagnostics) != 11
            or any(row["finite"] != "true" for row in diagnostics)
            or not np.allclose([float(row["time"]) for row in diagnostics], np.linspace(0,.2,11))):
        raise ValueError(f"Incomplete reference-family run: {folder}")
    n = meta["N"]
    expected = f"states/N{n}/common"
    if not meta["common_state"]["prefix"].endswith(expected):
        raise ValueError(f"Expected a state from the drive's restricted family: {folder}")
    return run,meta,diagnostics


def read_run(folder):
    run,meta,diagnostics = read_diagnostics(folder)
    n = meta["N"]
    spectra = np.genfromtxt(run/"spectra.csv", delimiter=",", names=True)
    bins = np.arange(1,n//2+1)
    powers = {field: [] for field in FIELDS}
    for frame in range(5,11):
        rows = spectra[spectra["frame"] == frame]
        if not np.array_equal(rows["k"],bins):
            raise ValueError(f"Missing or unexpected wavenumbers in {folder}, frame {frame}")
        for key in FIELDS:
            powers[key].append(rows[key])
    energies = {key: float(diagnostics[-1][key]) for key in ("kinetic","magnetic")}
    return bins,{field: np.mean(views,axis=0) for field,views in powers.items()},energies


def verify_pilot(root):
    drive = json.loads((root/"drive-summary.json").read_text())
    if (drive["grid"] != 256 or drive["meshblock"] != 128 or not drive["plateau"] or drive["gamma"] != 1.01
            or not all(8 <= drive[k] <= 10 for k in ("recent_rms_mach", "selected_rms_mach"))
            or not all(0 <= drive[k] <= .2 for k in ("relative_kinetic_change", "relative_magnetic_change"))):
        raise ValueError("The 256³ drive did not pass the plateau check")
    drifts = {}
    for n in (128,256):
        if not np.isfinite(drive["restricted"][str(n)]["max_face_divergence"]):
            raise ValueError(f"Missing valid restricted face fields at N={n}")
        _,meta,rows = read_diagnostics(root/f"decay-N{n}")
        energies = np.asarray([float(r["energy"]) for r in rows])
        if (meta["N"] != n or meta["gamma"] != drive["gamma"] or not meta["settings"]["fofc"]
                or not np.isfinite(energies).all() or energies[0] <= 0):
            raise ValueError(f"Invalid reference-family diagnostics at N={n}")
        drifts[n] = float(np.max(np.abs(energies/energies[0]-1)))
        if drifts[n] >= .01:
            raise ValueError(f"Energy drift {drifts[n]:g} exceeds the decay limit at N={n}")
    return dict(passed=True,drive=drive,peak_total_energy_drift=drifts,**compare(root,256))


def compare(root, reference):
    k, power, energy = read_run(root/f"decay-N{reference}")
    results = {}
    for folder in sorted(root.glob("decay-N*")):
        n = int(folder.name.removeprefix("decay-N"))
        if n == reference:
            continue
        ks, ps, es = read_run(folder)
        if n > reference or not np.array_equal(ks,k[:len(ks)]):
            raise ValueError(f"Expected a reference grid finer than N={n}")
        spectra = {}
        for name in FIELDS:
            reference_power = power[name][:len(ks)]
            if not np.all(reference_power > 0):
                raise ValueError(f"Nonpositive reference power for {name}")
            ratio = ps[name]/reference_power
            if not np.isfinite(ratio).all():
                raise ValueError(f"Invalid reference-power ratio for {name}")
            first = next((int(i) for i,r in zip(ks,ratio,strict=True) if i >= 2 and abs(r-1) > .25), None)
            spectra[name] = dict(first_departure_wavenumber=first,
                                 nyquist_fraction=first/(n/2) if first is not None else 1.0)
        results[n] = dict(endpoint_energy_ratios={field: es[field]/energy[field] for field in energy},spectra=spectra)
    if not results:
        raise ValueError("Need at least one coarser decay from the same reference family")
    return dict(reference_grid=reference,window=[.1,.2],relative_power_tolerance=.25,comparisons=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("reference", type=int)
    parser.add_argument("--verify-pilot", action="store_true")
    args = parser.parse_args()
    result = verify_pilot(args.results) if args.verify_pilot else compare(args.results,args.reference)
    print(json.dumps(result,indent=2,allow_nan=False))
