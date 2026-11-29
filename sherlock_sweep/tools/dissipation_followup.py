"""Check explicit-diffusion calibration and summarize the Mach 9 pilot."""
import argparse
import csv
import json
import math
from pathlib import Path
import tomllib

import numpy as np


def completed_run(case):
    (meta_path,) = (case/"data").glob("athenak_*_r1/run.toml")
    meta = tomllib.loads(meta_path.read_text())
    if meta["status"] != "complete" or not math.isclose(meta["time_reached"], meta["t_end_requested"]):
        raise ValueError(f"Incomplete experiment: {case}")
    return meta_path.parent, meta


def calibrate(root, nu):
    results = []
    for case in sorted(root.glob("wave-*")):
        path, meta = completed_run(case)
        n = meta["N"]
        amplitudes = []
        for frame in (meta["frames"][0], meta["frames"][-1]):
            u = np.fromfile(path/frame["file"], dtype="<f4").reshape(n,n,9,order="F")
            profile = (u[...,6] + 1j*u[...,7]).mean(axis=1)
            amplitudes.append(float(np.max(np.abs(np.fft.fft(profile)[[1,-1]]))/n))
        measured = amplitudes[1]/amplitudes[0]
        expected = math.exp(-nu*(2*math.pi)**2*meta["time_reached"])
        results.append(dict(case=case.name, n=n, measured=measured, expected=expected,
                            relative_error=abs(measured/expected-1)))
    if len(results) != 4 or any(r["relative_error"] > 0.015 for r in results if r["n"] == 128):
        raise ValueError(json.dumps(results, indent=2))
    return results


def decay(root):
    results = []
    for case in sorted(root.glob("decay-*")):
        path, meta = completed_run(case)
        with (path/"diagnostics.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != 11 or any(r["finite"] != "true" for r in rows):
            raise ValueError(f"Invalid decay diagnostics: {case}")
        power = np.genfromtxt(path/"spectra.csv", delimiter=",", names=True)
        end = power[np.isclose(power["time"], meta["time_reached"])]
        k = end["k"]
        if len(k) == 0:
            raise ValueError(f"Missing endpoint spectrum: {case}")
        fields = ("v_solenoidal", "v_compressive", "b")
        band = {key: float(np.sum(end[key][(k >= 16)&(k <= 32)])) for key in fields}
        upper = {}
        for key in fields:
            weighted = k**2 * end[key]
            upper[key] = float(np.sum(weighted[k >= meta["N"]/4])/np.sum(weighted))
        results.append(dict(case=case.name, n=meta["N"], end_time=meta["time_reached"],
                            kinetic_end=float(rows[-1]["kinetic"]), magnetic_end=float(rows[-1]["magnetic"]),
                            maximum_energy_drift=max(float(r["energy_drift"]) for r in rows),
                            power_k_16_to_32=band, weighted_fraction_in_upper_half=upper,
                            common_state_sha256=meta["common_state"]["state_sha256"]))
    grids = sorted({r["n"] for r in results})
    comparisons = {}
    for n in grids:
        here = [r for r in results if r["n"] == n]
        if len(here) != 4 or len({r["common_state_sha256"] for r in here}) != 1:
            raise ValueError(f"Expected all four cases from the same initial state at N={n}")
        for physics in ("ideal", "diffusive"):
            a,b = [r for r in here if f"-{physics}-" in r["case"]]
            comparisons[f"{n}-{physics}"] = {key: abs(b[key]/a[key]-1) for key in ("kinetic_end","magnetic_end")}
    if not grids:
        raise ValueError("No decay runs found")
    return dict(runs=results, relative_flux_solver_spread=comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("calibrate", "decay"))
    parser.add_argument("work", type=Path)
    parser.add_argument("coefficient", type=float)
    args = parser.parse_args()
    results = calibrate(args.work, args.coefficient) if args.stage == "calibrate" else decay(args.work)
    print(json.dumps(dict(diffusive_nu_eta=args.coefficient, cases=results), indent=2, allow_nan=False))
