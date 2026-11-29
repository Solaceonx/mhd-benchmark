"""Summarize one seed of the Mach 9 start-state and flux-correction experiment."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import tomllib


def summarize(root):
    cases = []
    executables = set()
    initial_states = {}
    for initial in ("smooth", "saturated"):
        for variant in ("best", "best_fofc"):
            data = root/f"{initial}-{variant}"/"data"
            run = data/f"athenak_{variant}_r1"
            provenance = tomllib.loads((data/"environment.toml").read_text())
            meta = tomllib.loads((run/"run.toml").read_text())
            executables.add(provenance["executable_sha256"])
            state = (provenance.get("common_state", {}) or meta.get("common_state", {}))
            state_id = ({f: state[f+"_sha256"] for f in ("state","face1","face2","face3")}
                        if initial == "saturated" else {"spec": provenance["spec_sha256"]})
            if initial_states.setdefault(initial, state_id) != state_id:
                raise ValueError(f"Flux-correction variants used different {initial} initial states")

            with (run/"diagnostics.csv").open() as stream:
                frames = list(csv.DictReader(stream))
            energies = [float(f["energy"]) for f in frames]
            finite = all(f["finite"] == "true" for f in frames) and all(map(math.isfinite, energies))
            peak_drift = max(abs(e/energies[0]-1) for e in energies) if finite else None
            native = (run/"athenak.log").read_text(errors="replace")
            cycle_steps = {int(c): (float(t),float(dt)) for c,t,dt in
                           re.findall(r"cycle=(\d+) time=([\d.eE+-]+) dt=([\d.eE+-]+)", native)}
            end = re.findall(r"time=([\d.eE+-]+) cycle=(\d+)", native)
            counts = {"density_floor": 1, "energy_floor": 2, "temperature_floor": 3, "fofc": 7}
            first, totals = {}, dict.fromkeys(counts, 0)
            for line in (run/"abel.log").read_text().splitlines():
                if not line or line.startswith("#"):
                    continue
                row = [int(value) for value in line.split()]
                for key, column in counts.items():
                    totals[key] += row[column]
                    if row[column] and key not in first:
                        first[key] = {"cycle": row[0], "time_dt_after_cycle": cycle_steps.get(row[0])}
            locations = []
            for line in native.splitlines():
                if not line.startswith("DECAY_EVENT "):
                    continue
                _, kind, *fields = line.split()
                values = {k: int(v) if k in ("rank", "cycle") else float(v)
                          for k,v in (field.split("=", 1) for field in fields)}
                locations.append(dict(kind=kind, **values))
            complete = meta["status"] == "complete" and len(frames) == 11 and finite
            cases.append(dict(start=initial, fofc=variant == "best_fofc", seed=meta["seed"],
                              complete=complete, saved_frames=len(frames), all_frames_finite=finite,
                              end_time=float(end[-1][0]) if end else meta["time_reached"],
                              max_relative_total_energy_drift=peak_drift,
                              min_timestep=min((dt for _,dt in cycle_steps.values()), default=None),
                              native_first_events=first, native_event_totals=totals,
                              first_active_cell_locations=locations))
    if len(executables) != 1:
        raise ValueError("The paired runs used different executables")
    return dict(initial_state_sha256=initial_states, executable_sha256=executables.pop(), cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed_results", type=Path)
    print(json.dumps(summarize(parser.parse_args().seed_results), indent=2, allow_nan=False))
