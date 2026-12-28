"""Repeat the paper's cost ranking with different threshold setters on the same grids."""
import json
from statistics import median

import build_benchmark as bb
from manuscript_numbers import ranked_ok
from paper_common import PAPER_SETUPS
from work_precision import at_error


def rank(rows, tests, methods, base, *, report_hits=None):
    ratios = {m: [] for m in methods}
    for test in tests:
        curves = rows[test]["methods"]
        target, = [e for n, e, _ in curves[base]["points"] if n == 256]
        hits = {}
        for m in methods:
            if m not in curves:
                continue
            points = [dict(N=n, error=e, cost=c) for n, e, c in curves[m]["points"]]
            hit = at_error({"points": points}, target)
            cost = hit[1] if hit else None
            if base == "athenak_matched":
                assert target == rows[test]["eps"] and cost == curves[m]["cost"], (test, m)
            if hit:
                hits[m] = cost
        best = min(hits.values())
        for m, cost in hits.items():
            ratios[m].append(cost / best)
    if report_hits is not None:
        report_hits.update({m: len(values) for m, values in ratios.items()})
    return sorted((median(values), m, len(values)) for m, values in ratios.items()
                  if ranked_ok(len(values), sum(m in rows[t]["methods"] for t in tests)))


if __name__ == "__main__":
    data = json.loads(bb.DATA.read_text())
    suite, setups, _ = bb.setups(data, PAPER_SETUPS)
    for setter in ("athenak_matched", "athenapp_matched", "ramses_matched"):
        hits = {}
        result = rank(data, suite, setups, setter, report_hits=hits)
        curves = sum("mhdale_ale" in data[t]["methods"] for t in suite)
        print(setter, "MHD-ALE", hits["mhdale_ale"], "of", curves)
        print(setter, len(result), "eligible", result[:3])
