"""Compare the cached and direct energy response on identical parent ensembles."""
import argparse
import json
import math
from pathlib import Path
import statistics
import tempfile

from allocation import CASES, ROOT, build, compare, evaluate


def benchmark(folder, trials, cases=("hot25", "cold30")):
    executables = {k: build(folder, k) for k in ("cached", "direct")}
    report = {}
    for case in cases:
        source = ROOT / "examples" / (case + ".dat")
        times = {k: [] for k in executables}
        worst = 0.
        for j in range(trials + 1):
            sequence = list(executables)
            if j % 2:
                sequence.reverse()
            samples = {}
            for method in sequence:
                data, elapsed = evaluate(executables[method], source, folder / "output.csv")
                samples[method] = data
                if j:
                    times[method].append(elapsed)
            # CSV parsing and numerical checks are outside the timed region.
            for a, b in zip(samples["cached"], samples["direct"]):
                for field in ("protected_Lg", "infinite_clone_Lg",
                              "protected_energy_Lg", "infinite_clone_energy_Lg"):
                    v, w = float(a[field]), float(b[field])
                    if not math.isclose(v, w, rel_tol=1e-10, abs_tol=1e-14):
                        raise ArithmeticError(f"{case}: disagreement in {field}")
                    if field == "protected_energy_Lg":
                        worst = max(worst, abs(v / w - 1))
            a, b = [compare(case, samples[k], source)[1] for k in executables]
            if a != b:
                raise ArithmeticError("Methods gave different allocation factors")
        median = {k: statistics.median(x) for k, x in times.items()}
        report[case] = dict(cells=len(samples["cached"]), seconds=times, median=median,
                            max_relative_energy_error=worst)
        print(case, "medians (seconds)", median, "max relative difference", worst, flush=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument("--all", action="store_true", help="compare all 2304 cell cases")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.trials < 1:
        parser.error("At least one measured trial required")
    with tempfile.TemporaryDirectory() as tmp:
        result = benchmark(Path(tmp), args.trials, CASES if args.all else ("hot25", "cold30"))
    if args.report:
        args.report.write_text(json.dumps(result, indent=2) + "\n")

