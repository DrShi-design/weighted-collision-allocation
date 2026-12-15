"""Recalculate Table 4. The expected CSV is read only after every count is computed."""
import argparse
import csv
import math
from pathlib import Path
import sys
import tempfile

from allocation import CASES, FIELDS, ROOT, allocate, bound, build, certificate
from allocation import coefficients, compare, evaluate, fixed_budget, rates, weight_proxy


def run(inputs, detail=None):
    if detail:
        detail.mkdir(parents=True, exist_ok=False)
    actual = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)
        for key in CASES:
            source = inputs / (key + ".dat")
            output = (detail or Path(tmp)) / (key + ".csv")
            rows, _ = evaluate(exe, source, output)
            counts, r, err, prior = compare(key, rows, source)
            limits, defect = rates(rows, key.startswith("cold"))
            if not all(d < 0 for d in defect):
                raise ValueError("The supplied six benchmark sets have negative defects")
            b = coefficients(limits, defect)
            for tol in (.005, .0065, .01, .02):
                factors = allocate(b, tol)
                certificate(b, factors, tol)
                if detail:
                    name = detail / f"{key}_{tol}.alloc"
                    name.write_text("\n".join(map(str, factors)) + "\n")
            if key == "hot":
                _, proxy = weight_proxy(source)
                # Match the budget by selecting the largest proxy gains.
                rw = fixed_budget(proxy, sum(r))
                if fixed_budget(b, sum(r)) != r:
                    raise ArithmeticError("Inconsistent fixed-budget allocation")
                q, m = divmod(sum(r), len(b))
                f = m / len(b)
                bal = math.fsum(b) * ((1 - f) / q + f / (q + 1))
                report = [bal, bound(b, rw), err, prior]
                print("Hot, fixed budget. Balanced, weight, response and one block less (%)",
                      *(f"{100 * v:.6f}" for v in report), file=sys.stderr)
            actual.append(list(map(str, counts)))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(actual)
    with (ROOT / "reference/table4.csv").open(newline="") as f:
        if list(csv.reader(f)) != [list(FIELDS)] + actual:
            raise ValueError("Computed costs do not match Table 4")
    print("Six cases verified. All 24 discrete budget checks passed.", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=ROOT / "examples")
    parser.add_argument("--detail", type=Path, help="new directory for rate and allocation files")
    args = parser.parse_args()
    run(args.inputs, args.detail)

