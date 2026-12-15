"""Independently evaluate the predicted inverse-subdivision law on 24 expanded cells."""
from pathlib import Path
import tempfile

from allocation import ROOT, build, compare, evaluate, rates


def run(folder):
    exe = build(folder)
    source, dest = folder / "one.dat", folder / "rates.csv"
    errors = []
    for case in ("hot25", "cold30"):
        data = ROOT / "examples" / (case + ".dat")
        initial, _ = evaluate(exe, data, dest)
        values, r, _, _ = compare(case, initial, data)
        limit, defect = rates(initial, case.startswith("cold"))
        uniform = values[2] // (64 * len(r))
        lines = data.read_text().splitlines()
        for j in range(4):
            particles = lines[2 + 64*j:2 + 64*(j+1)]
            for k in (r[j], uniform, uniform - 1):
                with source.open("w") as f:
                    f.write(f"1 {64*k}\n{lines[1]}\n")
                    for line in particles:
                        weight, phase_space = line.split(maxsplit=1)
                        f.write((f"{float(weight)/k:.17g} {phase_space}\n") * k)
                expanded, _ = evaluate(exe, source, dest)
                # Sum the finite-parent response of the expanded load directly.
                key = "protected_energy_Lg" if case.startswith("cold") else "protected_Lg"
                measured = float(expanded[0][key]) * 1e-12
                target = limit[j] + defect[j] / k
                error = abs(measured / target - 1)
                if not error < 1e-9:
                    raise ArithmeticError((case, j, k, error))
                errors.append(error)
                print(case, j, k, f"{error:.4e}", flush=True)
    print("Expanded cells:", len(errors), "max relative difference:", max(errors))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as scratch:
        run(Path(scratch))

