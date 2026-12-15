"""Optional serial pair test using two verified files from a local WarpX source ZIP."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import tempfile
import zipfile

from allocation import ROOT, allocate, build, coefficients, evaluate, rates

PAIR = "Source/Particles/Collision/BinaryCollision/Coulomb/UpdateMomentumPerezElastic.H"
ROTATE = "Source/Utils/ParticleUtils.H"
EXPECTED = {
    PAIR: "4c7a747164e0f51800379c0289dff6d7258628aa2c4f85fdec86a2a7d520a9cf",
    ROTATE: "f38385b1f2bc81c8175834760a7a7266491bccc79cb1f68171d60cbd534ffd34",
}


def make_driver(archive, temp):
    # No archive is unpacked. File contents must match the recorded upstream hashes.
    with zipfile.ZipFile(archive) as z:
        def read(which):
            names = [n for n in z.namelist() if n.endswith("/" + which) or n == which]
            if len(names) != 1:
                raise ValueError("Expected one copy of " + which)
            raw = z.read(names[0])
            if hashlib.sha256(raw).hexdigest() != EXPECTED[which]:
                raise ValueError("Different WarpX header, see README: " + which)
            return raw
        (temp / "UpdateMomentumPerezElastic.H").write_bytes(read(PAIR))
        header = read(ROTATE).decode()
    # Copy only the upstream rotation template into the temporary build tree.
    pos = header.index("void rotateVector")
    begin = header.rindex("    template <typename T>", 0, pos)
    end = header.index("\n    }", pos) + len("\n    }")
    shim = """#pragma once
#include <cassert>
#include <algorithm>
#include <cmath>
#define AMREX_GPU_HOST_DEVICE
#define AMREX_INLINE inline
#define AMREX_ASSERT assert
namespace ParticleUtils {
"""
    (temp / "Utils").mkdir()
    (temp / "Utils/ParticleUtils.H").write_text(shim + header[begin:end] + "\n}\n")
    return build(temp, "driver", ["-I" + str(temp), "-I" + str(ROOT / "optional/compat")])


def run(folder, archive, jobs, batches):
    from scipy.stats import t
    exe = make_driver(archive, folder)
    fast = build(folder)
    results = {}
    for col, key in enumerate(["hot25", "cold30"]):
        source = ROOT / "examples" / (key + ".dat")
        rows, _ = evaluate(fast, source, folder / "rates.csv")
        limits, defects = rates(rows, col == 1)
        factors = allocate(coefficients(limits, defects), 0.0065)
        allocations = folder / (key + ".alloc")
        allocations.write_text("\n".join(map(str, factors)) + "\n")
        ref = statistics.mean(limits)

        def batch(j):
            output = folder / f"{key}_{j}.csv"
            seed = 91615000 + col * 1000 + j
            step = "1e-8" if col else "1e-7"
            subprocess.run([str(exe), str(source), str(allocations), str(output),
                            step, str(seed), str(col)], check=True)
            with output.open(newline="") as f:
                data = list(csv.DictReader(f))
            if (len(data) != len(factors) or
                    any(int(d["r"]) != factors[i] or int(d["cell"]) != i
                        for i, d in enumerate(data))):
                raise ValueError("Incorrect population in the stochastic test")
            if any(int(d["failed"]) or int(d["exclusions"]) for d in data):
                raise ArithmeticError("Correction failure or change of core membership")
            rate = statistics.mean(float(d["mean_rate_ps"]) for d in data)
            return 100 * (rate / ref - 1)

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            z = list(pool.map(batch, range(batches)))
        out = {"batches": z, "mean_percent": statistics.mean(z)}
        if batches == 32:
            half = t.ppf(1 - .05 / 4, 31) * statistics.stdev(z) / math.sqrt(32)
            out["simultaneous_interval_percent"] = [float(out["mean_percent"] + a * half)
                                                    for a in (-1, 1)]
        results[key] = out
        print(key, out["mean_percent"], out.get("simultaneous_interval_percent",
                                              "smoke check only"), flush=True)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--jobs", type=int, default=1, choices=range(1, 33))
    parser.add_argument("--full", action="store_true", help="32 batches for each observable")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        result = run(Path(tmp), args.archive, args.jobs, 32 if args.full else 1)
    if args.report:
        args.report.write_text(json.dumps(result, indent=2) + "\n")

