"""Initial-rate error bounds and equal-block allocation for fixed parent loads."""
import csv
import heapq
import math
import os
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parent
CASES = ("hot", "cold16", "cold40", "cold74", "hot25", "cold30")
FIELDS = ("case", "cells", "uniform", "balanced", "weight", "response",
          "min_r", "max_r", "saved_percent")


def build(folder, method="cached", extra=()):
    """Build into a private temporary directory, never into the source tree."""
    src = ROOT / ("optional" if method == "driver" else "src") / (method + ".cpp")
    binary = Path(folder) / (method + (".exe" if os.name == "nt" else ""))
    cmd = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", *extra,
           str(src), "-o", str(binary)]
    subprocess.run(cmd, check=True)
    return binary


def evaluate(exe, source, output):
    start = time.perf_counter()
    subprocess.run([str(exe), str(source), str(output)], check=True,
                   stdout=subprocess.DEVNULL)
    elapsed = time.perf_counter() - start
    with Path(output).open(newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows or any(int(r["cell"]) != i for i, r in enumerate(rows)):
        raise ValueError("Incomplete or unordered cell output")
    return rows, elapsed


def rates(rows, energy=False):
    """Return the limiting rate and signed finite-parent defect in inverse ps."""
    suffix = "energy_Lg" if energy else "Lg"
    limits = [float(c["infinite_clone_" + suffix]) * 1e-12 for c in rows]
    defect = [float(c["protected_" + suffix]) * 1e-12 - v
              for c, v in zip(rows, limits)]
    for c in rows:
        if not (float(c["energy_radial_derivative"]) > 0 and
                float(c["minimum_threshold_gap_eV"]) > 0):
            raise ValueError("Degenerate core or threshold contact")
    if not all(math.isfinite(a) for a in limits + defect):
        raise ValueError("Nonfinite response")
    return limits, defect


def coefficients(limits, defect):
    if not limits or len(limits) != len(defect):
        raise ValueError("One limiting rate and one defect per cell required")
    scale = abs(math.fsum(limits))
    if not math.isfinite(scale) or scale == 0:
        raise ValueError("Undefined relative error for a zero mean rate")
    return [abs(d) / scale for d in defect]


def bound(b, r):
    if len(b) != len(r) or any(n < 1 for n in r):
        raise ValueError("Each cell needs a positive subdivision factor")
    return math.fsum(x / n for x, n in zip(b, r))


def allocate(b, tol, scores=None):
    """Minimize total blocks for the absolute-defect bound when scores is None.

    The optional positive proxy scores rank cells for the weight-only control.
    The feasibility test always uses the physical coefficients b.
    """
    if not b or not math.isfinite(tol) or tol <= 0:
        raise ValueError("Use a positive finite tolerance and at least one cell")
    if any(not math.isfinite(x) or x < 0 for x in b):
        raise ValueError("Invalid error coefficient")
    values = b if scores is None else scores
    if len(values) != len(b) or any(
            not math.isfinite(y) or y < 0 or (y == 0 and x > 0)
            for x, y in zip(b, values)):
        raise ValueError("Each nonzero defect needs a positive priority")
    r = [1] * len(b)
    gains = [(-y / 2, i) for i, y in enumerate(values)]
    heapq.heapify(gains)
    remaining = math.fsum(b)
    while True:
        if remaining <= tol + 1e-12 * max(1.0, tol):
            remaining = bound(b, r)
            if remaining <= tol:
                return r
        _, i = heapq.heappop(gains)
        n = r[i]
        remaining -= b[i] / (n * (n + 1))
        r[i] += 1
        heapq.heappush(gains, (-values[i] / ((n + 1) * (n + 2)), i))


def fixed_budget(scores, blocks):
    """Assign a fixed number of blocks using the same decreasing marginal gains."""
    if not scores or not isinstance(blocks, int) or blocks < len(scores):
        raise ValueError("Provide at least one block per cell")
    if any(not math.isfinite(x) or x < 0 for x in scores):
        raise ValueError("Invalid priority coefficient")
    r = [1] * len(scores)
    gains = [(-x / 2, i) for i, x in enumerate(scores)]
    heapq.heapify(gains)
    for _ in range(blocks - len(scores)):
        _, i = heapq.heappop(gains)
        r[i] += 1
        heapq.heappush(gains, (-scores[i] / (r[i] * (r[i] + 1)), i))
    return r


def certificate(b, r, tol):
    """Check the selected/unselected gain ordering and the last infeasible budget."""
    value = bound(b, r)
    if value > tol:
        raise ValueError("Budget misses the requested tolerance")
    used = [(x / ((n - 1) * n), i) for i, (x, n) in enumerate(zip(b, r)) if n > 1]
    if not used:
        return value, None
    last, i = min(used)
    next_gain = max(x / (n * (n + 1)) for x, n in zip(b, r))
    smaller = list(r)
    smaller[i] -= 1
    prior = bound(b, smaller)
    if next_gain > last or prior <= tol:
        raise ValueError("Integer minimum not certified")
    return value, prior


def weight_proxy(source):
    with Path(source).open() as f:
        cells, parents = map(int, next(f).split())
        next(f)
        proxy = []
        for _ in range(cells):
            w = [float(next(f).split()[0]) for _ in range(parents)]
            if not math.isclose(math.fsum(w), 1, rel_tol=1e-12) or min(w) <= 0:
                raise ValueError("Expected positive normalized weights in each cell")
            proxy.append(math.fsum(a * a for a in w))
    return parents, proxy


def compare(key, rows, source, tol=0.01):
    parents, proxy = weight_proxy(source)
    if len(proxy) != len(rows):
        raise ValueError("Evaluator did not return every cell")
    limits, defects = rates(rows, key.startswith("cold"))
    b = coefficients(limits, defects)
    cells = len(b)
    total = math.fsum(b)
    uniform_factor = max(1, math.ceil(total / tol))
    uniform = cells * uniform_factor

    def balanced(k):
        q, m = divmod(k, cells)
        f = m / cells
        return total * ((1 - f) / q + f / (q + 1))

    fewest = next(k for k in range(cells, uniform + 1) if balanced(k) <= tol)
    r = allocate(b, tol)
    weighted = allocate(b, tol, proxy)
    value, prior = certificate(b, r, tol)
    counts = [key, cells, parents * uniform, parents * fewest, parents * sum(weighted),
              parents * sum(r), min(r), max(r), f"{100 * (1 - sum(r) / uniform):.2f}"]
    return counts, r, value, prior

