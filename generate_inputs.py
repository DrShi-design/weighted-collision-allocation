"""Regenerate the six synthetic parent distributions and check the supplied fixtures."""
import argparse
from pathlib import Path
import numpy as np
from scipy.special import ndtri

from allocation import ROOT

C = 299792458.
E = 1.602176634e-19
M = 9.1093837139e-31
EPS = 8.8541878188e-12
REST = M * C * C / E
GAMMA = 1 + 300e6 / REST
BETA = np.sqrt(1 - 1 / GAMMA**2)


def weights(w):
    target = w / w.sum(axis=-1, keepdims=True) * 8192
    count = np.floor(target).astype(int)
    for gap, n in zip(target - count, count):
        n[np.argsort(-gap)[:8192 - n.sum()]] += 1
    if count.min() < 1 or (count.sum(axis=-1) != 8192).any():
        raise ArithmeticError("Weight quantization failed")
    return count / 8192


def cold(beta_m, w, normal, new=False):
    sig = np.sqrt(beta_m * 150e-9 / (BETA * GAMMA))
    density = 20 / (4 * np.pi * E * BETA * C * GAMMA * sig * sig)
    if new:
        density = 20 / (4 * np.pi * E * BETA * C * GAMMA * sig**2)
    ux, uy = 150e-9 / sig * normal[:2]
    delta = 1e3 / (GAMMA * REST) * normal[2]
    d = delta * (2 + delta) - ux * ux - uy * uy
    if new:
        # Preserve the draw protocol and arithmetic order of the new ensemble.
        delta = 1e3 * normal[2] / (GAMMA * REST)
        d = delta * (2 + delta) - ux**2 - uy**2
    b = BETA * (1 + delta)
    uz = d / (b + np.sqrt(b * b + d / GAMMA**2))
    return density, np.stack([w, sig * normal[3], ux, uy, uz], axis=-1)


def loads():
    # The original hot cells have separate random streams. Three optics settings
    # reuse their first 256 weight sets with common independent normal variates.
    hot = np.empty((1024, 64, 5))
    scale = np.array([3., 3., 24.])
    for i in range(len(hot)):
        rng = np.random.Generator(np.random.PCG64(177701 + i))
        temp = np.where(rng.random((64, 1)) < .02, 100., scale)
        hot[i, :, 2:] = rng.normal(size=(64, 3)) * np.sqrt(temp * E / M) / C
        hot[i, :, 0] = weights(np.exp(rng.uniform(0, np.log(100.), (1, 64))))[0]
        hot[i, :, 1] = 50e-6 * ndtri(.00135 + .9973 * rng.random(64))
    yield "hot", 1e22, hot
    rng = np.random.Generator(np.random.PCG64(68011437))
    normals = rng.standard_normal((256, 64, 4)).transpose(2, 0, 1)
    for beta_m in (16, 40, 74):
        yield f"cold{beta_m}", *cold(beta_m, hot[:256, :, 0], normals)
    for i in range(2):
        rng = np.random.Generator(np.random.PCG64(41276391 + i))
        w = weights(np.exp(rng.uniform(0., np.log(25.), (256, 64))))
        if not i:
            temp = np.where(rng.random((256, 64, 1)) < .02, 100., scale)
            u = rng.standard_normal((256, 64, 3)) * np.sqrt(temp / REST)
            x = 50e-6 * ndtri(.00135 + .9973 * rng.random((256, 64)))
            yield "hot25", 1e22, np.concatenate([w[:, :, None], x[:, :, None], u], axis=2)
        else:
            yield "cold30", *cold(30., w, rng.standard_normal((4, 256, 64)), new=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="also write generated inputs to a new directory")
    args = parser.parse_args()
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
    for name, ne, data in loads():
        constants = [C, E, M, EPS, ne, 10.]
        with (ROOT / "examples" / (name + ".dat")).open() as f:
            if tuple(map(int, next(f).split())) != data.shape[:2]:
                raise ValueError("Unexpected dimensions")
            np.testing.assert_allclose(constants, list(map(float, next(f).split())), rtol=2e-14)
            saved = np.loadtxt(f).reshape(data.shape)
        np.testing.assert_array_equal(saved[:, :, 0], data[:, :, 0])
        np.testing.assert_allclose(data, saved, rtol=5e-13, atol=3e-17)
        print(name, "max absolute difference", np.max(np.abs(data - saved)))
        if args.output:
            with (args.output / (name + ".dat")).open("w") as f:
                f.write(f"{len(data)} 64\n")
                f.write(" ".join(format(k, ".17g") for k in constants) + "\n")
                np.savetxt(f, data.reshape(-1, 5), fmt="%.17g")

