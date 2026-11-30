#!/usr/bin/env python3

import platform

import scanpy as sc
import yaml
from threadpoolctl import threadpool_limits

threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")


adata = sc.read_h5ad("${h5ad}")
prefix = "${prefix}"
n = "${n ?: ''}"
fraction = "${fraction ?: ''}"

kwargs = {"rng": 0}

if bool(n) == bool(fraction):
    raise ValueError("Set exactly one of n or fraction")

if n:
    kwargs["n"] = int(n)
else:
    kwargs["fraction"] = float(fraction)

if "n" in kwargs and kwargs["n"] >= adata.n_obs:
    print(f"Warning: n is greater than the number of cells in the dataset ({adata.n_obs}). Using the entire dataset.")
else:
    sc.pp.sample(adata, **kwargs)

adata.write_h5ad(f"{prefix}.h5ad", compression="gzip")

# Versions

versions = {"${task.process}": {"python": platform.python_version(), "scanpy": sc.__version__}}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
