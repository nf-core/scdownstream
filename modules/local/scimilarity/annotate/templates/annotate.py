#!/usr/bin/env python3

import platform
from pathlib import Path

import pyarrow
import scanpy as sc
import scimilarity
import torch
import yaml
from scimilarity import CellAnnotation

adata = sc.read_h5ad("${h5ad}")

use_gpu = "${task.accelerator ? 'true' : 'false'}" == "true"
ca = CellAnnotation("${model}", use_gpu=use_gpu)

predictions, nn_idxs, nn_dists, nn_stats = ca.get_predictions_knn(adata.obsm["X_emb"])

adata.obs["annotation:scimilarity"] = predictions.values

# Write the output
adata.write_h5ad("${prefix}.h5ad", compression="gzip")
adata.obs[["annotation:scimilarity"]].reset_index(names="__index__").to_parquet(
    Path("${prefix}.parquet").resolve(), engine="pyarrow", index=False, compression="snappy"
)

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scimilarity": scimilarity.__version__,
        "scanpy": sc.__version__,
        "pyarrow": pyarrow.__version__,
        "torch": str(torch.__version__),
        "cuda": torch.version.cuda or "no CUDA available",
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
