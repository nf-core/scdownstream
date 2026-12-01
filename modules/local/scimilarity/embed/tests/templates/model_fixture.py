#!/usr/bin/env python3

import json
from pathlib import Path

import anndata as ad
import hnswlib
import numpy as np
import pandas as pd
import torch
from scimilarity.nn_models import Encoder

# SCimilarity requires 5,000 overlapping genes for alignment.
genes = [f"gene_{i}" for i in range(5000)]
embedding = np.eye(2, dtype=np.float32)
counts = np.zeros((2, len(genes)), dtype=np.float32)
counts[:, :2] = 10 * embedding
query = ad.AnnData(counts, obs=pd.DataFrame(index=["cell_a", "cell_b"]), var=pd.DataFrame(index=genes))
query.write_h5ad("query.h5ad", compression="gzip")
query.obsm["X_emb"] = embedding
query.write_h5ad("embedded.h5ad", compression="gzip")

model = Path("model")
annotation = model / "annotation"
annotation.mkdir(parents=True)
(model / "gene_order.tsv").write_text("\\n".join(genes) + "\\n")
(model / "label_ints.csv").write_text(",0\\n0,type_a\\n1,type_b\\n")
encoder = Encoder(n_genes=len(genes), latent_dim=2, hidden_dim=[2])
with torch.no_grad():
    encoder.network[0][1].weight.zero_()
    encoder.network[0][1].weight[:, :2].copy_(torch.eye(2))
    encoder.network[0][1].bias.zero_()
    encoder.network[1].weight.copy_(torch.eye(2))
    encoder.network[1].bias.zero_()
encoder.save_state(model / "encoder.ckpt")
layer_sizes = {key: list(value.shape) for key, value in encoder.state_dict().items()}
(model / "layer_sizes.json").write_text(json.dumps(layer_sizes))

index = hnswlib.Index(space="cosine", dim=2)
index.init_index(max_elements=100)
index.add_items(np.repeat(embedding, 50, axis=0), np.arange(100), num_threads=1)
index.save_index(str(annotation / "labelled_kNN.bin"))
(annotation / "reference_labels.tsv").write_text("type_a\\n" * 50 + "type_b\\n" * 50)
