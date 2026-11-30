#!/usr/bin/env python3

import platform

import anndata as ad
import mygene
import yaml

adata = ad.read_h5ad("$h5ad")

input_col = "${input_col}"

inputs = adata.var.index.to_list() if input_col == "index" else adata.var[input_col].to_list()

mg = mygene.MyGeneInfo()
mapping = {}
for i in range(0, len(inputs), 500):
    df_genes = mg.querymany(
        inputs[i : i + 500],
        scopes=["symbol", "entrezgene", "ensemblgene"],
        fields="symbol",
        species="${species}",
        as_dataframe=True,
    )
    if "symbol" in df_genes:
        mapping.update(df_genes["symbol"].dropna().to_dict())

outputs = [mapping.get(i, i) for i in inputs]

adata.var["symbols"] = outputs

adata.write_h5ad("${prefix}.h5ad", compression="gzip")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "mygene": mygene.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
