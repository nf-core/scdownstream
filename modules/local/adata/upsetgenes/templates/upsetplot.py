#!/usr/bin/env python3

import base64
import json
import platform

import anndata as ad
import matplotlib
import matplotlib.pyplot as plt
import upsetplot
import yaml

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "matplotlib": matplotlib.__version__,
        "upsetplot": upsetplot.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)

prefix = "${prefix}"


def load_gene_names(path: str) -> list[str]:
    adata = ad.read_h5ad(path, backed="r")
    try:
        return adata.var_names.unique().tolist()
    finally:
        adata.file.close()


names = r"""${names.join('\n')}""".splitlines()
paths = r"""${[h5ads].flatten().join('\n')}""".splitlines()
if len(set(names)) != len(names):
    raise ValueError("Dataset names must be unique")
adata_genes = {name: load_gene_names(path) for name, path in zip(names, paths, strict=True)}

if len(adata_genes) < 2 or not any(adata_genes.values()):
    exit(0)

plot_data = upsetplot.from_contents(adata_genes)

intersection_sizes = plot_data.groupby(level=list(range(len(adata_genes)))).size()
minimum_size = 10 if intersection_sizes.max() >= 10 else 1
upsetplot.plot(plot_data, sort_by="cardinality", show_counts=True, min_subset_size=minimum_size)
plot_path = f"{prefix}_genes.png"
plt.savefig(plot_path)

# MultiQC

with open(plot_path, "rb") as f_plot, open("${prefix}_mqc.json", "w") as f_json:
    image_string = base64.b64encode(f_plot.read()).decode("utf-8")
    image_html = f'<div class="mqc-custom-content-image"><img src="data:image/png;base64,{image_string}" /></div>'

    custom_json = {
        "id": "${prefix}",
        "parent_id": "genes_upset",
        "parent_name": "Genes upset",
        "parent_description": "UpSet plots of gene set overlaps across samples before and after gene unification.",
        "section_name": "${prefix}",
        "plot_type": "image",
        "data": image_html,
    }

    json.dump(custom_json, f_json)
