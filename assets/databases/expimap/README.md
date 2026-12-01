# EXPIMAP default pathway set

`pathways.gmt` contains 674 human Reactome gene sets. The bundled file is byte-for-byte identical to the `reactome.gmt` download used in the scArches expiMap tutorial. [Tutorial](https://docs.scarches.org/en/stable/expimap_surgery_pipeline_basic.html#download-reference-and-do-preprocessing) [GMT download](https://drive.google.com/uc?export=download&id=1136LntaVr92G1MphGeMVcmpE0AqcqM6c)

The file matches the MSigDB `C2:CP:REACTOME` gene-symbol exports from versions 6.0, 6.1, and 6.2 after converting CRLF line endings to LF. All three archived exports have identical contents. [MSigDB v6.2 GMT](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/6.2/c2.cp.reactome.v6.2.symbols.gmt)

MSigDB distributes these exports under CC BY 4.0. Copyright (c) 2004-2025 Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California. [MSigDB licence terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)

Run `sha256sum pathways.gmt` from this directory to verify the bundled file.

```text
e93849a0ea82ff34016db5ed1449f47e5c4e0bc8c7dbe2f36ecbc7acfb6cd5b1  pathways.gmt
```

Set `--expimap_gmt` to use a different GMT file.
