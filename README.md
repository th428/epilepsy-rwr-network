# epilepsy-rwr-network

Code for network propagation (random walk with restart) on PPI and brain cell type-specific GRNs to prioritize epilepsy candidate genes.

## Directory layout

Scripts assume the following project layout (paths are relative to the project root, detected by an `.Rproj` file).

```
<project root>/
  <name>.Rproj
  script/            # this repository
    r/
    python/
  data/
    original_data/   # input files (see below)
  output/
    fig/
    table/
```

## Input data (`data/original_data/`)

| File | Source |
|---|---|
| `Homo_sapiens.GRCh38.113.gtf` | Ensembl release 113 |
| `9606.protein.links.v12.0.txt`, `9606.protein.aliases.v12.0.txt` | STRING v12.0 |
| `grn_nw/`, `GRNs/` | brainSCOPE cell type-specific GRNs (Emani et al., 2024) |
| `Zhang2024.xlsx` | Supplementary tables 1 and 2 of Zhang et al., 2024 (epilepsy-associated genes) |
| `Epi25_gene_results.tsv` | Epi25 gene-level burden results (https://epi-25.org) |
| `gnomad.v4.1.constraint_metrics.tsv` | gnomAD v4.1 |

## Run order

Scripts are run in file-name order (`r/0-01` ... `r/3-04`). `python/2-02_CommunityDetection.ipynb` is run between `r/2-01` and `r/2-03`.

| Step | Scripts |
|---|---|
| Gene sets, networks, seeds | `0-01` - `0-07` |
| RWR (cell type-specific GRNs) | `1-01` - `1-04` |
| Consensus GRNs and permutation test | `1-05` - `1-10` |
| Community detection | `2-01`, `python/2-02`, `2-03`, `2-04` |
| GO enrichment and community tables | `2-05` - `2-09` |
| Community networks | `3-01` - `3-04` |

Leiden community detection is stochastic, so `python/2-02` may give slightly different communities from those reported in the paper. The partitions used in the paper (PPI + Exc.Consensus GRN, resolution 0.155; PPI + Inh.Consensus GRN, resolution 0.205) are provided in `paper_partitions/`. To reproduce the paper's results from `r/2-04` onward, copy these two files into `data/unionnw_community_detection/CPMVertexPartition/` after running `python/2-02`, replacing the files of the same name.

`r/function/modified_RandomWalkRestartMH_function.R` is a modified version of functions from RandomWalkRestartMH (Valdeolivas et al., 2019).

## Naming in the code

| Code | Paper |
|---|---|
| `StringPPI` | PPI |
| `Ex.sharedGRN`, `In.sharedGRN` (`Ex.shared`, `In.shared`) | Exc.Consensus GRN, Inh.Consensus GRN |
| `Glia` / `glia_network` | Non-neuronal (Non-neu.) |
| `NonPotential-Epilepsy genes` | All epilepsy-associated genes |
| `damaging_missense`, `ptv` | damaging missense, PTV |

## Figures and tables

Figure panels are written to `output/fig/` (RDS or PNG) and tables to `output/table/`.

| Item | Script |
|---|---|
| Fig. 1 | `1-03` (a), `1-04` (b-d), `1-10` (e) |
| Fig. 2 | `2-04` (b), `2-07` (c), `2-05` (d) |
| Fig. 3 | `3-02`, `3-04` |
| Fig. 4 | `3-01` |
| Fig. 5 | `3-03` |
| Supplementary Fig. S1 | `1-03` |
| Supplementary Fig. S2 | `1-05` |
| Supplementary Fig. S3 | `1-09` |
| Supplementary Fig. S4 | `1-10` |
| Supplementary Fig. S5 | `2-05` |
| Supplementary Fig. S6 | `3-03` |
| Supplementary Tables S3-S6 | `2-08`, `2-09` |
| Supplementary Table S10 | `3-04` |
| Supplementary Tables S11, S12 | `3-03` |

## Software

R 4.x with dplyr, tidyr, readr, readxl, stringr, purrr, tibble, data.table, igraph, rtracklayer, RandomWalkRestartMH, foreach, doParallel, umap, MASS, e1071, ggplot2, ggpubr, ggridges, ggraph, tidygraph, patchwork, colorspace, ComplexUpset, clusterProfiler, org.Hs.eg.db.

Python 3 with python-igraph, leidenalg, numpy, pandas.

The results in the paper were obtained with R 4.5.1 (RandomWalkRestartMH 1.13.1, from which `r/function/modified_RandomWalkRestartMH_function.R` was derived; igraph 2.1.4; clusterProfiler 4.16.0; org.Hs.eg.db 3.21.0; umap 0.2.10.0) and Python 3.12.0 (leidenalg 0.10.2; igraph 0.11.9; pandas 2.3.3; numpy 2.3.3). Some packages that `rtracklayer` depends on need the system library `libxml2` (for example, `libxml2-dev` on Debian/Ubuntu).
