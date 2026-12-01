# Demo data

Datasets are not tracked in git. Download them separately and place them in a
project's `input/` directory.

## NCBI GEO demo dataset (optional)

Real public dataset for a quick end-to-end run:

- GEO sample: [`GSM4257516`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4257516)
- GEO series: `GSE143353`
- Title: MCEC scRNA-seq
- Organism: Homo sapiens
- Type: 10x Genomics single-cell RNA-seq, Cell Ranger 3.0.1 against GRCh38
- File: `GSM4257516_MCEC.filtered_feature_bc_matrix.csv.gz` (~21 MB compressed, 33539 genes)

Steps:

1. Download the file from the GEO page above.
2. Create a new project in the app.
3. Copy the `.csv.gz` into the project's `input/` directory.
4. Create `input/input.tsv` with a single sample row:

```text
sample	group	counts_file
MCEC	MCEC	input/GSM4257516_MCEC.filtered_feature_bc_matrix.csv.gz
```

5. Run the `combine` step and continue the pipeline.

Note: this is a single real sample. Steps that compare groups may not apply.

## Synthetic test data

`scripts/singlecell/prepare_pbmc1k_test_data.R` generates a small synthetic
project (including the optional gene annotation base `human_genes_38.p14.csv`)
for tests and smoke runs. Nothing to download.
