# Manual

## Basic usage

1. Run `mvn exec:java`.
2. Create or open a project folder.
3. Add the input TSV and count files under `input/`.
4. Select a step.
5. Adjust parameters.
6. Press `Play`.

## Input TSV

Required columns:

```text
sample	group	counts_file
```

The sample sheet can be `.tsv`, `.csv`, or `.txt`; the separator (tab, comma, or semicolon) is auto-detected from the header.

`counts_file` can be an absolute path or relative to the project, and may point to:

- a delimited text file: `.csv`, `.tsv`, `.txt`, or `.tab`, optionally `.gz`
- a `.mtx` or `.mtx.gz` (Matrix Market) with `features.tsv`/`genes.tsv` and `barcodes.tsv` sidecars next to the file
- a 10x-style directory (`matrix.mtx(.gz)`, `features.tsv`/`genes.tsv`, `barcodes.tsv`), e.g. Cell Ranger output

The default name is `input.tsv`, but it is not required. Any `.tsv`, `.csv`, or `.txt` with those columns works. If you add it via `File > Add files`, the app selects it automatically as the `Input TSV`.

## Count formats

The `combine` step merges the samples and writes `00_sce/matrix_counts` in the format chosen with `combine.output_format`:

- `mtx` (default, sparse): directory `00_sce/matrix_counts/` with `matrix.mtx`, `features.tsv`, and `barcodes.tsv` (10x layout).
- `csv` (dense): file `00_sce/matrix_counts.csv`.

The SCE always stores `counts` as a sparse `Matrix::dgCMatrix` (optimal default format). `00_crear_sce.R --counts` accepts any input format or an extension-less stem (`00_sce/matrix_counts`) that resolves to the existing representation.

## Visual outputs (PNG)

Each intermediate step writes PNGs into its output folder to review data handling and group/sample treatment:

- `01_qc/`: `library_size.png`, `nFeatures.png`, `ratio_mt.png` (per-sample metrics, colored by group), `cells_per_sample.png`, `doublets_per_sample.png`, and `library_size_filter.png`, `nFeatures_filter.png`, `ratio_mt_filter.png` (keep/discard decisions per sample, with threshold lines).
- `02_normalization/`: `before_normalization.png`, `after_normalization.png`, and `size_factors.png` (size factors per sample).
- `03_hvg/`: `hvg_variance_model.png` (variance model with technical trend and highlighted HVGs).
- `04_dimred/`: `pca_variance_explained.png` (explained and cumulative variance with elbow point), `pca_2components.png`, `pca_3components.png`, `tSNE.png`, `UMAP.png` colored by `--groups`, and `*_sample.png` variants colored by sample.

Built-in validations from the reference material:

- `00_crear_sce.R` checks identifier correspondence between the count matrix and the gene/cell metadata.
- `01_QC_and_filter.R`: mitochondrial-ratio outliers per sample (`--mito_nmads`, MADs) and doublet detection per sample (`--dblfinder_by_sample`).
- `03_FeatureSelection.R` validates the `--hvg_prop` range (0, 1].
- `04_DimReduction.R`: `--pca_selection=fixed|elbow` truncates PCs by `--pca_components` or by the elbow point.

## Validation

Parameters show a status indicator:

- Green: OK.
- Orange: warning.
- Red: blocker.

Implemented blockers:

- required file missing
- numeric value out of range
- invalid option
- invalid boolean
- `communication.grupo1 == communication.grupo2`
- `gsea.minGSSize > gsea.maxGSSize`
- dependency without output and not selected
- Input TSV missing required columns

Implemented warnings:

- auto-adjust of `dimred.perp`
- auto-adjust of `dimred.n_neig`
- empty `communication.grupo1/grupo2` when they can be auto-detected
- dataset with a single sample/group in comparative steps, if inferable from the Input TSV
- CellDex without a local cache
- generic DEG for GSEA
- optional gene annotation base

## R scripts

Scripts take `--param=value` arguments.

Examples:

```bash
Rscript scripts/singlecell/05_celltype_identification.R --help
Rscript scripts/singlecell/05_celltype_identification.R --project_dir=/path/to/project --cluster_k=15
Rscript scripts/singlecell/10_GSEA.R --project_dir=/path/to/project --run_go=true --run_kegg=false --showCategory=20
Rscript scripts/singlecell/02_sce_normalization.R --project_dir=/path/to/project --normalization_method=auto
Rscript scripts/singlecell/09.1_edgeR.R --project_dir=/path/to/project --min_cells_per_group=3 --trend_method=none
Rscript scripts/singlecell/09.3_pseudobulk_DESeq2.R --project_dir=/path/to/project --group_var=group --sample_var=sample --subset_var=cell_type
Rscript scripts/singlecell/00_procesar_cuantificacion.R --project_dir=/path/to/project --input=input/input.tsv --output_format=mtx
Rscript scripts/singlecell/00_crear_sce.R --project_dir=/path/to/project --counts=00_sce/matrix_counts
Rscript scripts/singlecell/04_DimReduction.R --project_dir=/path/to/project --pca_selection=elbow
```

Outputs keep the `00_sce` to `10_gsea` folder layout.

## Reproducible config

Use `File > Export config` to save all current parameters into a `.properties` file.

Use `File > Import config` to apply an edited config to another project.

Base template:

```text
config/pipeline-default.properties
```

Paths inside the config can be relative to the project.
