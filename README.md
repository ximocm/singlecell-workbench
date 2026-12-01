# SingleCell Workbench

Java Swing/FlatLaf desktop app to manage a fixed single-cell analysis pipeline.

## Layout

```text
singlecell-workbench/
  compile.sh
  compile.bat
  run.sh
  run.bat
  pom.xml
  src/main/java/
  src/test/java/
  scripts/singlecell/
  data/
  docs/
  tests/
```

Legacy folders are kept outside the repo with a `_legacy` suffix:

- `singlecell_manager_legacy/`
- `singlecell_scripts_legacy/`

The new main path is `singlecell-workbench/`.

## Build

```bash
./compile.sh
./run.sh
mvn test
mvn compile
mvn exec:java
```

The app finds pipeline scripts in `scripts/singlecell/` relative to the Maven project root.

`./compile.sh` produces:

- `target/singlecell-workbench.jar`
- `dist/linux/` with the JAR, `run.sh`, and an app-image if `jpackage` is available
- `dist/windows/` with the JAR and `run.bat`

On Windows, `compile.bat` builds the JAR and, if `jpackage` is available, tries to create an `.exe` installer.
The native `.exe` must be built on Windows; from Linux you get the runnable JAR and the Windows wrapper.
The installer registers itself in Windows for uninstall. To upgrade, keep the same `--win-upgrade-uuid` and bump `--app-version`.

## CI and releases

Pipelines are included for GitHub and GitLab:

- GitHub Actions: `.github/workflows/release.yml`
- GitLab CI: `.gitlab-ci.yml`

On `v*` tags (e.g. `v0.1.1`) the installer version becomes `0.1.1`.
GitHub publishes a release with the Windows artifacts.
GitLab creates a release with links to the `windows_package` and `linux_package` artifacts.

The `.exe` installer requires a Windows runner with JDK 21, Maven, `jpackage`, and the WiX Toolset.

## Reproducible config

Editable template:

```text
config/pipeline-default.properties
```

The app can import/export config via `File > Import config` and `File > Export config`.

## Analysis project

The app maintains:

- `singlecell.project`
- `.singlecell-manager/params.properties`
- `.singlecell-manager/logs/<step>.log`
- `.singlecell-manager/done/<step>.done`

An `OK` state requires existing outputs and the `.done` marker. `Error` and `Cancelled` are kept from the last failure/stop.

## Count formats

Per-sample input (`counts_file` in the Input TSV):

- Delimited text: `.csv`, `.tsv`, `.txt`, or `.tab`, optionally `.gz`. The separator (tab, comma, or semicolon) is auto-detected from the header.
- Matrix Market: `.mtx` or `.mtx.gz`, with `features.tsv`/`genes.tsv` and `barcodes.tsv` sidecars (also `.gz`) discovered next to the file or set via `--features=`/`--barcodes=`.
- A 10x-style directory (`matrix.mtx(.gz)`, `features.tsv`/`genes.tsv`, `barcodes.tsv`), e.g. Cell Ranger output.

The `combine` step merges all samples into a single matrix. Output format (`combine.output_format`):

| Format | Artifact | Content |
|---|---|---|
| `mtx` (default) | `00_sce/matrix_counts/` | `matrix.mtx` + `features.tsv` + `barcodes.tsv` (10x layout, sparse) |
| `csv` | `00_sce/matrix_counts.csv` | dense CSV matrix |

The SCE created by `00_crear_sce.R` always stores `counts` as a sparse `Matrix::dgCMatrix` (the optimal default for scRNA-seq, regardless of input format). Its `--counts` accepts any input format or an extension-less stem (`00_sce/matrix_counts`) that resolves to the existing representation.

## Differential expression

The DE method is chosen by the step you run:

- `09.1_edgeR.R` (step `edger`): cell-level test with edgeR.
- `09.2_MAST.R` (step `mast`): cell-level test with MAST.
- `09.3_pseudobulk_DESeq2.R` (step `deseq2`): pseudobulk per biological sample with DESeq2. It aggregates raw counts by `--sample_var` and compares `--group_var` levels; `--subset_var`/`--subset_value` restrict the analysis to a subpopulation (if `--subset_value` is empty, all levels are iterated).

All three write `<method>_all_genes.csv` with a `logFC` column, valid as input for `gsea.diff_genes_file`.

## Added priority parameters

- `celltype.cluster_k`
- `communication.min_cells`
- `markers.pvalue_cutoff`
- `qc.run_doublet_detection`
- `qc.prefilter_min_counts`
- `dimred.pca_components`
- `gsea.run_go`
- `gsea.run_kegg`
- `gsea.showCategory`

Controls were also added for related parameters: `cluster_fun`, `cluster_dimred`, `filter_mito`, `run_pca`, `run_tsne`, `run_umap`, `scale`, `prob_type`, `database`, `markers.groups`, `gsea.ontology`, `gsea.organism`.

Remaining added parameters:

- `normalize.normalization_method`
- `normalize.plot_group_var`
- `trajectory.grouping`
- `trajectory.check_docker`
- `trajectory.output_prefix`
- `edger.min_cells_per_group`
- `edger.trend_method`
- `mast.min_cells_per_group`
- `mast.volcano_pCutoff`
- `mast.volcano_FCcutoff`
- `qc.mito_nmads`
- `qc.dblfinder_by_sample`
- `dimred.pca_selection`
- `deseq2.group_var`
- `deseq2.sample_var`
- `deseq2.subset_var`
- `deseq2.subset_value`
- `deseq2.fdr_threshold`
- `deseq2.logFC_threshold`
- `deseq2.min_cells_per_sample`
- `deseq2.min_samples_per_group`

## Data

Datasets are not tracked in git. See `data/README.md` for download instructions
(NCBI GEO demo dataset) and how to generate synthetic test data.
