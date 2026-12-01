package org.analysis.singlecell;

import org.junit.jupiter.api.Test;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.util.List;
import java.util.concurrent.TimeUnit;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

class RScriptHelpTest {
    @Test
    void priorityScriptsExposeHelpForNewArguments() throws Exception {
        assumeTrue(hasRscript(), "Rscript not found");

        assertHelp("05_celltype_identification.R", "--cluster_k=10");
        assertHelp("07_cell_cell_communication.R", "--min_cells=10");
        assertHelp("08_gene_markers.R", "--pvalue_cutoff=0.05");
        assertHelp("01_QC_and_filter.R", "--run_doublet_detection=true|false");
        assertHelp("01_QC_and_filter.R", "--prefilter_min_counts=100");
        assertHelp("04_DimReduction.R", "--pca_components=3");
        assertHelp("10_GSEA.R", "--run_go=true|false");
        assertHelp("10_GSEA.R", "--run_kegg=true|false");
        assertHelp("10_GSEA.R", "--showCategory=10");
        assertHelp("02_sce_normalization.R", "--normalization_method=deconvolution|librarySizeFactors|auto");
        assertHelp("02_sce_normalization.R", "--plot_group_var=group");
        assertHelp("06_trajectory_inference.R", "--grouping=cell_type");
        assertHelp("06_trajectory_inference.R", "--check_docker=true|false");
        assertHelp("06_trajectory_inference.R", "--output_prefix=trajectory");
        assertHelp("09.1_edgeR.R", "--min_cells_per_group=2");
        assertHelp("09.1_edgeR.R", "--trend_method=auto|none|locfit");
        assertHelp("09.2_MAST.R", "--min_cells_per_group=2");
        assertHelp("09.2_MAST.R", "--volcano_pCutoff=0.05");
        assertHelp("09.2_MAST.R", "--volcano_FCcutoff=0.5");
        assertHelp("09.3_pseudobulk_DESeq2.R", "--group_var=group");
        assertHelp("09.3_pseudobulk_DESeq2.R", "--sample_var=sample");
        assertHelp("09.3_pseudobulk_DESeq2.R", "--subset_var=");
        assertHelp("09.3_pseudobulk_DESeq2.R", "--min_cells_per_sample=10");
        assertHelp("09.3_pseudobulk_DESeq2.R", "--min_samples_per_group=2");
        assertHelp("00_procesar_cuantificacion.R", "--output_format=mtx|csv");
        assertHelp("00_crear_sce.R", "--counts=PATH");
        assertHelp("00_crear_sce.R", "--features=PATH");
        assertHelp("01_QC_and_filter.R", "--mito_nmads=3");
        assertHelp("01_QC_and_filter.R", "--dblfinder_by_sample=true|false");
        assertHelp("04_DimReduction.R", "--pca_selection=fixed|elbow");
        assertHelp("03_FeatureSelection.R", "--hvg_prop=0.2");
    }

    private static void assertHelp(String script, String expected) throws Exception {
        Path path = Path.of("scripts", "singlecell", script);
        Process process = new ProcessBuilder("Rscript", path.toString(), "--help")
            .redirectErrorStream(true)
            .start();
        assertTrue(process.waitFor(10, TimeUnit.SECONDS), script + " help timed out");
        String output = new String(process.getInputStream().readAllBytes(), StandardCharsets.UTF_8);
        assertEquals(0, process.exitValue(), output);
        assertTrue(output.contains(expected), output);
    }

    private static boolean hasRscript() throws IOException, InterruptedException {
        Process process;
        try {
            process = new ProcessBuilder("Rscript", "--version")
                .redirectErrorStream(true)
                .start();
        } catch (IOException ex) {
            return false;
        }
        boolean finished = process.waitFor(Duration.ofSeconds(5).toMillis(), TimeUnit.MILLISECONDS);
        if (finished) {
            process.getInputStream().readAllBytes();
        }
        return finished && process.exitValue() == 0;
    }
}
