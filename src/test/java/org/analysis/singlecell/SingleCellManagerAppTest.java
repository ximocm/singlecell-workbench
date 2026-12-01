package org.analysis.singlecell;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Properties;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;

class SingleCellManagerAppTest {
    @TempDir
    Path tempDir;

    @Test
    void catalogContainsExpectedFixedPipelineSteps() {
        assertEquals(15, SingleCellManagerApp.StepCatalog.STEPS.size());
        assertNotNull(SingleCellManagerApp.StepCatalog.byId("celltype"));
        assertNotNull(SingleCellManagerApp.StepCatalog.byId("communication"));
        assertNotNull(SingleCellManagerApp.StepCatalog.byId("gsea"));
    }

    @Test
    void catalogContainsPriorityTypedParameters() {
        assertParam("celltype", "cluster_k", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("communication", "min_cells", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("markers", "pvalue_cutoff", SingleCellManagerApp.ParamKind.DECIMAL);
        assertParam("qc", "run_doublet_detection", SingleCellManagerApp.ParamKind.BOOLEAN);
        assertParam("qc", "dblfinder_by_sample", SingleCellManagerApp.ParamKind.BOOLEAN);
        assertParam("qc", "mito_nmads", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("dimred", "pca_selection", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("qc", "prefilter_min_counts", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("dimred", "pca_components", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("gsea", "run_go", SingleCellManagerApp.ParamKind.BOOLEAN);
        assertParam("gsea", "run_kegg", SingleCellManagerApp.ParamKind.BOOLEAN);
        assertParam("gsea", "showCategory", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("normalize", "normalization_method", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("normalize", "plot_group_var", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("trajectory", "grouping", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("trajectory", "check_docker", SingleCellManagerApp.ParamKind.BOOLEAN);
        assertParam("trajectory", "output_prefix", SingleCellManagerApp.ParamKind.TEXT);
        assertParam("edger", "min_cells_per_group", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("edger", "trend_method", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("mast", "min_cells_per_group", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("mast", "volcano_pCutoff", SingleCellManagerApp.ParamKind.DECIMAL);
        assertParam("mast", "volcano_FCcutoff", SingleCellManagerApp.ParamKind.DECIMAL);
        assertParam("deseq2", "group_var", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("deseq2", "sample_var", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("deseq2", "subset_var", SingleCellManagerApp.ParamKind.OPTION);
        assertParam("deseq2", "min_cells_per_sample", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("deseq2", "min_samples_per_group", SingleCellManagerApp.ParamKind.INTEGER);
        assertParam("deseq2", "fdr_threshold", SingleCellManagerApp.ParamKind.DECIMAL);
        assertParam("deseq2", "logFC_threshold", SingleCellManagerApp.ParamKind.DECIMAL);
    }

    @Test
    void catalogContainsMultiFormatCountsParameters() {
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");
        SingleCellManagerApp.ParamDef outputFormat = param(combine, "output_format");
        assertEquals(SingleCellManagerApp.ParamKind.OPTION, outputFormat.kind());
        assertEquals("mtx", outputFormat.defaultValue());
        assertEquals(List.of("mtx", "csv"), outputFormat.options());
        assertEquals(false, outputFormat.editableOptions());

        SingleCellManagerApp.PipelineStep createSce = SingleCellManagerApp.StepCatalog.byId("create_sce");
        assertEquals("00_sce/matrix_counts", param(createSce, "counts").defaultValue());
    }

    @Test
    void buildCommandUsesProjectRelativeArgumentsAndDefaults() {
        SingleCellManagerApp.PipelineStep gsea = SingleCellManagerApp.StepCatalog.byId("gsea");
        Properties params = new Properties();
        params.setProperty("gsea.run_go", "false");
        params.setProperty("gsea.showCategory", "25");

        List<String> command = SingleCellManagerApp.buildCommand(
            "/usr/bin/Rscript",
            Path.of("scripts/singlecell/10_GSEA.R"),
            Path.of("/tmp/project"),
            params,
            gsea
        );

        assertEquals("/usr/bin/Rscript", command.get(0));
        assertTrue(command.contains("--project_dir=/tmp/project"));
        assertTrue(command.contains("--run_go=false"));
        assertTrue(command.contains("--showCategory=25"));
        assertTrue(command.contains("--run_kegg=true"));
    }

    @Test
    void buildCommandIncludesCombineOutputFormatByDefault() {
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");

        List<String> command = SingleCellManagerApp.buildCommand(
            "/usr/bin/Rscript",
            Path.of("scripts/singlecell/00_procesar_cuantificacion.R"),
            Path.of("/tmp/project"),
            new Properties(),
            combine
        );

        assertTrue(command.contains("--output_format=mtx"));
    }

    @Test
    void stepsFromRunsSelectedStepThroughEnd() {
        SingleCellManagerApp.PipelineStep from = SingleCellManagerApp.StepCatalog.byId("dimred");

        List<SingleCellManagerApp.PipelineStep> steps = SingleCellManagerApp.stepsFrom(from);

        assertEquals(
            List.of("dimred", "celltype", "trajectory", "communication", "markers", "edger", "mast", "deseq2", "gsea"),
            steps.stream().map(SingleCellManagerApp.PipelineStep::id).toList()
        );
    }

    @Test
    void stepsFromLastStepRunsOnlyThatStep() {
        List<SingleCellManagerApp.PipelineStep> steps =
            SingleCellManagerApp.stepsFrom(SingleCellManagerApp.StepCatalog.byId("gsea"));

        assertEquals(List.of("gsea"), steps.stream().map(SingleCellManagerApp.PipelineStep::id).toList());
    }

    @Test
    void stepsFromUnknownStepReturnsEmpty() {
        SingleCellManagerApp.PipelineStep unknown =
            new SingleCellManagerApp.PipelineStep("unknown", "unknown", "unknown.R", List.of(), List.of(), List.of());

        assertEquals(List.of(), SingleCellManagerApp.stepsFrom(unknown));
    }

    @Test
    void validationBlocksNumericRangeAndInvalidOptions() {
        SingleCellManagerApp.PipelineStep celltype = SingleCellManagerApp.StepCatalog.byId("celltype");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(celltype, param(celltype, "cluster_k"), "0", null).severity()
        );
        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(celltype, param(celltype, "cluster_fun"), "bad", null).severity()
        );
    }

    @Test
    void validationWarnsWhenOptionalGeneBaseIsEmpty() {
        SingleCellManagerApp.PipelineStep annotate = SingleCellManagerApp.StepCatalog.byId("annotate");

        assertEquals(
            SingleCellManagerApp.Severity.WARNING,
            SingleCellManagerApp.validateParam(annotate, param(annotate, "genes_ids"), "", null).severity()
        );
    }

    @Test
    void validationAcceptsEightColumnGeneBase() throws IOException {
        Files.createDirectories(tempDir.resolve("input"));
        Files.writeString(
            tempDir.resolve("input/human_genes.csv"),
            "Ensembl;Description;Start_position;End_position;Strand;Chromosome;GeneName;EntrezID\n",
            StandardCharsets.UTF_8
        );
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep annotate = SingleCellManagerApp.StepCatalog.byId("annotate");

        assertEquals(
            SingleCellManagerApp.Severity.OK,
            SingleCellManagerApp.validateParam(annotate, param(annotate, "genes_ids"), "input/human_genes.csv", state).severity()
        );
    }

    @Test
    void validationBlocksInvalidGeneBase() throws IOException {
        Files.createDirectories(tempDir.resolve("input"));
        Files.writeString(
            tempDir.resolve("input/human_genes.csv"),
            "Ensembl;GeneName\n",
            StandardCharsets.UTF_8
        );
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep annotate = SingleCellManagerApp.StepCatalog.byId("annotate");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(annotate, param(annotate, "genes_ids"), "input/human_genes.csv", state).severity()
        );
    }

    @Test
    void validationAllowsMissingFilesGeneratedBySelectedSteps() {
        SingleCellManagerApp.PipelineStep dimred = SingleCellManagerApp.StepCatalog.byId("dimred");

        assertEquals(
            SingleCellManagerApp.Severity.EXPECTED,
            SingleCellManagerApp.validateParam(
                dimred,
                param(dimred, "sce_object"),
                "03_hvg/sce_hvg.RData",
                null,
                Set.of("03_hvg/sce_hvg.RData")
            ).severity()
        );
    }

    @Test
    void validationAllowsMissingFilesInsideGeneratedOutputDirectories() {
        SingleCellManagerApp.PipelineStep gsea = SingleCellManagerApp.StepCatalog.byId("gsea");

        assertEquals(
            SingleCellManagerApp.Severity.EXPECTED,
            SingleCellManagerApp.validateParam(
                gsea,
                param(gsea, "diff_genes_file"),
                "09_deg/edgeR_cellsubtype/edgeR_all_genes.csv",
                null,
                Set.of("09_deg/edgeR_cellsubtype")
            ).severity()
        );
    }

    @Test
    void validationAcceptsMatrixCountsStemWhenCsvAlternateExists() throws IOException {
        Files.createDirectories(tempDir.resolve("00_sce"));
        Files.writeString(tempDir.resolve("00_sce/matrix_counts.csv"), "counts\n", StandardCharsets.UTF_8);
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep createSce = SingleCellManagerApp.StepCatalog.byId("create_sce");

        SingleCellManagerApp.ParamValidation validation = SingleCellManagerApp.validateParam(
            createSce,
            param(createSce, "counts"),
            "00_sce/matrix_counts",
            state
        );

        assertEquals(false, validation.severity() == SingleCellManagerApp.Severity.BLOCKER);
        assertTrue(validation.message().contains("matrix_counts.csv"));
    }

    @Test
    void validationBlocksMatrixCountsStemWhenNoAlternateExists() throws IOException {
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep createSce = SingleCellManagerApp.StepCatalog.byId("create_sce");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(createSce, param(createSce, "counts"), "00_sce/matrix_counts", state).severity()
        );
    }

    @Test
    void validationAcceptsCsvSampleSheetWithDirectoryCounts() throws IOException {
        Files.createDirectories(tempDir.resolve("input/sample1"));
        Files.writeString(
            tempDir.resolve("input/samples.csv"),
            "sample,group,counts_file\ns1,A,input/sample1\n",
            StandardCharsets.UTF_8
        );
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");

        assertEquals(
            SingleCellManagerApp.Severity.OK,
            SingleCellManagerApp.validateParam(combine, param(combine, "config"), "input/samples.csv", state).severity()
        );
    }

    @Test
    void validationBlocksCsvSampleSheetWithMissingCountsPath() throws IOException {
        Files.createDirectories(tempDir.resolve("input"));
        Files.writeString(
            tempDir.resolve("input/samples.csv"),
            "sample,group,counts_file\ns1,A,input/missing_counts\n",
            StandardCharsets.UTF_8
        );
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(combine, param(combine, "config"), "input/samples.csv", state).severity()
        );
    }

    @Test
    void movedPathReferenceUpdatesProjectRelativeFile() {
        assertEquals(
            "data/counts.csv",
            SingleCellManagerApp.movedPathReference(
                "input/counts.csv",
                Path.of("/project"),
                Path.of("/project/input/counts.csv"),
                Path.of("/project/data/counts.csv")
            )
        );
    }

    @Test
    void movedPathReferenceUpdatesFilesInsideMovedDirectory() {
        assertEquals(
            "data/raw/counts.csv",
            SingleCellManagerApp.movedPathReference(
                "input/raw/counts.csv",
                Path.of("/project"),
                Path.of("/project/input"),
                Path.of("/project/data")
            )
        );
    }

    @Test
    void outputDirectoryAloneDoesNotMarkStepOk() throws IOException {
        SingleCellManagerApp.PipelineStep gsea = SingleCellManagerApp.StepCatalog.byId("gsea");
        Files.createDirectories(tempDir.resolve("10_gsea"));

        assertEquals(false, SingleCellManagerApp.outputsExist(tempDir, gsea));
    }

    @Test
    void doneMarkerAndOutputsMarkStepOk() throws IOException {
        SingleCellManagerApp.PipelineStep gsea = SingleCellManagerApp.StepCatalog.byId("gsea");
        Files.createDirectories(tempDir.resolve("10_gsea"));
        Files.createDirectories(SingleCellManagerApp.doneMarker(tempDir, gsea).getParent());
        Files.writeString(SingleCellManagerApp.doneMarker(tempDir, gsea), "done\n", StandardCharsets.UTF_8);

        assertEquals(true, SingleCellManagerApp.outputsExist(tempDir, gsea));
    }

    @Test
    void combineOutputsHonorMatrixCountsCsvAlternate() throws IOException {
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");
        Files.createDirectories(tempDir.resolve("00_sce"));
        Files.writeString(tempDir.resolve("00_sce/matrix_counts.csv"), "counts\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_cells.csv"), "cells\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_genes.csv"), "genes\n", StandardCharsets.UTF_8);
        Files.createDirectories(SingleCellManagerApp.doneMarker(tempDir, combine).getParent());
        Files.writeString(SingleCellManagerApp.doneMarker(tempDir, combine), "done\n", StandardCharsets.UTF_8);

        assertEquals(true, SingleCellManagerApp.outputsExist(tempDir, combine));
    }

    @Test
    void combineOutputsHonorMatrixCountsDirectoryAlternate() throws IOException {
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");
        Files.createDirectories(tempDir.resolve("00_sce/matrix_counts"));
        Files.writeString(tempDir.resolve("00_sce/matrix_counts/matrix.mtx"), "%%MatrixMarket matrix coordinate\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_cells.csv"), "cells\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_genes.csv"), "genes\n", StandardCharsets.UTF_8);
        Files.createDirectories(SingleCellManagerApp.doneMarker(tempDir, combine).getParent());
        Files.writeString(SingleCellManagerApp.doneMarker(tempDir, combine), "done\n", StandardCharsets.UTF_8);

        assertEquals(true, SingleCellManagerApp.outputsExist(tempDir, combine));
    }

    @Test
    void combineOutputsFailWhenMatrixCountsAbsent() throws IOException {
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");
        Files.createDirectories(tempDir.resolve("00_sce"));
        Files.writeString(tempDir.resolve("00_sce/metadata_cells.csv"), "cells\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_genes.csv"), "genes\n", StandardCharsets.UTF_8);
        Files.createDirectories(SingleCellManagerApp.doneMarker(tempDir, combine).getParent());
        Files.writeString(SingleCellManagerApp.doneMarker(tempDir, combine), "done\n", StandardCharsets.UTF_8);

        assertEquals(false, SingleCellManagerApp.outputsExist(tempDir, combine));
    }

    @Test
    void archiveStepOutputsMovesFilesIntoDatedFolder() throws IOException {
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");
        Files.createDirectories(tempDir.resolve("00_sce"));
        Files.writeString(tempDir.resolve("00_sce/matrix_counts.csv"), "counts\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_cells.csv"), "cells\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("00_sce/metadata_genes.csv"), "genes\n", StandardCharsets.UTF_8);

        int moved = SingleCellManagerApp.archiveStepOutputs(tempDir, combine, "20260525_120000");

        assertEquals(3, moved);
        assertEquals(false, Files.exists(tempDir.resolve("00_sce/matrix_counts.csv")));
        assertEquals(true, Files.exists(tempDir.resolve("00_sce/20260525_120000/matrix_counts.csv")));
        assertEquals(true, Files.exists(tempDir.resolve("00_sce/20260525_120000/metadata_cells.csv")));
        assertEquals(true, Files.exists(tempDir.resolve("00_sce/20260525_120000/metadata_genes.csv")));
    }

    @Test
    void archiveStepOutputsKeepsPreviousArchivesInsideDirectoryOutput() throws IOException {
        SingleCellManagerApp.PipelineStep gsea = SingleCellManagerApp.StepCatalog.byId("gsea");
        Files.createDirectories(tempDir.resolve("10_gsea/20260524_010101"));
        Files.writeString(tempDir.resolve("10_gsea/result.csv"), "new\n", StandardCharsets.UTF_8);
        Files.writeString(tempDir.resolve("10_gsea/20260524_010101/result.csv"), "old\n", StandardCharsets.UTF_8);

        int moved = SingleCellManagerApp.archiveStepOutputs(tempDir, gsea, "20260525_120000");

        assertEquals(1, moved);
        assertEquals(false, Files.exists(tempDir.resolve("10_gsea/result.csv")));
        assertEquals(true, Files.exists(tempDir.resolve("10_gsea/20260525_120000/result.csv")));
        assertEquals(true, Files.exists(tempDir.resolve("10_gsea/20260524_010101/result.csv")));
    }

    @Test
    void archiveNameUsesDoneMarkerTimestamp() {
        assertEquals("20260525_120304", SingleCellManagerApp.archiveNameFromDoneMarker("2026-05-25 12:03:04\n"));
    }

    @Test
    void sshBackendBuildsQuotedRemoteRunCommand() {
        SingleCellManagerApp.SshProjectBackend backend = new SingleCellManagerApp.SshProjectBackend(
            new SingleCellManagerApp.SshConfig("server", "ana", 2222, "/data/project one", "/opt/scripts", "Rscript")
        );

        String command = backend.remoteRunCommand(
            List.of("Rscript", "/opt/scripts/01_QC_and_filter.R", "--project_dir=/data/project one", "--name=a'b"),
            Path.of("/data/project one")
        );

        assertEquals(
            "cd '/data/project one' && exec 'Rscript' '/opt/scripts/01_QC_and_filter.R' '--project_dir=/data/project one' '--name=a'\"'\"'b'",
            command
        );
    }

    @Test
    void sshBackendBuildsQuotedScpTarget() {
        SingleCellManagerApp.SshProjectBackend backend = new SingleCellManagerApp.SshProjectBackend(
            new SingleCellManagerApp.SshConfig("server", "ana", 2222, "/data/project one", "/opt/scripts", "Rscript")
        );

        assertEquals(
            "ana@server:'/data/project one/input/a'\"'\"'b.csv'",
            backend.scpTarget(Path.of("/data/project one/input/a'b.csv"))
        );
    }

    @Test
    void sshScriptDetectionChecksProjectAndUserPaths() {
        List<Path> candidates = SingleCellManagerApp.SshProjectBackend.scriptCandidates(
            Path.of("/home/ana"),
            Path.of("/data/project")
        );

        assertTrue(candidates.contains(Path.of("/data/project/scripts/singlecell")));
        assertTrue(candidates.contains(Path.of("/home/ana/singlecell-workbench/scripts/singlecell")));
    }

    @Test
    void validationBlocksSameCommunicationGroups() throws IOException {
        Files.createDirectories(tempDir.resolve(".singlecell-manager"));
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        state.params.setProperty("communication.grupo1", "A");
        state.params.setProperty("communication.grupo2", "A");

        SingleCellManagerApp.PipelineStep communication = SingleCellManagerApp.StepCatalog.byId("communication");
        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(communication, param(communication, "grupo1"), "A", state).severity()
        );
    }

    @Test
    void validationBlocksDeseq2SubsetValueWithoutSubsetVar() throws IOException {
        Files.createDirectories(tempDir.resolve(".singlecell-manager"));
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        state.params.setProperty("deseq2.subset_var", "");
        SingleCellManagerApp.PipelineStep deseq2 = SingleCellManagerApp.StepCatalog.byId("deseq2");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(deseq2, param(deseq2, "subset_value"), "B cells", state).severity()
        );
    }

    @Test
    void validationBlocksInputTsvMissingRequiredColumns() throws IOException {
        Files.createDirectories(tempDir.resolve("input"));
        Files.writeString(tempDir.resolve("input/input.tsv"), "sample\tgroup\ns1\tA\n", StandardCharsets.UTF_8);
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(combine, param(combine, "config"), "input/input.tsv", state).severity()
        );
    }

    @Test
    void validationBlocksInputTsvMissingCountsFiles() throws IOException {
        Files.createDirectories(tempDir.resolve("input"));
        Files.writeString(
            tempDir.resolve("input/input.tsv"),
            "sample\tgroup\tcounts_file\ns1\tA\tinput/missing_counts.csv\n",
            StandardCharsets.UTF_8
        );
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep combine = SingleCellManagerApp.StepCatalog.byId("combine");

        assertEquals(
            SingleCellManagerApp.Severity.BLOCKER,
            SingleCellManagerApp.validateParam(combine, param(combine, "config"), "input/input.tsv", state).severity()
        );
    }

    @Test
    void validationWarnsSingleGroupComparativeSteps() throws IOException {
        Files.createDirectories(tempDir.resolve("input"));
        Files.writeString(
            tempDir.resolve("input/input.tsv"),
            "sample\tgroup\tcounts_file\ns1\tA\tcounts.csv\n",
            StandardCharsets.UTF_8
        );
        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        SingleCellManagerApp.PipelineStep edger = SingleCellManagerApp.StepCatalog.byId("edger");

        assertEquals(
            SingleCellManagerApp.Severity.WARNING,
            SingleCellManagerApp.validateParam(edger, param(edger, "group_var"), "cell_subtype", state).severity()
        );
    }

    @Test
    void projectStateParsesSingleCellProjectAndSeedsDefaults() throws IOException {
        Files.writeString(tempDir.resolve("singlecell.project"), "step.qc.status=OK\nparam.gsea.run_go=false\n", StandardCharsets.UTF_8);
        Files.createDirectories(tempDir.resolve(".singlecell-manager"));
        Files.writeString(tempDir.resolve(".singlecell-manager/params.properties"), "gsea.run_go=false\n", StandardCharsets.UTF_8);

        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);

        assertEquals("OK", state.stepStatuses().get("qc"));
        assertEquals("false", state.params.getProperty("gsea.run_go"));
        assertEquals("true", state.params.getProperty("gsea.run_kegg"));
    }

    @Test
    void projectStateImportsAndExportsPipelineConfig() throws IOException {
        Files.createDirectories(tempDir.resolve(".singlecell-manager"));
        Path config = tempDir.resolve("pipeline-config.properties");
        Files.writeString(
            config,
            "pipeline.config.version=1\n"
                + "app.rscript=/usr/bin/Rscript\n"
                + "celltype.cluster_k=21\n"
                + "gsea.run_kegg=false\n"
                + "unknown.value=ignored\n",
            StandardCharsets.UTF_8
        );

        SingleCellManagerApp.ProjectState state = SingleCellManagerApp.ProjectState.load(tempDir);
        int imported = state.importPipelineConfig(config);

        assertEquals(3, imported);
        assertEquals("/usr/bin/Rscript", state.params.getProperty("app.rscript"));
        assertEquals("21", state.params.getProperty("celltype.cluster_k"));
        assertEquals("false", state.params.getProperty("gsea.run_kegg"));
        assertEquals(null, state.params.getProperty("unknown.value"));

        Path exported = tempDir.resolve("exported.properties");
        state.exportPipelineConfig(exported);
        String content = Files.readString(exported, StandardCharsets.UTF_8);
        assertTrue(content.contains("celltype.cluster_k=21"));
        assertTrue(content.contains("gsea.run_kegg=false"));
        assertTrue(content.contains("pipeline.config.version=1"));
    }

    @Test
    void defaultPipelineConfigTemplateContainsAllKnownKeys() throws IOException {
        Properties template = new Properties();
        try (var reader = Files.newBufferedReader(Path.of("config/pipeline-default.properties"), StandardCharsets.UTF_8)) {
            template.load(reader);
        }

        Properties defaults = SingleCellManagerApp.ProjectState.pipelineConfigProperties(new Properties());
        assertEquals(defaults.stringPropertyNames(), template.stringPropertyNames());
    }

    @Test
    void jarResourcesIncludePipelineScriptsAndConfig() throws IOException {
        ClassLoader loader = SingleCellManagerApp.class.getClassLoader();
        try (
            var script = loader.getResourceAsStream("scripts/singlecell/run_singlecell_pipeline.R");
            var config = loader.getResourceAsStream("config/pipeline-default.properties")
        ) {
            assertNotNull(script);
            assertNotNull(config);
        }
    }

    private static void assertParam(String stepId, String key, SingleCellManagerApp.ParamKind kind) {
        SingleCellManagerApp.ParamDef param = param(SingleCellManagerApp.StepCatalog.byId(stepId), key);
        assertEquals(kind, param.kind());
        assertTrue(param.tooltip() != null && !param.tooltip().isBlank());
    }

    private static SingleCellManagerApp.ParamDef param(SingleCellManagerApp.PipelineStep step, String key) {
        return step.params().stream()
            .filter(param -> param.key().equals(key))
            .findFirst()
            .orElseThrow();
    }
}
