package org.analysis.singlecell;

import com.formdev.flatlaf.FlatClientProperties;
import com.formdev.flatlaf.FlatLightLaf;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import javax.swing.event.ListSelectionEvent;
import javax.swing.event.TableModelEvent;
import javax.swing.table.AbstractTableModel;
import javax.swing.table.DefaultTableCellRenderer;
import javax.swing.tree.DefaultMutableTreeNode;
import javax.swing.tree.DefaultTreeCellRenderer;
import javax.swing.tree.DefaultTreeModel;
import javax.swing.tree.TreePath;
import java.awt.*;
import java.awt.datatransfer.DataFlavor;
import java.awt.datatransfer.Transferable;
import java.awt.datatransfer.UnsupportedFlavorException;
import java.awt.event.ActionEvent;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Properties;
import java.util.Set;
import java.util.TreeSet;
import java.util.function.Consumer;

public class SingleCellManagerApp {
    private static final DateTimeFormatter TS = DateTimeFormatter.ofPattern("yyyy-MM-dd HH:mm:ss");
    private static final DateTimeFormatter PROJECT_TS = DateTimeFormatter.ISO_LOCAL_DATE_TIME;
    private static final DateTimeFormatter ARCHIVE_TS = DateTimeFormatter.ofPattern("yyyyMMdd_HHmmss");
    private static final String PROJECT_META_DIR = ".singlecell-manager";
    private static final String PARAMS_FILE = "params.properties";
    private static final String PROJECT_FILE = "singlecell.project";
    private static final String DEFAULT_INPUT_TSV = "input/input.tsv";
    private static final String LEGACY_DEFAULT_INPUT_TSV = "input/samples.tsv";
    private static final long LARGE_FILE_WARNING_BYTES = 300L * 1024L * 1024L;
    private static final long PREVIEW_DIRECT_BYTES = 5L * 1024L * 1024L;
    private static final long PREVIEW_CONFIRM_BYTES = 50L * 1024L * 1024L;
    private static final int PREVIEW_MAX_LINES = 1000;
    private static final String BUNDLED_SCRIPT_RESOURCE_DIR = "scripts/singlecell";
    private static final List<String> BUNDLED_SCRIPT_FILES = List.of(
        "00_crear_sce.R",
        "00_procesar_cuantificacion.R",
        "00_setup_directories.R",
        "01_QC_and_filter.R",
        "02_sce_normalization.R",
        "03_FeatureSelection.R",
        "04_DimReduction.R",
        "05_celltype_identification.R",
        "06_trajectory_inference.R",
        "07_cell_cell_communication.R",
        "07_visualize_communication.R",
        "08_gene_markers.R",
        "09.1_edgeR.R",
        "09.2_MAST.R",
        "09.3_pseudobulk_DESeq2.R",
        "10_GSEA.R",
        "anotar_genes.R",
        "check_r_environment.R",
        "install_extra_r_packages.R",
        "pipeline_utils.R",
        "prepare_pbmc1k_test_data.R",
        "run_singlecell_pipeline.R",
        "singlecell_environment.yml"
    );
    private static final List<String> BASE_DIRS = List.of(
        "input",
        "00_sce",
        "01_qc",
        "02_normalization",
        "03_hvg",
        "04_dimred",
        "05_celltype",
        "06_trajectory",
        "07_communication",
        "08_markers",
        "09_deg",
        "10_gsea"
    );

    private final JFrame frame = new JFrame("SingleCell Manager");
    private final StepTableModel stepTableModel = new StepTableModel();
    private final JTable stepTable = new JTable(stepTableModel);
    private final JTree projectTree = new JTree(new DefaultMutableTreeNode("Sin proyecto"));
    private final JPanel paramsPanel = new JPanel(new GridBagLayout());
    private final JTabbedPane tabs = new JTabbedPane();
    private final JTextArea logArea = new JTextArea();
    private final JTextField rscriptField = new JTextField(detectRscript(), 34);
    private final JLabel connectionLabel = new JLabel("Local");
    private final JLabel remoteWarningLabel = new JLabel(" ");
    private JButton stopButton;
    private final Map<String, JComponent> currentFields = new LinkedHashMap<>();
    private final Path scriptsDir;

    private ProjectState project;
    private PipelineStep renderedStep;
    private Set<String> currentScheduledOutputs = Set.of();
    private int lastCheckboxRow = -1;
    private volatile Process currentProcess;
    private volatile boolean cancelRequested;
    private volatile boolean executionRunning;
    private volatile boolean suppressRInfoBlock;

    public static void main(String[] args) {
        setupLookAndFeel();
        SwingUtilities.invokeLater(() -> new SingleCellManagerApp(detectScriptsDir()).show());
    }

    private SingleCellManagerApp(Path scriptsDir) {
        this.scriptsDir = scriptsDir;
        buildUi();
    }

    private static Path detectScriptsDir() {
        Path cwd = Path.of(System.getProperty("user.dir")).toAbsolutePath().normalize();
        List<Path> candidates = List.of(
            cwd.resolve("scripts/singlecell"),
            cwd.resolve("singlecell_scripts"),
            cwd.resolve("../scripts/singlecell").normalize(),
            cwd.resolve("../singlecell_scripts").normalize(),
            cwd.resolve("../../singlecell_scripts").normalize()
        );
        for (Path candidate : candidates) {
            if (Files.isDirectory(candidate)) {
                return candidate;
            }
        }
        Path bundledScripts = extractBundledScriptsDir();
        if (bundledScripts != null) {
            return bundledScripts;
        }
        return cwd.resolve("singlecell_scripts");
    }

    private static Path extractBundledScriptsDir() {
        Path target = Path.of(System.getProperty("user.home", "."), ".singlecell-workbench", "scripts", "singlecell");
        boolean extracted = false;
        try {
            Files.createDirectories(target);
            ClassLoader loader = SingleCellManagerApp.class.getClassLoader();
            for (String file : BUNDLED_SCRIPT_FILES) {
                String resource = BUNDLED_SCRIPT_RESOURCE_DIR + "/" + file;
                try (InputStream input = loader.getResourceAsStream(resource)) {
                    if (input == null) {
                        continue;
                    }
                    Files.copy(input, target.resolve(file), StandardCopyOption.REPLACE_EXISTING);
                    extracted = true;
                }
            }
        } catch (IOException ex) {
            return null;
        }
        return extracted ? target : null;
    }

    private static String detectRscript() {
        List<Path> candidates = List.of(
            Path.of(System.getProperty("user.home"), "miniforge3/envs/singlecell-pipeline/bin/Rscript"),
            Path.of(System.getProperty("user.home"), "miniconda3/envs/singlecell-pipeline/bin/Rscript"),
            Path.of("/usr/bin/Rscript"),
            Path.of("/usr/local/bin/Rscript")
        );
        for (Path candidate : candidates) {
            if (Files.isRegularFile(candidate)) {
                return candidate.toString();
            }
        }
        return "Rscript";
    }

    private static void setupLookAndFeel() {
        FlatLightLaf.setup();
        UIManager.put("Button.arc", 6);
        UIManager.put("Component.arc", 6);
        UIManager.put("TextComponent.arc", 6);
        UIManager.put("Table.showHorizontalLines", true);
        UIManager.put("Table.showVerticalLines", false);
        ToolTipManager.sharedInstance().setInitialDelay(250);
        ToolTipManager.sharedInstance().setDismissDelay(8000);
    }

    private void show() {
        frame.setSize(1280, 760);
        frame.setLocationRelativeTo(null);
        frame.setVisible(true);
        appendLog("Scripts R: " + scriptsDir);
    }

    private void buildUi() {
        frame.setDefaultCloseOperation(WindowConstants.EXIT_ON_CLOSE);
        frame.setJMenuBar(buildMenu());
        projectTree.addMouseListener(new ProjectTreeMouseHandler());
        projectTree.setCellRenderer(new ProjectTreeCellRenderer());

        stepTable.setSelectionMode(ListSelectionModel.SINGLE_SELECTION);
        stepTable.getColumnModel().getColumn(0).setPreferredWidth(45);
        stepTable.getColumnModel().getColumn(1).setPreferredWidth(42);
        stepTable.getColumnModel().getColumn(2).setPreferredWidth(80);
        stepTable.getColumnModel().getColumn(3).setPreferredWidth(260);
        stepTable.getColumnModel().getColumn(4).setPreferredWidth(120);
        stepTable.getSelectionModel().addListSelectionListener(this::onStepSelected);
        stepTableModel.addTableModelListener(this::onStepTableChanged);
        stepTable.addMouseListener(new StepTableMouseHandler());
        stepTable.setRowHeight(30);
        stepTable.setAutoCreateRowSorter(false);
        stepTable.setRowSelectionInterval(0, 0);
        stepTable.setDefaultRenderer(String.class, new StatusTableRenderer());
        stepTable.getColumnModel().getColumn(1).setCellRenderer(new ValidationTableRenderer());

        logArea.setEditable(false);
        logArea.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
        logArea.setBackground(new Color(30, 31, 34));
        logArea.setForeground(new Color(222, 226, 230));
        logArea.setCaretColor(new Color(222, 226, 230));

        JPanel right = new JPanel(new BorderLayout());
        right.setBorder(new EmptyBorder(8, 8, 8, 8));
        JLabel paramsTitle = new JLabel("Parametros");
        paramsTitle.setFont(paramsTitle.getFont().deriveFont(Font.BOLD, 14f));
        right.add(paramsTitle, BorderLayout.NORTH);
        right.add(new JScrollPane(paramsPanel), BorderLayout.CENTER);

        JPanel pipelinePanel = new JPanel(new BorderLayout(8, 8));
        pipelinePanel.setBorder(new EmptyBorder(8, 8, 8, 8));
        pipelinePanel.add(new JScrollPane(stepTable), BorderLayout.CENTER);
        pipelinePanel.add(new JScrollPane(logArea), BorderLayout.SOUTH);
        pipelinePanel.getComponent(1).setPreferredSize(new Dimension(100, 180));

        tabs.addTab("Pipeline", pipelinePanel);

        JSplitPane mainSplit = new JSplitPane(JSplitPane.HORIZONTAL_SPLIT, tabs, right);
        mainSplit.setResizeWeight(0.66);

        JPanel left = new JPanel(new BorderLayout());
        left.setBorder(new EmptyBorder(8, 8, 8, 0));
        JPanel leftHeader = new JPanel(new GridLayout(0, 1, 0, 2));
        JLabel treeTitle = new JLabel("Proyecto");
        treeTitle.setFont(treeTitle.getFont().deriveFont(Font.BOLD, 14f));
        connectionLabel.setFont(connectionLabel.getFont().deriveFont(Font.BOLD, 12f));
        remoteWarningLabel.setForeground(new Color(180, 83, 9));
        remoteWarningLabel.setFont(remoteWarningLabel.getFont().deriveFont(Font.BOLD, 12f));
        leftHeader.add(treeTitle);
        leftHeader.add(connectionLabel);
        leftHeader.add(remoteWarningLabel);
        left.add(leftHeader, BorderLayout.NORTH);
        left.add(new JScrollPane(projectTree), BorderLayout.CENTER);

        JSplitPane rootSplit = new JSplitPane(JSplitPane.HORIZONTAL_SPLIT, left, mainSplit);
        rootSplit.setResizeWeight(0.24);

        frame.add(rootSplit, BorderLayout.CENTER);
        renderParams(StepCatalog.STEPS.get(0));
    }

    private JMenuBar buildMenu() {
        JMenuBar menuBar = new JMenuBar();
        JMenu file = new JMenu("Archivo");
        file.add(menuItem("Nuevo proyecto", this::newProject));
        file.add(menuItem("Abrir proyecto", this::openProject));
        file.add(menuItem("Abrir proyecto SSH", this::openSshProject));
        file.add(menuItem("Anadir archivos", this::addFiles));
        file.add(menuItem("Importar config", this::importConfig));
        file.add(menuItem("Exportar config", this::exportConfig));
        file.add(menuItem("Refrescar", this::refreshProjectTree));
        file.addSeparator();
        file.add(menuItem("Salir", event -> frame.dispose()));
        menuBar.add(file);

        JMenu run = new JMenu("Analisis");
        run.add(menuItem("Play", this::runSelectedSteps));
        run.add(menuItem("Marcar como pendiente", this::resetSelectedExecutions));
        run.add(menuItem("Guardar parametros", event -> saveCurrentParams()));
        menuBar.add(run);

        menuBar.add(Box.createHorizontalGlue());
        JButton play = button("Play", this::runSelectedSteps);
        play.putClientProperty(FlatClientProperties.BUTTON_TYPE, "default");
        menuBar.add(play);
        JButton runFrom = button("Run from", this::runFromSelectedStep);
        runFrom.setToolTipText("Ejecuta la pipeline desde el paso seleccionado hasta el final.");
        menuBar.add(runFrom);
        stopButton = button("Stop", this::stopExecution);
        stopButton.putClientProperty(FlatClientProperties.BUTTON_TYPE, "borderless");
        menuBar.add(stopButton);
        menuBar.add(new JLabel(" Rscript "));
        rscriptField.setMaximumSize(new Dimension(360, 28));
        menuBar.add(rscriptField);
        menuBar.add(button("...", this::pickRscript));
        return menuBar;
    }

    private JButton button(String text, java.awt.event.ActionListener listener) {
        JButton button = new JButton(text);
        button.addActionListener(listener);
        button.setFocusable(false);
        return button;
    }

    private JMenuItem menuItem(String text, java.awt.event.ActionListener listener) {
        JMenuItem item = new JMenuItem(text);
        item.addActionListener(listener);
        return item;
    }

    private void newProject(ActionEvent event) {
        JFileChooser chooser = new JFileChooser();
        chooser.setFileSelectionMode(JFileChooser.DIRECTORIES_ONLY);
        chooser.setDialogTitle("Crear o elegir carpeta de proyecto");
        if (chooser.showSaveDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }

        Path root = chooser.getSelectedFile().toPath().toAbsolutePath().normalize();
        try {
            Files.createDirectories(root);
            openProject(root);
            appendLog("Proyecto creado: " + root);
        } catch (IOException ex) {
            showError("No se pudo crear el proyecto", ex);
        }
    }

    private void openProject(ActionEvent event) {
        JFileChooser chooser = new JFileChooser();
        chooser.setFileSelectionMode(JFileChooser.DIRECTORIES_ONLY);
        chooser.setDialogTitle("Abrir proyecto");
        if (chooser.showOpenDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        openProject(chooser.getSelectedFile().toPath().toAbsolutePath().normalize());
    }

    private void openProject(Path root) {
        openProject(root, new LocalProjectBackend(), "Proyecto abierto");
    }

    private void openProject(Path root, ProjectBackend backend, String logPrefix) {
        try {
            backend.createDirectories(root.resolve(PROJECT_META_DIR));
            project = ProjectState.load(root, backend);
            autoSelectInputConfig();
            rscriptField.setText(project.params.getProperty("app.rscript", detectRscript()));
            frame.setTitle("SingleCell Manager - " + backend.label(root));
            stepTableModel.resetStatuses();
            stepTableModel.applyStatuses(project.stepStatuses());
            refreshProjectTree();
            inferStepStatuses();
            refreshStepValidations();
            project.refreshSnapshot(stepTableModel.statusByStep());
            renderParams(selectedStep());
            updateConnectionStatus("");
            appendLog(logPrefix + ": " + backend.label(root));
        } catch (IOException ex) {
            showError("No se pudo abrir el proyecto", ex);
        }
    }

    private void updateConnectionStatus(String warning) {
        if (project != null && project.backend.isRemote()) {
            connectionLabel.setText("SSH: " + project.backend.label(project.root));
        } else {
            connectionLabel.setText("Local");
        }
        remoteWarningLabel.setText(warning == null || warning.isBlank() ? " " : "Aviso: " + warning);
    }

    private void openSshProject(ActionEvent event) {
        JPanel panel = new JPanel(new GridLayout(0, 2, 6, 6));
        JTextField host = new JTextField(project == null ? "" : project.params.getProperty("ssh.host", ""));
        JTextField user = new JTextField(project == null ? "" : project.params.getProperty("ssh.user", ""));
        JTextField port = new JTextField(project == null ? "22" : project.params.getProperty("ssh.port", "22"));
        panel.add(new JLabel("Host"));
        panel.add(host);
        panel.add(new JLabel("Usuario"));
        panel.add(user);
        panel.add(new JLabel("Puerto"));
        panel.add(port);

        int result = JOptionPane.showConfirmDialog(frame, panel, "Conectar por SSH", JOptionPane.OK_CANCEL_OPTION, JOptionPane.PLAIN_MESSAGE);
        if (result != JOptionPane.OK_OPTION) {
            return;
        }

        try {
            SshConfig initialConfig = new SshConfig(
                host.getText().trim(),
                user.getText().trim(),
                parseInt(port.getText(), 22),
                "",
                "",
                ""
            );
            if (initialConfig.host().isBlank()) {
                appendLog("SSH requiere host.");
                return;
            }
            SshProjectBackend initialBackend = new SshProjectBackend(initialConfig);
            Path root = chooseRemoteProjectRoot(initialBackend);
            if (root == null) {
                return;
            }

            String remoteRscript = initialBackend.detectRscript();
            String remoteScripts = initialBackend.detectScriptsDir(root);
            SshConfig config = new SshConfig(
                initialConfig.host(),
                initialConfig.user(),
                initialConfig.port(),
                root.toString(),
                remoteScripts,
                remoteRscript
            );
            SshProjectBackend backend = new SshProjectBackend(config);
            openProject(root, backend, "Proyecto SSH abierto");
            project.params.setProperty("ssh.host", config.host());
            project.params.setProperty("ssh.user", config.user());
            project.params.setProperty("ssh.port", String.valueOf(config.port()));
            project.params.setProperty("ssh.project_root", config.remoteRoot());
            project.params.setProperty("ssh.scripts_dir", config.remoteScripts());
            project.params.setProperty("ssh.rscript", config.remoteRscript());
            rscriptField.setText(config.remoteRscript());
            project.save();
            String warning = remoteWarning(config);
            updateConnectionStatus(warning);
            if (!warning.isBlank()) {
                appendLog("Aviso SSH: " + warning);
            }
        } catch (IOException ex) {
            showError("No se pudo abrir proyecto SSH", ex);
        }
    }

    private Path chooseRemoteProjectRoot(SshProjectBackend backend) throws IOException {
        Path start = backend.homeDirectory();
        RemoteDirectoryChooser chooser = new RemoteDirectoryChooser(backend, start);
        return chooser.show(frame);
    }

    private String remoteWarning(SshConfig config) {
        List<String> warnings = new ArrayList<>();
        if (config.remoteRscript().isBlank()) {
            warnings.add("Rscript remoto no encontrado");
        }
        if (config.remoteScripts().isBlank()) {
            warnings.add("scripts R remotos no encontrados");
        }
        return String.join("; ", warnings);
    }

    private void addFiles(ActionEvent event) {
        if (!requireProject()) {
            return;
        }

        JFileChooser chooser = new JFileChooser();
        chooser.setMultiSelectionEnabled(true);
        chooser.setDialogTitle("Anadir archivos al proyecto");
        if (chooser.showOpenDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }

        Path inputDir = project.root.resolve("input");
        try {
            project.backend.createDirectories(inputDir);
            Path detectedConfig = null;
            for (java.io.File file : chooser.getSelectedFiles()) {
                Path source = file.toPath();
                Path target = inputDir.resolve(source.getFileName());
                project.backend.copyFromLocal(source, target);
                appendLog("Archivo anadido: input/" + target.getFileName());
                if (detectedConfig == null && project.backend.isInputTsv(target)) {
                    detectedConfig = target;
                }
            }
            if (detectedConfig != null) {
                selectCombineConfig(detectedConfig);
            }
            refreshAfterProjectFilesChanged();
        } catch (IOException ex) {
            showError("No se pudieron anadir archivos", ex);
        }
    }

    private void importConfig(ActionEvent event) {
        if (!requireProject()) {
            return;
        }
        JFileChooser chooser = new JFileChooser(project.root.toFile());
        chooser.setDialogTitle("Importar config de pipeline");
        if (chooser.showOpenDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        try {
            int imported = project.importPipelineConfig(chooser.getSelectedFile().toPath());
            rscriptField.setText(project.params.getProperty("app.rscript", rscriptField.getText().trim()));
            project.save();
            project.refreshSnapshot(stepTableModel.statusByStep());
            renderParams(selectedStep());
            appendLog("Config importada: " + imported + " parametros.");
        } catch (IOException ex) {
            showError("No se pudo importar config", ex);
        }
    }

    private void exportConfig(ActionEvent event) {
        if (!requireProject()) {
            return;
        }
        saveCurrentParams();
        JFileChooser chooser = new JFileChooser(project.root.toFile());
        chooser.setDialogTitle("Exportar config de pipeline");
        chooser.setSelectedFile(new File("pipeline-config.properties"));
        if (chooser.showSaveDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        try {
            project.exportPipelineConfig(chooser.getSelectedFile().toPath());
            appendLog("Config exportada: " + chooser.getSelectedFile());
        } catch (IOException ex) {
            showError("No se pudo exportar config", ex);
        }
    }

    private void selectCombineConfig(Path config) throws IOException {
        String relative = project.root.relativize(config).toString();
        String current = project.params.getProperty("combine.config", DEFAULT_INPUT_TSV);
        if (DEFAULT_INPUT_TSV.equals(current) || LEGACY_DEFAULT_INPUT_TSV.equals(current) || !project.backend.exists(project.root.resolve(current).normalize())) {
            project.params.setProperty("combine.config", relative);
            project.save();
            appendLog("Input seleccionado: " + relative);
        }
    }

    private void autoSelectInputConfig() throws IOException {
        String current = project.params.getProperty("combine.config", DEFAULT_INPUT_TSV);
        if (project.backend.exists(project.root.resolve(current).normalize())) {
            return;
        }
        Path inputDir = project.root.resolve("input");
        if (!project.backend.isDirectory(inputDir)) {
            return;
        }
        for (ProjectFileInfo child : project.backend.list(inputDir)) {
            Path candidate = child.path();
            if (hasInputSheetExtension(candidate.getFileName().toString()) && project.backend.isInputTsv(candidate)) {
                selectCombineConfig(candidate);
                return;
            }
        }
    }

    private void runSelectedSteps(ActionEvent event) {
        if (!requireProject()) {
            return;
        }
        saveCurrentParams();
        runSteps(stepTableModel.stepsToRun(selectedStep()));
    }

    private void runFromSelectedStep(ActionEvent event) {
        if (!requireProject() || executionRunning) {
            return;
        }
        PipelineStep active = selectedStep();
        if (active == null) {
            JOptionPane.showMessageDialog(frame, "Selecciona un paso en la tabla.", "Run from", JOptionPane.WARNING_MESSAGE);
            return;
        }
        saveCurrentParams();
        runSteps(stepsFrom(active));
    }

    static List<PipelineStep> stepsFrom(PipelineStep activeStep) {
        int from = StepCatalog.STEPS.indexOf(activeStep);
        if (from < 0) {
            return List.of();
        }
        return List.copyOf(StepCatalog.STEPS.subList(from, StepCatalog.STEPS.size()));
    }

    private void runSteps(List<PipelineStep> requested) {
        List<PipelineStep> selected = confirmOverwriteExistingOutputs(requested);
        if (selected == null) {
            appendLog("Ejecucion cancelada.");
            return;
        }
        if (selected.isEmpty()) {
            appendLog("No hay pasos para ejecutar.");
            return;
        }
        Set<String> scheduledOutputs = scheduledOutputsFor(selected);
        List<String> validationErrors = validateSteps(selected);
        if (!validationErrors.isEmpty()) {
            refreshStepValidations(scheduledOutputs);
            showValidationErrors(validationErrors);
            return;
        }
        final List<PipelineStep> stepsToExecute = List.copyOf(selected);
        tabs.setSelectedIndex(0);
        cancelRequested = false;
        executionRunning = true;
        currentScheduledOutputs = scheduledOutputs;
        refreshStepValidations(currentScheduledOutputs);
        stepTableModel.setRunSelectionEnabled(false);
        for (PipelineStep step : stepsToExecute) {
            int row = StepCatalog.STEPS.indexOf(step);
            stepTableModel.setStatus(row, "Programado");
            project.setStepStatus(step.id, "Programado");
        }

        setControlsEnabled(false);
        SwingWorker<Void, String> worker = new SwingWorker<>() {
            @Override
            protected Void doInBackground() throws Exception {
                for (PipelineStep step : stepsToExecute) {
                    if (cancelRequested) {
                        break;
                    }
                    int row = StepCatalog.STEPS.indexOf(step);
                    stepTableModel.setStatus(row, "Ejecutando");
                    project.setStepStatus(step.id, "Ejecutando");
                    publish("[" + now() + "] START " + step.id);
                    int exit = runStep(step, this::publish);
                    if (cancelRequested) {
                        stepTableModel.setStatus(row, "Cancelado");
                        project.setStepStatus(step.id, "Cancelado");
                        throw new InterruptedException("Ejecucion cancelada");
                    }
                    if (exit != 0) {
                        stepTableModel.setStatus(row, "Error " + exit);
                        project.setStepStatus(step.id, "Error " + exit);
                        throw new IOException("Fallo el paso " + step.label + " con codigo " + exit);
                    }
                    markStepDone(step);
                    stepTableModel.setStatus(row, "OK");
                    project.setStepStatus(step.id, "OK");
                    publish("[" + now() + "] END " + step.id);
                }
                return null;
            }

            @Override
            protected void process(List<String> chunks) {
                for (String line : chunks) {
                    appendLog(line);
                }
            }

            @Override
            protected void done() {
                executionRunning = false;
                currentScheduledOutputs = Set.of();
                setControlsEnabled(true);
                clearProgrammedStatuses();
                try {
                    refreshAfterProjectFilesChanged();
                } catch (IOException ioEx) {
                    appendLog("No se pudo refrescar proyecto: " + ioEx.getMessage());
                }
                try {
                    get();
                    project.refreshSnapshot(stepTableModel.statusByStep());
                    appendLog("Analisis terminado.");
                } catch (Exception ex) {
                    try {
                        project.refreshSnapshot(stepTableModel.statusByStep());
                    } catch (IOException ioEx) {
                        appendLog("No se pudo actualizar " + PROJECT_FILE + ": " + ioEx.getMessage());
                    }
                    appendLog("Analisis detenido: " + rootCauseMessage(ex));
                }
            }
        };
        worker.execute();
    }

    private List<PipelineStep> confirmOverwriteExistingOutputs(List<PipelineStep> steps) {
        List<PipelineStep> runnable = new ArrayList<>();
        OverwriteChoice applyToAll = null;

        for (PipelineStep step : steps) {
            if (!outputsExist(step)) {
                runnable.add(step);
                continue;
            }

            OverwriteChoice choice = applyToAll;
            if (choice == null) {
                OverwriteAnswer answer = askOverwriteStep(step);
                choice = answer.choice();
                if (answer.applyToAll() && choice != OverwriteChoice.CANCEL) {
                    applyToAll = choice;
                }
            }

            if (choice == OverwriteChoice.CANCEL) {
                return null;
            }
            if (choice == OverwriteChoice.YES) {
                runnable.add(step);
            } else {
                appendLog("Saltado: " + step.id + " ya estaba hecho.");
            }
        }

        return runnable;
    }

    private OverwriteAnswer askOverwriteStep(PipelineStep step) {
        JCheckBox applyToAll = new JCheckBox("Aplicar a todos los siguientes");
        JPanel panel = new JPanel(new BorderLayout(0, 8));
        panel.add(new JLabel("<html>El paso <b>" + step.label + "</b> ya esta hecho.<br>Archivar salidas anteriores y ejecutar otra vez?</html>"), BorderLayout.CENTER);
        panel.add(applyToAll, BorderLayout.SOUTH);

        Object[] options = {"Si", "No", "Cancelar"};
        int selected = JOptionPane.showOptionDialog(
            frame,
            panel,
            "Sobrescribir salidas",
            JOptionPane.DEFAULT_OPTION,
            JOptionPane.WARNING_MESSAGE,
            null,
            options,
            options[0]
        );

        OverwriteChoice choice = switch (selected) {
            case 0 -> OverwriteChoice.YES;
            case 1 -> OverwriteChoice.NO;
            default -> OverwriteChoice.CANCEL;
        };
        return new OverwriteAnswer(choice, applyToAll.isSelected());
    }

    private int runStep(PipelineStep step, java.util.function.Consumer<String> output) throws IOException, InterruptedException {
        Path logDir = project.root.resolve(PROJECT_META_DIR).resolve("logs");
        project.backend.createDirectories(logDir);
        Path stepLog = logDir.resolve(step.id + ".log");
        int archived = project.backend.archiveStepOutputs(project.root, step, archiveNameFor(step));
        if (archived > 0) {
            output.accept("Archivadas salidas anteriores de " + step.id + ": " + archived);
        }
        project.backend.deleteIfExists(doneMarker(step));

        List<String> command = buildCommand(rscriptCommand(), scriptPath(step), project.root, project.params, step);

        writeLogLine(stepLog, "[" + now() + "] START " + step.id);
        writeLogLine(stepLog, "$ " + String.join(" ", command));
        output.accept("$ " + String.join(" ", command));
        try {
            int exit = project.backend.run(command, project.root, line -> {
                try {
                    writeLogLine(stepLog, line);
                } catch (IOException ex) {
                    output.accept("No se pudo escribir log: " + ex.getMessage());
                }
                if (shouldShowLogLine(line)) {
                    output.accept(line);
                }
            }, process -> currentProcess = process);
            writeLogLine(stepLog, "[" + now() + "] EXIT " + exit);
            return exit;
        } finally {
            currentProcess = null;
        }
    }

    private void writeLogLine(Path logFile, String line) throws IOException {
        project.backend.appendString(logFile, line + System.lineSeparator());
    }

    private Path scriptPath(PipelineStep step) throws IOException {
        if (project.backend instanceof SshProjectBackend sshBackend) {
            String remoteScripts = sshBackend.config.remoteScripts();
            if (remoteScripts.isBlank()) {
                throw new IOException("Configura Scripts remotos para ejecutar por SSH.");
            }
            return Path.of(remoteScripts).resolve(step.script).normalize();
        }
        Path script = scriptsDir.resolve(step.script);
        if (!Files.isRegularFile(script)) {
            throw new IOException("No existe script: " + script);
        }
        return script;
    }

    private Path doneMarker(PipelineStep step) {
        return doneMarker(project.root, step);
    }

    static Path doneMarker(Path projectRoot, PipelineStep step) {
        return projectRoot.resolve(PROJECT_META_DIR).resolve("done").resolve(step.id + ".done");
    }

    private void markStepDone(PipelineStep step) throws IOException {
        Path marker = doneMarker(step);
        project.backend.createDirectories(marker.getParent());
        project.backend.writeString(marker, now() + System.lineSeparator());
    }

    private void resetSelectedExecutions(ActionEvent event) {
        if (!requireProject() || executionRunning) {
            return;
        }

        List<PipelineStep> steps = stepTableModel.stepsToRun(selectedStep());
        String names = String.join(", ", steps.stream().map(PipelineStep::id).toList());
        int result = JOptionPane.showConfirmDialog(
            frame,
            "Marcar como pendiente y archivar salidas?\n" + names,
            "Marcar como pendiente",
            JOptionPane.OK_CANCEL_OPTION,
            JOptionPane.WARNING_MESSAGE
        );
        if (result != JOptionPane.OK_OPTION) {
            return;
        }

        try {
            for (PipelineStep step : steps) {
                int archived = project.backend.archiveStepOutputs(project.root, step, archiveNameFor(step));
                project.backend.deleteIfExists(doneMarker(step));
                int row = StepCatalog.STEPS.indexOf(step);
                stepTableModel.setStatus(row, "Pendiente");
                project.setStepStatus(step.id, "Pendiente");
                appendLog("Ejecucion marcada como pendiente: " + step.id + ". Salidas archivadas: " + archived);
            }
            refreshAfterProjectFilesChanged();
        } catch (IOException ex) {
            showError("No se pudo marcar como pendiente", ex);
        }
    }

    private String archiveNameFor(PipelineStep step) {
        Path marker = doneMarker(step);
        try {
            if (project.backend.isRegularFile(marker)) {
                return archiveNameFromDoneMarker(project.backend.readString(marker));
            }
        } catch (IOException ignored) {
            // Fall back to current time.
        }
        return LocalDateTime.now().format(ARCHIVE_TS);
    }

    static String archiveNameFromDoneMarker(String content) {
        String firstLine = content.lines().findFirst().orElse("").trim();
        if (!firstLine.isBlank()) {
            try {
                return LocalDateTime.parse(firstLine, TS).format(ARCHIVE_TS);
            } catch (Exception ignored) {
                // Try ISO below.
            }
            try {
                return LocalDateTime.parse(firstLine, PROJECT_TS).format(ARCHIVE_TS);
            } catch (Exception ignored) {
                // Fall back below.
            }
        }
        return LocalDateTime.now().format(ARCHIVE_TS);
    }

    static int archiveStepOutputs(Path projectRoot, PipelineStep step, String archiveName) throws IOException {
        Map<Path, Path> archiveDirs = new LinkedHashMap<>();
        int moved = 0;
        for (String output : step.outputs) {
            for (String candidate : outputCandidates(output)) {
                Path outputPath = projectRoot.resolve(candidate).normalize();
                if (!outputPath.startsWith(projectRoot.normalize()) || !Files.exists(outputPath)) {
                    continue;
                }
                if (Files.isDirectory(outputPath)) {
                    moved += archiveDirectoryContents(outputPath, archiveDirFor(archiveDirs, outputPath, archiveName));
                    continue;
                }
                Path parent = outputPath.getParent();
                if (parent == null) {
                    continue;
                }
                Path archiveDir = archiveDirFor(archiveDirs, parent, archiveName);
                Files.createDirectories(archiveDir);
                Files.move(outputPath, uniquePath(archiveDir.resolve(outputPath.getFileName())));
                moved++;
            }
        }
        return moved;
    }

    private static int archiveDirectoryContents(Path directory, Path archiveDir) throws IOException {
        int moved = 0;
        try (DirectoryStream<Path> stream = Files.newDirectoryStream(directory)) {
            for (Path child : stream) {
                if (child.equals(archiveDir) || isArchiveDirectory(child)) {
                    continue;
                }
                Files.createDirectories(archiveDir);
                Files.move(child, uniquePath(archiveDir.resolve(child.getFileName())));
                moved++;
            }
        }
        return moved;
    }

    private static Path archiveDirFor(Map<Path, Path> archiveDirs, Path baseDir, String archiveName) {
        return archiveDirs.computeIfAbsent(baseDir, base -> uniquePath(base.resolve(archiveName)));
    }

    private static Path archiveDirFor(Map<Path, Path> archiveDirs, Path baseDir, String archiveName, ProjectBackend backend) throws IOException {
        Path existing = archiveDirs.get(baseDir);
        if (existing != null) {
            return existing;
        }
        Path archiveDir = uniquePath(baseDir.resolve(archiveName), backend);
        archiveDirs.put(baseDir, archiveDir);
        return archiveDir;
    }

    private static boolean isArchiveDirectory(Path path) {
        return isArchiveDirectory(path, Files.isDirectory(path));
    }

    private static boolean isArchiveDirectory(Path path, boolean directory) {
        return directory && path.getFileName().toString().matches("\\d{8}_\\d{6}(?: \\(\\d+\\))?");
    }

    private static Path uniquePath(Path target) {
        if (!Files.exists(target)) {
            return target;
        }
        String fileName = target.getFileName().toString();
        String base = fileName;
        String ext = "";
        int dot = fileName.lastIndexOf('.');
        if (dot > 0) {
            base = fileName.substring(0, dot);
            ext = fileName.substring(dot);
        }
        Path parent = target.getParent();
        for (int i = 1; i < 1000; i++) {
            Path candidate = parent.resolve(base + " (" + i + ")" + ext);
            if (!Files.exists(candidate)) {
                return candidate;
            }
        }
        return parent.resolve(base + " (" + System.currentTimeMillis() + ")" + ext);
    }

    private static Path uniquePath(Path target, ProjectBackend backend) throws IOException {
        if (!backend.exists(target)) {
            return target;
        }
        String fileName = target.getFileName().toString();
        String base = fileName;
        String ext = "";
        int dot = fileName.lastIndexOf('.');
        if (dot > 0) {
            base = fileName.substring(0, dot);
            ext = fileName.substring(dot);
        }
        Path parent = target.getParent();
        for (int i = 1; i < 1000; i++) {
            Path candidate = parent.resolve(base + " (" + i + ")" + ext);
            if (!backend.exists(candidate)) {
                return candidate;
            }
        }
        return parent.resolve(base + " (" + System.currentTimeMillis() + ")" + ext);
    }

    private boolean shouldShowLogLine(String line) {
        String trimmed = line.trim();
        if (trimmed.isBlank()) {
            suppressRInfoBlock = false;
            return false;
        }
        if (trimmed.startsWith("The following object") || trimmed.startsWith("The following objects")) {
            suppressRInfoBlock = true;
            return false;
        }
        if (suppressRInfoBlock) {
            if (trimmed.endsWith(":")) {
                return false;
            }
            if (line.startsWith("    ")) {
                return false;
            }
            suppressRInfoBlock = false;
        }
        if (line.startsWith("    ") && !trimmed.startsWith("Error") && !trimmed.startsWith("Warning")) {
            return false;
        }
        if (trimmed.startsWith("'browseVignettes()'")
            || trimmed.startsWith("'citation(")) {
            return false;
        }
        return !(trimmed.startsWith("Loading required package:")
            || trimmed.startsWith("Attaching package:")
            || trimmed.startsWith("Welcome to Bioconductor")
            || trimmed.startsWith("Vignettes contain introductory material")
            || trimmed.startsWith("To cite Bioconductor")
            || trimmed.startsWith("systemfonts and textshaping")
            || trimmed.startsWith("Fontconfig warning:")
            || trimmed.startsWith("null device"));
    }

    private void stopExecution(ActionEvent event) {
        cancelRequested = true;
        Process process = currentProcess;
        if (process == null || !process.isAlive()) {
            appendLog("No hay ejecucion activa.");
            return;
        }

        appendLog("Cancelando ejecucion...");
        process.destroy();
        SwingWorker<Void, Void> killer = new SwingWorker<>() {
            @Override
            protected Void doInBackground() throws Exception {
                Thread.sleep(3000);
                if (process.isAlive()) {
                    process.destroyForcibly();
                }
                return null;
            }
        };
        killer.execute();
    }

    private String rscriptCommand() throws IOException {
        if (project != null && project.backend instanceof SshProjectBackend sshBackend) {
            String command = sshBackend.config.remoteRscript().isBlank() ? "Rscript" : sshBackend.config.remoteRscript();
            project.params.setProperty("ssh.rscript", command);
            project.save();
            return command;
        }
        String command = rscriptField.getText().trim();
        if (command.isBlank()) {
            command = detectRscript();
        }
        project.params.setProperty("app.rscript", command);
        project.save();

        Path path = Path.of(command);
        if ((command.contains("/") || command.contains("\\")) && !Files.isRegularFile(path)) {
            throw new IOException("No existe Rscript: " + command);
        }
        return command;
    }

    private void pickRscript(ActionEvent event) {
        JFileChooser chooser = new JFileChooser(Path.of(System.getProperty("user.home")).toFile());
        chooser.setDialogTitle("Elegir Rscript");
        if (chooser.showOpenDialog(frame) == JFileChooser.APPROVE_OPTION) {
            rscriptField.setText(chooser.getSelectedFile().toPath().toAbsolutePath().normalize().toString());
            if (project != null) {
                project.params.setProperty("app.rscript", rscriptField.getText().trim());
                try {
                    project.save();
                } catch (IOException ex) {
                    appendLog("No se pudo guardar Rscript: " + ex.getMessage());
                }
            }
        }
    }

    private void onStepSelected(ListSelectionEvent event) {
        if (!event.getValueIsAdjusting()) {
            saveCurrentParams();
            renderParams(selectedStep());
        }
    }

    private void onStepTableChanged(TableModelEvent event) {
        if (project == null || executionRunning || event.getColumn() != 0) {
            return;
        }
        saveCurrentParams();
        currentScheduledOutputs = scheduledOutputsFor(stepTableModel.selectedSteps());
        refreshStepValidations(currentScheduledOutputs);
        renderParams(renderedStep == null ? selectedStep() : renderedStep);
    }

    private PipelineStep selectedStep() {
        int row = stepTable.getSelectedRow();
        if (row < 0) {
            return StepCatalog.STEPS.get(0);
        }
        return StepCatalog.STEPS.get(stepTable.convertRowIndexToModel(row));
    }

    private void renderParams(PipelineStep step) {
        renderedStep = step;
        currentFields.clear();
        paramsPanel.removeAll();

        GridBagConstraints gbc = new GridBagConstraints();
        gbc.insets = new Insets(4, 4, 4, 4);
        gbc.fill = GridBagConstraints.HORIZONTAL;
        gbc.gridx = 0;
        gbc.gridy = 0;
        gbc.weightx = 0;

        paramsPanel.add(new JLabel(step.label), gbc);
        gbc.gridy++;

        if (step.params.isEmpty()) {
            paramsPanel.add(new JLabel("Sin parametros."), gbc);
        } else {
            if ("dimred".equals(step.id)) {
                JTextArea notice = new JTextArea("Aviso: si hay pocas celulas, tSNE perplexity se ajusta automaticamente a floor((n_cells - 1) / 3). UMAP vecinos se limita a n_cells - 1.");
                notice.setEditable(false);
                notice.setLineWrap(true);
                notice.setWrapStyleWord(true);
                notice.setOpaque(false);
                notice.setForeground(new Color(120, 76, 0));
                gbc.gridx = 0;
                gbc.gridwidth = 4;
                gbc.weightx = 1;
                paramsPanel.add(notice, gbc);
                gbc.gridy++;
                gbc.gridwidth = 1;
            }
            for (ParamDef param : step.params) {
                JPanel row = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0));
                row.setOpaque(false);

                ParamValidation validation = validateParam(step, param, paramValue(step, param), project, currentScheduledOutputs);
                JLabel indicator = new JLabel("●");
                indicator.setFont(indicator.getFont().deriveFont(Font.BOLD, 22f));
                indicator.setForeground(validation.color());
                indicator.setToolTipText(validation.message);
                row.add(indicator);

                JLabel label = new JLabel(param.label);
                label.setPreferredSize(new Dimension(130, 28));
                label.setToolTipText(param.tooltip);
                row.add(label);

                JComponent field = createParamEditor(step, param);
                field.setToolTipText(param.tooltip);
                currentFields.put(param.key, field);
                row.add(field);

                if (param.filePicker) {
                    JButton pick = new JButton("...");
                    pick.addActionListener(event -> pickFile(field));
                    pick.setToolTipText("Seleccionar archivo");
                    row.add(pick);
                }
                row.setToolTipText(validation.message);
                gbc.gridx = 0;
                gbc.gridwidth = 4;
                gbc.weightx = 0;
                gbc.fill = GridBagConstraints.NONE;
                gbc.anchor = GridBagConstraints.WEST;
                paramsPanel.add(row, gbc);
                gbc.gridy++;
            }
        }

        gbc.gridx = 0;
        gbc.gridy++;
        gbc.gridwidth = 4;
        gbc.weighty = 1;
        gbc.fill = GridBagConstraints.BOTH;
        paramsPanel.add(Box.createVerticalGlue(), gbc);
        setParamInputsEditable(!executionRunning);
        paramsPanel.revalidate();
        paramsPanel.repaint();
    }

    private String paramValue(PipelineStep step, ParamDef param) {
        if (project == null) {
            return param.defaultValue;
        }
        return project.params.getProperty(step.id + "." + param.key, param.defaultValue);
    }

    private JComponent createParamEditor(PipelineStep step, ParamDef param) {
        String value = paramValue(step, param);
        return switch (param.kind) {
            case INTEGER -> {
                int parsed = parseInt(value, (int) Math.round(param.defaultNumber()));
                JSpinner spinner = new JSpinner(new SpinnerNumberModel(parsed, (int) param.min, (int) param.max, 1));
                yield spinner;
            }
            case DECIMAL -> {
                double parsed = parseDouble(value, param.defaultNumber());
                JSpinner spinner = new JSpinner(new SpinnerNumberModel(parsed, param.min, param.max, param.step));
                JSpinner.NumberEditor editor = new JSpinner.NumberEditor(spinner, "0.####");
                spinner.setEditor(editor);
                yield spinner;
            }
            case BOOLEAN -> {
                JCheckBox checkBox = new JCheckBox();
                checkBox.setSelected(Boolean.parseBoolean(value));
                yield checkBox;
            }
            case OPTION -> {
                JComboBox<String> combo = new JComboBox<>(param.options.toArray(String[]::new));
                combo.setEditable(param.editableOptions);
                combo.setSelectedItem(value);
                yield combo;
            }
            case FILE, TEXT -> new JTextField(value, 26);
        };
    }

    private void pickFile(JComponent field) {
        if (executionRunning) {
            return;
        }
        if (project != null && project.backend.isRemote()) {
            String value = JOptionPane.showInputDialog(frame, "Ruta remota relativa al proyecto", editorValue(field));
            if (value != null) {
                setEditorValue(field, value.trim());
            }
            return;
        }
        JFileChooser chooser = new JFileChooser(project == null ? null : project.root.toFile());
        if (chooser.showOpenDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        Path selected = chooser.getSelectedFile().toPath().toAbsolutePath().normalize();
        String value;
        if (project != null && selected.startsWith(project.root)) {
            value = project.root.relativize(selected).toString();
        } else {
            value = selected.toString();
        }
        setEditorValue(field, value);
    }

    private void saveCurrentParams() {
        if (executionRunning || project == null || currentFields.isEmpty()) {
            return;
        }
        PipelineStep step = renderedStep == null ? selectedStep() : renderedStep;
        for (Map.Entry<String, JComponent> entry : currentFields.entrySet()) {
            project.params.setProperty(step.id + "." + entry.getKey(), editorValue(entry.getValue()));
        }
        try {
            project.save();
            refreshStepValidations();
            project.refreshSnapshot(stepTableModel.statusByStep());
        } catch (IOException ex) {
            appendLog("No se pudieron guardar parametros: " + ex.getMessage());
        }
    }

    private String editorValue(JComponent component) {
        if (component instanceof JTextField textField) {
            return textField.getText().trim();
        }
        if (component instanceof JSpinner spinner) {
            try {
                spinner.commitEdit();
            } catch (java.text.ParseException ignored) {
                // Validation will report invalid numeric values.
            }
            Object value = spinner.getValue();
            if (value instanceof Number number) {
                double parsed = number.doubleValue();
                if (Math.rint(parsed) == parsed) {
                    return String.valueOf((long) parsed);
                }
            }
            return String.valueOf(value).trim();
        }
        if (component instanceof JCheckBox checkBox) {
            return String.valueOf(checkBox.isSelected());
        }
        if (component instanceof JComboBox<?> comboBox) {
            Object value = comboBox.getSelectedItem();
            return value == null ? "" : String.valueOf(value).trim();
        }
        return "";
    }

    private void setEditorValue(JComponent component, String value) {
        if (component instanceof JTextField textField) {
            textField.setText(value);
        } else if (component instanceof JComboBox<?> comboBox) {
            comboBox.setSelectedItem(value);
        }
    }

    private void setParamInputsEditable(boolean editable) {
        setParamInputsEditable(paramsPanel, editable);
    }

    private void setParamInputsEditable(Container container, boolean editable) {
        for (Component component : container.getComponents()) {
            if (component instanceof JTextField textField) {
                textField.setEditable(editable);
            } else if (component instanceof JButton button && "...".equals(button.getText())) {
                button.setEnabled(editable);
            } else if (component instanceof JSpinner || component instanceof JCheckBox || component instanceof JComboBox<?>) {
                component.setEnabled(editable);
            }
            if (component instanceof Container child) {
                setParamInputsEditable(child, editable);
            }
        }
    }

    static List<String> buildCommand(String rscript, Path script, Path projectRoot, Properties params, PipelineStep step) {
        List<String> command = new ArrayList<>();
        command.add(rscript);
        command.add(script.toString());
        command.add("--project_dir=" + projectRoot);
        for (ParamDef param : step.params) {
            String value = params.getProperty(step.id + "." + param.key, param.defaultValue);
            if (!value.isBlank()) {
                command.add("--" + param.key + "=" + value);
            }
        }
        return command;
    }

    private static int parseInt(String value, int defaultValue) {
        try {
            return Integer.parseInt(value.trim());
        } catch (Exception ex) {
            return defaultValue;
        }
    }

    private static double parseDouble(String value, double defaultValue) {
        try {
            return Double.parseDouble(value.trim());
        } catch (Exception ex) {
            return defaultValue;
        }
    }

    private static long parseLong(String value) {
        try {
            return Long.parseLong(value.trim());
        } catch (Exception ex) {
            return 0L;
        }
    }

    private void refreshProjectTree(ActionEvent event) {
        if (project == null) {
            return;
        }
        try {
            refreshAfterProjectFilesChanged();
        } catch (IOException ex) {
            showError("No se pudo refrescar el proyecto", ex);
        }
    }

    private void refreshProjectTree() {
        if (project == null) {
            return;
        }
        try {
            DefaultMutableTreeNode root = buildTree(project.root, project.root, 0);
            projectTree.setModel(new DefaultTreeModel(root));
            projectTree.setDragEnabled(true);
            projectTree.setDropMode(DropMode.ON);
            projectTree.setTransferHandler(new ProjectTreeTransferHandler());
            for (int i = 0; i < projectTree.getRowCount(); i++) {
                projectTree.expandRow(i);
            }
        } catch (IOException ex) {
            showError("No se pudo refrescar el proyecto", ex);
        }
    }

    private void refreshAfterProjectFilesChanged() throws IOException {
        autoSelectInputConfig();
        currentScheduledOutputs = scheduledOutputsFor(stepTableModel.selectedSteps());
        inferStepStatuses();
        refreshProjectTree();
        refreshStepValidations(currentScheduledOutputs);
        project.refreshSnapshot(stepTableModel.statusByStep());
        renderParams(renderedStep == null ? selectedStep() : renderedStep);
    }

    private void inferStepStatuses() {
        if (project == null) {
            return;
        }
        for (int i = 0; i < StepCatalog.STEPS.size(); i++) {
            PipelineStep step = StepCatalog.STEPS.get(i);
            String saved = project.stepStatuses().get(step.id);
            if (saved != null && (saved.startsWith("Error") || saved.startsWith("Cancelado"))) {
                stepTableModel.setStatus(i, saved);
            } else if (outputsExist(step)) {
                stepTableModel.setStatus(i, "OK");
            } else {
                stepTableModel.setStatus(i, "Pendiente");
            }
        }
    }

    private boolean outputsExist(PipelineStep step) {
        try {
            return project.backend.outputsExist(project.root, step);
        } catch (IOException ex) {
            appendLog("No se pudo comprobar salidas de " + step.id + ": " + ex.getMessage());
            return false;
        }
    }

    static List<String> outputCandidates(String output) {
        return List.of(output.split("\\|"));
    }

    static boolean outputsExist(Path projectRoot, PipelineStep step) {
        if (!Files.isRegularFile(doneMarker(projectRoot, step))) {
            return false;
        }
        for (String output : step.outputs) {
            boolean found = false;
            for (String candidate : outputCandidates(output)) {
                if (Files.exists(projectRoot.resolve(candidate))) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                return false;
            }
        }
        return !step.outputs.isEmpty();
    }

    private List<String> validateSteps(List<PipelineStep> steps) {
        List<String> errors = new ArrayList<>();
        Set<String> scheduled = new TreeSet<>();
        Set<String> scheduledOutputs = scheduledOutputsFor(steps);
        for (PipelineStep step : steps) {
            scheduled.add(step.id);
        }

        for (PipelineStep step : steps) {
            for (String dependency : step.dependencies) {
                List<PipelineStep> alternatives = new ArrayList<>();
                boolean satisfied = false;
                List<String> shownOutputs = new ArrayList<>();
                for (String alternative : outputCandidates(dependency)) {
                    PipelineStep dependencyStep = StepCatalog.byId(alternative);
                    if (dependencyStep == null) {
                        continue;
                    }
                    alternatives.add(dependencyStep);
                    if (scheduled.contains(alternative) || outputsExist(dependencyStep)) {
                        satisfied = true;
                        break;
                    }
                    for (String entry : dependencyStep.outputs) {
                        shownOutputs.add(entry.replace("|", " o "));
                    }
                }
                if (!satisfied && !alternatives.isEmpty()) {
                    List<String> labels = new ArrayList<>();
                    for (PipelineStep dependencyStep : alternatives) {
                        labels.add("'" + dependencyStep.label + "'");
                    }
                    errors.add(step.label + " requiere ejecutar antes " + String.join(" o ", labels) + " o tener sus salidas: " + String.join(", ", shownOutputs));
                }
            }

            for (ParamDef param : step.params) {
                String value = project.params.getProperty(step.id + "." + param.key, param.defaultValue);
                ParamValidation validation = validateParam(step, param, value, project, scheduledOutputs);
                if (validation.severity == Severity.BLOCKER) {
                    errors.add(step.label + " / " + param.label + ": " + validation.message);
                }
            }
        }
        return errors;
    }

    private Set<String> scheduledOutputsFor(List<PipelineStep> steps) {
        Set<String> scheduledOutputs = new TreeSet<>();
        for (PipelineStep step : steps) {
            for (String output : step.outputs) {
                scheduledOutputs.addAll(outputCandidates(output));
            }
        }
        return scheduledOutputs;
    }

    private void refreshStepValidations() {
        refreshStepValidations(currentScheduledOutputs);
    }

    private void refreshStepValidations(Set<String> scheduledOutputs) {
        for (int i = 0; i < StepCatalog.STEPS.size(); i++) {
            PipelineStep step = StepCatalog.STEPS.get(i);
            Severity severity = Severity.OK;
            List<String> messages = new ArrayList<>();
            for (ParamDef param : step.params) {
                String value = project == null ? param.defaultValue : project.params.getProperty(step.id + "." + param.key, param.defaultValue);
                ParamValidation validation = validateParam(step, param, value, project, scheduledOutputs);
                if (severityRank(validation.severity) > severityRank(severity)) {
                    severity = validation.severity;
                }
                if (validation.severity != Severity.OK) {
                    messages.add(param.label + ": " + validation.message);
                }
            }
            stepTableModel.setValidation(i, severity, String.join("; ", messages));
        }
    }

    private static int severityRank(Severity severity) {
        return switch (severity) {
            case OK -> 0;
            case EXPECTED -> 1;
            case WARNING -> 2;
            case BLOCKER -> 3;
        };
    }

    private List<String> requiredInputs(PipelineStep step) {
        List<String> inputs = new ArrayList<>();
        for (ParamDef param : step.params) {
            if (param.filePicker && param.required) {
                String value = project.params.getProperty(step.id + "." + param.key, param.defaultValue);
                if (!value.isBlank()) {
                    inputs.add(value);
                }
            }
        }
        return inputs;
    }

    private ParamValidation validateParam(PipelineStep step, ParamDef param, String value) {
        return validateParam(step, param, value, project);
    }

    static ParamValidation validateParam(PipelineStep step, ParamDef param, String value, ProjectState projectState) {
        return validateParam(step, param, value, projectState, Set.of());
    }

    static ParamValidation validateParam(PipelineStep step, ParamDef param, String value, ProjectState projectState, Set<String> scheduledOutputs) {
        if (param.required && value.isBlank()) {
            return new ParamValidation(Severity.BLOCKER, "Obligatorio.");
        }

        if (param.kind == ParamKind.FILE && value.isBlank() && !param.required) {
            if ("annotate".equals(step.id) && "genes_ids".equals(param.key)) {
                return new ParamValidation(Severity.WARNING, "Base de genes no indicada. Se intentara org.Hs.eg.db y si no hay match se conservaran IDs originales.");
            }
            return new ParamValidation(Severity.WARNING, "Archivo opcional no indicado.");
        }

        if (param.kind == ParamKind.FILE && !value.isBlank()) {
            ProjectBackend backend = projectState == null ? new LocalProjectBackend() : projectState.backend;
            Path path = projectState == null ? Path.of(value) : projectState.root.resolve(value).normalize();
            try {
                if (!backend.exists(path)) {
                    String alternate = findMatrixCountsAlternate(value, path, backend);
                    if (alternate != null) {
                        return new ParamValidation(Severity.OK, "Se usara " + alternate + ".");
                    }
                    if (matchesScheduledOutput(value, scheduledOutputs)) {
                        return new ParamValidation(Severity.EXPECTED, "Expected: se generara en esta ejecucion.");
                    }
                    if ("annotate".equals(step.id) && "genes_ids".equals(param.key)) {
                        return new ParamValidation(Severity.BLOCKER, "No existe base de genes: " + value);
                    }
                    if (param.required) {
                        return new ParamValidation(Severity.BLOCKER, "No existe: " + value);
                    }
                    return new ParamValidation(Severity.WARNING, "Archivo opcional no encontrado. El script puede usar fallback.");
                }
            } catch (IOException ex) {
                return new ParamValidation(Severity.BLOCKER, "No se pudo comprobar archivo: " + ex.getMessage());
            }
            if ("annotate".equals(step.id) && "genes_ids".equals(param.key)) {
                return validateGeneDatabase(path, backend);
            }
            if ("combine".equals(step.id) && "config".equals(param.key) && !hasInputSheetExtension(value)) {
                return new ParamValidation(Severity.WARNING, "Se espera un TSV de input con columnas sample, group, counts_file.");
            }
            if ("combine".equals(step.id) && "config".equals(param.key)) {
                ParamValidation inputValidation = validateInputTsv(path, projectState == null ? null : projectState.root, backend);
                if (inputValidation.severity != Severity.OK) {
                    return inputValidation;
                }
            }
            return new ParamValidation(Severity.OK, "Archivo encontrado.");
        }

        if (param.kind == ParamKind.INTEGER || param.kind == ParamKind.DECIMAL) {
            double numeric;
            try {
                numeric = Double.parseDouble(value);
            } catch (Exception ex) {
                return new ParamValidation(Severity.BLOCKER, "Debe ser numerico.");
            }
            if (numeric < param.min || numeric > param.max) {
                return new ParamValidation(Severity.BLOCKER, "Fuera de rango: " + trimNumber(param.min) + " - " + trimNumber(param.max));
            }
            if ("dimred".equals(step.id) && ("perp".equals(param.key) || "n_neig".equals(param.key))) {
                return new ParamValidation(Severity.WARNING, "Se autoajusta si hay pocas celulas.");
            }
            return new ParamValidation(Severity.OK, "Valor valido.");
        }

        if (param.kind == ParamKind.OPTION && !param.editableOptions && !param.options.contains(value)) {
            return new ParamValidation(Severity.BLOCKER, "Opcion invalida. Usa: " + String.join(", ", param.options));
        }

        if (param.kind == ParamKind.BOOLEAN && !List.of("true", "false").contains(value.toLowerCase())) {
            return new ParamValidation(Severity.BLOCKER, "Debe ser true o false.");
        }

        if ("communication".equals(step.id) && ("grupo1".equals(param.key) || "grupo2".equals(param.key)) && value.isBlank()) {
            return new ParamValidation(Severity.WARNING, "Opcional. Si hay exactamente 2 grupos, el script los detecta.");
        }
        if ("communication".equals(step.id) && ("grupo1".equals(param.key) || "grupo2".equals(param.key)) && projectState != null) {
            String grupo1 = projectState.params.getProperty("communication.grupo1", "");
            String grupo2 = projectState.params.getProperty("communication.grupo2", "");
            if (!grupo1.isBlank() && grupo1.equals(grupo2)) {
                return new ParamValidation(Severity.BLOCKER, "Grupo 1 y Grupo 2 no pueden ser iguales.");
            }
        }

        if ("deseq2".equals(step.id) && "subset_value".equals(param.key) && !value.isBlank() && projectState != null) {
            String subsetVar = projectState.params.getProperty("deseq2.subset_var", "");
            if (subsetVar.isBlank()) {
                return new ParamValidation(Severity.BLOCKER, "Indica tambien subset_var para usar subset_value.");
            }
        }

        if ("gsea".equals(step.id) && ("minGSSize".equals(param.key) || "maxGSSize".equals(param.key)) && projectState != null) {
            int min = parseInt(projectState.params.getProperty("gsea.minGSSize", "10"), 10);
            int max = parseInt(projectState.params.getProperty("gsea.maxGSSize", "500"), 500);
            if (min > max) {
                return new ParamValidation(Severity.BLOCKER, "Min set no puede ser mayor que Max set.");
            }
        }

        if ("gsea".equals(step.id) && "diff_genes_file".equals(param.key) && value.contains("edgeR_cellsubtype/edgeR_all_genes.csv")) {
            return new ParamValidation(Severity.WARNING, "Elige un edgeR_all_genes.csv dentro de una comparacion concreta.");
        }

        if ("celltype".equals(step.id) && "cell_collection".equals(param.key) && projectState != null) {
            Path cache = projectState.root.resolve(PROJECT_META_DIR).resolve("celldex-cache");
            try {
                if (!projectState.backend.isDirectory(cache)) {
                    return new ParamValidation(Severity.WARNING, "CellDex puede requerir red: cache local no encontrada.");
                }
            } catch (IOException ex) {
                return new ParamValidation(Severity.WARNING, "CellDex puede requerir red: cache local no encontrada.");
            }
        }

        if (List.of("communication", "edger", "mast", "deseq2").contains(step.id) && "group_var".equals(param.key) && projectState != null) {
            String config = projectState.params.getProperty("combine.config", DEFAULT_INPUT_TSV);
            Path inputTsv = projectState.root.resolve(config).normalize();
            try {
                if (projectState.backend.isRegularFile(inputTsv) && inputHasSingleGroup(inputTsv, projectState.backend)) {
                    return new ParamValidation(Severity.WARNING, "El input parece tener una sola muestra/grupo; paso comparativo puede omitirse.");
                }
            } catch (IOException ex) {
                return new ParamValidation(Severity.OK, "OK.");
            }
        }

        return new ParamValidation(Severity.OK, "OK.");
    }

    private static ParamValidation validateGeneDatabase(Path path) {
        return validateGeneDatabase(path, new LocalProjectBackend());
    }

    private static ParamValidation validateGeneDatabase(Path path, ProjectBackend backend) {
        try {
            String header = firstLine(backend.readString(path));
            if (header == null) {
                return new ParamValidation(Severity.BLOCKER, "Base de genes vacia.");
            }
            if (header.split(";", -1).length == 8) {
                return new ParamValidation(Severity.OK, "Base de genes valida.");
            }
            return new ParamValidation(Severity.BLOCKER, "Debe ser una base de genes de 8 columnas separadas por ';'.");
        } catch (IOException ex) {
            return new ParamValidation(Severity.BLOCKER, "No se pudo leer base de genes: " + ex.getMessage());
        }
    }

    private static String firstLine(String value) {
        int index = value.indexOf('\n');
        if (index < 0) {
            return value.isEmpty() ? null : value;
        }
        return value.substring(0, index);
    }

    private static boolean matchesScheduledOutput(String value, Set<String> scheduledOutputs) {
        for (String output : scheduledOutputs) {
            if (value.equals(output)) {
                return true;
            }
            Path outputName = Path.of(output).getFileName();
            if (outputName != null && !outputName.toString().contains(".") && value.startsWith(output + "/")) {
                return true;
            }
        }
        return false;
    }

    private static String findMatrixCountsAlternate(String value, Path path, ProjectBackend backend) {
        String name = path.getFileName() == null ? "" : path.getFileName().toString();
        if (!name.equals("matrix_counts") && !name.startsWith("matrix_counts.")) {
            return null;
        }
        if (!value.endsWith(name)) {
            return null;
        }
        String prefix = value.substring(0, value.length() - name.length());
        try {
            Path stemDir = path.resolveSibling("matrix_counts");
            if (backend.isDirectory(stemDir)
                && (backend.isRegularFile(stemDir.resolve("matrix.mtx")) || backend.isRegularFile(stemDir.resolve("matrix.mtx.gz")))) {
                return prefix + "matrix_counts";
            }
            for (String suffix : List.of(".csv", ".mtx", ".mtx.gz")) {
                Path candidate = path.resolveSibling("matrix_counts" + suffix);
                if (backend.isRegularFile(candidate)) {
                    return prefix + "matrix_counts" + suffix;
                }
            }
        } catch (IOException ex) {
            return null;
        }
        return null;
    }

    private static boolean inputHasSingleGroup(Path path) {
        return inputHasSingleGroup(path, new LocalProjectBackend());
    }

    private static boolean inputHasSingleGroup(Path path, ProjectBackend backend) {
        try {
            List<String> lines = List.of(backend.readString(path).split("\\R", -1));
            String header = lines.isEmpty() ? null : lines.get(0);
            if (header == null) {
                return false;
            }
            List<String> columns = List.of(header.split("\t", -1));
            int sampleIndex = columns.indexOf("sample");
            int groupIndex = columns.indexOf("group");
            if (sampleIndex < 0 || groupIndex < 0) {
                return false;
            }
            Set<String> inputSamples = new TreeSet<>();
            Set<String> groups = new TreeSet<>();
            for (int i = 1; i < lines.size(); i++) {
                String line = lines.get(i);
                String[] values = line.split("\t", -1);
                if (values.length > sampleIndex && !values[sampleIndex].isBlank()) {
                    inputSamples.add(values[sampleIndex]);
                }
                if (values.length > groupIndex && !values[groupIndex].isBlank()) {
                    groups.add(values[groupIndex]);
                }
            }
            return inputSamples.size() <= 1 || groups.size() <= 1;
        } catch (IOException ex) {
            return false;
        }
    }

    private static ParamValidation validateInputTsv(Path path) {
        return validateInputTsv(path, null);
    }

    private static ParamValidation validateInputTsv(Path path, Path projectRoot) {
        return validateInputTsv(path, projectRoot, new LocalProjectBackend());
    }

    private static ParamValidation validateInputTsv(Path path, Path projectRoot, ProjectBackend backend) {
        try {
            List<String> lines = List.of(backend.readString(path).split("\\R", -1));
            String header = lines.isEmpty() ? null : lines.get(0);
            if (header == null) {
                return new ParamValidation(Severity.BLOCKER, "Input TSV vacio.");
            }
            String separator = detectInputSeparator(header);
            List<String> columns = List.of(header.split(separator, -1));
            List<String> missing = new ArrayList<>();
            for (String required : List.of("sample", "group", "counts_file")) {
                if (!columns.contains(required)) {
                    missing.add(required);
                }
            }
            if (!missing.isEmpty()) {
                return new ParamValidation(Severity.BLOCKER, "Input TSV sin columnas: " + String.join(", ", missing));
            }
            if (projectRoot != null) {
                int countsIndex = columns.indexOf("counts_file");
                List<String> missingFiles = new ArrayList<>();
                for (int i = 1; i < lines.size(); i++) {
                    String line = lines.get(i);
                    String[] values = line.split(separator, -1);
                    if (values.length <= countsIndex || values[countsIndex].isBlank()) {
                        continue;
                    }
                    Path countsFile = resolveProjectPath(projectRoot, values[countsIndex]);
                    if (!backend.isRegularFile(countsFile) && !backend.isDirectory(countsFile)) {
                        missingFiles.add(values[countsIndex]);
                    }
                }
                if (!missingFiles.isEmpty()) {
                    return new ParamValidation(Severity.BLOCKER, "Input TSV referencia archivos inexistentes: " + String.join(", ", missingFiles));
                }
            }
        } catch (IOException ex) {
            return new ParamValidation(Severity.BLOCKER, "No se pudo leer input TSV: " + ex.getMessage());
        }
        return new ParamValidation(Severity.OK, "Archivo encontrado.");
    }

    private static String detectInputSeparator(String headerLine) {
        String[] candidates = {"\t", ",", ";"};
        String best = candidates[0];
        int bestCount = 0;
        for (String candidate : candidates) {
            int count = 0;
            int index = headerLine.indexOf(candidate.charAt(0));
            while (index >= 0) {
                count++;
                index = headerLine.indexOf(candidate.charAt(0), index + 1);
            }
            if (count > bestCount) {
                bestCount = count;
                best = candidate;
            }
        }
        return best;
    }

    private static Path resolveProjectPath(Path projectRoot, String value) {
        Path path = Path.of(value);
        if (path.isAbsolute()) {
            return path.normalize();
        }
        return projectRoot.resolve(path).normalize();
    }

    static boolean hasInputSheetExtension(String fileName) {
        String name = fileName.toLowerCase();
        return name.endsWith(".tsv") || name.endsWith(".csv") || name.endsWith(".txt");
    }

    private static boolean isInputTsv(Path path) {
        return hasInputSheetExtension(path.getFileName().toString()) && validateInputTsv(path).severity == Severity.OK;
    }

    private static String trimNumber(double value) {
        if (value == Double.NEGATIVE_INFINITY) {
            return "-inf";
        }
        if (value == Double.POSITIVE_INFINITY) {
            return "inf";
        }
        if (Math.rint(value) == value) {
            return String.valueOf((long) value);
        }
        return String.valueOf(value);
    }

    private void showValidationErrors(List<String> errors) {
        JTextArea text = new JTextArea(String.join(System.lineSeparator(), errors));
        text.setEditable(false);
        text.setLineWrap(true);
        text.setWrapStyleWord(true);
        text.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
        JScrollPane scroll = new JScrollPane(text);
        scroll.setPreferredSize(new Dimension(760, 260));
        JOptionPane.showMessageDialog(frame, scroll, "Validacion antes de ejecutar", JOptionPane.ERROR_MESSAGE);
        for (String error : errors) {
            appendLog("Validacion: " + error);
        }
    }

    private DefaultMutableTreeNode buildTree(Path displayRoot, Path path, int depth) throws IOException {
        boolean directory = project.backend.isDirectory(path);
        DefaultMutableTreeNode node = new PathTreeNode(path, directory);
        if (depth >= 3 || !directory) {
            return node;
        }
        List<Path> children = new ArrayList<>();
        Map<Path, Boolean> directories = new LinkedHashMap<>();
        for (ProjectFileInfo child : project.backend.list(path)) {
            if (child.path().getFileName().toString().equals(PROJECT_META_DIR)) {
                continue;
            }
            children.add(child.path());
            directories.put(child.path(), child.directory());
        }
        children.sort((a, b) -> {
            boolean ad = directories.getOrDefault(a, false);
            boolean bd = directories.getOrDefault(b, false);
            if (ad != bd) {
                return ad ? -1 : 1;
            }
            return a.getFileName().toString().compareToIgnoreCase(b.getFileName().toString());
        });
        for (Path child : children) {
            node.add(buildTree(displayRoot, child, depth + 1));
        }
        return node;
    }

    private boolean requireProject() {
        if (project != null) {
            return true;
        }
        appendLog("Abre o crea un proyecto primero.");
        return false;
    }

    private void setControlsEnabled(boolean enabled) {
        for (Component component : frame.getJMenuBar().getComponents()) {
            if (component != stopButton) {
                component.setEnabled(enabled);
            }
        }
        stopButton.setEnabled(true);
        stepTable.setEnabled(true);
        stepTableModel.setRunSelectionEnabled(enabled);
        rscriptField.setEnabled(true);
        rscriptField.setEditable(enabled);
        paramsPanel.setEnabled(true);
        setParamInputsEditable(enabled);
    }

    private void clearProgrammedStatuses() {
        for (int i = 0; i < StepCatalog.STEPS.size(); i++) {
            if ("Programado".equals(stepTableModel.statusAt(i))) {
                PipelineStep step = StepCatalog.STEPS.get(i);
                stepTableModel.setStatus(i, "Pendiente");
                if (project != null) {
                    project.setStepStatus(step.id, "Pendiente");
                }
            }
        }
    }

    private void appendLog(String line) {
        logArea.append(line + System.lineSeparator());
        logArea.setCaretPosition(logArea.getDocument().getLength());
    }

    private void showError(String title, Exception ex) {
        appendLog(title + ": " + rootCauseMessage(ex));
        JOptionPane.showMessageDialog(frame, rootCauseMessage(ex), title, JOptionPane.ERROR_MESSAGE);
    }

    private static String rootCauseMessage(Throwable throwable) {
        Throwable current = throwable;
        while (current.getCause() != null) {
            current = current.getCause();
        }
        return current.getMessage() == null ? current.toString() : current.getMessage();
    }

    private static String now() {
        return LocalDateTime.now().format(TS);
    }

    private void showTreeMenu(MouseEvent event) {
        if (project == null) {
            return;
        }
        TreePath treePath = projectTree.getPathForLocation(event.getX(), event.getY());
        if (treePath == null) {
            return;
        }
        projectTree.setSelectionPath(treePath);

        Path selected = pathFromTreePath(treePath);
        if (selected == null) {
            return;
        }

        JPopupMenu menu = new JPopupMenu();
        JMenuItem createDir = new JMenuItem("Crear directorio");
        createDir.addActionListener(action -> createDirectoryFromSelection(selected));
        menu.add(createDir);

        JMenuItem rename = new JMenuItem("Renombrar");
        rename.setEnabled(canRenameOrDelete(selected));
        rename.addActionListener(action -> renamePath(selected));
        menu.add(rename);

        JMenuItem delete = new JMenuItem("Borrar");
        delete.setEnabled(canRenameOrDelete(selected));
        delete.addActionListener(action -> deletePath(selected));
        menu.add(delete);

        menu.show(projectTree, event.getX(), event.getY());
    }

    private void showStepMenu(MouseEvent event) {
        if (project == null || executionRunning) {
            return;
        }
        int viewRow = stepTable.rowAtPoint(event.getPoint());
        if (viewRow < 0) {
            return;
        }
        stepTable.setRowSelectionInterval(viewRow, viewRow);

        JPopupMenu menu = new JPopupMenu();
        JMenuItem reset = new JMenuItem("Marcar como pendiente");
        reset.addActionListener(this::resetSelectedExecutions);
        menu.add(reset);
        menu.show(stepTable, event.getX(), event.getY());
    }

    private Path pathFromTreePath(TreePath treePath) {
        if (treePath == null) {
            return null;
        }
        Object node = treePath.getLastPathComponent();
        if (node instanceof PathTreeNode pathTreeNode) {
            return pathTreeNode.path();
        }
        return null;
    }

    private void createDirectoryFromSelection(Path selected) {
        try {
            Path parent = project.backend.isDirectory(selected) ? selected : selected.getParent();
            if (parent == null || !parent.startsWith(project.root)) {
                return;
            }

            String name = promptName("Nombre del directorio", "nueva_carpeta");
            if (name == null) {
                return;
            }

            Path target = parent.resolve(name).normalize();
            if (!target.startsWith(project.root)) {
                appendLog("Directorio fuera del proyecto: " + target);
                return;
            }
            project.backend.createDirectory(target);
            appendLog("Directorio creado: " + project.root.relativize(target));
            refreshAfterProjectFilesChanged();
        } catch (IOException ex) {
            showError("No se pudo crear el directorio", ex);
        }
    }

    private void renamePath(Path selected) {
        if (!canRenameOrDelete(selected)) {
            appendLog("No se puede renombrar: " + selected.getFileName());
            return;
        }

        try {
            String name = promptName("Nuevo nombre", selected.getFileName().toString());
            if (name == null) {
                return;
            }

            Path target = selected.getParent().resolve(name).normalize();
            if (!target.startsWith(project.root)) {
                appendLog("Nombre invalido: " + name);
                return;
            }
            if (project.backend.exists(target)) {
                appendLog("Ya existe: " + project.root.relativize(target));
                return;
            }

            project.backend.move(selected, target);
            updateMovedFileReferences(selected, target);
            appendLog("Renombrado: " + project.root.relativize(selected) + " -> " + project.root.relativize(target));
            refreshAfterProjectFilesChanged();
        } catch (IOException ex) {
            showError("No se pudo renombrar", ex);
        }
    }

    private void deletePath(Path selected) {
        if (!canRenameOrDelete(selected)) {
            appendLog("No se puede borrar: " + selected.getFileName());
            return;
        }

        String relative = project.root.relativize(selected).toString();
        boolean directory;
        try {
            directory = project.backend.isDirectory(selected);
        } catch (IOException ex) {
            showError("No se pudo comprobar ruta", ex);
            return;
        }
        String message = directory ? "Borrar directorio y contenido?\n" + relative : "Borrar archivo?\n" + relative;
        int result = JOptionPane.showConfirmDialog(frame, message, "Confirmar borrado", JOptionPane.OK_CANCEL_OPTION, JOptionPane.WARNING_MESSAGE);
        if (result != JOptionPane.OK_OPTION) {
            return;
        }

        try {
            project.backend.deleteRecursively(selected);
            appendLog("Borrado: " + relative);
            refreshAfterProjectFilesChanged();
        } catch (IOException ex) {
            showError("No se pudo borrar", ex);
        }
    }

    private void updateMovedFileReferences(Path source, Path target) throws IOException {
        boolean changed = false;
        Path normalizedSource = source.toAbsolutePath().normalize();
        Path normalizedTarget = target.toAbsolutePath().normalize();
        for (PipelineStep step : StepCatalog.STEPS) {
            for (ParamDef param : step.params) {
                if (param.kind != ParamKind.FILE) {
                    continue;
                }
                String key = step.id + "." + param.key;
                String value = project.params.getProperty(key, param.defaultValue);
                String updated = movedPathReference(value, project.root, normalizedSource, normalizedTarget);
                if (updated != null) {
                    project.params.setProperty(key, updated);
                    changed = true;
                }
            }
        }
        if (changed) {
            project.save();
        }
    }

    static String movedPathReference(String value, Path projectRoot, Path source, Path target) {
        if (value == null || value.isBlank()) {
            return null;
        }
        Path normalizedRoot = projectRoot.toAbsolutePath().normalize();
        Path normalizedSource = source.toAbsolutePath().normalize();
        Path normalizedTarget = target.toAbsolutePath().normalize();
        Path reference = resolveProjectPath(normalizedRoot, value).toAbsolutePath().normalize();
        if (!reference.equals(normalizedSource) && !reference.startsWith(normalizedSource)) {
            return null;
        }
        Path moved = reference.equals(normalizedSource)
            ? normalizedTarget
            : normalizedTarget.resolve(normalizedSource.relativize(reference)).normalize();
        if (moved.startsWith(normalizedRoot)) {
            return normalizedRoot.relativize(moved).toString();
        }
        return moved.toString();
    }

    private String promptName(String title, String defaultValue) {
        String name = JOptionPane.showInputDialog(frame, title, defaultValue);
        if (name == null) {
            return null;
        }
        name = name.trim();
        if (name.isBlank() || name.contains("/") || name.contains("\\") || name.equals(".") || name.equals("..")) {
            appendLog("Nombre invalido: " + name);
            return null;
        }
        return name;
    }

    private boolean canRenameOrDelete(Path path) {
        if (project == null || path == null) {
            return false;
        }
        Path normalized = path.toAbsolutePath().normalize();
        if (normalized.equals(project.root) || !normalized.startsWith(project.root)) {
            return false;
        }
        if (normalized.startsWith(project.root.resolve(PROJECT_META_DIR))) {
            return false;
        }
        return !isBaseDirectory(normalized);
    }

    private boolean isBaseDirectory(Path path) {
        if (project == null || path == null) {
            return false;
        }
        Path normalized = path.toAbsolutePath().normalize();
        return normalized.getParent() != null
            && normalized.getParent().equals(project.root)
            && BASE_DIRS.contains(normalized.getFileName().toString());
    }

    private void deleteRecursively(Path path) throws IOException {
        if (!Files.isDirectory(path)) {
            Files.deleteIfExists(path);
            return;
        }
        Files.walkFileTree(path, new SimpleFileVisitor<>() {
            @Override
            public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) throws IOException {
                Files.deleteIfExists(file);
                return FileVisitResult.CONTINUE;
            }

            @Override
            public FileVisitResult postVisitDirectory(Path dir, IOException exc) throws IOException {
                if (exc != null) {
                    throw exc;
                }
                Files.deleteIfExists(dir);
                return FileVisitResult.CONTINUE;
            }
        });
    }

    private void openTreeSelectionPreview() {
        Path selected = pathFromTreePath(projectTree.getSelectionPath());
        if (selected == null) {
            return;
        }
        try {
            if (project.backend.isDirectory(selected)) {
                return;
            }
            showFilePreview(selected);
        } catch (IOException ex) {
            showError("No se pudo abrir preview", ex);
        }
    }

    private void showFilePreview(Path file) throws IOException {
        long size = project.backend.size(file);
        JPanel panel = new JPanel(new BorderLayout(8, 8));
        JTextArea info = new JTextArea();
        info.setEditable(false);
        info.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
        info.setText(fileInfo(file, size));
        panel.add(info, BorderLayout.NORTH);

        String lower = file.getFileName().toString().toLowerCase();
        if (size > PREVIEW_CONFIRM_BYTES || lower.endsWith(".rdata") || lower.endsWith(".rds")) {
            panel.add(new JLabel("Preview no cargado para evitar bloquear la interfaz."), BorderLayout.CENTER);
            showPreviewDialog(file, panel);
            return;
        }

        if (size > PREVIEW_DIRECT_BYTES) {
            int result = JOptionPane.showConfirmDialog(
                frame,
                "El archivo pesa " + formatBytes(size) + ".\nSe mostraran solo las primeras " + PREVIEW_MAX_LINES + " lineas.\n\nContinuar?",
                "Archivo grande",
                JOptionPane.OK_CANCEL_OPTION,
                JOptionPane.WARNING_MESSAGE
            );
            if (result != JOptionPane.OK_OPTION) {
                return;
            }
        }

        if (isImage(lower) && !project.backend.isRemote()) {
            panel.add(imagePreview(file), BorderLayout.CENTER);
        } else {
            panel.add(textPreview(file), BorderLayout.CENTER);
        }
        showPreviewDialog(file, panel);
    }

    private String fileInfo(Path file, long size) throws IOException {
        String relative = project != null && file.startsWith(project.root) ? project.root.relativize(file).toString() : file.toString();
        return "Archivo: " + relative + "\n"
            + "Tamano: " + formatBytes(size) + "\n"
            + "Modificado: " + project.backend.modified(file) + "\n";
    }

    private JScrollPane textPreview(Path file) throws IOException {
        JTextArea text = new JTextArea();
        text.setEditable(false);
        text.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));

        int lines = 0;
        try {
            for (String line : project.backend.readString(file).split("\\R", -1)) {
                if (lines >= PREVIEW_MAX_LINES) {
                    break;
                }
                text.append(line);
                text.append(System.lineSeparator());
                lines++;
            }
        } catch (java.nio.charset.MalformedInputException ex) {
            text.setText("Archivo no textual o encoding no UTF-8.\nNo se carga preview completo.");
        }
        text.setCaretPosition(0);
        JScrollPane scroll = new JScrollPane(text);
        scroll.setPreferredSize(new Dimension(760, 460));
        return scroll;
    }

    private JScrollPane imagePreview(Path file) {
        ImageIcon icon = new ImageIcon(file.toString());
        Image image = icon.getImage();
        int maxWidth = 760;
        int maxHeight = 460;
        int width = icon.getIconWidth();
        int height = icon.getIconHeight();
        if (width > 0 && height > 0) {
            double scale = Math.min(maxWidth / (double) width, maxHeight / (double) height);
            if (scale < 1.0) {
                image = image.getScaledInstance((int) (width * scale), (int) (height * scale), Image.SCALE_SMOOTH);
                icon = new ImageIcon(image);
            }
        }
        JScrollPane scroll = new JScrollPane(new JLabel(icon));
        scroll.setPreferredSize(new Dimension(760, 460));
        return scroll;
    }

    private void showPreviewDialog(Path file, JPanel panel) {
        String title = file.getFileName().toString();
        tabs.addTab(title, panel);
        int index = tabs.getTabCount() - 1;
        tabs.setTabComponentAt(index, new ClosableTabTitle(title));
        tabs.setSelectedIndex(index);
    }

    private boolean isImage(String lowerName) {
        return lowerName.endsWith(".png")
            || lowerName.endsWith(".jpg")
            || lowerName.endsWith(".jpeg")
            || lowerName.endsWith(".gif");
    }

    private String formatBytes(long bytes) {
        if (bytes >= 1024L * 1024L * 1024L) {
            return String.format("%.2f GB", bytes / 1024.0 / 1024.0 / 1024.0);
        }
        if (bytes >= 1024L * 1024L) {
            return String.format("%.1f MB", bytes / 1024.0 / 1024.0);
        }
        if (bytes >= 1024L) {
            return String.format("%.1f KB", bytes / 1024.0);
        }
        return bytes + " B";
    }

    private class ProjectTreeMouseHandler extends MouseAdapter {
        @Override
        public void mousePressed(MouseEvent event) {
            maybeShowPopup(event);
        }

        @Override
        public void mouseReleased(MouseEvent event) {
            maybeShowPopup(event);
        }

        @Override
        public void mouseClicked(MouseEvent event) {
            if (SwingUtilities.isRightMouseButton(event) && event.getClickCount() == 1) {
                showTreeMenu(event);
            } else if (SwingUtilities.isLeftMouseButton(event) && event.getClickCount() == 2) {
                openTreeSelectionPreview();
            }
        }

        private void maybeShowPopup(MouseEvent event) {
            if (event.isPopupTrigger()) {
                showTreeMenu(event);
            }
        }
    }

    private class StepTableMouseHandler extends MouseAdapter {
        @Override
        public void mousePressed(MouseEvent event) {
            maybeShowPopup(event);
        }

        @Override
        public void mouseReleased(MouseEvent event) {
            maybeShowPopup(event);
        }

        @Override
        public void mouseClicked(MouseEvent event) {
            if (SwingUtilities.isRightMouseButton(event) && event.getClickCount() == 1) {
                showStepMenu(event);
                return;
            }
            int viewRow = stepTable.rowAtPoint(event.getPoint());
            int viewColumn = stepTable.columnAtPoint(event.getPoint());
            if (viewRow < 0 || viewColumn != 0) {
                return;
            }

            int modelRow = stepTable.convertRowIndexToModel(viewRow);
            if (event.isShiftDown() && lastCheckboxRow >= 0) {
                boolean value = Objects.equals(stepTableModel.getValueAt(modelRow, 0), Boolean.TRUE);
                stepTableModel.setSelectedRange(lastCheckboxRow, modelRow, value);
            }
            lastCheckboxRow = modelRow;
        }

        private void maybeShowPopup(MouseEvent event) {
            if (event.isPopupTrigger()) {
                showStepMenu(event);
            }
        }
    }

    enum ParamKind {
        TEXT,
        FILE,
        INTEGER,
        DECIMAL,
        BOOLEAN,
        OPTION
    }

    enum Severity {
        OK,
        EXPECTED,
        WARNING,
        BLOCKER
    }

    enum OverwriteChoice {
        YES,
        NO,
        CANCEL
    }

    record OverwriteAnswer(OverwriteChoice choice, boolean applyToAll) {
    }

    record ParamValidation(Severity severity, String message) {
        Color color() {
            return switch (severity) {
                case OK -> new Color(22, 163, 74);
                case EXPECTED -> new Color(124, 58, 237);
                case WARNING -> new Color(245, 158, 11);
                case BLOCKER -> new Color(220, 38, 38);
            };
        }
    }

    record ParamDef(
        String key,
        String label,
        String defaultValue,
        ParamKind kind,
        boolean filePicker,
        boolean required,
        List<String> options,
        boolean editableOptions,
        double min,
        double max,
        double step,
        String tooltip
    ) {
        static ParamDef text(String key, String label, String defaultValue) {
            return new ParamDef(key, label, defaultValue, ParamKind.TEXT, false, false, List.of(), false, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, 1, label);
        }

        static ParamDef file(String key, String label, String defaultValue) {
            return new ParamDef(key, label, defaultValue, ParamKind.FILE, true, true, List.of(), false, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, 1, "Archivo requerido. Ruta absoluta o relativa al proyecto.");
        }

        static ParamDef optionalFile(String key, String label, String defaultValue) {
            return new ParamDef(key, label, defaultValue, ParamKind.FILE, true, false, List.of(), false, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, 1, "Archivo opcional. Si se deja vacio, el script usara su fallback.");
        }

        static ParamDef integer(String key, String label, String defaultValue, int min, int max, String tooltip) {
            return new ParamDef(key, label, defaultValue, ParamKind.INTEGER, false, false, List.of(), false, min, max, 1, tooltip);
        }

        static ParamDef decimal(String key, String label, String defaultValue, double min, double max, double step, String tooltip) {
            return new ParamDef(key, label, defaultValue, ParamKind.DECIMAL, false, false, List.of(), false, min, max, step, tooltip);
        }

        static ParamDef bool(String key, String label, String defaultValue, String tooltip) {
            return new ParamDef(key, label, defaultValue, ParamKind.BOOLEAN, false, false, List.of(), false, 0, 1, 1, tooltip);
        }

        static ParamDef option(String key, String label, String defaultValue, List<String> options, boolean editable, String tooltip) {
            return new ParamDef(key, label, defaultValue, ParamKind.OPTION, false, false, options, editable, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, 1, tooltip);
        }

        double defaultNumber() {
            try {
                return Double.parseDouble(defaultValue);
            } catch (Exception ex) {
                return 0;
            }
        }
    }

    record PipelineStep(String id, String label, String script, List<ParamDef> params, List<String> dependencies, List<String> outputs) {
    }

    private static class PathTreeNode extends DefaultMutableTreeNode {
        private final Path path;
        private final boolean directory;

        PathTreeNode(Path path, boolean directory) {
            super(path);
            this.path = path;
            this.directory = directory;
        }

        Path path() {
            return path;
        }

        boolean directory() {
            return directory;
        }

        @Override
        public String toString() {
            Path fileName = path.getFileName();
            return fileName == null ? path.toString() : fileName.toString();
        }
    }

    private static class ProjectTreeCellRenderer extends DefaultTreeCellRenderer {
        @Override
        public Component getTreeCellRendererComponent(
            JTree tree,
            Object value,
            boolean selected,
            boolean expanded,
            boolean leaf,
            int row,
            boolean hasFocus
        ) {
            Component component = super.getTreeCellRendererComponent(tree, value, selected, expanded, leaf, row, hasFocus);
            if (value instanceof PathTreeNode pathTreeNode) {
                if (pathTreeNode.directory()) {
                    setIcon(expanded ? getDefaultOpenIcon() : getDefaultClosedIcon());
                } else {
                    setIcon(getDefaultLeafIcon());
                }
            }
            return component;
        }
    }

    private class ProjectTreeTransferHandler extends TransferHandler {
        @Override
        public int getSourceActions(JComponent component) {
            return COPY_OR_MOVE;
        }

        @Override
        protected Transferable createTransferable(JComponent component) {
            TreePath selection = projectTree.getSelectionPath();
            Path path = pathFromTreePath(selection);
            if (path == null || project == null || path.equals(project.root)) {
                return null;
            }
            return new PathListTransferable(List.of(path));
        }

        @Override
        public boolean canImport(TransferSupport support) {
            return project != null
                && support.isDrop()
                && (support.isDataFlavorSupported(PathListTransferable.FLAVOR) || support.isDataFlavorSupported(DataFlavor.javaFileListFlavor))
                && targetDirectory(support) != null;
        }

        @Override
        public boolean importData(TransferSupport support) {
            if (!canImport(support)) {
                return false;
            }

            Path targetDir = targetDirectory(support);
            if (targetDir == null) {
                return false;
            }

            try {
                if (support.isDataFlavorSupported(PathListTransferable.FLAVOR)) {
                    moveProjectPaths(support, targetDir);
                } else if (support.isDataFlavorSupported(DataFlavor.javaFileListFlavor)) {
                    importLocalFiles(support, targetDir);
                }
                refreshAfterProjectFilesChanged();
                return true;
            } catch (IOException | UnsupportedFlavorException ex) {
                showError("No se pudo mover/copiar", ex);
                return false;
            }
        }

        private void moveProjectPaths(TransferSupport support, Path targetDir) throws IOException, UnsupportedFlavorException {
            @SuppressWarnings("unchecked")
            List<Path> paths = (List<Path>) support.getTransferable().getTransferData(PathListTransferable.FLAVOR);
            for (Path source : paths) {
                source = source.normalize();
                if (!source.startsWith(project.root) || source.equals(project.root) || source.getFileName() == null) {
                    continue;
                }

                Path target = uniquePath(targetDir.resolve(source.getFileName()), project.backend);
                if (source.equals(target)) {
                    continue;
                }
                if (project.backend.isDirectory(source) && target.startsWith(source)) {
                    appendLog("No se puede mover una carpeta dentro de si misma: " + source);
                    continue;
                }

                project.backend.move(source, target);
                updateMovedFileReferences(source, target);
                appendLog("Movido: " + project.root.relativize(source) + " -> " + project.root.relativize(target));
            }
        }

        private void importLocalFiles(TransferSupport support, Path targetDir) throws IOException, UnsupportedFlavorException {
            @SuppressWarnings("unchecked")
            List<File> files = (List<File>) support.getTransferable().getTransferData(DataFlavor.javaFileListFlavor);
            for (File file : files) {
                Path source = file.toPath().toAbsolutePath().normalize();
                if (!Files.exists(source) || source.getFileName() == null) {
                    continue;
                }

                boolean insideLocalProject = !project.backend.isRemote() && source.startsWith(project.root);
                Path target = uniquePath(targetDir.resolve(source.getFileName()), project.backend);
                if (source.equals(target)) {
                    continue;
                }
                if (insideLocalProject && Files.isDirectory(source) && target.startsWith(source)) {
                    appendLog("No se puede mover una carpeta dentro de si misma: " + source);
                    continue;
                }

                long bytes = pathSize(source);
                if (bytes > LARGE_FILE_WARNING_BYTES && !confirmLargeTransfer(source, bytes, insideLocalProject)) {
                    continue;
                }

                if (insideLocalProject) {
                    project.backend.move(source, target);
                    updateMovedFileReferences(source, target);
                    appendLog("Movido: " + project.root.relativize(source) + " -> " + project.root.relativize(target));
                } else if (project.backend.isRemote()) {
                    project.backend.copyFromLocal(source, target);
                    appendLog("Copiado por SSH: " + source + " -> " + project.root.relativize(target));
                } else {
                    copyPath(source, target);
                    appendLog("Copiado: " + source + " -> " + project.root.relativize(target));
                }
            }
        }

        private Path targetDirectory(TransferSupport support) {
            if (!(support.getDropLocation() instanceof JTree.DropLocation dropLocation)) {
                return null;
            }
            Path path = pathFromTreePath(dropLocation.getPath());
            if (path == null) {
                return null;
            }
            Path target;
            try {
                target = project.backend.isDirectory(path) ? path : path.getParent();
            } catch (IOException ex) {
                return null;
            }
            if (target == null || !target.startsWith(project.root)) {
                return null;
            }
            return target;
        }

        private Path pathFromTreePath(TreePath treePath) {
            if (treePath == null) {
                return null;
            }
            Object node = treePath.getLastPathComponent();
            if (node instanceof PathTreeNode pathTreeNode) {
                return pathTreeNode.path();
            }
            return null;
        }

        private boolean confirmLargeTransfer(Path source, long bytes, boolean move) {
            String action = move ? "mover" : "copiar";
            int result = JOptionPane.showConfirmDialog(
                frame,
                "El archivo pesa " + formatBytes(bytes) + ".\nPuede tardar en " + action + ".\n\nContinuar?",
                "Archivo grande",
                JOptionPane.OK_CANCEL_OPTION,
                JOptionPane.WARNING_MESSAGE
            );
            return result == JOptionPane.OK_OPTION;
        }

        private Path uniqueTarget(Path target) {
            return uniquePath(target);
        }

        private long pathSize(Path path) throws IOException {
            if (!Files.isDirectory(path)) {
                return Files.size(path);
            }
            final long[] total = {0L};
            Files.walkFileTree(path, new SimpleFileVisitor<>() {
                @Override
                public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) {
                    total[0] += attrs.size();
                    return FileVisitResult.CONTINUE;
                }
            });
            return total[0];
        }

        private void copyPath(Path source, Path target) throws IOException {
            if (!Files.isDirectory(source)) {
                Files.copy(source, target);
                return;
            }
            Files.walkFileTree(source, new SimpleFileVisitor<>() {
                @Override
                public FileVisitResult preVisitDirectory(Path dir, BasicFileAttributes attrs) throws IOException {
                    Files.createDirectories(target.resolve(source.relativize(dir)));
                    return FileVisitResult.CONTINUE;
                }

                @Override
                public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) throws IOException {
                    Files.copy(file, target.resolve(source.relativize(file)));
                    return FileVisitResult.CONTINUE;
                }
            });
        }

    }

    private record PathListTransferable(List<Path> paths) implements Transferable {
        static final DataFlavor FLAVOR = new DataFlavor(List.class, "Project path list");

        @Override
        public DataFlavor[] getTransferDataFlavors() {
            return new DataFlavor[]{FLAVOR};
        }

        @Override
        public boolean isDataFlavorSupported(DataFlavor flavor) {
            return FLAVOR.equals(flavor);
        }

        @Override
        public Object getTransferData(DataFlavor flavor) throws UnsupportedFlavorException {
            if (!isDataFlavorSupported(flavor)) {
                throw new UnsupportedFlavorException(flavor);
            }
            return paths;
        }
    }

    private class ClosableTabTitle extends JPanel {
        ClosableTabTitle(String title) {
            super(new FlowLayout(FlowLayout.LEFT, 4, 0));
            setOpaque(false);
            JLabel label = new JLabel(title);
            JButton close = new JButton("x");
            close.setFocusable(false);
            close.setBorder(BorderFactory.createEmptyBorder(0, 4, 0, 4));
            close.addActionListener(event -> {
                int index = tabs.indexOfTabComponent(this);
                if (index > 0) {
                    tabs.remove(index);
                }
            });
            add(label);
            add(close);
        }
    }

    static class StepCatalog {
        static final List<PipelineStep> STEPS = List.of(
            step("combine", "00 combinar matrices de conteos", "00_procesar_cuantificacion.R", List.of(
                ParamDef.file("config", "Tabla de muestras (Input TSV)", DEFAULT_INPUT_TSV),
                ParamDef.option("output_format", "Formato conteos", "mtx", List.of("mtx", "csv"), false, "Formato de matrix_counts: 'mtx' (sparse, por defecto) o 'csv' (denso).")
            ), List.of(), List.of("00_sce/matrix_counts|00_sce/matrix_counts.csv", "00_sce/metadata_cells.csv", "00_sce/metadata_genes.csv")),
            step("annotate", "00 anotar genes", "anotar_genes.R", List.of(
                ParamDef.file("input_genes", "Genes a anotar", "00_sce/metadata_genes.csv"),
                ParamDef.optionalFile("genes_ids", "Base de anotacion de genes", "")
            ), List.of("combine"), List.of("00_sce/metadata_genes_anotados.csv")),
            step("create_sce", "00 crear objeto de datos (SCE)", "00_crear_sce.R", List.of(
                ParamDef.file("counts", "Matriz de conteos", "00_sce/matrix_counts"),
                ParamDef.file("cells_metadata", "Metadatos de celulas", "00_sce/metadata_cells.csv"),
                ParamDef.file("genes_metadata", "Metadatos de genes", "00_sce/metadata_genes_anotados.csv")
            ), List.of("combine", "annotate"), List.of("00_sce/sce_raw.RData")),
            step("qc", "01 control de calidad y filtrado", "01_QC_and_filter.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "00_sce/sce_raw.RData"),
                ParamDef.integer("prefilter_min_counts", "Prefiltro de conteos", "100", 0, 1000000, "Filtro previo antes de dobletes: sce$nCounts > valor."),
                ParamDef.bool("run_doublet_detection", "Detectar dobletes", "true", "Activa scDblFinder y filtra singlets."),
                ParamDef.bool("dblfinder_by_sample", "Dobletes por muestra", "true", "scDblFinder por cada muestra (los dobletes surgen en el procesado de cada muestra)."),
                ParamDef.integer("min_counts", "Minimo de conteos por celula", "500", 0, 1000000, "Conteos minimos por celula."),
                ParamDef.integer("min_genes", "Minimo de genes por celula", "1000", 0, 100000, "Genes minimos detectados por celula."),
                ParamDef.integer("min_cells_per_gen", "Minimo de celulas por gen", "3", 0, 100000, "Celulas minimas que expresan un gen."),
                ParamDef.bool("filter_mito", "Filtrar genes mitocondriales", "true", "Activa filtro de ratio mitocondrial alto."),
                ParamDef.integer("mito_nmads", "Mito MADs", "3", 1, 10, "Numero de MADs para detectar outliers de ratio mitocondrial, por muestra.")
            ), List.of("create_sce"), List.of("01_qc/sce_filtered.RData")),
            step("normalize", "02 normalizacion", "02_sce_normalization.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "01_qc/sce_filtered.RData"),
                ParamDef.option("normalization_method", "Metodo", "auto", List.of("deconvolution", "librarySizeFactors", "auto"), false, "Metodo de normalizacion de size factors."),
                ParamDef.option("plot_group_var", "Variable para graficos", "group", List.of("group", "sample"), true, "Columna de colData para boxplots antes/despues.")
            ), List.of("qc"), List.of("02_normalization/sce_norm.RData")),
            step("hvg", "03 seleccion de genes variables", "03_FeatureSelection.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "02_normalization/sce_norm.RData"),
                ParamDef.decimal("hvg_prop", "Proporcion de genes variables", "0.2", 0.001, 1.0, 0.01, "Proporcion de genes altamente variables a conservar.")
            ), List.of("normalize"), List.of("03_hvg/sce_hvg.RData")),
            step("dimred", "04 reduccion dimensional", "04_DimReduction.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "03_hvg/sce_hvg.RData"),
                ParamDef.integer("pca_components", "Componentes PCA", "3", 2, 1000, "Numero de componentes PCA a conservar."),
                ParamDef.option("pca_selection", "Seleccion PCs", "fixed", List.of("fixed", "elbow"), false, "Truncado de PCs: 'fixed' usa pca_components; 'elbow' usa el punto de codo de la varianza."),
                ParamDef.bool("run_pca", "Ejecutar PCA", "true", "Calcula PCA."),
                ParamDef.bool("run_tsne", "Ejecutar tSNE", "true", "Calcula tSNE."),
                ParamDef.bool("run_umap", "Ejecutar UMAP", "true", "Calcula UMAP."),
                ParamDef.bool("scale", "Escalar PCA", "true", "Pasa scale a scater::runPCA."),
                ParamDef.integer("perp", "Perplejidad tSNE", "30", 1, 1000, "Perplexity de tSNE. Se reduce automaticamente si hay pocas celulas."),
                ParamDef.integer("n_neig", "Vecinos UMAP", "15", 2, 10000, "Vecinos de UMAP. Se limita automaticamente a n_cells - 1."),
                ParamDef.option("groups", "Color por", "group", List.of("group", "sample", "clusters", "cell_type", "cell_subtype"), true, "Columna de colData usada para colorear plots.")
            ), List.of("hvg"), List.of("04_dimred/sce_dimred.RData")),
            step("celltype", "05 tipos celulares", "05_celltype_identification.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "04_dimred/sce_dimred.RData"),
                ParamDef.option("cell_collection", "Referencia CellDex", "MonacoImmuneData", List.of("MonacoImmuneData", "BlueprintEncodeData", "HumanPrimaryCellAtlasData"), false, "Referencia CellDex para SingleR."),
                ParamDef.integer("cluster_k", "Numero de clusters (k)", "10", 1, 1000, "Parametro k de SNNGraphParam."),
                ParamDef.option("cluster_fun", "Metodo de clustering", "walktrap", List.of("walktrap", "louvain", "leiden"), false, "Funcion de clustering de bluster."),
                ParamDef.option("cluster_dimred", "Reduccion para clustering", "PCA", List.of("PCA", "TSNE", "UMAP"), false, "Reduccion dimensional usada para clusterCells.")
            ), List.of("dimred"), List.of("05_celltype/sce_celltype.RData")),
            step("trajectory", "06 trayectoria", "06_trajectory_inference.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "05_celltype/sce_celltype.RData"),
                ParamDef.option("method", "Metodo", "slingshot", List.of("slingshot"), true, "Metodo dynverse. Otros metodos pueden requerir Docker/descargas adicionales."),
                ParamDef.text("ini_cell", "Celula inicial", ""),
                ParamDef.text("selected_gen", "Gen", ""),
                ParamDef.option("grouping", "Agrupar por", "cell_type", List.of("cell_type", "cell_subtype", "clusters", "sample", "group"), true, "Columna usada para colorear trayectoria."),
                ParamDef.bool("check_docker", "Comprobar Docker", "true", "Ejecuta dynwrap::test_docker_installation antes de inferir."),
                ParamDef.text("output_prefix", "Prefijo salida", "")
            ), List.of("celltype"), List.of("06_trajectory/trajectory_model.rds")),
            step("communication", "07 comunicacion celular", "07_cell_cell_communication.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "05_celltype/sce_celltype.RData"),
                ParamDef.option("var_group", "Variable grupo", "sample", List.of("sample", "group"), true, "Columna de colData que define los dos grupos a comparar."),
                ParamDef.text("grupo1", "Grupo 1", ""),
                ParamDef.text("grupo2", "Grupo 2", ""),
                ParamDef.option("nivel_celular", "Nivel celular", "cell_subtype", List.of("cell_subtype", "cell_type", "clusters"), true, "Columna de identidad celular para CellChat."),
                ParamDef.integer("min_cells", "Minimo de celulas", "10", 1, 100000, "Minimo de celulas para filterCommunication."),
                ParamDef.option("prob_type", "Metodo de probabilidad", "triMean", List.of("triMean", "truncatedMean", "thresholdedMean", "median"), false, "Tipo de computeCommunProb."),
                ParamDef.option("database", "Base de datos CellChat", "CellChatDB.human", List.of("CellChatDB.human"), false, "Base de datos CellChat.")
            ), List.of("celltype"), List.of("07_communication/cellchat_results.rds")),
            step("markers", "08 genes marcadores", "08_gene_markers.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "05_celltype/sce_celltype.RData"),
                ParamDef.option("test", "Test estadistico", "wilcox", List.of("wilcox", "t", "binom"), false, "Test de scran::findMarkers."),
                ParamDef.option("direction", "Direccion", "up", List.of("up", "down", "both"), false, "Direccion del marcador: up, down o both."),
                ParamDef.decimal("lfc", "Umbral logFC", "0", 0, 100, 0.1, "Umbral log-fold-change."),
                ParamDef.decimal("pvalue_cutoff", "Umbral de p-value", "0.05", 0, 1, 0.01, "Umbral p-value para guardar marcadores."),
                ParamDef.option("groups", "Agrupar por", "clusters", List.of("clusters", "cell_type", "cell_subtype"), true, "Columna usada como grupos en findMarkers.")
            ), List.of("celltype"), List.of("08_markers/gene_markers.csv")),
            step("edger", "09 expresion diferencial (edgeR)", "09.1_edgeR.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "05_celltype/sce_celltype.RData"),
                ParamDef.option("group_var", "Variable grupo", "cell_subtype", List.of("cell_subtype", "cell_type", "clusters", "sample", "group"), true, "Columna usada para comparar grupos."),
                ParamDef.decimal("fdr_threshold", "Umbral FDR", "0.05", 0, 1, 0.01, "Umbral FDR para genes significativos."),
                ParamDef.decimal("logFC_threshold", "Umbral logFC", "0.5", 0, 100, 0.1, "Umbral absoluto de logFC."),
                ParamDef.integer("min_cells_per_group", "Min celulas/grupo", "2", 1, 100000, "Minimo de celulas por grupo para comparar."),
                ParamDef.option("trend_method", "Metodo trend", "auto", List.of("auto", "none", "locfit"), false, "Metodo trend.method de edgeR estimateDisp.")
            ), List.of("celltype"), List.of("09_deg/edgeR_cellsubtype")),
            step("mast", "09 expresion diferencial (MAST)", "09.2_MAST.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "05_celltype/sce_celltype.RData"),
                ParamDef.option("group_var", "Variable grupo", "cell_subtype", List.of("cell_subtype", "cell_type", "clusters", "sample", "group"), true, "Columna usada para comparar grupos."),
                ParamDef.option("method_adjust", "Metodo de ajuste de p-values", "BH", List.of("BH", "bonferroni", "holm", "hochberg", "hommel", "BY", "fdr", "none"), false, "Metodo p.adjust."),
                ParamDef.decimal("adj_pvalue_thresold", "Umbral de p ajustado", "0.05", 0, 1, 0.01, "Umbral de p ajustado."),
                ParamDef.integer("min_cells_per_group", "Min celulas/grupo", "2", 1, 100000, "Minimo de celulas por grupo para comparar."),
                ParamDef.decimal("volcano_pCutoff", "Volcano: umbral de p", "0.05", 0, 1, 0.01, "pCutoff de EnhancedVolcano."),
                ParamDef.decimal("volcano_FCcutoff", "Volcano: umbral de FC", "0.5", 0, 100, 0.1, "FCcutoff de EnhancedVolcano.")
            ), List.of("celltype"), List.of("09_deg/MAST_celltype")),
            step("deseq2", "09 expresion diferencial (DESeq2 pseudobulk)", "09.3_pseudobulk_DESeq2.R", List.of(
                ParamDef.file("sce_object", "Objeto de datos de entrada", "05_celltype/sce_celltype.RData"),
                ParamDef.option("group_var", "Variable grupo", "group", List.of("group", "cell_type", "cell_subtype", "clusters", "sample"), true, "Condicion a comparar. Debe ser constante dentro de cada muestra biologica."),
                ParamDef.option("sample_var", "Variable muestra", "sample", List.of("sample", "group"), true, "Columna de colData con la muestra biologica: los replicados del pseudobulk."),
                ParamDef.option("subset_var", "Variable de subpoblacion", "", List.of("", "cell_type", "cell_subtype", "clusters"), true, "Filtra celulas de una subpoblacion antes de agregar (p. ej. cell_type). Vacio: todas las celulas."),
                ParamDef.text("subset_value", "Valor de subpoblacion", ""),
                ParamDef.decimal("fdr_threshold", "Umbral FDR", "0.05", 0, 1, 0.01, "Umbral de padj para genes significativos."),
                ParamDef.decimal("logFC_threshold", "Umbral logFC", "0.5", 0, 100, 0.1, "Umbral absoluto de logFC."),
                ParamDef.integer("min_cells_per_sample", "Min celulas/muestra", "10", 1, 100000, "Minimo de celulas por muestra (y subpoblacion) para usar su pseudobulk."),
                ParamDef.integer("min_samples_per_group", "Min muestras/grupo", "2", 1, 100000, "Minimo de muestras biologicas por grupo para comparar.")
            ), List.of("celltype"), List.of("09_deg/DESeq2_pseudobulk")),
            step("gsea", "10 enriquecimiento funcional (GSEA)", "10_GSEA.R", List.of(
                ParamDef.file("diff_genes_file", "Tabla de genes DEG", "09_deg/edgeR_cellsubtype/edgeR_all_genes.csv"),
                ParamDef.option("sep", "Separador", ",", List.of(",", "\\t", ";"), true, "Separador del CSV/TSV DEG. Usa \\t para tabulador."),
                ParamDef.option("gene_type", "Tipo de identificador", "SYMBOL", List.of("SYMBOL", "ENSEMBL", "ENTREZID"), false, "Tipo de identificador de genes."),
                ParamDef.integer("minGSSize", "Tamano minimo de set", "10", 1, 100000, "Tamano minimo de gene set."),
                ParamDef.integer("maxGSSize", "Tamano maximo de set", "500", 1, 100000, "Tamano maximo de gene set."),
                ParamDef.decimal("pvalueCutoff", "Umbral de p-value", "0.01", 0, 1, 0.01, "Umbral p-value."),
                ParamDef.option("padjust", "Metodo de ajuste de p-values", "none", List.of("none", "BH", "bonferroni", "holm", "hochberg", "hommel", "BY", "fdr"), false, "Metodo de ajuste de p-values."),
                ParamDef.option("ontology", "Ontologia", "BP,CC,MF", List.of("BP", "CC", "MF", "BP,CC,MF"), true, "Ontologias GO separadas por coma."),
                ParamDef.bool("run_go", "Ejecutar GO", "true", "Ejecuta GSEA GO."),
                ParamDef.bool("run_kegg", "Ejecutar KEGG", "true", "Ejecuta GSEA KEGG."),
                ParamDef.integer("showCategory", "Categorias en graficos", "10", 1, 1000, "Numero de categorias en dotplot y emapplot."),
                ParamDef.option("organism", "Organismo", "hsa", List.of("hsa"), false, "Codigo KEGG del organismo.")
            ), List.of("edger|mast|deseq2"), List.of("10_gsea"))
        );

        private static PipelineStep step(String id, String label, String script, List<ParamDef> params, List<String> dependencies, List<String> outputs) {
            return new PipelineStep(id, label, script, params, dependencies, outputs);
        }

        static PipelineStep byId(String id) {
            for (PipelineStep step : STEPS) {
                if (step.id.equals(id)) {
                    return step;
                }
            }
            return null;
        }
    }

    private static class StepTableModel extends AbstractTableModel {
        private final List<Boolean> selected = new ArrayList<>();
        private final List<Severity> validations = new ArrayList<>();
        private final List<String> validationMessages = new ArrayList<>();
        private final List<String> statuses = new ArrayList<>();
        private boolean runSelectionEnabled = true;

        StepTableModel() {
            for (int i = 0; i < StepCatalog.STEPS.size(); i++) {
                selected.add(false);
                validations.add(Severity.OK);
                validationMessages.add("");
                statuses.add("Pendiente");
            }
        }

        void resetStatuses() {
            for (int i = 0; i < statuses.size(); i++) {
                statuses.set(i, "Pendiente");
            }
            fireTableRowsUpdated(0, statuses.size() - 1);
        }

        void applyStatuses(Map<String, String> savedStatuses) {
            for (int i = 0; i < StepCatalog.STEPS.size(); i++) {
                String status = savedStatuses.get(StepCatalog.STEPS.get(i).id);
                if (status != null && !status.isBlank()) {
                    statuses.set(i, status);
                }
            }
            fireTableRowsUpdated(0, statuses.size() - 1);
        }

        void setStatus(int row, String status) {
            Runnable update = () -> {
                statuses.set(row, status);
                fireTableRowsUpdated(row, row);
            };
            if (SwingUtilities.isEventDispatchThread()) {
                update.run();
            } else {
                SwingUtilities.invokeLater(update);
            }
        }

        String statusAt(int row) {
            return statuses.get(row);
        }

        void setRunSelectionEnabled(boolean enabled) {
            runSelectionEnabled = enabled;
            fireTableRowsUpdated(0, selected.size() - 1);
        }

        void setValidation(int row, Severity severity, String message) {
            validations.set(row, severity);
            validationMessages.set(row, message);
            fireTableCellUpdated(row, 1);
        }

        void setSelectedRange(int from, int to, boolean value) {
            int start = Math.max(0, Math.min(from, to));
            int end = Math.min(selected.size() - 1, Math.max(from, to));
            for (int i = start; i <= end; i++) {
                selected.set(i, value);
                fireTableCellUpdated(i, 0);
            }
        }

        List<PipelineStep> selectedSteps() {
            List<PipelineStep> steps = new ArrayList<>();
            for (int i = 0; i < selected.size(); i++) {
                if (selected.get(i)) {
                    steps.add(StepCatalog.STEPS.get(i));
                }
            }
            return steps;
        }

        List<PipelineStep> stepsToRun(PipelineStep activeStep) {
            List<PipelineStep> steps = selectedSteps();
            if (!steps.isEmpty()) {
                return steps;
            }
            return List.of(activeStep);
        }

        Map<String, String> statusByStep() {
            Map<String, String> result = new LinkedHashMap<>();
            for (int i = 0; i < StepCatalog.STEPS.size(); i++) {
                result.put(StepCatalog.STEPS.get(i).id, statuses.get(i));
            }
            return result;
        }

        @Override
        public int getRowCount() {
            return StepCatalog.STEPS.size();
        }

        @Override
        public int getColumnCount() {
            return 5;
        }

        @Override
        public String getColumnName(int column) {
            return switch (column) {
                case 0 -> "Run";
                case 1 -> "Val";
                case 2 -> "Clave";
                case 3 -> "Paso";
                case 4 -> "Estado";
                default -> "";
            };
        }

        @Override
        public Class<?> getColumnClass(int columnIndex) {
            return columnIndex == 0 ? Boolean.class : String.class;
        }

        @Override
        public boolean isCellEditable(int rowIndex, int columnIndex) {
            return runSelectionEnabled && columnIndex == 0;
        }

        @Override
        public Object getValueAt(int rowIndex, int columnIndex) {
            PipelineStep step = StepCatalog.STEPS.get(rowIndex);
            return switch (columnIndex) {
                case 0 -> selected.get(rowIndex);
                case 1 -> validationValue(rowIndex);
                case 2 -> step.id;
                case 3 -> step.label;
                case 4 -> statuses.get(rowIndex);
                default -> "";
            };
        }

        String validationMessage(int row) {
            return validationMessages.get(row);
        }

        private String validationValue(int row) {
            return switch (validations.get(row)) {
                case OK -> "";
                case EXPECTED -> "E";
                case WARNING -> "!";
                case BLOCKER -> "X";
            };
        }

        @Override
        public void setValueAt(Object value, int rowIndex, int columnIndex) {
            if (columnIndex == 0) {
                selected.set(rowIndex, Objects.equals(value, Boolean.TRUE));
                fireTableCellUpdated(rowIndex, columnIndex);
            }
        }
    }

    private static class StatusTableRenderer extends DefaultTableCellRenderer {
        private static final Color OK = new Color(22, 101, 52);
        private static final Color RUNNING = new Color(30, 64, 175);
        private static final Color ERROR = new Color(153, 27, 27);
        private static final Color MUTED = new Color(75, 85, 99);

        @Override
        public Component getTableCellRendererComponent(
            JTable table,
            Object value,
            boolean isSelected,
            boolean hasFocus,
            int row,
            int column
        ) {
            Component component = super.getTableCellRendererComponent(table, value, isSelected, hasFocus, row, column);
            setBorder(new EmptyBorder(0, 8, 0, 8));

            if (!isSelected) {
                component.setBackground(row % 2 == 0 ? Color.WHITE : new Color(248, 250, 252));
            }

            if (column == 4) {
                String status = String.valueOf(value);
                if (status.startsWith("OK")) {
                    component.setForeground(OK);
                } else if (status.startsWith("Ejecutando")) {
                    component.setForeground(RUNNING);
                } else if (status.startsWith("Error")) {
                    component.setForeground(ERROR);
                } else {
                    component.setForeground(MUTED);
                }
                setFont(getFont().deriveFont(Font.BOLD));
            } else {
                component.setForeground(isSelected ? table.getSelectionForeground() : table.getForeground());
                setFont(getFont().deriveFont(Font.PLAIN));
            }
            return component;
        }
    }

    private static class ValidationTableRenderer extends DefaultTableCellRenderer {
        private static final Color EXPECTED = new Color(124, 58, 237);
        private static final Color WARNING = new Color(245, 158, 11);
        private static final Color BLOCKER = new Color(220, 38, 38);

        @Override
        public Component getTableCellRendererComponent(
            JTable table,
            Object value,
            boolean isSelected,
            boolean hasFocus,
            int row,
            int column
        ) {
            Component component = super.getTableCellRendererComponent(table, value, isSelected, hasFocus, row, column);
            String text = String.valueOf(value);
            setHorizontalAlignment(SwingConstants.CENTER);
            setFont(getFont().deriveFont(Font.BOLD, 16f));
            setBorder(new EmptyBorder(0, 4, 0, 4));
            if (!isSelected) {
                component.setBackground(row % 2 == 0 ? Color.WHITE : new Color(248, 250, 252));
            }
            if ("X".equals(text)) {
                component.setForeground(BLOCKER);
            } else if ("E".equals(text)) {
                component.setForeground(EXPECTED);
            } else if ("!".equals(text)) {
                component.setForeground(WARNING);
            } else {
                component.setForeground(isSelected ? table.getSelectionForeground() : new Color(148, 163, 184));
            }
            if (table.getModel() instanceof StepTableModel model) {
                int modelRow = table.convertRowIndexToModel(row);
                setToolTipText(model.validationMessage(modelRow));
            }
            return component;
        }
    }

    record ProjectFileInfo(Path path, boolean directory, long size, String modified) {
    }

    record SshConfig(String host, String user, int port, String remoteRoot, String remoteScripts, String remoteRscript) {
        String target() {
            return user.isBlank() ? host : user + "@" + host;
        }
    }

    interface ProcessConsumer {
        void accept(Process process);
    }

    interface ProjectBackend {
        default boolean isRemote() {
            return false;
        }

        default String label(Path root) {
            return root.toString();
        }

        boolean exists(Path path) throws IOException;

        boolean isRegularFile(Path path) throws IOException;

        boolean isDirectory(Path path) throws IOException;

        void createDirectories(Path path) throws IOException;

        void createDirectory(Path path) throws IOException;

        String readString(Path path) throws IOException;

        void writeString(Path path, String content) throws IOException;

        void appendString(Path path, String content) throws IOException;

        void deleteIfExists(Path path) throws IOException;

        void deleteRecursively(Path path) throws IOException;

        void move(Path source, Path target) throws IOException;

        void copyFromLocal(Path source, Path target) throws IOException;

        List<ProjectFileInfo> list(Path path) throws IOException;

        List<Path> walkFiles(Path root) throws IOException;

        long size(Path path) throws IOException;

        String modified(Path path) throws IOException;

        int run(List<String> command, Path cwd, Consumer<String> output, ProcessConsumer processConsumer) throws IOException, InterruptedException;

        default boolean outputsExist(Path projectRoot, PipelineStep step) throws IOException {
            if (!isRegularFile(doneMarker(projectRoot, step))) {
                return false;
            }
            for (String output : step.outputs) {
                boolean found = false;
                for (String candidate : outputCandidates(output)) {
                    if (exists(projectRoot.resolve(candidate))) {
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    return false;
                }
            }
            return !step.outputs.isEmpty();
        }

        default int archiveStepOutputs(Path projectRoot, PipelineStep step, String archiveName) throws IOException {
            Map<Path, Path> archiveDirs = new LinkedHashMap<>();
            int moved = 0;
            for (String output : step.outputs) {
                for (String candidate : outputCandidates(output)) {
                    Path outputPath = projectRoot.resolve(candidate).normalize();
                    if (!outputPath.startsWith(projectRoot.normalize()) || !exists(outputPath)) {
                        continue;
                    }
                    if (isDirectory(outputPath)) {
                        moved += archiveDirectoryContents(outputPath, archiveDirFor(archiveDirs, outputPath, archiveName, this));
                        continue;
                    }
                    Path parent = outputPath.getParent();
                    if (parent == null) {
                        continue;
                    }
                    Path archiveDir = archiveDirFor(archiveDirs, parent, archiveName, this);
                    createDirectories(archiveDir);
                    move(outputPath, uniquePath(archiveDir.resolve(outputPath.getFileName()), this));
                    moved++;
                }
            }
            return moved;
        }

        default int archiveDirectoryContents(Path directory, Path archiveDir) throws IOException {
            int moved = 0;
            for (ProjectFileInfo child : list(directory)) {
                if (child.path().equals(archiveDir) || isArchiveDirectory(child.path(), child.directory())) {
                    continue;
                }
                createDirectories(archiveDir);
                move(child.path(), uniquePath(archiveDir.resolve(child.path().getFileName()), this));
                moved++;
            }
            return moved;
        }

        default boolean isInputTsv(Path path) throws IOException {
            return hasInputSheetExtension(path.getFileName().toString()) && validateInputTsv(path, null, this).severity == Severity.OK;
        }
    }

    static class LocalProjectBackend implements ProjectBackend {
        @Override
        public boolean exists(Path path) {
            return Files.exists(path);
        }

        @Override
        public boolean isRegularFile(Path path) {
            return Files.isRegularFile(path);
        }

        @Override
        public boolean isDirectory(Path path) {
            return Files.isDirectory(path);
        }

        @Override
        public void createDirectories(Path path) throws IOException {
            Files.createDirectories(path);
        }

        @Override
        public void createDirectory(Path path) throws IOException {
            Files.createDirectory(path);
        }

        @Override
        public String readString(Path path) throws IOException {
            return Files.readString(path, StandardCharsets.UTF_8);
        }

        @Override
        public void writeString(Path path, String content) throws IOException {
            Files.createDirectories(path.getParent());
            Files.writeString(path, content, StandardCharsets.UTF_8, StandardOpenOption.CREATE, StandardOpenOption.TRUNCATE_EXISTING);
        }

        @Override
        public void appendString(Path path, String content) throws IOException {
            Files.createDirectories(path.getParent());
            Files.writeString(path, content, StandardCharsets.UTF_8, StandardOpenOption.CREATE, StandardOpenOption.APPEND);
        }

        @Override
        public void deleteIfExists(Path path) throws IOException {
            Files.deleteIfExists(path);
        }

        @Override
        public void deleteRecursively(Path path) throws IOException {
            if (!Files.isDirectory(path)) {
                Files.deleteIfExists(path);
                return;
            }
            Files.walkFileTree(path, new SimpleFileVisitor<>() {
                @Override
                public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) throws IOException {
                    Files.deleteIfExists(file);
                    return FileVisitResult.CONTINUE;
                }

                @Override
                public FileVisitResult postVisitDirectory(Path dir, IOException exc) throws IOException {
                    if (exc != null) {
                        throw exc;
                    }
                    Files.deleteIfExists(dir);
                    return FileVisitResult.CONTINUE;
                }
            });
        }

        @Override
        public void move(Path source, Path target) throws IOException {
            Files.move(source, target);
        }

        @Override
        public void copyFromLocal(Path source, Path target) throws IOException {
            Files.copy(source, target, StandardCopyOption.REPLACE_EXISTING);
        }

        @Override
        public List<ProjectFileInfo> list(Path path) throws IOException {
            List<ProjectFileInfo> result = new ArrayList<>();
            try (DirectoryStream<Path> stream = Files.newDirectoryStream(path)) {
                for (Path child : stream) {
                    result.add(new ProjectFileInfo(child, Files.isDirectory(child), Files.isDirectory(child) ? 0L : Files.size(child), Files.getLastModifiedTime(child).toString()));
                }
            }
            return result;
        }

        @Override
        public List<Path> walkFiles(Path root) throws IOException {
            List<Path> files = new ArrayList<>();
            if (!Files.exists(root)) {
                return files;
            }
            Files.walkFileTree(root, new SimpleFileVisitor<>() {
                @Override
                public FileVisitResult preVisitDirectory(Path dir, BasicFileAttributes attrs) {
                    if (dir.equals(root.resolve(PROJECT_META_DIR)) || dir.equals(root.resolve(".m2")) || dir.equals(root.resolve("target"))) {
                        return FileVisitResult.SKIP_SUBTREE;
                    }
                    return FileVisitResult.CONTINUE;
                }

                @Override
                public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) {
                    if (!file.equals(root.resolve(PROJECT_FILE))) {
                        files.add(file);
                    }
                    return FileVisitResult.CONTINUE;
                }
            });
            files.sort((a, b) -> root.relativize(a).toString().compareToIgnoreCase(root.relativize(b).toString()));
            return files;
        }

        @Override
        public long size(Path path) throws IOException {
            return Files.size(path);
        }

        @Override
        public String modified(Path path) throws IOException {
            return Files.getLastModifiedTime(path).toString();
        }

        @Override
        public int run(List<String> command, Path cwd, Consumer<String> output, ProcessConsumer processConsumer) throws IOException, InterruptedException {
            ProcessBuilder builder = new ProcessBuilder(command);
            builder.directory(cwd.toFile());
            builder.redirectErrorStream(true);
            Process process = builder.start();
            processConsumer.accept(process);
            try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream(), StandardCharsets.UTF_8))) {
                String line;
                while ((line = reader.readLine()) != null) {
                    output.accept(line);
                }
            }
            return process.waitFor();
        }
    }

    static class SshProjectBackend implements ProjectBackend {
        final SshConfig config;

        SshProjectBackend(SshConfig config) {
            this.config = config;
        }

        @Override
        public boolean isRemote() {
            return true;
        }

        @Override
        public String label(Path root) {
            return config.target() + ":" + root;
        }

        @Override
        public boolean exists(Path path) throws IOException {
            return test("test -e " + sh(path));
        }

        @Override
        public boolean isRegularFile(Path path) throws IOException {
            return test("test -f " + sh(path));
        }

        @Override
        public boolean isDirectory(Path path) throws IOException {
            return test("test -d " + sh(path));
        }

        @Override
        public void createDirectories(Path path) throws IOException {
            execChecked("mkdir -p -- " + sh(path));
        }

        @Override
        public void createDirectory(Path path) throws IOException {
            execChecked("mkdir -- " + sh(path));
        }

        @Override
        public String readString(Path path) throws IOException {
            return execCapture("cat -- " + sh(path));
        }

        @Override
        public void writeString(Path path, String content) throws IOException {
            writeWithRedirect(path, content, ">");
        }

        @Override
        public void appendString(Path path, String content) throws IOException {
            writeWithRedirect(path, content, ">>");
        }

        @Override
        public void deleteIfExists(Path path) throws IOException {
            execChecked("rm -f -- " + sh(path));
        }

        @Override
        public void deleteRecursively(Path path) throws IOException {
            execChecked("rm -rf -- " + sh(path));
        }

        @Override
        public void move(Path source, Path target) throws IOException {
            execChecked("mkdir -p -- " + sh(target.getParent()) + " && mv -- " + sh(source) + " " + sh(target));
        }

        @Override
        public void copyFromLocal(Path source, Path target) throws IOException {
            createDirectories(target.getParent());
            List<String> command = scpBase();
            if (Files.isDirectory(source)) {
                command.add("-r");
            }
            command.add(source.toString());
            command.add(scpTarget(target));
            RemoteResult result = runLocalChecked(command, null);
            if (result.exitCode() != 0) {
                throw new IOException(result.output().isBlank() ? "SCP fallo: " + String.join(" ", command) : result.output().trim());
            }
        }

        @Override
        public List<ProjectFileInfo> list(Path path) throws IOException {
            String output = execCapture("find " + sh(path) + " -mindepth 1 -maxdepth 1 -printf '%p\\t%y\\t%s\\t%TY-%Tm-%TdT%TH:%TM:%TS\\n'");
            List<ProjectFileInfo> result = new ArrayList<>();
            for (String line : output.split("\\R")) {
                if (line.isBlank()) {
                    continue;
                }
                String[] parts = line.split("\t", 4);
                if (parts.length < 4) {
                    continue;
                }
                result.add(new ProjectFileInfo(Path.of(parts[0]), "d".equals(parts[1]), parseLong(parts[2]), parts[3]));
            }
            return result;
        }

        @Override
        public List<Path> walkFiles(Path root) throws IOException {
            String command = "find " + sh(root)
                + " \\( -path " + sh(root.resolve(PROJECT_META_DIR)) + " -o -path " + sh(root.resolve(".m2")) + " -o -path " + sh(root.resolve("target")) + " \\) -prune"
                + " -o -type f ! -path " + sh(root.resolve(PROJECT_FILE)) + " -print";
            String output = execCapture(command);
            List<Path> files = new ArrayList<>();
            for (String line : output.split("\\R")) {
                if (!line.isBlank()) {
                    files.add(Path.of(line));
                }
            }
            files.sort((a, b) -> root.relativize(a).toString().compareToIgnoreCase(root.relativize(b).toString()));
            return files;
        }

        @Override
        public long size(Path path) throws IOException {
            return parseLong(execCapture("stat -c %s -- " + sh(path)).trim());
        }

        @Override
        public String modified(Path path) throws IOException {
            return execCapture("stat -c %y -- " + sh(path)).trim();
        }

        @Override
        public int run(List<String> command, Path cwd, Consumer<String> output, ProcessConsumer processConsumer) throws IOException, InterruptedException {
            String remoteCommand = remoteRunCommand(command, cwd);
            List<String> ssh = sshBase();
            ssh.add(remoteCommand);
            ProcessBuilder builder = new ProcessBuilder(ssh);
            builder.redirectErrorStream(true);
            Process process = builder.start();
            processConsumer.accept(process);
            try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream(), StandardCharsets.UTF_8))) {
                String line;
                while ((line = reader.readLine()) != null) {
                    output.accept(line);
                }
            }
            return process.waitFor();
        }

        String remoteRunCommand(List<String> command, Path cwd) {
            return "cd " + sh(cwd) + " && exec " + shellCommand(command);
        }

        Path homeDirectory() throws IOException {
            String home = execCapture("printf '%s\\n' \"$HOME\"").trim();
            if (home.isBlank()) {
                return Path.of("/");
            }
            return Path.of(home).normalize();
        }

        String detectRscript() {
            try {
                String detected = execCapture("command -v Rscript 2>/dev/null || true").trim();
                if (!detected.isBlank()) {
                    return detected;
                }
                for (String candidate : List.of(
                    "/usr/bin/Rscript",
                    "/usr/local/bin/Rscript",
                    "/opt/R/bin/Rscript",
                    homeDirectory().resolve("miniforge3/envs/singlecell-pipeline/bin/Rscript").toString(),
                    homeDirectory().resolve("miniconda3/envs/singlecell-pipeline/bin/Rscript").toString()
                )) {
                    if (isRegularFile(Path.of(candidate))) {
                        return candidate;
                    }
                }
            } catch (IOException ignored) {
                // Warning shown in the UI.
            }
            return "";
        }

        String detectScriptsDir(Path projectRoot) {
            try {
                Path home = homeDirectory();
                for (Path candidate : scriptCandidates(home, projectRoot)) {
                    if (isRegularFile(candidate.resolve("00_procesar_cuantificacion.R"))) {
                        return candidate.toString();
                    }
                }
                String found = execCapture(
                    "find " + sh(home) + " " + sh(projectRoot)
                        + " -maxdepth 6 -path '*/scripts/singlecell/00_procesar_cuantificacion.R' -print -quit 2>/dev/null || true"
                ).trim();
                if (!found.isBlank()) {
                    return Path.of(found).getParent().toString();
                }
            } catch (IOException ignored) {
                // Warning shown in the UI.
            }
            return "";
        }

        static List<Path> scriptCandidates(Path home, Path projectRoot) {
            return List.of(
                projectRoot.resolve("scripts/singlecell"),
                projectRoot.resolve("singlecell-workbench/scripts/singlecell"),
                home.resolve("singlecell-workbench/scripts/singlecell"),
                home.resolve("SingleCellWorkbench/scripts/singlecell"),
                home.resolve("Documents/Analysis/singlecell-workbench/scripts/singlecell"),
                Path.of("/opt/singlecell-workbench/scripts/singlecell")
            );
        }

        private boolean test(String remoteCommand) throws IOException {
            return runRemote(remoteCommand, null).exitCode() == 0;
        }

        private void execChecked(String remoteCommand) throws IOException {
            RemoteResult result = runRemote(remoteCommand, null);
            if (result.exitCode() != 0) {
                throw new IOException(result.output().isBlank() ? "SSH fallo: " + remoteCommand : result.output().trim());
            }
        }

        private String execCapture(String remoteCommand) throws IOException {
            RemoteResult result = runRemote(remoteCommand, null);
            if (result.exitCode() != 0) {
                throw new IOException(result.output().isBlank() ? "SSH fallo: " + remoteCommand : result.output().trim());
            }
            return result.output();
        }

        private void writeWithRedirect(Path path, String content, String redirect) throws IOException {
            String remoteCommand = "mkdir -p -- " + sh(path.getParent()) + " && cat " + redirect + " " + sh(path);
            RemoteResult result = runRemote(remoteCommand, content);
            if (result.exitCode() != 0) {
                throw new IOException(result.output().trim());
            }
        }

        private RemoteResult runRemote(String remoteCommand, String stdin) throws IOException {
            List<String> command = sshBase();
            command.add(remoteCommand);
            return runLocalChecked(command, stdin);
        }

        private List<String> sshBase() {
            List<String> command = new ArrayList<>();
            command.add("ssh");
            addSshOptions(command);
            if (config.port() > 0 && config.port() != 22) {
                command.add("-p");
                command.add(String.valueOf(config.port()));
            }
            command.add(config.target());
            return command;
        }

        private List<String> scpBase() {
            List<String> command = new ArrayList<>();
            command.add("scp");
            addSshOptions(command);
            if (config.port() > 0 && config.port() != 22) {
                command.add("-P");
                command.add(String.valueOf(config.port()));
            }
            return command;
        }

        private void addSshOptions(List<String> command) {
            command.add("-o");
            command.add("BatchMode=yes");
            command.add("-o");
            command.add("ConnectTimeout=10");
            command.add("-o");
            command.add("ServerAliveInterval=15");
            command.add("-o");
            command.add("ServerAliveCountMax=2");
            command.add("-o");
            command.add("StrictHostKeyChecking=accept-new");
        }

        String scpTarget(Path target) {
            return config.target() + ":" + sh(target);
        }

        private RemoteResult runLocalChecked(List<String> command, String stdin) throws IOException {
            try {
                ProcessBuilder builder = new ProcessBuilder(command);
                builder.redirectErrorStream(true);
                Process process = builder.start();
                if (stdin != null) {
                    try (OutputStream output = process.getOutputStream()) {
                        output.write(stdin.getBytes(StandardCharsets.UTF_8));
                    }
                }
                String output;
                try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream(), StandardCharsets.UTF_8))) {
                    StringBuilder buffer = new StringBuilder();
                    String line;
                    while ((line = reader.readLine()) != null) {
                        buffer.append(line).append(System.lineSeparator());
                    }
                    output = buffer.toString();
                }
                return new RemoteResult(process.waitFor(), output);
            } catch (InterruptedException ex) {
                Thread.currentThread().interrupt();
                throw new IOException("SSH interrumpido", ex);
            }
        }

        private static String shellCommand(List<String> command) {
            List<String> quoted = new ArrayList<>();
            for (String part : command) {
                quoted.add(sh(part));
            }
            return String.join(" ", quoted);
        }

        private static String sh(Path path) {
            return sh(path.toString());
        }

        private static String sh(String value) {
            return "'" + value.replace("'", "'\"'\"'") + "'";
        }
    }

    record RemoteResult(int exitCode, String output) {
    }

    private static class RemoteDirectoryChooser {
        private final SshProjectBackend backend;
        private final JDialog dialog;
        private final JLabel pathLabel = new JLabel();
        private final DefaultListModel<ProjectFileInfo> model = new DefaultListModel<>();
        private final JList<ProjectFileInfo> list = new JList<>(model);
        private Path current;
        private Path selected;

        RemoteDirectoryChooser(SshProjectBackend backend, Path start) {
            this.backend = backend;
            this.current = start;
            this.dialog = new JDialog((Frame) null, "Abrir proyecto SSH", true);
            build();
        }

        Path show(Component parent) throws IOException {
            load(current);
            dialog.setLocationRelativeTo(parent);
            dialog.setVisible(true);
            return selected;
        }

        private void build() {
            dialog.setLayout(new BorderLayout(8, 8));
            JPanel top = new JPanel(new BorderLayout(8, 8));
            pathLabel.setFont(pathLabel.getFont().deriveFont(Font.BOLD));
            JButton up = new JButton("Subir");
            up.addActionListener(event -> goUp());
            top.add(pathLabel, BorderLayout.CENTER);
            top.add(up, BorderLayout.EAST);

            list.setCellRenderer((items, value, index, isSelected, cellHasFocus) -> {
                String prefix = value.directory() ? "[D] " : "    ";
                JLabel label = new JLabel(prefix + value.path().getFileName());
                label.setOpaque(true);
                label.setBackground(isSelected ? items.getSelectionBackground() : items.getBackground());
                label.setForeground(isSelected ? items.getSelectionForeground() : items.getForeground());
                label.setBorder(new EmptyBorder(4, 6, 4, 6));
                return label;
            });
            list.addMouseListener(new MouseAdapter() {
                @Override
                public void mouseClicked(MouseEvent event) {
                    if (event.getClickCount() == 2) {
                        openSelectedDirectory();
                    }
                }
            });

            JPanel buttons = new JPanel(new FlowLayout(FlowLayout.RIGHT));
            JButton open = new JButton("Abrir");
            open.addActionListener(event -> openSelectedDirectory());
            JButton select = new JButton("Seleccionar");
            select.addActionListener(event -> {
                ProjectFileInfo value = list.getSelectedValue();
                selected = value != null && value.directory() ? value.path() : current;
                dialog.dispose();
            });
            JButton cancel = new JButton("Cancelar");
            cancel.addActionListener(event -> {
                selected = null;
                dialog.dispose();
            });
            buttons.add(open);
            buttons.add(select);
            buttons.add(cancel);

            dialog.add(top, BorderLayout.NORTH);
            dialog.add(new JScrollPane(list), BorderLayout.CENTER);
            dialog.add(buttons, BorderLayout.SOUTH);
            dialog.setSize(720, 480);
        }

        private void load(Path path) throws IOException {
            current = path.normalize();
            pathLabel.setText(backend.label(current));
            model.clear();
            List<ProjectFileInfo> entries = new ArrayList<>(backend.list(current));
            entries.sort((a, b) -> {
                if (a.directory() != b.directory()) {
                    return a.directory() ? -1 : 1;
                }
                return a.path().getFileName().toString().compareToIgnoreCase(b.path().getFileName().toString());
            });
            for (ProjectFileInfo entry : entries) {
                model.addElement(entry);
            }
        }

        private void goUp() {
            Path parent = current.getParent();
            if (parent == null) {
                return;
            }
            try {
                load(parent);
            } catch (IOException ex) {
                JOptionPane.showMessageDialog(dialog, ex.getMessage(), "No se pudo listar", JOptionPane.ERROR_MESSAGE);
            }
        }

        private void openSelectedDirectory() {
            ProjectFileInfo value = list.getSelectedValue();
            if (value == null || !value.directory()) {
                return;
            }
            try {
                load(value.path());
            } catch (IOException ex) {
                JOptionPane.showMessageDialog(dialog, ex.getMessage(), "No se pudo listar", JOptionPane.ERROR_MESSAGE);
            }
        }
    }

    static class ProjectState {
        final Path root;
        final ProjectBackend backend;
        final Properties params;
        final Properties projectFile;

        private ProjectState(Path root, ProjectBackend backend, Properties params, Properties projectFile) {
            this.root = root;
            this.backend = backend;
            this.params = params;
            this.projectFile = projectFile;
        }

        static ProjectState load(Path root) throws IOException {
            return load(root, new LocalProjectBackend());
        }

        static ProjectState load(Path root, ProjectBackend backend) throws IOException {
            Properties params = new Properties();
            Path paramsPath = root.resolve(PROJECT_META_DIR).resolve(PARAMS_FILE);
            if (backend.exists(paramsPath)) {
                params.load(new java.io.StringReader(backend.readString(paramsPath)));
            }
            Properties projectFile = new Properties();
            Path projectPath = root.resolve(PROJECT_FILE);
            if (backend.exists(projectPath)) {
                projectFile.load(new java.io.StringReader(backend.readString(projectPath)));
            }
            ProjectState state = new ProjectState(root, backend, params, projectFile);
            state.seedDefaults();
            state.save();
            return state;
        }

        Map<String, String> stepStatuses() {
            Map<String, String> statuses = new LinkedHashMap<>();
            for (PipelineStep step : StepCatalog.STEPS) {
                String status = projectFile.getProperty("step." + step.id + ".status");
                if (status != null) {
                    statuses.put(step.id, status);
                }
            }
            return statuses;
        }

        void setStepStatus(String stepId, String status) {
            projectFile.setProperty("step." + stepId + ".status", status);
            projectFile.setProperty("step." + stepId + ".updated_at", LocalDateTime.now().format(PROJECT_TS));
        }

        void refreshSnapshot(Map<String, String> statuses) throws IOException {
            projectFile.setProperty("project.name", root.getFileName().toString());
            projectFile.setProperty("project.root", root.toString());
            projectFile.setProperty("project.updated_at", LocalDateTime.now().format(PROJECT_TS));
            projectFile.setProperty("app.rscript", params.getProperty("app.rscript", ""));

            for (Map.Entry<String, String> entry : statuses.entrySet()) {
                projectFile.setProperty("step." + entry.getKey() + ".status", entry.getValue());
            }

            for (PipelineStep step : StepCatalog.STEPS) {
                for (ParamDef param : step.params) {
                    String key = step.id + "." + param.key;
                    projectFile.setProperty("param." + key, params.getProperty(key, param.defaultValue));
                }
            }

            Set<String> oldFileKeys = new TreeSet<>();
            for (String key : projectFile.stringPropertyNames()) {
                if (key.startsWith("file.")) {
                    oldFileKeys.add(key);
                }
            }
            for (String key : oldFileKeys) {
                projectFile.remove(key);
            }

            List<Path> files = projectFiles();
            projectFile.setProperty("files.count", String.valueOf(files.size()));
            for (int i = 0; i < files.size(); i++) {
                Path file = files.get(i);
                String prefix = "file." + i + ".";
                projectFile.setProperty(prefix + "path", root.relativize(file).toString());
                projectFile.setProperty(prefix + "size", String.valueOf(backend.size(file)));
                projectFile.setProperty(prefix + "modified", backend.modified(file));
            }

            Path logDir = root.resolve(PROJECT_META_DIR).resolve("logs");
            projectFile.setProperty("logs.dir", root.relativize(logDir).toString());

            saveProjectFile();
        }

        void seedDefaults() {
            for (PipelineStep step : StepCatalog.STEPS) {
                for (ParamDef param : step.params) {
                    params.putIfAbsent(step.id + "." + param.key, param.defaultValue);
                }
            }
            if ("00_sce/human_genes_38.p14.csv".equals(params.getProperty("annotate.genes_ids"))) {
                params.setProperty("annotate.genes_ids", "input/human_genes_38.p14.csv");
            }
        }

        void exportPipelineConfig(Path path) throws IOException {
            Properties export = pipelineConfigProperties(params);
            writeSortedProperties(export, path, "SingleCell Workbench pipeline config");
        }

        int importPipelineConfig(Path path) throws IOException {
            Properties input = new Properties();
            try (var reader = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
                input.load(reader);
            }
            Set<String> allowed = pipelineConfigProperties(new Properties()).stringPropertyNames();
            int imported = 0;
            for (String key : new TreeSet<>(input.stringPropertyNames())) {
                if ("pipeline.config.version".equals(key)) {
                    continue;
                }
                if (allowed.contains(key)) {
                    params.setProperty(key, input.getProperty(key, ""));
                    imported++;
                }
            }
            seedDefaults();
            return imported;
        }

        static Properties pipelineConfigProperties(Properties source) {
            Properties result = new Properties();
            result.setProperty("pipeline.config.version", "1");
            result.setProperty("app.rscript", source.getProperty("app.rscript", ""));
            for (PipelineStep step : StepCatalog.STEPS) {
                for (ParamDef param : step.params) {
                    String key = step.id + "." + param.key;
                    result.setProperty(key, source.getProperty(key, param.defaultValue));
                }
            }
            return result;
        }

        private static void writeSortedProperties(Properties properties, Path path, String header) throws IOException {
            StringBuilder output = new StringBuilder();
            output.append("# ").append(header).append(System.lineSeparator());
            for (String key : new TreeSet<>(properties.stringPropertyNames())) {
                output.append(key).append("=").append(properties.getProperty(key, "")).append(System.lineSeparator());
            }
            Files.writeString(path, output.toString(), StandardCharsets.UTF_8, StandardOpenOption.CREATE, StandardOpenOption.TRUNCATE_EXISTING);
        }

        void save() throws IOException {
            Path metaDir = root.resolve(PROJECT_META_DIR);
            backend.createDirectories(metaDir);
            java.io.StringWriter writer = new java.io.StringWriter();
            params.store(writer, "SingleCell Manager parameters");
            backend.writeString(metaDir.resolve(PARAMS_FILE), writer.toString());
        }

        private List<Path> projectFiles() throws IOException {
            return backend.walkFiles(root);
        }

        private void saveProjectFile() throws IOException {
            java.io.StringWriter writer = new java.io.StringWriter();
            projectFile.store(writer, "SingleCell Manager project state");
            backend.writeString(root.resolve(PROJECT_FILE), writer.toString());
        }
    }
}
