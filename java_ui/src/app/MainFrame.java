package app;

import java.awt.BorderLayout;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.Insets;
import java.awt.event.WindowAdapter;
import java.awt.event.WindowEvent;
import java.io.IOException;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicLong;
import javax.swing.BorderFactory;
import javax.swing.ButtonGroup;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JRadioButton;
import javax.swing.JSlider;
import javax.swing.JSpinner;
import javax.swing.JSplitPane;
import javax.swing.JTextField;
import javax.swing.JToggleButton;
import javax.swing.SpinnerNumberModel;
import javax.swing.SwingUtilities;
import javax.swing.UIManager;

/**
 * Main Swing window for the EP Root-Locus Explorer (zero external JARs).
 */
public final class MainFrame extends JFrame {

    private static final long serialVersionUID = 1L;

    private static final int SOLVER_COMPANION = 0;
    private static final int SOLVER_ABERTH = 1;
    private static final int SLIDER_SCALE = 100; // -10.00 to +10.00

    private static final String[] PRESETS = {
        "n=2 [1, 3]",
        "n=3 [12, 13, 15]",
        "Exact EP3 [-17/7, -10/7, 18/7]",
        "Control: 3-Pole Drone [-2, -3, -5]",
        "Control: Unstable Plant -> EP3 [-17/7, -10/7, 18/7]",
        "Control: Slow Plant [-0.1, -0.2, -4.0]",
        "Custom",
    };
    private static final int PRESET_CUSTOM_INDEX = 6;

    private final transient BridgeClient bridge;
    private final ComplexPlanePanel canvas;
    private final OscilloscopePanel oscilloscope;
    private final JSplitPane splitPane;

    private final JComboBox<String> presetCombo;
    private final JTextField polesField;
    private final JSlider reKSlider;
    private final JSpinner reKSpinner;
    private final JSlider imKSlider;
    private final JSpinner imKSpinner;
    private final JRadioButton companionRadio;
    private final JRadioButton aberthRadio;
    private final JToggleButton controlModeToggle;
    private final JCheckBox includeZeroCheck;
    private final JSpinner radiusSpinner;
    private final JSpinner turnsSpinner;
    private final JLabel statusLabel;

    private double[] currentPoles = {12.0, 13.0, 15.0};
    private boolean updatingControls;
    private String lastEpSummary = "none";
    private final AtomicLong stateEpoch = new AtomicLong(0L);

    public MainFrame(BridgeClient bridge) {
        super("EP Root-Locus Explorer");
        this.bridge = bridge;
        this.canvas = new ComplexPlanePanel();
        this.oscilloscope = new OscilloscopePanel();
        this.splitPane = new JSplitPane(JSplitPane.HORIZONTAL_SPLIT, canvas, oscilloscope);
        this.splitPane.setContinuousLayout(true);
        this.splitPane.setResizeWeight(0.62);
        this.splitPane.setDividerSize(0);
        this.oscilloscope.setVisible(false);

        setDefaultCloseOperation(DO_NOTHING_ON_CLOSE);
        setLayout(new BorderLayout(0, 0));

        presetCombo = new JComboBox<>(PRESETS);
        presetCombo.setSelectedIndex(1);

        polesField = new JTextField("12, 13, 15", 20);
        JButton applyPolesBtn = new JButton("Apply");

        reKSlider = new JSlider(-10 * SLIDER_SCALE, 10 * SLIDER_SCALE, 0);
        reKSpinner = new JSpinner(new SpinnerNumberModel(0.0, -1000.0, 1000.0, 0.05));
        imKSlider = new JSlider(-10 * SLIDER_SCALE, 10 * SLIDER_SCALE, 0);
        imKSpinner = new JSpinner(new SpinnerNumberModel(0.0, -1000.0, 1000.0, 0.05));

        companionRadio = new JRadioButton("Companion");
        aberthRadio = new JRadioButton("Aberth", true);
        ButtonGroup solverGroup = new ButtonGroup();
        solverGroup.add(companionRadio);
        solverGroup.add(aberthRadio);

        controlModeToggle = new JToggleButton("Control Mode");
        includeZeroCheck = new JCheckBox("Include Zero (z0)", true);
        includeZeroCheck.setEnabled(false);

        radiusSpinner = new JSpinner(new SpinnerNumberModel(0.5, 0.01, 100.0, 0.1));
        turnsSpinner = new JSpinner(new SpinnerNumberModel(3, 1, 10, 1));

        JButton sweepBtn = new JButton("Sweep Locus");
        JButton braidBtn = new JButton("Braiding Loop");
        JButton findEpBtn = new JButton("Find EPs");
        JButton fitBtn = new JButton("Auto-Fit");

        statusLabel = new JLabel("Ready");
        statusLabel.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
        statusLabel.setBorder(BorderFactory.createEmptyBorder(4, 10, 4, 10));

        JPanel controls = buildControlsPanel(
            applyPolesBtn, sweepBtn, braidBtn, findEpBtn, fitBtn
        );

        add(controls, BorderLayout.NORTH);
        add(splitPane, BorderLayout.CENTER);
        add(statusLabel, BorderLayout.SOUTH);

        wireEvents(applyPolesBtn, sweepBtn, braidBtn, findEpBtn, fitBtn);

        addWindowListener(new WindowAdapter() {
            @Override
            public void windowClosing(WindowEvent e) {
                if (MainFrame.this.bridge != null) {
                    MainFrame.this.bridge.close();
                }
                dispose();
            }
        });

        pack();
        setMinimumSize(new Dimension(960, 680));
        setLocationRelativeTo(null);

        canvas.setPoles(currentPoles);
        triggerSolveAndOverlays();
    }

    private JPanel buildControlsPanel(
        JButton applyPolesBtn,
        JButton sweepBtn,
        JButton braidBtn,
        JButton findEpBtn,
        JButton fitBtn
    ) {
        JPanel outer = new JPanel(new GridBagLayout());
        outer.setBorder(BorderFactory.createEmptyBorder(6, 8, 6, 8));
        GridBagConstraints gc = new GridBagConstraints();
        gc.insets = new Insets(2, 4, 2, 4);
        gc.fill = GridBagConstraints.HORIZONTAL;
        gc.gridy = 0;

        // Row 0: Presets + custom poles + solver toggle
        JPanel row0 = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0));
        row0.add(new JLabel("Preset:"));
        row0.add(presetCombo);
        row0.add(new JLabel("Poles a:"));
        row0.add(polesField);
        row0.add(applyPolesBtn);
        row0.add(new JLabel("  Solver:"));
        row0.add(companionRadio);
        row0.add(aberthRadio);
        gc.gridx = 0;
        gc.weightx = 1.0;
        outer.add(row0, gc);

        // Row 1: Re(K) and Im(K) sliders/spinners
        JPanel row1 = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0));
        reKSlider.setPreferredSize(new Dimension(170, 24));
        imKSlider.setPreferredSize(new Dimension(170, 24));
        reKSpinner.setPreferredSize(new Dimension(76, 24));
        imKSpinner.setPreferredSize(new Dimension(76, 24));
        row1.add(new JLabel("Re(K):"));
        row1.add(reKSlider);
        row1.add(reKSpinner);
        row1.add(new JLabel("  Im(K):"));
        row1.add(imKSlider);
        row1.add(imKSpinner);
        gc.gridy = 1;
        outer.add(row1, gc);

        // Row 2: Mode buttons + braiding parameters + Control Mode
        JPanel row2 = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0));
        radiusSpinner.setPreferredSize(new Dimension(64, 24));
        turnsSpinner.setPreferredSize(new Dimension(52, 24));
        row2.add(sweepBtn);
        row2.add(braidBtn);
        row2.add(findEpBtn);
        row2.add(fitBtn);
        row2.add(new JLabel("   Loop r:"));
        row2.add(radiusSpinner);
        row2.add(new JLabel("turns:"));
        row2.add(turnsSpinner);
        row2.add(new JLabel("   "));
        row2.add(controlModeToggle);
        row2.add(includeZeroCheck);
        gc.gridy = 2;
        outer.add(row2, gc);

        return outer;
    }

    private void wireEvents(
        JButton applyPolesBtn,
        JButton sweepBtn,
        JButton braidBtn,
        JButton findEpBtn,
        JButton fitBtn
    ) {
        presetCombo.addActionListener(e -> applyPreset(presetCombo.getSelectedIndex()));
        applyPolesBtn.addActionListener(e -> applyCustomPoles());
        polesField.addActionListener(e -> applyCustomPoles());

        reKSlider.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            double val = reKSlider.getValue() / (double) SLIDER_SCALE;
            updatingControls = true;
            reKSpinner.setValue(val);
            updatingControls = false;
            triggerSolve();
        });

        reKSpinner.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            double val = ((Number) reKSpinner.getValue()).doubleValue();
            int clamped = (int) Math.round(Math.max(-10.0, Math.min(10.0, val)) * SLIDER_SCALE);
            updatingControls = true;
            reKSlider.setValue(clamped);
            updatingControls = false;
            triggerSolve();
        });

        imKSlider.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            double val = imKSlider.getValue() / (double) SLIDER_SCALE;
            updatingControls = true;
            imKSpinner.setValue(val);
            updatingControls = false;
            triggerSolve();
        });

        imKSpinner.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            double val = ((Number) imKSpinner.getValue()).doubleValue();
            int clamped = (int) Math.round(Math.max(-10.0, Math.min(10.0, val)) * SLIDER_SCALE);
            updatingControls = true;
            imKSlider.setValue(clamped);
            updatingControls = false;
            triggerSolve();
        });

        companionRadio.addActionListener(e -> {
            stateEpoch.incrementAndGet();
            triggerSolve();
        });
        aberthRadio.addActionListener(e -> {
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        controlModeToggle.addActionListener(e -> {
            setControlModeEnabled(controlModeToggle.isSelected());
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        includeZeroCheck.addActionListener(e -> {
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        sweepBtn.addActionListener(e -> triggerSweep());
        braidBtn.addActionListener(e -> triggerBraid());
        findEpBtn.addActionListener(e -> triggerFindEp());
        fitBtn.addActionListener(e -> canvas.autoFit());
    }

    private void setControlModeEnabled(boolean enabled) {
        if (controlModeToggle.isSelected() != enabled) {
            controlModeToggle.setSelected(enabled);
        }
        canvas.setControlMode(enabled);
        includeZeroCheck.setEnabled(enabled);
        imKSlider.setEnabled(!enabled);
        imKSpinner.setEnabled(!enabled);

        if (enabled) {
            updatingControls = true;
            imKSlider.setValue(0);
            imKSpinner.setValue(0.0);
            updatingControls = false;

            if (!oscilloscope.isVisible()) {
                oscilloscope.setVisible(true);
                splitPane.setDividerSize(7);
                if (getWidth() < 1180) {
                    setSize(1240, Math.max(getHeight(), 700));
                }
                SwingUtilities.invokeLater(() -> splitPane.setDividerLocation(0.58));
            }
        } else {
            oscilloscope.clear();
            oscilloscope.setVisible(false);
            splitPane.setDividerSize(0);
        }
        splitPane.revalidate();
        splitPane.repaint();
    }

    private void applyPreset(int idx) {
        switch (idx) {
            case 0 -> {
                currentPoles = new double[] {1.0, 3.0};
                polesField.setText("1, 3");
                setK(-0.536, 0.0);
                radiusSpinner.setValue(0.2);
                turnsSpinner.setValue(1);
            }
            case 1 -> {
                currentPoles = new double[] {12.0, 13.0, 15.0};
                polesField.setText("12, 13, 15");
                setK(0.0, 0.0);
                radiusSpinner.setValue(0.5);
                turnsSpinner.setValue(2);
            }
            case 2 -> {
                currentPoles = new double[] {-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0};
                polesField.setText("-17/7, -10/7, 18/7");
                setK(-7.0, 0.0);
                radiusSpinner.setValue(0.5);
                turnsSpinner.setValue(3);
            }
            case 3 -> {
                currentPoles = new double[] {-2.0, -3.0, -5.0};
                polesField.setText("-2, -3, -5");
                setControlModeEnabled(true);
                setK(-0.0804, 0.0);
                radiusSpinner.setValue(0.3);
                turnsSpinner.setValue(1);
            }
            case 4 -> {
                currentPoles = new double[] {-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0};
                polesField.setText("-17/7, -10/7, 18/7");
                setControlModeEnabled(true);
                setK(-7.0, 0.0);
                radiusSpinner.setValue(0.5);
                turnsSpinner.setValue(3);
            }
            case 5 -> {
                currentPoles = new double[] {-0.1, -0.2, -4.0};
                polesField.setText("-0.1, -0.2, -4.0");
                setControlModeEnabled(true);
                setK(0.0, 0.0);
                radiusSpinner.setValue(0.2);
                turnsSpinner.setValue(1);
            }
            default -> {
                return;
            }
        }
        stateEpoch.incrementAndGet();
        lastEpSummary = "none";
        canvas.setPoles(currentPoles);
        canvas.clearOverlays();
        oscilloscope.clear();
        triggerSolveAndOverlays();
    }

    private void applyCustomPoles() {
        try {
            double[] parsed = parsePolesText(polesField.getText());
            currentPoles = parsed;
            presetCombo.setSelectedIndex(PRESET_CUSTOM_INDEX);
            stateEpoch.incrementAndGet();
            lastEpSummary = "none";
            canvas.setPoles(currentPoles);
            canvas.clearOverlays();
            oscilloscope.clear();
            triggerSolveAndOverlays();
        } catch (IllegalArgumentException ex) {
            JOptionPane.showMessageDialog(
                this,
                "Invalid poles list: " + ex.getMessage(),
                "Input Error",
                JOptionPane.ERROR_MESSAGE
            );
        }
    }

    private void setK(double re, double im) {
        updatingControls = true;
        reKSpinner.setValue(re);
        imKSpinner.setValue(im);
        reKSlider.setValue((int) Math.round(Math.max(-10.0, Math.min(10.0, re)) * SLIDER_SCALE));
        imKSlider.setValue((int) Math.round(Math.max(-10.0, Math.min(10.0, im)) * SLIDER_SCALE));
        updatingControls = false;
    }

    private int selectedMethod() {
        return companionRadio.isSelected() ? SOLVER_COMPANION : SOLVER_ABERTH;
    }

    private double getKRe() {
        return ((Number) reKSpinner.getValue()).doubleValue();
    }

    private double getKIm() {
        return ((Number) imKSpinner.getValue()).doubleValue();
    }

    private void triggerSolveAndOverlays() {
        triggerSolve();
        triggerSweep();
        triggerFindEp();
    }

    private void triggerSolve() {
        if (bridge == null) {
            return;
        }
        final long epoch = stateEpoch.get();
        final boolean isControl = controlModeToggle.isSelected();
        final boolean includeZero = includeZeroCheck.isSelected();
        double kRe = getKRe();
        double kIm = isControl ? 0.0 : getKIm();
        try {
            bridge.solveAsync(
                currentPoles, kRe, kIm, selectedMethod(),
                isControl, includeZero,
                resp -> {
                    if (epoch != stateEpoch.get()) {
                        return;
                    }
                    if (!resp.isOk()) {
                        statusLabel.setText("Error (solve): " + resp.message);
                        return;
                    }
                    canvas.setCurrentRoots(resp.roots);
                    if (isControl) {
                        oscilloscope.setTimeDomain(resp.timeDomain);
                    }
                    updateStatus(kRe, kIm, resp.latencyMs);
                }
            );
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (solve): " + ex.getMessage());
        }
    }

    private void triggerSweep() {
        if (bridge == null) {
            return;
        }
        final long epoch = stateEpoch.get();
        double kRe = getKRe();
        double kIm = getKIm();
        double kMin = Math.min(-10.0, kRe - 2.0);
        double kMax = Math.max(10.0, kRe + 2.0);
        try {
            bridge.sweepAsync(currentPoles, kMin, kMax, 400, selectedMethod(), resp -> {
                if (epoch != stateEpoch.get()) {
                    return;
                }
                if (!resp.isOk()) {
                    statusLabel.setText("Error (sweep): " + resp.message);
                    return;
                }
                canvas.setTrajectories(resp.trajectories);
                canvas.autoFit();
                updateStatus(kRe, kIm, resp.latencyMs);
            });
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (sweep): " + ex.getMessage());
        }
    }

    private void triggerBraid() {
        if (bridge == null) {
            return;
        }
        final long epoch = stateEpoch.get();
        double kRe = getKRe();
        double kIm = getKIm();
        double radius = ((Number) radiusSpinner.getValue()).doubleValue();
        int turns = ((Number) turnsSpinner.getValue()).intValue();
        try {
            bridge.braidAsync(currentPoles, kRe, kIm, radius, turns, 600, selectedMethod(), resp -> {
                if (epoch != stateEpoch.get()) {
                    return;
                }
                if (!resp.isOk()) {
                    statusLabel.setText("Error (braid): " + resp.message);
                    return;
                }
                canvas.setTrajectories(resp.trajectories);
                canvas.autoFit();
                updateStatus(kRe, kIm, resp.latencyMs);
            });
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (braid): " + ex.getMessage());
        }
    }

    private void triggerFindEp() {
        if (bridge == null) {
            return;
        }
        final long epoch = stateEpoch.get();
        double kRe = getKRe();
        double kIm = getKIm();
        try {
            bridge.findEpAsync(currentPoles, resp -> {
                if (epoch != stateEpoch.get()) {
                    return;
                }
                if (!resp.isOk()) {
                    statusLabel.setText("Error (find_ep): " + resp.message);
                    return;
                }
                canvas.setEpPoints(resp.epPoints);
                lastEpSummary = summarizeEps(resp.epPoints);
                updateStatus(kRe, kIm, resp.latencyMs);
            });
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (find_ep): " + ex.getMessage());
        }
    }

    private void updateStatus(double kRe, double kIm, double latencyMs) {
        statusLabel.setText(String.format(
            Locale.ROOT,
            "K = %.4f %+.4fi  |  EPs: %s  |  Latency: %.2f ms",
            kRe, kIm, lastEpSummary, latencyMs
        ));
    }

    private static String summarizeEps(List<BridgeClient.EpPoint> eps) {
        if (eps.isEmpty()) {
            return "none";
        }
        StringBuilder sb = new StringBuilder();
        int shown = Math.min(eps.size(), 4);
        for (int i = 0; i < shown; i++) {
            BridgeClient.EpPoint ep = eps.get(i);
            if (i > 0) {
                sb.append("; ");
            }
            sb.append(String.format(
                Locale.ROOT,
                "EP%d(K=%.3f, x=%.3f%+.3fi)",
                ep.order, ep.k, ep.re, ep.im
            ));
        }
        if (eps.size() > shown) {
            sb.append(" (+").append(eps.size() - shown).append(" more)");
        }
        return sb.toString();
    }

    private static double[] parsePolesText(String text) {
        if (text == null || text.trim().isEmpty()) {
            throw new IllegalArgumentException("Please enter comma-separated real poles");
        }
        String[] parts = text.split(",", -1);
        double[] values = new double[parts.length];
        for (int i = 0; i < parts.length; i++) {
            String tok = parts[i].trim();
            if (tok.isEmpty()) {
                throw new IllegalArgumentException("Empty pole entry");
            }
            if (tok.contains("/")) {
                String[] frac = tok.split("/");
                if (frac.length != 2) {
                    throw new IllegalArgumentException("Bad fraction: " + tok);
                }
                double num = Double.parseDouble(frac[0].trim());
                double den = Double.parseDouble(frac[1].trim());
                if (den == 0.0) {
                    throw new IllegalArgumentException("Division by zero: " + tok);
                }
                values[i] = num / den;
            } else {
                values[i] = Double.parseDouble(tok);
            }
            if (!Double.isFinite(values[i])) {
                throw new IllegalArgumentException("Non-finite value: " + tok);
            }
        }
        return values;
    }

    public static void main(String[] args) {
        SwingUtilities.invokeLater(() -> {
            try {
                UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName());
            } catch (Exception ignored) {
                // Fall back to default Swing L&F.
            }

            BridgeClient client;
            try {
                client = new BridgeClient();
            } catch (IOException ex) {
                JOptionPane.showMessageDialog(
                    null,
                    "Failed to start Python bridge daemon:\n" + ex.getMessage(),
                    "Startup Error",
                    JOptionPane.ERROR_MESSAGE
                );
                return;
            }

            MainFrame frame = new MainFrame(client);
            frame.setVisible(true);
        });
    }
}
