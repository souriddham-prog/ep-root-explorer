package app;

import java.awt.BorderLayout;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.GraphicsEnvironment;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.Insets;
import java.awt.Rectangle;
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
import javax.swing.Timer;
import javax.swing.UIManager;

/**
 * Main Swing window for the EP Root-Locus Explorer (zero external JARs).
 */
public final class MainFrame extends JFrame {

    private static final long serialVersionUID = 1L;

    private static final int SOLVER_COMPANION = 0;
    private static final int SOLVER_ABERTH = 1;
    private static final int SLIDER_SCALE = 100; // -10.00 to +10.00
    private static final int PSEUDOSPECTRUM_NX = 100;
    private static final int PSEUDOSPECTRUM_NY = 80;

    private static final String[] PRESETS = {
        "n=2 [1, 3]",
        "n=3 [12, 13, 15]",
        "Exact EP3 [-17/7, -10/7, 18/7]",
        "Control: 3-Pole Drone [-2, -3, -5]",
        "Control: Unstable Plant -> EP3 [-17/7, -10/7, 18/7]",
        "Control: Slow Plant [-0.1, -0.2, -4.0]",
        "Control: Exact EP4 [-24/5, -19/5, 11/5, 16/5]",
        "Control: Exact EP5 [-21/2, -19/2, 1/2, 3/2, 21/2]",
        "Control: Exact EP6 [-304/49, -192/49, -129/49, 81/49, 144/49, 256/49]",
        "Custom",
    };
    private static final int PRESET_CUSTOM_INDEX = 9;

    private final transient BridgeClient bridge;
    private final ComplexPlanePanel canvas;
    private final OscilloscopePanel oscilloscope;
    private final JSplitPane splitPane;
    private final Timer pseudospectrumTimer;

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
    private final JSpinner delaySpinner;
    private final JSpinner uMaxSpinner;
    private final JCheckBox pseudospectraCheck;
    private final JCheckBox literalFpBitsCheck;
    private final JSpinner radiusSpinner;
    private final JSpinner turnsSpinner;
    private final JLabel statusLabel;

    private double[] currentPoles = {12.0, 13.0, 15.0};
    private double[] currentQ;
    private boolean usingCustomQ;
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
        this.splitPane.setResizeWeight(0.58);
        this.splitPane.setDividerSize(0);
        this.oscilloscope.setVisible(false);

        this.pseudospectrumTimer = new Timer(120, e -> fetchPseudospectrum());
        this.pseudospectrumTimer.setRepeats(false);

        setDefaultCloseOperation(DO_NOTHING_ON_CLOSE);
        setLayout(new BorderLayout(0, 0));

        presetCombo = new JComboBox<>(PRESETS);
        presetCombo.setSelectedIndex(1);

        polesField = new JTextField("12, 13, 15", 20);
        JButton applyPolesBtn = new JButton("Apply");

        reKSlider = new JSlider(-10 * SLIDER_SCALE, 10 * SLIDER_SCALE, 0);
        reKSpinner = new JSpinner(new SpinnerNumberModel(0.0, -1000.0, 1000.0, 0.01));
        reKSpinner.setEditor(new JSpinner.NumberEditor(reKSpinner, "0.####"));
        imKSlider = new JSlider(-10 * SLIDER_SCALE, 10 * SLIDER_SCALE, 0);
        imKSpinner = new JSpinner(new SpinnerNumberModel(0.0, -1000.0, 1000.0, 0.01));
        imKSpinner.setEditor(new JSpinner.NumberEditor(imKSpinner, "0.####"));

        companionRadio = new JRadioButton("Companion");
        aberthRadio = new JRadioButton("Aberth", true);
        ButtonGroup solverGroup = new ButtonGroup();
        solverGroup.add(companionRadio);
        solverGroup.add(aberthRadio);

        controlModeToggle = new JToggleButton("Control Mode");
        includeZeroCheck = new JCheckBox("Include Zero (z0)", true);
        includeZeroCheck.setEnabled(false);

        delaySpinner = new JSpinner(new SpinnerNumberModel(0.0, 0.0, 5.0, 0.05));
        delaySpinner.setEditor(new JSpinner.NumberEditor(delaySpinner, "0.00"));
        delaySpinner.setToolTipText("Loop time delay \u03C4 in seconds (0.00 = delay-free)");
        delaySpinner.setEnabled(false);

        uMaxSpinner = new JSpinner(new SpinnerNumberModel(0.0, 0.0, 10000.0, 10.0));
        uMaxSpinner.setEditor(new JSpinner.NumberEditor(uMaxSpinner, "0.#"));
        uMaxSpinner.setToolTipText(
            "Max plant input magnitude u_max (0 = unlimited; e.g. steady-state u_ss = 30 for [-2, -3, -5])"
        );
        uMaxSpinner.setEnabled(false);

        pseudospectraCheck = new JCheckBox("Pseudospectra", false);
        pseudospectraCheck.setToolTipText(
            "Heatmap renders the undelayed rank-one resolvent ||(zI - M)^(-1)||_2; "
            + "yellow dots show true delayed roots when \u03C4 > 0."
        );

        literalFpBitsCheck = new JCheckBox("Literal FP Bits", false);
        literalFpBitsCheck.setToolTipText(
            "Send resolve_input_bits=true to inspect IEEE-754 input-rounding splits on high-order EP presets"
        );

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
        canvas.setOnViewSettled(this::schedulePseudospectrum);

        addWindowListener(new WindowAdapter() {
            @Override
            public void windowClosing(WindowEvent e) {
                pseudospectrumTimer.stop();
                if (MainFrame.this.bridge != null) {
                    MainFrame.this.bridge.close();
                }
                dispose();
            }
        });

        pack();
        Rectangle maxBounds = GraphicsEnvironment.getLocalGraphicsEnvironment().getMaximumWindowBounds();
        int maxW = Math.max(400, maxBounds.width - 16);
        int maxH = Math.max(300, maxBounds.height - 16);
        setMinimumSize(new Dimension(Math.min(1020, maxW), Math.min(700, maxH)));
        int targetW = Math.min(getWidth(), maxW);
        int targetH = Math.min(getHeight(), maxH);
        setSize(targetW, targetH);
        setLocation(
            maxBounds.x + (maxBounds.width - targetW) / 2,
            maxBounds.y + (maxBounds.height - targetH) / 2
        );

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
        reKSpinner.setPreferredSize(new Dimension(94, 24));
        imKSpinner.setPreferredSize(new Dimension(94, 24));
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
        delaySpinner.setPreferredSize(new Dimension(64, 24));
        uMaxSpinner.setPreferredSize(new Dimension(76, 24));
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

        // Row 3: v3.0 Control / Non-normal options
        JPanel row3 = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0));
        row3.add(new JLabel("Delay \u03C4 (s):"));
        row3.add(delaySpinner);
        row3.add(new JLabel("  u_max (input):"));
        row3.add(uMaxSpinner);
        row3.add(new JLabel("   "));
        row3.add(pseudospectraCheck);
        row3.add(literalFpBitsCheck);
        gc.gridy = 3;
        outer.add(row3, gc);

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
            stateEpoch.incrementAndGet();
            triggerSolve();
            schedulePseudospectrum();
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
            stateEpoch.incrementAndGet();
            triggerSolve();
            schedulePseudospectrum();
        });

        imKSlider.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            double val = imKSlider.getValue() / (double) SLIDER_SCALE;
            updatingControls = true;
            imKSpinner.setValue(val);
            updatingControls = false;
            stateEpoch.incrementAndGet();
            triggerSolve();
            schedulePseudospectrum();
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
            stateEpoch.incrementAndGet();
            triggerSolve();
            schedulePseudospectrum();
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
            schedulePseudospectrum();
        });

        includeZeroCheck.addActionListener(e -> {
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        delaySpinner.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        uMaxSpinner.addChangeListener(e -> {
            if (updatingControls) {
                return;
            }
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        pseudospectraCheck.addActionListener(e -> {
            if (pseudospectraCheck.isSelected()) {
                schedulePseudospectrum();
            } else {
                pseudospectrumTimer.stop();
                canvas.setPseudospectrum(null);
            }
        });

        literalFpBitsCheck.addActionListener(e -> {
            stateEpoch.incrementAndGet();
            triggerSolve();
        });

        sweepBtn.addActionListener(e -> triggerSweep());
        braidBtn.addActionListener(e -> triggerBraid());
        findEpBtn.addActionListener(e -> triggerFindEp());
        fitBtn.addActionListener(e -> {
            canvas.autoFit();
            schedulePseudospectrum();
        });
    }

    private void setControlModeEnabled(boolean enabled) {
        if (controlModeToggle.isSelected() != enabled) {
            controlModeToggle.setSelected(enabled);
        }
        canvas.setControlMode(enabled);
        includeZeroCheck.setEnabled(enabled);
        delaySpinner.setEnabled(enabled);
        uMaxSpinner.setEnabled(enabled);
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
                Rectangle maxBounds = GraphicsEnvironment.getLocalGraphicsEnvironment().getMaximumWindowBounds();
                int maxW = Math.max(400, maxBounds.width - 16);
                int maxH = Math.max(300, maxBounds.height - 16);
                int nextW = Math.min(Math.max(getWidth(), 1280), maxW);
                int nextH = Math.min(Math.max(getHeight(), 720), maxH);
                if (nextW != getWidth() || nextH != getHeight()) {
                    setSize(nextW, nextH);
                    setLocation(
                        maxBounds.x + (maxBounds.width - nextW) / 2,
                        maxBounds.y + (maxBounds.height - nextH) / 2
                    );
                }
                SwingUtilities.invokeLater(() -> splitPane.setDividerLocation(0.56));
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
        boolean isEpnPreset = false;
        switch (idx) {
            case 0 -> {
                currentPoles = new double[] {1.0, 3.0};
                polesField.setText("1, 3");
                resetLinearFeedbackAndSim();
                setK(-0.536, 0.0);
                radiusSpinner.setValue(0.2);
                turnsSpinner.setValue(1);
            }
            case 1 -> {
                currentPoles = new double[] {12.0, 13.0, 15.0};
                polesField.setText("12, 13, 15");
                resetLinearFeedbackAndSim();
                setK(0.0, 0.0);
                radiusSpinner.setValue(0.5);
                turnsSpinner.setValue(2);
            }
            case 2 -> {
                currentPoles = new double[] {-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0};
                polesField.setText("-17/7, -10/7, 18/7");
                resetLinearFeedbackAndSim();
                setK(-7.0, 0.0);
                radiusSpinner.setValue(0.5);
                turnsSpinner.setValue(3);
            }
            case 3 -> {
                currentPoles = new double[] {-2.0, -3.0, -5.0};
                polesField.setText("-2, -3, -5");
                resetLinearFeedbackAndSim();
                setControlModeEnabled(true);
                setK(-0.0804, 0.0);
                radiusSpinner.setValue(0.3);
                turnsSpinner.setValue(1);
            }
            case 4 -> {
                currentPoles = new double[] {-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0};
                polesField.setText("-17/7, -10/7, 18/7");
                resetLinearFeedbackAndSim();
                setControlModeEnabled(true);
                setK(-7.0, 0.0);
                radiusSpinner.setValue(0.5);
                turnsSpinner.setValue(3);
            }
            case 5 -> {
                currentPoles = new double[] {-0.1, -0.2, -4.0};
                polesField.setText("-0.1, -0.2, -4.0");
                resetLinearFeedbackAndSim();
                setControlModeEnabled(true);
                setK(0.0, 0.0);
                radiusSpinner.setValue(0.2);
                turnsSpinner.setValue(1);
            }
            case 6 -> {
                currentPoles = new double[] {-24.0 / 5.0, -19.0 / 5.0, 11.0 / 5.0, 16.0 / 5.0};
                polesField.setText("-24/5, -19/5, 11/5, 16/5");
                resetSimParams();
                setControlModeEnabled(true);
                setK(25.0, 0.0);
                radiusSpinner.setValue(0.2);
                turnsSpinner.setValue(4);
                isEpnPreset = true;
            }
            case 7 -> {
                currentPoles = new double[] {-21.0 / 2.0, -19.0 / 2.0, 1.0 / 2.0, 3.0 / 2.0, 21.0 / 2.0};
                polesField.setText("-21/2, -19/2, 1/2, 3/2, 21/2");
                resetSimParams();
                setControlModeEnabled(true);
                setK(-151.0, 0.0);
                radiusSpinner.setValue(0.2);
                turnsSpinner.setValue(5);
                isEpnPreset = true;
            }
            case 8 -> {
                currentPoles = new double[] {
                    -304.0 / 49.0, -192.0 / 49.0, -129.0 / 49.0,
                    81.0 / 49.0, 144.0 / 49.0, 256.0 / 49.0
                };
                polesField.setText("-304/49, -192/49, -129/49, 81/49, 144/49, 256/49");
                resetSimParams();
                setControlModeEnabled(true);
                setK(49.0, 0.0);
                radiusSpinner.setValue(0.1);
                turnsSpinner.setValue(6);
                isEpnPreset = true;
            }
            default -> {
                return;
            }
        }
        stateEpoch.incrementAndGet();
        lastEpSummary = "none";
        canvas.setPoles(currentPoles);
        canvas.clearOverlays();
        canvas.setPseudospectrum(null);
        oscilloscope.clear();
        if (isEpnPreset) {
            loadEpnPresetDesign();
        } else {
            triggerSolveAndOverlays();
        }
    }

    private void resetLinearFeedbackAndSim() {
        usingCustomQ = false;
        currentQ = null;
        resetSimParams();
    }

    private void resetSimParams() {
        updatingControls = true;
        delaySpinner.setValue(0.0);
        uMaxSpinner.setValue(0.0);
        updatingControls = false;
    }

    private void loadEpnPresetDesign() {
        if (bridge == null) {
            return;
        }
        final long epoch = stateEpoch.get();
        final double[] polesSnapshot = currentPoles.clone();
        try {
            bridge.constructEpnAsync(polesSnapshot, resp -> {
                if (epoch != stateEpoch.get()) {
                    return;
                }
                if (!resp.isOk() || resp.epnDesign == null) {
                    statusLabel.setText("Error (construct_epn): " + resp.message);
                    return;
                }
                BridgeClient.EpnDesignResult design = resp.epnDesign;
                currentQ = design.q.clone();
                usingCustomQ = true;
                setK(design.kEp, 0.0);
                lastEpSummary = String.format(
                    Locale.ROOT,
                    "Exact EP%d (K=%.4f, s_EP=%.4f, deg Q=%d)",
                    design.n, design.kEp, design.c, design.q.length - 1
                );
                canvas.autoFit();
                triggerSolve();
                triggerFindEp();
                schedulePseudospectrum();
            });
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (construct_epn): " + ex.getMessage());
        }
    }

    private void applyCustomPoles() {
        try {
            double[] parsed = parsePolesText(polesField.getText());
            currentPoles = parsed;
            usingCustomQ = false;
            currentQ = null;
            presetCombo.setSelectedIndex(PRESET_CUSTOM_INDEX);
            stateEpoch.incrementAndGet();
            lastEpSummary = "none";
            canvas.setPoles(currentPoles);
            canvas.clearOverlays();
            canvas.setPseudospectrum(null);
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

    private double[] effectiveControlQ() {
        if (usingCustomQ && currentQ != null && currentQ.length >= 2) {
            return currentQ;
        }
        return linearQ(currentPoles);
    }

    private static double[] linearQ(double[] poles) {
        double sum = 0.0;
        for (double p : poles) {
            sum += p;
        }
        return new double[] {-sum, 1.0};
    }

    private double getDelayTau() {
        return ((Number) delaySpinner.getValue()).doubleValue();
    }

    private double getUMax() {
        return ((Number) uMaxSpinner.getValue()).doubleValue();
    }

    private void triggerSolveAndOverlays() {
        triggerSolve();
        triggerSweep();
        triggerFindEp();
        schedulePseudospectrum();
    }

    private void triggerSolve() {
        if (bridge == null) {
            return;
        }
        final long epoch = stateEpoch.get();
        final boolean isControl = controlModeToggle.isSelected();
        final boolean includeZero = includeZeroCheck.isSelected();
        final boolean resolveBits = literalFpBitsCheck.isSelected();
        double kRe = getKRe();
        double kIm = isControl ? 0.0 : getKIm();
        double[] q = isControl ? effectiveControlQ() : (usingCustomQ ? currentQ : null);
        double tau = isControl ? getDelayTau() : 0.0;
        double uMax = isControl ? getUMax() : 0.0;
        try {
            bridge.solveAsync(
                currentPoles, kRe, kIm, selectedMethod(),
                isControl, includeZero,
                q, tau, uMax, isControl, resolveBits,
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
                        oscilloscope.setRobustness(resp.robustness);
                    }
                    updateStatus(kRe, kIm, resp.latencyMs);
                }
            );
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (solve): " + ex.getMessage());
        }
    }

    private void schedulePseudospectrum() {
        if (!pseudospectraCheck.isSelected()) {
            return;
        }
        pseudospectrumTimer.restart();
    }

    private void fetchPseudospectrum() {
        if (bridge == null || !pseudospectraCheck.isSelected()) {
            return;
        }
        final long epoch = stateEpoch.get();
        final boolean isControl = controlModeToggle.isSelected();
        double kRe = getKRe();
        double kIm = isControl ? 0.0 : getKIm();
        double[] q = isControl ? effectiveControlQ() : (usingCustomQ ? currentQ : null);
        double[] bounds = canvas.getVisibleBounds();
        try {
            bridge.pseudospectrumAsync(
                currentPoles, q, kRe, kIm,
                bounds[0], bounds[1], bounds[2], bounds[3],
                PSEUDOSPECTRUM_NX, PSEUDOSPECTRUM_NY,
                resp -> {
                    if (epoch != stateEpoch.get() || !pseudospectraCheck.isSelected()) {
                        return;
                    }
                    if (!resp.isOk()) {
                        statusLabel.setText("Error (pseudospectrum): " + resp.message);
                        return;
                    }
                    canvas.setPseudospectrum(resp.pseudospectrum);
                }
            );
        } catch (IllegalArgumentException ex) {
            statusLabel.setText("Error (pseudospectrum): " + ex.getMessage());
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
                schedulePseudospectrum();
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
                schedulePseudospectrum();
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
        double[] q = (usingCustomQ && currentQ != null && currentQ.length >= 2) ? currentQ : null;
        try {
            bridge.findEpAsync(currentPoles, q, resp -> {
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
