package app;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.FontMetrics;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.Point;
import java.awt.RenderingHints;
import java.awt.Stroke;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.util.Collections;
import java.util.List;
import java.util.Locale;
import javax.swing.JPanel;

/**
 * Interactive anti-aliased complex-plane canvas for EP root-locus visualization.
 *
 * Supports drag-to-pan, mouse-wheel zoom centered at the cursor, double-click
 * auto-fit, and renders real poles a_i, zero S = sum(a_i), continuous root
 * trajectories, active roots at K, and EP2/EP3 markers.
 */
public final class ComplexPlanePanel extends JPanel {

    private static final long serialVersionUID = 1L;
    private static final int MAX_TICKS = 256;
    private static final double MAX_ABS_COORD = 1.0e12;
    private static final double MIN_PIXELS_PER_UNIT = 1.0e-6;
    private static final double MAX_PIXELS_PER_UNIT = 1.0e6;

    private static final Color BG_COLOR = new Color(20, 24, 33);
    private static final Color GRID_COLOR = new Color(42, 49, 64);
    private static final Color AXIS_COLOR = new Color(115, 130, 158);
    private static final Color LABEL_COLOR = new Color(170, 182, 204);
    private static final Color POLE_COLOR = new Color(240, 244, 250);
    private static final Color ZERO_COLOR = new Color(120, 220, 185);
    private static final Color ROOT_COLOR = new Color(255, 220, 90);
    private static final Color EP2_COLOR = new Color(255, 110, 95);
    private static final Color EP3_COLOR = new Color(255, 80, 220);
    private static final Color RHP_SHADE_COLOR = new Color(255, 60, 60, 25);
    private static final Color RHP_LABEL_COLOR = new Color(255, 120, 120, 195);
    private static final Color DAMPING_RAY_COLOR = new Color(110, 215, 255, 140);

    private static final Color[] BRANCH_PALETTE = {
        new Color(92, 184, 255),
        new Color(255, 152, 84),
        new Color(124, 232, 146),
        new Color(206, 136, 255),
        new Color(255, 108, 168),
        new Color(90, 226, 226),
        new Color(248, 224, 110),
        new Color(164, 186, 255),
    };

    private double[] poles = new double[0];
    private transient List<List<BridgeClient.ComplexPoint>> trajectories = Collections.emptyList();
    private transient List<BridgeClient.ComplexPoint> currentRoots = Collections.emptyList();
    private transient List<BridgeClient.EpPoint> epPoints = Collections.emptyList();
    private transient BridgeClient.PseudospectrumGrid pseudospectrum;
    private transient BridgeClient.PseudospectrumGrid cachedPseudospectrumGrid;
    private transient BufferedImage pseudospectrumImage;
    private transient Runnable onViewSettled;

    private double centerRe = 0.0;
    private double centerIm = 0.0;
    private double pixelsPerUnit = 60.0;
    private boolean controlMode;
    private boolean draggedSincePress;
    private Point lastDragPoint;

    public ComplexPlanePanel() {
        setPreferredSize(new Dimension(820, 620));
        setBackground(BG_COLOR);
        setDoubleBuffered(true);

        MouseAdapter mouse = new MouseAdapter() {
            @Override
            public void mousePressed(MouseEvent e) {
                lastDragPoint = e.getPoint();
                draggedSincePress = false;
            }

            @Override
            public void mouseDragged(MouseEvent e) {
                if (lastDragPoint == null) {
                    lastDragPoint = e.getPoint();
                    return;
                }
                int dx = e.getX() - lastDragPoint.x;
                int dy = e.getY() - lastDragPoint.y;
                if (dx != 0 || dy != 0) {
                    draggedSincePress = true;
                }
                centerRe -= dx / pixelsPerUnit;
                centerIm += dy / pixelsPerUnit;
                lastDragPoint = e.getPoint();
                repaint();
            }

            @Override
            public void mouseReleased(MouseEvent e) {
                boolean notify = draggedSincePress;
                lastDragPoint = null;
                draggedSincePress = false;
                if (notify) {
                    notifyViewSettled();
                }
            }

            @Override
            public void mouseClicked(MouseEvent e) {
                if (e.getClickCount() == 2) {
                    autoFit();
                    notifyViewSettled();
                }
            }

            @Override
            public void mouseWheelMoved(MouseWheelEvent e) {
                double reBefore = screenToRe(e.getX());
                double imBefore = screenToIm(e.getY());
                double factor = e.getWheelRotation() < 0 ? 1.18 : (1.0 / 1.18);
                pixelsPerUnit = Math.max(0.5, Math.min(1.0e6, pixelsPerUnit * factor));
                double reAfter = screenToRe(e.getX());
                double imAfter = screenToIm(e.getY());
                centerRe += (reBefore - reAfter);
                centerIm += (imBefore - imAfter);
                repaint();
                notifyViewSettled();
            }
        };
        addMouseListener(mouse);
        addMouseMotionListener(mouse);
        addMouseWheelListener(mouse);
    }

    public void setControlMode(boolean controlMode) {
        this.controlMode = controlMode;
        repaint();
    }

    public boolean isControlMode() {
        return controlMode;
    }

    public void setPoles(double[] poles) {
        this.poles = poles == null ? new double[0] : poles.clone();
        repaint();
    }

    public void setTrajectories(List<List<BridgeClient.ComplexPoint>> trajectories) {
        this.trajectories = trajectories == null ? Collections.emptyList() : trajectories;
        repaint();
    }

    public void setCurrentRoots(List<BridgeClient.ComplexPoint> roots) {
        this.currentRoots = roots == null ? Collections.emptyList() : roots;
        repaint();
    }

    public void setEpPoints(List<BridgeClient.EpPoint> epPoints) {
        this.epPoints = epPoints == null ? Collections.emptyList() : epPoints;
        repaint();
    }

    public void setPseudospectrum(BridgeClient.PseudospectrumGrid grid) {
        this.pseudospectrum = grid;
        if (grid != cachedPseudospectrumGrid) {
            cachedPseudospectrumGrid = null;
            pseudospectrumImage = null;
        }
        repaint();
    }

    public void setOnViewSettled(Runnable listener) {
        this.onViewSettled = listener;
    }

    public double[] getVisibleBounds() {
        int w = getWidth() > 0 ? getWidth() : getPreferredSize().width;
        int h = getHeight() > 0 ? getHeight() : getPreferredSize().height;
        double halfRe = (w * 0.5) / pixelsPerUnit;
        double halfIm = (h * 0.5) / pixelsPerUnit;
        return new double[] {
            centerRe - halfRe,
            centerRe + halfRe,
            centerIm - halfIm,
            centerIm + halfIm,
        };
    }

    private void notifyViewSettled() {
        if (onViewSettled != null) {
            onViewSettled.run();
        }
    }

    public void clearOverlays() {
        this.trajectories = Collections.emptyList();
        this.epPoints = Collections.emptyList();
        repaint();
    }

    public void autoFit() {
        double minRe = Double.POSITIVE_INFINITY;
        double maxRe = Double.NEGATIVE_INFINITY;
        double minIm = Double.POSITIVE_INFINITY;
        double maxIm = Double.NEGATIVE_INFINITY;

        for (double p : poles) {
            if (Double.isFinite(p) && Math.abs(p) <= MAX_ABS_COORD) {
                minRe = Math.min(minRe, p);
                maxRe = Math.max(maxRe, p);
                minIm = Math.min(minIm, 0.0);
                maxIm = Math.max(maxIm, 0.0);
            }
        }
        for (BridgeClient.ComplexPoint r : currentRoots) {
            if (Double.isFinite(r.re) && Double.isFinite(r.im)
                    && Math.abs(r.re) <= MAX_ABS_COORD && Math.abs(r.im) <= MAX_ABS_COORD) {
                minRe = Math.min(minRe, r.re);
                maxRe = Math.max(maxRe, r.re);
                minIm = Math.min(minIm, r.im);
                maxIm = Math.max(maxIm, r.im);
            }
        }
        for (List<BridgeClient.ComplexPoint> branch : trajectories) {
            for (BridgeClient.ComplexPoint pt : branch) {
                if (Double.isFinite(pt.re) && Double.isFinite(pt.im)
                        && Math.abs(pt.re) <= MAX_ABS_COORD && Math.abs(pt.im) <= MAX_ABS_COORD) {
                    minRe = Math.min(minRe, pt.re);
                    maxRe = Math.max(maxRe, pt.re);
                    minIm = Math.min(minIm, pt.im);
                    maxIm = Math.max(maxIm, pt.im);
                }
            }
        }
        for (BridgeClient.EpPoint ep : epPoints) {
            if (Double.isFinite(ep.re) && Double.isFinite(ep.im)
                    && Math.abs(ep.re) <= MAX_ABS_COORD && Math.abs(ep.im) <= MAX_ABS_COORD) {
                minRe = Math.min(minRe, ep.re);
                maxRe = Math.max(maxRe, ep.re);
                minIm = Math.min(minIm, ep.im);
                maxIm = Math.max(maxIm, ep.im);
            }
        }

        if (!Double.isFinite(minRe) || !Double.isFinite(maxRe)
                || !Double.isFinite(minIm) || !Double.isFinite(maxIm)) {
            centerRe = 0.0;
            centerIm = 0.0;
            pixelsPerUnit = 60.0;
            repaint();
            return;
        }

        double spanRe = Math.max(1.0, maxRe - minRe);
        double spanIm = Math.max(1.0, maxIm - minIm);
        double nextCenterRe = 0.5 * (minRe + maxRe);
        double nextCenterIm = 0.5 * (minIm + maxIm);

        double w = Math.max(100, getWidth() - 80);
        double h = Math.max(100, getHeight() - 80);
        double nextScale = Math.min(w / (spanRe * 1.25), h / (spanIm * 1.25));
        if (!Double.isFinite(nextCenterRe) || !Double.isFinite(nextCenterIm) || !Double.isFinite(nextScale)) {
            centerRe = 0.0;
            centerIm = 0.0;
            pixelsPerUnit = 60.0;
        } else {
            centerRe = nextCenterRe;
            centerIm = nextCenterIm;
            pixelsPerUnit = Math.max(MIN_PIXELS_PER_UNIT, Math.min(MAX_PIXELS_PER_UNIT, nextScale));
        }
        repaint();
    }

    private double reToScreen(double re) {
        return getWidth() * 0.5 + (re - centerRe) * pixelsPerUnit;
    }

    private double imToScreen(double im) {
        return getHeight() * 0.5 - (im - centerIm) * pixelsPerUnit;
    }

    private double screenToRe(double x) {
        return centerRe + (x - getWidth() * 0.5) / pixelsPerUnit;
    }

    private double screenToIm(double y) {
        return centerIm - (y - getHeight() * 0.5) / pixelsPerUnit;
    }

    @Override
    protected void paintComponent(Graphics g) {
        super.paintComponent(g);
        Graphics2D g2 = (Graphics2D) g.create();
        try {
            g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g2.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);

            drawPseudospectrum(g2);
            drawGridAndAxes(g2);
            if (controlMode) {
                drawControlOverlay(g2);
            }
            drawTrajectories(g2);
            drawPolesAndZero(g2);
            drawEpMarkers(g2);
            drawCurrentRoots(g2);
            drawLegend(g2);
        } finally {
            g2.dispose();
        }
    }

    private void drawPseudospectrum(Graphics2D g2) {
        BridgeClient.PseudospectrumGrid grid = this.pseudospectrum;
        if (grid == null || grid.nx < 2 || grid.ny < 2 || grid.log10Res == null) {
            return;
        }
        if (grid != cachedPseudospectrumGrid || pseudospectrumImage == null) {
            pseudospectrumImage = buildPseudospectrumImage(grid);
            cachedPseudospectrumGrid = grid;
        }
        if (pseudospectrumImage == null) {
            return;
        }
        double sx0 = reToScreen(grid.reMin);
        double sx1 = reToScreen(grid.reMax);
        double sy0 = imToScreen(grid.imMax);
        double sy1 = imToScreen(grid.imMin);
        if (!Double.isFinite(sx0) || !Double.isFinite(sx1)
                || !Double.isFinite(sy0) || !Double.isFinite(sy1)) {
            return;
        }
        double drawW = sx1 - sx0;
        double drawH = sy1 - sy0;
        if (drawW <= 1.0 || drawH <= 1.0) {
            return;
        }
        Object prevInterp = g2.getRenderingHint(RenderingHints.KEY_INTERPOLATION);
        g2.setRenderingHint(
            RenderingHints.KEY_INTERPOLATION,
            RenderingHints.VALUE_INTERPOLATION_BILINEAR
        );
        g2.drawImage(
            pseudospectrumImage,
            (int) Math.floor(sx0),
            (int) Math.floor(sy0),
            (int) Math.ceil(drawW),
            (int) Math.ceil(drawH),
            null
        );
        if (prevInterp != null) {
            g2.setRenderingHint(RenderingHints.KEY_INTERPOLATION, prevInterp);
        }
    }

    private static BufferedImage buildPseudospectrumImage(BridgeClient.PseudospectrumGrid grid) {
        int nx = grid.nx;
        int ny = grid.ny;
        if (grid.log10Res.length < nx * ny) {
            return null;
        }
        BufferedImage img = new BufferedImage(nx, ny, BufferedImage.TYPE_INT_ARGB);
        for (int iy = 0; iy < ny; iy++) {
            int py = ny - 1 - iy;
            int rowOffset = iy * nx;
            for (int ix = 0; ix < nx; ix++) {
                double v = grid.log10Res[rowOffset + ix];
                if (!Double.isFinite(v)) {
                    img.setRGB(ix, py, 0);
                    continue;
                }
                double clamped = Math.max(0.0, Math.min(6.0, v));
                double t = clamped / 6.0;
                double frac = clamped - Math.floor(clamped);
                double contourDist = Math.min(frac, 1.0 - frac);
                boolean onContour = clamped >= 0.9 && contourDist < 0.06;

                int r;
                int g;
                int b;
                if (t < 0.35) {
                    double u = t / 0.35;
                    r = (int) Math.round(28 + u * (24 - 28));
                    g = (int) Math.round(42 + u * (138 - 42));
                    b = (int) Math.round(98 + u * (178 - 98));
                } else if (t < 0.70) {
                    double u = (t - 0.35) / 0.35;
                    r = (int) Math.round(24 + u * (238 - 24));
                    g = (int) Math.round(138 + u * (176 - 138));
                    b = (int) Math.round(178 + u * (64 - 178));
                } else {
                    double u = (t - 0.70) / 0.30;
                    r = (int) Math.round(238 + u * (255 - 238));
                    g = (int) Math.round(176 + u * (78 - 176));
                    b = (int) Math.round(64 + u * (148 - 64));
                }

                int alpha = (int) Math.round(18 + 146 * Math.pow(t, 0.85));
                if (onContour) {
                    r = Math.min(255, r + 42);
                    g = Math.min(255, g + 42);
                    b = Math.min(255, b + 42);
                    alpha = Math.min(210, alpha + 38);
                }
                int argb = (alpha << 24) | (r << 16) | (g << 8) | b;
                img.setRGB(ix, py, argb);
            }
        }
        return img;
    }

    private void drawControlOverlay(Graphics2D g2) {
        int w = getWidth();
        int h = getHeight();
        double ox = reToScreen(0.0);
        double oy = imToScreen(0.0);
        if (!Double.isFinite(ox) || !Double.isFinite(oy)) {
            return;
        }

        if (ox < w) {
            double shadeX = Math.max(0.0, ox);
            g2.setColor(RHP_SHADE_COLOR);
            g2.fill(new Rectangle2D.Double(shadeX, 0.0, w - shadeX, h));

            Font labelFont = new Font(Font.MONOSPACED, Font.BOLD, 12);
            g2.setFont(labelFont);
            FontMetrics fm = g2.getFontMetrics();
            String label = "UNSTABLE (RHP)";
            int textW = fm.stringWidth(label);
            double rhpWidth = w - shadeX;
            if (rhpWidth >= textW + 20.0) {
                g2.setColor(RHP_LABEL_COLOR);
                double labelX = Math.max(shadeX + 10.0, w - textW - 14.0);
                // Place cleanly in the upper-right of the RHP, below the top-left legend strip.
                g2.drawString(label, (float) labelX, 48.0f);
            }
        }

        double maxSpan = Math.max(
            Math.hypot(ox, oy),
            Math.hypot(ox, h - oy)
        ) + 20.0;
        if (!Double.isFinite(maxSpan) || maxSpan <= 0.0) {
            return;
        }

        Stroke prev = g2.getStroke();
        g2.setColor(DAMPING_RAY_COLOR);
        g2.setStroke(new BasicStroke(
            1.3f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER,
            10.0f, new float[] {6.0f, 5.0f}, 0.0f
        ));
        double diag = maxSpan / Math.sqrt(2.0);
        g2.draw(new Line2D.Double(ox, oy, ox - diag, oy - diag));
        g2.draw(new Line2D.Double(ox, oy, ox - diag, oy + diag));
        g2.setStroke(prev);

        double rayLabelX = ox - 92.0;
        double rayLabelY = oy - 96.0;
        if (rayLabelX > 8.0 && rayLabelX < w - 72.0 && rayLabelY > 18.0 && rayLabelY < h - 8.0) {
            g2.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 11));
            g2.drawString("\u03B6 = 0.707", (float) rayLabelX, (float) rayLabelY);
        }
    }

    private void drawGridAndAxes(Graphics2D g2) {
        int w = getWidth();
        int h = getHeight();
        double minRe = screenToRe(0);
        double maxRe = screenToRe(w);
        double minIm = screenToIm(h);
        double maxIm = screenToIm(0);
        if (!Double.isFinite(minRe) || !Double.isFinite(maxRe)
                || !Double.isFinite(minIm) || !Double.isFinite(maxIm)) {
            return;
        }

        double step = niceStep(Math.max(maxRe - minRe, maxIm - minIm) / 8.0);
        if (!(step > 0.0) || !Double.isFinite(step)) {
            return;
        }
        g2.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 11));

        g2.setStroke(new BasicStroke(1.0f));
        g2.setColor(GRID_COLOR);
        double startX = Math.floor(minRe / step) * step;
        int ticks = 0;
        for (double x = startX; x <= maxRe && ticks < MAX_TICKS; ticks++) {
            double sx = reToScreen(x);
            g2.draw(new Line2D.Double(sx, 0, sx, h));
            double next = x + step;
            if (!(next > x) || !Double.isFinite(next)) {
                break;
            }
            x = next;
        }
        double startY = Math.floor(minIm / step) * step;
        ticks = 0;
        for (double y = startY; y <= maxIm && ticks < MAX_TICKS; ticks++) {
            double sy = imToScreen(y);
            g2.draw(new Line2D.Double(0, sy, w, sy));
            double next = y + step;
            if (!(next > y) || !Double.isFinite(next)) {
                break;
            }
            y = next;
        }

        g2.setColor(AXIS_COLOR);
        g2.setStroke(new BasicStroke(1.5f));
        double axY = imToScreen(0.0);
        double axX = reToScreen(0.0);
        if (axY >= 0 && axY <= h) {
            g2.draw(new Line2D.Double(0, axY, w, axY));
        }
        if (axX >= 0 && axX <= w) {
            g2.draw(new Line2D.Double(axX, 0, axX, h));
        }

        g2.setColor(LABEL_COLOR);
        double labelY = Math.min(h - 6, Math.max(14, axY + 14));
        ticks = 0;
        for (double x = startX; x <= maxRe && ticks < MAX_TICKS; ticks++) {
            if (Math.abs(x) >= step * 1e-6) {
                double sx = reToScreen(x);
                if (sx > 12 && sx < w - 30) {
                    g2.drawString(formatTick(x), (float) sx + 3, (float) labelY);
                }
            }
            double next = x + step;
            if (!(next > x) || !Double.isFinite(next)) {
                break;
            }
            x = next;
        }
        double labelX = Math.min(w - 48, Math.max(6, axX + 5));
        ticks = 0;
        for (double y = startY; y <= maxIm && ticks < MAX_TICKS; ticks++) {
            if (Math.abs(y) >= step * 1e-6) {
                double sy = imToScreen(y);
                if (sy > 12 && sy < h - 8) {
                    g2.drawString(formatTick(y) + "i", (float) labelX, (float) sy - 3);
                }
            }
            double next = y + step;
            if (!(next > y) || !Double.isFinite(next)) {
                break;
            }
            y = next;
        }
    }

    private void drawTrajectories(Graphics2D g2) {
        g2.setStroke(new BasicStroke(2.1f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        for (int b = 0; b < trajectories.size(); b++) {
            List<BridgeClient.ComplexPoint> branch = trajectories.get(b);
            if (branch.size() < 2) {
                continue;
            }
            Path2D.Double path = new Path2D.Double();
            boolean started = false;
            for (BridgeClient.ComplexPoint pt : branch) {
                if (!Double.isFinite(pt.re) || !Double.isFinite(pt.im)) {
                    started = false;
                    continue;
                }
                double sx = reToScreen(pt.re);
                double sy = imToScreen(pt.im);
                if (!started) {
                    path.moveTo(sx, sy);
                    started = true;
                } else {
                    path.lineTo(sx, sy);
                }
            }
            g2.setColor(BRANCH_PALETTE[b % BRANCH_PALETTE.length]);
            g2.draw(path);
        }
    }

    private void drawPolesAndZero(Graphics2D g2) {
        g2.setStroke(new BasicStroke(2.0f));
        g2.setColor(POLE_COLOR);
        double sum = 0.0;
        for (double p : poles) {
            sum += p;
            double sx = reToScreen(p);
            double sy = imToScreen(0.0);
            double r = 5.5;
            g2.draw(new Line2D.Double(sx - r, sy - r, sx + r, sy + r));
            g2.draw(new Line2D.Double(sx - r, sy + r, sx + r, sy - r));
        }

        if (poles.length >= 2 && Double.isFinite(sum)) {
            double sx = reToScreen(sum);
            double sy = imToScreen(0.0);
            double r = 6.0;
            g2.setColor(ZERO_COLOR);
            g2.setStroke(new BasicStroke(1.8f));
            g2.draw(new Ellipse2D.Double(sx - r, sy - r, 2 * r, 2 * r));
        }
    }

    private void drawEpMarkers(Graphics2D g2) {
        g2.setFont(new Font(Font.MONOSPACED, Font.BOLD, 11));
        for (BridgeClient.EpPoint ep : epPoints) {
            if (!Double.isFinite(ep.re) || !Double.isFinite(ep.im)) {
                continue;
            }
            double sx = reToScreen(ep.re);
            double sy = imToScreen(ep.im);
            Color base = ep.order >= 3 ? EP3_COLOR : EP2_COLOR;
            Color glow = new Color(base.getRed(), base.getGreen(), base.getBlue(), 75);

            double outer = ep.order >= 3 ? 13.0 : 10.0;
            g2.setColor(glow);
            g2.fill(new Ellipse2D.Double(sx - outer, sy - outer, 2 * outer, 2 * outer));

            double d = ep.order >= 3 ? 7.5 : 6.0;
            Path2D.Double diamond = new Path2D.Double();
            diamond.moveTo(sx, sy - d);
            diamond.lineTo(sx + d, sy);
            diamond.lineTo(sx, sy + d);
            diamond.lineTo(sx - d, sy);
            diamond.closePath();
            g2.setColor(base);
            g2.fill(diamond);
            g2.setColor(Color.WHITE);
            g2.setStroke(new BasicStroke(1.1f));
            g2.draw(diamond);

            String tag = ep.order >= 3 ? "EP3" : "EP2";
            g2.setColor(base.brighter());
            g2.drawString(tag, (float) (sx + d + 3), (float) (sy - d));
        }
    }

    private void drawCurrentRoots(Graphics2D g2) {
        double r = 5.5;
        for (BridgeClient.ComplexPoint pt : currentRoots) {
            if (!Double.isFinite(pt.re) || !Double.isFinite(pt.im)) {
                continue;
            }
            double sx = reToScreen(pt.re);
            double sy = imToScreen(pt.im);
            g2.setColor(ROOT_COLOR);
            g2.fill(new Ellipse2D.Double(sx - r, sy - r, 2 * r, 2 * r));
            g2.setColor(BG_COLOR);
            g2.setStroke(new BasicStroke(1.4f));
            g2.draw(new Ellipse2D.Double(sx - r, sy - r, 2 * r, 2 * r));
        }
    }

    private void drawLegend(Graphics2D g2) {
        int x = 14;
        int y = 20;
        g2.setFont(new Font(Font.SANS_SERIF, Font.PLAIN, 12));
        g2.setColor(new Color(20, 24, 33, 185));
        g2.fillRoundRect(x - 6, y - 14, 240, 22, 8, 8);
        g2.setColor(LABEL_COLOR);
        g2.drawString("x pole   o zero S   * root   <> EP2/EP3", x, y);
    }

    private static double niceStep(double raw) {
        if (raw <= 0 || !Double.isFinite(raw)) {
            return 1.0;
        }
        double exp = Math.floor(Math.log10(raw));
        double base = Math.pow(10.0, exp);
        double frac = raw / base;
        if (frac <= 1.0) {
            return base;
        }
        if (frac <= 2.0) {
            return 2.0 * base;
        }
        if (frac <= 5.0) {
            return 5.0 * base;
        }
        return 10.0 * base;
    }

    private static String formatTick(double value) {
        double abs = Math.abs(value);
        if (abs >= 1000.0 || (abs > 0.0 && abs < 0.01)) {
            return String.format(Locale.ROOT, "%.1e", value);
        }
        if (Math.abs(value - Math.rint(value)) < 1e-9) {
            return String.format(Locale.ROOT, "%.0f", value);
        }
        return String.format(Locale.ROOT, "%.2f", value);
    }
}
