package app;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.FontMetrics;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.Stroke;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.geom.Rectangle2D;
import java.util.Locale;
import javax.swing.JPanel;

/**
 * Dark phosphor-style step-response oscilloscope panel for Control Mode.
 *
 * Displays the unit-step setpoint (y = 1.0), +/-2% settling band (0.98, 1.02),
 * anti-aliased response waveform (cyan when stable, red when unstable),
 * vertical settling-time marker, and top HUD telemetry badges.
 */
public final class OscilloscopePanel extends JPanel {

    private static final long serialVersionUID = 1L;
    private static final int MAX_TICKS = 32;
    private static final double MAX_ABS_VAL = 1.0e9;

    private static final Color BG_COLOR = new Color(0x11, 0x16, 0x1D);
    private static final Color GRID_COLOR = new Color(34, 46, 60);
    private static final Color AXIS_COLOR = new Color(92, 114, 138);
    private static final Color LABEL_COLOR = new Color(165, 184, 204);
    private static final Color BAND_FILL = new Color(70, 210, 145, 24);
    private static final Color BAND_EDGE = new Color(70, 210, 145, 78);
    private static final Color SETPOINT_COLOR = new Color(210, 224, 180, 180);
    private static final Color STABLE_WAVE = new Color(56, 232, 255);
    private static final Color STABLE_GLOW = new Color(56, 232, 255, 60);
    private static final Color UNSTABLE_WAVE = new Color(255, 86, 86);
    private static final Color UNSTABLE_GLOW = new Color(255, 86, 86, 64);
    private static final Color TS_COLOR = new Color(255, 214, 92, 210);
    private static final Color HUD_BG = new Color(22, 30, 40, 220);
    private static final Color HUD_BORDER = new Color(64, 84, 108);

    private transient BridgeClient.TimeDomainResult result;

    public OscilloscopePanel() {
        setPreferredSize(new Dimension(460, 620));
        setMinimumSize(new Dimension(300, 320));
        setBackground(BG_COLOR);
        setDoubleBuffered(true);
    }

    public void setTimeDomain(BridgeClient.TimeDomainResult result) {
        this.result = result;
        repaint();
    }

    public void clear() {
        this.result = null;
        repaint();
    }

    @Override
    protected void paintComponent(Graphics g) {
        super.paintComponent(g);
        Graphics2D g2 = (Graphics2D) g.create();
        try {
            g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g2.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);

            int w = getWidth();
            int h = getHeight();
            int padLeft = 56;
            int padRight = 20;
            int padTop = 58;
            int padBottom = 38;
            int plotW = Math.max(40, w - padLeft - padRight);
            int plotH = Math.max(40, h - padTop - padBottom);

            drawHud(g2, w);

            if (result == null || result.t.length < 2 || result.y.length < 2) {
                drawFrame(g2, padLeft, padTop, plotW, plotH);
                g2.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 13));
                g2.setColor(LABEL_COLOR);
                String msg = "Awaiting step-response telemetry...";
                FontMetrics fm = g2.getFontMetrics();
                int tx = padLeft + (plotW - fm.stringWidth(msg)) / 2;
                int ty = padTop + plotH / 2;
                g2.drawString(msg, tx, ty);
                return;
            }

            double tMin = 0.0;
            double tMax = computeTMax(result);
            double[] yBounds = computeYBounds(result);
            double yMin = yBounds[0];
            double yMax = yBounds[1];

            if (!Double.isFinite(tMax) || tMax <= tMin
                    || !Double.isFinite(yMin) || !Double.isFinite(yMax) || yMax <= yMin) {
                drawFrame(g2, padLeft, padTop, plotW, plotH);
                return;
            }

            drawGridAndAxes(g2, padLeft, padTop, plotW, plotH, tMin, tMax, yMin, yMax);
            drawSetpointAndBand(g2, padLeft, padTop, plotW, plotH, yMin, yMax);

            g2.setClip(padLeft, padTop, plotW, plotH);
            drawSettlingMarker(g2, padLeft, padTop, plotW, plotH, tMin, tMax);
            drawWaveform(g2, padLeft, padTop, plotW, plotH, tMin, tMax, yMin, yMax);
            g2.setClip(null);

            drawFrame(g2, padLeft, padTop, plotW, plotH);
            drawAxisTitles(g2, padLeft, padTop, plotW, plotH);
        } finally {
            g2.dispose();
        }
    }

    private void drawHud(Graphics2D g2, int panelW) {
        g2.setFont(new Font(Font.MONOSPACED, Font.BOLD, 11));
        FontMetrics fm = g2.getFontMetrics();

        int x = 14;
        int y = 14;
        int h = 28;

        String stabilityText = result == null ? "NO DATA" : (result.stable ? "STABLE" : "UNSTABLE");
        Color stabilityColor = result == null ? LABEL_COLOR
            : (result.stable ? new Color(64, 232, 160) : UNSTABLE_WAVE);
        x += drawBadge(g2, fm, x, y, h, stabilityText, stabilityColor) + 8;

        String zetaText = "\u03B6: " + formatMetric(result == null ? null : result.zeta, "%.3f");
        x += drawBadge(g2, fm, x, y, h, zetaText, new Color(130, 210, 255)) + 8;

        Double osVal = result == null ? null : result.overshootPct;
        String osText = "%OS: " + (osVal == null || !Double.isFinite(osVal)
            ? "--" : String.format(Locale.ROOT, "%.1f%%", osVal));
        x += drawBadge(g2, fm, x, y, h, osText, new Color(255, 198, 110)) + 8;

        Double tsVal = result == null ? null : result.settlingTime;
        String tsText = "Ts: " + (tsVal == null ? "--" : String.format(Locale.ROOT, "%.2fs", tsVal));
        if (x + fm.stringWidth(tsText) + 20 <= panelW) {
            drawBadge(g2, fm, x, y, h, tsText, TS_COLOR);
        }
    }

    private static int drawBadge(
        Graphics2D g2, FontMetrics fm, int x, int y, int h, String text, Color textColor
    ) {
        int pad = 10;
        int w = fm.stringWidth(text) + 2 * pad;
        g2.setColor(HUD_BG);
        g2.fillRoundRect(x, y, w, h, 8, 8);
        g2.setColor(HUD_BORDER);
        g2.setStroke(new BasicStroke(1.0f));
        g2.drawRoundRect(x, y, w, h, 8, 8);
        g2.setColor(textColor);
        int ty = y + (h + fm.getAscent() - fm.getDescent()) / 2;
        g2.drawString(text, x + pad, ty);
        return w;
    }

    private void drawFrame(Graphics2D g2, int px, int py, int pw, int ph) {
        g2.setColor(AXIS_COLOR);
        g2.setStroke(new BasicStroke(1.2f));
        g2.draw(new Rectangle2D.Double(px, py, pw, ph));
    }

    private void drawGridAndAxes(
        Graphics2D g2, int px, int py, int pw, int ph,
        double tMin, double tMax, double yMin, double yMax
    ) {
        g2.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 10));
        FontMetrics fm = g2.getFontMetrics();

        double tStep = niceStep((tMax - tMin) / 6.0);
        if (tStep > 0.0 && Double.isFinite(tStep)) {
            double startT = Math.ceil(tMin / tStep) * tStep;
            int ticks = 0;
            for (double t = startT; t <= tMax && ticks < MAX_TICKS; ticks++) {
                double sx = px + ((t - tMin) / (tMax - tMin)) * pw;
                g2.setColor(GRID_COLOR);
                g2.setStroke(new BasicStroke(1.0f));
                g2.draw(new Line2D.Double(sx, py, sx, py + ph));

                g2.setColor(LABEL_COLOR);
                String lbl = formatTick(t);
                g2.drawString(lbl, (float) (sx - fm.stringWidth(lbl) * 0.5), py + ph + 15);

                double next = t + tStep;
                if (!(next > t) || !Double.isFinite(next)) {
                    break;
                }
                t = next;
            }
        }

        double yStep = niceStep((yMax - yMin) / 6.0);
        if (yStep > 0.0 && Double.isFinite(yStep)) {
            double startY = Math.ceil(yMin / yStep) * yStep;
            int ticks = 0;
            for (double y = startY; y <= yMax && ticks < MAX_TICKS; ticks++) {
                double sy = py + ph - ((y - yMin) / (yMax - yMin)) * ph;
                g2.setColor(GRID_COLOR);
                g2.setStroke(new BasicStroke(1.0f));
                g2.draw(new Line2D.Double(px, sy, px + pw, sy));

                g2.setColor(LABEL_COLOR);
                String lbl = formatTick(y);
                g2.drawString(lbl, px - fm.stringWidth(lbl) - 6, (float) (sy + 3.5));

                double next = y + yStep;
                if (!(next > y) || !Double.isFinite(next)) {
                    break;
                }
                y = next;
            }
        }
    }

    private void drawSetpointAndBand(
        Graphics2D g2, int px, int py, int pw, int ph, double yMin, double yMax
    ) {
        double yTopBand = mapY(1.02, py, ph, yMin, yMax);
        double yBotBand = mapY(0.98, py, ph, yMin, yMax);
        double bandTop = Math.max(py, Math.min(yTopBand, yBotBand));
        double bandBot = Math.min(py + ph, Math.max(yTopBand, yBotBand));
        if (bandBot > bandTop) {
            g2.setColor(BAND_FILL);
            g2.fill(new Rectangle2D.Double(px, bandTop, pw, bandBot - bandTop));
        }

        g2.setColor(BAND_EDGE);
        g2.setStroke(new BasicStroke(0.9f));
        if (yTopBand >= py && yTopBand <= py + ph) {
            g2.draw(new Line2D.Double(px, yTopBand, px + pw, yTopBand));
        }
        if (yBotBand >= py && yBotBand <= py + ph) {
            g2.draw(new Line2D.Double(px, yBotBand, px + pw, yBotBand));
        }

        double ySet = mapY(1.0, py, ph, yMin, yMax);
        if (ySet >= py && ySet <= py + ph) {
            Stroke prev = g2.getStroke();
            g2.setColor(SETPOINT_COLOR);
            g2.setStroke(new BasicStroke(
                1.2f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER,
                10.0f, new float[] {6.0f, 5.0f}, 0.0f
            ));
            g2.draw(new Line2D.Double(px, ySet, px + pw, ySet));
            g2.setStroke(prev);
        }
    }

    private void drawSettlingMarker(
        Graphics2D g2, int px, int py, int pw, int ph, double tMin, double tMax
    ) {
        if (result.settlingTime == null || !Double.isFinite(result.settlingTime)) {
            return;
        }
        double ts = result.settlingTime;
        if (ts < tMin || ts > tMax) {
            return;
        }
        double sx = px + ((ts - tMin) / (tMax - tMin)) * pw;
        Stroke prev = g2.getStroke();
        g2.setColor(TS_COLOR);
        g2.setStroke(new BasicStroke(
            1.3f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER,
            10.0f, new float[] {5.0f, 4.0f}, 0.0f
        ));
        g2.draw(new Line2D.Double(sx, py, sx, py + ph));
        g2.setStroke(prev);

        g2.setFont(new Font(Font.MONOSPACED, Font.BOLD, 10));
        String tag = String.format(Locale.ROOT, "Ts=%.2fs", ts);
        float tx = (float) Math.min(px + pw - 64, sx + 4);
        g2.drawString(tag, tx, py + 14);
    }

    private void drawWaveform(
        Graphics2D g2, int px, int py, int pw, int ph,
        double tMin, double tMax, double yMin, double yMax
    ) {
        int n = Math.min(result.t.length, result.y.length);
        Path2D.Double path = new Path2D.Double();
        boolean started = false;

        for (int i = 0; i < n; i++) {
            double tv = result.t[i];
            double yv = result.y[i];
            if (!Double.isFinite(tv) || !Double.isFinite(yv)) {
                started = false;
                continue;
            }
            double clampedY = Math.max(-MAX_ABS_VAL, Math.min(MAX_ABS_VAL, yv));
            double sx = px + ((tv - tMin) / (tMax - tMin)) * pw;
            double sy = mapY(clampedY, py, ph, yMin, yMax);
            if (!started) {
                path.moveTo(sx, sy);
                started = true;
            } else {
                path.lineTo(sx, sy);
            }
        }

        Color glow = result.stable ? STABLE_GLOW : UNSTABLE_GLOW;
        Color wave = result.stable ? STABLE_WAVE : UNSTABLE_WAVE;

        g2.setStroke(new BasicStroke(5.0f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g2.setColor(glow);
        g2.draw(path);

        g2.setStroke(new BasicStroke(2.1f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g2.setColor(wave);
        g2.draw(path);
    }

    private void drawAxisTitles(Graphics2D g2, int px, int py, int pw, int ph) {
        g2.setFont(new Font(Font.SANS_SERIF, Font.PLAIN, 11));
        g2.setColor(LABEL_COLOR);
        String xTitle = "Time t (s)";
        FontMetrics fm = g2.getFontMetrics();
        g2.drawString(xTitle, px + (pw - fm.stringWidth(xTitle)) / 2, py + ph + 32);
        g2.drawString("y(t)", 10, py - 6);
    }

    private static double computeTMax(BridgeClient.TimeDomainResult td) {
        if (Double.isFinite(td.tMax) && td.tMax > 0.0) {
            return Math.min(td.tMax, MAX_ABS_VAL);
        }
        double last = td.t[td.t.length - 1];
        return (Double.isFinite(last) && last > 0.0) ? Math.min(last, MAX_ABS_VAL) : 10.0;
    }

    private static double[] computeYBounds(BridgeClient.TimeDomainResult td) {
        double minY = 0.0;
        double maxY = 1.25;
        int n = Math.min(td.t.length, td.y.length);
        for (int i = 0; i < n; i++) {
            double yv = td.y[i];
            if (Double.isFinite(yv) && Math.abs(yv) <= MAX_ABS_VAL) {
                minY = Math.min(minY, yv);
                maxY = Math.max(maxY, yv);
            }
        }
        double span = Math.max(0.5, maxY - minY);
        return new double[] {minY - 0.08 * span, maxY + 0.12 * span};
    }

    private static double mapY(double y, int py, int ph, double yMin, double yMax) {
        return py + ph - ((y - yMin) / (yMax - yMin)) * ph;
    }

    private static String formatMetric(Double val, String fmt) {
        if (val == null || !Double.isFinite(val)) {
            return "--";
        }
        return String.format(Locale.ROOT, fmt, val);
    }

    private static double niceStep(double raw) {
        if (raw <= 0.0 || !Double.isFinite(raw)) {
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
