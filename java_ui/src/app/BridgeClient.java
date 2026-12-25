package app;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Deque;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.TimeUnit;
import java.util.function.Consumer;
import javax.swing.SwingUtilities;

/**
 * Persistent ProcessBuilder bridge client for `py_bridge/bridge_daemon.py`.
 *
 * Uses zero external JARs (JDK 17 stdlib only), includes a lightweight JSON
 * serializer/parser for the IPC schema in docs/CONTRACT.md, and coalesces
 * slider-driven `solve` requests (latest-wins) on a single background worker
 * thread so the Swing EDT is never blocked and stale requests never pile up.
 */
public final class BridgeClient implements AutoCloseable {

    public static final String DEFAULT_PYTHON = "D:\\venvs\\sci314\\Scripts\\python.exe";
    public static final String DEFAULT_DAEMON = "py_bridge/bridge_daemon.py";

    public static final class ComplexPoint {
        public final double re;
        public final double im;

        public ComplexPoint(double re, double im) {
            this.re = re;
            this.im = im;
        }
    }

    public static final class EpPoint {
        public final double k;
        public final double kIm;
        public final double re;
        public final double im;
        public final int order;

        public EpPoint(double k, double kIm, double re, double im, int order) {
            this.k = k;
            this.kIm = kIm;
            this.re = re;
            this.im = im;
            this.order = order;
        }
    }

    public static final class Response {
        public final String status;
        public final String cmd;
        public final String message;
        public final double latencyMs;
        public final List<ComplexPoint> roots;
        public final List<List<ComplexPoint>> trajectories;
        public final List<EpPoint> epPoints;

        public Response(
            String status,
            String cmd,
            String message,
            double latencyMs,
            List<ComplexPoint> roots,
            List<List<ComplexPoint>> trajectories,
            List<EpPoint> epPoints
        ) {
            this.status = status;
            this.cmd = cmd;
            this.message = message;
            this.latencyMs = latencyMs;
            this.roots = roots;
            this.trajectories = trajectories;
            this.epPoints = epPoints;
        }

        public boolean isOk() {
            return "ok".equals(status);
        }

        public static Response error(String cmd, String msg) {
            return new Response(
                "error", cmd, msg, 0.0,
                Collections.emptyList(),
                Collections.emptyList(),
                Collections.emptyList()
            );
        }
    }

    private static final class PendingRequest {
        final String cmd;
        final String json;
        final Consumer<Response> callback;

        PendingRequest(String cmd, String json, Consumer<Response> callback) {
            this.cmd = cmd;
            this.json = json;
            this.callback = callback;
        }
    }

    private final Object lock = new Object();
    private final Deque<PendingRequest> actionQueue = new ArrayDeque<>();
    private PendingRequest latestSolve;
    private boolean closing;

    private final Process process;
    private final BufferedWriter toPython;
    private final BufferedReader fromPython;
    private final Thread workerThread;

    public BridgeClient() throws IOException {
        this(DEFAULT_PYTHON, DEFAULT_DAEMON, new File("."));
    }

    public BridgeClient(String pythonExe, String daemonScript, File workDir) throws IOException {
        ProcessBuilder pb = new ProcessBuilder(pythonExe, "-u", daemonScript);
        if (workDir != null) {
            pb.directory(workDir);
        }
        pb.redirectErrorStream(false);
        this.process = pb.start();
        this.toPython = new BufferedWriter(
            new OutputStreamWriter(process.getOutputStream(), StandardCharsets.UTF_8)
        );
        this.fromPython = new BufferedReader(
            new InputStreamReader(process.getInputStream(), StandardCharsets.UTF_8)
        );

        this.workerThread = new Thread(this::runWorker, "ep-bridge-worker");
        this.workerThread.setDaemon(true);
        this.workerThread.start();
    }

    public void solveAsync(double[] poles, double kRe, double kIm, int method, Consumer<Response> callback) {
        StringBuilder sb = new StringBuilder(160);
        sb.append("{\"cmd\":\"solve\",\"a\":");
        appendDoubleArray(sb, poles);
        sb.append(",\"k_re\":").append(formatDouble(kRe));
        sb.append(",\"k_im\":").append(formatDouble(kIm));
        sb.append(",\"method\":").append(method);
        sb.append('}');

        synchronized (lock) {
            if (closing) {
                return;
            }
            // Latest-wins coalescing: overwrite any queued stale slider request.
            latestSolve = new PendingRequest("solve", sb.toString(), callback);
            lock.notifyAll();
        }
    }

    public void sweepAsync(double[] poles, double kMin, double kMax, int steps, int method, Consumer<Response> callback) {
        StringBuilder sb = new StringBuilder(192);
        sb.append("{\"cmd\":\"sweep\",\"a\":");
        appendDoubleArray(sb, poles);
        sb.append(",\"k_min\":").append(formatDouble(kMin));
        sb.append(",\"k_max\":").append(formatDouble(kMax));
        sb.append(",\"steps\":").append(steps);
        sb.append(",\"method\":").append(method);
        sb.append('}');
        enqueueAction("sweep", sb.toString(), callback);
    }

    public void braidAsync(
        double[] poles, double kRe, double kIm, double radius, int turns, int steps, int method,
        Consumer<Response> callback
    ) {
        StringBuilder sb = new StringBuilder(224);
        sb.append("{\"cmd\":\"braid\",\"a\":");
        appendDoubleArray(sb, poles);
        sb.append(",\"k_re\":").append(formatDouble(kRe));
        sb.append(",\"k_im\":").append(formatDouble(kIm));
        sb.append(",\"radius\":").append(formatDouble(radius));
        sb.append(",\"turns\":").append(turns);
        sb.append(",\"steps\":").append(steps);
        sb.append(",\"method\":").append(method);
        sb.append('}');
        enqueueAction("braid", sb.toString(), callback);
    }

    public void findEpAsync(double[] poles, Consumer<Response> callback) {
        StringBuilder sb = new StringBuilder(128);
        sb.append("{\"cmd\":\"find_ep\",\"a\":");
        appendDoubleArray(sb, poles);
        sb.append('}');
        enqueueAction("find_ep", sb.toString(), callback);
    }

    private void enqueueAction(String cmd, String json, Consumer<Response> callback) {
        synchronized (lock) {
            if (closing) {
                return;
            }
            actionQueue.addLast(new PendingRequest(cmd, json, callback));
            lock.notifyAll();
        }
    }

    private void runWorker() {
        while (true) {
            PendingRequest req;
            synchronized (lock) {
                while (actionQueue.isEmpty() && latestSolve == null && !closing) {
                    try {
                        lock.wait();
                    } catch (InterruptedException ie) {
                        Thread.currentThread().interrupt();
                        return;
                    }
                }
                if (closing && actionQueue.isEmpty() && latestSolve == null) {
                    return;
                }
                if (!actionQueue.isEmpty()) {
                    req = actionQueue.removeFirst();
                } else {
                    req = latestSolve;
                    latestSolve = null;
                }
            }

            Response resp = sendAndReceive(req.cmd, req.json);
            if (req.callback != null) {
                SwingUtilities.invokeLater(() -> req.callback.accept(resp));
            }
        }
    }

    private Response sendAndReceive(String cmd, String jsonLine) {
        try {
            toPython.write(jsonLine);
            toPython.write('\n');
            toPython.flush();

            String reply = fromPython.readLine();
            if (reply == null) {
                return Response.error(cmd, "Python bridge daemon closed stdout unexpectedly");
            }
            return parseResponse(cmd, reply);
        } catch (IOException | IllegalArgumentException ex) {
            return Response.error(cmd, ex.getMessage());
        }
    }

    @Override
    public void close() {
        synchronized (lock) {
            if (closing) {
                return;
            }
            closing = true;
            actionQueue.clear();
            latestSolve = null;
            lock.notifyAll();
        }

        try {
            workerThread.join(1500);
        } catch (InterruptedException ie) {
            Thread.currentThread().interrupt();
        }

        try {
            if (process.isAlive()) {
                toPython.write("{\"cmd\":\"quit\"}\n");
                toPython.flush();
                fromPython.readLine();
            }
        } catch (IOException ignored) {
            // Process may already be shutting down.
        }

        try {
            toPython.close();
        } catch (IOException ignored) {
        }
        try {
            fromPython.close();
        } catch (IOException ignored) {
        }

        try {
            if (!process.waitFor(2, TimeUnit.SECONDS)) {
                process.destroyForcibly();
            }
        } catch (InterruptedException ie) {
            process.destroyForcibly();
            Thread.currentThread().interrupt();
        }
    }

    private static void appendDoubleArray(StringBuilder sb, double[] arr) {
        sb.append('[');
        for (int i = 0; i < arr.length; i++) {
            if (i > 0) {
                sb.append(',');
            }
            sb.append(formatDouble(arr[i]));
        }
        sb.append(']');
    }

    private static String formatDouble(double value) {
        if (!Double.isFinite(value)) {
            return "0.0";
        }
        return String.format(Locale.ROOT, "%.15g", value);
    }

    // -------------------------------------------------------------------------
    // Lightweight JSON parser tailored to the bridge response schema
    // -------------------------------------------------------------------------

    private static Response parseResponse(String fallbackCmd, String json) {
        JsonParser parser = new JsonParser(json);
        Object rootObj = parser.parseValue();
        if (!(rootObj instanceof Map<?, ?> rawMap)) {
            throw new IllegalArgumentException("Expected JSON object response");
        }

        String status = asString(rawMap.get("status"), "error");
        String cmd = asString(rawMap.get("cmd"), fallbackCmd);
        String message = asString(rawMap.get("message"), "");
        double latencyMs = asDouble(rawMap.get("latency_ms"), 0.0);

        List<ComplexPoint> roots = parseComplexList(rawMap.get("roots"));
        List<List<ComplexPoint>> trajectories = parseTrajectories(rawMap.get("trajectories"));
        List<EpPoint> epPoints = parseEpPoints(rawMap.get("ep_points"));

        return new Response(status, cmd, message, latencyMs, roots, trajectories, epPoints);
    }

    private static List<ComplexPoint> parseComplexList(Object obj) {
        if (!(obj instanceof List<?> list)) {
            return Collections.emptyList();
        }
        List<ComplexPoint> out = new ArrayList<>(list.size());
        for (Object item : list) {
            if (item instanceof List<?> pair && pair.size() >= 2) {
                out.add(new ComplexPoint(asDouble(pair.get(0), 0.0), asDouble(pair.get(1), 0.0)));
            }
        }
        return out;
    }

    private static List<List<ComplexPoint>> parseTrajectories(Object obj) {
        if (!(obj instanceof List<?> branches)) {
            return Collections.emptyList();
        }
        List<List<ComplexPoint>> out = new ArrayList<>(branches.size());
        for (Object branchObj : branches) {
            out.add(parseComplexList(branchObj));
        }
        return out;
    }

    private static List<EpPoint> parseEpPoints(Object obj) {
        if (!(obj instanceof List<?> list)) {
            return Collections.emptyList();
        }
        List<EpPoint> out = new ArrayList<>(list.size());
        for (Object item : list) {
            if (item instanceof Map<?, ?> m) {
                out.add(new EpPoint(
                    asDouble(m.get("k"), 0.0),
                    asDouble(m.get("k_im"), 0.0),
                    asDouble(m.get("re"), 0.0),
                    asDouble(m.get("im"), 0.0),
                    (int) Math.round(asDouble(m.get("order"), 2.0))
                ));
            }
        }
        return out;
    }

    private static String asString(Object obj, String def) {
        return obj instanceof String s ? s : def;
    }

    private static double asDouble(Object obj, double def) {
        return obj instanceof Number n ? n.doubleValue() : def;
    }

    private static final class JsonParser {
        private final String s;
        private int idx;

        JsonParser(String s) {
            this.s = s;
        }

        Object parseValue() {
            skipWhitespace();
            if (idx >= s.length()) {
                throw new IllegalArgumentException("Unexpected end of JSON");
            }
            char c = s.charAt(idx);
            if (c == '{') {
                return parseObject();
            }
            if (c == '[') {
                return parseArray();
            }
            if (c == '"') {
                return parseString();
            }
            if (c == 't' && s.startsWith("true", idx)) {
                idx += 4;
                return Boolean.TRUE;
            }
            if (c == 'f' && s.startsWith("false", idx)) {
                idx += 5;
                return Boolean.FALSE;
            }
            if (c == 'n' && s.startsWith("null", idx)) {
                idx += 4;
                return null;
            }
            return parseNumber();
        }

        private Map<String, Object> parseObject() {
            idx++; // '{'
            Map<String, Object> map = new LinkedHashMap<>();
            skipWhitespace();
            if (peek('}')) {
                idx++;
                return map;
            }
            while (true) {
                skipWhitespace();
                String key = parseString();
                skipWhitespace();
                expect(':');
                Object val = parseValue();
                map.put(key, val);
                skipWhitespace();
                if (peek('}')) {
                    idx++;
                    return map;
                }
                expect(',');
            }
        }

        private List<Object> parseArray() {
            idx++; // '['
            List<Object> list = new ArrayList<>();
            skipWhitespace();
            if (peek(']')) {
                idx++;
                return list;
            }
            while (true) {
                list.add(parseValue());
                skipWhitespace();
                if (peek(']')) {
                    idx++;
                    return list;
                }
                expect(',');
            }
        }

        private String parseString() {
            expect('"');
            StringBuilder sb = new StringBuilder();
            while (idx < s.length()) {
                char c = s.charAt(idx++);
                if (c == '"') {
                    return sb.toString();
                }
                if (c == '\\') {
                    if (idx >= s.length()) {
                        throw new IllegalArgumentException("Unterminated escape");
                    }
                    char esc = s.charAt(idx++);
                    switch (esc) {
                        case '"' -> sb.append('"');
                        case '\\' -> sb.append('\\');
                        case '/' -> sb.append('/');
                        case 'b' -> sb.append('\b');
                        case 'f' -> sb.append('\f');
                        case 'n' -> sb.append('\n');
                        case 'r' -> sb.append('\r');
                        case 't' -> sb.append('\t');
                        case 'u' -> {
                            if (idx + 4 > s.length()) {
                                throw new IllegalArgumentException("Invalid unicode escape");
                            }
                            sb.append((char) Integer.parseInt(s.substring(idx, idx + 4), 16));
                            idx += 4;
                        }
                        default -> sb.append(esc);
                    }
                } else {
                    sb.append(c);
                }
            }
            throw new IllegalArgumentException("Unterminated JSON string");
        }

        private Double parseNumber() {
            int start = idx;
            if (peek('-')) {
                idx++;
            }
            while (idx < s.length()) {
                char c = s.charAt(idx);
                if ((c >= '0' && c <= '9') || c == '.' || c == 'e' || c == 'E' || c == '+' || c == '-') {
                    if ((c == '+' || c == '-') && idx > start && s.charAt(idx - 1) != 'e' && s.charAt(idx - 1) != 'E') {
                        break;
                    }
                    idx++;
                } else {
                    break;
                }
            }
            String token = s.substring(start, idx);
            return Double.parseDouble(token);
        }

        private void skipWhitespace() {
            while (idx < s.length() && Character.isWhitespace(s.charAt(idx))) {
                idx++;
            }
        }

        private boolean peek(char expected) {
            return idx < s.length() && s.charAt(idx) == expected;
        }

        private void expect(char expected) {
            if (!peek(expected)) {
                throw new IllegalArgumentException("Expected '" + expected + "' at index " + idx);
            }
            idx++;
        }
    }
}
