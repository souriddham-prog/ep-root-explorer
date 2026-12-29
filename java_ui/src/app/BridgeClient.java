package app;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Deque;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;
import java.util.function.Consumer;
import javax.swing.SwingUtilities;

/**
 * Persistent ProcessBuilder bridge client for `py_bridge/bridge_daemon.py`.
 *
 * Uses zero external JARs (JDK 17 stdlib only), drains stderr continuously on
 * a dedicated daemon thread, keeps stdin/stdout strictly on the worker thread,
 * shuts down non-blockingly, serializes doubles with exact IEEE-754 round-trip
 * precision, and strictly validates IPC JSON replies.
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

    public static final class TimeDomainResult {
        public final boolean stable;
        public final Double zeta;
        public final Double overshootPct;
        public final Double settlingTime;
        public final double tMax;
        public final double[] t;
        public final double[] y;

        public TimeDomainResult(
            boolean stable,
            Double zeta,
            Double overshootPct,
            Double settlingTime,
            double tMax,
            double[] t,
            double[] y
        ) {
            this.stable = stable;
            this.zeta = zeta;
            this.overshootPct = overshootPct;
            this.settlingTime = settlingTime;
            this.tMax = tMax;
            this.t = t;
            this.y = y;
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
        public final TimeDomainResult timeDomain;

        public Response(
            String status,
            String cmd,
            String message,
            double latencyMs,
            List<ComplexPoint> roots,
            List<List<ComplexPoint>> trajectories,
            List<EpPoint> epPoints
        ) {
            this(status, cmd, message, latencyMs, roots, trajectories, epPoints, null);
        }

        public Response(
            String status,
            String cmd,
            String message,
            double latencyMs,
            List<ComplexPoint> roots,
            List<List<ComplexPoint>> trajectories,
            List<EpPoint> epPoints,
            TimeDomainResult timeDomain
        ) {
            this.status = status;
            this.cmd = cmd;
            this.message = message;
            this.latencyMs = latencyMs;
            this.roots = roots;
            this.trajectories = trajectories;
            this.epPoints = epPoints;
            this.timeDomain = timeDomain;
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
    private final Thread stderrDrainThread;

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

        this.stderrDrainThread = new Thread(
            () -> drainStream(process.getErrorStream()),
            "ep-bridge-stderr"
        );
        this.stderrDrainThread.setDaemon(true);
        this.stderrDrainThread.start();

        this.workerThread = new Thread(this::runWorker, "ep-bridge-worker");
        this.workerThread.setDaemon(true);
        this.workerThread.start();
    }

    public void solveAsync(double[] poles, double kRe, double kIm, int method, Consumer<Response> callback) {
        solveAsync(poles, kRe, kIm, method, false, false, callback);
    }

    public void solveAsync(
        double[] poles, double kRe, double kIm, int method,
        boolean stepResponse, boolean includeZero,
        Consumer<Response> callback
    ) {
        StringBuilder sb = new StringBuilder(192);
        sb.append("{\"cmd\":\"solve\",\"a\":");
        appendDoubleArray(sb, poles);
        sb.append(",\"k_re\":").append(formatDouble(kRe, "k_re"));
        sb.append(",\"k_im\":").append(formatDouble(kIm, "k_im"));
        sb.append(",\"method\":").append(method);
        if (stepResponse) {
            sb.append(",\"step_response\":true");
            sb.append(",\"include_zero\":").append(includeZero);
        }
        sb.append('}');

        synchronized (lock) {
            if (closing) {
                return;
            }
            latestSolve = new PendingRequest("solve", sb.toString(), callback);
            lock.notifyAll();
        }
    }

    public void sweepAsync(double[] poles, double kMin, double kMax, int steps, int method, Consumer<Response> callback) {
        StringBuilder sb = new StringBuilder(192);
        sb.append("{\"cmd\":\"sweep\",\"a\":");
        appendDoubleArray(sb, poles);
        sb.append(",\"k_min\":").append(formatDouble(kMin, "k_min"));
        sb.append(",\"k_max\":").append(formatDouble(kMax, "k_max"));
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
        sb.append(",\"k_re\":").append(formatDouble(kRe, "k_re"));
        sb.append(",\"k_im\":").append(formatDouble(kIm, "k_im"));
        sb.append(",\"radius\":").append(formatDouble(radius, "radius"));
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
        try {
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
                    if (closing) {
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
        } finally {
            shutdownProcessOnWorker();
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

    private void shutdownProcessOnWorker() {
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

    private static void drainStream(InputStream errStream) {
        byte[] buf = new byte[4096];
        try (InputStream in = errStream) {
            while (in.read(buf) != -1) {
                // Continuously discard stderr to prevent pipe buffer deadlocks.
            }
        } catch (IOException ignored) {
            // Stream closed on process exit.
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
        workerThread.interrupt();
    }

    private static void appendDoubleArray(StringBuilder sb, double[] arr) {
        if (arr == null || arr.length == 0) {
            throw new IllegalArgumentException("Poles array must be non-empty");
        }
        sb.append('[');
        for (int i = 0; i < arr.length; i++) {
            if (i > 0) {
                sb.append(',');
            }
            sb.append(formatDouble(arr[i], "a[" + i + "]"));
        }
        sb.append(']');
    }

    private static String formatDouble(double value, String fieldName) {
        if (!Double.isFinite(value)) {
            throw new IllegalArgumentException("Non-finite value for " + fieldName + ": " + value);
        }
        return Double.toString(value);
    }

    private static Response parseResponse(String fallbackCmd, String json) {
        JsonParser parser = new JsonParser(json);
        Object rootObj = parser.parseValue();
        parser.expectEnd();
        if (!(rootObj instanceof Map<?, ?> rawMap)) {
            throw new IllegalArgumentException("Expected JSON object response");
        }

        Object statusObj = rawMap.get("status");
        if (!(statusObj instanceof String status) || (!"ok".equals(status) && !"error".equals(status))) {
            throw new IllegalArgumentException("Missing or invalid 'status' field");
        }

        String cmd = fallbackCmd;
        Object cmdObj = rawMap.get("cmd");
        if (cmdObj != null) {
            if (!(cmdObj instanceof String s)) {
                throw new IllegalArgumentException("Field 'cmd' must be a string");
            }
            cmd = s;
        }

        String message = "";
        Object msgObj = rawMap.get("message");
        if (msgObj != null) {
            if (!(msgObj instanceof String s)) {
                throw new IllegalArgumentException("Field 'message' must be a string");
            }
            message = s;
        }

        double latencyMs = 0.0;
        if (rawMap.containsKey("latency_ms")) {
            latencyMs = requireFiniteDouble(rawMap.get("latency_ms"), "latency_ms");
        }

        if (!"ok".equals(status)) {
            return new Response(
                status, cmd, message, latencyMs,
                Collections.emptyList(),
                Collections.emptyList(),
                Collections.emptyList()
            );
        }

        List<ComplexPoint> roots = Collections.emptyList();
        List<List<ComplexPoint>> trajectories = Collections.emptyList();
        List<EpPoint> epPoints = Collections.emptyList();
        TimeDomainResult timeDomain = null;

        if ("solve".equals(cmd)) {
            if (!rawMap.containsKey("roots")) {
                throw new IllegalArgumentException("Missing required 'roots' array in solve reply");
            }
            roots = parseComplexList(rawMap.get("roots"), "roots");
            if (rawMap.containsKey("time_domain") && rawMap.get("time_domain") != null) {
                timeDomain = parseTimeDomain(rawMap.get("time_domain"));
            }
        } else if ("sweep".equals(cmd) || "braid".equals(cmd)) {
            if (!rawMap.containsKey("trajectories")) {
                throw new IllegalArgumentException("Missing required 'trajectories' array in " + cmd + " reply");
            }
            trajectories = parseTrajectories(rawMap.get("trajectories"));
        } else if ("find_ep".equals(cmd)) {
            if (!rawMap.containsKey("ep_points")) {
                throw new IllegalArgumentException("Missing required 'ep_points' array in find_ep reply");
            }
            epPoints = parseEpPoints(rawMap.get("ep_points"));
        }

        return new Response(status, cmd, message, latencyMs, roots, trajectories, epPoints, timeDomain);
    }

    private static TimeDomainResult parseTimeDomain(Object obj) {
        if (!(obj instanceof Map<?, ?> m)) {
            throw new IllegalArgumentException("Field 'time_domain' must be an object");
        }
        Object stableObj = m.get("stable");
        if (!(stableObj instanceof Boolean stable)) {
            throw new IllegalArgumentException("Field 'time_domain.stable' must be a boolean");
        }
        Double zeta = parseNullableFiniteDouble(m.get("zeta"), "time_domain.zeta");
        Double overshootPct = parseNullableFiniteDouble(m.get("overshoot_pct"), "time_domain.overshoot_pct");
        Double settlingTime = parseNullableFiniteDouble(m.get("settling_time"), "time_domain.settling_time");
        double tMax = requireFiniteDouble(m.get("t_max"), "time_domain.t_max");
        double[] t = parseDoubleArray(m.get("t"), "time_domain.t");
        double[] y = parseDoubleArray(m.get("y"), "time_domain.y");
        if (t.length != y.length) {
            throw new IllegalArgumentException("time_domain.t and time_domain.y lengths differ");
        }
        return new TimeDomainResult(stable, zeta, overshootPct, settlingTime, tMax, t, y);
    }

    private static Double parseNullableFiniteDouble(Object obj, String fieldName) {
        if (obj == null) {
            return null;
        }
        return requireFiniteDouble(obj, fieldName);
    }

    private static double[] parseDoubleArray(Object obj, String fieldName) {
        if (!(obj instanceof List<?> list)) {
            throw new IllegalArgumentException("Field '" + fieldName + "' must be an array");
        }
        double[] out = new double[list.size()];
        for (int i = 0; i < list.size(); i++) {
            out[i] = requireFiniteDouble(list.get(i), fieldName + "[" + i + "]");
        }
        return out;
    }

    private static List<ComplexPoint> parseComplexList(Object obj, String fieldName) {
        if (!(obj instanceof List<?> list)) {
            throw new IllegalArgumentException("Field '" + fieldName + "' must be an array");
        }
        List<ComplexPoint> out = new ArrayList<>(list.size());
        for (int i = 0; i < list.size(); i++) {
            Object item = list.get(i);
            if (!(item instanceof List<?> pair) || pair.size() < 2) {
                throw new IllegalArgumentException(
                    "Invalid complex coordinate at " + fieldName + "[" + i + "]"
                );
            }
            double re = requireFiniteDouble(pair.get(0), fieldName + "[" + i + "][0]");
            double im = requireFiniteDouble(pair.get(1), fieldName + "[" + i + "][1]");
            out.add(new ComplexPoint(re, im));
        }
        return out;
    }

    private static List<List<ComplexPoint>> parseTrajectories(Object obj) {
        if (!(obj instanceof List<?> branches)) {
            throw new IllegalArgumentException("Field 'trajectories' must be an array");
        }
        List<List<ComplexPoint>> out = new ArrayList<>(branches.size());
        for (int i = 0; i < branches.size(); i++) {
            out.add(parseComplexList(branches.get(i), "trajectories[" + i + "]"));
        }
        return out;
    }

    private static List<EpPoint> parseEpPoints(Object obj) {
        if (!(obj instanceof List<?> list)) {
            throw new IllegalArgumentException("Field 'ep_points' must be an array");
        }
        List<EpPoint> out = new ArrayList<>(list.size());
        for (int i = 0; i < list.size(); i++) {
            Object item = list.get(i);
            if (!(item instanceof Map<?, ?> m)) {
                throw new IllegalArgumentException("Invalid EP object at ep_points[" + i + "]");
            }
            double k = requireFiniteDouble(m.get("k"), "ep_points[" + i + "].k");
            double kIm = m.containsKey("k_im")
                ? requireFiniteDouble(m.get("k_im"), "ep_points[" + i + "].k_im")
                : 0.0;
            double re = requireFiniteDouble(m.get("re"), "ep_points[" + i + "].re");
            double im = requireFiniteDouble(m.get("im"), "ep_points[" + i + "].im");
            double orderVal = requireFiniteDouble(m.get("order"), "ep_points[" + i + "].order");
            int order = (int) Math.round(orderVal);
            if (order < 2 || Math.abs(orderVal - order) > 1e-9) {
                throw new IllegalArgumentException("Invalid EP order at ep_points[" + i + "]: " + orderVal);
            }
            out.add(new EpPoint(k, kIm, re, im, order));
        }
        return out;
    }

    private static double requireFiniteDouble(Object obj, String fieldName) {
        if (!(obj instanceof Number n)) {
            throw new IllegalArgumentException("Expected numeric value for " + fieldName);
        }
        double val = n.doubleValue();
        if (!Double.isFinite(val)) {
            throw new IllegalArgumentException("Non-finite numeric value for " + fieldName);
        }
        return val;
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

        void expectEnd() {
            skipWhitespace();
            if (idx != s.length()) {
                throw new IllegalArgumentException("Trailing characters at index " + idx);
            }
        }

        private Map<String, Object> parseObject() {
            idx++;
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
            idx++;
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
            if (idx == start) {
                throw new IllegalArgumentException("Expected number at index " + idx);
            }
            String token = s.substring(start, idx);
            double value = Double.parseDouble(token);
            if (!Double.isFinite(value)) {
                throw new IllegalArgumentException("Non-finite number in JSON: " + token);
            }
            return value;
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
