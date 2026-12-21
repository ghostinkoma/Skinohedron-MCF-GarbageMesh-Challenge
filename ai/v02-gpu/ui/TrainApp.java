import javax.swing.*;
import javax.swing.border.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.geom.*;
import java.io.*;
import java.util.*;
import java.util.regex.*;

/**
 * Scatter-Connect LM v02 — training GUI for Windows (GTX 660).
 * Launch: java -cp ui TrainApp   (run from project root where train_core.exe lives)
 * Stop button creates "<out>.stop" which train_core polls every log_every steps.
 */
public class TrainApp extends JFrame {

    // ── Loss graph ──────────────────────────────────────────────────────────
    static class LossGraph extends JPanel {
        private final java.util.List<float[]> pts = new ArrayList<>();
        private float maxLoss = 6f, maxStep = 100f;

        void addPoint(float step, float loss) {
            pts.add(new float[]{step, loss});
            if (step  > maxStep) maxStep = step;
            if (loss  > maxLoss) maxLoss = loss * 1.05f;
            repaint();
        }
        void clear() { pts.clear(); maxLoss = 6f; maxStep = 100f; repaint(); }

        @Override protected void paintComponent(Graphics g0) {
            super.paintComponent(g0);
            Graphics2D g = (Graphics2D) g0;
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            int W = getWidth(), H = getHeight();
            int px = 52, py = 14, pw = W - px - 10, ph = H - py - 32;
            if (pw < 10 || ph < 10) return;

            // background
            g.setColor(new Color(18, 20, 28));
            g.fillRect(0, 0, W, H);

            Font mono = new Font("Monospaced", Font.PLAIN, 10);
            g.setFont(mono);

            // grid + y-axis labels
            g.setColor(new Color(48, 52, 68));
            int gy = 5;
            for (int i = 0; i <= gy; i++) {
                int y = py + ph - i * ph / gy;
                g.setColor(new Color(48, 52, 68));
                g.drawLine(px, y, px + pw, y);
                g.setColor(new Color(130, 140, 160));
                String lbl = String.format("%.2f", maxLoss * i / gy);
                g.drawString(lbl, 2, y + 4);
            }
            // x-axis labels
            int gx = 5;
            for (int i = 0; i <= gx; i++) {
                int x = px + i * pw / gx;
                g.setColor(new Color(48, 52, 68));
                g.drawLine(x, py, x, py + ph);
                g.setColor(new Color(130, 140, 160));
                String lbl = String.format("%.0f", maxStep * i / gx);
                FontMetrics fm = g.getFontMetrics();
                g.drawString(lbl, x - fm.stringWidth(lbl) / 2, py + ph + 14);
            }

            // axis labels
            g.setColor(new Color(170, 180, 200));
            g.drawString("step", px + pw / 2 - 10, H - 4);
            g.drawString("loss", 2, py + ph / 2 - 20);

            // loss curve
            if (pts.size() >= 2) {
                g.setColor(new Color(70, 210, 100));
                g.setStroke(new BasicStroke(1.5f));
                Path2D path = new Path2D.Float();
                boolean first = true;
                for (float[] pt : pts) {
                    float x = px + pt[0] / maxStep * pw;
                    float y = py + ph - pt[1] / maxLoss * ph;
                    if (y < py) y = py;
                    if (y > py + ph) y = py + ph;
                    if (first) { path.moveTo(x, y); first = false; }
                    else         path.lineTo(x, y);
                }
                g.draw(path);

                // current-step marker
                float[] last = pts.get(pts.size() - 1);
                float lx = px + last[0] / maxStep * pw;
                float ly = py + ph - last[1] / maxLoss * ph;
                if (ly < py) ly = py;
                if (ly > py + ph) ly = py + ph;
                g.setColor(new Color(255, 230, 60));
                g.fillOval((int) lx - 4, (int) ly - 4, 8, 8);
            }
        }
    }

    // ── Parameter fields ────────────────────────────────────────────────────
    private final JTextField corpusTF = tf("corpus\\train300.txt", 32);
    private final JTextField outTF    = tf("model-v02.bin", 32);
    private final JTextField dTF      = tf("1024", 6);
    private final JTextField kTF      = tf("128",  6);
    private final JTextField sTF      = tf("8",    4);
    private final JTextField tTF      = tf("64",   4);
    private final JTextField batchTF  = tf("32",   4);
    private final JTextField stepsTF  = tf("6000", 7);
    private final JTextField lrTF     = tf("0.002", 7);
    private final JTextField seedTF   = tf("20261221", 12);
    private final JTextField ckptTF   = tf("100",  5);
    private final JComboBox<String> deviceCB =
        new JComboBox<>(new String[]{"auto", "cuda", "cpu"});

    private final JButton startBtn = new JButton("▶ 学習開始");
    private final JButton stopBtn  = new JButton("■ 停止");

    private final JTextArea logArea   = new JTextArea();
    private final LossGraph lossGraph = new LossGraph();
    private final JLabel statusLabel  = new JLabel("  状態: 停止中");

    private Process           process;
    private Thread            readerThread;
    private volatile boolean  running = false;

    private static final Pattern STEP_PAT =
        Pattern.compile("STEP\\s+(\\d+)\\s+loss\\s+([0-9.]+(?:[eE][+-]?\\d+)?)");

    // ── Constructor ──────────────────────────────────────────────────────────
    public TrainApp() {
        super("Scatter-Connect LM v02 — 学習ツール");
        setDefaultCloseOperation(EXIT_ON_CLOSE);
        setLayout(new BorderLayout(4, 4));

        add(buildParamPanel(), BorderLayout.NORTH);

        JTabbedPane tabs = new JTabbedPane();
        logArea.setFont(new Font("Monospaced", Font.PLAIN, 12));
        logArea.setBackground(new Color(14, 16, 20));
        logArea.setForeground(new Color(170, 220, 170));
        logArea.setCaretColor(new Color(170, 220, 170));
        logArea.setEditable(false);
        tabs.addTab("ログ", new JScrollPane(logArea));
        lossGraph.setBackground(new Color(18, 20, 28));
        lossGraph.setPreferredSize(new Dimension(600, 220));
        tabs.addTab("損失グラフ", lossGraph);
        add(tabs, BorderLayout.CENTER);

        statusLabel.setFont(new Font("Dialog", Font.PLAIN, 12));
        statusLabel.setForeground(new Color(160, 170, 180));
        statusLabel.setBorder(new EmptyBorder(2, 4, 3, 4));
        add(statusLabel, BorderLayout.SOUTH);

        stopBtn.setEnabled(false);
        startBtn.addActionListener(e -> startTraining());
        stopBtn.addActionListener(e ->  stopTraining());

        pack();
        setLocationRelativeTo(null);
        setMinimumSize(new Dimension(720, 540));
    }

    // ── Parameter panel ──────────────────────────────────────────────────────
    private JPanel buildParamPanel() {
        JPanel p = new JPanel();
        p.setLayout(new BoxLayout(p, BoxLayout.Y_AXIS));
        p.setBorder(new TitledBorder("設定"));

        // corpus row
        JPanel r1 = hRow();
        r1.add(label("コーパス:"));
        r1.add(widen(corpusTF));
        JButton cb = new JButton("参照");
        cb.addActionListener(e -> browseOpen(corpusTF));
        r1.add(cb);
        p.add(r1);

        // output row
        JPanel r2 = hRow();
        r2.add(label("出力先:  "));
        r2.add(widen(outTF));
        JButton ob = new JButton("参照");
        ob.addActionListener(e -> browseSave(outTF));
        r2.add(ob);
        p.add(r2);

        // model params
        JPanel r3 = hRow();
        for (Object[] pair : new Object[][]{
            {"D:", dTF}, {"K:", kTF}, {"S:", sTF}, {"T:", tTF},
            {"batch:", batchTF}
        }) { r3.add(label((String)pair[0])); r3.add((Component)pair[1]); }
        p.add(r3);

        // training params
        JPanel r4 = hRow();
        for (Object[] pair : new Object[][]{
            {"steps:", stepsTF}, {"LR:", lrTF}, {"seed:", seedTF},
            {"ckpt:", ckptTF}, {"device:", deviceCB}
        }) { r4.add(label((String)pair[0])); r4.add((Component)pair[1]); }
        p.add(r4);

        // buttons
        JPanel r5 = hRow();
        r5.add(startBtn); r5.add(stopBtn);
        p.add(r5);

        return p;
    }

    private static JPanel hRow() {
        JPanel row = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 2));
        return row;
    }
    private static JLabel label(String s) { return new JLabel(s); }
    private static JTextField tf(String val, int cols) { return new JTextField(val, cols); }
    private static Component widen(JTextField f) {
        f.setMaximumSize(new Dimension(400, f.getPreferredSize().height));
        return f;
    }

    private void browseOpen(JTextField field) {
        JFileChooser fc = new JFileChooser(parentDir(field));
        if (fc.showOpenDialog(this) == JFileChooser.APPROVE_OPTION)
            field.setText(fc.getSelectedFile().getAbsolutePath());
    }
    private void browseSave(JTextField field) {
        JFileChooser fc = new JFileChooser(parentDir(field));
        if (fc.showSaveDialog(this) == JFileChooser.APPROVE_OPTION)
            field.setText(fc.getSelectedFile().getAbsolutePath());
    }
    private File parentDir(JTextField f) {
        File file = new File(f.getText().trim());
        File parent = file.getParentFile();
        return (parent != null && parent.exists()) ? parent : new File(".");
    }

    // ── Training control ─────────────────────────────────────────────────────
    void startTraining() {
        if (running) return;

        // Find executable
        String exe;
        if      (new File("train_core.exe").exists()) exe = "train_core.exe";
        else if (new File("train_core").exists())     exe = "./train_core";
        else {
            JOptionPane.showMessageDialog(this,
                "train_core.exe が見つかりません。\nbuild.bat でビルドしてください。",
                "エラー", JOptionPane.ERROR_MESSAGE);
            return;
        }

        java.util.List<String> cmd = new ArrayList<>();
        cmd.add(exe);
        cmd.add("--corpus");          cmd.add(corpusTF.getText().trim());
        cmd.add("--out");             cmd.add(outTF.getText().trim());
        cmd.add("--D");               cmd.add(dTF.getText().trim());
        cmd.add("--K");               cmd.add(kTF.getText().trim());
        cmd.add("--S");               cmd.add(sTF.getText().trim());
        cmd.add("--T");               cmd.add(tTF.getText().trim());
        cmd.add("--batch");           cmd.add(batchTF.getText().trim());
        cmd.add("--steps");           cmd.add(stepsTF.getText().trim());
        cmd.add("--lr");              cmd.add(lrTF.getText().trim());
        cmd.add("--seed");            cmd.add(seedTF.getText().trim());
        cmd.add("--checkpoint-every");cmd.add(ckptTF.getText().trim());
        cmd.add("--device");          cmd.add((String) deviceCB.getSelectedItem());

        logArea.setText("");
        lossGraph.clear();

        try {
            ProcessBuilder pb = new ProcessBuilder(cmd);
            pb.redirectErrorStream(true);
            pb.directory(new File("."));
            process = pb.start();
            running = true;
            startBtn.setEnabled(false);
            stopBtn.setEnabled(true);
            setStatus("学習中...", new Color(80, 220, 80));

            readerThread = new Thread(() -> {
                try (BufferedReader r = new BufferedReader(
                        new InputStreamReader(process.getInputStream(), "UTF-8"))) {
                    String line;
                    while ((line = r.readLine()) != null) {
                        final String ln = line;
                        SwingUtilities.invokeLater(() -> processLine(ln));
                    }
                } catch (Exception ignored) {}
                int exitCode = 0;
                try { exitCode = process.waitFor(); } catch (InterruptedException ignored) {}
                final int ec = exitCode;
                SwingUtilities.invokeLater(() -> {
                    running = false;
                    startBtn.setEnabled(true);
                    stopBtn.setEnabled(false);
                    String msg = (ec == 0) ? "学習完了" : "終了 (exit " + ec + ")";
                    Color col = (ec == 0) ? new Color(80, 180, 255) : new Color(255, 100, 80);
                    setStatus(msg, col);
                    appendLog("--- " + msg + " ---");
                });
            }, "output-reader");
            readerThread.setDaemon(true);
            readerThread.start();

        } catch (IOException ex) {
            running = false;
            JOptionPane.showMessageDialog(this,
                "起動失敗:\n" + ex.getMessage(), "エラー", JOptionPane.ERROR_MESSAGE);
        }
    }

    void stopTraining() {
        if (!running || process == null) return;
        try {
            String stopFile = outTF.getText().trim() + ".stop";
            new File(stopFile).createNewFile();
            setStatus("停止要求中...", new Color(255, 200, 60));
            appendLog("--- 停止ファイルを作成しました (" + stopFile + ") ---");
            // force-kill after 20s if graceful stop doesn't work
            new Thread(() -> {
                try {
                    if (!process.waitFor(20, java.util.concurrent.TimeUnit.SECONDS))
                        process.destroyForcibly();
                } catch (InterruptedException ignored) {}
            }, "stopper").start();
        } catch (IOException ex) {
            process.destroyForcibly();
        }
    }

    void processLine(String line) {
        Matcher m = STEP_PAT.matcher(line);
        if (m.find()) {
            long step  = Long.parseLong(m.group(1));
            float loss = Float.parseFloat(m.group(2));
            lossGraph.addPoint((float) step, loss);
            setStatus(String.format("  学習中  step %d  loss %.4f", step, loss),
                      new Color(80, 220, 80));
        }
        appendLog(line);
    }

    void appendLog(String line) {
        logArea.append(line + "\n");
        logArea.setCaretPosition(logArea.getDocument().getLength());
    }

    void setStatus(String msg, Color col) {
        statusLabel.setText(msg);
        statusLabel.setForeground(col);
    }

    // ── Entry point ──────────────────────────────────────────────────────────
    public static void main(String[] args) {
        SwingUtilities.invokeLater(() -> {
            try { UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName()); }
            catch (Exception ignored) {}
            new TrainApp().setVisible(true);
        });
    }
}
