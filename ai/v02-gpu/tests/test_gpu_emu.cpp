// Runs the CUDA training path (via cuda_emu.h) and the CPU path side by side
// from the same init and checks that losses and parameters stay together.
// Build/run: see run_tests.sh
#define main core_main
#include "../src/train_core.cu"
#undef main

static int run(int D, int K, int S, int T, int batch, size_t cap, int steps) {
    Config c; c.D = D; c.K = K; c.S = S; c.T = T; c.batch = batch;
    Model a(c), b(c);
    a.init_random(); b.init_random();
    std::vector<unsigned char> data(4000);
    unsigned s = 7;
    for (auto& x : data) { s = s * 1103515245u + 12345u; x = (unsigned char)((s >> 16) % 23 + 'a'); }
    CpuTrainer cpu(a);
    GpuTrainer gpu(b, cap);
    double worst = 0;
    for (int st = 1; st <= steps; st++) {
        double la = cpu.step(data.data(), (long)data.size(), st, 0.002f);
        double lb = gpu.step(data.data(), (long)data.size(), st, 0.002f);
        gpu.sync_to_host();
        double md = 0;
        for (size_t i = 0; i < a.p.size(); i++) md = std::max(md, (double)fabsf(a.p[i] - b.p[i]));
        printf("  step %d loss cpu %.6f gpu %.6f  max|dp| %.2e\n", st, la, lb, md);
        worst = std::max(worst, std::max(md, fabs(la - lb)));
    }
    bool ok = worst < 2e-4;
    printf("D=%d K=%d S=%d T=%d batch=%d micro-batch=%d: %s (worst %.2e)\n",
           D, K, S, T, batch, gpu.Bm, ok ? "PASS" : "FAIL", worst);
    return ok ? 0 : 1;
}

// A NaN weight must make both paths skip the update (nothing else changes,
// skip counter increments) and must make save() refuse to write.
static int nan_guard() {
    Config c; c.D = 32; c.K = 4; c.S = 2; c.T = 6; c.batch = 3;
    Model a(c), b(c);
    a.init_random(); b.init_random();
    a.p[a.L.W + 5] = NAN; b.p[b.L.W + 5] = NAN;
    std::vector<float> a0 = a.p;
    std::vector<unsigned char> data(500, 'x');
    for (size_t i = 0; i < data.size(); i++) data[i] = (unsigned char)('a' + i % 17);
    CpuTrainer cpu(a);
    GpuTrainer gpu(b);
    cpu.step(data.data(), (long)data.size(), 1, 0.002f);
    gpu.step(data.data(), (long)data.size(), 1, 0.002f);
    gpu.sync_to_host();
    size_t changed = 0;
    for (size_t i = 0; i < a0.size(); i++) {
        if (i == a.L.W + 5) continue;
        if (a.p[i] != a0[i] || b.p[i] != a0[i]) changed++;
    }
    bool saved = b.save("/tmp/train_core_tests/nan_guard.bin", 1);
    bool ok = cpu.skipped == 1 && gpu.skipped == 1 && changed == 0 && !saved;
    printf("nan guard: skipped cpu=%ld gpu=%ld changed=%zu saved=%d: %s\n",
           cpu.skipped, gpu.skipped, changed, (int)saved, ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}

int main() {
    int fails = nan_guard();
    fails += run(32, 4, 3, 6, 4, 384u << 20, 3);   // whole batch in one pass
    fails += run(24, 5, 2, 5, 5, 20000, 3);        // forces micro-batches incl. a short tail
    fails += run(256, 12, 2, 12, 4, 384u << 20, 2); // K>8 groups; R=48 > 32 rows per shared tile
    return fails;
}
