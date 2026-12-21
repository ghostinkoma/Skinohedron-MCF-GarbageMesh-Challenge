// Finite-difference check of the CPU path's analytic gradients.
// Built in double precision by run_tests.sh (float -> double rewrite).
#define main core_main
#include "train_core_double.cu"
#undef main

int main() {
    Config c; c.D = 16; c.K = 4; c.S = 3; c.T = 5; c.batch = 1;
    Model mo(c); mo.init_random();
    for (int i = 0; i < c.S * c.D; i++) {
        mo.p[mo.L.g + i] = 0.5 + mo.frand();
        mo.p[mo.L.b + i] = 0.2 * (mo.frand() - 0.5);
    }
    unsigned char xs[6] = {3, 17, 200, 45, 9, 77};
    CpuTrainer tr(mo);
    std::vector<double> gr(mo.L.total, 0), tmp(mo.L.total);
    tr.seq_grad(0, xs, xs + 1, gr.data());
    struct R { const char* n; size_t off, cnt; } rs[] = {
        {"E", mo.L.E + 3 * (size_t)c.D, (size_t)c.D}, {"W", mo.L.W, 40}, {"bo", mo.L.bo, 10},
        {"g", mo.L.g, (size_t)c.S * c.D}, {"b", mo.L.b, (size_t)c.S * c.D},
        {"gin", mo.L.gin, (size_t)c.D}, {"sp", mo.L.sp, 40}};
    int fails = 0;
    for (auto& r : rs) {
        double worst = 0;
        for (size_t j = 0; j < r.cnt; j++) {
            size_t i = r.off + j; double o = mo.p[i], h = 1e-6;
            mo.p[i] = o + h; double lp = tr.seq_grad(0, xs, xs + 1, tmp.data()) * c.T;
            mo.p[i] = o - h; double lm = tr.seq_grad(0, xs, xs + 1, tmp.data()) * c.T;
            mo.p[i] = o;
            double fd = (lp - lm) / (2 * h);
            worst = std::max(worst, fabs(fd - gr[i]) / (fabs(fd) + fabs(gr[i]) + 1e-3));
        }
        bool ok = worst < 1e-4;
        fails += !ok;
        printf("%-4s max rel err %.2e %s\n", r.n, worst, ok ? "PASS" : "FAIL");
    }
    return fails;
}
