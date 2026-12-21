// Minimal CPU emulation of the CUDA subset used by train_core.cu, so the GPU
// path can be checked against the CPU path on machines without a GPU.
// Blocks run one after another; threads of a block run as std::threads with a
// barrier for __syncthreads. __shared__ becomes static (safe: blocks are serial).
#pragma once
#include <barrier>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <thread>
#include <vector>

struct dim3 { unsigned x, y, z; dim3(unsigned a = 1, unsigned b = 1, unsigned c = 1) : x(a), y(b), z(c) {} };
struct emu_uint3 { unsigned x, y, z; };

namespace cuemu {
inline thread_local emu_uint3 tIdx, bIdx;
inline thread_local dim3 bDim, gDim;
inline std::barrier<>* bar = nullptr;
inline std::vector<unsigned char> dynsh;
inline std::mutex amx;

template <class F, class... A>
void launch(dim3 g, dim3 b, size_t sh, F f, A... a) {
    dynsh.assign(sh + 16, 0);
    for (unsigned by = 0; by < g.y; by++)
        for (unsigned bx = 0; bx < g.x; bx++) {
            std::barrier<> br(b.x);
            bar = &br;
            std::vector<std::thread> th;
            th.reserve(b.x);
            for (unsigned t = 0; t < b.x; t++)
                th.emplace_back([&, t] {
                    tIdx = {t, 0, 0}; bIdx = {bx, by, 0}; bDim = b; gDim = g;
                    f(a...);
                });
            for (auto& x : th) x.join();
        }
}
}  // namespace cuemu

#define threadIdx cuemu::tIdx
#define blockIdx cuemu::bIdx
#define blockDim cuemu::bDim
#define gridDim cuemu::gDim
#define __global__
#define __device__
#define __shared__ static

inline void __syncthreads() { cuemu::bar->arrive_and_wait(); }
inline float atomicAdd(float* p, float v) {
    std::lock_guard<std::mutex> l(cuemu::amx);
    float o = *p; *p = o + v; return o;
}

typedef int cudaError_t;
enum { cudaSuccess = 0 };
enum cudaMemcpyKind { cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost, cudaMemcpyDeviceToDevice };
inline const char* cudaGetErrorString(cudaError_t) { return "emu"; }
inline cudaError_t cudaMalloc(void** p, size_t n) { *p = calloc(1, n ? n : 1); return 0; }
inline cudaError_t cudaMemcpy(void* d, const void* s, size_t n, cudaMemcpyKind) { memcpy(d, s, n); return 0; }
inline cudaError_t cudaMemset(void* d, int v, size_t n) { memset(d, v, n); return 0; }
inline cudaError_t cudaGetLastError() { return 0; }
