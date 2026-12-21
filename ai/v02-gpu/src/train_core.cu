// Scatter-connect LM v02 trainer core: Java UI launches this process.
// Fixed S-parameter scatter propagation + learnable sparse connect,
// byte-level, tanh, manual BPTT, Adam, warmup+cosine, hashed sampler.
//
// Build (GTX 660 / Kepler):
//   nvcc -O3 -arch=sm_30 -o train_core.exe src\train_core.cu
// CPU fallback (no CUDA toolkit / no GPU):
//   g++ -O3 -fopenmp -x c++ -o train_core src/train_core.cu
// The CUDA path is compiled only when __CUDACC__ is defined; at runtime
// --device auto falls back to CPU if no CUDA device is present.
//
// Model file format is byte-compatible with ~/workspace/v02/train_sparse.c
// for the same D/K/S: E,W,bo,g,b,gin,sp (float32), perms,sp_idx (int32).
// A "<out>.meta" text sidecar records D/K/S/T so resume/UI can check shape.
// Stop file: create "<out>.stop" to request graceful shutdown (checked every
// log_every steps); the Java UI uses this for the Stop button.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <csignal>
#include <string>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define CUDA_CHECK(x) do{ cudaError_t e=(x); if(e!=cudaSuccess){ \
    fprintf(stderr,"CUDA error %s at %s:%d\n",cudaGetErrorString(e),__FILE__,__LINE__); exit(2);} }while(0)
#endif

// ---- portable high-resolution timer & atomic rename ----
#ifdef _WIN32
#include <windows.h>
static double now_sec(){
    LARGE_INTEGER f,c;
    QueryPerformanceFrequency(&f);
    QueryPerformanceCounter(&c);
    return (double)c.QuadPart/(double)f.QuadPart;
}
static int safe_rename(const char* a,const char* b){
    return MoveFileExA(a,b,MOVEFILE_REPLACE_EXISTING)?0:-1;
}
#else
#include <time.h>
static double now_sec(){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec+ts.tv_nsec*1e-9;
}
static int safe_rename(const char* a,const char* b){ return rename(a,b); }
#endif

static const int V = 256;
static volatile sig_atomic_t g_stop = 0;
static void on_signal(int){ g_stop = 1; }

struct Config {
    std::string corpus = "corpus/train300.txt";
    std::string out = "model-v02-gpu.bin";
    std::string init;                 // empty = random init
    std::string adam_in;              // empty/none = fresh Adam
    std::string device = "auto";      // auto|cuda|cpu
    int D = 1024, K = 128, S = 8, T = 64, batch = 32;
    long steps = 6000, start_step = 0, total_steps = 0;
    double lr = 0.002;
    unsigned long long seed = 20261221ULL;
    int checkpoint_every = 100, log_every = 10;
};

static unsigned long long splitmix64(unsigned long long x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
static long sample_start(unsigned long long seed, long gstep, int seq, long n, int T){
    unsigned long long h = splitmix64(seed ^ splitmix64(
        (unsigned long long)gstep*0x100000001b3ULL + (unsigned long long)seq*7919ULL));
    return (long)(h % (unsigned long long)(n - T - 1));
}

// Parameter layout in one flat array (same order as the .bin file).
struct Layout {
    size_t E, W, bo, g, b, gin, sp, total;
    Layout(int D,int K,int S){
        E=0; W=E+(size_t)V*D; bo=W+(size_t)V*D; g=bo+V; b=g+(size_t)S*D;
        gin=b+(size_t)S*D; sp=gin+D; total=sp+(size_t)D*K;
    }
};

struct Model {
    Config c; Layout L;
    std::vector<float> p, m, v;       // params, Adam m/v
    std::vector<int> perms, inv_perms, sp_idx;
    unsigned rng = 999;
    Model(const Config& cfg): c(cfg), L(cfg.D,cfg.K,cfg.S) {
        p.assign(L.total,0); m.assign(L.total,0); v.assign(L.total,0);
        perms.resize((size_t)c.S*c.D); inv_perms.resize((size_t)c.S*c.D);
        sp_idx.resize((size_t)c.D*c.K);
    }
    unsigned rnd(){ rng=rng*1664525u+1013904223u; return rng>>8; }
    float frand(){ return (rnd()&0xffffff)/16777216.0f; }
    float gauss(){ float u1=frand()+1e-9f,u2=frand();
        return sqrtf(-2*logf(u1))*cosf(6.2831853f*u2); }
    void init_random(){
        int D=c.D,K=c.K,S=c.S;
        for(size_t i=0;i<(size_t)V*D;i++){ p[L.E+i]=gauss()*0.05f; p[L.W+i]=gauss()*0.02f; }
        for(int i=0;i<S*D;i++){ p[L.g+i]=1; p[L.b+i]=0; }
        for(int i=0;i<D;i++) p[L.gin+i]=1;
        for(size_t i=0;i<(size_t)D*K;i++){ p[L.sp+i]=gauss()*0.5f/sqrtf((float)K); sp_idx[i]=(int)(rnd()%D); }
        build_perms();
    }
    void build_perms(){
        int D=c.D,S=c.S;
        for(int s=0;s<S;s++){
            int stride=1<<(s%11); if(stride>=D) stride=D/2;
            for(int i=0;i<D;i++){
                int q=((i/stride)%2==0)?i+stride:i-stride;
                q%=D; if(q<0)q+=D;
                perms[(size_t)s*D+i]=(q+s*37)%D;
            }
            for(int i=0;i<D;i++) inv_perms[(size_t)s*D+perms[(size_t)s*D+i]]=i;
        }
    }
    bool save(const std::string& path, long gstep){
        std::string tmp=path+".tmp";
        FILE* f=fopen(tmp.c_str(),"wb"); if(!f) return false;
        fwrite(p.data(),4,L.total,f);
        fwrite(perms.data(),4,perms.size(),f);
        fwrite(sp_idx.data(),4,sp_idx.size(),f);
        fclose(f);
        if(safe_rename(tmp.c_str(),path.c_str())!=0) return false;
        FILE* mf=fopen((path+".meta").c_str(),"w");
        if(mf){ fprintf(mf,"D=%d\nK=%d\nS=%d\nT=%d\nstep=%ld\nparams=%zu\n",
                        c.D,c.K,c.S,c.T,gstep,L.total); fclose(mf); }
        return save_adam(path,gstep);
    }
    bool save_adam(const std::string& path, long gstep){
        std::string ap=path+".adam", tmp=ap+".tmp";
        FILE* f=fopen(tmp.c_str(),"wb"); if(!f) return false;
        fwrite(&gstep,sizeof gstep,1,f);
        fwrite(m.data(),4,L.total,f); fwrite(v.data(),4,L.total,f);
        fclose(f);
        return safe_rename(tmp.c_str(),ap.c_str())==0;
    }
    bool load(const std::string& path){
        FILE* f=fopen(path.c_str(),"rb"); if(!f) return false;
        size_t ok=fread(p.data(),4,L.total,f);
        ok+=fread(perms.data(),4,perms.size(),f);
        ok+=fread(sp_idx.data(),4,sp_idx.size(),f);
        fclose(f);
        if(ok!=L.total+perms.size()+sp_idx.size()) return false;
        for(int s=0;s<c.S;s++)
            for(int i=0;i<c.D;i++) inv_perms[(size_t)s*c.D+perms[(size_t)s*c.D+i]]=i;
        return true;
    }
    bool load_adam(const std::string& path, long* step_out){
        FILE* f=fopen(path.c_str(),"rb"); if(!f) return false;
        long gs=0; if(fread(&gs,sizeof gs,1,f)!=1){ fclose(f); return false; }
        size_t ok=fread(m.data(),4,L.total,f)+fread(v.data(),4,L.total,f);
        fclose(f);
        if(ok!=2*L.total) return false;
        if(step_out) *step_out=gs;
        return true;
    }
};

// ---------------- CPU path ----------------
struct CpuTrainer {
    Model& mo; int NT;
    std::vector<std::vector<float>> grads;
    explicit CpuTrainer(Model& m): mo(m) {
        NT=1;
        #ifdef _OPENMP
        NT=omp_get_max_threads(); if(NT>8)NT=8;
        #endif
        grads.assign(NT, std::vector<float>(mo.L.total,0));
    }
    double seq_grad(int tid, const unsigned char* xs, const unsigned char* ys, float* gr){
        const Config& c=mo.c; const Layout& L=mo.L;
        const float* p=mo.p.data(); int D=c.D,K=c.K,S=c.S,T=c.T;
        std::vector<float> u((size_t)T*S*D), xc((size_t)T*S*D),
            xf((size_t)T*D), so((size_t)T*D), probs((size_t)T*V),
            h(D,0), x(D), y(D);
        double loss=0;
        for(int t=0;t<T;t++){
            for(int i=0;i<D;i++) x[i]=h[i]+p[L.gin+i]*p[L.E+(size_t)xs[t]*D+i];
            for(int s=0;s<S;s++){
                for(int q=0;q<D;q+=4){ float mm=0.5f*(x[q]+x[q+1]+x[q+2]+x[q+3]);
                    y[q]=mm-x[q];y[q+1]=mm-x[q+1];y[q+2]=mm-x[q+2];y[q+3]=mm-x[q+3]; }
                for(int i=0;i<D;i++){
                    float uu=y[mo.perms[(size_t)s*D+i]];
                    u[((size_t)t*S+s)*D+i]=uu;
                    x[i]=tanhf(p[L.g+(size_t)s*D+i]*uu+p[L.b+(size_t)s*D+i]);
                    xc[((size_t)t*S+s)*D+i]=x[i];
                }
            }
            memcpy(&xf[(size_t)t*D],x.data(),sizeof(float)*D);
            for(int i=0;i<D;i++){
                float acc=0;
                for(int k=0;k<K;k++) acc+=p[L.sp+(size_t)i*K+k]*x[mo.sp_idx[(size_t)i*K+k]];
                float s2=tanhf(acc/sqrtf((float)K));
                so[(size_t)t*D+i]=s2; h[i]=x[i]+0.5f*s2;
            }
            float mx=-1e30f, logits[V];
            for(int r=0;r<V;r++){ float acc=p[L.bo+r]; const float*row=&p[L.W+(size_t)r*D];
                for(int j=0;j<D;j++) acc+=row[j]*h[j];
                logits[r]=acc; if(acc>mx)mx=acc; }
            float sum=0;
            for(int r=0;r<V;r++){ probs[(size_t)t*V+r]=expf(logits[r]-mx); sum+=probs[(size_t)t*V+r]; }
            for(int r=0;r<V;r++) probs[(size_t)t*V+r]/=sum;
            loss-=log(probs[(size_t)t*V+ys[t]]+1e-12);
        }
        std::vector<float> dh(D,0), dx(D), du(D), dy(D);
        for(int t=T-1;t>=0;t--){
            float* xft=&xf[(size_t)t*D]; float* sot=&so[(size_t)t*D];
            for(int i=0;i<D;i++) h[i]=xft[i]+0.5f*sot[i];
            float dl[V]; memcpy(dl,&probs[(size_t)t*V],sizeof dl); dl[ys[t]]-=1;
            for(int r=0;r<V;r++){
                gr[L.bo+r]+=dl[r];
                float* gw=&gr[L.W+(size_t)r*D]; const float* row=&p[L.W+(size_t)r*D];
                for(int j=0;j<D;j++){ gw[j]+=dl[r]*h[j]; dh[j]+=dl[r]*row[j]; }
            }
            memcpy(dx.data(),dh.data(),sizeof(float)*D);
            for(int i=0;i<D;i++){
                float pre=0.5f*dh[i]*(1-sot[i]*sot[i])/sqrtf((float)K);
                for(int k=0;k<K;k++){
                    gr[L.sp+(size_t)i*K+k]+=pre*xft[mo.sp_idx[(size_t)i*K+k]];
                    dx[mo.sp_idx[(size_t)i*K+k]]+=pre*p[L.sp+(size_t)i*K+k];
                }
            }
            for(int s=S-1;s>=0;s--){
                for(int i=0;i<D;i++){
                    float xo=xc[((size_t)t*S+s)*D+i];
                    float dpre=dx[i]*(1-xo*xo);
                    gr[L.g+(size_t)s*D+i]+=dpre*u[((size_t)t*S+s)*D+i];
                    gr[L.b+(size_t)s*D+i]+=dpre;
                    du[i]=dpre*p[L.g+(size_t)s*D+i];
                }
                for(int i=0;i<D;i++) dy[mo.inv_perms[(size_t)s*D+i]]=du[i];
                for(int q=0;q<D;q+=4){ float mm=0.5f*(dy[q]+dy[q+1]+dy[q+2]+dy[q+3]);
                    dx[q]=mm-dy[q];dx[q+1]=mm-dy[q+1];dx[q+2]=mm-dy[q+2];dx[q+3]=mm-dy[q+3]; }
            }
            for(int i=0;i<D;i++){
                gr[L.gin+i]+=dx[i]*p[L.E+(size_t)xs[t]*D+i];
                gr[L.E+(size_t)xs[t]*D+i]+=dx[i]*p[L.gin+i];
            }
            memcpy(dh.data(),dx.data(),sizeof(float)*D);
        }
        (void)tid;
        return loss/T;
    }
    double step(const unsigned char* data, long n, long gstep, float lr){
        const Config& c=mo.c;
        for(auto& g: grads) std::fill(g.begin(),g.end(),0.0f);
        double loss=0;
        #pragma omp parallel num_threads(NT) reduction(+:loss)
        {
            int tid=0;
            #ifdef _OPENMP
            tid=omp_get_thread_num();
            #endif
            #pragma omp for schedule(dynamic,1)
            for(int seq=0;seq<c.batch;seq++){
                long st=sample_start(c.seed,gstep,seq,n,c.T);
                loss+=seq_grad(tid,data+st,data+st+1,grads[tid].data());
            }
        }
        adam_update(lr,gstep);
        return loss/c.batch;
    }
    void adam_update(float lr, long gstep){
        float bc1=1-powf(0.9f,(float)gstep), bc2=1-powf(0.999f,(float)gstep);
        #pragma omp parallel for num_threads(NT) schedule(static)
        for(long i=0;i<(long)mo.L.total;i++){
            float gr=0; for(int t=0;t<NT;t++) gr+=grads[t][i];
            gr/=mo.c.batch;
            if(gr>1)gr=1; if(gr<-1)gr=-1;
            mo.m[i]=0.9f*mo.m[i]+0.1f*gr;
            mo.v[i]=0.999f*mo.v[i]+0.001f*gr*gr;
            mo.p[i]-=lr*(mo.m[i]/bc1)/(sqrtf(mo.v[i]/bc2)+1e-8f);
        }
    }
};

#ifdef __CUDACC__
// ---------------- CUDA path (Kepler sm_30 friendly) ----------------
// One block per sequence, 256 threads stride over D. Plain global memory +
// float atomicAdd (supported on sm_30). No cooperative groups. Micro-batching
// caps the u/xc activation cache at ~384 MB so D=4096 K=256 fits GTX 660.
struct GpuOff { int E,W,bo,g,b,gin,sp; };
__global__ void k_input(const float* p,GpuOff o,const unsigned char* xs,
                        const float* h,float* x,int D,int T,int t){
    int seq=blockIdx.x; int tok=xs[seq*T+t];
    for(int i=threadIdx.x;i<D;i+=blockDim.x)
        x[seq*D+i]=h[seq*D+i]+p[o.gin+i]*p[o.E+tok*D+i];
}
__global__ void k_scatter_y(const float* x,float* y,int D){
    int seq=blockIdx.x; const float* xs=x+seq*D; float* ys=y+seq*D;
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        int q=i&~3; float mm=0.5f*(xs[q]+xs[q+1]+xs[q+2]+xs[q+3]);
        ys[i]=mm-xs[i];
    }
}
// FIX: added T_val param; replaced gridDim.y (which caused B*T blocks) with T_val.
// Launch with <<<B,256>>> (not <<<dim3(B,T),256>>>).
__global__ void k_scatter_x(const float* p,GpuOff o,const int* perms,const float* y,
                            float* x,float* u,float* xc,int D,int S,int T_val,int t,int s){
    int seq=blockIdx.x;
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        float uu=y[seq*D+perms[s*D+i]];
        u[((seq*T_val+t)*S+s)*D+i]=uu;
        float vv=tanhf(p[o.g+s*D+i]*uu+p[o.b+s*D+i]);
        xc[((seq*T_val+t)*S+s)*D+i]=vv;
        x[seq*D+i]=vv;
    }
}
__global__ void k_sparse(const float* p,GpuOff o,const int* sp_idx,const float* x,
                         float* xf,float* so,float* h,int D,int K,int T,int t){
    int seq=blockIdx.x; float inv=1.0f/sqrtf((float)K);
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        float xi=x[seq*D+i]; xf[(seq*T+t)*D+i]=xi;
        float acc=0;
        for(int k=0;k<K;k++) acc+=p[o.sp+i*K+k]*x[seq*D+sp_idx[i*K+k]];
        float s2=tanhf(acc*inv);
        so[(seq*T+t)*D+i]=s2; h[seq*D+i]=xi+0.5f*s2;
    }
}
__global__ void k_logits(const float* p,GpuOff o,const float* h,float* logits,int D){
    int seq=blockIdx.x, r=threadIdx.x; // blockDim.x == V == 256
    float acc=p[o.bo+r]; const float* row=p+o.W+r*D; const float* hh=h+seq*D;
    for(int j=0;j<D;j++) acc+=row[j]*hh[j];
    logits[seq*256+r]=acc;
}
// FIX: replaced single-thread version (if(threadIdx.x!=0) return) with
// 256-thread parallel softmax using warp shuffle reductions (sm_30+).
// Launch: k_softmax<<<B,256>>>
__global__ void k_softmax(const unsigned char* ys,float* logits,float* probs,
                          float* loss,int T,int t){
    int seq=blockIdx.x;
    int tid=threadIdx.x;        // one thread per vocab element (0..255)
    __shared__ float smem[8];   // 8 warps

    float lv=logits[seq*256+tid];

    // warp-level max
    float wmax=lv;
    for(int off=16;off>=1;off>>=1) wmax=fmaxf(wmax,__shfl_down_sync(0xffffffffu,wmax,off));
    int warp=tid>>5, lane=tid&31;
    if(lane==0) smem[warp]=wmax;
    __syncthreads();
    // block-level max (read by all threads)
    float gmax=smem[0];
    for(int i=1;i<8;i++) gmax=fmaxf(gmax,smem[i]);

    // exp and store
    float ev=expf(lv-gmax);
    probs[(seq*T+t)*256+tid]=ev;

    // warp-level sum
    float wsum=ev;
    for(int off=16;off>=1;off>>=1) wsum+=__shfl_down_sync(0xffffffffu,wsum,off);
    if(lane==0) smem[warp]=wsum;
    __syncthreads();
    float gsum=smem[0];
    for(int i=1;i<8;i++) gsum+=smem[i];

    // normalize
    probs[(seq*T+t)*256+tid]/=gsum;
    __syncthreads();

    // loss accumulation: only the correct-token thread contributes
    if(tid==(int)ys[seq*T+t])
        atomicAdd(loss,-logf(probs[(seq*T+t)*256+tid]+1e-12f));
}
__global__ void k_head_bwd(const float* p,GpuOff o,float* gr,const unsigned char* ys,
                           const float* probs,const float* xf,const float* so,
                           float* dh,int D,int T,int t){
    int seq=blockIdx.x; int ytok=ys[seq*T+t];
    for(int j=threadIdx.x;j<D;j+=blockDim.x){
        float hj=xf[(seq*T+t)*D+j]+0.5f*so[(seq*T+t)*D+j];
        float acc=0;
        for(int r=0;r<256;r++){
            float dl=probs[(seq*T+t)*256+r]-(r==ytok?1.0f:0.0f);
            atomicAdd(&gr[o.W+r*D+j],dl*hj);
            acc+=dl*p[o.W+r*D+j];
        }
        dh[seq*D+j]+=acc;
    }
    if(threadIdx.x<256){
        int r=threadIdx.x;
        float dl=probs[(seq*T+t)*256+r]-(r==ytok?1.0f:0.0f);
        atomicAdd(&gr[o.bo+r],dl);
    }
}
__global__ void k_copy(const float* a,float* b,int D){
    int seq=blockIdx.x;
    for(int i=threadIdx.x;i<D;i+=blockDim.x) b[seq*D+i]=a[seq*D+i];
}
__global__ void k_sparse_bwd(const float* p,GpuOff o,float* gr,const int* sp_idx,
                             const float* xf,const float* so,const float* dh,
                             float* dx,int D,int K,int T,int t){
    int seq=blockIdx.x; float inv=1.0f/sqrtf((float)K);
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        float s2=so[(seq*T+t)*D+i];
        float pre=0.5f*dh[seq*D+i]*(1-s2*s2)*inv;
        for(int k=0;k<K;k++){
            atomicAdd(&gr[o.sp+i*K+k],pre*xf[(seq*T+t)*D+sp_idx[i*K+k]]);
            atomicAdd(&dx[seq*D+sp_idx[i*K+k]],pre*p[o.sp+i*K+k]);
        }
    }
}
__global__ void k_scatter_bwd1(const float* p,GpuOff o,float* gr,const float* u,
                               const float* xc,const float* dx,float* du,
                               int D,int S,int T,int t,int s){
    int seq=blockIdx.x;
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        float xo=xc[((seq*T+t)*S+s)*D+i];
        float dpre=dx[seq*D+i]*(1-xo*xo);
        atomicAdd(&gr[o.g+s*D+i],dpre*u[((seq*T+t)*S+s)*D+i]);
        atomicAdd(&gr[o.b+s*D+i],dpre);
        du[seq*D+i]=dpre*p[o.g+s*D+i];
    }
}
__global__ void k_scatter_bwd2(const int* inv,const float* du,float* dy,int D,int s){
    int seq=blockIdx.x;
    for(int i=threadIdx.x;i<D;i+=blockDim.x) dy[seq*D+inv[s*D+i]]=du[seq*D+i];
}
__global__ void k_scatter_bwd3(const float* dy,float* dx,int D){
    int seq=blockIdx.x; const float* dys=dy+seq*D; float* dxs=dx+seq*D;
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        int q=i&~3; float mm=0.5f*(dys[q]+dys[q+1]+dys[q+2]+dys[q+3]);
        dxs[i]=mm-dys[i];
    }
}
__global__ void k_embed_bwd(const float* p,GpuOff o,float* gr,const unsigned char* xs,
                            const float* dx,float* dh,int D,int T,int t){
    int seq=blockIdx.x; int tok=xs[seq*T+t];
    for(int i=threadIdx.x;i<D;i+=blockDim.x){
        atomicAdd(&gr[o.gin+i],dx[seq*D+i]*p[o.E+tok*D+i]);
        atomicAdd(&gr[o.E+tok*D+i],dx[seq*D+i]*p[o.gin+i]);
        dh[seq*D+i]=dx[seq*D+i];
    }
}
__global__ void k_adam(float* p,float* m,float* v,const float* gr,long total,
                       float lr,float bc1,float bc2,int batch){
    long i=(long)blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=total) return;
    float g=gr[i]/batch;
    g=fminf(1.0f,fmaxf(-1.0f,g));
    m[i]=0.9f*m[i]+0.1f*g;
    v[i]=0.999f*v[i]+0.001f*g*g;
    p[i]-=lr*(m[i]/bc1)/(sqrtf(v[i]/bc2)+1e-8f);
}

struct GpuTrainer {
    Model& mo; GpuOff o; int Bm;
    float *p,*gr,*m,*v,*u,*xc,*xf,*so,*probs,*h,*x,*y,*dh,*dx,*du,*dy,*logits,*dloss;
    int *perms,*inv,*sp_idx; unsigned char *xs,*ys;
    explicit GpuTrainer(Model& model): mo(model) {
        const Config& c=mo.c;
        o={(int)mo.L.E,(int)mo.L.W,(int)mo.L.bo,(int)mo.L.g,(int)mo.L.b,
           (int)mo.L.gin,(int)mo.L.sp};
        size_t cache_per_seq=(size_t)2*c.T*c.S*c.D*sizeof(float);
        Bm=c.batch;
        while(Bm>1 && cache_per_seq*(size_t)Bm>384u*1024*1024) Bm/=2;
        printf("CUDA micro-batch %d (effective batch %d)\n",Bm,c.batch);
        size_t P=mo.L.total;
        CUDA_CHECK(cudaMalloc(&p,P*4)); CUDA_CHECK(cudaMalloc(&gr,P*4));
        CUDA_CHECK(cudaMalloc(&m,P*4)); CUDA_CHECK(cudaMalloc(&v,P*4));
        CUDA_CHECK(cudaMemcpy(p,mo.p.data(),P*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(m,mo.m.data(),P*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(v,mo.v.data(),P*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMalloc(&perms,mo.perms.size()*4));
        CUDA_CHECK(cudaMalloc(&inv,mo.inv_perms.size()*4));
        CUDA_CHECK(cudaMalloc(&sp_idx,mo.sp_idx.size()*4));
        CUDA_CHECK(cudaMemcpy(perms,mo.perms.data(),mo.perms.size()*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(inv,mo.inv_perms.data(),mo.inv_perms.size()*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(sp_idx,mo.sp_idx.data(),mo.sp_idx.size()*4,cudaMemcpyHostToDevice));
        size_t cache=(size_t)Bm*c.T*c.S*c.D;
        CUDA_CHECK(cudaMalloc(&u,cache*4)); CUDA_CHECK(cudaMalloc(&xc,cache*4));
        CUDA_CHECK(cudaMalloc(&xf,(size_t)Bm*c.T*c.D*4));
        CUDA_CHECK(cudaMalloc(&so,(size_t)Bm*c.T*c.D*4));
        CUDA_CHECK(cudaMalloc(&probs,(size_t)Bm*c.T*V*4));
        size_t bd=(size_t)Bm*c.D*4;
        CUDA_CHECK(cudaMalloc(&h,bd)); CUDA_CHECK(cudaMalloc(&x,bd));
        CUDA_CHECK(cudaMalloc(&y,bd)); CUDA_CHECK(cudaMalloc(&dh,bd));
        CUDA_CHECK(cudaMalloc(&dx,bd)); CUDA_CHECK(cudaMalloc(&du,bd));
        CUDA_CHECK(cudaMalloc(&dy,bd));
        CUDA_CHECK(cudaMalloc(&logits,(size_t)Bm*V*4));
        CUDA_CHECK(cudaMalloc(&dloss,4));
        CUDA_CHECK(cudaMalloc(&xs,(size_t)Bm*c.T));
        CUDA_CHECK(cudaMalloc(&ys,(size_t)Bm*c.T));
    }
    void sync_to_host(){
        size_t P=mo.L.total;
        CUDA_CHECK(cudaMemcpy(mo.p.data(),p,P*4,cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(mo.m.data(),m,P*4,cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(mo.v.data(),v,P*4,cudaMemcpyDeviceToHost));
    }
    double step(const unsigned char* data,long n,long gstep,float lr){
        const Config& c=mo.c; int D=c.D,K=c.K,S=c.S,T=c.T;
        CUDA_CHECK(cudaMemset(gr,0,mo.L.total*4));
        double total_loss=0; int seq_done=0;
        std::vector<unsigned char> hxs((size_t)Bm*T),hys((size_t)Bm*T);
        while(seq_done<c.batch){
            int B=std::min(Bm,c.batch-seq_done);
            for(int seq=0;seq<B;seq++){
                long st=sample_start(c.seed,gstep,seq_done+seq,n,T);
                memcpy(&hxs[(size_t)seq*T],data+st,T);
                memcpy(&hys[(size_t)seq*T],data+st+1,T);
            }
            CUDA_CHECK(cudaMemcpy(xs,hxs.data(),(size_t)B*T,cudaMemcpyHostToDevice));
            CUDA_CHECK(cudaMemcpy(ys,hys.data(),(size_t)B*T,cudaMemcpyHostToDevice));
            CUDA_CHECK(cudaMemset(h,0,(size_t)B*D*4));
            CUDA_CHECK(cudaMemset(dloss,0,4));
            for(int t=0;t<T;t++){
                k_input<<<B,256>>>(p,o,xs,h,x,D,T,t);
                for(int s=0;s<S;s++){
                    k_scatter_y<<<B,256>>>(x,y,D);
                    // FIX: launch B blocks (not B*T); T passed explicitly as T_val
                    k_scatter_x<<<B,256>>>(p,o,perms,y,x,u,xc,D,S,T,t,s);
                }
                k_sparse<<<B,256>>>(p,o,sp_idx,x,xf,so,h,D,K,T,t);
                k_logits<<<B,256>>>(p,o,h,logits,D);
                // FIX: 256 threads per block for parallel softmax
                k_softmax<<<B,256>>>(ys,logits,probs,dloss,T,t);
            }
            CUDA_CHECK(cudaMemset(dh,0,(size_t)B*D*4));
            for(int t=T-1;t>=0;t--){
                k_head_bwd<<<B,256>>>(p,o,gr,ys,probs,xf,so,dh,D,T,t);
                k_copy<<<B,256>>>(dh,dx,D);
                k_sparse_bwd<<<B,256>>>(p,o,gr,sp_idx,xf,so,dh,dx,D,K,T,t);
                for(int s=S-1;s>=0;s--){
                    k_scatter_bwd1<<<B,256>>>(p,o,gr,u,xc,dx,du,D,S,T,t,s);
                    k_scatter_bwd2<<<B,256>>>(inv,du,dy,D,s);
                    k_scatter_bwd3<<<B,256>>>(dy,dx,D);
                }
                k_embed_bwd<<<B,256>>>(p,o,gr,xs,dx,dh,D,T,t);
            }
            float hloss=0;
            CUDA_CHECK(cudaMemcpy(&hloss,dloss,4,cudaMemcpyDeviceToHost));
            total_loss+=hloss/T;
            seq_done+=B;
        }
        float bc1=1-powf(0.9f,(float)gstep), bc2=1-powf(0.999f,(float)gstep);
        long total=(long)mo.L.total;
        k_adam<<<(unsigned)((total+255)/256),256>>>(p,m,v,gr,total,lr,bc1,bc2,c.batch);
        CUDA_CHECK(cudaGetLastError());
        return total_loss/c.batch;
    }
};
#endif // __CUDACC__

static bool parse_args(int argc,char**argv,Config& c){
    for(int i=1;i<argc;i++){
        std::string a=argv[i];
        auto val=[&]()->const char*{ return i+1<argc?argv[++i]:""; };
        if(a=="--corpus")c.corpus=val();
        else if(a=="--out")c.out=val();
        else if(a=="--init")c.init=val();
        else if(a=="--adam")c.adam_in=val();
        else if(a=="--device")c.device=val();
        else if(a=="--D")c.D=atoi(val());
        else if(a=="--K")c.K=atoi(val());
        else if(a=="--S")c.S=atoi(val());
        else if(a=="--T")c.T=atoi(val());
        else if(a=="--batch")c.batch=atoi(val());
        else if(a=="--steps")c.steps=atol(val());
        else if(a=="--start-step")c.start_step=atol(val());
        else if(a=="--total-steps")c.total_steps=atol(val());
        else if(a=="--lr")c.lr=atof(val());
        else if(a=="--seed")c.seed=strtoull(val(),NULL,10);
        else if(a=="--checkpoint-every")c.checkpoint_every=atoi(val());
        else if(a=="--log-every")c.log_every=atoi(val());
        else if(a=="--help"){
            printf("usage: train_core --corpus F --D 1024 --K 128 --steps 6000 --lr 0.002\n"
                   "  --out model.bin [--init model.bin] [--adam model.bin.adam]\n"
                   "  [--start-step N] [--total-steps N] [--batch 32] [--T 64] [--S 8]\n"
                   "  [--seed N] [--device auto|cuda|cpu] [--checkpoint-every 100]\n");
            return false;
        } else { fprintf(stderr,"unknown arg %s\n",a.c_str()); return false; }
    }
    if(c.total_steps<c.start_step+c.steps) c.total_steps=c.start_step+c.steps;
    return true;
}

int main(int argc,char**argv){
    Config c;
    if(!parse_args(argc,argv,c)) return 1;
    if(c.D%4!=0||c.D<4||c.K<1||c.S<1||c.T<2||c.batch<1){
        fprintf(stderr,"D must be a multiple of 4; K/S/T/batch positive\n"); return 1;
    }
    FILE* f=fopen(c.corpus.c_str(),"rb");
    if(!f){ perror("corpus"); return 1; }
    fseek(f,0,SEEK_END); long n=ftell(f); fseek(f,0,SEEK_SET);
    std::vector<unsigned char> data(n);
    if(fread(data.data(),1,n,f)!=(size_t)n){ fprintf(stderr,"corpus read failed\n"); return 1; }
    fclose(f);
    if(n<c.T+2){ fprintf(stderr,"corpus too small\n"); return 1; }

    Model mo(c);
    mo.init_random();
    if(!c.init.empty()){
        if(mo.load(c.init)) printf("init from %s\n",c.init.c_str());
        else { fprintf(stderr,"cannot load init %s (shape D=%d K=%d S=%d?)\n",
                       c.init.c_str(),c.D,c.K,c.S); return 1; }
    }
    if(!c.adam_in.empty()&&c.adam_in!="none"){
        long astep=-1;
        if(mo.load_adam(c.adam_in,&astep))
            printf("adam resumed from %s at step %ld\n",c.adam_in.c_str(),astep);
        else { fprintf(stderr,"cannot load adam %s\n",c.adam_in.c_str()); return 1; }
        if(astep!=c.start_step)
            fprintf(stderr,"warning: adam step %ld != start_step %ld\n",astep,c.start_step);
    }

    bool use_cuda=false;
#ifdef __CUDACC__
    if(c.device!="cpu"){
        int count=0;
        if(cudaGetDeviceCount(&count)==cudaSuccess&&count>0){
            cudaDeviceProp prop; cudaGetDeviceProperties(&prop,0);
            printf("CUDA device: %s (sm_%d%d, %zu MB)\n",prop.name,prop.major,prop.minor,
                   prop.totalGlobalMem/1048576);
            use_cuda=true;
        } else if(c.device=="cuda"){
            fprintf(stderr,"--device cuda but no CUDA device found\n"); return 1;
        }
    }
#else
    if(c.device=="cuda"){
        fprintf(stderr,"built without CUDA; rebuild with nvcc -arch=sm_30\n"); return 1;
    }
#endif
    printf("corpus %ld bytes D=%d K=%d S=%d T=%d batch=%d params=%zu device=%s\n",
           n,c.D,c.K,c.S,c.T,c.batch,mo.L.total,use_cuda?"cuda":"cpu");
    printf("seed %llu start_step %ld total_steps %ld lr %g out %s\n",
           c.seed,c.start_step,c.total_steps,c.lr,c.out.c_str());
    fflush(stdout);

    signal(SIGINT,on_signal); signal(SIGTERM,on_signal);
    CpuTrainer cpu(mo);
#ifdef __CUDACC__
    GpuTrainer* gpu = use_cuda ? new GpuTrainer(mo) : nullptr;
#endif
    double t0=now_sec();
    long done=0;
    for(long step=1;step<=c.steps;step++){
        long gstep=c.start_step+step;
        float warm=gstep<200?(float)gstep/200.0f:1.0f;
        float lr=(float)c.lr*warm*0.5f*(1+cosf(3.14159265f*(float)gstep/(float)c.total_steps));
        double loss;
#ifdef __CUDACC__
        loss = gpu ? gpu->step(data.data(),n,gstep,lr)
                   : cpu.step(data.data(),n,gstep,lr);
#else
        loss = cpu.step(data.data(),n,gstep,lr);
#endif
        done=step;
        if(step==1||step%c.log_every==0){
            double sec=now_sec()-t0;
            printf("STEP %ld loss %.4f lr %.6f elapsed %.1fs rate %.2f steps/s\n",
                   gstep,loss,lr,sec,step/sec);
            fflush(stdout);
            // stop file: GUI / external process can create "<out>.stop" for graceful stop
            { std::string sf=c.out+".stop"; FILE* ff=fopen(sf.c_str(),"r");
              if(ff){ fclose(ff); remove(sf.c_str()); g_stop=1; } }
        }
        if(step%c.checkpoint_every==0){
#ifdef __CUDACC__
            if(gpu) gpu->sync_to_host();
#endif
            if(mo.save(c.out,gstep)) printf("checkpoint step %ld -> %s\n",gstep,c.out.c_str());
            fflush(stdout);
        }
        if(g_stop){ printf("stop requested at step %ld\n",gstep); break; }
    }
    long final_step=c.start_step+done;
#ifdef __CUDACC__
    if(gpu) gpu->sync_to_host();
#endif
    mo.save(c.out,final_step);
    double sec=now_sec()-t0;
    printf("DONE steps %ld elapsed %.1fs rate %.2f steps/s saved %s\n",
           done,sec,done/sec,c.out.c_str());
    return 0;
}
