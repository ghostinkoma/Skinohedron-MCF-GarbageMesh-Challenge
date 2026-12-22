// Scatter-connect LM v02 trainer core: Java UI launches this process.
// Fixed S-parameter scatter propagation + learnable sparse connect,
// byte-level, tanh, manual BPTT, Adam, warmup+cosine, hashed sampler.
//
// Build (GTX 660 / Kepler sm_30 needs CUDA 10.2 + VS 2019 host compiler):
//   nvcc -O3 -arch=sm_30 -Xcompiler /openmp -o train_core.exe src\train_core.cu
// CPU fallback (no CUDA toolkit / no GPU):
//   g++ -O3 -fopenmp -x c++ -o train_core src/train_core.cu
// The CUDA path is compiled only when __CUDACC__ is defined; at runtime
// --device auto falls back to CPU if no CUDA device is present.
//
// Model file format: E,W,bo,g,b,gin,sp (float32), perms,sp_idx (int32).
// A "<out>.meta" text sidecar records D/K/S/T so resume/UI can check shape.
// Stop file: create "<out>.stop" to request graceful shutdown (checked every
// log_every steps); the Java UI uses this for the Stop button.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cfloat>
#include <csignal>
#include <string>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef __CUDACC__
#include <cuda_runtime.h>
#endif
#if defined(__CUDACC__) || defined(CUDA_EMU)
#define HAVE_GPU_PATH 1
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
// NaN compares false, so this rejects both NaN and +-inf
static inline bool finite_f(float x){ return fabsf(x)<=FLT_MAX; }
static bool all_finite(const float* a,size_t n){
    for(size_t i=0;i<n;i++) if(!finite_f(a[i])) return false;
    return true;
}
static void warn_skip(long gstep,long skipped){
    printf("WARN non-finite loss/gradient at step %ld; update skipped (%ld so far)\n",gstep,skipped);
    fflush(stdout);
}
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
    std::vector<int> perms, sp_idx;
    unsigned rng = 999;
    Model(const Config& cfg): c(cfg), L(cfg.D,cfg.K,cfg.S) {
        p.assign(L.total,0); m.assign(L.total,0); v.assign(L.total,0);
        perms.resize((size_t)c.S*c.D);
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
        }
    }
    bool save(const std::string& path, long gstep){
        if(!all_finite(p.data(),L.total)){
            fprintf(stderr,"refusing to save non-finite parameters to %s (step %ld)\n",
                    path.c_str(),gstep);
            return false;
        }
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
        return ok==L.total+perms.size()+sp_idx.size();
    }
    bool load_adam(const std::string& path, long* step_out){
        FILE* f=fopen(path.c_str(),"rb"); if(!f) return false;
        long gs=0; if(fread(&gs,sizeof gs,1,f)!=1){ fclose(f); return false; }
        // two statements: the operands of '+' have no evaluation order, and MSVC
        // read v first, which swapped m and v on resume (negative v -> NaN)
        size_t ok=fread(m.data(),4,L.total,f);
        ok+=fread(v.data(),4,L.total,f);
        fclose(f);
        if(ok!=2*L.total) return false;
        if(step_out) *step_out=gs;
        return true;
    }
};

// ---------------- CPU path ----------------
struct CpuTrainer {
    Model& mo; int NT; long skipped=0;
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
                // forward was u[i]=y[perm[i]], so the gradient flows back to y[perm[i]]
                for(int i=0;i<D;i++) dy[mo.perms[(size_t)s*D+i]]=du[i];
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
        int bad=finite_f((float)loss)?0:1;
        if(!bad){
            #pragma omp parallel for num_threads(NT) reduction(|:bad)
            for(long i=0;i<(long)mo.L.total;i++){
                float g=0; for(int t=0;t<NT;t++) g+=grads[t][i];
                if(!finite_f(g)) bad=1;
            }
        }
        if(bad) warn_skip(gstep,++skipped);
        else adam_update(lr,gstep);
        return loss/c.batch;
    }
    void adam_update(float lr, long gstep){
        float bc1=1-powf(0.9f,(float)gstep), bc2=1-powf(0.999f,(float)gstep);
        #pragma omp parallel for num_threads(NT) schedule(static)
        for(long i=0;i<(long)mo.L.total;i++){
            float gr=0; for(int t=0;t<NT;t++) gr+=grads[t][i];
            gr/=mo.c.batch;
            if(gr>1) gr=1;
            if(gr<-1) gr=-1;
            mo.m[i]=0.9f*mo.m[i]+0.1f*gr;
            mo.v[i]=0.999f*mo.v[i]+0.001f*gr*gr;
            mo.p[i]-=lr*(mo.m[i]/bc1)/(sqrtf(mo.v[i]/bc2)+1e-8f);
        }
    }
};

#ifdef HAVE_GPU_PATH
// ---------------- CUDA path (Kepler sm_30 friendly) ----------------
// The recurrence runs as ONE kernel per direction (block = sequence, loop
// over t inside, working vectors in shared memory). Everything that does not
// feed the recurrence (output head, all weight gradients) is hoisted out of
// the time loop and done with batched GEMMs / per-parameter reductions, so
// there are no float atomics on weights at all.
#ifdef __CUDACC__
#define LAUNCH(k,g,b,sh,...) k<<<(g),(b),(sh)>>>(__VA_ARGS__)
#define DYN_SHARED(name) extern __shared__ float name[]
#else
#define LAUNCH(k,g,b,sh,...) cuemu::launch((g),(b),(sh),k,__VA_ARGS__)
#define DYN_SHARED(name) float* name=(float*)cuemu::dynsh.data()
#endif
static const int MAX_GPU_D = 6144;   // 2*D floats of shared memory <= 48 KB

struct GpuOff { int E,W,bo,g,b,gin,sp; };

// Forward recurrence over all T steps. Caches: u,xc [R,S,D]; xf,so,hbuf [R,D]
// where R = B*T rows ordered (seq,t).
__global__ void k_forward(const float* p,GpuOff o,const int* perms,const float* spT,
                          const int* idxT,const unsigned char* xs,float* u,float* xc,
                          float* xf,float* so,float* hbuf,float* hcur,
                          int D,int K,int S,int T){
    DYN_SHARED(sh); float* x=sh; float* y=sh+D;
    int seq=blockIdx.x; float* h=hcur+(size_t)seq*D; float inv=1.0f/sqrtf((float)K);
    for(int i=threadIdx.x;i<D;i+=blockDim.x) h[i]=0;
    for(int t=0;t<T;t++){
        int tok=xs[seq*T+t]; size_t r=(size_t)seq*T+t;
        for(int i=threadIdx.x;i<D;i+=blockDim.x) x[i]=h[i]+p[o.gin+i]*p[o.E+tok*D+i];
        __syncthreads();
        for(int s=0;s<S;s++){
            for(int i=threadIdx.x;i<D;i+=blockDim.x){
                int q=i&~3; y[i]=0.5f*(x[q]+x[q+1]+x[q+2]+x[q+3])-x[i];
            }
            __syncthreads();
            size_t c=(r*S+s)*D;
            for(int i=threadIdx.x;i<D;i+=blockDim.x){
                float uu=y[perms[s*D+i]];
                u[c+i]=uu;
                float vv=tanhf(p[o.g+s*D+i]*uu+p[o.b+s*D+i]);
                xc[c+i]=vv; x[i]=vv;
            }
            __syncthreads();
        }
        for(int i=threadIdx.x;i<D;i+=blockDim.x){
            float acc=0;
            for(int k=0;k<K;k++) acc+=spT[(size_t)k*D+i]*x[idxT[(size_t)k*D+i]];
            float s2=tanhf(acc*inv), xi=x[i], hv=xi+0.5f*s2;
            xf[r*D+i]=xi; so[r*D+i]=s2; h[i]=hv; hbuf[r*D+i]=hv;
        }
        __syncthreads();
    }
}

// C[M,N] (+)= A[M,K] * B[K,N] with arbitrary strides; 64x64 tiles, 4x4 per thread.
__global__ void k_gemm(int M,int N,int Kd,const float* A,int sam,int sak,
                       const float* Bmat,int sbk,int sbn,float* C,int ldc,int acc){
    __shared__ float As[16][65];
    __shared__ float Bs[16][65];
    int tid=threadIdx.x, tx=tid&15, ty=tid>>4;
    int m0=blockIdx.y*64, n0=blockIdx.x*64;
    float c[4][4];
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) c[i][j]=0;
    for(int k0=0;k0<Kd;k0+=16){
        for(int l=0;l<4;l++){
            int idx=tid+256*l, mm, kk, nn;
            if(sak==1){ kk=idx&15; mm=idx>>4; } else { mm=idx&63; kk=idx>>6; }
            int m=m0+mm, k=k0+kk;
            As[kk][mm]=(m<M&&k<Kd)?A[(size_t)m*sam+(size_t)k*sak]:0.0f;
            if(sbn==1){ nn=idx&63; kk=idx>>6; } else { kk=idx&15; nn=idx>>4; }
            int n=n0+nn; k=k0+kk;
            Bs[kk][nn]=(n<N&&k<Kd)?Bmat[(size_t)k*sbk+(size_t)n*sbn]:0.0f;
        }
        __syncthreads();
        for(int kk=0;kk<16;kk++){
            float a[4],b[4];
            for(int i=0;i<4;i++) a[i]=As[kk][ty+16*i];
            for(int j=0;j<4;j++) b[j]=Bs[kk][tx+16*j];
            for(int i=0;i<4;i++) for(int j=0;j<4;j++) c[i][j]+=a[i]*b[j];
        }
        __syncthreads();
    }
    for(int i=0;i<4;i++) for(int j=0;j<4;j++){
        int m=m0+ty+16*i, n=n0+tx+16*j;
        if(m<M&&n<N){ float* cp=C+(size_t)m*ldc+n; *cp=acc?*cp+c[i][j]:c[i][j]; }
    }
}

// Row softmax over V=256 logits (+bias); writes dL = p - onehot in place.
__global__ void k_softmax_rows(const float* p,GpuOff o,const unsigned char* ys,
                               float* pr,float* loss){
    __shared__ float red[256];
    int row=blockIdx.x, r=threadIdx.x;
    float lv=pr[(size_t)row*256+r]+p[o.bo+r];
    red[r]=lv; __syncthreads();
    for(int w=128;w>0;w>>=1){ if(r<w) red[r]=fmaxf(red[r],red[r+w]); __syncthreads(); }
    float mx=red[0]; __syncthreads();
    float e=expf(lv-mx);
    red[r]=e; __syncthreads();
    for(int w=128;w>0;w>>=1){ if(r<w) red[r]+=red[r+w]; __syncthreads(); }
    float pv=e/red[0];
    int yt=ys[row];
    if(r==yt) atomicAdd(loss,-logf(pv+1e-12f));
    pr[(size_t)row*256+r]=pv-(r==yt?1.0f:0.0f);
}

__global__ void k_bias_grad(float* gr,GpuOff o,const float* dl,int R){
    int r=threadIdx.x; float acc=0;
    for(int i=0;i<R;i++) acc+=dl[(size_t)i*256+r];
    gr[o.bo+r]+=acc;
}

// Backward recurrence over all T steps (reverse). dhh = head gradient into h.
// Outputs: pre [R,D] (sparse pre-activation grads), xc overwritten with the
// scatter pre-activation grads, dxin [R,D] (grad wrt layer input x).
__global__ void k_backward(const float* p,GpuOff o,const int* perms,const int* deg,
                           const int* ell_i,const float* ell_sp,float* xc,const float* so,
                           float* pre,const float* dhh,float* dxin,float* dhg,
                           int D,int K,int S,int T){
    DYN_SHARED(sh); float* dx=sh; float* dy=sh+D;
    int seq=blockIdx.x; float* dh=dhg+(size_t)seq*D; float inv=1.0f/sqrtf((float)K);
    for(int i=threadIdx.x;i<D;i+=blockDim.x) dh[i]=0;
    for(int t=T-1;t>=0;t--){
        size_t r=(size_t)seq*T+t;
        for(int i=threadIdx.x;i<D;i+=blockDim.x){
            float d=dh[i]+dhh[r*D+i]; dh[i]=d;
            float s2=so[r*D+i], pv=0.5f*d*(1-s2*s2)*inv;
            dy[i]=pv; pre[r*D+i]=pv;
        }
        __syncthreads();
        for(int j=threadIdx.x;j<D;j+=blockDim.x){
            float acc=dh[j]; int dg=deg[j];
            for(int sl=0;sl<dg;sl++){ size_t e=(size_t)sl*D+j; acc+=dy[ell_i[e]]*ell_sp[e]; }
            dx[j]=acc;
        }
        __syncthreads();
        for(int s=S-1;s>=0;s--){
            size_t c=(r*S+s)*D;
            for(int i=threadIdx.x;i<D;i+=blockDim.x){
                float xo=xc[c+i], dp=dx[i]*(1-xo*xo);
                xc[c+i]=dp;
                dy[perms[s*D+i]]=dp*p[o.g+s*D+i];
            }
            __syncthreads();
            for(int i=threadIdx.x;i<D;i+=blockDim.x){
                int q=i&~3; dx[i]=0.5f*(dy[q]+dy[q+1]+dy[q+2]+dy[q+3])-dy[i];
            }
            __syncthreads();
        }
        for(int i=threadIdx.x;i<D;i+=blockDim.x){ dxin[r*D+i]=dx[i]; dh[i]=dx[i]; }
        __syncthreads();
    }
}

// thread w owns sp[i, 8*kg .. 8*kg+7]; xf rows are staged in shared memory
// RC rows at a time so the random j lookups hit shared, not global, memory.
__global__ void k_grad_sp(float* gr,GpuOff o,const float* pre,const float* xf,
                          const int* idxT,int D,int K,int R,int RC){
    DYN_SHARED(sh);
    int w=blockIdx.x*blockDim.x+threadIdx.x, KG=(K+7)/8;
    bool act=w<D*KG; int i=w%D, kg=w/D;
    int j[8]; float acc[8];
    for(int q=0;q<8;q++){ int k=kg*8+q; j[q]=(act&&k<K)?idxT[(size_t)k*D+i]:0; acc[q]=0; }
    for(int r0=0;r0<R;r0+=RC){
        int nr=R-r0<RC?R-r0:RC;
        __syncthreads();
        for(int x=threadIdx.x;x<nr*D;x+=blockDim.x) sh[x]=xf[(size_t)r0*D+x];
        __syncthreads();
        if(act) for(int rr=0;rr<nr;rr++){
            float pv=pre[(size_t)(r0+rr)*D+i]; const float* row=sh+(size_t)rr*D;
            for(int q=0;q<8;q++) acc[q]+=pv*row[j[q]];
        }
    }
    if(act) for(int q=0;q<8;q++){ int k=kg*8+q; if(k<K) gr[o.sp+(size_t)i*K+k]+=acc[q]; }
}
__global__ void k_grad_gb(float* gr,GpuOff o,const float* u,const float* dpre,int D,int S,int R){
    int e=blockIdx.x*blockDim.x+threadIdx.x; if(e>=S*D) return;
    int s=e/D, i=e%D; float ag=0, ab=0;
    for(int r=0;r<R;r++){ size_t c=((size_t)r*S+s)*D+i; float d=dpre[c]; ag+=d*u[c]; ab+=d; }
    gr[o.g+e]+=ag; gr[o.b+e]+=ab;
}
// thread i owns column i of E and gin[i]: no two threads touch the same address
__global__ void k_grad_embed(const float* p,float* gr,GpuOff o,const unsigned char* xs,
                             const float* dxin,int D,int R){
    int i=blockIdx.x*blockDim.x+threadIdx.x; if(i>=D) return;
    float gin=p[o.gin+i], ag=0;
    for(int r=0;r<R;r++){
        float d=dxin[(size_t)r*D+i]; int tok=xs[r];
        ag+=d*p[o.E+tok*D+i];
        gr[o.E+tok*D+i]+=d*gin;
    }
    gr[o.gin+i]+=ag;
}
__global__ void k_check_finite(const float* a,long n,int* flag){
    long i=(long)blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n && !(fabsf(a[i])<=FLT_MAX)) *flag=1;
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
// Coalesced working copies of sp: spT[k*D+i], and the ELL (slot-major)
// reverse table ell_sp[slot*D+j] = sp[ell_src[slot*D+j]] (0 for padding).
__global__ void k_refresh_sp(const float* p,GpuOff o,float* spT,int D,int K){
    int e=blockIdx.x*blockDim.x+threadIdx.x; if(e>=D*K) return;
    int k=e/D, i=e%D;
    spT[e]=p[o.sp+(size_t)i*K+k];
}
__global__ void k_refresh_ell(const float* p,GpuOff o,const int* ell_src,float* ell_sp,int n){
    int e=blockIdx.x*blockDim.x+threadIdx.x; if(e>=n) return;
    int src=ell_src[e];
    ell_sp[e]=src>=0?p[o.sp+src]:0.0f;
}

static void gemm(int M,int N,int Kd,const float* A,int sam,int sak,
                 const float* B,int sbk,int sbn,float* C,int ldc,int acc){
    dim3 g((N+63)/64,(M+63)/64);
    LAUNCH(k_gemm,g,dim3(256),0,M,N,Kd,A,sam,sak,B,sbk,sbn,C,ldc,acc);
}

struct GpuTrainer {
    Model& mo; GpuOff o; int Bm;
    float *p,*gr,*m,*v,*u,*xc,*xf,*so,*hbuf,*dhh,*dxin,*probs,*hcur,*dhg,*dloss,*spT,*ell_sp;
    int *perms,*idxT,*deg,*ell_i,*ell_src,*dflag; int maxdeg; unsigned char *xs,*ys;
    long skipped=0;
    explicit GpuTrainer(Model& model, size_t cache_cap=384u*1024*1024): mo(model) {
        const Config& c=mo.c; int D=c.D,K=c.K,S=c.S,T=c.T;
        o={(int)mo.L.E,(int)mo.L.W,(int)mo.L.bo,(int)mo.L.g,(int)mo.L.b,
           (int)mo.L.gin,(int)mo.L.sp};
        size_t per_seq=((size_t)2*S+5)*T*D*sizeof(float)+(size_t)T*V*sizeof(float);
        Bm=c.batch;
        while(Bm>1 && per_seq*(size_t)Bm>cache_cap) Bm=(Bm+1)/2;
        printf("CUDA micro-batch %d (effective batch %d)\n",Bm,c.batch);
        size_t P=mo.L.total;
        CUDA_CHECK(cudaMalloc((void**)&p,P*4)); CUDA_CHECK(cudaMalloc((void**)&gr,P*4));
        CUDA_CHECK(cudaMalloc((void**)&m,P*4)); CUDA_CHECK(cudaMalloc((void**)&v,P*4));
        CUDA_CHECK(cudaMemcpy(p,mo.p.data(),P*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(m,mo.m.data(),P*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(v,mo.v.data(),P*4,cudaMemcpyHostToDevice));

        // index tables: transposed sp_idx, and an ELL (slot-major) reverse
        // index of sp_idx by target neuron so the backward gather is coalesced
        size_t DK=(size_t)D*K;
        std::vector<int> hidxT(DK), hdeg(D,0);
        for(int i=0;i<D;i++) for(int k=0;k<K;k++){
            int j=mo.sp_idx[(size_t)i*K+k];
            hidxT[(size_t)k*D+i]=j; hdeg[j]++;
        }
        maxdeg=1;
        for(int j=0;j<D;j++) maxdeg=std::max(maxdeg,hdeg[j]);
        size_t EL=(size_t)maxdeg*D;
        std::vector<int> hell_i(EL,0), hell_src(EL,-1), fill(D,0);
        for(int i=0;i<D;i++) for(int k=0;k<K;k++){
            int j=mo.sp_idx[(size_t)i*K+k]; size_t e=(size_t)(fill[j]++)*D+j;
            hell_i[e]=i; hell_src[e]=i*K+k;
        }
        CUDA_CHECK(cudaMalloc((void**)&perms,mo.perms.size()*4));
        CUDA_CHECK(cudaMemcpy(perms,mo.perms.data(),mo.perms.size()*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMalloc((void**)&idxT,DK*4));
        CUDA_CHECK(cudaMemcpy(idxT,hidxT.data(),DK*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMalloc((void**)&deg,D*4));
        CUDA_CHECK(cudaMemcpy(deg,hdeg.data(),D*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMalloc((void**)&ell_i,EL*4));
        CUDA_CHECK(cudaMemcpy(ell_i,hell_i.data(),EL*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMalloc((void**)&ell_src,EL*4));
        CUDA_CHECK(cudaMemcpy(ell_src,hell_src.data(),EL*4,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMalloc((void**)&spT,DK*4));
        CUDA_CHECK(cudaMalloc((void**)&ell_sp,EL*4));

        size_t R=(size_t)Bm*T, cache=R*S*D;
        CUDA_CHECK(cudaMalloc((void**)&u,cache*4)); CUDA_CHECK(cudaMalloc((void**)&xc,cache*4));
        CUDA_CHECK(cudaMalloc((void**)&xf,R*D*4)); CUDA_CHECK(cudaMalloc((void**)&so,R*D*4));
        CUDA_CHECK(cudaMalloc((void**)&hbuf,R*D*4)); CUDA_CHECK(cudaMalloc((void**)&dhh,R*D*4));
        CUDA_CHECK(cudaMalloc((void**)&dxin,R*D*4));
        CUDA_CHECK(cudaMalloc((void**)&probs,R*V*4));
        CUDA_CHECK(cudaMalloc((void**)&hcur,(size_t)Bm*D*4));
        CUDA_CHECK(cudaMalloc((void**)&dhg,(size_t)Bm*D*4));
        CUDA_CHECK(cudaMalloc((void**)&dloss,4));
        CUDA_CHECK(cudaMalloc((void**)&dflag,4));
        CUDA_CHECK(cudaMalloc((void**)&xs,R)); CUDA_CHECK(cudaMalloc((void**)&ys,R));
        refresh();
    }
    void refresh(){
        int DK=mo.c.D*mo.c.K, EL=maxdeg*mo.c.D;
        LAUNCH(k_refresh_sp,(DK+255)/256,256,0,p,o,spT,mo.c.D,mo.c.K);
        LAUNCH(k_refresh_ell,(EL+255)/256,256,0,p,o,ell_src,ell_sp,EL);
    }
    void sync_to_host(){
        size_t P=mo.L.total;
        CUDA_CHECK(cudaMemcpy(mo.p.data(),p,P*4,cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(mo.m.data(),m,P*4,cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(mo.v.data(),v,P*4,cudaMemcpyDeviceToHost));
    }
    double step(const unsigned char* data,long n,long gstep,float lr){
        const Config& c=mo.c; int D=c.D,K=c.K,S=c.S,T=c.T;
        size_t shb=(size_t)2*D*sizeof(float);
        int rc=std::max(1,8192/D);             // xf rows per shared tile (<=32 KB)
        CUDA_CHECK(cudaMemset(gr,0,mo.L.total*4));
        double total_loss=0; int seq_done=0;
        std::vector<unsigned char> hxs((size_t)Bm*T),hys((size_t)Bm*T);
        while(seq_done<c.batch){
            int B=std::min(Bm,c.batch-seq_done), R=B*T;
            for(int seq=0;seq<B;seq++){
                long st=sample_start(c.seed,gstep,seq_done+seq,n,T);
                memcpy(&hxs[(size_t)seq*T],data+st,T);
                memcpy(&hys[(size_t)seq*T],data+st+1,T);
            }
            CUDA_CHECK(cudaMemcpy(xs,hxs.data(),(size_t)R,cudaMemcpyHostToDevice));
            CUDA_CHECK(cudaMemcpy(ys,hys.data(),(size_t)R,cudaMemcpyHostToDevice));
            CUDA_CHECK(cudaMemset(dloss,0,4));
            LAUNCH(k_forward,B,256,shb,p,o,perms,spT,idxT,xs,u,xc,xf,so,hbuf,hcur,D,K,S,T);
            gemm(R,V,D, hbuf,D,1, p+o.W,1,D, probs,V,0);          // logits = H W^T
            LAUNCH(k_softmax_rows,R,256,0,p,o,ys,probs,dloss);    // probs -> dL
            LAUNCH(k_bias_grad,1,256,0,gr,o,probs,R);
            gemm(R,D,V, probs,V,1, p+o.W,D,1, dhh,D,0);           // dH = dL W
            gemm(V,D,R, probs,1,V, hbuf,D,1, gr+o.W,D,1);         // gW += dL^T H
            LAUNCH(k_backward,B,256,shb,p,o,perms,deg,ell_i,ell_sp,xc,so,
                   hbuf,dhh,dxin,dhg,D,K,S,T);                     // hbuf reused as pre
            LAUNCH(k_grad_sp,(D*((K+7)/8)+255)/256,256,(size_t)rc*D*sizeof(float),
                   gr,o,hbuf,xf,idxT,D,K,R,rc);
            LAUNCH(k_grad_gb,(S*D+255)/256,256,0,gr,o,u,xc,D,S,R);
            LAUNCH(k_grad_embed,(D+255)/256,256,0,p,gr,o,xs,dxin,D,R);
            float hloss=0;
            CUDA_CHECK(cudaMemcpy(&hloss,dloss,4,cudaMemcpyDeviceToHost));
            total_loss+=hloss/T;
            seq_done+=B;
        }
        long total=(long)mo.L.total;
        unsigned nb=(unsigned)((total+255)/256);
        int hflag=0;
        CUDA_CHECK(cudaMemset(dflag,0,4));
        LAUNCH(k_check_finite,nb,256,0,gr,total,dflag);
        CUDA_CHECK(cudaMemcpy(&hflag,dflag,4,cudaMemcpyDeviceToHost));
        if(hflag || !finite_f((float)total_loss)){
            warn_skip(gstep,++skipped);
        } else {
            float bc1=1-powf(0.9f,(float)gstep), bc2=1-powf(0.999f,(float)gstep);
            LAUNCH(k_adam,nb,256,0,p,m,v,gr,total,lr,bc1,bc2,c.batch);
            refresh();
        }
        CUDA_CHECK(cudaGetLastError());
        return total_loss/c.batch;
    }
};
#endif // HAVE_GPU_PATH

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
    if(use_cuda && c.D>MAX_GPU_D){
        fprintf(stderr,"CUDA path supports D<=%d (shared memory); use --device cpu\n",MAX_GPU_D);
        return 1;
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
    if(!mo.save(c.out,final_step))
        fprintf(stderr,"final save failed; %s keeps the last good checkpoint\n",c.out.c_str());
    double sec=now_sec()-t0;
    printf("DONE steps %ld elapsed %.1fs rate %.2f steps/s saved %s\n",
           done,sec,done/sec,c.out.c_str());
    return 0;
}
