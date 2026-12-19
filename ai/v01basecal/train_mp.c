// On-device training for the scatter-connect byte LM (Pi Zero 2).
// Manual BPTT + Adam, same architecture as infer.c.
// Usage: train model.bin corpus.txt steps [lr] [out.bin]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#define D 192
#define S 6
#define V 256
#define T 48
static float E[V*D], W[V*D], bo[V], g[S*D], b[S*D], gin_[D];
static int perms[S*D], inv_perms[S*D];
#define NT 4
static float gE[NT][V*D], gW[NT][V*D], gbo[NT][V], gg[NT][S*D], gb[NT][S*D], ggin[NT][D];
static float mE[V*D], mW[V*D], mbo[V], mg[S*D], mb[S*D], mgin[D];
static float vE[V*D], vW[V*D], vbo[V], vg[S*D], vb[S*D], vgin[D];
static unsigned rng_state = 999;
static unsigned rnd() { rng_state = rng_state*1664525u + 1013904223u; return rng_state >> 8; }
static void scatter(const float* x, float* y) {
    for (int c=0;c<D;c+=4) {
        float m = 0.5f*(x[c]+x[c+1]+x[c+2]+x[c+3]);
        y[c]=m-x[c]; y[c+1]=m-x[c+1]; y[c+2]=m-x[c+2]; y[c+3]=m-x[c+3];
    }
}
// caches: u_in[T][S][D], u_out[T][S][D], h[T][D]
static float u_in[NT][T][S][D], u_out[NT][T][S][D], hs[NT][T][D], probs[NT][T][V];
static float seq_grad(int tid, const unsigned char* xs, const unsigned char* ys) {
    float h[D] = {0};
    double loss = 0;
    for (int t=0;t<T;t++) {
        float u[D];
        for (int i=0;i<D;i++) u[i] = h[i] + E[xs[t]*D+i]*gin_[i];
        for (int s=0;s<S;s++) {
            memcpy(u_in[tid][t][s], u, sizeof u);
            float sc[D]; scatter(u, sc);
            for (int i=0;i<D;i++) u[i] = tanhf(sc[perms[s*D+i]]*g[s*D+i] + b[s*D+i]);
            memcpy(u_out[tid][t][s], u, sizeof u);
        }
        memcpy(h, u, sizeof h);
        memcpy(hs[tid][t], h, sizeof h);
        float mx=-1e30f, logits[V];
        for (int r=0;r<V;r++){ float sm=bo[r]; const float*row=&W[r*D]; for(int j=0;j<D;j++) sm+=row[j]*h[j]; logits[r]=sm; if(sm>mx)mx=sm; }
        float sum=0; for(int r=0;r<V;r++){ probs[tid][t][r]=expf(logits[r]-mx); sum+=probs[tid][t][r]; }
        for(int r=0;r<V;r++) probs[tid][t][r]/=sum;
        loss += -logf(probs[tid][t][ys[t]] + 1e-9f);
    }
    loss /= T;
    memset(gE[tid],0,sizeof gE[tid]); memset(gW[tid],0,sizeof gW[tid]); memset(gbo[tid],0,sizeof gbo[tid]);
    memset(gg[tid],0,sizeof gg[tid]); memset(gb[tid],0,sizeof gb[tid]); memset(ggin[tid],0,sizeof ggin[tid]);
    float dh_next[D] = {0};
    for (int t=T-1;t>=0;t--) {
        float dlogits[V];
        for(int r=0;r<V;r++) dlogits[r]=probs[tid][t][r]/T;
        dlogits[ys[t]] -= 1.0f/T;
        float du[D];
        for(int i=0;i<D;i++) du[i]=dh_next[i];
        for(int r=0;r<V;r++){
            gbo[tid][r]+=dlogits[r];
            for(int j=0;j<D;j++){ gW[tid][r*D+j]+=dlogits[r]*hs[tid][t][j]; du[j]+=dlogits[r]*W[r*D+j]; }
        }
        for (int s=S-1;s>=0;s--) {
            float sc[D]; scatter(u_in[tid][t][s], sc);
            float dv[D];
            for(int i=0;i<D;i++){
                dv[i]=du[i]*(1-u_out[tid][t][s][i]*u_out[tid][t][s][i]);
                gg[tid][s*D+i]+=dv[i]*sc[perms[s*D+i]];
                gb[tid][s*D+i]+=dv[i];
            }
            float dsc[D], unperm[D];
            for(int i=0;i<D;i++) dsc[i]=dv[i]*g[s*D+i];
            for(int i=0;i<D;i++) unperm[i]=dsc[inv_perms[s*D+i]];
            scatter(unperm, du); // scatter is symmetric (own transpose)
        }
        for(int i=0;i<D;i++){
            gE[tid][xs[t]*D+i]+=du[i]*gin_[i];
            ggin[tid][i]+=du[i]*E[xs[t]*D+i];
        }
        memcpy(dh_next, du, sizeof du);
    }
    return (float)loss;
}
static float train_step(const unsigned char* data, long n, float lr, int step) {
    double loss = 0;
    #pragma omp parallel num_threads(NT) reduction(+:loss)
    {
        #ifdef _OPENMP
        int tid = omp_get_thread_num();
        #else
        int tid = 0;
        #endif
        unsigned st = 999 + step*7919 + tid*104729;
        st = st*1664525u + 1013904223u;
        long start = (st>>8) % (n-T-1);
        loss += seq_grad(tid, data+start, data+start+1) / NT;
    }
    // sum grads into thread 0, scale 1/NT
    for (int t=1;t<NT;t++){
        for(int i=0;i<V*D;i++){ gE[0][i]+=gE[t][i]; gW[0][i]+=gW[t][i]; }
        for(int i=0;i<V;i++) gbo[0][i]+=gbo[t][i];
        for(int i=0;i<S*D;i++){ gg[0][i]+=gg[t][i]; gb[0][i]+=gb[t][i]; }
        for(int i=0;i<D;i++) ggin[0][i]+=ggin[t][i];
    }
    struct { float *p,*gr,*m,*v; int n; } sets[] = {
        {E,gE[0],mE,vE,V*D},{W,gW[0],mW,vW,V*D},{bo,gbo[0],mbo,vbo,V},
        {g,gg[0],mg,vg,S*D},{b,gb[0],mb,vb,S*D},{gin_,ggin[0],mgin,vgin,D}};
    float bc1 = 1-powf(0.9f,step), bc2 = 1-powf(0.999f,step);
    for (int k=0;k<6;k++) for(int i=0;i<sets[k].n;i++){
        float gr=sets[k].gr[i]/NT;
        if (gr>5) gr=5; if (gr<-5) gr=-5;
        sets[k].m[i]=0.9f*sets[k].m[i]+0.1f*gr;
        sets[k].v[i]=0.999f*sets[k].v[i]+0.001f*gr*gr;
        sets[k].p[i]-=lr*(sets[k].m[i]/bc1)/(sqrtf(sets[k].v[i]/bc2)+1e-8f);
    }
    return (float)loss;
}
int main(int argc, char**argv){
    if (argc<4){ fprintf(stderr,"usage: train model.bin corpus.txt steps [lr] [out.bin]\n"); return 1; }
    const char* model=argv[1]; const char* corpus=argv[2];
    int steps=atoi(argv[3]); float lr=argc>4?atof(argv[4]):0.003f;
    const char* out=argc>5?argv[5]:model;
    FILE*f=fopen(model,"rb"); if(!f){perror("model");return 1;}
    if(fread(E,4,V*D,f)!=V*D||fread(W,4,V*D,f)!=V*D||fread(bo,4,V,f)!=V||
       fread(g,4,S*D,f)!=S*D||fread(b,4,S*D,f)!=S*D||fread(gin_,4,D,f)!=D||
       fread(perms,4,S*D,f)!=S*D){fprintf(stderr,"bad model\n");return 1;}
    fclose(f);
    for(int s=0;s<S;s++) for(int i=0;i<D;i++) inv_perms[s*D+perms[s*D+i]]=i;
    f=fopen(corpus,"rb"); if(!f){perror("corpus");return 1;}
    fseek(f,0,SEEK_END); long n=ftell(f); fseek(f,0,SEEK_SET);
    unsigned char* data=malloc(n); if(fread(data,1,n,f)!=(size_t)n) return 1; fclose(f);
    if (n<T+2){fprintf(stderr,"corpus too small\n");return 1;}
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    double ema=0;
    for(int step=1;step<=steps;step++){
        float loss=train_step(data,n,lr,step);
        ema=step==1?loss:0.95*ema+0.05*loss;
        if(step%200==0||step==1) printf("step %d loss %.3f\n",step,ema),fflush(stdout);
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double sec=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)*1e-9;
    printf("trained %d steps x%d threads in %.1fs (%.0f steps/s, %.0f bytes/s)\n",steps,NT,sec,steps/sec,steps*T*NT/sec);
    f=fopen(out,"wb");
    fwrite(E,4,V*D,f);fwrite(W,4,V*D,f);fwrite(bo,4,V,f);
    fwrite(g,4,S*D,f);fwrite(b,4,S*D,f);fwrite(gin_,4,D,f);fwrite(perms,4,S*D,f);
    fclose(f);
    printf("saved %s\n",out);
    return 0;
}
