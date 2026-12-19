// Scatter-connect byte LM inference for Raspberry Pi Zero 2.
// Weights: flat float32 binary exported by export.py
// Layout: E[V*D], W[V*D], bo[V], g[S*D], b[S*D], gin[D], perms[S*D] (int32)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define D 192
#define S 6
#define V 256
static float E[V*D], W[V*D], bo[V], g[S*D], b[S*D], gin_[D];
static int perms[S*D];
static float h[D], u[D], v[D];
static unsigned rng_state = 12345;
static float frand() { rng_state = rng_state*1664525u + 1013904223u; return (rng_state>>8) / 16777216.0f; }
static void step_byte(int byte) {
    for (int i=0;i<D;i++) u[i] = h[i] + E[byte*D+i]*gin_[i];
    for (int s=0;s<S;s++) {
        // scatter: per 4-port cell y_i = 0.5*sum - x_i, then connect permute
        for (int c=0;c<D;c+=4) {
            float m = 0.5f*(u[c]+u[c+1]+u[c+2]+u[c+3]);
            v[c]=m-u[c]; v[c+1]=m-u[c+1]; v[c+2]=m-u[c+2]; v[c+3]=m-u[c+3];
        }
        for (int i=0;i<D;i++) u[i] = tanhf(v[perms[s*D+i]]*g[s*D+i] + b[s*D+i]);
    }
    memcpy(h, u, sizeof h);
}
int main(int argc, char**argv) {
    const char* path = argc>1?argv[1]:"model.bin";
    const char* prompt = argc>2?argv[2]:"";
    int n = argc>3?atoi(argv[3]):200;
    float temp = argc>4?atof(argv[4]):0.8f;
    FILE* f = fopen(path,"rb");
    if (!f) { perror("model"); return 1; }
    fread(E,4,V*D,f); fread(W,4,V*D,f); fread(bo,4,V,f);
    fread(g,4,S*D,f); fread(b,4,S*D,f); fread(gin_,4,D,f);
    fread(perms,4,S*D,f); fclose(f);
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for (const unsigned char*p=(const unsigned char*)prompt; *p; p++) { putchar(*p); step_byte(*p); }
    int gen=0;
    for (int i=0;i<n;i++) {
        float logits[V], mx=-1e30f;
        for (int r=0;r<V;r++) { float s=bo[r]; const float*row=&W[r*D]; for(int j=0;j<D;j++) s+=row[j]*h[j]; logits[r]=s; if(s>mx)mx=s; }
        float sum=0; for(int r=0;r<V;r++){ logits[r]=expf((logits[r]-mx)/temp); sum+=logits[r]; }
        float x=frand()*sum; int byte=0;
        for(int r=0;r<V;r++){ x-=logits[r]; if(x<=0){byte=r;break;} }
        putchar(byte); gen++;
        step_byte(byte);
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double sec=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)*1e-9;
    fprintf(stderr,"\n[scatter-lm] %d bytes in %.3fs = %.0f bytes/s (%.0f chars/s JP)\n",gen,sec,gen/sec,gen/sec/3);
    return 0;
}
