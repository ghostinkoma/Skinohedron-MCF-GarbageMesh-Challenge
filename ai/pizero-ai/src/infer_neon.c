// v02 inference NEON: D=2048 K=256 S=8
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef __ARM_NEON
#include <arm_neon.h>
#endif
#define D 2048
#define K 256
#define S 8
#define V 256
static float E[V*D], W[V*D], bo[V], g[S*D], b[S*D], gin_[D], sp[D*K];
static int perms[S*D], sp_idx[D*K];
static float h[D];
static unsigned rng_state = 12345;
static float frand(){ rng_state=rng_state*1664525u+1013904223u; return (rng_state>>8)/16777216.0f; }
static inline float fast_tanh(float x){
    if(x>3.0f) return 1.0f; if(x<-3.0f) return -1.0f;
    float x2=x*x;
    return x*(27.0f+x2)/(27.0f+9.0f*x2);
}
static void step_byte(int byte){
    float x[D];
    for(int i=0;i<D;i++) x[i]=h[i]+gin_[i]*E[byte*D+i];
    for(int s=0;s<S;s++){
        float y[D];
        for(int c=0;c<D;c+=4){ float m=0.5f*(x[c]+x[c+1]+x[c+2]+x[c+3]);
            y[c]=m-x[c]; y[c+1]=m-x[c+1]; y[c+2]=m-x[c+2]; y[c+3]=m-x[c+3]; }
        for(int i=0;i<D;i++) x[i]=fast_tanh(g[s*D+i]*y[perms[s*D+i]]+b[s*D+i]);
    }
    #pragma omp parallel for schedule(static)
    for(int i=0;i<D;i++){
        float acc=0;
#ifdef __ARM_NEON
        float32x4_t vacc=vdupq_n_f32(0);
        for(int k=0;k<K;k+=4){
            float gathered[4]={x[sp_idx[i*K+k]],x[sp_idx[i*K+k+1]],
                               x[sp_idx[i*K+k+2]],x[sp_idx[i*K+k+3]]};
            vacc=vmlaq_f32(vacc, vld1q_f32(&sp[i*K+k]), vld1q_f32(gathered));
        }
        acc=vaddvq_f32(vacc);
#else
        for(int k=0;k<K;k++) acc+=sp[i*K+k]*x[sp_idx[i*K+k]];
#endif
        h[i]=x[i]+0.5f*fast_tanh(acc/16.0f);
    }
}
static float dot_neon(const float* a, const float* b, int n){
#ifdef __ARM_NEON
    float32x4_t acc0=vdupq_n_f32(0),acc1=vdupq_n_f32(0);
    for(int j=0;j<n;j+=8){
        acc0=vmlaq_f32(acc0,vld1q_f32(a+j),vld1q_f32(b+j));
        acc1=vmlaq_f32(acc1,vld1q_f32(a+j+4),vld1q_f32(b+j+4));
    }
    return vaddvq_f32(vaddq_f32(acc0,acc1));
#else
    float acc=0; for(int j=0;j<n;j++)acc+=a[j]*b[j]; return acc;
#endif
}
int main(int argc,char**argv){
    const char* path=argc>1?argv[1]:"model-v02.bin";
    const char* prompt=argc>2?argv[2]:"";
    int n=argc>3?atoi(argv[3]):240;
    float temp=argc>4?atof(argv[4]):0.7f;
    FILE* f=fopen(path,"rb"); if(!f){perror("model");return 1;}
    if(!fread(E,4,V*D,f)){} if(!fread(W,4,V*D,f)){} if(!fread(bo,4,V,f)){}
    if(!fread(g,4,S*D,f)){} if(!fread(b,4,S*D,f)){} if(!fread(gin_,4,D,f)){}
    if(!fread(sp,4,D*K,f)){} if(!fread(perms,4,S*D,f)){} if(!fread(sp_idx,4,D*K,f)){}
    fclose(f);
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    for(const unsigned char*p=(const unsigned char*)prompt;*p;p++){putchar(*p);step_byte(*p);}
    for(int i=0;i<n;i++){
        float logits[V],mx=-1e30f;
        #pragma omp parallel for schedule(static)
        for(int r=0;r<V;r++) logits[r]=bo[r]+dot_neon(&W[r*D],h,D);
        for(int r=0;r<V;r++) if(logits[r]>mx)mx=logits[r];
        float sum=0; for(int r=0;r<V;r++){logits[r]=expf((logits[r]-mx)/temp);sum+=logits[r];}
        float x=frand()*sum; int byte=0;
        for(int r=0;r<V;r++){x-=logits[r]; if(x<=0){byte=r;break;}}
        putchar(byte); step_byte(byte);
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double sec=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)*1e-9;
    fprintf(stderr,"\n[v02-neon] %d bytes in %.3fs = %.0f bytes/s\n",n,sec,n/sec);
    return 0;
}
