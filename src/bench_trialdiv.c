#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <sched.h>
#include <gmp.h>
static volatile long SINK=0;
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static int cmpd(const void*a,const void*b){ double x=*(double*)a,y=*(double*)b; return x<y?-1:x>y; }
static unsigned long*SP; static int NSP;
static void sieve_small(void){ const int L=200000; char*c=calloc(L+1,1); NSP=0;
    for(int i=2;i<=L;i++) if(!c[i]){ for(long j=(long)i*i;j<=L;j+=i) c[j]=1; NSP++; }
    SP=malloc(sizeof(unsigned long)*NSP); int k=0; for(int i=2;i<=L;i++) if(!c[i]) SP[k++]=i; free(c); }
static int td(const mpz_t n, unsigned long lim){
    for(int i=0;i<NSP && SP[i]<=lim;i++){ if(mpz_cmp_ui(n,SP[i])==0) return 1;
        if(mpz_divisible_ui_p(n,SP[i])) return 0; } return -1; }
static gmp_randstate_t RS;
static void rand_odd(mpz_t n,int b){ mpz_urandomb(n,RS,b); mpz_setbit(n,b-1); mpz_setbit(n,0); }
int main(void){
    cpu_set_t s; CPU_ZERO(&s); CPU_SET(0,&s); sched_setaffinity(0,sizeof(s),&s);
    sieve_small(); gmp_randinit_mt(RS); gmp_randseed_ui(RS,31337);
    unsigned long lims[]={100,300,1000,3000,10000,30000,100000,200000}; int NL=8;
    int sizes[]={512,1024,1536,2048};
    printf("bits,limit,mean_td_ms_per_candidate,survival_fraction\n");
    mpz_t n; mpz_init(n);
    double buf[40];
    for(int si=0;si<4;si++) for(int li=0;li<NL;li++){
        unsigned long L=lims[li]; int NB=25, INNER=400;
        long surv=0, tot=0;
        for(int k=0;k<NB;k++){
            double t0=now();
            for(int j=0;j<INNER;j++){ rand_odd(n,sizes[si]); int r=td(n,L); SINK+=r; if(r==-1) surv++; tot++; }
            buf[k]=(now()-t0)*1e3/INNER;
        }
        qsort(buf,NB,sizeof(double),cmpd);
        printf("%d,%lu,%.6f,%.5f\n",sizes[si],L,buf[NB/2],(double)surv/tot);
        fflush(stdout);
    }
    fprintf(stderr,"sink=%ld\n",SINK); return 0;
}
