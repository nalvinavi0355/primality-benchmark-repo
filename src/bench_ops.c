/* Interleaved benchmark: every operation is measured once per batch in rotating
   order, so frequency/steal drift hits all operations equally. A fixed reference
   operation in each batch tracks the drift itself. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sched.h>
#include "ptests.h"
static volatile long SINK=0;
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static int cmpd(const void*a,const void*b){ double x=*(double*)a,y=*(double*)b; return x<y?-1:x>y; }
static double quant(double*v,int n,double q){ double i=q*(n-1); int lo=(int)i; double f=i-lo;
    return lo+1<n? v[lo]*(1-f)+v[lo+1]*f : v[lo]; }
static unsigned long*SP; static int NSP;
static void sieve_small(void){ const int L=100000; char*c=calloc(L+1,1); NSP=0;
    for(int i=2;i<=L;i++) if(!c[i]){ for(long j=(long)i*i;j<=L;j+=i) c[j]=1; NSP++; }
    SP=malloc(sizeof(unsigned long)*NSP); int k=0; for(int i=2;i<=L;i++) if(!c[i]) SP[k++]=i; free(c); }
static int td_limit(const mpz_t n, unsigned long lim){
    for(int i=0;i<NSP && SP[i]<=lim;i++){ if(mpz_cmp_ui(n,SP[i])==0) return 1;
        if(mpz_divisible_ui_p(n,SP[i])) return 0; } return -1; }
static gmp_randstate_t RS;
static void rand_odd(mpz_t n,int b){ mpz_urandomb(n,RS,b); mpz_setbit(n,b-1); mpz_setbit(n,0); }
static void rand_prime(mpz_t n,int b){ do{ rand_odd(n,b); mpz_nextprime(n,n);}while(mpz_sizeinbase(n,2)!=(size_t)b); }

enum { T_FERMAT, T_MR, T_SS, T_LUCAS, T_BPSW, T_MRC, T_NTEST };
static const char*TNAME[]={"fermat","miller_rabin","solovay_strassen","strong_lucas","bpsw","miller_rabin"};
static const char*TCLASS[]={"prime","prime","prime","prime","prime","composite"};

int main(int argc,char**argv){
    cpu_set_t s; CPU_ZERO(&s); CPU_SET(0,&s);
    if(sched_setaffinity(0,sizeof(s),&s)) fprintf(stderr,"warn: affinity not set\n");
    sieve_small(); gmp_randinit_mt(RS); gmp_randseed_ui(RS,20261221);
    int sizes[]={512,1024,1536,2048}, NS=4;
    int BATCH=(argc>1)?atoi(argv[1]):400;      /* interleaved batches */
    int NP=24;                                  /* distinct primes per size */

    mpz_t a,d,x,nm1,e,ref_b,ref_e,ref_m; mpz_inits(a,d,x,nm1,e,ref_b,ref_e,ref_m,NULL);
    /* drift reference: a fixed 1024-bit modexp, identical every batch */
    mpz_urandomb(ref_m,RS,1024); mpz_setbit(ref_m,1023); mpz_setbit(ref_m,0);
    mpz_urandomb(ref_b,RS,256); mpz_sub_ui(ref_e,ref_m,1);

    mpz_t *P[4], *C[4]; unsigned long *SS_[4];
    for(int si=0;si<NS;si++){
        P[si]=malloc(sizeof(mpz_t)*NP); SS_[si]=malloc(sizeof(unsigned long)*NP);
        for(int i=0;i<NP;i++){ mpz_init(P[si][i]); rand_prime(P[si][i],sizes[si]);
            mpz_sub_ui(nm1,P[si][i],1); SS_[si][i]=mpz_scan1(nm1,0); }
        C[si]=malloc(sizeof(mpz_t)*NP);
        for(int i=0;i<NP;i++){ mpz_init(C[si][i]); do{ rand_odd(C[si][i],sizes[si]); }while(td_limit(C[si][i],100000)!=-1); }
    }
    double *samp=malloc(sizeof(double)*NS*T_NTEST*BATCH);
    double *refs=malloc(sizeof(double)*BATCH);
    #define SMP(si,t,k) samp[((si)*T_NTEST+(t))*BATCH+(k)]

    for(int w=0;w<30;w++){ mpz_powm(x,ref_b,ref_e,ref_m); SINK+=mpz_size(x); }

    for(int k=0;k<BATCH;k++){
        double t0=now(); mpz_powm(x,ref_b,ref_e,ref_m); SINK+=mpz_size(x); refs[k]=(now()-t0)*1e3;
        for(int si=0;si<NS;si++){
            int pi=k%NP;
            mpz_t *Pp=&P[si][pi], *Cp=&C[si][pi];
            unsigned long sv=SS_[si][pi];
            mpz_sub_ui(nm1,*Pp,1); mpz_fdiv_q_2exp(d,nm1,sv);
            mpz_urandomm(a,RS,*Pp); if(mpz_cmp_ui(a,2)<0) mpz_set_ui(a,2);
            double t;
            t=now(); SINK+=fermat_round(*Pp,a,x,nm1);        SMP(si,T_FERMAT,k)=(now()-t)*1e3;
            t=now(); SINK+=mr_round(*Pp,a,d,sv,x,nm1);        SMP(si,T_MR,k)    =(now()-t)*1e3;
            t=now(); SINK+=ss_round(*Pp,a,e,x,nm1);           SMP(si,T_SS,k)    =(now()-t)*1e3;
            t=now(); SINK+=strong_lucas(*Pp);                 SMP(si,T_LUCAS,k) =(now()-t)*1e3;
            t=now(); SINK+=bpsw(*Pp);                         SMP(si,T_BPSW,k)  =(now()-t)*1e3;
            mpz_sub_ui(nm1,*Cp,1); unsigned long s2=mpz_scan1(nm1,0); mpz_fdiv_q_2exp(d,nm1,s2);
            mpz_urandomm(a,RS,*Cp); if(mpz_cmp_ui(a,2)<0) mpz_set_ui(a,2);
            t=now(); SINK+=mr_round(*Cp,a,d,s2,x,nm1);        SMP(si,T_MRC,k)   =(now()-t)*1e3;
        }
    }
    /* drift report */
    double*rc=malloc(sizeof(double)*BATCH); memcpy(rc,refs,sizeof(double)*BATCH);
    qsort(rc,BATCH,sizeof(double),cmpd);
    fprintf(stderr,"drift reference (fixed 1024-bit modexp): median %.4f ms, p05 %.4f, p95 %.4f, spread %.1f%%\n",
        quant(rc,BATCH,.5),quant(rc,BATCH,.05),quant(rc,BATCH,.95),
        100*(quant(rc,BATCH,.95)-quant(rc,BATCH,.05))/quant(rc,BATCH,.5));

    printf("test,bits,input_class,batches,median_ms,q25_ms,q75_ms,ratio_to_ref_median\n");
    double refmed=quant(rc,BATCH,.5);
    double*buf=malloc(sizeof(double)*BATCH);
    for(int si=0;si<NS;si++) for(int t=0;t<T_NTEST;t++){
        for(int k=0;k<BATCH;k++) buf[k]=SMP(si,t,k);
        qsort(buf,BATCH,sizeof(double),cmpd);
        printf("%s,%d,%s,%d,%.6f,%.6f,%.6f,%.4f\n",TNAME[t],sizes[si],TCLASS[t],BATCH,
               quant(buf,BATCH,.5),quant(buf,BATCH,.25),quant(buf,BATCH,.75),quant(buf,BATCH,.5)/refmed);
    }
    /* trial division, interleaved over limits */
    for(int si=0;si<NS;si++){
        for(unsigned long lim=1000; lim<=100000; lim*=10){
            mpz_t cand; mpz_init(cand); int NB=40, INNER=500;
            for(int k=0;k<NB;k++){ double t0=now();
                for(int j=0;j<INNER;j++){ rand_odd(cand,sizes[si]); SINK+=td_limit(cand,lim); }
                buf[k]=(now()-t0)*1e3/INNER; }
            qsort(buf,NB,sizeof(double),cmpd);
            printf("trial_division_%lu,%d,mean_per_candidate,%d,%.6f,%.6f,%.6f,%.4f\n",lim,sizes[si],NB,
                   quant(buf,NB,.5),quant(buf,NB,.25),quant(buf,NB,.75),quant(buf,NB,.5)/refmed);
            mpz_clear(cand);
        }
    }
    fprintf(stderr,"sink=%ld\n",SINK);
    return 0;
}
