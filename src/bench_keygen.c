#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <sched.h>
#include "ptests.h"
static volatile long SINK=0;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static unsigned long*SP; static int NSP;
static void sieve_small(void){ const int L=100000; char*c=calloc(L+1,1); NSP=0;
    for(int i=2;i<=L;i++) if(!c[i]){ for(long j=(long)i*i;j<=L;j+=i) c[j]=1; NSP++; }
    SP=malloc(sizeof(unsigned long)*NSP); int k=0; for(int i=2;i<=L;i++) if(!c[i]) SP[k++]=i; free(c); }
static int td_limit(const mpz_t n, unsigned long limit){
    for(int i=0;i<NSP && SP[i]<=limit;i++){ if(mpz_cmp_ui(n,SP[i])==0) return 1;
        if(mpz_divisible_ui_p(n,SP[i])) return 0; } return -1; }
static gmp_randstate_t RS;
static void rand_odd(mpz_t n,int b){ mpz_urandomb(n,RS,b); mpz_setbit(n,b-1); mpz_setbit(n,0); }

/* policy: 0 = k rounds of Miller-Rabin ; 1 = k rounds of MR then one strong Lucas (FIPS option / BPSW-style) */
static void gen_prime(int b, unsigned long tdlim, int k, int policy,
                      double*t_td, double*t_strong, long*cand, long*td_rej, long*mr_rej){
    mpz_t n,a,d,x,nm1; mpz_inits(n,a,d,x,nm1,NULL);
    *t_td=*t_strong=0; *cand=*td_rej=*mr_rej=0;
    while(1){
        rand_odd(n,b); (*cand)++;
        if(tdlim){ double t0=now(); int r=td_limit(n,tdlim); *t_td+=now()-t0;
            if(r==0){ (*td_rej)++; continue; } if(r==1) break; }
        double t0=now();
        mpz_sub_ui(nm1,n,1); unsigned long s=mpz_scan1(nm1,0); mpz_fdiv_q_2exp(d,nm1,s);
        int ok=1;
        for(int i=0;i<k;i++){
            mpz_urandomm(a,RS,n); if(mpz_cmp_ui(a,2)<0) mpz_set_ui(a,2);
            if(!mr_round(n,a,d,s,x,nm1)){ ok=0; break; }
        }
        if(ok && policy==1) ok = strong_lucas(n);
        *t_strong += now()-t0;
        if(ok) break;
        (*mr_rej)++;
    }
    SINK += mpz_sizeinbase(n,2);
    mpz_clears(n,a,d,x,nm1,NULL);
}
int main(int argc,char**argv){
    cpu_set_t set; CPU_ZERO(&set); CPU_SET(0,&set); sched_setaffinity(0,sizeof(set),&set);
    sieve_small(); gmp_randinit_mt(RS); gmp_randseed_ui(RS,777);
    double scale=(argc>1)?atof(argv[1]):1.0;
    int sizes[]={512,1024,1536,2048};
    int Ns[]={400,200,100,50};
    /* FIPS 186-5 Table B.1 rounds for p,q at the 2^-100 level: 1024->4, 1536->3, 2048->2 ; 512 has no row, use 5 */
    int fips_k[]={5,4,3,2};
    printf("bits,td_limit,policy,rounds,primes,median_total_ms,mean_candidates,mean_td_rejected,mean_mr_rejected,mean_td_ms,mean_strong_ms\n");
    for(int si=0; si<4; si++){
        int b=sizes[si]; int N=(int)(Ns[si]*scale); if(N<4) N=4;
        for(int li=0; li<4; li++){
            unsigned long lim = (unsigned long[]){0,1000,10000,100000}[li];
            for(int pol=0; pol<2; pol++){
                int k = fips_k[si];
                double*tot=malloc(sizeof(double)*N);
                double std=0, sstrong=0; long scand=0, std_r=0, smr=0;
                for(int i=0;i<N;i++){
                    double a_td,a_st; long c,tr,mr;
                    double t0=now(); gen_prime(b,lim,k,pol,&a_td,&a_st,&c,&tr,&mr);
                    tot[i]=(now()-t0)*1e3;
                    std+=a_td*1e3; sstrong+=a_st*1e3; scand+=c; std_r+=tr; smr+=mr;
                }
                for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) if(tot[j]<tot[i]){double t=tot[i];tot[i]=tot[j];tot[j]=t;}
                printf("%d,%lu,%s,%d,%d,%.3f,%.1f,%.1f,%.1f,%.3f,%.3f\n", b,lim,
                       pol?"mr_then_lucas":"mr_only", k, N, tot[N/2],
                       (double)scand/N,(double)std_r/N,(double)smr/N, std/N, sstrong/N);
                free(tot); fflush(stdout);
            }
        }
    }
    fprintf(stderr,"sink=%ld\n",SINK);
    return 0;
}
