#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <sched.h>
#include <gmp.h>
static volatile long SINK=0;
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static int cmpd(const void*a,const void*b){ double x=*(double*)a,y=*(double*)b; return x<y?-1:x>y; }
int main(void){
    cpu_set_t s; CPU_ZERO(&s); CPU_SET(0,&s); sched_setaffinity(0,sizeof(s),&s);
    gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs,7);
    mpz_t P,C,a,e,x; mpz_inits(P,C,a,e,x,NULL);
    int b=2048;
    mpz_urandomb(P,rs,b); mpz_setbit(P,b-1); mpz_setbit(P,0); mpz_nextprime(P,P);
    do{ mpz_urandomb(C,rs,b); mpz_setbit(C,b-1); mpz_setbit(C,0);}while(mpz_probab_prime_p(C,1));
    mpz_urandomb(a,rs,256);
    printf("bitlen P=%zu  C=%zu\n",mpz_sizeinbase(P,2),mpz_sizeinbase(C,2));

    /* identical operation: one powm with a full-length exponent, prime vs composite modulus */
    for(int w=0;w<50;w++){ mpz_sub_ui(e,P,1); mpz_powm(x,a,e,P); SINK+=mpz_size(x); }
    int B=10, R=200; double batch[10];
    for(int phase=0; phase<2; phase++){
        mpz_t *M = phase? &C : &P;
        mpz_sub_ui(e,*M,1);
        for(int k=0;k<B;k++){
            double t0=now();
            for(int i=0;i<R;i++){ mpz_powm(x,a,e,*M); SINK+=mpz_size(x); }
            batch[k]=(now()-t0)*1e3/R;
        }
        printf("%s modulus, per-batch median ms: ",phase?"composite":"prime    ");
        for(int k=0;k<B;k++) printf("%.3f ",batch[k]);
        qsort(batch,B,sizeof(double),cmpd);
        printf("| median %.4f  spread %.1f%%\n", batch[B/2], 100*(batch[B-1]-batch[0])/batch[B/2]);
    }
    /* same modulus, exponent length n-1 vs odd part d */
    unsigned long sv;
    mpz_sub_ui(e,P,1); sv=mpz_scan1(e,0);
    printf("\nP-1 has v2=%lu -> exponent lengths: n-1=%zu bits, d=%zu bits\n",
           sv, mpz_sizeinbase(e,2), mpz_sizeinbase(e,2)-sv);
    mpz_t d; mpz_init(d); mpz_fdiv_q_2exp(d,e,sv);
    for(int phase=0;phase<2;phase++){
        mpz_t *ex = phase? &d : &e;
        for(int k=0;k<B;k++){ double t0=now();
            for(int i=0;i<R;i++){ mpz_powm(x,a,*ex,P); SINK+=mpz_size(x);} batch[k]=(now()-t0)*1e3/R; }
        qsort(batch,B,sizeof(double),cmpd);
        printf("exponent %s: median %.4f ms\n", phase?"d (odd part)":"n-1         ", batch[B/2]);
    }
    fprintf(stderr,"sink=%ld\n",SINK);
    return 0;
}
