#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ptests.h"
static unsigned long*SP; static int NSP;
static void sieve_small(void){ const int L=100000; char*c=calloc(L+1,1); NSP=0;
    for(int i=2;i<=L;i++) if(!c[i]){ for(long j=(long)i*i;j<=L;j+=i) c[j]=1; NSP++; }
    SP=malloc(sizeof(unsigned long)*NSP); int k=0; for(int i=2;i<=L;i++) if(!c[i]) SP[k++]=i; free(c); }
static int td_limit(const mpz_t n, unsigned long limit){
    for(int i=0;i<NSP && SP[i]<=limit;i++){ if(mpz_cmp_ui(n,SP[i])==0) return 1;
        if(mpz_divisible_ui_p(n,SP[i])) return 0; } return -1; }
static gmp_randstate_t RS;
static void rand_odd(mpz_t n,int b){ mpz_urandomb(n,RS,b); mpz_setbit(n,b-1); mpz_setbit(n,0); }

int main(int argc,char**argv){
    sieve_small(); gmp_randinit_mt(RS); gmp_randseed_ui(RS,4242);
    long T=(argc>1)?atol(argv[1]):200000;   /* candidates drawn per size */
    printf("bits,candidates_drawn,primes_found,emp_mean_candidates_per_prime,theory_mean,"
           "surv_td1e3,surv_td1e4,surv_td1e5\n");
    int sizes[]={512,1024,1536,2048};
    mpz_t n; mpz_init(n);
    for(int si=0;si<4;si++){
        int b=sizes[si];
        long primes=0, s3=0,s4=0,s5=0;
        for(long i=0;i<T;i++){
            rand_odd(n,b);
            if(td_limit(n,1000)==-1) s3++;
            if(td_limit(n,10000)==-1) s4++;
            if(td_limit(n,100000)==-1) s5++;
            if(mpz_probab_prime_p(n,1)) primes++;      /* BPSW-grade screen */
        }
        printf("%d,%ld,%ld,%.2f,%.2f,%.5f,%.5f,%.5f\n", b,T,primes,
               primes? (double)T/primes : 0.0, b*M_LN2/2.0,
               (double)s3/T,(double)s4/T,(double)s5/T);
        fflush(stdout);
    }
    mpz_clear(n); return 0;
}
