#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ptests.h"

static int is_prime_trial(unsigned long n){
    if(n<2) return 0; if(n%2==0) return n==2;
    for(unsigned long i=3;i*i<=n;i+=2) if(n%i==0) return 0;
    return 1;
}
int main(void){
    mpz_t n,a,d,x,nm1; mpz_inits(n,a,d,x,nm1,NULL);
    /* 1. exhaustive agreement of BPSW and MR with truth, n < 200000 */
    unsigned long badb=0, badm=0, tested=0;
    for(unsigned long v=3; v<200000; v+=2){
        mpz_set_ui(n,v);
        int truth = is_prime_trial(v);
        if (bpsw(n)!=truth) { badb++; if(badb<6) printf("  BPSW disagrees at %lu (truth=%d)\n",v,truth); }
        /* MR with bases 2,3,5,7,11,13,17,19,23,29,31,37 is deterministic below 3.3e24 */
        mpz_sub_ui(nm1,n,1);
        unsigned long s = mpz_scan1(nm1,0);
        mpz_fdiv_q_2exp(d,nm1,s);
        int mrres=1;
        unsigned long bases[]={2,3,5,7,11,13,17,19,23,29,31,37};
        for(int i=0;i<12;i++){
            if(bases[i]>=v) break;
            mpz_set_ui(a,bases[i]);
            if(!mr_round(n,a,d,s,x,nm1)){ mrres=0; break; }
        }
        if(mrres!=truth){ badm++; if(badm<6) printf("  MR disagrees at %lu (truth=%d)\n",v,truth); }
        tested++;
    }
    printf("exhaustive n<200000 (%lu odd values): BPSW mismatches=%lu, MR-12base mismatches=%lu\n",tested,badb,badm);

    /* 2. known strong pseudoprimes to base 2 -- MR base 2 must accept, BPSW must reject */
    unsigned long spsp2[]={2047,3277,4033,4681,8321,15841,29341,42799,49141,52633,65281,74665,80581,85489,88357,90751};
    int acc=0, rej=0;
    for(int i=0;i<16;i++){
        mpz_set_ui(n,spsp2[i]);
        mpz_sub_ui(nm1,n,1); unsigned long s=mpz_scan1(nm1,0); mpz_fdiv_q_2exp(d,nm1,s);
        mpz_set_ui(a,2);
        if(mr_round(n,a,d,s,x,nm1)) acc++;
        if(!bpsw(n)) rej++;
    }
    printf("strong pseudoprimes base 2: MR(base2) accepted %d/16 (expect 16), BPSW rejected %d/16 (expect 16)\n",acc,rej);

    /* 3. Carmichael numbers: Fermat must accept for coprime bases */
    unsigned long carm[]={561,1105,1729,2465,2821,6601,8911,10585,15841,29341};
    int fok=0;
    for(int i=0;i<10;i++){
        mpz_set_ui(n,carm[i]);
        int all=1;
        for(unsigned long b=2;b<carm[i]-1;b++){
            if(__builtin_expect(carm[i]%b==0,0)) continue;
            mpz_set_ui(a,b);
            mpz_gcd_ui(NULL,n,b); /* no-op guard */
            if(mpz_gcd_ui(NULL,n,b)!=1) continue;
            if(!fermat_round(n,a,x,nm1)){ all=0; break; }
        }
        if(all) fok++;
    }
    printf("Carmichael numbers: Fermat accepted for every coprime base in %d/10 cases (expect 10)\n",fok);

    /* 4. known strong Lucas pseudoprimes -- strong_lucas must accept these composites */
    unsigned long slpsp[]={5459,5777,10877,16109,18971,22499,24569,25199,40309,58519};
    int lacc=0;
    for(int i=0;i<10;i++){ mpz_set_ui(n,slpsp[i]); if(strong_lucas(n)) lacc++; }
    printf("strong Lucas pseudoprimes: accepted %d/10 (expect 10 -- confirms Lucas impl)\n",lacc);

    /* 5. large primes/composites vs GMP */
    gmp_randstate_t st; gmp_randinit_mt(st); gmp_randseed_ui(st,12345);
    int dis=0;
    for(int i=0;i<300;i++){
        mpz_urandomb(n,st,256); mpz_setbit(n,255); mpz_setbit(n,0);
        int g = mpz_probab_prime_p(n,40)>0;
        if (bpsw(n)!=g) dis++;
    }
    printf("256-bit random odds: BPSW vs GMP disagreements %d/300 (expect 0)\n",dis);
    mpz_clears(n,a,d,x,nm1,NULL);
    return (badb||badm||acc!=16||rej!=16||fok!=10||lacc!=10||dis)?1:0;
}
