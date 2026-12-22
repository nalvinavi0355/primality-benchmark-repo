#ifndef PTESTS_H
#define PTESTS_H
#include <gmp.h>


/* ---- small-prime trial division (every library does this first) ---- */
#define NSMALL 168   /* primes below 1000 */
static const unsigned long SMALLP[NSMALL] = {
2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,
127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,
251,257,263,269,271,277,281,283,293,307,311,313,317,331,337,347,349,353,359,367,373,379,383,
389,397,401,409,419,421,431,433,439,443,449,457,461,463,467,479,487,491,499,503,509,521,523,
541,547,557,563,569,571,577,587,593,599,601,607,613,617,619,631,641,643,647,653,659,661,673,
677,683,691,701,709,719,727,733,739,743,751,757,761,769,773,787,797,809,811,821,823,827,829,
839,853,857,859,863,877,881,883,887,907,911,919,929,937,941,947,953,967,971,977,983,991,997};

/* returns 1 prime, 0 composite, -1 undecided (no small factor) */
static inline int trial_divide(const mpz_t n, int upto){
    if (mpz_cmp_ui(n,2) < 0) return 0;
    for (int i=0;i<upto && i<NSMALL;i++){
        unsigned long p = SMALLP[i];
        if (mpz_cmp_ui(n,p)==0) return 1;
        if (mpz_divisible_ui_p(n,p)) return 0;
    }
    return -1;
}

/* ---- Fermat: a^(n-1) == 1 (mod n) ---- */
static inline int fermat_round(const mpz_t n, const mpz_t a, mpz_t t, mpz_t nm1){
    mpz_sub_ui(nm1, n, 1);
    mpz_powm(t, a, nm1, n);
    return mpz_cmp_ui(t, 1) == 0;
}

/* ---- Miller-Rabin single round ---- */
static inline int mr_round(const mpz_t n, const mpz_t a, mpz_t d, unsigned long s, mpz_t x, mpz_t nm1){
    mpz_sub_ui(nm1, n, 1);
    mpz_powm(x, a, d, n);
    if (mpz_cmp_ui(x,1)==0 || mpz_cmp(x,nm1)==0) return 1;
    for (unsigned long i=1;i<s;i++){
        mpz_mul(x,x,x); mpz_mod(x,x,n);
        if (mpz_cmp(x,nm1)==0) return 1;
    }
    return 0;
}

/* ---- Solovay-Strassen single round: a^((n-1)/2) == Jacobi(a/n) ---- */
static inline int ss_round(const mpz_t n, const mpz_t a, mpz_t e, mpz_t x, mpz_t nm1){
    int j = mpz_jacobi(a, n);
    if (j == 0) return 0;
    mpz_sub_ui(nm1, n, 1);
    mpz_fdiv_q_2exp(e, nm1, 1);
    mpz_powm(x, a, e, n);
    if (j == 1)  return mpz_cmp_ui(x,1)==0;
    return mpz_cmp(x, nm1)==0;           /* j == -1 */
}

/* ---- strong Lucas probable prime test, Selfridge Method A ---- */
static int strong_lucas(const mpz_t n){
    if (mpz_cmp_ui(n,2)<0) return 0;
    if (mpz_even_p(n)) return mpz_cmp_ui(n,2)==0;
    if (mpz_perfect_square_p(n)) return 0;

    mpz_t D, t; mpz_inits(D,t,NULL);
    long dval = 5; int sign = 1;
    while (1){
        mpz_set_si(D, sign*dval);
        mpz_mod(t, D, n);
        if (mpz_sgn(t)==0){ mpz_clears(D,t,NULL); return 0; }   /* n | D  => factor */
        int j = mpz_jacobi(D, n);
        if (j == -1) break;
        if (j == 0){ mpz_clears(D,t,NULL); return 0; }
        dval += 2; sign = -sign;
        if (dval > 1000000){ mpz_clears(D,t,NULL); return 0; }
    }
    /* P = 1, Q = (1 - D)/4 */
    mpz_t Q; mpz_init(Q);
    mpz_ui_sub(Q, 1, D);            /* 1 - D */
    mpz_fdiv_q_ui(Q, Q, 4);
    mpz_mod(Q, Q, n);

    mpz_t np1, d; mpz_inits(np1,d,NULL);
    mpz_add_ui(np1, n, 1);
    unsigned long s = mpz_scan1(np1, 0);
    mpz_fdiv_q_2exp(d, np1, s);

    /* compute U_d, V_d, Q^d by binary ladder over bits of d */
    mpz_t U,V,Qk,t1,t2;
    mpz_inits(U,V,Qk,t1,t2,NULL);
    mpz_set_ui(U,1); mpz_set_ui(V,1); mpz_set(Qk,Q);
    for (long i = (long)mpz_sizeinbase(d,2)-2; i>=0; i--){
        /* double: U=U*V, V=V^2-2Qk, Qk=Qk^2 */
        mpz_mul(U,U,V); mpz_mod(U,U,n);
        mpz_mul(V,V,V); mpz_submul_ui(V,Qk,2); mpz_mod(V,V,n);
        mpz_mul(Qk,Qk,Qk); mpz_mod(Qk,Qk,n);
        if (mpz_tstbit(d,i)){
            /* U' = (P*U + V)/2, V' = (D*U + P*V)/2, Qk *= Q   with P = 1 */
            mpz_add(t1,U,V);
            if (mpz_odd_p(t1)) mpz_add(t1,t1,n);
            mpz_fdiv_q_2exp(t1,t1,1); mpz_mod(t1,t1,n);
            mpz_mul(t2,D,U); mpz_add(t2,t2,V);
            if (mpz_odd_p(t2)) mpz_add(t2,t2,n);
            mpz_fdiv_q_2exp(t2,t2,1); mpz_mod(t2,t2,n);
            mpz_set(U,t1); mpz_set(V,t2);
            mpz_mul(Qk,Qk,Q); mpz_mod(Qk,Qk,n);
        }
    }
    int ok = 0;
    if (mpz_sgn(U)==0) ok = 1;                       /* U_d == 0 */
    if (!ok){
        for (unsigned long r=0; r<s; r++){
            if (mpz_sgn(V)==0){ ok = 1; break; }      /* V_{d*2^r} == 0 */
            mpz_mul(V,V,V); mpz_submul_ui(V,Qk,2); mpz_mod(V,V,n);
            mpz_mul(Qk,Qk,Qk); mpz_mod(Qk,Qk,n);
        }
    }
    mpz_clears(D,t,Q,np1,d,U,V,Qk,t1,t2,NULL);
    return ok;
}

/* ---- Baillie-PSW: MR base 2 + strong Lucas ---- */
static int bpsw(const mpz_t n){
    int td = trial_divide(n, NSMALL);
    if (td >= 0) return td;
    mpz_t a,d,x,nm1; mpz_inits(a,d,x,nm1,NULL);
    mpz_set_ui(a,2);
    mpz_sub_ui(nm1,n,1);
    unsigned long s = mpz_scan1(nm1,0);
    mpz_fdiv_q_2exp(d,nm1,s);
    int r = mr_round(n,a,d,s,x,nm1);
    mpz_clears(a,d,x,nm1,NULL);
    if (!r) return 0;
    return strong_lucas(n);
}
#endif
