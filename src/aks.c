/* Reference AKS implementation (Agrawal-Kayal-Saxena, as published).
   Schoolbook polynomial arithmetic mod (x^r - 1, n). Not optimised: the point
   is to measure the growth of the published algorithm, not to set a record. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <gmp.h>

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

/* poly of length r, coefficients mod n */
static void poly_mul(mpz_t*c, mpz_t*a, mpz_t*b, unsigned long r, const mpz_t n, mpz_t tmp){
    static mpz_t *acc = NULL; static unsigned long accr = 0;
    if (accr < r){ if(acc){ for(unsigned long i=0;i<accr;i++) mpz_clear(acc[i]); free(acc);} 
        acc = malloc(sizeof(mpz_t)*r); for(unsigned long i=0;i<r;i++) mpz_init(acc[i]); accr=r; }
    for(unsigned long i=0;i<r;i++) mpz_set_ui(acc[i],0);
    for(unsigned long i=0;i<r;i++){
        if(mpz_sgn(a[i])==0) continue;
        for(unsigned long j=0;j<r;j++){
            if(mpz_sgn(b[j])==0) continue;
            unsigned long k=(i+j)%r;
            mpz_mul(tmp,a[i],b[j]);
            mpz_add(acc[k],acc[k],tmp);
        }
    }
    for(unsigned long i=0;i<r;i++) mpz_mod(c[i],acc[i],n);
}
/* (x + a)^n mod (x^r - 1, n) == x^(n mod r) + a ? */
static int aks_poly_check(const mpz_t n, unsigned long r, unsigned long a){
    mpz_t *base=malloc(sizeof(mpz_t)*r), *res=malloc(sizeof(mpz_t)*r), tmp;
    for(unsigned long i=0;i<r;i++){ mpz_init(base[i]); mpz_init(res[i]); }
    mpz_init(tmp);
    mpz_set_ui(base[1%r],1); mpz_set_ui(base[0],a); mpz_mod(base[0],base[0],n);
    mpz_set_ui(res[0],1);
    for(long i=(long)mpz_sizeinbase(n,2)-1;i>=0;i--){
        poly_mul(res,res,res,r,n,tmp);
        if(mpz_tstbit(n,i)) poly_mul(res,res,base,r,n,tmp);
    }
    /* expected: x^(n mod r) + a */
    mpz_t nmodr; mpz_init(nmodr); mpz_mod_ui(nmodr,n,r);
    unsigned long k=mpz_get_ui(nmodr); mpz_clear(nmodr);
    int ok=1;
    for(unsigned long i=0;i<r;i++){
        mpz_t want; mpz_init_set_ui(want,0);
        if(i==k) mpz_add_ui(want,want,1);
        if(i==0){ mpz_t av; mpz_init_set_ui(av,a); mpz_mod(av,av,n); mpz_add(want,want,av); mpz_clear(av); }
        mpz_mod(want,want,n);
        if(mpz_cmp(res[i],want)!=0){ ok=0; mpz_clear(want); break; }
        mpz_clear(want);
    }
    for(unsigned long i=0;i<r;i++){ mpz_clear(base[i]); mpz_clear(res[i]); }
    free(base); free(res); mpz_clear(tmp);
    return ok;
}
static int aks(const mpz_t n){
    if(mpz_cmp_ui(n,2)<0) return 0;
    if(mpz_cmp_ui(n,2)==0) return 1;
    /* step 1: perfect power */
    for(unsigned long b=2;b<=mpz_sizeinbase(n,2);b++){
        mpz_t root; mpz_init(root);
        if(mpz_root(root,n,b)){ mpz_clear(root); return 0; }
        mpz_clear(root);
    }
    double logn = mpz_sizeinbase(n,2);        /* log2 n, within 1 */
    double lim = logn*logn;
    /* step 2: smallest r with ord_r(n) > log2(n)^2 */
    unsigned long r;
    mpz_t t; mpz_init(t);
    for(r=2;;r++){
        if(mpz_divisible_ui_p(n,r)){ if(mpz_cmp_ui(n,r)>0){ mpz_clear(t); return 0; } }
        mpz_set_ui(t,r);
        mpz_t g,nn; mpz_inits(g,nn,NULL); mpz_set_ui(nn,r); mpz_gcd(g,n,nn);
        int coprime = (mpz_cmp_ui(g,1)==0); mpz_clears(g,nn,NULL);
        if(!coprime) continue;
        unsigned long k=1; mpz_t p; mpz_init(p); mpz_mod_ui(p,n,r);
        mpz_t cur; mpz_init_set(cur,p);
        while(mpz_cmp_ui(cur,1)!=0 && k<=(unsigned long)lim){ mpz_mul(cur,cur,p); mpz_mod_ui(cur,cur,r); k++; }
        int good = (k>(unsigned long)lim);
        mpz_clears(p,cur,NULL);
        if(good) break;
    }
    mpz_clear(t);
    /* step 3: small gcds */
    for(unsigned long a=2;a<=r;a++){
        if(mpz_cmp_ui(n,a)==0) return 1;
        mpz_t g; mpz_init(g); mpz_gcd_ui(g,n,a);
        int bad = (mpz_cmp_ui(g,1)>0 && mpz_cmp(g,n)<0);
        mpz_clear(g);
        if(bad) return 0;
    }
    /* step 4 */
    if(mpz_cmp_ui(n,r)<=0) return 1;
    /* step 5: a = 1 .. floor(sqrt(phi(r)) * log2 n) */
    unsigned long phir=0;
    for(unsigned long i=1;i<=r;i++){ unsigned long x=i,y=r; while(y){unsigned long z=x%y;x=y;y=z;} if(x==1) phir++; }
    unsigned long amax=(unsigned long)(sqrt((double)phir)*logn);
    for(unsigned long a=1;a<=amax;a++) if(!aks_poly_check(n,r,a)) return 0;
    return 1;
}
int main(int argc,char**argv){
    mpz_t n; mpz_init(n);
    if(argc>1 && strcmp(argv[1],"--check")==0){
        int bad=0;
        for(unsigned long v=2;v<=400;v++){
            mpz_set_ui(n,v);
            int t=1; for(unsigned long i=2;i*i<=v;i++) if(v%i==0){t=0;break;}
            if(v<2) t=0;
            if(aks(n)!=t){ bad++; if(bad<8) printf("  AKS wrong at %lu (truth=%d)\n",v,t); }
        }
        printf("AKS exhaustive check 2..400: mismatches=%d\n",bad);
        mpz_clear(n); return bad?1:0;
    }
    /* timing sweep: for each bit size, time AKS on a prime of that size */
    gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs,99);
    printf("bits,n,aks_seconds\n");
    for(int b=8; b<=(argc>1?atoi(argv[1]):26); b+=2){
        mpz_urandomb(n,rs,b); mpz_setbit(n,b-1); mpz_setbit(n,0);
        mpz_nextprime(n,n);
        double t0=now(); int r=aks(n); double dt=now()-t0;
        gmp_printf("%d,%Zd,%.6f\n", (int)mpz_sizeinbase(n,2), n, dt);
        fflush(stdout);
        if(!r) fprintf(stderr,"warn: AKS said composite for a prime at b=%d\n",b);
        if(dt>120) break;
    }
    mpz_clear(n); return 0;
}
