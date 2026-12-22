/* Exhaustive liar census for odd composites up to N. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static uint32_t *spf;

static uint32_t gcd32(uint32_t a, uint32_t b){ while(b){uint32_t t=a%b;a=b;b=t;} return a; }
static int v2(uint32_t m){ int s=0; while(!(m&1)){m>>=1;s++;} return s; }
static uint32_t oddpart(uint32_t m){ while(!(m&1)) m>>=1; return m; }

#pragma pack(push,1)
typedef struct { uint32_t n, phi, F, S; uint8_t omega, sqfree, carm, pad; } Rec;
#pragma pack(pop)

int main(int argc, char**argv){
    uint32_t N = (argc>1)? (uint32_t)strtoul(argv[1],0,10) : 10000000u;
    spf = malloc((size_t)(N+1)*sizeof(uint32_t));
    if(!spf){ fprintf(stderr,"alloc fail\n"); return 1; }
    memset(spf,0,(size_t)(N+1)*sizeof(uint32_t));
    for(uint32_t i=2;i<=N;i++){
        if(!spf[i]) for(uint64_t j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i;
    }
    FILE*f=fopen("data/census.bin","wb");
    if(!f){ fprintf(stderr,"open fail\n"); return 1; }
    Rec *buf = malloc(sizeof(Rec)*65536); size_t bn=0;
    uint64_t count=0, ncarm=0;
    for(uint32_t n=9;n<=N;n+=2){
        if(spf[n]==n) continue;                 /* prime */
        uint32_t m=n, p[16]; int e[16], w=0;
        while(m>1){ uint32_t q=spf[m]; p[w]=q; e[w]=0; while(m%q==0){m/=q;e[w]++;} w++; }
        uint32_t phi=1; int sqfree=1;
        for(int i=0;i<w;i++){ if(e[i]>1) sqfree=0; uint32_t t=p[i]-1; for(int j=1;j<e[i];j++) t*=p[i]; phi*=t; }
        /* Fermat liars = prod gcd(n-1, p-1) */
        uint32_t F=1; for(int i=0;i<w;i++) F*=gcd32(n-1,p[i]-1);
        /* Monier strong liars */
        uint32_t d=oddpart(n-1); int nu=1<<30;
        for(int i=0;i<w;i++){ int vi=v2(p[i]-1); if(vi<nu) nu=vi; }
        unsigned __int128 T=1, term=1;            /* 1 + sum_{j=0}^{nu-1} 2^(w*j) */
        for(int j=0;j<nu;j++){ T+=term; term<<=w; if(T> (unsigned __int128)1e12) break; }
        unsigned __int128 pr=1;
        for(int i=0;i<w;i++) pr*=gcd32(d,oddpart(p[i]-1));
        unsigned __int128 S128=T*pr;
        uint32_t S=(uint32_t)S128;
        int carm = (sqfree && w>=3 && F==phi);
        if(carm) ncarm++;
        buf[bn].n=n; buf[bn].phi=phi; buf[bn].F=F; buf[bn].S=S;
        buf[bn].omega=(uint8_t)w; buf[bn].sqfree=(uint8_t)sqfree; buf[bn].carm=(uint8_t)carm; buf[bn].pad=0;
        if(++bn==65536){ fwrite(buf,sizeof(Rec),bn,f); bn=0; }
        count++;
    }
    if(bn) fwrite(buf,sizeof(Rec),bn,f);
    fclose(f);
    fprintf(stderr,"N=%u  odd composites=%llu  carmichael=%llu\n",N,(unsigned long long)count,(unsigned long long)ncarm);
    return 0;
}
