// Independent alternative implementation for cross-checking census.c:
// bitset of bad n, plain % recurrence S_k=k!H_k (mod p) for every prime
// p<=N/2 (no k<=18 factorisation, no Barrett reduction, no interval merge).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static uint64_t Nglob; static uint8_t *bits;
static void mark(uint64_t lo,uint64_t hi){
    if(hi>Nglob+1) hi=Nglob+1;
    for(uint64_t n=lo;n<hi;n++) bits[n>>3]|=(uint8_t)(1u<<(n&7));
}
static void process_prime(uint64_t p){
    uint64_t last=Nglob/p; if(last>=p) last=p-1;
    if(last<2) return;
    uint64_t S=0,F=1;
    for(uint64_t k=1;k<=last;k++){
        S=(k*S+F)%p; F=(k*F)%p;
        if(k>=2 && S==0){
            uint64_t q=p;
            while(k*q<=Nglob){
                mark(k*q,(k+1)*q);
                if(q>Nglob/p) break;
                q*=p;
            }
        }
    }
}
int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"usage: alt_census N intervals_out\n");return 2;}
    Nglob=strtoull(argv[1],NULL,10);
    bits=calloc((Nglob+8)/8,1); if(!bits){perror("calloc");return 1;}
    bits[0]|=1;
    uint64_t Plim=Nglob/2;
    uint64_t sq=(uint64_t)sqrt((double)Plim)+1;
    uint8_t *small=calloc(sq+1,1);
    uint64_t *base=malloc((sq+1)*sizeof(uint64_t)); size_t nb=0;
    for(uint64_t i=2;i<=sq;i++) if(!small[i]){
        base[nb++]=i;
        if(i*i<=sq) for(uint64_t j=i*i;j<=sq;j+=i) small[j]=1;
    }
    const uint64_t SEG=1<<20; uint8_t *seg=malloc(SEG/2);
    if(Plim>=2) process_prime(2);
    for(uint64_t lo=3;lo<=Plim;lo+=SEG){
        uint64_t hi=lo+SEG-1; if(hi>Plim) hi=Plim;
        uint64_t cnt=(hi-lo)/2+1; memset(seg,0,cnt);
        for(size_t i=0;i<nb;i++){
            uint64_t p=base[i]; if(p==2) continue;
            __uint128_t pp=(__uint128_t)p*p; if(pp>hi) break;
            uint64_t start;
            if(pp>=lo) start=(uint64_t)pp;
            else{uint64_t r=lo%p; start=lo+((p-r)%p); if((start&1)==0) start+=p;}
            for(uint64_t j=start;j<=hi;j+=2*p) seg[(j-lo)/2]=1;
        }
        for(uint64_t i=0;i<cnt;i++) if(!seg[i]){
            uint64_t p=lo+2*i; if(p<=Plim) process_prime(p);
        }
    }
    FILE *fi=fopen(argv[2],"w"); if(!fi){perror("out");return 1;}
    uint64_t good=0,run=0; int in=0;
    for(uint64_t n=1;n<=Nglob;n++){
        int bad=(bits[n>>3]>>(n&7))&1;
        if(!bad){good++; if(!in){in=1;run=n;}}
        else if(in){in=0; fprintf(fi,"%llu %llu\n",(unsigned long long)run,(unsigned long long)(n-1));}
    }
    if(in) fprintf(fi,"%llu %llu\n",(unsigned long long)run,(unsigned long long)Nglob);
    fclose(fi);
    printf("alt N=%llu G(N)=%llu\n",(unsigned long long)Nglob,(unsigned long long)good);
    return 0;
}
