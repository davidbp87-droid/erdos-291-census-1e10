// Erdős #291 census: n>=1 is "good" iff gcd(a_n,L_n)=1, H_n=a_n/L_n, L_n=lcm(1..n).
// Lemma (proved in README): prime p<=n divides gcd(a_n,L_n) iff H_k = 0 (mod p),
// where k is the leading base-p digit of n. Hence bad n are exactly the union
// over primes p, k in [2,p-1] with H_k=0 mod p, e>=1 of [k p^e, (k+1)p^e).
// Zero pairs with k<=18 are enumerated by factoring numerator(H_k) exactly;
// for k>=19 primes p<=N/19 are scanned with S_k=k!H_k mod p (Barrett reduction).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

static uint64_t Nglob;
static uint64_t zero_pairs=0;
typedef struct{uint64_t lo,hi;} Interval; // [lo,hi)
static Interval *ivals=NULL; static size_t niv=0,capiv=0;

static void add_interval(uint64_t lo,uint64_t hi){
    if(lo<1) lo=1;
    if(hi>Nglob+1) hi=Nglob+1;
    if(lo>=hi) return;
    if(niv==capiv){capiv=capiv?capiv*2:1024; ivals=realloc(ivals,capiv*sizeof(Interval)); if(!ivals){perror("realloc");exit(1);}}
    ivals[niv].lo=lo; ivals[niv].hi=hi; niv++;
}
static void mark_zero_pair(uint64_t p,uint64_t k){
    zero_pairs++;
    uint64_t q=p;
    while(1){
        __uint128_t lo=(__uint128_t)k*q;
        if(lo>Nglob) break;
        __uint128_t hi=(__uint128_t)(k+1)*q;
        add_interval((uint64_t)lo, hi>Nglob+1?Nglob+1:(uint64_t)hi);
        if(q>Nglob/p) break;
        q*=p;
    }
}
// Barrett reduction for x < 2^47, p < 2^30: returns x % p
static inline uint64_t barrett_mod(uint64_t x,uint64_t p,uint64_t mu){
    uint64_t q=(uint64_t)(((__uint128_t)x*mu)>>64);
    uint64_t r=x-q*p;
    while(r>=p) r-=p;
    return r;
}
static void process_prime(uint64_t p){
    uint64_t last=Nglob/p;
    if(last>=p) last=p-1;
    if(last<19) return; // k<=18 handled by exact factorisation; p<=19 handled there too
    uint64_t mu=(uint64_t)(((unsigned __int128)1<<64)/p);
    // S_18 = 18! H_18 mod p, F_18 = 18! mod p, exact integers:
    // 18! = 6402373705728000, 18! H_18 = sum_i 18!/i (computed below in main, globals)
    extern uint64_t FACT18, T18;
    uint64_t S=T18%p, F=FACT18%p;
    for(uint64_t k=19;k<=last;k++){
        S=barrett_mod(k*S+F,p,mu);
        F=barrett_mod(k*F,p,mu);
        if(S==0) mark_zero_pair(p,k);
    }
}
uint64_t FACT18,T18;

static int cmp_iv(const void*a,const void*b){
    const Interval*x=a,*y=b;
    if(x->lo!=y->lo) return x->lo<y->lo?-1:1;
    return x->hi<y->hi?-1:(x->hi>y->hi);
}
static uint64_t ugcd(uint64_t a,uint64_t b){while(b){uint64_t t=a%b;a=b;b=t;}return a;}

int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: census N [good_intervals_out] [--write-mask]\n");return 2;}
    Nglob=strtoull(argv[1],NULL,10);
    const char*iout=NULL; int write_mask=0;
    for(int i=2;i<argc;i++){
        if(strcmp(argv[i],"--write-mask")==0) write_mask=1;
        else iout=argv[i];
    }
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    FACT18=1; for(int i=2;i<=18;i++) FACT18*=i;
    T18=0; for(int i=1;i<=18;i++) T18+=FACT18/i;

    // zero pairs with 2<=k<=18: p | numerator(H_k), k<p<=N/k
    for(uint64_t k=2;k<=18;k++){
        // H_k = num/den reduced, via lcm-free exact fraction with __int128 (k<=18 tiny)
        __uint128_t num=0,den=1;
        for(uint64_t i=1;i<=k;i++){num=num*i+den; den*=i;
            // reduce by gcd of num,den (both fit in 64 bits for k<=18)
            uint64_t nn=(uint64_t)num, dd=(uint64_t)den;
            uint64_t gg=ugcd(nn,dd); num=nn/gg; den=dd/gg;
        }
        uint64_t m=(uint64_t)num;
        for(uint64_t d=2;d*d<=m;d++){
            if(m%d==0){
                uint64_t p=d;
                if(p>k && p<=Nglob/k) mark_zero_pair(p,k);
                while(m%d==0) m/=d;
            }
        }
        if(m>1 && m>k && m<=Nglob/k) mark_zero_pair(m,k);
    }

    uint64_t Plim=Nglob/19;
    uint64_t sq=(uint64_t)sqrt((double)Plim)+1;
    uint8_t *small=calloc(sq+1,1);
    uint64_t *base=malloc((sq+1)*sizeof(uint64_t)); size_t nb=0;
    for(uint64_t i=2;i<=sq;i++) if(!small[i]){
        base[nb++]=i;
        if(i*i<=sq) for(uint64_t j=i*i;j<=sq;j+=i) small[j]=1;
    }
    const uint64_t SEG=1<<20;
    uint8_t *seg=malloc(SEG/2);
    uint64_t primes_seen=0;
    if(Plim>=2){process_prime(2);primes_seen++;}
    for(uint64_t lo=3;lo<=Plim;lo+=SEG){
        uint64_t hi=lo+SEG-1; if(hi>Plim) hi=Plim;
        uint64_t cnt=(hi-lo)/2+1;
        memset(seg,0,cnt);
        for(size_t i=0;i<nb;i++){
            uint64_t p=base[i]; if(p==2) continue;
            __uint128_t pp=(__uint128_t)p*p;
            if(pp>hi) break;
            uint64_t start;
            if(pp>=lo) start=(uint64_t)pp;
            else{
                uint64_t r=lo%p;
                start=lo+((p-r)%p);
                if((start&1)==0) start+=p;
            }
            for(uint64_t j=start;j<=hi;j+=2*p) seg[(j-lo)/2]=1;
        }
        for(uint64_t i=0;i<cnt;i++) if(!seg[i]){
            uint64_t p=lo+2*i;
            if(p<=Plim){process_prime(p);primes_seen++;}
        }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double sieve_sec=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9;

    qsort(ivals,niv,sizeof(Interval),cmp_iv);
    // merge bad intervals; walk good complement in [1,N]
    FILE *fi=NULL;
    if(iout){fi=fopen(iout,"w"); if(!fi){perror("intervals out");return 1;}}
    uint64_t good=0,good_intervals=0,last_good=0;
    uint64_t longest_good_len=0,longest_good_lo=0,longest_good_hi=0;
    uint64_t longest_bad_len=0,longest_bad_lo=0,longest_bad_hi=0;
    uint64_t cursor=1; // first not-yet-classified n
    // powers of ten counts recorded as we pass them: store good intervals first pass in arrays
    // (good interval count is small); simpler: collect good intervals
    Interval *giv=NULL; size_t ngiv=0,capg=0;
    size_t idx=0;
    while(idx<niv){
        uint64_t lo=ivals[idx].lo, hi=ivals[idx].hi;
        idx++;
        while(idx<niv && ivals[idx].lo<=hi){ if(ivals[idx].hi>hi) hi=ivals[idx].hi; idx++; }
        if(lo>cursor){
            uint64_t glo=cursor,ghi=lo-1;
            if(ngiv==capg){capg=capg?capg*2:1024; giv=realloc(giv,capg*sizeof(Interval));}
            giv[ngiv].lo=glo; giv[ngiv].hi=ghi+1; ngiv++;
        }
        uint64_t blen=hi-lo;
        if(blen>longest_bad_len){longest_bad_len=blen;longest_bad_lo=lo;longest_bad_hi=hi-1;}
        if(hi>cursor) cursor=hi;
    }
    if(cursor<=Nglob){
        if(ngiv==capg){capg=capg?capg*2:1024; giv=realloc(giv,capg*sizeof(Interval));}
        giv[ngiv].lo=cursor; giv[ngiv].hi=Nglob+1; ngiv++;
    }
    for(size_t i=0;i<ngiv;i++){
        uint64_t len=giv[i].hi-giv[i].lo;
        good+=len; good_intervals++; last_good=giv[i].hi-1;
        if(len>longest_good_len){longest_good_len=len;longest_good_lo=giv[i].lo;longest_good_hi=giv[i].hi-1;}
        if(fi) fprintf(fi,"%llu %llu\n",(unsigned long long)giv[i].lo,(unsigned long long)(giv[i].hi-1));
    }
    if(fi) fclose(fi);
    // G at powers of ten
    for(uint64_t x=10;x<=Nglob;){
        uint64_t g=0;
        for(size_t i=0;i<ngiv && giv[i].lo<=x;i++){
            uint64_t hi=giv[i].hi-1; if(hi>x) hi=x;
            g+=hi-giv[i].lo+1;
        }
        fprintf(stderr,"G(%llu)=%llu\n",(unsigned long long)x,(unsigned long long)g);
        if(x>Nglob/10) break;
        x*=10;
    }
    if(write_mask){
        // byte mask bad[0..N], bad[0]=1, streamed from good intervals
        uint8_t buf[1<<16]; size_t bp=0;
        size_t gi=0;
        for(uint64_t n=0;n<=Nglob;n++){
            while(gi<ngiv && n>=giv[gi].hi) gi++;
            int bad=!(gi<ngiv && n>=giv[gi].lo && n<giv[gi].hi);
            buf[bp++]=(uint8_t)bad;
            if(bp==sizeof buf){fwrite(buf,1,bp,stdout);bp=0;}
        }
        if(bp) fwrite(buf,1,bp,stdout);
        fflush(stdout);
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double total_sec=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9;
    FILE *out=write_mask?stderr:stdout;
    fprintf(out,"N=%llu\n",(unsigned long long)Nglob);
    fprintf(out,"primes_scanned_k_ge_19=%llu\n",(unsigned long long)primes_seen);
    fprintf(out,"zero_pairs=%llu\n",(unsigned long long)zero_pairs);
    fprintf(out,"bad_intervals_before_merge=%llu\n",(unsigned long long)niv);
    fprintf(out,"G(N)=%llu\n",(unsigned long long)good);
    fprintf(out,"good_intervals=%llu\n",(unsigned long long)good_intervals);
    fprintf(out,"longest_good=[%llu,%llu] length=%llu\n",(unsigned long long)longest_good_lo,(unsigned long long)longest_good_hi,(unsigned long long)longest_good_len);
    fprintf(out,"longest_bad_within=[%llu,%llu] length=%llu\n",(unsigned long long)longest_bad_lo,(unsigned long long)longest_bad_hi,(unsigned long long)longest_bad_len);
    fprintf(out,"last_good=%llu\n",(unsigned long long)last_good);
    fprintf(out,"sieve_seconds=%.3f total_seconds=%.3f\n",sieve_sec,total_sec);
    return 0;
}
