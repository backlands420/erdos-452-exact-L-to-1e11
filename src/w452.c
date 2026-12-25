// Erdos #452: find maximal runs of consecutive n with omega(n) > ln ln n.
// good(n) <=> omega(n) >= need(n): need=1 (2..15), 2 (16..1618), 3 (1619..528491311), 4 (528491312 .. 5.1e23)
// omega via segmented sieve: cnt[n] = #primes p<=sqrt(hi) dividing n, acc[n] = sum over p^k | n of floor(4 log2 p);
// cofactor >1 (a single prime > sqrt(hi)) iff floor(4 log2 n) - acc[n] >= GAP.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#define SEG (1<<20)
#define PAD 64
static int need(uint64_t n){ return n<=15?1: n<=1618?2: n<=528491311ULL?3:4; }
int main(int argc,char**argv){
  uint64_t lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10); int lmin=atoi(argv[3]);
  uint64_t a= lo>PAD+2? lo-PAD : 2, b=hi+PAD;
  uint64_t r=(uint64_t)sqrtl((long double)b); while(r*r>b) r--; while((r+1)*(r+1)<=b) r++;
  char *cp=calloc(r+1,1); uint32_t *P=malloc(sizeof(uint32_t)*(r+1)); uint8_t *LG=malloc(r+1); int np=0;
  for(uint64_t i=2;i<=r;i++) if(!cp[i]){ P[np]=i; LG[np]=(uint8_t)floor(4*log2((double)i)); np++; for(uint64_t j=i*i;j<=r;j+=i) cp[j]=1; }
  uint8_t *cnt=malloc(SEG), *acc=malloc(SEG);
  // floor(4*log2 n) for integers: compute incrementally via threshold table
  uint64_t run_start=0, run_len=0; uint64_t hist[200]={0};
  int GAP;
  // derived: deficit <= Omega(n) <= 64; cofactor q > r >= 2^? ; require 4*log2(r) - 1 > 64+1
  // Omega(n) <= 41 for n < 2^42; need 4*log2(r)-1 > GAP > 41
  GAP = 42; if(4*log2((double)r)-1 <= GAP || b >= (1ULL<<42) || getenv("EXACT")) GAP=0;
  int Lc=0; uint64_t nb=1; // Lc = floor(4 log2 n) maintained incrementally; nb = least n with floor(4log2 n) > Lc
  #define ADV(n) while((n)>=nb){ Lc++; long double t=powl(2.0L,(Lc+1)/4.0L); nb=(uint64_t)ceill(t); if((long double)(nb-1)>=t) nb--; }
  { uint64_t n0=a; Lc=(int)floor(4*log2((double)n0))-1; if(Lc<0)Lc=0; long double t=powl(2.0L,(Lc+1)/4.0L); nb=(uint64_t)ceill(t); ADV(n0); }
  for(uint64_t s=a;s<=b;s+=SEG){
    uint64_t e=s+SEG-1; if(e>b) e=b; uint64_t len=e-s+1;
    memset(cnt,0,len); memset(acc,0,len);
    for(int i=0;i<np;i++){ uint64_t p=P[i]; if(p>e) break; uint8_t lg=LG[i];
      uint64_t j=(s+p-1)/p*p; for(;j<=e;j+=p){ cnt[j-s]++; acc[j-s]+=lg; }
      uint64_t q=p*p; while(q<=e){ uint64_t k=(s+q-1)/q*q; for(;k<=e;k+=q) acc[k-s]+=lg; if(q>e/p) break; q*=p; }
    }
    for(uint64_t i=0;i<len;i++){ uint64_t n=s+i; int w=cnt[i];
      if(GAP){ ADV(n); if(Lc-acc[i]>=GAP) w++; }
      else { // small range: exact cofactor by division
        uint64_t m=n; for(int t=0;t<np && (uint64_t)P[t]*P[t]<=m;t++){ if(m%P[t]==0){ while(m%P[t]==0) m/=P[t]; } } // recompute exactly
        int ww=0; m=n; for(int t=0;t<np && (uint64_t)P[t]*P[t]<=m;t++) if(m%P[t]==0){ww++; while(m%P[t]==0)m/=P[t];} if(m>1) ww++; w=ww; }
      int g = n>=2 && w>=need(n);
      if(g){ if(!run_len) run_start=n; run_len++; }
      if(!g || n==b){ if(run_len){ if(run_start>=lo && run_start<=hi){ if(run_len>=PAD){fprintf(stderr,"run too long\n");return 1;} hist[run_len]++; if((int)run_len>=lmin) printf("R %llu %llu\n",(unsigned long long)run_start,(unsigned long long)run_len);} run_len=0; } }
    }
  }
  for(int i=1;i<200;i++) if(hist[i]) printf("H %d %llu\n",i,(unsigned long long)hist[i]);
  return 0;
}
