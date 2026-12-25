#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c,char**v){ long X=atol(v[1]); uint8_t *g=malloc(10000000); fread(g,1,10000000,fopen("../out/good_small.bin","rb"));
 long cur=-1,curlo=0; for(long x=2;x<=X;x++){ int best=0,r=0; for(long n=x;n<=2*x;n++){ if(g[n]){r++; if(r>best)best=r;} else r=0; }
   if(best!=cur){ if(cur>=0) printf("%ld %ld %ld\n",curlo,x-1,cur); cur=best; curlo=x; } }
 printf("%ld %ld %ld\n",curlo,X,cur); return 0; }
