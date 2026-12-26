/* gen213.c  d M C : all ordered pairs (a,b), 1<=a,b<=M, b>=1, with |a-b| < d, a+b > d and
   core((u-d)(u+d)) = core(C (d-v)(d+v)), u=a+b, v=|a-b|  (independent implementation).
   Math: g = gcd(u-d,u+d) | 2d; u-d = g*al, u+d = g*be, coprime, be-al = h = 2d/g; al*be = k*t^2 with k squarefree
   => al = c1*x^2, be = c2*y^2, c1*c2 = k.  For each k (from the v side), each divisor g of 2d and each split k=c1*c2,
   loop over x (if c1 >= c2) or over y (otherwise), test the other side for a perfect square with integer sqrt. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 isqrt64(u64 n){ u64 r=0, bit=1ULL<<62; while(bit>n) bit>>=2; while(bit){ if(n>=r+bit){ n-=r+bit; r=(r>>1)+bit;} else r>>=1; bit>>=2;} return r; }
static u64 sqfree_part(u64 n, u64 *pr, int *np){ /* squarefree kernel of n by trial division (n < 1e12) */
  u64 k=1; *np=0; for(u64 p=2;p*p<=n;p++){ int e=0; while(n%p==0){n/=p;e++;} if(e&1){k*=p; pr[(*np)++]=p;} }
  if(n>1){k*=n; pr[(*np)++]=n;} return k; }
typedef struct { u64 k; int np; u64 pr[16]; int nv; u64 *v; } KE;
static int cmpk(const void*a,const void*b){ u64 x=((KE*)a)->k, y=((KE*)b)->k; return x<y?-1:x>y; }
int main(int argc,char**argv){
  u64 d=strtoull(argv[1],0,10), M=strtoull(argv[2],0,10), C=strtoull(argv[3],0,10); u64 U=2*M;
  /* k for every v in [0,d-1] */
  KE *T=calloc(d,sizeof(KE)); u64 pr[16]; int np;
  for(u64 v=0; v<d; v++){ u128 n=(u128)C*(d-v)*(d+v); /* < 2e3 * 4.5e9 fits u64 */ T[v].k=sqfree_part((u64)n,pr,&np); T[v].np=np; memcpy(T[v].pr,pr,sizeof pr); T[v].nv=1; T[v].v=malloc(sizeof(u64)); T[v].v[0]=v; }
  qsort(T,d,sizeof(KE),cmpk);
  int nk=0; for(u64 i=0;i<d;i++){ if(nk && T[nk-1].k==T[i].k){ KE*e=&T[nk-1]; e->v=realloc(e->v,(e->nv+1)*sizeof(u64)); e->v[e->nv++]=T[i].v[0]; } else T[nk++]=T[i]; }
  u64 G[256]; int ng=0; for(u64 g=1; g<=2*d; g++) if((2*d)%g==0) G[ng++]=g;
  fprintf(stderr,"k values %d, divisors %d\n",nk,ng);
  u64 total=0;
  #pragma omp parallel for schedule(dynamic,8) reduction(+:total)
  for(int i=0;i<nk;i++){
    KE*e=&T[i]; u64 cap=1024, n=0; u64 *us=malloc(cap*sizeof(u64));
    for(int s=0;s<(1<<e->np);s++){ u64 c1=1; for(int j=0;j<e->np;j++) if(s>>j&1) c1*=e->pr[j]; u64 c2=e->k/c1;
      for(int gi=0;gi<ng;gi++){ u64 g=G[gi], h=2*d/g;
        if(c1>=c2){ /* u = d + g c1 x^2 <= U */
          if((u128)g*c1 > U-d) continue; u64 X=isqrt64((U-d)/(g*c1));
          for(u64 x=1;x<=X;x++){ u64 be=c1*x*x+h; if(be%c2) continue; u64 y2=be/c2, y=isqrt64(y2); if(y*y!=y2) continue;
            if(n==cap){cap*=2; us=realloc(us,cap*sizeof(u64));} us[n++]=d+g*c1*x*x; }
        } else { /* u = g c2 y^2 - d */
          if((u128)g*c2 > U+d) continue; u64 Y=isqrt64((U+d)/(g*c2));
          for(u64 y=1;y<=Y;y++){ u64 be=c2*y*y; if(be<=h) continue; u64 al=be-h; if(al%c1) continue; u64 x2=al/c1, x=isqrt64(x2); if(x*x!=x2) continue;
            u64 u=g*c2*y*y-d; if(u<=d) continue; if(n==cap){cap*=2; us=realloc(us,cap*sizeof(u64));} us[n++]=u; }
        } } }
    /* exact re-check and emit */
    for(u64 j=0;j<n;j++){ u64 u=us[j]; int dup=0; for(u64 q=0;q<j;q++) if(us[q]==u){dup=1;break;} if(dup) continue;
      u128 N=(u128)(u-d)*(u+d); if(N%e->k){fprintf(stderr,"BUG k\n");exit(1);} u128 q=N/e->k; u64 r=(u64)__builtin_sqrtl((long double)q); while((u128)r*r>q) r--; while((u128)(r+1)*(r+1)<=q) r++; if((u128)r*r!=q){fprintf(stderr,"BUG sq\n");exit(1);}
      for(int t=0;t<e->nv;t++){ u64 v=e->v[t]; if((u+v)&1) continue; u64 a=(u+v)/2, b=(u-v)/2; if(b<1||a>M) continue;
        #pragma omp critical
        { printf("%llu %llu\n",a,b); if(v) printf("%llu %llu\n",b,a); }
        total+= v?2:1; } }
    free(us);
  }
  fprintf(stderr,"pairs %llu\n",total);
}
