/* sieve.c  d C M U0 U1 : reviewer's own segmented core sieve.
   For every u in [U0,U1) (u > d), compute k = core((u-d)(u+d)) exactly by trial division with all primes
   up to sqrt(U1+d) (segmented), compare with the set { core(C(d-v)(d+v)) : 0<=v<d } and print every ordered
   pair (a,b), a=(u+v)/2, b=(u-v)/2, with 1<=b, a<=M and k(v)=k.  Single-threaded. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef uint32_t u32;
static u64 isqrt_(u64 n){ u64 r=0, b=1ULL<<62; while(b>n) b>>=2; while(b){ if(n>=r+b){n-=r+b; r=(r>>1)+b;} else r>>=1; b>>=2;} return r; }
static u64 core_small(u64 n){ u64 k=1; for(u64 p=2;p*p<=n;p++){int e=0; while(n%p==0){n/=p;e^=1;} if(e)k*=p;} return k*n; }
static u64 gcd(u64 a,u64 b){ while(b){u64 t=a%b;a=b;b=t;} return a; }
typedef struct { u64 k; u64 v; } KV;
static int cmp(const void*a,const void*b){ const KV*x=a,*y=b; if(x->k!=y->k) return x->k<y->k?-1:1; return x->v<y->v?-1:x->v>y->v; }
int main(int argc,char**argv){
  u64 d=strtoull(argv[1],0,10), C=strtoull(argv[2],0,10), M=strtoull(argv[3],0,10), U0=strtoull(argv[4],0,10), U1=strtoull(argv[5],0,10);
  if(U0<=d) U0=d+1;
  KV *T=malloc(d*sizeof(KV)); u64 maxk=0;
  for(u64 v=0;v<d;v++){ u64 k=core_small(C)*1; /* compute core of C(d-v)(d+v) via cores of parts */
    u64 a=core_small(C), b=core_small(d-v), c=core_small(d+v); u64 g=gcd(a,b); u128 ab=(u128)(a/g)*(b/g); /* core(ab) */
    u64 abk=(u64)ab; g=gcd(abk,c); k=(abk/g)*(c/g); T[v].k=k; T[v].v=v; if(k>maxk) maxk=k; }
  qsort(T,d,sizeof(KV),cmp);
  u64 P=isqrt_(U1+d)+1;
  unsigned char *cs=calloc(P+1,1); u64 np=0; for(u64 i=2;i<=P;i++) if(!cs[i]){ np++; for(u64 j=i*i;j<=P;j+=i) cs[j]=1; }
  u32 *pr=malloc(np*sizeof(u32)); np=0; for(u64 i=2;i<=P;i++) if(!cs[i]) pr[np++]=(u32)i; free(cs);
  const u64 W=1ULL<<24; u64 *r1=malloc(W*8),*c1=malloc(W*8),*r2=malloc(W*8),*c2=malloc(W*8);
  u64 hits=0, npairs=0;
  for(u64 base=U0; base<U1; base+=W){
    u64 n = (U1-base<W)? U1-base : W;
    for(u64 i=0;i<n;i++){ r1[i]=base+i-d; r2[i]=base+i+d; c1[i]=1; c2[i]=1; }
    for(u64 j=0;j<np;j++){ u64 p=pr[j];
      u64 s=(p-(base-d)%p)%p; for(u64 i=s;i<n;i+=p){ int e=0; do{ r1[i]/=p; e^=1; }while(r1[i]%p==0); if(e) c1[i]*=p; }
      s=(p-(base+d)%p)%p;     for(u64 i=s;i<n;i+=p){ int e=0; do{ r2[i]/=p; e^=1; }while(r2[i]%p==0); if(e) c2[i]*=p; }
    }
    for(u64 i=0;i<n;i++){ u64 u=base+i;
      /* remaining cofactor is 1 or a prime > P (since u+d < P^2) */
      u64 a=c1[i]*r1[i], b=c2[i]*r2[i];
      if((u128)(u-d)%a || (u+d)%b) { fprintf(stderr,"BUG\n"); return 1; }
      u64 g=gcd(a,b); u128 k=(u128)(a/g)*(b/g); if(k>maxk) continue;
      KV key={(u64)k,0}; /* lower bound */
      u64 lo=0,hi=d; while(lo<hi){ u64 m=(lo+hi)/2; if(T[m].k<(u64)k) lo=m+1; else hi=m; }
      for(u64 t=lo;t<d && T[t].k==(u64)k;t++){ u64 v=T[t].v; hits++; if((u+v)&1) continue; u64 A=(u+v)/2, B=(u-v)/2; if(B<1||A>M) continue;
        printf("%lu %lu\n",A,B); npairs++; if(v){ printf("%lu %lu\n",B,A); npairs++; } }
      (void)key;
    }
  }
  fprintf(stderr,"d=%lu U=[%lu,%lu) primes<=%lu: %lu  pairs %lu\n",d,U0,U1,P,np,npairs);
  return 0;
}
