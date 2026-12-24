// Census for Erdos #1060: all n <= X with at least 5 non-squarefree k such that k*sigma(k) = n.
// Window [L,U) of h-values; k in [sqrt(L/6), sqrt(U)] (Robin: sigma(k)/k < 6 for 3<=k<=1e11).
// Stores h mod 2^64 for non-squarefree k with L<=h<U, sorts, reports runs of length >=5.
// usage: ./c1060 X P i0 i1 cap   (X decimal, windows i in [i0,i1) of P)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <vector>
#include <atomic>
#include <omp.h>
#include <functional>
typedef unsigned __int128 u128;
static u128 parse(const char*s){u128 x=0; while(*s) x=x*10+(*s++-'0'); return x;}
static void pr128(char*b,u128 x){char t[50];int n=0; if(!x)t[n++]='0'; while(x){t[n++]='0'+(int)(x%10);x/=10;} for(int i=0;i<n;i++)b[i]=t[n-1-i]; b[n]=0;}
static uint64_t isqrt128(u128 x){ uint64_t r=(uint64_t)sqrtl((long double)x); while((u128)r*r>x) r--; while((u128)(r+1)*(r+1)<=x) r++; return r;}
static std::vector<uint64_t> pr, pinv, plim;
static void primes(uint64_t L){ std::vector<char> s(L+1,0); for(uint64_t i=2;i<=L;i++) if(!s[i]){ pr.push_back(i); for(uint64_t j=i*i;j<=L;j+=i) s[j]=1; }
 for(uint64_t p:pr){ uint64_t x=p; if(p==2){pinv.push_back(0);plim.push_back(0);continue;} for(int t=0;t<6;t++) x*=2-p*x; pinv.push_back(x); plim.push_back(UINT64_MAX/p);} }
#define SEG (1<<16)
struct __attribute__((packed)) Rec { uint64_t h; uint32_t k; };
static bool operator<(const Rec&a,const Rec&b){return a.h<b.h;}
// sigma and squarefree-ness of k by trial division
static uint64_t sig_td(uint64_t k, int*nsf, std::vector<std::pair<uint64_t,int>>*fac){ uint64_t s=1; *nsf=0; for(uint64_t p:pr){ if(p*p>k) break; if(k%p==0){ int e=0; uint64_t pe=1; while(k%p==0){k/=p;pe*=p;e++;} s*=(pe*p-1)/(p-1); if(e>=2)*nsf=1; if(fac) fac->push_back({p,e}); } } if(k>1){ s*=k+1; if(fac) fac->push_back({k,1}); } return s; }
static void addfac(std::vector<std::pair<uint64_t,int>>&F, uint64_t m){ for(uint64_t p:pr){ if(p*p>m) break; while(m%p==0){ m/=p; bool f=0; for(auto&q:F) if(q.first==p){q.second++;f=1;} if(!f)F.push_back({p,1}); } } if(m>1){ bool f=0; for(auto&q:F) if(q.first==m){q.second++;f=1;} if(!f)F.push_back({m,1}); } }
// count d | n with d*sigma(d) = n, given factorization of n
static void fiber(u128 n, std::vector<std::pair<uint64_t,int>>&F, std::vector<uint64_t>&out){
 std::sort(F.begin(),F.end()); int r=F.size(); std::vector<int> e(r,0);
 // enumerate divisors with running d and sigma; prune d^2 > n
 std::vector<u128> dd(r+1), ss(r+1); 
 std::function<void(int,u128,u128)> rec=[&](int i,u128 d,u128 s){ if(d*d>n) return; if(i==r){ if(d*s==n) out.push_back((uint64_t)d); return; }
  uint64_t p=F[i].first; u128 pe=1, sp=1; for(int a=0;a<=F[i].second;a++){ if(d*pe*d*pe>n) break; rec(i+1,d*pe,s*sp); pe*=p; sp+=pe; } };
 rec(0,1,1); }
int main(int argc,char**argv){
 u128 X=parse(argv[1]); int P=atoi(argv[2]), i0=atoi(argv[3]), i1=atoi(argv[4]); uint64_t cap=strtoull(argv[5],0,10);
 uint64_t K=isqrt128(X); primes(isqrt128((u128)K+1)+2);
 Rec *buf=(Rec*)malloc(sizeof(Rec)*cap); if(!buf){fprintf(stderr,"nomem\n");return 1;}
 char sb[64],sb2[64];
 for(int w=i0; w<i1; w++){
  long double fx=(long double)X;
  u128 L = (w==0)?0:(u128)(fx*((long double)w/P)*((long double)w/P));
  u128 U = (w==P-1)? X+1 : (u128)(fx*((long double)(w+1)/P)*((long double)(w+1)/P));
  uint64_t kmin = isqrt128(L/6); if(kmin>1) kmin--; if(kmin<1)kmin=1;
  uint64_t kmax = isqrt128(U); if(kmax>K) kmax=K;   // h(k)>=k^2+k > U-1 for k>sqrt(U)
  double t0=omp_get_wtime();
  std::atomic<uint64_t> cnt(0); std::atomic<int> over(0);
  uint64_t nseg=(kmax-kmin+1+SEG-1)/SEG;
  #pragma omp parallel
  { std::vector<uint64_t> rem(SEG), sig(SEG); std::vector<unsigned char> sq(SEG); Rec loc[4096]; int nl=0;
   #pragma omp for schedule(dynamic,8)
   for(uint64_t g=0; g<nseg; g++){ uint64_t lo=kmin+g*SEG, hi=lo+SEG; if(hi>kmax+1) hi=kmax+1; int n=hi-lo;
    for(int i=0;i<n;i++){ uint64_t k=lo+i; int t=__builtin_ctzll(k); rem[i]=k>>t; sig[i]=(2ULL<<t)-1; sq[i]=(t>=2);}
    for(size_t j=1;j<pr.size();j++){ uint64_t p=pr[j]; if(p*p>=hi) break; uint64_t iv=pinv[j], lm=plim[j];
     for(uint64_t m=(lo+p-1)/p*p; m<hi; m+=p){ int i=m-lo; uint64_t r=rem[i]*iv, pe=p; int e=1; while(r*iv<=lm){ r*=iv; pe*=p; e++; } rem[i]=r; sig[i]*=(pe*p-1)/(p-1); if(e>=2) sq[i]=1; } }
    for(int i=0;i<n;i++){ if(!sq[i]) continue; uint64_t s=sig[i]; if(rem[i]>1) s*=rem[i]+1; u128 h=(u128)(lo+i)*s;
     if(h>=L && h<U){ loc[nl].h=(uint64_t)h; loc[nl].k=(uint32_t)(lo+i); nl++; if(nl==4096){ uint64_t at=cnt.fetch_add(nl); if(at+nl<=cap) memcpy(buf+at,loc,sizeof(Rec)*nl); else over=1; nl=0; } } }
   }
   if(nl){ uint64_t at=cnt.fetch_add(nl); if(at+nl<=cap) memcpy(buf+at,loc,sizeof(Rec)*nl); else over=1; }
  }
  uint64_t N=cnt.load(); double t1=omp_get_wtime();
  pr128(sb,L); pr128(sb2,U);
  if(over){ printf("OVERFLOW w %d count %llu\n",w,(unsigned long long)N); fflush(stdout); return 2; }
  // MSD radix on top byte, then parallel sort per bucket
  uint64_t c[257]={0}; for(uint64_t i=0;i<N;i++) c[(buf[i].h>>56)+1]++; for(int b=0;b<256;b++) c[b+1]+=c[b];
  uint64_t st[256], nx[256]; for(int b=0;b<256;b++){st[b]=c[b]; nx[b]=c[b];}
  for(int b=0;b<256;b++){ while(nx[b]<c[b+1]){ Rec v=buf[nx[b]]; int d=v.h>>56; while(d!=b){ Rec t=buf[nx[d]]; buf[nx[d]++]=v; v=t; d=v.h>>56; } buf[nx[b]++]=v; } }
  #pragma omp parallel for schedule(dynamic,1)
  for(int b=0;b<256;b++) std::sort(buf+st[b], buf+c[b+1]);
  double t2=omp_get_wtime();
  uint64_t x1=0, s1=0, runs=0, cand=0; int maxrun=0, maxf=0; uint64_t hist[16]={0};
  for(uint64_t i=0;i<N;){ uint64_t j=i+1; while(j<N && buf[j].h==buf[i].h) j++; int r=j-i; hist[r<15?r:15]++; if(r>maxrun)maxrun=r;
   if(r>=5){ runs++;
    // recover full k and exact h for each record; group by exact h
    std::vector<std::pair<u128,uint64_t>> got;
    for(uint64_t t=i;t<j;t++){ uint64_t kl=buf[t].k; for(uint64_t k=kl; k<=kmax; k+=(1ULL<<32)){ if(k<kmin) continue; int ns; uint64_t sg=sig_td(k,&ns,0); u128 h=(u128)k*sg; if(ns && h>=L && h<U && (uint64_t)h==buf[t].h) got.push_back({h,k}); } }
    std::sort(got.begin(),got.end());
    for(size_t a=0;a<got.size();){ size_t b=a; while(b<got.size()&&got[b].first==got[a].first) b++;
     if(b-a>=5){ u128 n=got[a].first; std::vector<std::pair<uint64_t,int>> F; int ns; sig_td(got[a].second,&ns,&F); addfac(F,sig_td(got[a].second,&ns,0));
      std::vector<uint64_t> fib; fiber(n,F,fib); std::sort(fib.begin(),fib.end()); int fn=fib.size(); if(fn>maxf)maxf=fn; cand++;
      char sbn[64]; pr128(sbn,n); printf("CAND w %d n %s nsf %d f %d :",w,sbn,(int)(b-a),fn); for(auto d:fib) printf(" %llu",(unsigned long long)d); printf("\n");
      // consistency: every recovered k must be in the fiber
      for(size_t q=a;q<b;q++) if(!std::binary_search(fib.begin(),fib.end(),got[q].second)) printf("ERROR k %llu not in fiber\n",(unsigned long long)got[q].second);
     }
     a=b; }
   }
   i=j; }
  for(uint64_t i=0;i<N;i++){ x1^=buf[i].h*0x9E3779B97F4A7C15ULL; s1+=buf[i].h; }
  printf("WIN %d L %s U %s kmin %llu kmax %llu nsf %llu runs5 %llu cand %llu maxf %d maxrun %d xor %016llx sum %016llx t %.1f %.1f\n",w,sb,sb2,(unsigned long long)kmin,(unsigned long long)kmax,(unsigned long long)N,(unsigned long long)runs,(unsigned long long)cand,maxf,maxrun,(unsigned long long)x1,(unsigned long long)s1,t1-t0,t2-t1);
  printf("HIST %d",w); for(int r=1;r<16;r++) printf(" %llu",(unsigned long long)hist[r]); printf("\n"); fflush(stdout);
 }
 return 0;
}
