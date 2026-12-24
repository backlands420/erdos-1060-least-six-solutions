import sys
import gmpy2, random
from math import gcd
def rho(n):
    if n%2==0: return 2
    while True:
        c=random.randrange(1,n); y=random.randrange(n); g=1; m=128; r=1; q=1
        while g==1:
            x=y
            for _ in range(r): y=(y*y+c)%n
            k=0
            while k<r and g==1:
                ys=y
                for _ in range(min(m,r-k)): y=(y*y+c)%n; q=q*abs(x-y)%n
                g=gcd(q,n); k+=m
            r*=2
        if g==n:
            g=1
            while g==1: ys=(ys*ys+c)%n; g=gcd(abs(x-ys),n)
        if g!=n: return g
def factorint(n,F=None):
    F={} if F is None else F
    for p in (2,3,5,7,11,13):
        while n%p==0: F[p]=F.get(p,0)+1; n//=p
    st=[n] if n>1 else []
    while st:
        m=st.pop()
        if gmpy2.is_prime(m,50): F[m]=F.get(m,0)+1; continue
        d=rho(m); st+= [d, m//d]
    return F
from math import isqrt
def fib(n):
    F=sorted(factorint(n).items()); out=[]
    def rec(i,d,s):
        if d*d>n: return
        if i==len(F):
            if d*s==n: out.append(d)
            return
        p,e=F[i]; pe=1; sp=1
        for a in range(e+1):
            if (d*pe)**2>n: break
            rec(i+1,d*pe,s*sp); pe*=p; sp+=pe
    rec(0,1,1); return sorted(out)
bad=0; from collections import Counter; H=Counter()
for line in open(sys.argv[1]):
    if not line.startswith('CAND'): continue
    t=line.split(); n=int(t[4]); f=int(t[8]); ks=list(map(int,line.split(':')[1].split()))
    fb=fib(n); H[len(fb)]+=1
    if fb!=ks or len(fb)!=f: bad+=1; print("MISMATCH",n,fb,ks)
print("checked",sum(H.values()),"hist",dict(H),"bad",bad)
