# Compares three rules with the exact minimizer of P(X_m <= m) for sampling without replacement, N <= 260.
from fractions import Fraction as F
from math import comb,gcd,floor
tot=b1=b2=near=0;L=[]
for N in range(4,261):
    for n in range(1,(N-1)//2+1):
        g=gcd(N,n)
        if g<2: continue
        d=N//g;a=n//g;tot+=1
        # only the two neighbours of tau matter, plus endpoints for safety
        t=F(2*N-n,3*d);lo=max(0,floor(t)-1);hi=min(g,floor(t)+2)
        v={j:sum(comb(j*d,k)*comb(N-j*d,n-k) for k in range(j*a+1)) for j in range(lo,hi+1)}
        m=min(v.values());J=[j for j in v if v[j]==m]
        f=F(n,N);x=t+F(1,2)-F(N-2*n,15*a*(N-n))
        r=floor(x);r2=floor(x-3*(1-2*f)/(8*(2-f)*(1+f)*g));r0=floor(t+F(1,2))
        b1+=J!=[r];near+=J!=[r0]
        if J!=[r2]:b2+=1;L.append((N,n,g,J,r2))
print(tot,'nearest integer fails',near,'rule fails',b1,'refined fails',b2,L[:12])
