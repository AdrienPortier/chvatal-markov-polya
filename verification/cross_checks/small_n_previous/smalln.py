# Exhaustive exact check of conjecture K for n<=NMAX, all eta in (0,1] (theta>=1):
#  right: J(k)<1 for k=ceil(kappa); left: J(k)>1 for k=floor(kappa)-1, kappa=n(2+eta)/(3(1+eta)), k'=n-1-k
import sys, time
from flint import fmpq_poly, fmpq, fmpz
from math import comb, factorial
X=fmpq_poly([0,1])
def lin(c,d): return fmpq_poly([fmpq(c),fmpq(d)])
def ND(k,kp):
    # prefix products
    A=[fmpq_poly([1])]
    for i in range(k): A.append(A[-1]*lin(k,i))
    B=[fmpq_poly([1])]
    for i in range(kp): B.append(B[-1]*lin(kp,i+1))
    C=[fmpq_poly([1])]
    for i in range(k+kp): C.append(C[-1]*lin(1,i+1))
    N=fmpq_poly([0])
    for a in range(k+1):
        for c in range(kp+1):
            w=fmpq(comb(k,a)*comb(kp,c)*factorial(a)*factorial(c),factorial(a+c+1))
            N+=A[k-a]*B[kp-c]*C[a+c]*w
    D=fmpq_poly([1])
    for i in range(1,k+1): D*=lin(k+1,i)
    for i in range(1,kp+1): D*=lin(kp,i)
    return N,D
def positive_on(P,a,b,depth=0):
    # True if P>0 on [a,b] (exact Bernstein sign test with subdivision)
    if P(a)<=0 or P(b)<=0: return False
    Q=P(fmpq_poly([a,b-a]))           # t in [0,1]
    d=Q.degree()
    cs=[Q[i] for i in range(d+1)]
    # (1+s)^d Q(1/(1+s)) = sum cs[i] (1+s)^(d-i)
    R=fmpq_poly([0])
    for i in range(d+1):
        R+=fmpq_poly([1,1])**(d-i)*cs[i]
    if all(R[i]>=0 for i in range(d+1)): return True
    if depth>12: return False
    m=(a+b)/2
    return positive_on(P,a,m,depth+1) and positive_on(P,m,b,depth+1)
def eta_of(n,c):  # kappa=c
    return fmpq(2*n-3*c,3*c-n)
nmin=int(sys.argv[1]); nmax=int(sys.argv[2]); fails=[]; cnt=0; t0=time.time()
for n in range(nmin,nmax+1):
    for k in range(1,n-1):
        kp=n-1-k
        # right: kappa in (k-1,k]  -> eta in [eta(k), eta(k-1))
        lo=max(fmpq(0),eta_of(n,k)) if 3*k>n else None
        intervals=[]
        if 3*k>n and 2*n-3*k< 3*k-n or True:
            pass
        def clip(e1,e2):
            a=max(e1,fmpq(0)); b=min(e2,fmpq(1))
            return (a,b) if a<b or a==b else None
        # right side
        if 3*(k-1)>n:
            I=clip(eta_of(n,k) if 3*k>n else fmpq(10**9), eta_of(n,k-1))
        else: I=None
        if I and I[0]<=1 and I[1]>=0 and I[0]<=I[1]:
            N,D=ND(k,kp); a=I[0]
            cnt+=1
            if not positive_on(D-N,a,I[1]): fails.append(('R',n,k,I))
        # left side: kappa in [k+1,k+2) -> eta in (eta(k+2), eta(k+1)]
        if 3*(k+1)>n:
            e2=eta_of(n,k+1); e1=eta_of(n,k+2)
            I=clip(e1,e2)
            if I and I[0]<=I[1]:
                N,D=ND(k,kp); a=I[0]
                cnt+=1
                if not positive_on(N-D,a,I[1]): fails.append(('L',n,k,I))
    if n%10==0: print('n=',n,'checked',cnt,'fails',len(fails),'t=%.0f'%(time.time()-t0),flush=True)
print('DONE',nmin,nmax,'checked',cnt,'fails',fails)
