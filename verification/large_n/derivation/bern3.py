import pickle, sys, time, flint
from flint import fmpq
from math import comb
def bern1(vec,d):
    # power coeffs c_i (i<=d) -> bernstein b_p = sum_i c_i C(p,i)/C(d,i)
    return [sum((vec[i]*fmpq(comb(p,i),comb(d,i)) for i in range(p+1) if vec[i]!=0),fmpq(0)) for p in range(d+1)]
def bern3(D,nu0):
    # D: j -> {(k,l):c}, poly sum_j (nu0 u)^(j-2) N_j(e,t)
    js=sorted(D); du=max(js)-2
    de=max(k for j in js for (k,l) in D[j]); dt=max(l for j in js for (k,l) in D[j])
    # array c[u][e][t]
    t0=time.time()
    arr={}
    for j in js:
        f=fmpq(nu0)**(j-2) if j>2 else fmpq(1)
        for (k,l),c in D[j].items(): arr[(j-2,k,l)]=fmpq(c)*f
    # transform along t
    A1={}
    keys={}
    for (u,k,l),c in arr.items(): keys.setdefault((u,k),[fmpq(0)]*(dt+1))[l]=c
    for key,vec in keys.items(): A1[key]=bern1(vec,dt)
    print('t done',time.time()-t0,flush=True)
    # along e
    A2={}
    byu={}
    for (u,k),vec in A1.items(): byu.setdefault(u,{})[k]=vec
    for u,dk in byu.items():
        for q in range(dt+1):
            vec=[dk[k][q] if k in dk else fmpq(0) for k in range(de+1)]
            bv=bern1(vec,de)
            for p in range(de+1): A2[(u,p,q)]=bv[p]
    print('e done',time.time()-t0,flush=True)
    mn=None; neg=0
    for p in range(de+1):
        for q in range(dt+1):
            vec=[A2.get((u,p,q),fmpq(0)) for u in range(du+1)]
            bv=bern1(vec,du)
            for v in bv:
                if mn is None or v<mn: mn=v
                if v<=0: neg+=1
    print('u done',time.time()-t0)
    return mn,neg
if __name__=='__main__':
    D=pickle.load(open(sys.argv[1],'rb'))['byj']; nu0=fmpq(1,int(sys.argv[2]))
    mn,neg=bern3(D,nu0)
    print('min bernstein coeff:',float(mn.p)/float(mn.q),' nonpositive count:',neg)
