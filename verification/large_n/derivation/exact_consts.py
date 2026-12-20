# Exact (rational) constants with rigorous remainders.  Output: consts.json
import math
from fractions import Fraction as F
from sympy.functions.combinatorial.numbers import stirling
from io_json import load_json, save_json, load_C, q_to_str
def ceilq(x,den=10**12): return F(-((-x.numerator*den)//x.denominator),den)
def Kbar_poly(C,amax,bmax,Pmax,Qmax):
    return {j:sum(abs(F(str(v)))*amax**ia*bmax**ib*Pmax**ip*Qmax**iq for (ia,ib,ip,iq),v in dd.items()) for j,dd in C.items()}
def ev(Kb,s): return sum(c*s**j for j,c in Kb.items())
def tailT(Kb,m,S1=300):
    # T(m)=sum_{s>m}(s+1)2^{-s-2}(Kb(s)+1), exact up to S1, remainder by ratio bound
    d=max(Kb); fin=sum(F(s+1,2**(s+2))*(ev(Kb,s)+1) for s in range(m+1,S1+1))
    s=S1+1; term=F(s+1,2**(s+2))*(ev(Kb,s)+1)
    r=F(s+2,2*(s+1))*F(s+1,s)**d          # sup of term ratio for s>=S1+1
    assert r<1
    return fin+term/(1-r)
def ratio_sup(Kb,s):   # sup_{s'>=s} of term ratio (decreasing in s')
    d=max(Kb); return F(s+2,2*(s+1))*F(s+1,s)**d
out={}
# ---- LEFT: a<=1/98, b<=1/67, P<=1, Q<=1/2 ; m=floor(n/6)>=33 ; n<=6(m+1)
CL=load_C(load_json('leftC.json'))
KL=Kbar_poly(CL,F(1,98),F(1,67),F(1),F(1,2))
TL=tailT(KL,33); rL=ratio_sup(KL,34)
g33=F(34*6,201)**3            # g(m)=rL^(m-33)*(6(m+1)/201)^3 ; g(33)
assert rL*F(35,34)**3<1      # g decreasing for m>=33
out['tauL']=ceilq(F(101,100)*4*TL*g33)
print('LEFT: T(33)=%.4e rL=%.4f g33=%.4f tauL=%.4e'%(TL,rL,g33,out['tauL']))
# ---- RIGHT: a<=1/101, b<=1/65 ; m=floor(0.15 n)>=30 ; n<=(m+1)/0.15
CR=load_C(load_json('rightC.json')['C'])
KR=Kbar_poly(CR,F(1,101),F(1,65),F(1),F(1,2))
TR=tailT(KR,30); rR=ratio_sup(KR,31)
g30=(F(31)/F(3015,100))**3
assert rR*F(32,31)**3<1
out['tauR']=ceilq(F(101,100)*4*TR*g30)
print('RIGHT: T(30)=%.4e rR=%.4f g30=%.4f tauR=%.4e'%(TR,rR,g30,out['tauR']))
# ---- quartic series tails Tj, exact: T_j = E_NB(2,1/2)[s^j (1+x)^s] - sum_{m<=m0} x^m/m! A_j(m)
x=F(15605,100000)
assert F(145,1000)**2/2*F(115605,100000) <= F(122,10000)   # X(P) coefficient check (e^0.145<=1.15605)
m0=15
def A(j,mm):
    return sum(int(stirling(j,i))*math.comb(i,l)*math.comb(mm,l)*math.factorial(l)*math.factorial(i+mm-l+1)
               for i in range(j+1) for l in range(min(i,mm)+1))
def Efull(j,S1=400):
    fin=sum(F((s+1)*s**j,2**(s+2))*(1+x)**s for s in range(0,S1+1))
    s=S1+1; term=F((s+1)*s**j,2**(s+2))*(1+x)**s
    r=(1+x)/2*F(s+2,s+1)*F(s+1,s)**j; assert r<1
    return fin+term/(1-r)
Tj={}
for j in range(0,21):
    tr=sum(x**mm/math.factorial(mm)*A(j,mm) for mm in range(m0+1))
    Tj[j]=ceilq(Efull(j)-tr,10**9)
    assert Tj[j]>=0
print('Tj (j=0,8,16,20):',[float(Tj[j]) for j in (0,8,16,20)])
save_json('consts.json',{'tauL':q_to_str(out['tauL']),'tauR':q_to_str(out['tauR']),'Tj':{str(j):q_to_str(v) for j,v in Tj.items()},'m0':m0})
