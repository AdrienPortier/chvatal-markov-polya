import sympy as sp, time, flint, math
from io_json import load_json, save_json, load_C, dump_byj, str_to_fraction
from flint import fmpq
from sympy.functions.combinatorial.numbers import stirling
from collections import defaultdict
from fractions import Fraction as Fr
from bern3 import bern3
t0=time.time()
s,r,m,a,b,P,Q=sp.symbols('s r m a b P Q')
d=load_json('rightC.json'); C=load_C(d['C'])
rp,rh=sp.Rational(3,10),sp.Rational(31,50)
NU0=201
# ---------- tail constant tau_R at n>=201 ----------
amax,bmax,Pmax,Qmax=Fr(1,101),Fr(1,65),Fr(1),Fr(1,2)
Kbar={j:sum(abs(Fr(str(v)))*amax**ia*bmax**ib*Pmax**ip*Qmax**iq for (ia,ib,ip,iq),v in dd.items()) for j,dd in C.items()}
Kb=lambda s_: sum(c*s_**j for j,c in Kbar.items())
s0=30
tail=sum(Fr(s_+1,2**(s_+2))*(Kb(s_)+1) for s_ in range(s0+1,500))
tauR=Fr(404,100)*tail
print('tauR=%.3e'%float(tauR))
def T(mm): return sum(Fr(s_+1,2**(s_+2))*(Kb(s_)+1) for s_ in range(mm+1,500))
print('decay check',[round(float(((mm+1)/mm)**3*T(mm+1)/T(mm)),3) for mm in (30,31,32)])
CONS=load_json('consts.json'); tauR_Fr=str_to_fraction(CONS['tauR']); tauR_q=fmpq(tauR_Fr.numerator,tauR_Fr.denominator)
# ---------- main_R as F(a,b,e) ----------
ctx3=flint.fmpq_mpoly_ctx.get(('a','b','e'),'lex'); fa,fb,fe=ctx3.gens()
one3=ctx3.from_dict({(0,0,0):1})
def q(c): c=sp.Rational(c); return fmpq(int(c.p),int(c.q))
jmax=max(C); Imax=jmax
Dd=defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
for j in C:
    for i in range(j+1):
        S2=stirling(j,i)
        if S2:
            for key,c in C[j].items(): Dd[i][key]+=S2*c
Cmax=max(ip+iq for i in Dd for (ia,ib,ip,iq) in Dd[i])
opE=[one3]
for i in range(200): opE.append(opE[-1]*(1+fe))
F=ctx3.from_dict({})
for i in sorted(Dd):
    mf=one3
    for t in range(i): mf*=(1-t*fa)*(1+(1+t)*fe)
    for t in range(i,Imax): mf*=(1+fa*(1+(1+t)*fe))
    di=ctx3.from_dict({})
    for (ia,ib,ip,iq),c in Dd[i].items():
        if c!=0: di+=q(c)*fa**ia*fb**ib*fe**iq*opE[Cmax-ip-iq]
    F+=di*mf
print('F built',len(F),time.time()-t0,flush=True)
# ---------- quartic bound Q4 ----------
x=r*a; y=r*b; Aa=P*r*a; Bb=P*r*b
alb=Aa*x*(1+x/(1-rp)) + Aa**2*(1+x/(1-rp))**2/2
beb=Bb*y*(1+y/(1-rh)) + Bb**2*(1+y/(1-rh))**2/2
V2=sp.expand(sp.summation(sp.expand(alb+beb),(r,0,s-1)) + sp.Rational(51,100)*Q**2*a**2)
W1=P*s**2*(b/2-a/4)+Q*s*a
fpoly=sp.Poly(sp.expand((W1+V2)**4),s,a,b,P,Q)
m0=15
# X(P) >= e^{0.145P}-1 : X = P(0.145+0.0122P)
Xp=lambda Pv: Pv*(sp.Rational(145,1000)+sp.Rational(122,10000)*Pv)
fP=sp.Symbol('fP')
# Ebound_j(e,P) = sum_{mm<=m0} X^mm/mm! sum_{i,l} S2(j,i)C(i,l)C(mm,l) l! M_{i+mm-l}(e)  + Tj
jdeg=fpoly.degree(s)
Mlist=[one3]
for t in range(jdeg+m0+2): Mlist.append(Mlist[-1]*(1+(1+t)*fe))
ctx4=flint.fmpq_mpoly_ctx.get(('a','b','e','p'),'lex'); ga,gb,ge,gp=ctx4.gens()
def lift(p3):  # (a,b,e) -> ctx4
    return ctx4.from_dict({(k[0],k[1],k[2],0):v for k,v in p3.to_dict().items()})
Xq=gp*(fmpq(145,1000)+fmpq(122,10000)*gp)
Xpow=[ctx4.from_dict({(0,0,0,0):1})]
for mm in range(m0+1): Xpow.append(Xpow[-1]*Xq)
xmax=math.exp(0.145)-1
def Tj(j):
    # tail mm>m0 at worst e=1 (M_i=(i+1)!), X<=xmax
    tot=Fr(0)
    for mm in range(m0+1,m0+120):
        acc=0
        for i in range(j+1):
            S2=int(stirling(j,i))
            if S2==0: continue
            for l in range(min(i,mm)+1): acc+=S2*math.comb(i,l)*math.comb(mm,l)*math.factorial(l)*math.factorial(i+mm-l+1)
        tot+=Fr(15605,100000)**mm*Fr(acc,math.factorial(mm))
    return float(tot)*1.000001
Eb={}
for j in range(jdeg+1):
    tot=ctx4.from_dict({})
    for mm in range(m0+1):
        acc=ctx3.from_dict({})
        for i in range(j+1):
            S2=int(stirling(j,i))
            if S2==0: continue
            for l in range(min(i,mm)+1):
                acc+=Mlist[i+mm-l]*(S2*math.comb(i,l)*math.comb(mm,l)*math.factorial(l))
        tot+=lift(acc)*Xpow[mm]*fmpq(1,math.factorial(mm))
    tj=str_to_fraction(CONS['Tj'][str(j)]); tot+=ctx4.from_dict({(0,0,0,0):fmpq(tj.numerator,tj.denominator)})
    Eb[j]=tot
print('Eb built',time.time()-t0,flush=True)
# Q4num in ctx4 with P->p, Q->? : Q = 1-P ; later p=1/(1+e)
Q4=ctx4.from_dict({})
for (j,ia,ib,ip,iq),c in fpoly.terms():
    Q4+=q(c)*ga**ia*gb**ib*gp**ip*(1-gp)**iq*Eb[j]*fmpq(1,24)
# substitute p=1/(1+e): multiply by (1+e)^Pd
Pd=Q4.degrees()[3]
Q4d=defaultdict(lambda: fmpq(0))
from math import comb
for (ia,ib,ie,ip),c in Q4.to_dict().items():
    # p^ip*(1+e)^Pd = (1+e)^(Pd-ip)
    for t in range(Pd-ip+1): Q4d[(ia,ib,ie+t)]+=c*comb(Pd-ip,t)
Q4e=ctx3.from_dict(dict(Q4d))
print('Q4 built',len(Q4e),'Pd',Pd,time.time()-t0,flush=True)
den_mom=one3
for t in range(Imax): den_mom*=(1+fa*(1+(1+t)*fe))
TOT=F*opE[Pd]+Q4e*opE[Cmax]*den_mom
print('TOT',len(TOT),TOT.degrees(),time.time()-t0,flush=True)
# ---------- substitute right parametrization ----------
ctx=flint.fmpq_mpoly_ctx.get(('n','e','t'),'lex'); nu,e,t=ctx.gens(); one=ctx.from_dict({(0,0,0):1})
an=3*nu*(1+e); Dk=(2+e)+3*nu*(1+e)*t; Dkp=(1+2*e)-3*nu*(1+e)*(1+t)
Td=TOT.to_dict(); A=max(k[0] for k in Td); B=max(k[1] for k in Td)
G=defaultdict(dict)
for (i,j,k),c in Td.items(): G[(i,j)][(0,k,0)]=c
pa=[one]; pk=[one]; pkp=[one]
for i in range(A+B+1): pa.append(pa[-1]*an)
for i in range(A+1): pk.append(pk[-1]*Dk)
for i in range(B+1): pkp.append(pkp[-1]*Dkp)
Num=ctx.from_dict({})
for (i,j),gd in G.items(): Num+=ctx.from_dict(gd)*pa[i+j]*pk[A-i]*pkp[B-j]
# tail term: tauR*(201 nu)^3 * (1+e)^(Cmax+Pd) * prod(Dk+an c_t) * Dk^(A-Imax) * Dkp^B
Den=one
for i in range(Cmax+Pd): Den*=(1+e)
for tt in range(Imax): Den*=(Dk+an*(1+(1+tt)*e))
for i in range(A-Imax): Den*=Dk
for i in range(B): Den*=Dkp
Num+=Den*tauR_q*NU0**3*nu**3
print('Num',len(Num),Num.degrees(),time.time()-t0,flush=True)
byj=defaultdict(dict)
for (i,k,l),c in Num.to_dict().items(): byj[i][(k,l)]=-c      # certify -Num >= 0
print('nu-degrees',sorted(byj)[:3])
save_json('rightNum.json',{'byj':dump_byj(byj)})
mn,neg=bern3(dict(byj),fmpq(1,NU0))
print('RIGHT FINAL: min coeff',float(mn.p)/float(mn.q),'nonpositive',neg,time.time()-t0)
