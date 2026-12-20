import sympy as sp, time, flint, sys
from io_json import save_json, dump_C
from sympy.functions.combinatorial.numbers import stirling
from collections import defaultdict
t0=time.time()
s,l,r,m,a,b,P,Q=sp.symbols('s l r m a b P Q')
rhop=sp.Rational(3,10); rho=sp.Rational(31,50)   # s0=floor(0.3k): r/k<=0.3, r/k'<=0.62
_ps={}
def PS(j):
    if j not in _ps: _ps[j]=sp.summation(r**j,(r,0,m-1))
    return _ps[j]
def psum(expr,lo,hi):
    Pp=sp.Poly(sp.expand(expr),r); out=0
    for (j,),c in Pp.terms(): out+=c*(PS(j).subs(m,hi)-PS(j).subs(m,lo))
    return sp.expand(out)
x=r*a; y=r*b; A=(P*r-Q)*a; B=P*r*b
c4p=sp.Rational(sp.ceiling((((1-rhop)**-3-1)/rhop)*1000),1000)
c3=sp.Rational(sp.ceiling((((1+rho+rho**2+rho**3/(1-rho))**2-1-2*rho)/rho**2)*1000),1000)
print('c4p,c3',c4p,c3)
ellb=A*(1+x+x**2+x**3/(1-rhop)) - A**2*(1+2*x)/2 + A**3*(1+c4p*x)/3
mul=B*(1+y+y**2+y**3) - B**2*(1+2*y+c3*y**2)/2 + B**3/3 - B**4/(4*(1-rho)**4)
wb=psum(ellb,l,s)-psum(mul,0,s-l)
W=sp.Poly(wb,s,l,a,b,P,Q)
K=W+W**2*sp.Rational(1,2)+W**3*sp.Rational(1,6)
_ls={}
def lavg(j):
    if j not in _ls: _ls[j]=sp.Poly(sp.cancel(sp.summation(l**j,(l,0,s))/(s+1)),s)
    return _ls[j]
C=defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
for (i,j,ia,ib,ip,iq),c in K.terms():
    for (d,),cc in lavg(j).terms(): C[i+d][(ia,ib,ip,iq)]+=c*cc
# V(s): abs-coefficient bound of w-bar - w1
def abspoly(expr):
    Pp=sp.Poly(sp.expand(expr),r,a,b,P,Q); return sum(abs(c)*r**i*a**ia*b**ib*P**ip*Q**iq for (i,ia,ib,ip,iq),c in Pp.terms())
V=psum(abspoly(ellb-A)+abspoly(mul-B),0,s)
W1=P*s**2*(b/2-a/4)+Q*s*a
save_json('rightC.json',{'C':dump_C(C),'V':str(V),'W1':str(W1),'rhop':str(rhop),'rho':str(rho)})
print('done',time.time()-t0)
# gamma at worst params n=201 right: k>=101 (a<=1/101), k'>=65 (b<=1/65), s0=floor(0.3k) ; s0*a<=0.3
Vs=sp.Poly(V,s)
