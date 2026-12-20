import sympy as sp, time, flint
from io_json import save_json, dump_C
from sympy.functions.combinatorial.numbers import stirling
t0=time.time()
s,l,r,m,a,b,P,Q,eta=sp.symbols('s l r m a b P Q eta')
rho=sp.Rational(1,2); rhop=sp.Rational(11,20)
_ps={}
def PS(j):
    if j not in _ps: _ps[j]=sp.summation(r**j,(r,0,m-1))
    return _ps[j]
def psum(expr,lo,hi):
    Pp=sp.Poly(sp.expand(expr),r); out=0
    for (j,),c in Pp.terms(): out+=c*(PS(j).subs(m,hi)-PS(j).subs(m,lo))
    return sp.expand(out)
x=r*a; y=r*b; A=(P*r-Q)*a; B=P*r*b
c3=sp.Rational(sp.ceiling((((1+rhop+rhop**2+rhop**3/(1-rhop))**2-1-2*rhop)/rhop**2)*1000),1000)
c4=sp.Rational(sp.ceiling((((1-rho)**-3-1)/rho)*1000),1000)
print('c3,c4',c3,c4)
ell=A*(1+x+x**2+x**3) - A**2*(1+2*x+c3*x**2)/2 + A**3/3 - A**4/(4*(1-rhop)**4)
mu=B*(1+y+y**2+y**3/(1-rho)) - B**2*(1+2*y)/2 + B**3*(1+c4*y)/3
w=psum(ell,l,s)-psum(mu,0,s-l)
W=sp.Poly(w,s,l,a,b,P,Q)
K=W+W**2*sp.Rational(1,2)+W**3*sp.Rational(1,6)
_ls={}
def lavg(j):
    if j not in _ls: _ls[j]=sp.Poly(sp.cancel(sp.summation(l**j,(l,0,s))/(s+1)),s)
    return _ls[j]
# collect E_l K as dict: sdeg -> dict of (ia,ib,ip,iq)->coeff
from collections import defaultdict
C=defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
for (i,j,ia,ib,ip,iq),c in K.terms():
    for (d,),cc in lavg(j).terms():
        C[i+d][(ia,ib,ip,iq)]+=c*cc

save_json('leftC.json',dump_C(C))
