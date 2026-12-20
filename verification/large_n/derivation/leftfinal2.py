import flint
from flint import fmpq
from collections import defaultdict
from bern3 import bern3
from io_json import load_json, save_json, load_byj, dump_byj, str_to_fraction
d=load_json('leftNum.json'); A,B=d['A'],d['B']
Fd=load_json('leftF.json'); Cmax=Fd['Cmax']; Imax=Fd['Imax']
ctx=flint.fmpq_mpoly_ctx.get(('n','e','t'),'lex'); nu,e,t=ctx.gens()
one=ctx.from_dict({(0,0,0):1})
an=3*nu*(1+e); Dk=(2+e)-3*nu*(1+e)*(1+t); Dkp=(1+2*e)+3*nu*(1+e)*t
Den=one
for i in range(A-15): Den*=Dk
for i in range(B): Den*=Dkp
for i in range(Cmax): Den*=(1+e)
for tt in range(Imax): Den*=(Dk+an*(1+(1+tt)*e))
K=str_to_fraction(load_json('consts.json')['tauL']); tau0=fmpq(K.numerator,K.denominator)
corr=Den*tau0*201**3*nu**3
cd=corr.to_dict()
byj=load_byj(d['byj'])
for (i,k,l),c in cd.items():
    byj.setdefault(i,{}); byj[i][(k,l)]=byj[i].get((k,l),0)-c
save_json('leftNum_final.json',{'byj':dump_byj(byj)})
mn,neg=bern3(byj,fmpq(1,201))
print('LEFT FINAL: min coeff',float(mn.p)/float(mn.q),'nonpositive',neg)
