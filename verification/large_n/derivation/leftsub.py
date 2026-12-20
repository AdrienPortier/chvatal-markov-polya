import flint, time
from io_json import load_json, save_json, load_mpoly_dict, dump_byj
from collections import defaultdict
t0=time.time()
d=load_json('leftF.json'); Fd=load_mpoly_dict(d['F'])
A=max(k[0] for k in Fd); B=max(k[1] for k in Fd)
ctx=flint.fmpq_mpoly_ctx.get(('n','e','t'),'lex'); nu,e,t=ctx.gens()
one=ctx.from_dict({(0,0,0):1})
G=defaultdict(dict)
for (i,j,k),c in Fd.items(): G[(i,j)][(0,k,0)]=c
an=3*nu*(1+e); Dk=(2+e)-3*nu*(1+e)*(1+t); Dkp=(1+2*e)+3*nu*(1+e)*t
pa=[one]; pk=[one]; pkp=[one]
for i in range(A+B+1): pa.append(pa[-1]*an)
for i in range(A+1): pk.append(pk[-1]*Dk)
for i in range(B+1): pkp.append(pkp[-1]*Dkp)
Num=ctx.from_dict({})
for (i,j),gd in G.items():
    Num+=ctx.from_dict(gd)*pa[i+j]*pk[A-i]*pkp[B-j]
print('Num terms',len(Num),'deg',Num.degrees(),time.time()-t0)
Nd=Num.to_dict()
byj=defaultdict(dict)
for (i,k,l),c in Nd.items(): byj[i][(k,l)]=c
print('nu-degrees present:',sorted(byj)[:5],'...',max(byj))
save_json('leftNum.json',{'byj':dump_byj(byj),'A':A,'B':B})
