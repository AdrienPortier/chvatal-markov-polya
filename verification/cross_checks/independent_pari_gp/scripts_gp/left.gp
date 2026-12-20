\r cert.gp
\r K.gp
t0=getabstime(); Im=poldegree(KL,s);
M=Es(KL,Im); print("Es ok ",getabstime()-t0);
[M,dPQ]=homPQ(M); print("PQ ok dPQ=",dPQ," ",getabstime()-t0);
Dk=(2+y)-3*nu*(1+y)*(1+tt); Dkp=(1+2*y)+3*nu*(1+y)*tt;
[N,dA,dB]=homAB(M,Dk,Dkp); print("AB ok dA=",dA," dB=",dB," ",getabstime()-t0);
Den=(1+y)^dPQ*prod(t=0,Im-1,Dk+3*nu*(1+y)*(1+(1+t)*y))*Dk^(dA-Im)*Dkp^dB;
FL=N-tauL*(201*nu)^3*Den;
print("coef nu^0 nul: ",polcoef(FL,0,nu)==0,"  coef nu^1 nul: ",polcoef(FL,1,nu)==0);
G=subst(FL/nu^2,nu,u/201); print("G degres (u,y,t) = ",[poldegree(G,u),poldegree(G,y),poldegree(G,tt)]," ",getabstime()-t0);
system("rm -f GL.bin"); writebin("GL.bin",G);
B=bern3(G); print("LEFT: min Bernstein = ",B[1]*1.," ; nb <=0 : ",B[2]," degres ",B[3]," temps ms ",getabstime()-t0);
