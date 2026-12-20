\r cert.gp
\r K.gp
t0=getabstime(); Im=poldegree(KR,s);
rho1=3/10; rho2=31/50;
\\ ---- borne quartique Q4 (section "quartic remainder"), A_r majore par P r a ----
{xa=r*aa; xb=r*bb; Ar=PP*r*aa; Br=PP*r*bb;
 V2=SumR(Ar*xa*(1+xa/(1-rho1))+Ar^2*(1+xa/(1-rho1))^2/2 + Br*xb*(1+xb/(1-rho2))+Br^2*(1+xb/(1-rho2))^2/2, s) + 51/100*QQ^2*aa^2;
 W1=PP*s^2*(bb/2-aa/4)+QQ*s*aa;
 f=(W1+V2)^4; df=poldegree(f,s);}
print("f deg s=",df," ",getabstime()-t0);
\\ base factorielle : d_i = sum_j c_j S(j,i)
dvec=vector(df+1,i,sum(j=i-1,df,polcoef(f,j,s)*stirling(j,i-1,2)));
x0=15605/100000; m0=15; Xp=PP*(145/1000+122/10000*PP);
Mf(p)=prod(t=0,p-1,1+(1+t)*y);
EbNB(i,m)=sum(l=0,min(i,m),binomial(i,l)*binomial(m,l)*l!*(i+m-l+1)!);
tailc(i)=(1+x0)^i*(i+1)!/(1-x0)^(i+2)-sum(m=0,m0,x0^m/m!*EbNB(i,m));
{Q4=sum(i=0,df, dvec[i+1]*( sum(m=0,m0, Xp^m/m!*sum(l=0,min(i-0,m),binomial(i,l)*binomial(m,l)*l!*Mf(i+m-l))) + tailc(i)))/24;}
print("Q4 ok ",getabstime()-t0, "  tail_0..2 >0: ",[tailc(0)>0,tailc(1)>0,tailc(2)>0]);
\\ ---- terme principal M+ ----
M=Es(KR,Im); [M,dPQ]=homPQ(M); [Q4h,dPQ2]=homPQ(Q4);
Dk=(2+y)+3*nu*(1+y)*tt; Dkp=(1+2*y)-3*nu*(1+y)*(1+tt);
[NM,dA,dB]=homAB(M,Dk,Dkp); [NQ,dA2,dB2]=homAB(Q4h,Dk,Dkp);
print("hom ok dPQ=",[dPQ,dPQ2]," dA=",[dA,dA2]," dB=",[dB,dB2]," ",getabstime()-t0);
e1=max(dPQ,dPQ2); e2=max(dA-Im,dA2); e3=max(dB,dB2);
PR=prod(t=0,Im-1,Dk+3*nu*(1+y)*(1+(1+t)*y));
Den=(1+y)^e1*PR*Dk^e2*Dkp^e3;
FR=-( NM*(1+y)^(e1-dPQ)*Dk^(e2-dA+Im)*Dkp^(e3-dB) + NQ*(1+y)^(e1-dPQ2)*PR*Dk^(e2-dA2)*Dkp^(e3-dB2) + tauR*(201*nu)^3*Den );
print("coef nu^0 nul: ",polcoef(FR,0,nu)==0,"  coef nu^1 nul: ",polcoef(FR,1,nu)==0," ",getabstime()-t0);
G=subst(FR/nu^2,nu,u/201); print("G degres (u,y,t) = ",[poldegree(G,u),poldegree(G,y),poldegree(G,tt)]," ",getabstime()-t0);
system("rm -f GR.bin"); writebin("GR.bin",G);
B=bern3(G); print("RIGHT: min Bernstein = ",B[1]*1.," ; nb <=0 : ",B[2]," degres ",B[3]," temps ms ",getabstime()-t0);
