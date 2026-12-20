\\ Reimplementation independante (PARI/GP) des certificats de la section 8 de main_v3.tex
\\ a partir des formules du papier uniquement.
s;l;r;aa;bb;PP;QQ;lam;y;nu;tt;u;
Sj(j,n)=(subst(bernpol(j+1),'x,n)-bernfrac(j+1))/(j+1);   \\ sum_{r=0}^{n-1} r^j
SumR(f,n)=sum(j=0,poldegree(f,r),polcoef(f,j,r)*Sj(j,n));
El(T)={my(R=0,q); for(j=0,poldegree(T,l), q=Sj(j,s+1)/(s+1); R+=polcoef(T,j,l)*q); R;}
absp(p)=if(type(p)=="t_POL",Pol(apply(absp,Vec(p)),variable(p)),abs(p));
\\ log bounds (Lemma logbounds)
lminus(rho,c3)={my(A=(PP*r-QQ)*aa,x=r*aa); A*(1+x+x^2+x^3)-A^2/2*(1+2*x+c3*x^2)+A^3/3-A^4/(4*(1-rho)^4);}
lplus(rho,c4)={my(A=(PP*r-QQ)*aa,x=r*aa); A*(1+x+x^2+x^3/(1-rho))-A^2/2*(1+2*x)+A^3/3*(1+c4*x);}
mplus(rho,c4)={my(B=PP*r*bb,x=r*bb); B*(1+x+x^2+x^3/(1-rho))-B^2/2*(1+2*x)+B^3/3*(1+c4*x);}
mminus(rho,c3)={my(B=PP*r*bb,x=r*bb); B*(1+x+x^2+x^3)-B^2/2*(1+2*x+c3*x^2)+B^3/3-B^4/(4*(1-rho)^4);}
c3f(rho)=((1+rho+rho^2+rho^3/(1-rho))^2-1-2*rho)/rho^2;
c4f(rho)=((1-rho)^(-3)-1)/rho;
roundup3(q)=ceil(q*1000)/1000;
\\ K(s) = E_l[T3(w)-1]
Kpoly(lr,mr)={my(w=SumR(lr,s)-SumR(lr,l)-SumR(mr,s-l)); El(w+w^2/2+w^3/6);}
\\ somme exacte sum_{s>=0} s^j x^s via polylog rationnel
\\ T(m0) = sum_{s>m0} (s+1) 2^{-s-2} (Kbar(s)+1), exact
Ttail(Kb,m0)={my(f=(s+1)*(Kb+1)/4, tot=0, d=poldegree(f,s));
  \\ sum_{s>=0} s^j 2^{-s} = polylog(-j,1/2) : rational
  for(j=0,d, tot+=polcoef(f,j,s)*sum(i=0,j,stirling(j,i,2)*i!*(1/2)^i/(1-1/2)^(i+1)));
  tot-sum(ss=0,m0,subst(f,s,ss)/2^ss);}
\\ ---- E_s : s^j -> sum_i S(j,i) mu_i, mu_i = prod_{t<i}(1-t a)(1+(1+t)y)/(1+a(1+(1+t)y)) ; on multiplie par Dm=prod_{t<Im}(1+a(1+(1+t)y))
muN(i,Im)=prod(t=0,i-1,(1-t*aa)*(1+(1+t)*y))*prod(t=i,Im-1,1+aa*(1+(1+t)*y));
Es(K,Im)={my(R=0,v=vector(Im+1,i,muN(i-1,Im))); for(j=0,poldegree(K,s), R+=polcoef(K,j,s)*sum(i=0,j,stirling(j,i,2)*v[i+1])); R;}
\\ P=1/(1+y), Q=y/(1+y) : homogeneise par (1+y)^dPQ
homPQ(M)={my(L=subst(subst(M,PP,lam),QQ,lam*y),d=poldegree(L,lam)); [sum(j=0,d,polcoef(L,j,lam)*(1+y)^(d-j)),d];}
\\ a=3nu(1+y)/Dk, b=3nu(1+y)/Dkp : homogeneise par Dk^dA Dkp^dB
homAB(M,Dk,Dkp)={my(dA=poldegree(M,aa),dB=poldegree(M,bb),an=3*nu*(1+y),R=0,ca,cb);
  for(i=0,dA, ca=polcoef(M,i,aa); if(ca==0,next);
    for(j=0,dB, cb=polcoef(ca,j,bb); if(cb==0,next); R+=cb*an^(i+j)*Dk^(dA-i)*Dkp^(dB-j)));
  [R,dA,dB];}
\\ coefficients de Bernstein sur [0,1]^3 en (u,y,tt) ; renvoie [min, nb<=0]
bern1(v)={my(d=#v-1,w=vector(d+1,j,v[j]/binomial(d,j-1)));
  for(i=1,d, forstep(j=d+1,i+1,-1, w[j]+=w[j-1])); w;}
bern3(F)={my(du=poldegree(F,u),dy=poldegree(F,y),dt=poldegree(F,tt),C,mn,neg=0);
  C=vector(du+1,i,vector(dy+1,j,vector(dt+1,k,polcoef(polcoef(polcoef(F,i-1,u),j-1,y),k-1,tt))));
  for(i=1,du+1,for(j=1,dy+1,C[i][j]=bern1(C[i][j])));
  for(i=1,du+1,for(k=1,dt+1,my(v=bern1(vector(dy+1,j,C[i][j][k]))); for(j=1,dy+1,C[i][j][k]=v[j])));
  for(j=1,dy+1,for(k=1,dt+1,my(v=bern1(vector(du+1,i,C[i][j][k]))); for(i=1,du+1,C[i][j][k]=v[i])));
  mn=C[1][1][1]; for(i=1,du+1,for(j=1,dy+1,for(k=1,dt+1, my(c=C[i][j][k]); if(c<mn,mn=c); if(c<=0,neg++))));
  [mn,neg,[du,dy,dt]];}
