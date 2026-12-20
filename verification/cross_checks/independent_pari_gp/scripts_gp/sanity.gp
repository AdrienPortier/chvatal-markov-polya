\r smalln.gp
pr(x,r)=prod(i=0,r-1,x+i);
Qk(n,k,T)=sum(x=0,k,binomial(n,x)*pr(k*T,x)*pr((n-k)*T+1,n-x))/pr(n*T+1,n);
bad=0;cnt=0;
{for(n=5,30,forstep(T=1,7,[1/3,2/3,5/4,7/2]+0, for(k=1,n-2,
   my(P=subst(Ppoly(n,k),th,T), d=Qk(n,k+1,T)-Qk(n,k,T)); cnt++;
   if(sign(P)!=-sign(d), bad++; print([n,k,T])) )))}
print("coherence signe(J_k-1) = signe(Q_k-Q_{k+1}) : ",cnt," tests, ",bad," desaccords");
\\ controle direct hypergeometrique
hq(N,K,n,m)=sum(x=0,m,binomial(K,x)*binomial(N-K,n-x))/binomial(N,n);
ok=0;tot=0;
{forstep(N=8,120,1,for(n=4,N\2, my(g=gcd(N,n),d=N/g,a=n/g,tau,v,jm); if(g<4,next); tot++;
  v=vector(g+1,j,hq(N,(j-1)*d,n,(j-1)*a)); jm=[];
  my(mn=vecmin(v)); for(j=1,g+1,if(v[j]==mn,jm=concat(jm,j-1)));
  tau=(2*N-n)/(3*d);
  if(vecmax(apply(z->abs(z-tau),jm))<1 && (denominator(tau)>1 || jm==[tau]), ok++, print("ECHEC ",[N,n,jm,tau]))))}
print("controle direct N<=120, gcd>=4 : ",ok,"/",tot," conformes (|j*-tau|<1, et j*=tau unique si tau entier)");
